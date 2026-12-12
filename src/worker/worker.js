// Web Worker: reading, anonymisation, decoding and analysis all run here, on the user's own device.
// main -> worker:
//   {type:'scan', files}                         -> {type:'scanned', result}
//   {type:'analyze', seriesIds:[id, id?]}         -> {type:'result', payload}
//   {type:'sample', kind:'unilateral'|'bilateral'|'intact'} -> {type:'result', payload}
//   {type:'slices', seriesId}                     -> {type:'slices', ...} (MRI semi-automatic mode)
// worker -> main: {type:'progress', fraction, label}, {type:'error', message}
import { StudyLoader } from '../dicom/index.js';
import { setWasmBinaries } from '../dicom/codecs.js';
import charlsWasm from '@cornerstonejs/codec-charls/decodewasm';
import openjpegWasm from '@cornerstonejs/codec-openjpeg/decodewasm';
import { analyzeVolume, pairShoulders } from '../shoulder/analyze.js';
import { buildPhantom } from '../shoulder/phantom.js';
import { analyzeShoulder } from '../shoulder/analyze.js';
import { mriToPseudoCT } from '../shoulder/mri.js';
import { radialLabrum, frameFromGlenoid } from '../app/labrum.js';

setWasmBinaries({ charls: charlsWasm, openjpeg: openjpegWasm });

const loader = new StudyLoader();
let seriesInfo = [];
const post = (m, t) => self.postMessage(m, t || []);
const progress = (fraction, label) => post({ type: 'progress', fraction, label });

self.onmessage = async (ev) => {
  const m = ev.data;
  try {
    if (m.type === 'scan') await scan(m.files);
    else if (m.type === 'analyze') await analyze(m.seriesIds, m.options || {});
    else if (m.type === 'sample') await sample(m.kind);
    else if (m.type === 'mrSeries') await mrSeries(m.seriesId);
    else if (m.type === 'mrAuto') await mrAuto();
  } catch (e) {
    post({ type: 'error', message: (e && e.message) || String(e) });
  }
};

async function scan(files) {
  const sources = files.map((f) => ({ name: f.webkitRelativePath || f.name, size: f.size, read: () => f.arrayBuffer() }));
  const result = await loader.scan(sources, (p) => progress(p.total ? 0.6 * (p.done / p.total) : 0, p.message || 'Reading files…'));
  seriesInfo = result.series;
  post({ type: 'scanned', result });
}

const tick = () => new Promise((r) => setTimeout(r, 0));

async function analyze(ids, options) {
  const out = [];
  let demographics = { age: null, sex: null };
  for (let n = 0; n < ids.length; n++) {
    const info = seriesInfo.find((s) => s.id === ids[n]);
    if (info && info.modality === 'MR') throw new Error('MRI series use the semi-automatic MRI mode.');
    const base = n / ids.length, span = 1 / ids.length;
    const vol = await loader.buildVolume(ids[n], (p) => progress(base + span * 0.25 * (p.total ? p.done / p.total : 0), 'Decoding images'));
    await tick();
    if (info) {
      if (demographics.age === null && info.age !== null && info.age !== undefined) demographics.age = Number(info.age);
      if (!demographics.sex && info.sex) demographics.sex = info.sex;
    }
    const res = analyzeVolume(vol, {
      maxShoulders: ids.length > 1 ? 1 : 2,
      onProgress: (f, l) => progress(base + span * (0.25 + 0.75 * f), l),
    });
    for (const s of res.shoulders) { s.seriesId = ids[n]; s.seriesLabel = info ? info.label : ''; }
    out.push(res);
  }
  finish(out, demographics, { source: 'dicom' });
}

async function sample(kind) {
  progress(0.02, 'Building a synthetic shoulder CT');
  await tick();
  const opts = { voxel: 0.8 };
  if (kind === 'bilateral') opts.bilateral = { defectMm: 0, hs: null };
  if (kind === 'intact') { opts.defectMm = 0; opts.hs = null; }
  if (kind === 'ontrack') { opts.defectMm = 2.5; opts.hs = { depth: 3, width: 8, length: 18 }; }
  const { volume, truth } = buildPhantom(opts);
  const res = analyzeVolume(volume, { onProgress: (f, l) => progress(0.25 + 0.75 * f, l) });
  finish([res], volume.demographics, { source: 'synthetic', truth: truth.map(({ method, intact, side, hs }) => ({ method, intact, side, hs })) });
}

/** Strip non-transferable bits, pair shoulders, transfer meshes and grids. */
function finish(results, demographics, meta) {
  const shoulders = results.flatMap((r) => r.shoulders);
  const warnings = results.flatMap((r) => r.warnings);
  let pair = null;
  if (shoulders.length >= 2) {
    const a = shoulders[0], b = shoulders[1];
    if (a.side !== b.side) {
      const p = pairShoulders(a, b);
      pair = { injured: shoulders.indexOf(p.injured), contralateral: shoulders.indexOf(p.contralateral), comparison: p.comparison };
    } else warnings.push('Two scans of the same side were given; they are shown separately, not compared.');
  }
  const transfer = [];
  for (const s of shoulders) {
    for (const m of Object.values(s.meshes)) transfer.push(m.positions.buffer, m.indices.buffer);
    if (s.latarjet && s.latarjet.boneBox) transfer.push(s.latarjet.boneBox.data.buffer);
    // functions cannot cross to the page
    delete s.humerus.dirOf;
    delete s.humerus.dev; delete s.humerus.hsMaskFull; delete s.humerus.comps;
  }
  post({ type: 'result', payload: { shoulders, pair, warnings, demographics, meta } }, transfer);
}

/**
 * Automatic MRI: all usable MR series of the study -> fused bone segmentation -> CT-like volume -> the CT analysis,
 * plus the labrum clock face from the native series around the automatically traced rim.
 */
async function mrAuto() {
  const mrs = seriesInfo.filter((s) => s.modality === 'MR' && s.supported !== false && (s.numSlices || 0) >= 10 && !/locali|scout|survey/i.test(`${s.label || ''} ${s.description || ''}`));
  if (!mrs.length) throw new Error('No usable MRI series (10 or more slices) in this study.');
  const vols = [];
  for (let n = 0; n < mrs.length; n++) {
    const v = await loader.buildVolume(mrs[n].id, (p) => progress(0.25 * ((n + (p.total ? p.done / p.total : 0)) / mrs.length), `Decoding MRI series ${n + 1} of ${mrs.length}`));
    v.desc = mrs[n].description || mrs[n].label || '';
    vols.push(v);
    await tick();
  }
  const pc = mriToPseudoCT(vols, { onProgress: (f, l) => progress(0.25 + 0.35 * f, l) });
  await tick();
  const sh = analyzeShoulder(pc.volume, pc.head, { onProgress: (f, l) => progress(0.6 + 0.35 * f, l) });
  sh.source = 'mri';
  sh.mri = { series: mrs.map((s) => s.description || s.label), protos: { glenoid: !!pc.protos.glenoid, marrow: pc.protos.marrow.length } };
  sh.warnings.unshift(`Bone segmented automatically from ${mrs.length} MRI series (${mrs.map((s) => s.description || s.label).join(', ')}). MRI shows bone less sharply than CT (2–4 mm slices): expect about ±1 mm on the rim, and glenoid bone loss reads slightly lower on MRI than on CT. Check the en-face view.`);
  // the scapular frame needs the blade, which a shoulder MRI rarely contains: keep the posterior morphology only when
  // the angles are anatomically possible
  const pm = sh.posterior;
  if (pm && pm.frame && !(Math.abs(pm.version) <= 40 && pm.inclination >= 65 && pm.inclination <= 105)) {
    sh.posterior = { reliable: false, notes: ['The scapular blade is outside this MRI\'s field of view, so glenoid version, inclination and the acromion angles cannot be measured. A CT (or an MRI that includes the medial scapula) is needed for the posterior-instability morphology.'] };
    sh.warnings.push('Scapular morphology (version, acromion) not measured: the scapular blade is outside the MRI field of view.');
  }
  const rh = sh.humerus.reverseHs;
  if (rh && !(rh.articularPct <= 40)) { sh.humerus.reverseHs = null; sh.warnings.push('A large posterior head defect was found on the MRI segmentation but is not plausible as a reverse Hill-Sachs (probably marrow missed at the field-of-view edge); it is not reported.'); }
  if (!pc.protos.glenoid) sh.warnings.push('The glenoid marrow could not be characterised separately from the humeral head: the glenoid may be under-segmented.');
  // labrum: native slices around the automatically traced rim
  try {
    const u8 = vols.map((v, i) => ({ dims: v.dims, data: mrU8(v), origin: v.origin, stepX: v.stepX, stepY: v.stepY, stepZ: v.stepZ, label: mrs[i].description || mrs[i].label, plane: mrs[i].plane }));
    const frame = frameFromGlenoid(sh.glenoid, sh.side);
    sh.labrum = { frame: { side: frame.side }, cells: radialLabrum(u8, frame), auto: true };
  } catch (e) { sh.labrum = null; }
  const info = mrs[0];
  const demographics = { age: info && info.age != null ? Number(info.age) : null, sex: info ? info.sex : null };
  finish([{ shoulders: [sh], warnings: [] }], demographics, { source: 'mri' });
}

/** 8-bit copy of an MRI volume with a robust window (1st..99.5th percentile). */
function mrU8(vol) {
  const hist = new Uint32Array(4096);
  let mx = 1;
  for (let i = 0; i < vol.data.length; i += 7) mx = Math.max(mx, vol.data[i]);
  for (let i = 0; i < vol.data.length; i += 3) hist[Math.max(0, Math.min(4095, Math.floor((vol.data[i] / mx) * 4095)))]++;
  let acc = 0, tot = 0, lo = 0, hi = 4095;
  for (const h of hist) tot += h;
  for (let b = 0; b < 4096; b++) { acc += hist[b]; if (acc < 0.01 * tot) lo = b; if (acc < 0.995 * tot) hi = b; }
  const L = (lo / 4095) * mx, H = Math.max(L + 1, (hi / 4095) * mx);
  const u8 = new Uint8Array(vol.data.length);
  for (let i = 0; i < u8.length; i++) u8[i] = Math.max(0, Math.min(255, Math.round(((vol.data[i] - L) / (H - L)) * 255)));
  return u8;
}

/** MRI: send the chosen series as 8-bit slices for the semi-automatic (click the rim) mode, plus the study's other
 *  MRI series (axial, coronal...) for the radial labrum reformats. */
async function mrSeries(id) {
  const vol = await loader.buildVolume(id, (p) => progress(p.total ? 0.4 * (p.done / p.total) : 0, 'Decoding MRI'));
  const u8 = mrU8(vol);
  const info = seriesInfo.find((s) => s.id === id) || {};
  const others = [], transfer = [u8.buffer];
  const rest = seriesInfo.filter((s) => s.modality === 'MR' && s.id !== id && s.supported !== false && (s.numSlices || 0) >= 10 && !/locali|scout|survey/i.test(s.label || ''));
  for (let n = 0; n < rest.length; n++) {
    try {
      const v = await loader.buildVolume(rest[n].id, (p) => progress(0.4 + 0.6 * ((n + (p.total ? p.done / p.total : 0)) / rest.length), 'Decoding the other MRI series'));
      const d = mrU8(v);
      others.push({ dims: v.dims, data: d, origin: v.origin, stepX: v.stepX, stepY: v.stepY, stepZ: v.stepZ, label: rest[n].description || rest[n].label, plane: rest[n].plane });
      transfer.push(d.buffer);
    } catch { /* a series that cannot be built is skipped */ }
  }
  post({ type: 'mr', payload: { dims: vol.dims, data: u8, spacing: vol.spacing, stepX: vol.stepX, stepY: vol.stepY, stepZ: vol.stepZ, origin: vol.origin, info: { orientation: info.orientation, label: info.description || info.label, age: info.age, sex: info.sex }, others } }, transfer);
}
