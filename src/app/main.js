// Page controller. Heavy work runs in the inline worker; nothing is fetched or sent.
import workerSource from 'worker-source';
import { ShoulderViewer } from './viewer.js';
import { summary, flagsFor, isis, OUTCOMES, REFS, refLabel, MODEL } from '../evidence/model.js';
import { K } from '../shoulder/constants.js';
import { startMr } from './mr.js';

const $ = (id) => document.getElementById(id);
const esc = (s) => String(s ?? '').replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const f1 = (v, d = 1) => (Number.isFinite(v) ? v.toFixed(d) : '—');

let worker = null;
let scanResult = null;
let result = null;
let viewer = null;
let current = 0; // index of the displayed shoulder
const patient = { age: null, sex: 'male', sport: 'none', level: 'recreational', episodes: 3, months: 3, lax: false, revision: false, approach: 'open', horizon: 'midTerm' };

function newWorker() {
  if (worker) worker.terminate();
  worker = new Worker(URL.createObjectURL(new Blob([workerSource], { type: 'text/javascript' })));
  worker.onmessage = onWorker;
  worker.onerror = (e) => showError(`The analysis stopped unexpectedly (${e.message || 'worker error'}). The scan may be too large for this device's memory.`);
}

function toast(msg, ms = 3500) {
  const t = $('toast'); t.textContent = msg; t.hidden = false;
  clearTimeout(toast.t); toast.t = setTimeout(() => { t.hidden = true; }, ms);
}
function showError(msg) { $('progress').hidden = true; const e = $('intro-error'); e.textContent = msg; e.hidden = false; $('intro').hidden = false; $('results').hidden = true; }
function setProgress(f, label) { $('progress').hidden = false; $('bar').style.width = `${Math.round(100 * Math.max(0, Math.min(1, f)))}%`; $('progress-label').textContent = label || 'Working…'; }

// ───────────── intake ─────────────
async function filesFromDrop(dt) {
  const out = [];
  const items = [...(dt.items || [])].map((i) => (i.webkitGetAsEntry ? i.webkitGetAsEntry() : null)).filter(Boolean);
  if (!items.length) return [...dt.files];
  const walk = async (entry) => {
    if (entry.isFile) { await new Promise((res) => entry.file((f) => { out.push(f); res(); }, () => res())); return; }
    if (entry.isDirectory) {
      const r = entry.createReader();
      for (;;) {
        const batch = await new Promise((res) => r.readEntries(res, () => res([])));
        if (!batch.length) break;
        for (const e of batch) await walk(e);
      }
    }
  };
  for (const e of items) await walk(e);
  return out;
}

function startScan(files) {
  if (!files.length) return;
  $('intro-error').hidden = true; $('series').hidden = true;
  newWorker();
  setProgress(0, 'Reading files…');
  worker.postMessage({ type: 'scan', files });
}

function renderSeries(res) {
  scanResult = res;
  $('progress').hidden = true;
  const list = $('series-list');
  list.innerHTML = '';
  const cts = res.series.filter((s) => s.modality !== 'MR');
  res.series.forEach((s, i) => {
    const lab = document.createElement('label');
    const checked = s.modality !== 'MR' && cts[0] === s;
    lab.innerHTML = `<input type="checkbox" value="${esc(s.id)}" ${checked ? 'checked' : ''} ${s.supported ? '' : 'disabled'}>
      <span>${esc(s.label)} <span class="tag">${esc(s.modality || 'CT')}</span> ${s.orientation && s.orientation !== 'axial' ? `<span class="tag">${esc(s.orientation === 'oblique' && s.plane ? `${s.plane} oblique` : s.orientation)}</span>` : ''}
      ${(s.modality === 'MR' ? s.warnings.filter((w) => !/stepped/.test(w)) : s.warnings).length ? `<span class="muted small"> · ${esc((s.modality === 'MR' ? s.warnings.filter((w) => !/stepped/.test(w)) : s.warnings).join('; '))}</span>` : ''}</span>`;
    list.appendChild(lab);
  });
  $('series-rejected').textContent = res.rejected.length ? `Skipped: ${res.rejected.slice(0, 4).map((r) => `${r.label} (${r.reason})`).join('; ')}${res.rejected.length > 4 ? '…' : ''}` : '';
  $('btn-mr').hidden = !res.series.some((s) => s.modality === 'MR');
  $('series').hidden = false;
  // single obvious CT: go straight on
  if (cts.length === 1 && res.series.length === 1) analyzeSelected();
}

function selectedIds() { return [...$('series-list').querySelectorAll('input:checked')].map((i) => i.value); }

function analyzeSelected() {
  const ids = selectedIds();
  const ser = ids.map((id) => scanResult.series.find((s) => s.id === id));
  if (!ids.length) { toast('Tick a CT series first.'); return; }
  if (ser.some((s) => s.modality === 'MR')) { toast('MRI series open in the semi-automatic MRI mode.'); return; }
  if (ids.length > 2) { toast('Choose at most two series (injured and other side).'); return; }
  setProgress(0, 'Starting analysis…');
  worker.postMessage({ type: 'analyze', seriesIds: ids });
}

function onWorker(ev) {
  const m = ev.data;
  if (m.type === 'progress') setProgress(m.fraction, m.label);
  else if (m.type === 'scanned') renderSeries(m.result);
  else if (m.type === 'error') showError(m.message);
  else if (m.type === 'result') showResult(m.payload);
  else if (m.type === 'mr') { $('progress').hidden = true; startMr(m.payload, { onDone: showMrResult }); $('intro').hidden = true; $('mr').hidden = false; $('btn-new').hidden = false; }
}

// ───────────── results ─────────────
function showResult(payload) {
  result = payload;
  $('progress').hidden = true;
  $('intro').hidden = true;
  $('results').hidden = false;
  $('btn-new').hidden = false;
  const d = payload.demographics || {};
  if (Number.isFinite(d.age)) patient.age = d.age;
  if (d.sex) patient.sex = d.sex === 'F' ? 'female' : 'male';
  if (!Number.isFinite(patient.age)) patient.age = 25;
  patient.fromScan = { age: Number.isFinite(d.age), sex: !!d.sex };
  if (!viewer) {
    viewer = new ShoulderViewer($('gl'), $('labels'), $('legend'), $('engage'));
    viewer.onPoseDrag = (alpha, gamma, eta) => { stopPlay(); setPoseUI(alpha * 1.5, gamma, eta); };
  }
  const sel = $('sel-shoulder');
  sel.innerHTML = '';
  current = payload.pair ? payload.pair.injured : 0;
  payload.shoulders.forEach((s, i) => {
    const o = document.createElement('option');
    o.value = i;
    const role = payload.pair ? (i === payload.pair.injured ? 'Injured' : 'Other side') : `Shoulder ${i + 1}`;
    o.textContent = `${role} (${s.side === 'R' ? 'right' : 'left'})`;
    sel.appendChild(o);
  });
  sel.value = current;
  sel.hidden = payload.shoulders.length < 2;
  requestAnimationFrame(() => { viewer.resize(); display(current); });
}

function display(i) {
  current = i;
  const s = result.shoulders[i];
  const pair = result.pair ? { comparison: result.pair.comparison, isInjured: i === result.pair.injured } : null;
  viewer.setShoulder(s, pair);
  buildKeyframes(s);
  renderPanel();
  const v = document.querySelector('.vbtn.on').dataset.view;
  setView(v);
}

function setView(v) {
  document.querySelectorAll('.vbtn').forEach((b) => b.classList.toggle('on', b.dataset.view === v));
  $('track-ui').hidden = v !== 'track';
  if (v !== 'track') stopPlay();
  viewer.setView(v, true);
  if (v === 'track') { const p = viewer.pose; setPoseUI(p.alpha * 1.5, p.gamma, p.eta); }
}

// ───────────── tracking controls ─────────────
let play = null;
function setPoseUI(elev, er, ext) {
  $('s-elev').value = Math.round(elev); $('o-elev').textContent = `${Math.round(elev)}°`;
  $('s-er').value = Math.round(er); $('o-er').textContent = `${Math.round(er)}°`;
  $('s-ext').value = Math.round(ext); $('o-ext').textContent = `${Math.round(ext)}°`;
  viewer.setPose(elev * K.ghShare, er, ext);
}
function sliderPose() { setPoseUI(+$('s-elev').value, +$('s-er').value, +$('s-ext').value); }

function buildKeyframes(s) {
  const box = $('keyframes');
  box.innerHTML = '';
  for (const kf of s.keyFrames) {
    const b = document.createElement('button');
    b.className = 'kf' + (kf.engaged ? ' engaged' : '');
    b.textContent = kf.label;
    b.title = kf.engaged ? `Engaging: ${kf.engagedLen.toFixed(0)} mm of anterior rim over the lesion` : 'Not engaging';
    b.onclick = () => { stopPlay(); animateTo(kf.alpha / K.ghShare, kf.gamma, kf.eta, 700); };
    box.appendChild(b);
  }
}

function animateTo(elev, er, ext, ms, done) {
  const from = { elev: +$('s-elev').value, er: +$('s-er').value, ext: +$('s-ext').value };
  const t0 = performance.now();
  const step = (t) => {
    const k = Math.min(1, (t - t0) / ms), e = k < 0.5 ? 2 * k * k : 1 - (-2 * k + 2) ** 2 / 2;
    setPoseUI(from.elev + (elev - from.elev) * e, from.er + (er - from.er) * e, from.ext + (ext - from.ext) * e);
    if (k < 1) { animateTo.raf = requestAnimationFrame(step); } else if (done) done();
  };
  cancelAnimationFrame(animateTo.raf);
  animateTo.raf = requestAnimationFrame(step);
}

function startPlay() {
  const s = result.shoulders[current];
  const erEnd = s.kin.erMax;
  const seq = [[0, 0, 0, 900], [90, 0, 0, 1400], [90, erEnd, 0, 2600], [90, erEnd, 30, 1300], [90, erEnd, 0, 900], [90, 0, 0, 1600], [0, 0, 0, 1300]];
  let i = 0;
  play = true;
  $('btn-play').textContent = '❚❚ Pause';
  const next = () => {
    if (!play) return;
    const [e, r, x, ms] = seq[i];
    i = (i + 1) % seq.length;
    animateTo(e, r, x, ms, () => { if (play) setTimeout(next, 350); });
  };
  next();
}
function stopPlay() { if (play) { play = null; cancelAnimationFrame(animateTo.raf); $('btn-play').textContent = '▶ Play'; } }

// ───────────── panel ─────────────
function m(label, value, cls = '', sub = '') {
  return `<div class="m"><span>${label}</span><span class="v ${cls}">${value}</span>${sub ? `<span class="sub">${sub}</span>` : ''}</div>`;
}

function imagingInputs() {
  const s = result.shoulders[current];
  const cmp = result.pair && result.pair.injured === current ? result.pair.comparison : null;
  const g = s.glenoid, t = s.track, hs = s.humerus.hs;
  const gbl = cmp ? cmp.trueWidthLossPct : g.boneLossWidthPct;
  const GT = cmp ? cmp.trueGT : t.GT;
  const dtd = hs ? GT - hs.hsiMm : GT; // no lesion: the whole track is free
  const R = s.head.radius;
  return {
    gbl: Math.max(0, gbl), dtd, hsPresent: !!hs, GT,
    hsLarge: !!hs && ((hs.widthOmegaMm || 0) >= 20 || (hs.widthOmegaMm || 0) >= 0.15 * 2 * R),
    trueLoss: !!cmp,
  };
}

function renderPanel() {
  const s = result.shoulders[current];
  const g = s.glenoid, t = s.track, hs = s.humerus.hs;
  const cmp = result.pair && result.pair.injured === current ? result.pair.comparison : null;
  const isOther = result.pair && result.pair.contralateral === current;
  const im = imagingInputs();
  const GT = im.GT;
  const status = !hs ? 'none' : hs.hsiMm > GT ? 'off' : GT - hs.hsiMm < K.periTrackMm ? 'peri' : 'on';
  const words = { off: 'Off-track', peri: 'On-track, near-track', on: 'On-track', none: 'No Hill-Sachs lesion found' };
  let html = '';
  const blCls = (v) => (v >= K.latarjetPct ? 'bad' : v >= K.subcriticalPct ? 'warn' : 'ok');
  html += `<div class="verdict ${status}"><div class="big">${words[status]}</div>
    <div>${hs ? `HSI ${f1(hs.hsiMm)} mm vs glenoid track ${f1(GT)} mm — distance to dislocation ${f1(GT - hs.hsiMm)} mm` : `Glenoid track ${f1(GT)} mm`}</div>
    <div>Glenoid bone loss <b>${f1(im.gbl)}%</b> ${cmp ? '(true loss, against the other side)' : '(best-fit circle, width)'}</div>
    ${g.implausible ? '<div class="note bad">Unreliable: the traced glenoid does not look like a whole glenoid — see “Check” below and the en-face view.</div>' : ''}
    ${isOther ? '<div class="note">This is the other (uninjured) side, shown for comparison.</div>' : ''}
    ${result.meta && result.meta.source === 'synthetic' ? '<div class="note">Synthetic computer-generated shoulder — known geometry, for demonstration.</div>' : ''}</div>`;
  // glenoid
  html += `<div class="card"><h3>Glenoid (en face, humerus removed)</h3><div class="m-list">
    ${m('Bone loss — width (d / D)', `${f1(g.boneLossWidthPct)}%`, blCls(g.boneLossWidthPct), 'Sugaya/Huysmans: defect width on the horizontal diameter of the best-fit circle')}
    ${m('Bone loss — area', `${f1(g.boneLossAreaPct)}%`, blCls(g.boneLossAreaPct), 'share of the best-fit circle not covered by bone (anterior half)')}
    ${m('Best-fit circle diameter D', `${f1(g.D)} mm`, '', `circle fit residual ${f1(g.circle && g.circle.rms, 2)} mm`)}
    ${m('Defect width d', `${f1(g.defectWidth)} mm`)}
    ${m('Glenoid height', `${f1(g.height)} mm`)}
    ${m('Width at the circle centre', `${f1(g.widthAtCentre)} mm`)}
    ${expectedWidthRow(g)}
    ${m('Head–glenoid gap (closest)', `${f1(g.headToFaceMm)} mm`, '', 'joint space at the bone threshold')}
    ${s.fragments.length ? m('Separate bone fragment(s) at the anterior rim', s.fragments.map((f) => `${Math.round(f.volumeMm3)} mm³`).join(', '), 'warn', 'possible bony Bankart fragment — not counted as glenoid') : ''}
  </div></div>`;
  if (cmp) {
    html += `<div class="card"><h3>Against the other side</h3><div class="m-list">
      ${m('True bone loss — width', `${f1(cmp.trueWidthLossPct)}%`, blCls(cmp.trueWidthLossPct), 'other side\'s best-fit diameter vs remaining width at the circle centre')}
      ${m('True bone loss — area', `${f1(cmp.trueAreaLossPct)}%`, blCls(cmp.trueAreaLossPct), 'other side\'s glenoid, mirrored and registered on the posterior-inferior rim')}
      ${m('Other side best-fit diameter', `${f1(cmp.contralateralD)} mm`)}
      ${m('Glenoid track (with the other side\'s D)', `${f1(cmp.trueGT)} mm`)}
      ${m('Height difference', `${f1(cmp.heightDiff)} mm`)}
    </div></div>`;
  }
  // Hill-Sachs
  if (hs) {
    html += `<div class="card"><h3>Hill-Sachs lesion${hs.grade === 'possible' ? ' <span class="cert">possible</span>' : ''}</h3>
      ${hs.grade === 'possible' ? `<p class="warnings">Shallow depression (${f1(hs.depthMm)} mm): a small Hill-Sachs lesion or the normal bare-area sulcus — check the Hill-Sachs view.</p>` : ''}<div class="m-list">
      ${m('Hill-Sachs interval (HSI)', `${f1(hs.hsiMm)} mm`, status === 'off' ? 'bad' : '', 'lesion width + bone bridge, from its medial margin to the cuff footprint, across the posterior head')}
      ${m('Width (across the head)', `${f1(hs.widthOmegaMm)} mm`)}
      ${m('Bone bridge', `${f1(hs.bridgeMm)} mm`)}
      ${m('Depth', `${f1(hs.depthMm)} mm`, '', `${f1(hs.depthPctRadius, 0)}% of the head radius`)}
      ${m('Length × breadth', `${f1(hs.lengthMm)} × ${f1(hs.widthMm)} mm`)}
      ${m('Volume', `${f1(hs.volumeMm3 / 1000, 2)} cm³`)}
      ${m('Long axis to humeral shaft', `${f1(hs.orientationDeg, 0)}°`)}
      ${m('Humeral head radius', `${f1(s.head.radius)} mm`, '', `sphere fit residual ${f1(s.head.rms, 2)} mm`)}
    </div></div>`;
  } else {
    html += `<div class="card"><h3>Hill-Sachs lesion</h3><p class="note">No depression of the humeral head deeper than ${f1(s.humerus.tau)} mm below its best-fit sphere was found on the articular surface.</p></div>`;
  }
  // track + simulation
  const sim = s.sim;
  html += `<div class="card"><h3>Glenoid track</h3><div class="m-list">
    ${m('Glenoid track GT = 0.83 D − d', `${f1(GT)} mm`)}
    ${hs ? m('HSI', `${f1(hs.hsiMm)} mm`) : ''}
    ${hs ? m('Distance to dislocation (GT − HSI)', `${f1(GT - hs.hsiMm)} mm`, status === 'off' ? 'bad' : status === 'peri' ? 'warn' : 'ok', `near-track below 8–10 mm (Li 2021; Barrow 2022); HSI/GT ${f1(hs.hsiMm / GT, 2)}${hs.hsiMm / GT >= K.peripheralTrackRatio ? ' — peripheral-track (≥ 0.75, Yamamoto 2020)' : ''}`) : ''}
    ${hs ? m('Engagement in the simulation', sim.onset !== null ? `from ${Math.round(sim.onset)}° ER at 90° elevation` : 'none up to 150° ER', sim.engagesWithinTrack ? 'bad' : 'ok', `end of the track at ${Math.round(sim.erMax)}° ER${sim.erCalibrated ? ' (calibrated to GT)' : ' (default)'}`) : ''}
  </div>
  ${hs && sim.engagesWithinTrack && status !== 'off' ? `<p class="warnings">The formula calls this lesion on-track, but in 3D part of the anterior rim reaches the lesion before the end of the track (the lesion is oblique to the track). Treat it as near-track.</p>` : ''}
  ${hs && !sim.engagesWithinTrack && status === 'off' ? `<p class="note">Off-track by the formula; in the simulation the rim reaches the lesion only beyond the calibrated end of the track.</p>` : ''}<p class="note">The animation (Tracking view) turns the humerus about its head centre; "end of the track" is the rotation at which the anterior rim sits one glenoid track from the cuff footprint, so the simulation agrees with the formula by construction — what it adds is where and in which position the rim meets the lesion.</p></div>`;
  html += outcomesCard(im);
  const warns = [...(s.warnings || []), ...(result.warnings || [])];
  if (warns.length) html += `<div class="card"><h3>Check</h3><div class="warnings">${warns.map((w) => `<p>• ${esc(w)}</p>`).join('')}</div></div>`;
  html += `<div class="card"><h3>Method</h3><p class="note">Bone threshold ${s.threshold} HU, working voxel ${f1(s.voxel, 2)} mm. ${s.humerus.shaft.reliable ? '' : 'Shaft axis estimated from a short segment. '}Glenoid en-face plane from the rim; superior axis from the best-fit circle centre to the supraglenoid apex; circle fitted to the posterior and inferior rim of the inferior two-thirds. ${cmp ? 'True loss uses the other side as the template.' : 'With a scan of both shoulders, true loss against the other side is reported.'}</p></div>`;
  $('panel').innerHTML = html;
  applyStyles($('panel'));
  wireOutcomeForm();
}

/** CSP forbids inline style attributes; styles are applied through the CSSOM instead. */
export function applyStyles(root) {
  root.querySelectorAll('[data-s]').forEach((el) => { el.style.cssText = el.dataset.s; el.removeAttribute('data-s'); });
}

function expectedWidthRow(g) {
  const off = patient.sex === 'female' ? K.gilesOffsetFemale : K.gilesOffsetMale;
  const W = g.height * K.gilesSlope + off;
  const loss = (100 * (W - g.widthAtCentre)) / W;
  return m('Expected intact width (from height)', `${f1(W)} mm`, '', `Giles 2015, 3D CT: ⅔ × height + ${off} mm (${patient.sex}); loss vs remaining width ${f1(Math.max(0, loss))}% — the other side is more reliable (Verweij 2024)`);
}

// ───────────── evidence ─────────────
const PROCS = [
  { key: 'ABR', out: 'ABR', name: 'Arthroscopic Bankart repair', color: '#6aa9f2' },
  { key: 'ABR+R', out: 'ABR+R', name: 'Bankart + remplissage', color: '#c792ea' },
  { key: 'Latarjet', out: 'LAT', name: 'Latarjet', color: '#4ecb8f' },
];

function outcomesCard(im) {
  const p = { ...patient, gbl: im.gbl, dtd: im.dtd, hsLarge: im.hsLarge, hsPresent: im.hsPresent };
  const opt = (v, cur, label) => `<option value="${v}" ${String(cur) === String(v) ? 'selected' : ''}>${label}</option>`;
  let html = `<div class="card"><h3>Patient &amp; expected outcomes</h3>
  <div class="form">
    <label>Age ${patient.fromScan && patient.fromScan.age ? '<span class="faint">(from scan)</span>' : ''}<input id="p-age" type="number" min="10" max="80" value="${patient.age}"></label>
    <label>Sex ${patient.fromScan && patient.fromScan.sex ? '<span class="faint">(from scan)</span>' : ''}<select id="p-sex">${opt('male', patient.sex, 'Male')}${opt('female', patient.sex, 'Female')}</select></label>
    <label>Sport<select id="p-sport">${opt('none', patient.sport, 'None')}${opt('nonContact', patient.sport, 'Non-contact')}${opt('overhead', patient.sport, 'Overhead')}${opt('contact', patient.sport, 'Contact')}${opt('collision', patient.sport, 'Collision (rugby, AFL…)')}</select></label>
    <label>Level<select id="p-level">${opt('recreational', patient.level, 'Recreational')}${opt('competitive', patient.level, 'Competitive')}</select></label>
    <label>Dislocations<select id="p-ep">${opt(1, patient.episodes, 'First-time')}${opt(3, patient.episodes, '2–5')}${opt(6, patient.episodes, 'More than 5')}</select></label>
    <label>Since first dislocation<select id="p-mo">${opt(3, patient.months, '≤ 6 months')}${opt(12, patient.months, '> 6 months')}</select></label>
    <label class="check"><input id="p-lax" type="checkbox" ${patient.lax ? 'checked' : ''}> Hyperlaxity</label>
    <label class="check"><input id="p-rev" type="checkbox" ${patient.revision ? 'checked' : ''}> Revision surgery</label>
    <label>Latarjet approach<select id="p-appr">${opt('open', patient.approach, 'Open')}${opt('arthroscopic', patient.approach, 'Arthroscopic')}</select></label>
    <label>Horizon<select id="p-hz">${opt('midTerm', patient.horizon, '2–5 years')}${opt('longTerm', patient.horizon, '≥ 10 years')}</select></label>
  </div>
  <p class="note">From the scan: glenoid bone loss ${f1(p.gbl)}%${im.trueLoss ? ' (true)' : ''}, ${p.hsPresent ? `distance to dislocation ${f1(p.dtd)} mm${p.dtd < 0 ? ' (off-track)' : ''}` : 'no Hill-Sachs lesion'}.</p>
  <h3>Recurrent instability <span class="faint small">(dislocation or subluxation)</span></h3><div class="proc">`;
  for (const pr of PROCS) {
    if (pr.key === 'ABR+R' && !p.hsPresent) {
      html += `<div class="proc-row"><span class="proc-name" data-s="color:${pr.color}">${pr.name}</span><span class="muted small">no lesion to fill</span></div>`;
      continue;
    }
    const r = summary(pr.key, p, patient.horizon);
    const pct = (x) => `${Math.round(100 * x)}%`;
    html += `<div class="proc-row"><span class="proc-name" data-s="color:${pr.color}">${pr.name}</span><span class="v"><b>${pct(r.point)}</b> <span class="muted small">(${pct(r.lo)}–${pct(r.hi)})</span></span>
      <div class="riskbar"><div class="ci" data-s="left:${100 * r.lo}%;width:${100 * (r.hi - r.lo)}%;background:${pr.color}"></div><div class="pt" data-s="left:calc(${100 * r.point}% - 2px);background:${pr.color}"></div></div>
      <details class="terms" data-s="grid-column:1/-1"><summary>why</summary><ul>
      <li>Reference patient: ${pct(pr.key === 'Latarjet' ? MODEL.procedures.Latarjet.baseline.risk : MODEL.procedures.ABR.baseline.risk)} (20–29-year-old man, primary surgery, 2–5 episodes, no bone loss, central track)</li>
      ${r.terms.map(([name, or, tier, src]) => `<li>${esc(name)}: × ${or.toFixed(2)} (odds)<span class="tier ${tier || ''}">${esc(tier || '')}</span> ${(src || []).slice(0, 3).map((id) => `<span class="faint">${esc(refLabel(id))}</span>`).join('; ')}</li>`).join('')}
      </ul></details></div>`;
  }
  html += `</div>`;
  const flags = flagsFor(p);
  if (flags.length) html += `<div class="warnings">${flags.map((f) => `<p>• <b>${esc(f.procedure)}</b>: ${esc(f.text)}</p>`).join('')}</div>`;
  const is = isis(p);
  html += `<p class="note">ISIS ${is.score}/10 (${is.parts.join(', ') || 'no points'}) — cross-check only (Balg &amp; Boileau 2007). Published track-based algorithm (Di Giacomo 2014): on-track &lt;25% loss → Bankart; off-track &lt;25% → Bankart + remplissage; ≥25% → Latarjet.</p>
    <p class="note">80% intervals by Monte Carlo over the published ranges. Odds ratios are taken from the literature and multiplied as if independent: a transparent calculator, <b>not a validated prediction model</b> (the one patient-level model of Bankart recurrence reached an AUC of only 0.54–0.57). Tier D = extrapolated.</p>`;
  // outcome table
  html += `<h3>Return to sport, complications and function</h3>${outcomeTable(p)}`;
  html += `<details class="refs"><summary>Sources (${Object.keys(REFS).length})</summary><ul>${Object.entries(REFS).slice(0, 400).map(([id, r]) => `<li>${esc(r.first)} ${esc(r.year)}. ${esc(r.title || '')} <i>${esc(r.journal || '')}</i>${r.pmid ? ` PMID ${esc(r.pmid)}` : ''}</li>`).join('')}</ul></details>`;
  html += `</div>`;
  return html;
}

function cell(e) {
  if (!e) return '—';
  if (e.estimate === undefined) return '—';
  const est = typeof e.estimate === 'number' ? `${e.estimate}${/%/.test(e.unit || '') ? '%' : ''}` : esc(e.estimate);
  const src = [...(e.sourceIds || [])].slice(0, 2).map((id) => refLabel(id)).join('; ');
  return `<span title="${esc((e.unit || '') + (e.range ? ` · range ${e.range}` : '') + (src ? ` · ${src}` : '') + (e.note ? ` · ${e.note}` : ''))}">${est}</span><span class="cert">${esc((e.certainty || '')[0] || '')}</span>`;
}

function outcomeTable(p) {
  const rows = [
    ['Return to any sport', 'rtsAny'], ['Return to the same level', 'rtsSameLevel'], ['Time to return (months)', 'timeToRtsMonths'],
  ];
  if (p.sport === 'contact' || p.sport === 'collision') rows.push(['Return — contact/collision', 'rtsContactCollision']);
  if (p.sport === 'overhead') rows.push(['Return — overhead', 'rtsOverhead']);
  rows.push(['Complications (excl. recurrence)', 'overallComplications'], ['Reoperation', 'reoperation'], ['Nerve injury', 'nerveInjury'], ['Loss of external rotation', 'erLoss'], ['Arthropathy (long term)', 'arthropathy']);
  const cols = [['ABR', 'Bankart'], ['ABR+R', '+ remplissage'], ['LAT', 'Latarjet']];
  let h = `<table class="otable"><tr><th></th>${cols.map(([, n]) => `<th>${n}</th>`).join('')}</tr>`;
  for (const [label, key] of rows) {
    h += `<tr><td>${label}</td>${cols.map(([k]) => `<td class="n">${cell(OUTCOMES[k] && OUTCOMES[k][key])}</td>`).join('')}</tr>`;
  }
  h += '</table><p class="note">Pooled estimates from the literature (hover for range, unit and source; letter = certainty high/moderate/low). Procedures are used in different populations, so these are not head-to-head comparisons except where stated (e.g. ABR vs Latarjet redislocation RR 2.74; remplissage RCT 8% vs 22%).</p>';
  const kc = (k) => OUTCOMES[k] && OUTCOMES[k].keyComplications;
  const list = (k, name) => { const o = kc(k); if (!o) return ''; return `<p class="note"><b>${name}:</b> ${Object.entries(o).map(([kk, e]) => `${esc(kk.replace(/([A-Z])/g, ' $1').toLowerCase())} ${cell(e)}`).join(' · ')}</p>`; };
  h += list('LAT', 'Latarjet') + list('ABR+R', 'Remplissage') + list('ABR', 'Bankart');
  return h;
}

function wireOutcomeForm() {
  const bind = (id, key, conv = (v) => v, prop = 'value') => {
    const el = $(id); if (!el) return;
    el.addEventListener('change', () => { patient[key] = conv(el[prop]); if (patient.fromScan && (key === 'age' || key === 'sex')) patient.fromScan[key] = false; renderPanel(); });
  };
  bind('p-age', 'age', Number); bind('p-sex', 'sex'); bind('p-sport', 'sport'); bind('p-level', 'level');
  bind('p-ep', 'episodes', Number); bind('p-mo', 'months', Number); bind('p-lax', 'lax', Boolean, 'checked'); bind('p-rev', 'revision', Boolean, 'checked');
  bind('p-appr', 'approach'); bind('p-hz', 'horizon');
}

// ───────────── MRI result ─────────────
function showMrResult(r) {
  // r: { glenoid: measureOutline result, hsi, side } -> reuse the panel with a minimal pseudo-shoulder
  const R = 24;
  const GT = K.trackFactor * r.glenoid.D - r.glenoid.defectWidth;
  const hs = Number.isFinite(r.hsi) ? { hsiMm: r.hsi, widthOmegaMm: r.hsWidth || null } : null;
  const html = `<div class="verdict ${!hs ? 'none' : r.hsi > GT ? 'off' : GT - r.hsi < K.periTrackMm ? 'peri' : 'on'}"><div class="big">${!hs ? 'Glenoid measured' : r.hsi > GT ? 'Off-track' : 'On-track'}</div>
    <div>Bone loss ${f1(r.glenoid.boneLossWidthPct)}% (width) · ${f1(r.glenoid.boneLossAreaPct)}% (area)</div><div>Glenoid track ${f1(GT)} mm${hs ? ` · HSI ${f1(r.hsi)} mm · DTD ${f1(GT - r.hsi)} mm` : ''}</div></div>
    <div class="card"><h3>MRI (semi-automatic)</h3><div class="m-list">${m('Best-fit circle D', `${f1(r.glenoid.D)} mm`)}${m('Defect width d', `${f1(r.glenoid.defectWidth)} mm`)}${m('Glenoid height', `${f1(r.glenoid.height)} mm`)}</div>
    <p class="note">Rim marked by hand on the sagittal slice; MRI tends to underestimate bone loss slightly compared with CT.</p></div>`;
  result = { shoulders: [{ glenoid: r.glenoid, head: { radius: R }, humerus: { hs }, track: { GT }, warnings: [], sim: {}, fragments: [] }], pair: null, warnings: [], meta: { source: 'mri' } };
  current = 0;
  const im = { gbl: r.glenoid.boneLossWidthPct, dtd: hs ? GT - r.hsi : GT, hsPresent: !!hs, GT, hsLarge: false, trueLoss: false };
  if (Number.isFinite(r.age)) patient.age = r.age; else if (!Number.isFinite(patient.age)) patient.age = 25;
  if (r.sex) patient.sex = r.sex === 'F' ? 'female' : 'male';
  $('mr-panel').innerHTML = html + outcomesCard(im);
  applyStyles($('mr-panel'));
  const rewire = () => { wireOutcomeForm(); };
  rewire();
  renderPanel = () => { $('mr-panel').innerHTML = html + outcomesCard(im); applyStyles($('mr-panel')); rewire(); }; // eslint-disable-line no-func-assign
}

// ───────────── wiring ─────────────
function init() {
  newWorker();
  const drop = $('drop');
  $('btn-files').onclick = (e) => { e.stopPropagation(); $('in-files').click(); };
  $('btn-folder').onclick = (e) => { e.stopPropagation(); $('in-folder').click(); };
  drop.onclick = () => $('in-files').click();
  drop.onkeydown = (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); $('in-files').click(); } };
  $('in-files').onchange = (e) => startScan([...e.target.files]);
  $('in-folder').onchange = (e) => startScan([...e.target.files]);
  drop.ondragover = (e) => { e.preventDefault(); drop.classList.add('over'); };
  drop.ondragleave = () => drop.classList.remove('over');
  drop.ondrop = async (e) => { e.preventDefault(); drop.classList.remove('over'); startScan(await filesFromDrop(e.dataTransfer)); };
  document.querySelectorAll('[data-sample]').forEach((b) => { b.onclick = () => { $('intro-error').hidden = true; newWorker(); setProgress(0, 'Building a synthetic shoulder…'); worker.postMessage({ type: 'sample', kind: b.dataset.sample }); }; });
  $('btn-analyze').onclick = analyzeSelected;
  $('btn-mr').onclick = () => {
    // the en-face glenoid is read on a sagittal (oblique) slice; bone edges are clearest without fat suppression
    const mrs = scanResult.series.filter((s) => s.modality === 'MR');
    const rank = (s) => (s.plane === 'sagittal' ? 0 : 10) + (/(^|[_\s-])(fs|fat|stir|spair|tirm)/i.test(s.label || '') ? 1 : 0);
    const picked = selectedIds().find((i) => mrs.some((s) => s.id === i));
    const id = picked || (mrs.slice().sort((a, b) => rank(a) - rank(b))[0] || {}).id;
    if (!id) return;
    setProgress(0, 'Opening MRI…');
    worker.postMessage({ type: 'mrSeries', seriesId: id });
  };
  $('btn-new').onclick = () => location.reload();
  document.querySelectorAll('.vbtn').forEach((b) => { b.onclick = () => setView(b.dataset.view); });
  $('sel-shoulder').onchange = (e) => display(Number(e.target.value));
  for (const id of ['s-elev', 's-er', 's-ext']) $(id).addEventListener('input', () => { stopPlay(); sliderPose(); });
  $('btn-play').onclick = () => (play ? stopPlay() : startPlay());
  $('btn-eye').onclick = () => { const on = !viewer.eye; viewer.setEye(on); $('btn-eye').classList.toggle('primary', on); };
  // test hook (read-only): the headless test reads measurements from here
  window.__3dscap = { get result() { return result; }, get viewer() { return viewer; } };
}
init();
