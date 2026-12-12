// Page controller. Heavy work runs in the inline worker; nothing is fetched or sent.
import workerSource from 'worker-source';
import { ShoulderViewer } from './viewer.js';
import { summary, flagsFor, isis, OUTCOMES, REFS, refLabel, MODEL } from '../evidence/model.js';
import { K } from '../shoulder/constants.js';
import { startMr } from './mr.js';
import { measureOutline, glenoid3D } from '../shoulder/glenoid.js';
import { computeTrack } from '../shoulder/track.js';
import { POSTERIOR_NORMS } from '../shoulder/posterior.js';
import { LABRUM_EVIDENCE } from './labrum.js';
import { SCOPE_EVIDENCE } from './scope.js';
import { simulateLatarjet, SCREW, NO_ADJ, rotAxis, mm3 } from '../shoulder/latarjet.js';

const $ = (id) => document.getElementById(id);
const esc = (s) => String(s ?? '').replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const f1 = (v, d = 1) => (Number.isFinite(v) ? v.toFixed(d) : '—');

let worker = null;
let scanResult = null;
let result = null;
let viewer = null;
let current = 0; // index of the displayed shoulder
// Latarjet simulation (per displayed shoulder; recomputed when the options or the glenoid change)
const latOpts = { orient: 'classic', clock: 4, medialMm: 0, remodel: false, adj: { ...NO_ADJ } };
let latAfter = true, latSim = null, latFor = null;
const patient = { age: null, sex: 'male', sport: 'none', level: 'recreational', episodes: 3, months: 3, lax: false, revision: false, approach: 'open', horizon: 'midTerm' };

function newWorker() {
  if (worker) worker.terminate();
  analysing = false; if ($('btn-analyze')) $('btn-analyze').disabled = false;
  worker = new Worker(URL.createObjectURL(new Blob([workerSource], { type: 'text/javascript' })));
  worker.onmessage = onWorker;
  worker.onerror = (e) => { analysing = false; showError(`The analysis stopped unexpectedly (${e.message || 'worker error'}). The scan may be too large for this device's memory.`); };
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
    const checked = cts.length ? s.modality !== 'MR' && cts[0] === s : s.modality === 'MR' && s.supported && (s.numSlices || 0) >= 10 && !/locali|scout|survey/i.test(`${s.label || ''} ${s.description || ''}`);
    lab.innerHTML = `<input type="checkbox" value="${esc(s.id)}" ${checked ? 'checked' : ''} ${s.supported ? '' : 'disabled'}>
      <span>${esc(s.label)} <span class="tag">${esc(s.modality || 'CT')}</span> ${s.orientation && s.orientation !== 'axial' ? `<span class="tag">${esc(s.orientation === 'oblique' && s.plane ? `${s.plane} oblique` : s.orientation)}</span>` : ''}
      ${(s.modality === 'MR' ? s.warnings.filter((w) => !/stepped/.test(w)) : s.warnings).length ? `<span class="muted small"> · ${esc((s.modality === 'MR' ? s.warnings.filter((w) => !/stepped/.test(w)) : s.warnings).join('; '))}</span>` : ''}</span>`;
    list.appendChild(lab);
  });
  $('series-rejected').textContent = res.rejected.length ? `Skipped: ${res.rejected.slice(0, 4).map((r) => `${r.label} (${r.reason})`).join('; ')}${res.rejected.length > 4 ? '…' : ''}` : '';
  $('btn-mr').hidden = !res.series.some((s) => s.modality === 'MR');
  // a study of another joint (seen in practice: a knee MRI dropped in by mistake)
  const other = notShoulder(res.series);
  if (other) $('series-rejected').textContent = `This looks like a ${other} study, not a shoulder — the measurements will not be meaningful. ` + $('series-rejected').textContent;
  $('series').hidden = false;
  // single obvious CT: go straight on
  if (cts.length === 1 && res.series.length === 1) analyzeSelected();
}

function notShoulder(series) {
  const txt = series.map((s) => `${s.description || ''} ${s.bodyPart || ''}`).join(' ').toLowerCase();
  if (/shoulder|schulter|epaule|glen|humer|scap/.test(txt)) return null;
  const m = txt.match(/\b(knee|knie|genou|patell\w*|ptf|menisc\w*|acl|ankle|foot|hip|pelvis|wrist|hand|elbow|lumbar|l-?spine|c-?spine|brain|abdomen)\b/);
  if (!m) return null;
  const w = m[1].replace(/^(patell\w*|ptf|menisc\w*|acl|knie|genou)$/, 'knee').replace(/^(l-?spine|lumbar)$/, 'lumbar spine').replace(/^c-?spine$/, 'cervical spine');
  return w;
}

function selectedIds() { return [...$('series-list').querySelectorAll('input:checked')].map((i) => i.value); }

function analyzeSelected() {
  const ids = selectedIds();
  const ser = ids.map((id) => scanResult.series.find((s) => s.id === id));
  if (!ids.length) { toast('Tick a CT series first.'); return; }
  if (ser.some((s) => s.modality === 'MR')) { startMrAuto(); return; }
  if (ids.length > 2) { toast('Choose at most two series (injured and other side).'); return; }
  // one analysis at a time: a second press (or the automatic start plus a press) would replace the result later
  if (analysing) return;
  analysing = true; $('btn-analyze').disabled = true;
  setProgress(0, 'Starting analysis…');
  worker.postMessage({ type: 'analyze', seriesIds: ids });
}

/** Automatic MRI: every usable MRI series of the study is fused and analysed like a CT. */
function startMrAuto() {
  setProgress(0, 'Reading all MRI series…');
  worker.postMessage({ type: 'mrAuto' });
}

function onWorker(ev) {
  const m = ev.data;
  if (m.type === 'progress') setProgress(m.fraction, m.label);
  else if (m.type === 'scanned') renderSeries(m.result);
  else if (m.type === 'error') {
    analysing = false; $('btn-analyze').disabled = false;
    showError(m.message + (scanResult && scanResult.series.some((x) => x.modality === 'MR') && !scanResult.series.some((x) => x.modality !== 'MR') ? ' You can still measure the MRI by hand: “Mark the rim by hand”.' : ''));
  }
  else if (m.type === 'result') { analysing = false; $('btn-analyze').disabled = false; showResult(m.payload); }
  else if (m.type === 'mr') { $('progress').hidden = true; startMr(m.payload, { onDone: showMrResult }); $('intro').hidden = true; $('mr').hidden = false; document.body.classList.add('app'); }
}

// ───────────── results ─────────────
function showResult(payload) {
  result = payload;
  $('progress').hidden = true;
  $('intro').hidden = true;
  $('results').hidden = false;
  document.body.classList.add('app');
  const d = payload.demographics || {};
  if (Number.isFinite(d.age)) patient.age = d.age;
  if (d.sex) patient.sex = d.sex === 'F' ? 'female' : 'male';
  if (!Number.isFinite(patient.age)) patient.age = 25;
  patient.fromScan = { age: Number.isFinite(d.age), sex: !!d.sex };
  if (!viewer) {
    viewer = new ShoulderViewer({ canvas: $('gl'), labels: $('labels'), legend: $('legend'), hud: $('hud') });
    viewer.onScope = onScope;
    viewer.onPoseDrag = (alpha, gamma, eta) => { stopPlay(); setPoseUI(alpha * 1.5, gamma, eta); };
    viewer.onCircleEdit = (circle) => editCircle(circle);
    viewer.onUserInteract = (kind) => { if (kind === 'arm') stopPlay(); };
    viewer.onGizmoDrag = (h, v) => { const el = $('lat-seat-info'); if (el) el.textContent = gizmoText(h.id, v); };
    viewer.onGizmoCommit = (h, v) => applyGraftGizmo(h.id, v);
  }
  for (const sh of payload.shoulders) if (sh.glenoid && sh.glenoid.circle) sh.glenoid.autoCircle = { c: sh.glenoid.circle.c.slice(), r: sh.glenoid.circle.r };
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
  stopPlay();
  latSim = null; latOpts.adj = { ...NO_ADJ };
  viewer.setShoulder(s, pair);
  viewer.setTrackInfo(trackInfo());
  buildKeyframes(s);
  renderPanel();
  const v = document.querySelector('.vbtn.on').dataset.view;
  setView(v);
  // the glenoid track simulation runs by itself on opening: abduction, external rotation to the end of the track,
  // horizontal extension and back, with the on/off-track read-out live
  if (v === 'track' && !display.played) { display.played = true; setTimeout(() => { if (document.querySelector('.vbtn.on').dataset.view === 'track') startPlay(); }, 600); }
}

/** Track numbers for the read-outs (true track against the other side when both shoulders were scanned). */
function trackInfo() {
  const s = result.shoulders[current];
  const im = imagingInputs();
  const hs = s.humerus.hs;
  const GT = im.GT;
  const status = !hs ? 'none' : hs.hsiMm > GT ? 'off' : GT - hs.hsiMm < K.periTrackMm ? 'peri' : 'on';
  return { status, GT, HSI: hs ? hs.hsiMm : null, dtd: hs ? GT - hs.hsiMm : null };
}

/** The surgeon moved or resized the best-fit circle: re-measure and recompute everything downstream, live. */
function editCircle(circle) {
  const s = result.shoulders[current];
  const g0 = s.glenoid;
  const m = measureOutline(g0.outline, { circle, heightMm: g0.height });
  if (!m.circle) return;
  const m3 = glenoid3D({ ...m, outline: g0.outline }, g0.faceXYZ, g0.rimXYZ, g0.cupXYZ, g0.headRadius);
  s.glenoid = { ...g0, ...m, ...m3 };
  const t = computeTrack(s.glenoid, s.humerus.hs, s.kin);
  s.track = t.track; s.sim = t.sim; s.keyFrames = t.keyFrames;
  if (result.pair && result.pair.injured === current && result.pair.comparison) {
    const cmp = result.pair.comparison;
    cmp.trueDefectWidth = Math.max(0, cmp.contralateralD - s.glenoid.widthAtCentre);
    cmp.trueWidthLossPct = (100 * cmp.trueDefectWidth) / cmp.contralateralD;
    cmp.trueGT = K.trackFactor * cmp.contralateralD - cmp.trueDefectWidth;
  }
  latSim = null;
  viewer.updateGlenoid(s);
  viewer.setTrackInfo(trackInfo());
  if (viewer.view === 'latarjet') ensureLatarjet(true);
  $('btn-circle-reset').hidden = !s.glenoid.circle.manual;
  cancelAnimationFrame(editCircle.raf);
  editCircle.raf = requestAnimationFrame(() => { buildKeyframes(s); renderPanel(); });
}

function setView(v) {
  document.querySelectorAll('.vbtn').forEach((b) => b.classList.toggle('on', b.dataset.view === v));
  $('panel').dataset.tab = v;
  $('track-ui').hidden = v !== 'track' && v !== 'free' && v !== 'latarjet';
  $('lat-ui').hidden = v !== 'latarjet';
  if (v === 'latarjet') ensureLatarjet(false);
  $('enface-ui').hidden = v !== 'enface';
  $('scope-ui').hidden = v !== 'scope';
  $('scope-mask').hidden = v !== 'scope';
  $('viewer').classList.toggle('scope', v === 'scope');
  const s = result && result.shoulders[current];
  $('btn-circle-reset').hidden = !(s && s.glenoid.circle && s.glenoid.circle.manual);
  if (v !== 'track' && v !== 'free' && v !== 'latarjet') stopPlay();
  viewer.setView(v, true);
  if (v === 'track' || v === 'free' || v === 'latarjet') { const p = viewer.pose; setPoseUI(p.alpha * 1.5, p.gamma, p.eta); }
}

// ───────────── tracking controls ─────────────
let analysing = false; // an analysis is running in the worker
let play = null, playGen = 0; // play: 'track' | 'lat' | null; playGen invalidates a replaced loop's timers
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
  play = 'track';
  const gen = ++playGen;
  $('btn-play').textContent = '❚❚ Pause';
  const next = () => {
    if (!play || gen !== playGen) return;
    const [e, r, x, ms] = seq[i];
    i = (i + 1) % seq.length;
    animateTo(e, r, x, ms, () => { if (play && gen === playGen) setTimeout(next, 350); });
  };
  next();
}
function stopPlay() { playGen++; if (play) { play = null; cancelAnimationFrame(animateTo.raf); $('btn-play').textContent = '▶ Play'; $('lat-rom').textContent = '▶ Simulate range of motion'; } }

// ───────────── Latarjet simulation ─────────────
/** Compute (if stale) and show the simulation; force: recompute even if the options did not change. */
function ensureLatarjet(force) {
  const s = result && result.shoulders[current];
  if (!s || !s.glenoid.circle) return null;
  const key = JSON.stringify(latOpts) + current;
  if (force || !latSim || latFor !== key) {
    try { latSim = simulateLatarjet(s, latOpts); latFor = key; } catch (e) { latSim = null; console.error(e); }
  }
  if (latSim) viewer.setLatarjet(latSim, latAfter);
  seatInfo();
  return latSim;
}
function setLatAfter(after) {
  latAfter = after;
  $('lat-before').classList.toggle('on', !after); $('lat-after').classList.toggle('on', after);
  if (latSim) viewer.setLatarjet(latSim, latAfter);
}
/** Automatic range of motion: abduction, external rotation to the end of the track, horizontal extension, repeating,
 * for the state selected (before / after the Latarjet); the toggle switches it live while it plays. */
function startLatRom() {
  const s = result.shoulders[current];
  const erEnd = Math.round(s.kin.erMax);
  const seq = [[0, 0, 0, 900], [90, 0, 0, 1400], [90, erEnd, 0, 2600], [90, erEnd, 30, 1300], [90, erEnd, 0, 900], [90, 0, 0, 1400], [0, 0, 0, 1200]];
  let i = 0;
  play = 'lat';
  const gen = ++playGen;
  $('lat-rom').textContent = '❚❚ Stop';
  const next = () => {
    if (!play || gen !== playGen) return;
    if (i === seq.length) i = 0;
    const [e, r, x, ms] = seq[i++];
    animateTo(e, r, x, ms, () => { if (play && gen === playGen) setTimeout(next, 300); });
  };
  next();
}
const GIZ_WORDS = { dx: ['anterior', 'posterior'], dy: ['superior', 'inferior'], dz: ['lateral (towards the joint)', 'medial'] };
function gizmoText(id, v) {
  if (id[0] === 'd') return `Move ${Math.abs(v).toFixed(1)} mm ${GIZ_WORDS[id][v >= 0 ? 0 : 1]}`;
  return `Turn ${Math.abs(v).toFixed(0)}° about the ${{ rx: 'anterior–posterior', ry: 'superior–inferior (long)', rz: 'lateral–medial' }[id]} axis`;
}
/** A finished handle drag -> the graft adjustment (turns accumulate as a matrix about the graft centre). */
function applyGraftGizmo(id, v) {
  const a = latOpts.adj;
  if (id[0] === 'd') a[id] += v;
  else {
    const axis = { rx: [1, 0, 0], ry: [0, 1, 0], rz: [0, 0, 1] }[id];
    a.R = mm3(rotAxis(axis, v), a.R || [1, 0, 0, 0, 1, 0, 0, 0, 1]);
  }
  ensureLatarjet(true); renderPanel();
}
function seatInfo() {
  const el = $('lat-seat-info');
  if (!el || !latSim) return;
  const st = latSim.plan.seat;
  const step = st.stepMm > 0.25 ? `${f1(st.stepMm)} mm proud` : st.stepMm < -0.25 ? `${f1(-st.stepMm)} mm medial` : 'flush';
  el.textContent = st.method === 'bone' ? `Articular surface ${step} · tilted ${f1(st.tiltDeg, 0)}° onto the neck · ${f1(st.contactPct, 0)}% of the undersurface within 1 mm of bone` : `Articular surface ${step} · seated on the rim (no bone map for this scan)`;
}

function wireLatarjet() {
  $('lat-seat').onclick = () => { latOpts.adj.dx = 0; latOpts.adj.dz = 0; ensureLatarjet(true); renderPanel(); };
  $('lat-reset').onclick = () => { latOpts.adj = { ...NO_ADJ }; ensureLatarjet(true); renderPanel(); };
  $('lat-before').onclick = () => setLatAfter(false); // the movement keeps playing: compare live
  $('lat-after').onclick = () => setLatAfter(true);
  // a running movement (the track view's own autoplay, too) is replaced, not just stopped: only this button's own
  // playback stops on a second press
  $('lat-rom').onclick = () => { if (play === 'lat') stopPlay(); else { stopPlay(); if (viewer.latCam === 'front') cam('back'); startLatRom(); } };
  const cam = (c) => { viewer.latCam = c; $('lat-cam-front').classList.toggle('on', c === 'front'); $('lat-cam-back').classList.toggle('on', c === 'back'); viewer.setView('latarjet', true); };
  $('lat-cam-front').onclick = () => cam('front');
  $('lat-cam-back').onclick = () => cam('back');
  const upd = () => { ensureLatarjet(true); renderPanel(); };
  $('lat-orient').onchange = () => { latOpts.orient = $('lat-orient').value; upd(); };
  $('lat-clock').oninput = () => { const v = +$('lat-clock').value; $('o-lat-clock').textContent = `${clockText(v)} o'clock`; };
  $('lat-clock').onchange = () => { latOpts.clock = +$('lat-clock').value; upd(); };
  $('lat-med').oninput = () => { const v = +$('lat-med').value; $('o-lat-med').textContent = v ? `${v} mm medial` : 'flush'; };
  $('lat-med').onchange = () => { latOpts.medialMm = +$('lat-med').value; upd(); };
  $('lat-remodel').onchange = () => { latOpts.remodel = $('lat-remodel').checked; upd(); };
}
const clockText = (v) => { const h = Math.floor(v), m = Math.round((v - h) * 60); return m ? `${h}:${String(m).padStart(2, '0')}` : `${h}`; };

function romCanvasDraw(cv, rom) {
  const ne = rom.elev.length, ng = rom.er.length, S = 10;
  cv.width = ng * S; cv.height = ne * S;
  const ctx = cv.getContext('2d');
  const col = ['#2f6f4f', '#b8902f', '#c8382c'];
  for (let a = 0; a < ne; a++) for (let b = 0; b < ng; b++) {
    const v = rom.cells[a * ng + b]; // eta = 0 block first
    ctx.fillStyle = col[v]; ctx.fillRect(b * S, (ne - 1 - a) * S, S - 1, S - 1);
  }
  // end of the track (calibrated at 90 deg elevation)
  const x = ((rom.erMax - rom.er[0]) / (rom.er[1] - rom.er[0]) + 0.5) * S;
  ctx.strokeStyle = '#ffffff'; ctx.lineWidth = 2; ctx.setLineDash([4, 3]);
  ctx.beginPath(); ctx.moveTo(x, 0); ctx.lineTo(x, cv.height); ctx.stroke();
  // the 90 deg elevation row
  const r90 = rom.elev.indexOf(90);
  if (r90 >= 0) { ctx.setLineDash([]); ctx.strokeStyle = '#7fe0f5'; ctx.lineWidth = 1.5; ctx.strokeRect(0.75, (ne - 1 - r90) * S + 0.75, cv.width - 1.5, S - 1.5); }
}

/** The two graft screws: estimated lengths measured on the patient's scapula. */
function screwsHtml(p) {
  const sc = p.screws || [];
  if (!sc.length) return '';
  const measured = sc.some((q) => q.measured);
  const len = (q) => (!q.measured ? 'not measured' : q.lengthMm === null ? '<span class="bad">misses the glenoid neck</span>' : `<b>${q.orderMm} mm</b> <span class="sub">(measured ${f1(q.lengthMm)})</span>`);
  const ang = (q) => `${f1(q.faceAngleDeg, 0)}°${q.faceAngleDeg > SCREW.safeAngleDeg ? ' <span class="bad">(&gt; 10°)</span>' : ''}`;
  const rows = sc.map((q) => `<tr><td>${q.name === 'inferior' ? 'Inferior' : 'Superior'} screw</td><td>${len(q)}</td><td>${f1(q.depthMm)} mm · ${ang(q)}</td></tr>`).join('');
  const miss = sc.some((q) => q.measured && q.lengthMm === null), long = sc.some((q) => q.lengthMm !== null && q.lengthMm >= SCREW.longWarnMm);
  const st = p.seat || {};
  const step = !Number.isFinite(st.stepMm) ? '' : st.stepMm > 0.25 ? `${f1(st.stepMm)} mm proud of` : st.stepMm < -0.25 ? `${f1(-st.stepMm)} mm medial to` : 'flush with';
  return `<table class="cmp"><tr><th>Fixation: 2 × ${SCREW.diameterMm}.0 mm cannulated</th><th>Length</th><th>Depth · angle to the face</th></tr>${rows}</table>
    <p class="note">${step ? `Graft surface ${step} the joint surface${st.method === 'bone' ? `; turned ${f1(st.tiltDeg, 0)}° about its long axis so that the undersurface lies on the patient's anterior neck, 1 mm into the decorticated bone (${f1(st.contactPct, 0)}% of the undersurface within 1 mm of bone)` : ''}. ` : ''}Screws ${SCREW.spacingMm} mm apart through the middle of the graft${p.adj && p.adj.R ? ', turned with the graft' : ', parallel to the joint surface'}; ${measured ? `length from the graft's anterior surface to ${SCREW.beyondCortexMm} mm through the posterior glenoid cortex (bicortical), measured along the screw path on this scan and rounded to 2 mm. An estimate: depth gauge in theatre.` : 'lengths need the CT bone map (not available for this study).'} Screws within 10° of the glenoid face stayed clear of the suprascapular nerve in cadavers (Lädermann 2012, PMID 22169736); suprascapular nerve injury was associated with a longer superior screw (41 vs 33.5 mm) and more screw divergence, and single-screw fixation with graft failure (Hendy 2021, PMID 33010440).${miss ? ' <b>A screw path misses the glenoid neck</b>: move the graft towards 3–4 o\'clock or turn it.' : ''}${long ? ` <b>A screw is ${SCREW.longWarnMm} mm or longer</b>: check the posterior exit against the spinoglenoid notch.` : ''}</p>`;
}

function latarjetCard(s) {
  const L = latSim || ensureLatarjet(false);
  if (!L) return `<div class="card"><h3>Latarjet simulation</h3><p class="note">The glenoid could not be measured, so the graft cannot be placed.</p></div>`;
  const lt = s.latarjet || {}, p = L.plan, hs = s.humerus.hs, pre = L.pre, post = L.post;
  const own = !p.generic;
  const word = (P) => (P.status === 'no-lesion' ? 'no Hill-Sachs' : P.status === 'off' ? '<span class="bad">off-track</span>' : P.peri ? 'on-track (near)' : '<span class="good">on-track</span>');
  const eng = (P) => (!hs ? '—' : P.rom.first90 === null ? '<span class="good">none up to 120° ER</span>' : `${P.rom.engagedInRange ? '<span class="bad">' : ''}from ${P.rom.first90}° ER${P.rom.engagedInRange ? '</span>' : ''}`);
  const row = (k, a, b) => `<tr><td>${k}</td><td>${a}</td><td>${b}</td></tr>`;
  let verdict = '';
  if (hs) {
    if (pre.status === 'off' && post.status !== 'off') verdict = `<p class="note"><b>The graft converts this off-track lesion to on-track</b>: the glenoid track grows from ${f1(pre.GT)} to ${f1(post.GT)} mm against a Hill-Sachs interval of ${f1(hs.hsiMm)} mm${post.peri ? ' — but it stays near-track (less than 8–10 mm to spare)' : ''}.</p>`;
    else if (post.status === 'off') verdict = `<p class="warnings"><b>Still off-track after the graft</b> by ${f1(hs.hsiMm - post.GT)} mm (glenoid track ${f1(post.GT)} mm, Hill-Sachs interval ${f1(hs.hsiMm)} mm). The bony effect alone does not cover this lesion; large bipolar defects may need the Hill-Sachs addressed as well (remplissage added to the Latarjet), or a larger bone block (Calvo 2023, PMID 36943508). The conjoint-tendon sling, not modelled here, adds stability at the end of range.</p>`;
    else verdict = `<p class="note">On-track before and after; the graft adds ${f1(post.GT - pre.GT)} mm of glenoid track (${f1(pre.GT - hs.hsiMm)} → ${f1(post.GT - hs.hsiMm)} mm to spare).</p>`;
  } else verdict = `<p class="note">No Hill-Sachs lesion: the graft restores the glenoid width (${f1(pre.width)} → ${f1(post.width)} mm).</p>`;
  return `<div class="card"><h3>Latarjet simulation <span class="tier D">model</span></h3>
    <p class="note">${own ? `The patient's own coracoid, found on the scan and cut at the knee in a near-coronal plane, ~${f1(lt.plannedLengthMm, 0)} mm from the tip on the CT (the usual osteotomy just anterior of the coracoclavicular ligaments, grafts ~25 mm on bone; Sahu 2019, PMID 30509610): <b>${f1(lt.lengthMm)} × ${f1(lt.widthMm)} × ${f1(lt.thicknessMm)} mm</b> (length × width × thickness at the bone threshold; dry-bone means 23.9 × 13.6 × 8.7 mm, Boutsiadis 2020, PMID 32185534).` : `<b>The coracoid was not found on this scan</b> (${esc((lt.notes || []).join(' ') || 'outside the field of view')}): an average graft of 25 × 14 × 10 mm is used instead.`}
    ${p.orient === 'classic' ? 'Classic orientation: the undersurface on the decorticated anterior neck, the lateral surface articular, the long axis parallel to the joint line, flush.' : 'Congruent-arc orientation: turned 90° so that the undersurface — whose curvature matches the native glenoid (Armitage 2011, PMID 21924857) — is articular, the long axis parallel to the joint line; it reconstructs larger defects (classic ~28%, congruent-arc ~46% of the glenoid width; Gregori 2020, PMID 31940885).'} Centred at ${clockText(p.clock)} o'clock${p.medialMm ? `, ${f1(p.medialMm, 1)} mm medial to the surface` : ', flush'}; in series, 90% of grafts lie below the equator and 93% flush (Boileau 2014, PMID 24942959).</p>
    <table class="cmp"><tr><th></th><th>Before</th><th>After</th></tr>
      ${row('Glenoid width at the circle centre', `${f1(pre.width)} mm (${f1((100 * pre.width) / s.glenoid.D, 0)}%)`, `${f1(post.width)} mm (${f1(post.restoredPct, 0)}%)`)}
      ${row('Bone loss (width)', `${f1(pre.lossPct)}%`, `${f1(post.lossPct)}%`)}
      ${row('Glenoid track', `${f1(pre.GT)} mm`, `${f1(post.GT)} mm`)}
      ${hs ? row('Hill-Sachs interval', `${f1(hs.hsiMm)} mm`, `${f1(hs.hsiMm)} mm`) : ''}
      ${hs ? row('Track status', word(pre), word(post)) : ''}
      ${hs ? row('Engagement at 90° elevation', eng(pre), eng(post)) : ''}
    </table>
    ${verdict}
    ${screwsHtml(p)}
    ${hs ? `<div class="romwrap"><figure><canvas id="rom-pre"></canvas><figcaption>Before</figcaption></figure><figure><canvas id="rom-post"></canvas><figcaption>After</figcaption></figure></div>
    <p class="note">Range-of-motion maps: external rotation 0–120° left to right, elevation 0° (bottom) to 120° (top), horizontal extension 0°. <span data-s="color:#e46a5e">Red</span> = the anterior rim catches the lesion, <span data-s="color:#d4aa4a">amber</span> = rim at its edge, green = clear. Dashed line: end of the track (calibrated at 90° elevation, outlined row). “Simulate range of motion” plays the movement; switch Before / After while it plays.</p>` : ''}
    <details class="refs"><summary>How it is modelled, and what is not</summary><ul>
      <li>The reconstructed outline is the native outline joined with the graft's footprint at the articular level; the track uses the native circle (0.83 × D − d, with the graft's overhang counted as negative d).${p.remodel ? ' Remodelling: the overhang beyond 114% of the native diameter is removed.' : ''} After arthroscopic Latarjet the glenoid measured 123% of native at 6 weeks and 114% at 2 years, and off-track lesions stayed on-track (Plath 2018, PMID 28952782).</li>
      <li>Engagement uses the native rim moved medially on the head by the gain in glenoid track, so the map agrees with the track formula.</li>
      <li>Not modelled: the conjoint-tendon sling, which gave ~76% of the stability at the end of range in cadavers (Yamamoto 2013, PMID 23925743) — the real shoulder is more stable than this bony model; capsular repair; external-rotation loss (mean 0.8° after Latarjet in a meta-analysis, Gonzalez-Morgado 2025, PMID 39797560).</li>
      <li>Classic and congruent-arc grafts both restored stability in cadavers with a 30% defect (Boons 2013, PMID 23290180).</li>
    </ul></details></div>`;
}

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
  let html = summaryCard(s, im, status, cmp);
  const blCls = (v) => (v >= K.latarjetPct ? 'bad' : v >= K.subcriticalPct ? 'warn' : 'ok');
  const sec = (tabs, h) => `<section data-for="${tabs}">${h}</section>`;
  html += sec('posterior', posteriorVerdict(s));
  html += `<section data-for="track enface hs free scope"><div class="verdict ${status}"><div class="big">${words[status]}</div>
    <div>${hs ? `HSI ${f1(hs.hsiMm)} mm vs glenoid track ${f1(GT)} mm — distance to dislocation ${f1(GT - hs.hsiMm)} mm` : `Glenoid track ${f1(GT)} mm`}</div>
    <div>Glenoid bone loss <b>${f1(im.gbl)}%</b> ${cmp ? '(true loss, against the other side)' : '(best-fit circle, width)'}</div>
    ${g.implausible ? '<div class="note bad">Unreliable: the traced glenoid does not look like a whole glenoid — see “Check” below and the en-face view.</div>' : ''}
    ${isOther ? '<div class="note">This is the other (uninjured) side, shown for comparison.</div>' : ''}
    ${posteriorHeadline(s)}
    ${result.meta && result.meta.source === 'synthetic' ? '<div class="note">Synthetic computer-generated shoulder — known geometry, for demonstration.</div>' : ''}</div></section>`;
  // glenoid
  html += `<section data-for="enface free"><div class="card"><h3>Glenoid (en face, humerus removed)</h3><div class="m-list">
    ${m('Bone loss — width (d / D)', `${f1(g.boneLossWidthPct)}%`, blCls(g.boneLossWidthPct), 'Sugaya/Huysmans: defect width on the horizontal diameter of the best-fit circle')}
    ${m('Bone loss — area', `${f1(g.boneLossAreaPct)}%`, blCls(g.boneLossAreaPct), 'share of the best-fit circle not covered by bone (anterior half)')}
    ${m('3D surface loss', `${f1(g.surface3dLossPct)}%`, blCls(g.surface3dLossPct), 'missing share of the circle measured on the curved articular surface (3D), not its flat projection — the 2D circle methods read higher (9.4% vs 14.3% in the same shoulders, PMID 34159213)')}
    ${m('Bony shoulder stability ratio (AP)', `${f1(g.bssrAP)}%`, Number.isFinite(g.bssrAP) && g.bssrAP < 29.3 ? 'warn' : '', `3D concavity: depth ${f1(g.concavityDepthAP)} mm under the rim-to-rim line, head radius ${f1(s.head.radius)} mm. Healthy 31 ± 7.5% (Moroder 2015); below 29.3% predicted failure of arthroscopic Bankart repair (AUC 0.84, PMID 37853648)`)}
    ${m('Best-fit circle diameter D', `${f1(g.D)} mm`, Number.isFinite(g.D / g.height) && g.D / g.height > 0.84 ? 'warn' : '', `${g.circle && g.circle.manual ? '<b>set by hand</b> · ' : ''}D / height ${f1(g.D / g.height, 2)} (normal glenoids ≈ 0.68–0.77: 2r = 0.768 × height − 1.2 mm, PMID 38302596)${g.circle && !g.circle.manual ? ` · fit residual ${f1(g.circle.rms, 2)} mm` : ''}. Drag the circle in the en-face view to adjust it.`)}
    ${m('Defect width d', `${f1(g.defectWidth)} mm`)}
    ${m('Glenoid height', `${f1(g.height)} mm`)}
    ${m('Width at the circle centre', `${f1(g.widthAtCentre)} mm`)}
    ${expectedWidthRow(g)}
    ${m('Head–glenoid gap (closest)', `${f1(g.headToFaceMm)} mm`, '', 'joint space at the bone threshold')}
    ${g.stepOff ? m('Stepped-off (malunited) rim fragment', `${f1(g.stepOff.areaMm2, 0)} mm² en face`, 'warn', `bone fused to the rim but sitting ${f1(g.stepOff.meanSinkMm)} mm below the articular concavity (on a shelf or beyond a fracture cleft): it cannot carry the head, so it is excluded from the glenoid and counted as bone loss. Counted as glenoid, the loss would read ${f1(g.stepOff.before.boneLossWidthPct)}% (width). Shown orange in the 3D views.`) : ''}
    ${s.fragments.length ? m('Separate bone fragment(s) at the anterior rim', s.fragments.map((f) => `${Math.round(f.volumeMm3)} mm³`).join(', '), 'warn', 'possible bony Bankart fragment — not counted as glenoid') : ''}
  </div></div></section>`;
  if (cmp) {
    html += `<section data-for="enface free"><div class="card"><h3>Against the other side</h3><div class="m-list">
      ${m('True bone loss — width', `${f1(cmp.trueWidthLossPct)}%`, blCls(cmp.trueWidthLossPct), 'other side\'s best-fit diameter vs remaining width at the circle centre')}
      ${m('True bone loss — area', `${f1(cmp.trueAreaLossPct)}%`, blCls(cmp.trueAreaLossPct), 'other side\'s glenoid, mirrored and registered on the posterior-inferior rim')}
      ${m('Other side best-fit diameter', `${f1(cmp.contralateralD)} mm`)}
      ${m('Glenoid track (with the other side\'s D)', `${f1(cmp.trueGT)} mm`)}
      ${m('Height difference', `${f1(cmp.heightDiff)} mm`)}
    </div></div></section>`;
  }
  // Hill-Sachs
  if (hs) {
    html += `<section data-for="hs track free"><div class="card"><h3>Hill-Sachs lesion${hs.grade === 'possible' ? ' <span class="cert">possible</span>' : ''}</h3>
      ${hs.grade === 'possible' ? `<p class="warnings">Shallow depression (${f1(hs.depthMm)} mm): a small Hill-Sachs lesion or the normal bare-area sulcus — check the Hill-Sachs view.</p>` : ''}<div class="m-list">
      ${m('Hill-Sachs interval (HSI)', `${f1(hs.hsiMm)} mm`, status === 'off' ? 'bad' : '', 'lesion width + bone bridge, from its medial margin to the cuff footprint, across the posterior head')}
      ${m('Width (across the head)', `${f1(hs.widthOmegaMm)} mm`)}
      ${m('Bone bridge', `${f1(hs.bridgeMm)} mm`)}
      ${m('Depth', `${f1(hs.depthMm)} mm`, '', `${f1(hs.depthPctRadius, 0)}% of the head radius`)}
      ${m('Length × breadth', `${f1(hs.lengthMm)} × ${f1(hs.widthMm)} mm`)}
      ${m('Volume', `${f1(hs.volumeMm3 / 1000, 2)} cm³`)}
      ${m('Long axis to humeral shaft', `${f1(hs.orientationDeg, 0)}°`)}
      ${m('Humeral head radius', `${f1(s.head.radius)} mm`, '', `sphere fit residual ${f1(s.head.rms, 2)} mm`)}
    </div></div></section>`;
  } else {
    html += `<section data-for="hs track free"><div class="card"><h3>Hill-Sachs lesion</h3><p class="note">No depression of the humeral head deeper than ${f1(s.humerus.tau)} mm below its best-fit sphere was found on the articular surface.</p></div></section>`;
  }
  // track + simulation
  const sim = s.sim;
  html += `<section data-for="track free"><div class="card"><h3>Glenoid track</h3><div class="m-list">
    ${m('Glenoid track GT = 0.83 D − d', `${f1(GT)} mm`)}
    ${hs ? m('HSI', `${f1(hs.hsiMm)} mm`) : ''}
    ${hs ? m('Distance to dislocation (GT − HSI)', `${f1(GT - hs.hsiMm)} mm`, status === 'off' ? 'bad' : status === 'peri' ? 'warn' : 'ok', `near-track below 8–10 mm (Li 2021; Barrow 2022); HSI/GT ${f1(hs.hsiMm / GT, 2)}${hs.hsiMm / GT >= K.peripheralTrackRatio ? ' — peripheral-track (≥ 0.75, Yamamoto 2020)' : ''}`) : ''}
    ${hs ? m('Engagement in the simulation', sim.onset !== null ? `from ${Math.round(sim.onset)}° ER at 90° elevation` : 'none up to 150° ER', sim.engagesWithinTrack ? 'bad' : 'ok', `end of the track at ${Math.round(sim.erMax)}° ER${sim.erCalibrated ? ' (calibrated to GT)' : ' (default)'}`) : ''}
  </div>
  ${hs && sim.engagesWithinTrack && status !== 'off' ? `<p class="warnings">The formula calls this lesion on-track, but in 3D part of the anterior rim reaches the lesion before the end of the track (the lesion is oblique to the track). Treat it as near-track.</p>` : ''}
  ${hs && !sim.engagesWithinTrack && status === 'off' ? `<p class="note">Off-track by the formula; in the simulation the rim reaches the lesion only beyond the calibrated end of the track.</p>` : ''}<p class="note">The animation (Tracking view) turns the humerus about its head centre; "end of the track" is the rotation at which the anterior rim sits one glenoid track from the cuff footprint, so the simulation agrees with the formula by construction — what it adds is where and in which position the rim meets the lesion.</p></div></section>`;
  html += sec('posterior free', posteriorCard(s));
  html += sec('track enface hs free', outcomesCard(im));
  html += sec('scope', scopeCard());
  html += sec('latarjet', latarjetCard(s));
  if (s.labrum !== undefined && s.source === 'mri') html += sec('enface free scope', labrumCard(s.labrum));
  const warns = [...(s.warnings || []), ...(result.warnings || [])];
  if (warns.length) html += sec('track enface hs free posterior', `<div class="card"><h3>Check</h3><div class="warnings">${warns.map((w) => `<p>• ${esc(w)}</p>`).join('')}</div></div>`);
  html += `<section data-for="free enface"><div class="card"><h3>Method</h3><p class="note">Bone threshold ${s.threshold} HU, working voxel ${f1(s.voxel, 2)} mm. ${s.humerus.shaft.reliable ? '' : 'Shaft axis estimated from a short segment. '}Glenoid en-face plane from the rim; superior axis from the best-fit circle centre to the supraglenoid apex; circle fitted to the posterior and inferior rim of the inferior two-thirds. ${cmp ? 'True loss uses the other side as the template.' : 'With a scan of both shoulders, true loss against the other side is reported.'}</p></div></section>`;
  $('panel').innerHTML = html;
  applyStyles($('panel'));
  wireOutcomeForm();
  if (latSim && s.humerus.hs && $('rom-pre')) { romCanvasDraw($('rom-pre'), latSim.pre.rom); romCanvasDraw($('rom-post'), latSim.post.rom); }
  if (s.labrum && s.source === 'mri') wireLabrum(s.labrum, () => { renderPanel(); if (viewer && viewer.scope) { viewer.scope.dispose(); viewer.scope = null; if (viewer.view === 'scope') viewer.setView('scope', true); } });
}

// ───────────── simulated arthroscopy ─────────────
function scopeInfo(sc) {
  const i = sc.info();
  $('scope-info').textContent = `Pump ${SCOPE_EVIDENCE.pumpMmHg} mmHg: the joint opens ${f1(i.distensionMm)} mm until the capsule is taut (capsule strain ${f1(i.strainPct, 2)}%), ${f1(i.volumeMl)} ml${i.tractionMm ? `, + ${f1(i.tractionMm, 0)} mm arm traction` : ''} · ${i.portal === 'as' ? 'anterosuperior' : 'posterior'} portal, tip ${f1(i.depthMm)} mm in`;
}
function onScope(sc) { scopeInfo(sc); $('scope-arm').value = sc.arm.mode; $('s-scope-er').value = sc.arm.er; $('o-scope-er').textContent = `${sc.arm.er}°`; }
function wireScope() {
  document.querySelectorAll('[data-scope]').forEach((b) => { b.onclick = () => { const sc = viewer.scope; if (!sc) return; sc.preset(b.dataset.scope); onScope(sc); }; });
  $('scope-arm').onchange = () => { const sc = viewer.scope; if (sc) { sc.setArm($('scope-arm').value, +$('s-scope-er').value); scopeInfo(sc); } };
  $('s-scope-er').oninput = () => { const sc = viewer.scope; $('o-scope-er').textContent = `${$('s-scope-er').value}°`; if (sc) { if (sc.arm.mode === 'side') $('scope-arm').value = 'aber'; sc.setArm('aber', +$('s-scope-er').value); scopeInfo(sc); } };
  const rebuild = () => { viewer.scopeOpts = { volumeMl: +$('scope-cap').value, traction: +$('s-scope-tr').value }; if (viewer.scope) { viewer.scope.dispose(); viewer.scope = null; } viewer.setView('scope', true); };
  $('scope-cap').onchange = rebuild;
  $('s-scope-tr').oninput = () => { $('o-scope-tr').textContent = `${$('s-scope-tr').value} mm`; };
  $('s-scope-tr').onchange = rebuild;
  $('scope-labels').onchange = () => { if (viewer.scope) viewer.scope.setLabels($('scope-labels').checked); };
  $('viewer').addEventListener('wheel', () => { if (viewer && viewer.scope && viewer.view === 'scope') scopeInfo(viewer.scope); }, { passive: true });
}

function scopeCard() {
  return `<div class="card"><h3>Simulated arthroscopy</h3><p class="note">The bones, the glenoid rim and the Hill-Sachs lesion come from this scan. The articular cartilage, labrum, biceps, rotator cuff and capsule are <b>modelled</b>, because CT does not show soft tissue (on MRI they are not yet segmented). A torn labrum appears only where an MRI showed it. The bare spot is drawn at the centre of the best-fit circle.</p>
  <p class="note"><b>Distension.</b> The capsule is flexible but barely elastic: its modulus is about 62 MPa (Smeets 2017, PMID 28359668), so a 50 mmHg pump stretches it by only about 0.2%. It is modelled as bands from the glenoid neck to the humeral neck that cannot stretch, along or around the joint, slackest in the axillary pouch. The fluid lifts the head off the glenoid until the first band is taut. On top of that, arm traction (default 6 mm, adjustable) opens the joint further, as in the lateral decubitus position used for instability surgery (Meta 2024, PMID 39479048), so that the labrum is not hidden behind the head. The slack is set so that the joint holds the arthrographic volume: 23 ml in controls, 30 ml in instability (Güçlü 2024, PMID 39336549). A lax capsule lets the joint open further, which is the drive-through sign.</p>
  <p class="note"><b>Appearance.</b> Cartilage, synovium, labrum and exposed bone are coloured to match open-licence (CC-BY 4.0) arthroscopic photographs of Bankart, SLAP and Hill-Sachs lesions (Hantes &amp; Raoulis 2017, Open Orthop J, PMC5366393). The light sits at the tip of the 30° scope and falls off with distance, as in a real scope.</p>
  <p class="note"><b>Engagement.</b> At 90° abduction, turn the external rotation slider to watch the lesion pass the anterior rim. This is the arthroscopic engagement test, with a posterior-portal view.</p></div>`;
}

/** Overall summary at the top of the right column: the findings in a few lines and the published treatment pathway. */
function summaryCard(s, im, status, cmp) {
  const g = s.glenoid, hs = s.humerus.hs, pm = s.posterior, rh = s.humerus.reverseHs;
  const li = (cls, t) => `<li class="${cls}">${t}</li>`;
  const items = [];
  if (s.source === 'mri') items.push(li('', `From MRI (${(s.mri && s.mri.series.length) || 'all'} series fused, bone segmented automatically) — bone edges are about ±1 mm less sharp than on CT`));
  if (g.implausible) items.push(li('bad', 'Glenoid trace unreliable — check the en-face view before using any number'));
  if (s.labrum && s.labrum.cells) {
    const torn = s.labrum.cells.filter((c) => (s.labrum.marks || {})[c.hour] === 'tear').map((c) => c.hour);
    const hint = s.labrum.cells.filter((c) => c.flag).map((c) => c.hour);
    if (torn.length) items.push(li('bad', `Labral tear (your reading) at ${clockSpan(torn)} o'clock`));
    else if (hint.length) items.push(li('warn', `Possible labral fluid signal at ${clockSpan(hint)} o'clock (automatic hint — confirm on the clock face)`));
  }
  const gbl = im.gbl;
  const sev = gbl >= K.latarjetPct ? 'critical' : gbl >= K.subcriticalPct ? 'subcritical' : 'minor';
  items.push(li(gbl >= K.latarjetPct ? 'bad' : gbl >= K.subcriticalPct ? 'warn' : 'ok', `Glenoid bone loss <b>${f1(gbl)}%</b>${cmp ? ' (true, against the other side)' : ''} — ${sev}${Number.isFinite(g.surface3dLossPct) ? `; 3D surface ${f1(g.surface3dLossPct)}%` : ''}`));
  items.push(hs ? li(status === 'off' ? 'bad' : status === 'peri' ? 'warn' : 'ok', `Hill-Sachs ${f1(hs.widthOmegaMm)} mm wide, ${f1(hs.depthMm)} mm deep — <b>${status === 'off' ? 'off-track' : status === 'peri' ? 'on-track, near-track' : 'on-track'}</b> (${f1(im.GT - hs.hsiMm)} mm to spare)`) : li('ok', 'No Hill-Sachs lesion'));
  if (hs && status === 'off') {
    const L = ensureLatarjet(false);
    if (L) items.push(li(L.post.status === 'off' ? 'warn' : 'ok', `Simulated Latarjet (${L.plan.orient === 'classic' ? 'classic' : 'congruent-arc'}${L.plan.generic ? ', average graft' : ", patient's coracoid"}): glenoid track ${f1(L.pre.GT)} → ${f1(L.post.GT)} mm — ${L.post.status === 'off' ? `still off-track by ${f1(hs.hsiMm - L.post.GT)} mm` : 'on-track'} (see the Latarjet tab)`));
  }
  if (Number.isFinite(g.bssrAP) && g.bssrAP < 29.3) items.push(li('warn', `Shallow glenoid concavity (stability ratio ${f1(g.bssrAP)}%)`));
  const core = pm && pm.flags ? pm.flags.filter((k) => ['version', 'pah', 'pac', 'shsi', 'pgbl'].includes(k)) : [];
  if (pm && pm.frame) {
    const { gl: pg, ac: pa } = posteriorGrades(pm);
    const w = ['', 'mild', 'marked'];
    const parts = [pg.level ? `${w[pg.level]} glenoid` : '', pa.level ? `${w[pa.level]} acromial` : ''].filter(Boolean);
    if (core.length >= 2 || rh) items.push(li('bad', `Posterior instability pattern${parts.length ? `: ${parts.join(' and ')} malalignment` : ''}${rh ? ' with a reverse Hill-Sachs' : ''}`));
    else if (parts.length) items.push(li(pg.level === 2 || pa.level === 2 ? 'warn' : 'ok', `Scapula: ${parts.join(' and ')} malalignment (posterior-instability risk factor)`));
    else items.push(li('ok', 'Scapular morphology within normal limits for posterior instability'));
  } else if (rh) items.push(li('bad', 'Reverse Hill-Sachs lesion'));
  if (s.fragments && s.fragments.length) items.push(li('warn', 'Separate anterior rim fragment — possible bony Bankart'));
  if (g.stepOff && g.stepOff.areaMm2 >= 15) items.push(li('warn', `Malunited rim fragment ${f1(g.stepOff.meanSinkMm)} mm below the glenoid concavity (${f1(g.stepOff.areaMm2, 0)} mm²) — not articular, counted as bone loss (${f1(g.stepOff.before.boneLossWidthPct)}% if it were counted as glenoid)`));
  const plan = gbl >= 25 ? 'glenoid bone loss ≥ 25% → bony reconstruction (Latarjet)' : status === 'off' ? 'off-track with &lt; 25% loss → Bankart + remplissage' : hs ? 'on-track with &lt; 25% loss → arthroscopic Bankart repair' : '&lt; 25% loss, no Hill-Sachs → arthroscopic Bankart repair';
  return `<div class="summary"><h3>Summary</h3><ul>${items.join('')}</ul><div class="plan">Published pathway (Di Giacomo 2014): ${plan}. Subcritical loss (≥ 13.5%) and near-track lesions fare worse after Bankart alone — see the outcome estimate.</div></div>`;
}

/**
 * Posterior-instability summary (replaces the on/off-track box in the Posterior instability tab): glenoid and acromial
 * malalignment and their severity, head centring and posterior bone loss. Severity bands: Beeler 2021 normal values
 * (PMID 33681835); "marked" = at or beyond the malalignment Hochreiter 2026 built into cadaver shoulders (mean + 1 SD
 * of Walch B1 shoulders: glenoid −15° version / 85° inclination; acromion PAH 25–29 mm, PAC 50–55°, SAT 80°), which
 * raised posterior translation by ~29% (glenoid), ~31% (acromion) and ~54% combined (PMID 41649027).
 */
export function posteriorGrades(pm) {
  const fin = Number.isFinite;
  const gl = { level: 0, bits: [] }, ac = { level: 0, bits: [] };
  if (fin(pm.version)) {
    const v = pm.version; // negative = retroversion
    const l = v <= -15 ? 2 : v < -9.8 ? 1 : 0; // -9.8 = 1 SD beyond the normal mean (-4.9 ± 4.9)
    if (l) gl.bits.push(`retroversion ${f1(-v)}°`);
    gl.level = Math.max(gl.level, l);
  }
  if (fin(pm.inclination)) {
    const i = pm.inclination;
    const l = i >= 88 ? 2 : i > 84 ? 1 : 0; // 84 = mean + 1 SD (79.6 ± 4.3); 85 was the tested malalignment
    if (l) gl.bits.push(`downward tilt (inclination ${f1(i)}°)`);
    gl.level = Math.max(gl.level, l);
  }
  if (fin(pm.pah)) { const l = pm.pah >= 25 ? 2 : pm.pah > 20.4 ? 1 : 0; if (l) ac.bits.push(`high (PAH ${f1(pm.pah)} mm)`); ac.level = Math.max(ac.level, l); }
  if (fin(pm.pac)) { const l = pm.pac <= 50 ? 2 : pm.pac < 55.4 ? 1 : 0; if (l) ac.bits.push(`short posteriorly (PAC ${f1(pm.pac)}°)`); ac.level = Math.max(ac.level, l); }
  if (fin(pm.sat)) { const l = pm.sat >= 75 ? 2 : pm.sat > 63.3 ? 1 : 0; if (l) ac.bits.push(`flat (tilt ${f1(pm.sat)}°)`); ac.level = Math.max(ac.level, l); }
  // two abnormal acromial measures together count as marked (the "high and flat" acromion)
  if (ac.bits.length >= 2) ac.level = 2;
  return { gl, ac };
}

function posteriorVerdict(s) {
  const pm = s.posterior, rh = s.humerus.reverseHs;
  if (!pm || !pm.frame) return `<div class="verdict none"><div class="big">Posterior instability</div><div>${esc((pm && pm.notes || []).join(' ') || 'The scapular morphology could not be measured on this scan.')}</div></div>`;
  const { gl, ac } = posteriorGrades(pm);
  const word = ['none', 'mild', 'marked'];
  const both = gl.level && ac.level;
  const worst = Math.max(gl.level, ac.level);
  const sub = Number.isFinite(pm.shsi) && pm.shsi >= 61, subG = Number.isFinite(pm.ghsi) && pm.ghsi > 55;
  const pbl = Number.isFinite(pm.pgbl) && pm.pgbl > 11;
  const cls = both || (worst === 2 && (sub || subG)) ? 'off' : worst === 2 || sub || subG || pbl || rh ? 'peri' : worst ? 'peri' : 'on';
  const head = both ? 'Combined glenoid and acromial malalignment' : gl.level ? 'Glenoid malalignment' : ac.level ? 'Acromial malalignment' : 'No scapular malalignment';
  const sev = both ? (gl.level === 2 && ac.level === 2 ? 'marked' : gl.level === 2 || ac.level === 2 ? 'marked on one side' : 'mild') : worst ? word[worst] : '';
  const li = (c, t) => `<div class="${c}">${t}</div>`;
  let h = `<div class="verdict ${cls}"><div class="big">${head}${sev ? ` — ${sev}` : ''}</div>`;
  h += li('', `<b>Glenoid:</b> ${gl.level ? `${word[gl.level]} — ${gl.bits.join(', ')}` : `aligned (version ${f1(pm.version)}°, inclination ${f1(pm.inclination)}°)`}`);
  h += li('', `<b>Acromion:</b> ${ac.level ? `${word[ac.level]} — ${ac.bits.join(', ')}` : Number.isFinite(pm.pah) ? `normal (PAH ${f1(pm.pah)} mm, PAC ${f1(pm.pac)}°, tilt ${f1(pm.sat)}°)` : 'not measured (acromion not found in the scan)'}`);
  h += li('', `<b>Head centring:</b> ${sub || subG ? `<b>posteriorly decentred</b> (scapulohumeral ${f1(pm.shsi)}%, glenohumeral ${f1(pm.ghsi)}%) — static posterior subluxation pattern` : `centred (scapulohumeral ${f1(pm.shsi)}%, glenohumeral ${f1(pm.ghsi)}%)`}`);
  if (Number.isFinite(pm.pgbl)) h += li('', `<b>Posterior glenoid bone loss:</b> ${f1(pm.pgbl)}%${pbl ? ' — above 11%, where isolated posterior labral repair fails more often' : ''}`);
  if (rh) h += li('', `<b>Reverse Hill-Sachs:</b> ${f1(rh.articularPct, 0)}% of the articular surface`);
  const exp = both ? 'In a cadaver shoulder simulator, combined malalignment translated the head posteriorly by ~54% of the glenoid width during elevation, against ~29% for the glenoid and ~31% for the acromion alone; only correcting both restored centring (glenoid correction + posterior acromial bone graft left ~20%).'
    : gl.level ? 'In a cadaver shoulder simulator, glenoid malalignment alone (−15° version, 85° inclination) translated the head posteriorly by ~29% of the glenoid width during elevation.'
      : ac.level ? 'In a cadaver shoulder simulator, a high, flat acromion alone translated the head posteriorly by ~31% of the glenoid width during elevation; a posterior acromial bone graft reduced it.'
        : 'Glenoid and acromion within the published normal ranges: scapular morphology does not explain posterior instability here.';
  h += `<div class="note">${exp} Detaching the posterior labrum alone added ~1% (Hochreiter 2026, PMID 41649027). Mild = beyond 1 SD of normal (Beeler 2021); marked = at or beyond the tested malalignment. Automated angles carry about ±8° uncertainty.</div></div>`;
  return h;
}

/** One line for the headline when the scapular morphology points to posterior instability. */
function posteriorHeadline(s) {
  const pm = s.posterior;
  if (!pm || !pm.frame) return '';
  const core = (pm.flags || []).filter((k) => ['version', 'pah', 'pac', 'shsi', 'pgbl'].includes(k));
  const rh = s.humerus.reverseHs;
  if (core.length < 2 && !rh) return '';
  const bits = [];
  if (core.includes('version')) bits.push(`retroversion ${f1(-pm.version)}°`);
  if (core.includes('pah')) bits.push(`high posterior acromion (${f1(pm.pah)} mm)`);
  if (core.includes('pac')) bits.push(`low posterior coverage (${f1(pm.pac)}°)`);
  if (core.includes('shsi')) bits.push(`posteriorly decentred head (${f1(pm.shsi)}%)`);
  if (core.includes('pgbl')) bits.push(`posterior glenoid bone loss ${f1(pm.pgbl)}%`);
  if (rh) bits.push(`reverse Hill-Sachs ${f1(rh.articularPct, 0)}% of the head`);
  return `<div class="note bad">Posterior instability pattern: ${bits.join(', ')} — see the Posterior instability view.</div>`;
}

function posteriorCard(s) {
  const pm = s.posterior;
  if (!pm) return '';
  if (!pm.frame) return `<div class="card"><h3>Posterior instability morphology</h3><p class="note">${esc((pm.notes || []).join(' ') || 'Not measured.')}</p></div>`;
  const rows = ['version', 'inclination', 'pah', 'pac', 'sat', 'csa', 'ghsi', 'shsi', 'pgbl'];
  const flagged = (pm.flags || []).filter((k) => rows.includes(k));
  const core = flagged.filter((k) => ['version', 'pah', 'pac', 'shsi', 'pgbl'].includes(k));
  let html = `<div class="card"><h3>Posterior instability morphology <span class="faint small">(Gerber / Balgrist 3D)</span></h3>`;
  html += `<p class="${core.length >= 2 ? 'warnings' : 'note'}">${core.length >= 2 ? `<b>${core.length} of the key posterior-instability markers are outside the normal range</b> (${core.map((k) => POSTERIOR_NORMS[k].label.replace(/ \(.*\)/, '')).join(', ')}): a scapular morphology that predisposes to posterior instability.` : flagged.length ? `${flagged.length} measure${flagged.length > 1 ? 's' : ''} outside the normal range (${flagged.map((k) => POSTERIOR_NORMS[k].label.replace(/ \(.*\)/, '')).join(', ')}).` : 'All measures within the published normal ranges.'} Open the <b>Posterior instability</b> view to see the scapular axis and acromion.</p><div class="m-list">`;
  for (const k of rows) {
    const nm = POSTERIOR_NORMS[k], v = pm[k];
    if (!Number.isFinite(v)) continue;
    const bad = nm.abnormal(v);
    html += m(nm.label, `${f1(v)}${nm.unit === '%' ? '%' : nm.unit === '°' ? '°' : ' mm'}`, bad ? 'bad' : 'ok', `normal ${nm.normal[0]} ± ${nm.normal[1]}${nm.unit === 'mm' ? ' mm' : nm.unit}; posterior instability ≈ ${nm.instab}${nm.unit === 'mm' ? ' mm' : nm.unit}${bad ? ` — <b>${esc(nm.abnormalText)}</b>` : ''}. ${esc(nm.note)} <span class="faint">PMID ${nm.pmid}</span>`);
  }
  const rh = s.humerus.reverseHs;
  html += m('Reverse Hill-Sachs (anteromedial head)', rh ? `${f1(rh.articularPct, 0)}% of the articular surface` : 'none found', rh ? (rh.articularPct >= 20 ? 'bad' : 'warn') : 'ok', rh ? `${rh.grade === 'possible' ? 'possible · ' : ''}${f1(rh.areaMm2, 0)} mm², depth ${f1(rh.depthMm)} mm. McLaughlin lesion of posterior dislocation; treatment is usually guided by its share of the articular surface (&lt; 20%, 20–40%, &gt; 40%).` : 'no depression of the anteromedial articular surface below the head sphere');
  html += `</div><p class="note">3D-CT definitions of Beeler et al. 2021 (scapular frame from the inferior-glenoid circle; here the scapular axis is the blade's centre line at the level of the glenoid centre because shoulder CTs rarely include the medial border, so angles may differ by a few degrees from the published method). ${esc((pm.notes || []).join(' '))}</p></div>`;
  return html;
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
    <p class="note">80% intervals by Monte Carlo over the published ranges. Odds ratios are taken from the literature and multiplied as if independent: a transparent calculator, <b>not a validated prediction model</b> (the one patient-level model of Bankart recurrence reached an AUC of only 0.54–0.57). Tier D = extrapolated.</p>
    <p class="note">Longer follow-up tempers the near-track idea: about 10 years after isolated arthroscopic Bankart repair in on-track shoulders (&lt; 20% loss), distance to dislocation was not associated with recurrence, though each 1% of glenoid bone loss raised the odds of revision by about 19% (PMID 41948442); in non-contact athletes, peripheral- and central-track lesions redislocated alike at ≥ 8 years (15% vs 13%, PMID 41393804). A low bony shoulder stability ratio (&lt; 29.3%) predicted Bankart failure (AUC 0.84, PMID 37853648) — shown in the glenoid card, not added to the estimate.</p>`;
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
  const lab = r.labrum;
  const labHtml = () => labrumCard(lab);
  $('mr-panel').innerHTML = html + labHtml() + outcomesCard(im);
  applyStyles($('mr-panel'));
  const rewire = () => { wireOutcomeForm(); wireLabrum(lab, () => renderPanel()); };
  rewire();
  renderPanel = () => { $('mr-panel').innerHTML = html + labHtml() + outcomesCard(im); applyStyles($('mr-panel')); rewire(); }; // eslint-disable-line no-func-assign
}

// ───────────── MRI labrum (trial) ─────────────
const LAB_STATES = [['', '—'], ['ok', 'intact'], ['tear', 'torn / detached'], ['var', 'normal variant'], ['ns', 'not assessable']];
function labrumCard(lab) {
  if (!lab) return `<div class="card"><h3>Labrum <span class="tier D">trial</span></h3><p class="note">The labrum is read from the study's other MRI series (axial, coronal); this study has only one usable series. Plain CT cannot show the labrum; CT arthrography can (sensitivity 89–97%).</p></div>`;
  const marks = lab.marks || (lab.marks = {});
  const torn = lab.cells.filter((c) => marks[c.hour] === 'tear').map((c) => c.hour);
  const hint = lab.cells.filter((c) => c.flag).map((c) => c.hour);
  let html = `<div class="card"><h3>Labrum, clock face <span class="tier D">trial</span></h3>
    <p class="note">For each position on the ${lab.auto ? 'automatically traced' : 'marked'} rim (12 = superior, 3 = anterior, both sides), the native slice of the series cut most nearly along that radius, centred on the rim (cross). Click a picture to enlarge it, and record what you see. <b>fluid?</b> marks positions where fluid-bright signal fills the expected labral zone — a screening hint only, not validated.</p>
    <div class="labgrid">`;
  for (const c of lab.cells) {
    html += `<figure class="labcell${c.flag ? ' hint' : ''}${marks[c.hour] === 'tear' ? ' torn' : ''}" data-hour="${c.hour}"><canvas width="${c.W}" height="${c.H}" data-hour="${c.hour}"></canvas>
      <figcaption><b>${c.hour} o'clock</b>${c.flag ? ' <span class="fluid">fluid?</span>' : ''}${c.variantZone ? ' <span class="faint">variant zone</span>' : ''}<br><span class="faint">${esc(c.series || '')} · slice ${c.slice}</span>
      <select data-hour="${c.hour}">${LAB_STATES.map(([v, t]) => `<option value="${v}"${(marks[c.hour] || '') === v ? ' selected' : ''}>${t}</option>`).join('')}</select></figcaption></figure>`;
  }
  html += `</div><p class="${torn.length ? 'warnings' : 'note'}">${torn.length ? `Your reading: labral tear at ${clockSpan(torn)} o'clock.` : 'No positions marked as torn yet.'}${hint.length ? ` Automatic fluid hint at ${clockSpan(hint)} o'clock.` : ''}</p>
    <details class="refs"><summary>Evidence</summary><ul>${LABRUM_EVIDENCE.map((t) => `<li>${esc(t)}</li>`).join('')}</ul></details></div>`;
  return html;
}
function clockSpan(hours) { return hours.slice().sort((a, b) => a - b).join(', '); }
function wireLabrum(lab, rerender) {
  if (!lab) return;
  for (const cv of document.querySelectorAll('.labcell canvas')) {
    const c = lab.cells.find((x) => x.hour === +cv.dataset.hour);
    const ctx = cv.getContext('2d'), im = ctx.createImageData(c.W, c.H);
    for (let q = 0; q < c.W * c.H; q++) { const v = c.img[q]; im.data[4 * q] = v; im.data[4 * q + 1] = v; im.data[4 * q + 2] = v; im.data[4 * q + 3] = 255; }
    ctx.putImageData(im, 0, 0);
    const m = c.W / 2, L = c.W * 0.06;
    ctx.strokeStyle = '#ffd54f'; ctx.lineWidth = Math.max(1, c.W / 120);
    ctx.beginPath(); ctx.moveTo(m - L, m); ctx.lineTo(m + L, m); ctx.moveTo(m, m - L); ctx.lineTo(m, m + L); ctx.stroke();
    // arrow towards the joint
    ctx.strokeStyle = '#7fe0f5'; ctx.beginPath(); ctx.moveTo(m, m); ctx.lineTo(m + c.joint[0] * L * 2.5, m + c.joint[1] * L * 2.5); ctx.stroke();
    cv.onclick = () => cv.parentElement.classList.toggle('big');
  }
  for (const sel of document.querySelectorAll('.labcell select')) sel.onchange = () => { lab.marks[+sel.dataset.hour] = sel.value; rerender(); };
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
    // fallback: mark the rim by hand on the en-face (sagittal) slice
    // the en-face glenoid is read on a sagittal (oblique) slice; bone edges are clearest without fat suppression
    const mrs = scanResult.series.filter((s) => s.modality === 'MR');
    // scapular-plane 'sagittal' obliques can be > 45 deg from true sagittal (then classed coronal): trust the description too
    const rank = (s) => (s.plane === 'sagittal' || /sag/i.test(s.description || s.label || '') ? 0 : 10) + (/(^|[_\s-])(fs|fat|stir|spair|tirm)/i.test(s.label || '') ? 1 : 0) + (/medial/i.test(s.description || '') ? 2 : 0);
    const picked = selectedIds().find((i) => mrs.some((s) => s.id === i));
    const id = picked || (mrs.slice().sort((a, b) => rank(a) - rank(b))[0] || {}).id;
    if (!id) return;
    setProgress(0, 'Opening MRI…');
    worker.postMessage({ type: 'mrSeries', seriesId: id });
  };
  wireScope();
  wireLatarjet();
  document.querySelectorAll('.btn-new').forEach((b) => { b.onclick = () => location.reload(); });
  document.querySelectorAll('.vbtn').forEach((b) => { b.onclick = () => setView(b.dataset.view); });
  $('sel-shoulder').onchange = (e) => display(Number(e.target.value));
  for (const id of ['s-elev', 's-er', 's-ext']) $(id).addEventListener('input', () => { stopPlay(); sliderPose(); });
  $('btn-play').onclick = () => (play ? stopPlay() : startPlay());
  $('btn-eye').onclick = () => { const on = !viewer.eye; viewer.setEye(on); $('btn-eye').classList.toggle('primary', on); };
  $('btn-circle-reset').onclick = () => { const s = result.shoulders[current]; if (s.glenoid.autoCircle) { editCircle(s.glenoid.autoCircle); s.glenoid.circle.manual = false; viewer.updateGlenoid(s); $('btn-circle-reset').hidden = true; renderPanel(); } };
  // test hook (read-only): the headless test reads measurements from here
  window.__3dscap = { get result() { return result; }, get viewer() { return viewer; } };
}
init();
