// MRI, semi-automatic: bone is not segmented reliably on routine shoulder MRI, so the reader marks the glenoid rim on
// the en-face (sagittal) slice and, optionally, the Hill-Sachs interval; the same best-fit-circle measurements and
// glenoid-track arithmetic as for CT are then applied.
import { measureWithAxis } from '../shoulder/glenoid.js';
import { glenoidFrame, radialLabrum } from './labrum.js';

const $ = (id) => document.getElementById(id);

export function startMr(vol, { onDone }) {
  const [nx, ny, nz] = vol.dims;
  const canvas = $('mr-canvas'), ctx = canvas.getContext('2d');
  const slider = $('mr-slice');
  slider.max = nz - 1; slider.value = Math.floor(nz / 2);
  let step = 'rim';
  const rim = []; // {k, i, j}
  const hsPts = [];
  const img = ctx.createImageData(nx, ny);
  const world = (i, j, k) => [0, 1, 2].map((a) => vol.origin[a] + i * vol.stepX[a] + j * vol.stepY[a] + k * vol.stepZ[a]);
  const sliceNormal = (() => {
    const a = vol.stepX, b = vol.stepY;
    const n = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    const L = Math.hypot(...n) || 1;
    return n.map((v) => v / L);
  })();
  const sagittal = Math.abs(sliceNormal[0]) > 0.5 || /sag/i.test(vol.info.label || '');
  vol.label = vol.info.label;
  const help = () => {
    if (step === 'done') {
      $('mr-step').textContent = 'Measured';
      $('mr-help').textContent = 'Results and the labrum clock face are on the right. To re-measure, press Re-mark rim.';
      $('mr-next').textContent = 'Re-mark rim';
      return;
    }
    $('mr-step').textContent = step === 'rim' ? 'Step 1 · glenoid rim (en face)' : 'Step 2 · Hill-Sachs interval (optional)';
    $('mr-help').textContent = step === 'rim'
      ? `${sagittal ? '' : 'This series is not sagittal: choose a sagittal series for the en-face glenoid. '}Scroll to the slice where the glenoid face is seen en face (just medial to the humeral head), then click 10 or more points around the bony rim. ${rim.length} points.`
      : `On any slice, click the medial margin of the Hill-Sachs lesion, then the medial margin of the cuff footprint. ${hsPts.length}/2 points. Press Next to finish (or skip).`;
    $('mr-next').textContent = step === 'rim' ? 'Next' : 'Finish';
  };
  const fit = () => {
    const wrap = canvas.parentElement;
    const sx = Math.hypot(...vol.stepX), sy = Math.hypot(...vol.stepY);
    const W = wrap.clientWidth, H = wrap.clientHeight;
    const scale = Math.min(W / (nx * sx), H / (ny * sy));
    canvas.width = W; canvas.height = H;
    return { scale, sx, sy, ox: (W - nx * sx * scale) / 2, oy: (H - ny * sy * scale) / 2 };
  };
  let view = fit();
  const draw = () => {
    const k = +slider.value;
    const off = k * nx * ny;
    for (let q = 0; q < nx * ny; q++) { const v = vol.data[off + q]; img.data[4 * q] = v; img.data[4 * q + 1] = v; img.data[4 * q + 2] = v; img.data[4 * q + 3] = 255; }
    const tmp = document.createElement('canvas'); tmp.width = nx; tmp.height = ny; tmp.getContext('2d').putImageData(img, 0, 0);
    ctx.fillStyle = '#000'; ctx.fillRect(0, 0, canvas.width, canvas.height);
    ctx.imageSmoothingEnabled = true;
    ctx.drawImage(tmp, view.ox, view.oy, nx * view.sx * view.scale, ny * view.sy * view.scale);
    const P = (p) => [view.ox + p.i * view.sx * view.scale, view.oy + p.j * view.sy * view.scale];
    ctx.lineWidth = 2;
    const pts = rim.filter((p) => p.k === k);
    ctx.strokeStyle = '#ffd54f'; ctx.fillStyle = '#ffd54f';
    for (const p of pts) { const [x, y] = P(p); ctx.beginPath(); ctx.arc(x, y, 3.5, 0, 7); ctx.fill(); }
    if (hsPts.length) {
      ctx.strokeStyle = '#ff7b72'; ctx.fillStyle = '#ff7b72';
      ctx.beginPath(); hsPts.forEach((p, n) => { const [x, y] = P(p); if (n) ctx.lineTo(x, y); else ctx.moveTo(x, y); }); ctx.stroke();
      for (const p of hsPts) { const [x, y] = P(p); ctx.beginPath(); ctx.arc(x, y, 3.5, 0, 7); ctx.fill(); }
    }
  };
  canvas.onclick = (e) => {
    const r = canvas.getBoundingClientRect();
    const x = ((e.clientX - r.left) * canvas.width) / r.width, y = ((e.clientY - r.top) * canvas.height) / r.height;
    const i = (x - view.ox) / (view.sx * view.scale), j = (y - view.oy) / (view.sy * view.scale);
    if (i < 0 || j < 0 || i >= nx || j >= ny) return;
    const p = { i, j, k: +slider.value };
    if (step === 'done') return;
    if (step === 'rim') rim.push(p); else if (hsPts.length < 2) hsPts.push(p);
    help(); draw();
  };
  slider.oninput = draw;
  $('mr-undo').onclick = () => { if (step === 'rim') rim.pop(); else hsPts.pop(); help(); draw(); };
  canvas.addEventListener('wheel', (e) => { e.preventDefault(); slider.value = Math.max(0, Math.min(nz - 1, +slider.value + Math.sign(e.deltaY))); draw(); }, { passive: false });
  $('mr-next').onclick = () => {
    if (step === 'done') { rim.length = 0; hsPts.length = 0; step = 'rim'; help(); draw(); return; }
    if (step === 'rim') {
      if (rim.length < 8) { $('mr-help').textContent = 'Mark at least 8 rim points.'; return; }
      step = 'hs'; help(); draw(); return;
    }
    // outline: rim points in (anterior, superior) mm, sorted by angle, densified (closed Catmull-Rom)
    const P2 = rim.map((p) => { const w = world(p.i, p.j, p.k); return [-w[1], w[2]]; });
    const cx = P2.reduce((s, p) => s + p[0], 0) / P2.length, cy = P2.reduce((s, p) => s + p[1], 0) / P2.length;
    P2.sort((a, b) => Math.atan2(a[1] - cy, a[0] - cx) - Math.atan2(b[1] - cy, b[0] - cx));
    const out = [];
    const n = P2.length;
    for (let q = 0; q < n; q++) {
      const p0 = P2[(q - 1 + n) % n], p1 = P2[q], p2 = P2[(q + 1) % n], p3 = P2[(q + 2) % n];
      for (let t = 0; t < 1; t += 1 / 24) {
        const t2 = t * t, t3 = t2 * t;
        const f = (a, b, c, d) => 0.5 * (2 * b + (-a + c) * t + (2 * a - 5 * b + 4 * c - d) * t2 + (-a + 3 * b - 3 * c + d) * t3);
        out.push([f(p0[0], p1[0], p2[0], p3[0]) - cx, f(p0[1], p1[1], p2[1], p3[1]) - cy]);
      }
    }
    const g = measureWithAxis(out);
    let hsi = null;
    if (hsPts.length === 2) {
      const a = world(hsPts[0].i, hsPts[0].j, hsPts[0].k), b = world(hsPts[1].i, hsPts[1].j, hsPts[1].k);
      hsi = Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
    }
    // labrum (trial): native slices of the other series through each clock position on the marked rim
    let labrum = null;
    try {
      const vols = [vol, ...(vol.others || [])];
      if (vols.length > 1) {
        const frame = glenoidFrame(rim.map((p) => world(p.i, p.j, p.k)), vol);
        labrum = { frame: { side: frame.side }, cells: radialLabrum(vols, frame) };
      }
    } catch (e) { console.warn('labrum', e); }
    step = 'done'; help();
    onDone({ glenoid: g, hsi, labrum, age: vol.info.age != null ? Number(vol.info.age) : null, sex: vol.info.sex });
  };
  new ResizeObserver(() => { view = fit(); draw(); }).observe(canvas.parentElement);
  help(); draw();
}
