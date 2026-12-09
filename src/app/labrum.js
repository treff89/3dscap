// MRI labrum (trial): radial reformats around the glenoid rim at each clock position, an automatic labral signal
// index, and the surgeon's own marking of each position.
//
// The glenoid is defined by the rim marked on the en-face (sagittal) slice. For each clock position the radial plane
// (containing the glenoid axis and the radius to that position) is resampled from whichever MRI series of the study
// cuts it most nearly in-plane (axial for 3 and 9 o'clock, coronal for 12 and 6), so the labrum is seen at the
// series' in-plane resolution. Clock convention: 12 superior, 3 anterior, for both sides (right-shoulder convention).
//
// The index is a crude screen, not a diagnosis: the share of the expected labral zone (on the rim, 0-5 mm towards
// the joint) that is as bright as joint fluid on a fluid-sensitive (fat-suppressed PD/T2) series. A torn or detached
// labrum lets fluid into that zone; a normal labrum is dark. Sublabral foramen and Buford complex (normal variants)
// sit anterosuperiorly (1-3 o'clock) and are not flagged there.

const SUB = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const ADD = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const MUL = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
const DOT = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const CROSS = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const UNIT = (a) => { const L = Math.hypot(...a) || 1; return MUL(a, 1 / L); };

/** World -> continuous index for a volume {origin, stepX, stepY, stepZ}. */
function inverter(v) {
  const m = [v.stepX[0], v.stepY[0], v.stepZ[0], v.stepX[1], v.stepY[1], v.stepZ[1], v.stepX[2], v.stepY[2], v.stepZ[2]];
  const det = m[0] * (m[4] * m[8] - m[5] * m[7]) - m[1] * (m[3] * m[8] - m[5] * m[6]) + m[2] * (m[3] * m[7] - m[4] * m[6]);
  const inv = [
    (m[4] * m[8] - m[5] * m[7]) / det, (m[2] * m[7] - m[1] * m[8]) / det, (m[1] * m[5] - m[2] * m[4]) / det,
    (m[5] * m[6] - m[3] * m[8]) / det, (m[0] * m[8] - m[2] * m[6]) / det, (m[2] * m[3] - m[0] * m[5]) / det,
    (m[3] * m[7] - m[4] * m[6]) / det, (m[1] * m[6] - m[0] * m[7]) / det, (m[0] * m[4] - m[1] * m[3]) / det];
  return (p) => { const d = SUB(p, v.origin); return [inv[0] * d[0] + inv[1] * d[1] + inv[2] * d[2], inv[3] * d[0] + inv[4] * d[1] + inv[5] * d[2], inv[6] * d[0] + inv[7] * d[1] + inv[8] * d[2]]; };
}

function sampler(v) {
  const [nx, ny, nz] = v.dims, D = v.data, toI = inverter(v);
  return (p) => {
    const [fi, fj, fk] = toI(p);
    if (fi < 0 || fj < 0 || fi > nx - 1 || fj > ny - 1 || fk < -0.5 || fk > nz - 0.5) return NaN;
    const k = Math.max(0, Math.min(nz - 1, Math.round(fk))); // nearest slice (thick slices: no blending across them)
    const i = Math.min(nx - 2, fi | 0), j = Math.min(ny - 2, fj | 0), tx = fi - i, ty = fj - j, b = i + nx * (j + ny * k);
    return (D[b] * (1 - tx) + D[b + 1] * tx) * (1 - ty) + (D[b + nx] * (1 - tx) + D[b + nx + 1] * tx) * ty;
  };
}

const sliceNormal = (v) => UNIT(CROSS(v.stepX, v.stepY));
const inPlaneMm = (v) => Math.min(Math.hypot(...v.stepX), Math.hypot(...v.stepY));
const fluidSensitive = (label) => /(fs|fat|stir|spair|tirm|t2|pd)/i.test(label || '') && !/t1(?!.*(fs|fat))/i.test(label || '');

/**
 * vols: [{dims,data(Uint8),origin,stepX,stepY,stepZ,label}], g: glenoidFrame().
 * For each clock position: the native slice, from the series cut most nearly along that radius (axial at 3 and 9
 * o'clock, coronal at 12 and 6), through the rim point, cropped 32 mm around it (native slices: oblique resampling
 * through 3-4 mm MRI slices is unreadable). Returns 12 entries with image (Uint8, W x W), marker and index.
 */
export function radialLabrum(vols, g, { pxMm = 0.25, cropMm = 32 } = {}) {
  const out = [];
  const W = Math.round(cropMm / pxMm);
  for (let hour = 1; hour <= 12; hour++) {
    const phi = ((3 - hour) * 30 * Math.PI) / 180; // 12 superior, 3 anterior
    const u = UNIT(ADD(MUL(g.ant, Math.cos(phi)), MUL(g.up, Math.sin(phi))));
    const w = UNIT(CROSS(u, g.normal));
    let best = null, bs = -Infinity;
    for (const v of vols) {
      const fs = /(fs|fat|stir|spair|tirm)/i.test(v.label || '');
      const sc = Math.abs(DOT(sliceNormal(v), w)) * 10 + (fluidSensitive(v.label) ? 2 : 0) + (fs ? 1 : 0) - inPlaneMm(v);
      if (sc > bs) { bs = sc; best = v; }
    }
    const S = sampler(best), toI = inverter(best), sn = sliceNormal(best);
    const P = ADD(g.centre, MUL(u, g.rimR(phi)));
    // snap the rim point onto the nearest native slice
    const fk = toI(P)[2], k = Math.max(0, Math.min(best.dims[2] - 1, Math.round(fk)));
    const P0 = ADD(P, MUL(best.stepZ, k - fk));
    const ex = UNIT(best.stepX), ey = UNIT(best.stepY);
    const img = new Uint8ClampedArray(W * W);
    const vals = [];
    for (let y = 0; y < W; y++) for (let x = 0; x < W; x++) {
      const q = ADD(ADD(P0, MUL(ex, (x - W / 2) * pxMm)), MUL(ey, (y - W / 2) * pxMm));
      const val = S(q);
      img[y * W + x] = Number.isFinite(val) ? val : 0;
      if (Number.isFinite(val)) vals.push(val);
    }
    vals.sort((a2, b2) => a2 - b2);
    const pct = (q) => (vals.length ? vals[Math.min(vals.length - 1, Math.floor(q * vals.length))] : 0);
    const lo = pct(0.1), hi = pct(0.98);
    // in-slice directions: outward along the radius and towards the joint
    const inS = (d) => UNIT(SUB(d, MUL(sn, DOT(d, sn))));
    const uo = inS(u), jn = inS(g.normal);
    let n = 0, bright = 0;
    for (let a2 = -1; a2 <= 4; a2 += pxMm) for (let t = 0.5; t <= 5; t += pxMm) {
      const val = S(ADD(ADD(P0, MUL(uo, a2)), MUL(jn, t)));
      if (!Number.isFinite(val)) continue;
      n++; if (val > lo + 0.6 * (hi - lo)) bright++;
    }
    const index = n ? bright / n : null;
    const variantZone = hour === 1 || hour === 2; // anterosuperior: sublabral foramen / Buford complex
    // screen directions of "outward" and "joint" for the marker arrows
    const dirPx = (d) => [DOT(d, ex), DOT(d, ey)];
    out.push({ hour, phi, img, W, H: W, pxMm, series: best.label, slice: k + 1, inPlane: Math.abs(DOT(sn, w)) > 0.7,
      fluid: fluidSensitive(best.label), index, variantZone, out: dirPx(uo), joint: dirPx(jn),
      flag: index !== null && index > 0.35 && !variantZone && fluidSensitive(best.label) });
  }
  return out;
}

/**
 * Glenoid frame from rim points marked on an en-face (sagittal-oblique) MRI slice. World coordinates are DICOM
 * patient LPS (x to the patient's left, y posterior, z superior). The shoulder's side comes from the rim's x (the right
 * shoulder lies at negative x), and lateral points away from the midline.
 */
export function glenoidFrame(rim, vol) {
  const c = [0, 1, 2].map((a) => rim.reduce((s, p) => s + p[a], 0) / rim.length);
  const side = c[0] < 0 ? 'R' : 'L';
  let normal = sliceNormal(vol);
  const lat = side === 'R' ? [-1, 0, 0] : [1, 0, 0];
  if (DOT(normal, lat) < 0) normal = MUL(normal, -1);
  const proj = (v) => UNIT(SUB(v, MUL(normal, DOT(v, normal))));
  const up = proj([0, 0, 1]);
  let ant = UNIT(CROSS(up, normal));
  if (ant[1] > 0) ant = MUL(ant, -1); // anterior is -y
  const pol = rim.map((p) => { const d = SUB(p, c); const x = DOT(d, ant), y = DOT(d, up); return { a: Math.atan2(y, x), r: Math.hypot(x, y) }; }).sort((a, b) => a.a - b.a);
  const rimR = (phi) => {
    const a = Math.atan2(Math.sin(phi), Math.cos(phi));
    const n = pol.length;
    for (let i = 0; i < n; i++) {
      const p = pol[i], q = pol[(i + 1) % n];
      let a0 = p.a, a1 = q.a; if (a1 <= a0) a1 += 2 * Math.PI;
      let t = a; if (t < a0) t += 2 * Math.PI;
      if (t >= a0 && t <= a1) return p.r + ((q.r - p.r) * (t - a0)) / Math.max(1e-6, a1 - a0);
    }
    return pol[0].r;
  };
  return { centre: c, normal, up, ant, rimR, side };
}

/** The same frame from an automatic glenoid analysis (en-face frame + rim in en-face coordinates). */
export function frameFromGlenoid(gl, side) {
  const rim = gl.rimXYZ;
  const at = (x, y, z) => ADD(ADD(ADD(gl.origin, MUL(gl.ant, x)), MUL(gl.sup, y)), MUL(gl.n, z));
  const cx = rim.reduce((a, p) => a + p[0], 0) / rim.length, cy = rim.reduce((a, p) => a + p[1], 0) / rim.length, cz = rim.reduce((a, p) => a + p[2], 0) / rim.length;
  const pol = rim.map((p) => ({ a: Math.atan2(p[1] - cy, p[0] - cx), r: Math.hypot(p[0] - cx, p[1] - cy) })).sort((a, b) => a.a - b.a);
  const rimR = (phi) => {
    const a = Math.atan2(Math.sin(phi), Math.cos(phi));
    let best = pol[0], bd = Infinity;
    for (const p of pol) { const d = Math.abs(Math.atan2(Math.sin(p.a - a), Math.cos(p.a - a))); if (d < bd) { bd = d; best = p; } }
    return best.r;
  };
  return { centre: at(cx, cy, cz), normal: gl.n, up: gl.sup, ant: gl.ant, rimR, side };
}

export const LABRUM_EVIDENCE = [
  'MR arthrography: anterior labral tears sensitivity 0.91 / specificity 0.96; Bankart 0.94 / 0.99; posterior labrum 0.74 / 0.98; SLAP 0.86 / 0.91 (meta-analysis, PMID 39914604).',
  'All labral lesions: conventional MRI 76% / 87% vs MR arthrography 88% / 93% (PMID 22395821). Abduction-external rotation views raise sensitivity from ~82% to ~93% (PMID 23287711).',
  'Signs: fluid-bright signal into or through the labrum, labrum–glenoid separation > 2 mm on MRI (> 3 mm on MR arthrography), displaced or absent labrum, paralabral cyst (PMID 30197713).',
  'Normal variants: sublabral recess 57%, sublabral foramen 13.5%, Buford complex 3% — anterosuperior, about 1–3 o\'clock (PMIDs 37351607, 11930058); a posteroinferior cleft at 7–8 o\'clock in 16–19% (PMID 19703850).',
  'CT: arthro-CT detects anteroinferior and SLAP lesions with sensitivity 89–97% (better than MR arthrography for ALPSA and HAGL, PMID 22358006). Plain CT cannot show the labrum.',
];
