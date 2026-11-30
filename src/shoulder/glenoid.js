// Glenoid articular surface, en-face frame, best-fit circle and anterior bone loss.
//
// The glenoid face is found by casting rays from the humeral head centre: the first scapular bone each ray meets,
// within ~16 mm of the head surface and with its surface facing back towards the head, is articular glenoid. The
// set of such rays is a patch of directions (stored as a gnomonic grid), which is also what the tracking simulation
// uses to decide which part of the humeral head the glenoid covers in any arm position.
import { SCAPULA } from './segment.js';
import { fitSphere, mulberry32 } from './ctlib.js';
import { sub, add, mul, dot, cross, len, unit, perpTo, anyPerp, fitPlane, fitCircle2, polyArea, inPoly, polyCrossingsX, DEG, RAD } from './vec.js';

export const GLENOID_DEFAULTS = {
  gnomonicHalf: 1.2, gnomonicStep: 0.01,
  maxGapMm: 16, // face must lie within this distance outside the head sphere
  depthBandMm: 6, // ... and no deeper than this beyond the median depth of the central face
  facingDeg: 72, // pass 1: surface normal within this angle of the direction back to the head centre
  facingViewDeg: 82, // pass 2: surface normal within this angle of the en-face direction (silhouette)
  silhouette: false, // silhouette pass off: on real bone it picks up the neck just outside the articular rim
  cup: true, cupTolMm: 1.5, cupCentralMm: 9,
  stepMm: 0.25,
  bins: 720,
  circleArc: [115, 305], // (legacy) polar range used by the contralateral registration
  ransacIters: 1500, inlierMm: 0.6, outsideMm: 1.2, outsidePenalty: 3,
  inferiorFraction: 2 / 3,
};

/** Glenoid analysis. seg: segmentation result; head: {center, radius}. */
export function analyzeGlenoid(seg, head, opts = {}) {
  const o = { ...GLENOID_DEFAULTS, ...opts };
  const g = seg.grid, C = head.center, R = head.radius, T = seg.thr;
  const [nx, ny, nz] = g.dims, vx = g.voxel;
  // 1. glenoid direction: centroid of scapular bone close to the head
  const ci = g.toIdx(C), rv = (R + 14) / vx;
  const acc = [0, 0, 0]; let na = 0;
  for (let k = Math.max(0, Math.floor(ci[2] - rv)); k <= Math.min(nz - 1, Math.ceil(ci[2] + rv)); k++)
    for (let j = Math.max(0, Math.floor(ci[1] - rv)); j <= Math.min(ny - 1, Math.ceil(ci[1] + rv)); j++)
      for (let i = Math.max(0, Math.floor(ci[0] - rv)); i <= Math.min(nx - 1, Math.ceil(ci[0] + rv)); i++) {
        if (g.labels[i + nx * (j + ny * k)] !== SCAPULA) continue;
        const p = g.toWorld(i, j, k), d = sub(p, C), L = len(d);
        if (L < R + 14 && L > R) { acc[0] += d[0] / L; acc[1] += d[1] / L; acc[2] += d[2] / L; na++; }
      }
  if (na < 50) throw new Error('No glenoid was found next to the humeral head.');
  let gdir = unit(acc);
  // 2. two passes of ray casting (the second centred on the face found by the first)
  // pass 1: surface facing back to the head centre; pass 2: centred on that face, keeping everything that faces
  // the en-face viewer (normal within facingViewDeg of the face normal), i.e. out to the silhouette seen en face.
  let face = castFace(g, C, R, T, gdir, o, null);
  if (!face.n) throw new Error('The glenoid surface could not be traced.');
  gdir = unit(face.meanDir);
  // pass 2 (default): the articular cup. A sphere is fitted to the central face; every ray whose first bone surface
  // lies within cupTolMm of that sphere is glenoid face. The rim is where the bone drops away from the cup — a
  // geometric definition that needs no surface normals (noisy at clinical voxel sizes).
  if (o.cup) {
    const cen = face.points.reduce((a, p) => add(a, p), [0, 0, 0]).map((v) => v / face.points.length);
    const central = face.points.filter((p) => len(perpTo(sub(p, cen), unit(face.meanDir))) < o.cupCentralMm);
    const arr = new Float64Array(central.length * 3);
    central.forEach((p, i) => { arr[3 * i] = p[0]; arr[3 * i + 1] = p[1]; arr[3 * i + 2] = p[2]; });
    const sph = central.length > 60 ? fitSphere(arr, central.length, { minR: R * 0.9, maxR: 150, tol: 0.7, iters: 1200, rng: mulberry32(31) }) : null;
    if (sph && sph.nIn > 0.5 * central.length) {
      const f2 = castFace(g, C, R, T, gdir, o, null, { c: sph.c, r: sph.r });
      if (f2.n > 0.6 * face.n) { face = f2; face.cup = { center: sph.c, radius: sph.r, rms: sph.rms }; }
    }
  }
  if (o.silhouette) {
    const rp = face.rim.map((q) => face.points[q]);
    let n1 = fitPlane(rp.length >= 12 ? rp : face.points).n;
    if (dot(n1, sub(C, face.points[0])) < 0) n1 = mul(n1, -1);
    const f2 = castFace(g, C, R, T, gdir, o, n1);
    if (f2.n > 0.5 * face.n) face = f2;
  }
  const pts = face.points, rimIdx = face.rim;
  // 3. en-face frame: plane through the rim, superior axis = glenoid height (iterated extremes)
  const rimPts = rimIdx.map((q) => pts[q]);
  const plane = fitPlane(rimPts.length >= 12 ? rimPts : pts);
  let n = plane.n;
  if (dot(n, sub(C, plane.c)) < 0) n = mul(n, -1); // n: lateral, towards the humeral head
  let sup = unit(perpTo([0, 0, 1], n));
  for (let it = 0; it < 4; it++) {
    let top = null, bot = null, tv = -Infinity, bv = Infinity;
    for (const p of rimPts) { const v = dot(p, sup); if (v > tv) { tv = v; top = p; } if (v < bv) { bv = v; bot = p; } }
    const ax = unit(perpTo(sub(top, bot), n));
    if (dot(ax, [0, 0, 1]) < 0.3) break; // implausible; keep previous
    sup = ax;
  }
  let O = [0, 0, 0];
  for (const p of pts) { O[0] += p[0]; O[1] += p[1]; O[2] += p[2]; }
  O = mul(O, 1 / pts.length);
  let zMean = 0;
  for (const q of rimIdx) zMean += dot(sub(pts[q], O), n);
  zMean /= Math.max(1, rimIdx.length);
  // 4. outline in the en-face plane; the superior axis is then re-defined from the best-fit circle centre to the
  // most superior rim point (supraglenoid apex), which anterior-inferior bone loss does not move.
  let ant, outline, rim3, res;
  for (let pass = 0; pass < 3; pass++) {
    ant = unit(cross(n, sup));
    if (ant[1] > 0) ant = mul(ant, -1); // anterior = patient -y
    ({ outline, rim3 } = buildOutline(pts, O, ant, sup, n, zMean, o.bins));
    res = measureOutline(outline, o);
    if (!res.circle || pass === 2) break;
    let top = null, tv = -Infinity;
    for (const q of outline) if (q[1] > tv) { tv = q[1]; top = q; }
    const ax2 = [top[0] - res.circle.c[0], top[1] - res.circle.c[1]];
    const L2 = Math.hypot(ax2[0], ax2[1]);
    if (L2 < 5) break;
    const nsup = unit(add(mul(ant, ax2[0] / L2), mul(sup, ax2[1] / L2)));
    if (dot(nsup, sup) > 0.999) break;
    sup = nsup;
  }
  // 3D helpers for display
  const at3 = (x, y, z = zMean) => add(add(add(O, mul(ant, x)), mul(sup, y)), mul(n, z));
  const circle3 = [];
  if (res.circle) for (let k = 0; k <= 96; k++) {
    const t = (k / 96) * 2 * Math.PI;
    circle3.push(at3(res.circle.c[0] + res.circle.r * Math.cos(t), res.circle.c[1] + res.circle.r * Math.sin(t), zMean + 0.6));
  }
  // anterior rim (for engagement): outline bins on the anterior side of the circle centre, as directions from C
  const antRim = [];
  if (res.circle) {
    const [cx, cy] = res.circle.c;
    for (let b = 0; b < outline.length; b++) {
      const [x, y] = outline[b];
      const th = Math.atan2(y - cy, x - cx) * DEG;
      if (th > -85 && th < 75) antRim.push(unit(sub(rim3[b], C)));
    }
  }
  // surface depth (concavity): rim plane to deepest face point
  let deep = 0;
  for (const p of pts) deep = Math.max(deep, -dot(sub(p, plane.c), n));
  return {
    origin: O, n, sup, ant, zMean,
    outline, rim3, circle3,
    ...res,
    concavityMm: deep,
    headToFaceMm: face.minGap,
    patch: { g: gdir, e1: face.e1, e2: face.e2, half: o.gnomonicHalf, step: o.gnomonicStep, size: face.size, mask: face.mask, t: face.tgrid },
    antRim,
    nFacePoints: pts.length,
    at3,
  };
}

/** Ray casting of the glenoid face from the head centre over a gnomonic grid around gdir. */
function castFace(g, C, R, T, gdir, o, viewN, cup = null) {
  const e1 = anyPerp(gdir), e2 = unit(cross(gdir, e1));
  const size = Math.round((2 * o.gnomonicHalf) / o.gnomonicStep) + 1;
  const mask = new Uint8Array(size * size), tgrid = new Float32Array(size * size).fill(NaN);
  const cIdx = g.toIdx(C);
  const t0 = R - 3, t1 = R + o.maxGapMm + 6, st = o.stepMm;
  const cosF = Math.cos(o.facingDeg * RAD), cosV = Math.cos(o.facingViewDeg * RAD);
  let minT = Infinity, minCell = -1;
  for (let b = 0; b < size; b++) for (let a = 0; a < size; a++) {
    const ga = -o.gnomonicHalf + a * o.gnomonicStep, gb = -o.gnomonicHalf + b * o.gnomonicStep;
    const d = unit(add(gdir, add(mul(e1, ga), mul(e2, gb))));
    const di = g.dirIdx(d);
    let hit = -1;
    for (let t = t0; t <= t1; t += st) {
      const fi = cIdx[0] + di[0] * t, fj = cIdx[1] + di[1] * t, fk = cIdx[2] + di[2] * t;
      const l = g.label(fi, fj, fk);
      if (l === SCAPULA) { hit = t; break; }
      if (l === 1 && t > R + 2) { hit = -2; break; } // humerus in the way (tuberosity) -> not glenoid
    }
    if (hit < 0) continue;
    // refine to the threshold crossing
    let lo = hit - st, hi = hit + 0.5;
    const Sat = (t) => g.sample(cIdx[0] + di[0] * t, cIdx[1] + di[1] * t, cIdx[2] + di[2] * t);
    if (Sat(lo) < T && Sat(hi) >= T) {
      for (let it = 0; it < 8; it++) { const m = (lo + hi) / 2; if (Sat(m) >= T) hi = m; else lo = m; }
    }
    const t = (lo + hi) / 2;
    if (t > R + o.maxGapMm) continue;
    const p = add(C, mul(d, t + 0.3));
    const gr = g.gradW(p, 0.6);
    const gl = len(gr);
    if (gl < 1e-6) continue;
    const nOut = mul(gr, -1 / gl);
    if (cup) {
      // far intersection of the ray with the cup sphere (C lies inside it)
      const oc = sub(C, cup.c), bq = dot(d, oc), cq = dot(oc, oc) - cup.r * cup.r, disc = bq * bq - cq;
      if (disc < 0) continue;
      const tExp = -bq + Math.sqrt(disc);
      if (Math.abs(t - tExp) > o.cupTolMm) continue;
    } else if (viewN ? dot(nOut, viewN) < cosV : dot(nOut, mul(d, -1)) < cosF) continue;
    const q = a + size * b;
    mask[q] = 1; tgrid[q] = t;
    if (t < minT && Math.hypot(ga, gb) < 0.8) { minT = t; minCell = q; }
  }
  // the articular face lies at a near-constant distance from the head centre: drop hits much deeper than the median
  // of the central face (coracoid base, scapular neck)
  {
    const ts = [];
    for (let b = 0; b < size; b++) for (let a = 0; a < size; a++) {
      const ga = -o.gnomonicHalf + a * o.gnomonicStep, gb = -o.gnomonicHalf + b * o.gnomonicStep;
      if (Math.hypot(ga, gb) < 0.35 && mask[a + size * b]) ts.push(tgrid[a + size * b]);
    }
    if (ts.length > 20) {
      ts.sort((x, y) => x - y);
      const tMed = ts[ts.length >> 1];
      for (let q = 0; q < size * size; q++) if (mask[q] && tgrid[q] > tMed + o.depthBandMm) mask[q] = 0;
    }
  }
  // smooth connected surfaces (no depth step between neighbours). The face is the one containing the closest central
  // point, unless that one is tiny (a contact spot or a stray sliver) and a far larger surface exists.
  const compId = new Int32Array(size * size);
  const sizes = [0];
  for (let s0 = 0; s0 < size * size; s0++) {
    if (!mask[s0] || compId[s0]) continue;
    const id = sizes.length; let cnt = 1;
    const st2 = [s0]; compId[s0] = id;
    while (st2.length) {
      const q = st2.pop(), a = q % size, b = (q / size) | 0;
      for (const [da, db] of [[1, 0], [-1, 0], [0, 1], [0, -1]]) {
        const aa = a + da, bb = b + db;
        if (aa < 0 || bb < 0 || aa >= size || bb >= size) continue;
        const r = aa + size * bb;
        // continuity: no depth jump between neighbours (a step means another surface)
        if (mask[r] && !compId[r] && Math.abs(tgrid[r] - tgrid[q]) <= 2.5) { compId[r] = id; cnt++; st2.push(r); }
      }
    }
    sizes.push(cnt);
  }
  let pick = minCell >= 0 ? compId[minCell] : 0, largest = 0;
  for (let id = 1; id < sizes.length; id++) if (sizes[id] > (sizes[largest] || 0)) largest = id;
  if (!pick || sizes[pick] < 0.2 * sizes[largest]) pick = largest;
  const comp = new Uint8Array(size * size);
  if (pick) for (let q = 0; q < size * size; q++) if (compId[q] === pick) comp[q] = 1;
  // fill holes: background not connected to the grid border
  const outside = new Uint8Array(size * size);
  const st3 = [];
  for (let a = 0; a < size; a++) for (const b of [0, size - 1]) { const q = a + size * b; if (!comp[q] && !outside[q]) { outside[q] = 1; st3.push(q); } }
  for (let b = 0; b < size; b++) for (const a of [0, size - 1]) { const q = a + size * b; if (!comp[q] && !outside[q]) { outside[q] = 1; st3.push(q); } }
  while (st3.length) {
    const q = st3.pop(), a = q % size, b = (q / size) | 0;
    for (const [da, db] of [[1, 0], [-1, 0], [0, 1], [0, -1]]) {
      const aa = a + da, bb = b + db;
      if (aa < 0 || bb < 0 || aa >= size || bb >= size) continue;
      const r = aa + size * bb;
      if (!comp[r] && !outside[r]) { outside[r] = 1; st3.push(r); }
    }
  }
  const points = [], rim = [];
  const sumD = [0, 0, 0];
  let minGap = Infinity;
  for (let q = 0; q < size * size; q++) {
    if (outside[q]) { mask[q] = 0; continue; }
    const a = q % size, b = (q / size) | 0;
    const ga = -o.gnomonicHalf + a * o.gnomonicStep, gb = -o.gnomonicHalf + b * o.gnomonicStep;
    const d = unit(add(gdir, add(mul(e1, ga), mul(e2, gb))));
    let t = tgrid[q];
    if (!Number.isFinite(t)) { // filled hole: interpolate depth from neighbours
      let s = 0, c = 0;
      for (let r = 1; r < 6 && !c; r++) for (const [da, db] of [[r, 0], [-r, 0], [0, r], [0, -r]]) {
        const aa = a + da, bb = b + db; if (aa < 0 || bb < 0 || aa >= size || bb >= size) continue;
        const v = tgrid[aa + size * bb]; if (comp[aa + size * bb] && Number.isFinite(v)) { s += v; c++; }
      }
      t = c ? s / c : R + 3;
      tgrid[q] = t;
    }
    mask[q] = 1;
    minGap = Math.min(minGap, t - R);
    const idx = points.length;
    points.push(add(C, mul(d, t)));
    sumD[0] += d[0]; sumD[1] += d[1]; sumD[2] += d[2];
    // rim: a 4-neighbour is outside the face
    let edge = false;
    for (const [da, db] of [[1, 0], [-1, 0], [0, 1], [0, -1]]) {
      const aa = a + da, bb = b + db;
      if (aa < 0 || bb < 0 || aa >= size || bb >= size || outside[aa + size * bb]) { edge = true; break; }
    }
    if (edge) rim.push(idx);
  }
  return { n: points.length, points, rim, meanDir: sumD, e1, e2, size, mask, tgrid, minGap };
}

/**
 * Measurements on the en-face outline (2D, x = anterior, y = superior, mm).
 * Best-fit circle on the posterior and inferior rim of the inferior two-thirds; width-based (Sugaya/Huysmans
 * "d/D") and area-based (PICO-like) anterior bone loss.
 */
/** Star-shaped en-face outline (max projected radius per angular bin) and the matching 3D rim points. */
function buildOutline(pts, O, ant, sup, n, zMean, B) {
  const rad = new Float64Array(B).fill(-1), who = new Int32Array(B).fill(-1);
  for (let q = 0; q < pts.length; q++) {
    const d = sub(pts[q], O);
    const x = dot(d, ant), y = dot(d, sup), r = Math.hypot(x, y);
    const b = Math.floor(((Math.atan2(y, x) + Math.PI) / (2 * Math.PI)) * B) % B;
    if (r > rad[b]) { rad[b] = r; who[b] = q; }
  }
  const filled = Float64Array.from(rad);
  for (let b = 0; b < B; b++) if (filled[b] < 0) {
    let l = b, r = b, s = 0;
    while (filled[(l + B) % B] < 0 && s < B) { l--; s++; }
    s = 0; while (filled[r % B] < 0 && s < B) { r++; s++; }
    const a = filled[(l + B) % B], c = filled[r % B];
    filled[b] = a + ((c - a) * (b - l)) / Math.max(1, r - l);
  }
  // median (±5 bins) then mean (±4 bins) of the radius: rim noise without rounding real corners much
  const med = new Float64Array(B);
  for (let b = 0; b < B; b++) {
    const w = [];
    for (let k = -5; k <= 5; k++) w.push(filled[(b + k + B) % B]);
    w.sort((a, c) => a - c);
    med[b] = w[5];
  }
  const outline = [], rim3 = [];
  for (let b = 0; b < B; b++) {
    let m = 0;
    for (let k = -4; k <= 4; k++) m += med[(b + k + B) % B];
    m /= 9;
    const th = ((b + 0.5) / B) * 2 * Math.PI - Math.PI;
    const x = m * Math.cos(th), y = m * Math.sin(th);
    outline.push([x, y]);
    const z = who[b] >= 0 ? dot(sub(pts[who[b]], O), n) : zMean;
    rim3.push(add(add(add(O, mul(ant, x)), mul(sup, y)), mul(n, z)));
  }
  return { outline, rim3 };
}

export function measureOutline(outline, o = GLENOID_DEFAULTS) {
  let yMin = Infinity, yMax = -Infinity, xMin = Infinity, xMax = -Infinity;
  for (const [x, y] of outline) { yMin = Math.min(yMin, y); yMax = Math.max(yMax, y); xMin = Math.min(xMin, x); xMax = Math.max(xMax, x); }
  const height = yMax - yMin;
  const yCut = yMin + o.inferiorFraction * height;
  const inf = outline.filter(([, y]) => y <= yCut);
  const fit = consensusCircle(inf, height, o);
  if (!fit) return { height, circle: null };
  const [cx, cy] = fit.c, r = fit.r, D = 2 * r;
  const xs = polyCrossingsX(outline, cy);
  const xa = xs.length ? xs[xs.length - 1] : cx + r, xp = xs.length ? xs[0] : cx - r;
  const defectWidth = Math.max(0, cx + r - xa);
  const widthAtCentre = xa - xp;
  // area: part of the circle (anterior half) not covered by the glenoid outline
  const h = 0.1;
  let inCircle = 0, missing = 0, missingAll = 0;
  for (let y = cy - r; y <= cy + r; y += h) for (let x = cx - r; x <= cx + r; x += h) {
    if ((x - cx) ** 2 + (y - cy) ** 2 > r * r) continue;
    inCircle++;
    if (!inPoly(outline, x, y)) { missingAll++; if (x > cx) missing++; }
  }
  // maximum width perpendicular to the height axis
  let width = 0, widthY = 0;
  for (let y = yMin + 1; y < yMax - 1; y += 0.25) {
    const c = polyCrossingsX(outline, y);
    if (c.length >= 2 && c[c.length - 1] - c[0] > width) { width = c[c.length - 1] - c[0]; widthY = y; }
  }
  return {
    height, width, widthY, yMin, yMax, xMin, xMax,
    area: Math.abs(polyArea(outline)),
    circle: { c: [cx, cy], r, rms: fit.rms },
    D, defectWidth, widthAtCentre, xa, xp,
    boneLossWidthPct: (100 * defectWidth) / D,
    boneLossAreaPct: (100 * missing) / Math.max(1, inCircle),
    circleUncoveredPct: (100 * missingAll) / Math.max(1, inCircle),
  };
}

/**
 * Best-fit circle of the inferior glenoid, robust to an anterior defect: RANSAC over the inferior rim points. A
 * candidate scores by the rim points lying on it (within inlierMm), minus a penalty for rim points lying clearly
 * OUTSIDE it (the inferior glenoid must fit inside its circle). Points of a defect lie inside the circle, so they
 * neither support nor pull a candidate. The winner is refined by least squares on its inliers.
 */
export function consensusCircle(pts, height, o = GLENOID_DEFAULTS) {
  if (pts.length < 20) return null;
  const rMin = 0.27 * height, rMax = 0.44 * height, tolIn = o.inlierMm, tolOut = o.outsideMm;
  let seed = 12345;
  const rnd = () => { seed = (seed * 1103515245 + 12345) & 0x7fffffff; return seed / 0x7fffffff; };
  const score = (c, r) => {
    let inl = 0, out = 0;
    for (const [x, y] of pts) { const e = Math.hypot(x - c[0], y - c[1]) - r; if (Math.abs(e) < tolIn) inl++; else if (e > tolOut) out++; }
    return inl - o.outsidePenalty * out;
  };
  let best = null, bestS = -Infinity;
  const n = pts.length;
  for (let it = 0; it < o.ransacIters; it++) {
    const i = (rnd() * n) | 0, j = (rnd() * n) | 0, k = (rnd() * n) | 0;
    if (i === j || j === k || i === k) continue;
    const c3 = circle3(pts[i], pts[j], pts[k]);
    if (!c3 || c3.r < rMin || c3.r > rMax) continue;
    const sc = score(c3.c, c3.r);
    if (sc > bestS) { bestS = sc; best = c3; }
  }
  if (!best) return fitCircle2(pts);
  let fit = { c: best.c, r: best.r, rms: 0 };
  for (let round = 0; round < 4; round++) {
    const inl = pts.filter(([x, y]) => Math.abs(Math.hypot(x - fit.c[0], y - fit.c[1]) - fit.r) < Math.max(tolIn, 1.2 * (fit.rms || 0)));
    if (inl.length < 12) break;
    const f2 = fitCircle2(inl);
    if (!f2 || f2.r < rMin || f2.r > rMax) break;
    fit = f2;
  }
  return fit;
}

function circle3(a, b, c) {
  const ax = a[0], ay = a[1], bx = b[0], by = b[1], cx = c[0], cy = c[1];
  const d = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by));
  if (Math.abs(d) < 1e-9) return null;
  const ux = ((ax * ax + ay * ay) * (by - cy) + (bx * bx + by * by) * (cy - ay) + (cx * cx + cy * cy) * (ay - by)) / d;
  const uy = ((ax * ax + ay * ay) * (cx - bx) + (bx * bx + by * by) * (ax - cx) + (cx * cx + cy * cy) * (bx - ax)) / d;
  return { c: [ux, uy], r: Math.hypot(ax - ux, ay - uy) };
}

/** Contralateral comparison: injured and contralateral outline measurements (both 2D, x anterior / y superior). */
export function compareGlenoids(inj, con) {
  if (!inj.circle || !con.circle) return null;
  const Dc = con.D;
  const trueWidthLossPct = (100 * Math.max(0, Dc - inj.widthAtCentre)) / Dc;
  // area: register the contralateral outline on the injured one using the posterior-inferior rim (2D ICP, rigid)
  const src = con.outline.filter(([x, y]) => {
    let th = Math.atan2(y - con.circle.c[1], x - con.circle.c[0]) * DEG; if (th < 0) th += 360;
    return th >= 115 && th <= 305;
  });
  let tx = inj.circle.c[0] - con.circle.c[0], ty = inj.circle.c[1] - con.circle.c[1], th = 0;
  const tgt = inj.outline;
  for (let it = 0; it < 30; it++) {
    const c = Math.cos(th), s = Math.sin(th);
    const pairs = [];
    for (const [x, y] of src) {
      const X = c * x - s * y + tx, Y = s * x + c * y + ty;
      let best = null, bd = Infinity;
      for (const q of tgt) { const d = (q[0] - X) ** 2 + (q[1] - Y) ** 2; if (d < bd) { bd = d; best = q; } }
      if (bd < 16) pairs.push([[x, y], best]);
    }
    if (pairs.length < 10) break;
    // closed-form 2D Procrustes (rotation + translation)
    let mx = 0, my = 0, qx = 0, qy = 0;
    for (const [p, q] of pairs) { mx += p[0]; my += p[1]; qx += q[0]; qy += q[1]; }
    mx /= pairs.length; my /= pairs.length; qx /= pairs.length; qy /= pairs.length;
    let sxx = 0, sxy = 0;
    for (const [p, q] of pairs) {
      const ax = p[0] - mx, ay = p[1] - my, bx = q[0] - qx, by = q[1] - qy;
      sxx += ax * bx + ay * by; sxy += ax * by - ay * bx;
    }
    const nth = Math.atan2(sxy, sxx);
    const ntx = qx - (Math.cos(nth) * mx - Math.sin(nth) * my), nty = qy - (Math.sin(nth) * mx + Math.cos(nth) * my);
    const done = Math.abs(nth - th) < 1e-5 && Math.abs(ntx - tx) < 1e-4 && Math.abs(nty - ty) < 1e-4;
    th = nth; tx = ntx; ty = nty;
    if (done) break;
  }
  const c = Math.cos(th), s = Math.sin(th);
  const conReg = con.outline.map(([x, y]) => [c * x - s * y + tx, s * x + c * y + ty]);
  const h = 0.1;
  let conArea = 0, lost = 0;
  let bx0 = Infinity, bx1 = -Infinity, by0 = Infinity, by1 = -Infinity;
  for (const [x, y] of conReg) { bx0 = Math.min(bx0, x); bx1 = Math.max(bx1, x); by0 = Math.min(by0, y); by1 = Math.max(by1, y); }
  for (let y = by0; y <= by1; y += h) for (let x = bx0; x <= bx1; x += h) {
    if (!inPoly(conReg, x, y)) continue;
    conArea++;
    if (!inPoly(tgt, x, y)) lost++;
  }
  return {
    contralateralD: Dc,
    trueWidthLossPct,
    trueAreaLossPct: (100 * lost) / Math.max(1, conArea),
    registeredOutline: conReg,
    heightDiff: inj.height - con.height,
  };
}

/** measureOutline after aligning the superior axis with the line from the best-fit circle centre to the top point. */
export function measureWithAxis(outline, o = GLENOID_DEFAULTS) {
  let pts = outline, res = measureOutline(pts, o);
  for (let it = 0; it < 4 && res.circle; it++) {
    let top = pts[0];
    for (const q of pts) if (q[1] > top[1]) top = q;
    const phi = Math.atan2(top[0] - res.circle.c[0], top[1] - res.circle.c[1]);
    if (Math.abs(phi) < 1e-4) break;
    const c = Math.cos(phi), s = Math.sin(phi);
    pts = pts.map(([x, y]) => [c * x - s * y, s * x + c * y]);
    res = measureOutline(pts, o);
  }
  return { ...res, outline: pts };
}
