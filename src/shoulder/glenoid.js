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
  cup: true, cupTolMm: 3.5, heightTolMm: 1.5, cupCentralMm: 9,
  stepMm: 0.25,
  bins: 720,
  circleArc: [115, 305], // (legacy) polar range used by the contralateral registration
  ransacIters: 1500, inlierMm: 0.6, outsideMm: 1.2, outsidePenalty: 3,
  inferiorFraction: 2 / 3,
  // the posterior half and the inferior pole of the rim are intact in anterior instability: there the circle may not
  // stand off the bone either (a circle bigger than the inferior glenoid inflates D and fakes an anterior defect).
  // Angles from the circle centre, 0 = anterior, 90 = superior.
  intactArc: [95, 290], insidePenalty: 1,
  // stepped-off (malunited) rim fragments: bone that sits on a shelf below the articular concavity is not articular
  // glenoid even when it is fused to the scapula. Along each direction from the circle centre the face is cut where it
  // first sinks stepSinkMm below the cup sphere if, further out, it stays on a flat shelf (>= stepShelfMm long, within
  // ±stepFlatMm, mean sink >= stepShelfSinkMm) or rises back towards the head by stepRiseMm (a separate fragment).
  stepOff: true, stepSinkMm: 1.5, stepShelfMm: 2.5, stepFlatMm: 0.35, stepShelfSinkMm: 2.0, stepRiseMm: 0.8, stepGapMm: 4, stepSectorDeg: 5, stepSkipDeg: [45, 200],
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
      if (f2.n > 0.6 * face.n) {
        face = f2; face.cup = { center: sph.c, radius: sph.r, rms: sph.rms };
        // glenoid height from a strict cup (the looser trace that best follows the rim for the circle also climbs
        // onto the supraglenoid tubercle: +3.3 mm vs 3-matic in 19 normal cadaver glenoids, +1.6 mm strict)
        const fs = castFace(g, C, R, T, gdir, { ...o, cupTolMm: o.heightTolMm }, null, { c: sph.c, r: sph.r });
        if (fs.n > 0.4 * f2.n) face.strictPoints = fs.points;
      }
    }
  }
  if (o.silhouette) {
    const rp = face.rim.map((q) => face.points[q]);
    let n1 = fitPlane(rp.length >= 12 ? rp : face.points).n;
    if (dot(n1, sub(C, face.points[0])) < 0) n1 = mul(n1, -1);
    const f2 = castFace(g, C, R, T, gdir, o, n1);
    if (f2.n > 0.5 * face.n) face = f2;
  }
  let pts = face.points;
  const rimIdx = face.rim;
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
  let strictPoints = face.strictPoints;
  const measurePts = () => {
    for (let pass = 0; pass < 3; pass++) {
      ant = unit(cross(n, sup));
      if (ant[1] > 0) ant = mul(ant, -1); // anterior = patient -y
      ({ outline, rim3 } = buildOutline(pts, O, ant, sup, n, zMean, o.bins));
      let heightMm;
      if (strictPoints) {
        let lo = Infinity, hi = -Infinity;
        for (const p of strictPoints) { const v = dot(sub(p, O), sup); lo = Math.min(lo, v); hi = Math.max(hi, v); }
        let ylo = Infinity, yhi = -Infinity; for (const q of outline) { ylo = Math.min(ylo, q[1]); yhi = Math.max(yhi, q[1]); }
        if (hi - lo > 0.9 * (yhi - ylo) && hi - lo <= yhi - ylo) heightMm = hi - lo;
      }
      res = measureOutline(outline, heightMm ? { ...o, heightMm } : o);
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
  };
  measurePts();
  // 5. stepped-off rim fragments (malunited bony Bankart): bone fused to the rim but sunk on a shelf below the
  // articular concavity does not carry the head, so it is removed from the face and counted as bone loss.
  let stepOff = null;
  if (o.stepOff && face.cup && res.circle) {
    const cc = face.cup.center, cr = face.cup.radius;
    const P2 = (p) => { const d = sub(p, O); return [dot(d, ant), dot(d, sup)]; };
    const sinkOf = (p) => len(sub(p, cc)) - cr;
    const P = pts.map(P2), sk = pts.map(sinkOf);
    const so = stepOffSectors(P, sk, res.circle.c, o);
    if (so.sectors.length) {
      const NS = so.cut.length, c0 = res.circle.c.slice();
      const out = (xy) => {
        const x = xy[0] - c0[0], y = xy[1] - c0[1];
        let th = Math.atan2(y, x) * DEG; if (th < 0) th += 360;
        return Math.hypot(x, y) > so.cut[Math.floor(th / o.stepSectorDeg) % NS];
      };
      const keep = [], dropped = [];
      const cells = face.cells;
      for (let q = 0; q < pts.length; q++) {
        if (out(P[q])) { dropped.push(q); if (cells) face.mask[cells[q]] = 0; } else keep.push(q);
      }
      if (dropped.length >= 30 && keep.length > 0.6 * pts.length) {
        const before = { boneLossWidthPct: res.boneLossWidthPct, boneLossAreaPct: res.boneLossAreaPct, D: res.D };
        const dropPts = dropped.map((q) => pts[q]);
        pts = keep.map((q) => pts[q]);
        if (strictPoints) strictPoints = strictPoints.filter((p) => !out(P2(p)));
        measurePts();
        let sumSink = 0; for (const q of dropped) sumSink += sk[q];
        stepOff = {
          sectors: so.sectors, before,
          areaMm2: 0, // filled below from the en-face footprint
          meanSinkMm: sumSink / dropped.length,
          xyz: dropPts.map((p) => { const d = sub(p, O); return [dot(d, ant), dot(d, sup), dot(d, n)]; }),
        };
        // en-face footprint area of the stepped-off bone (0.5 mm cells)
        const cellsSeen = new Set();
        for (const p of stepOff.xyz) cellsSeen.add(Math.round(p[0] * 2) + ':' + Math.round(p[1] * 2));
        stepOff.areaMm2 = cellsSeen.size * 0.25;
        // centroid (en face) for labels; footprint cells (1 mm) for colouring the models
        let sx = 0, sy = 0, sz = 0; for (const p of stepOff.xyz) { sx += p[0]; sy += p[1]; sz += p[2]; }
        stepOff.centre = [sx / stepOff.xyz.length, sy / stepOff.xyz.length, sz / stepOff.xyz.length];
        const cellSet = new Set(stepOff.xyz.map((p) => Math.round(p[0]) + ':' + Math.round(p[1])));
        stepOff.cells = [...cellSet].map((k) => k.split(':').map(Number));
        delete stepOff.xyz;
      } else if (cells) for (const q of dropped) face.mask[cells[q]] = 1;
    }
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
  // face point cloud in en-face coordinates (x anterior, y superior, z lateral), downsampled, for the 3D measures
  const faceXYZ = [];
  const fstep = Math.max(1, Math.floor(pts.length / 6000));
  for (let q = 0; q < pts.length; q += fstep) { const d = sub(pts[q], O); faceXYZ.push([dot(d, ant), dot(d, sup), dot(d, n)]); }
  const rimXYZ = rim3.map((p) => { const d = sub(p, O); return [dot(d, ant), dot(d, sup), dot(d, n)]; });
  const cupXYZ = face.cup ? (() => { const d = sub(face.cup.center, O); return { c: [dot(d, ant), dot(d, sup), dot(d, n)], r: face.cup.radius }; })() : null;
  const m3 = glenoid3D({ ...res, outline }, faceXYZ, rimXYZ, cupXYZ, R);
  return {
    origin: O, n, sup, ant, zMean,
    outline, rim3, circle3,
    ...res, ...m3,
    faceXYZ, rimXYZ, cupXYZ, headRadius: R,
    concavityMm: deep,
    headToFaceMm: face.minGap,
    stepOff,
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
  const points = [], rim = [], cells = [];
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
    points.push(add(C, mul(d, t))); cells.push(q);
    sumD[0] += d[0]; sumD[1] += d[1]; sumD[2] += d[2];
    // rim: a 4-neighbour is outside the face
    let edge = false;
    for (const [da, db] of [[1, 0], [-1, 0], [0, 1], [0, -1]]) {
      const aa = a + da, bb = b + db;
      if (aa < 0 || bb < 0 || aa >= size || bb >= size || outside[aa + size * bb]) { edge = true; break; }
    }
    if (edge) rim.push(idx);
  }
  return { n: points.length, points, rim, cells, meanDir: sumD, e1, e2, size, mask, tgrid, minGap };
}

/**
 * Stepped-off rim: en-face points P ([x anterior, y superior], with sink s = mm below the cup sphere) are profiled
 * radially from the circle centre c in sectors; returns { cut: Float64Array(sector radius or Infinity), sectors }.
 * A sector is cut where the profile first reaches stepSinkMm when, beyond it, the bone forms a flat shelf or rises
 * back (a malunited / displaced rim fragment) rather than falling away as a normal rim does.
 */
export function stepOffSectors(P, s, c, o = GLENOID_DEFAULTS) {
  const NS = Math.round(360 / o.stepSectorDeg), dr = 0.5, NR = 64; // rings to 32 mm
  const cut = new Float64Array(NS).fill(Infinity);
  const prof = Array.from({ length: NS }, () => Array.from({ length: NR }, () => []));
  for (let q = 0; q < P.length; q++) {
    const x = P[q][0] - c[0], y = P[q][1] - c[1];
    const r = Math.hypot(x, y), ri = Math.floor(r / dr);
    if (ri >= NR) continue;
    let th = Math.atan2(y, x) * DEG; if (th < 0) th += 360;
    const sc = Math.floor(th / o.stepSectorDeg) % NS;
    // each point feeds its own and the neighbouring sectors (±1.5 sectors of smoothing)
    for (let k = -1; k <= 1; k++) prof[(sc + k + NS) % NS][ri].push(s[q]);
  }
  const found = [];
  for (let sc = 0; sc < NS; sc++) {
    const mid = (sc + 0.5) * o.stepSectorDeg;
    if (o.stepSkipDeg && mid > o.stepSkipDeg[0] && mid < o.stepSkipDeg[1]) continue; // superior and posterosuperior rim: tubercle, notch, no Bankart
    const m = prof[sc].map((v) => { if (v.length < 3) return NaN; v.sort((a, b) => a - b); return v[v.length >> 1]; });
    // first ring (outwards from 4 mm) where the sink reaches stepSinkMm
    let i1 = -1;
    for (let i = Math.round(4 / dr); i < NR; i++) { if (!Number.isFinite(m[i])) break; if (m[i] >= o.stepSinkMm) { i1 = i; break; } }
    if (i1 < 0) continue;
    // the face may continue beyond a short gap (a cleft deeper than the cup tolerance): that is a separate fragment
    let end = i1, gap = false;
    for (let i = i1 + 1; i < NR; i++) {
      if (Number.isFinite(m[i])) { end = i; continue; }
      let k = i; while (k < NR && !Number.isFinite(m[k])) k++;
      if (k < NR && (k - i) * dr <= o.stepGapMm) { gap = true; i = k - 1; continue; }
      break;
    }
    let hit = gap ? 'gap' : false;
    // rise back towards the head beyond the deepest point so far
    let mx = m[i1];
    for (let i = i1 + 1; i <= end && !hit; i++) { if (!Number.isFinite(m[i])) continue; mx = Math.max(mx, m[i]); if (mx - m[i] >= o.stepRiseMm && m[i] >= o.stepSinkMm - 0.5) hit = 'rise'; }
    // flat shelf: a run of rings whose sinks stay within ±stepFlatMm of their mean
    const need = Math.round(o.stepShelfMm / dr);
    for (let a = i1; a + need <= end + 1 && !hit; a++) {
      let lo = Infinity, hi = -Infinity, sum = 0;
      for (let i = a; i < a + need; i++) { if (!Number.isFinite(m[i])) { lo = -Infinity; break; } lo = Math.min(lo, m[i]); hi = Math.max(hi, m[i]); sum += m[i]; }
      if (hi - lo <= 2 * o.stepFlatMm && sum / need >= o.stepShelfSinkMm) hit = 'shelf';
    }
    if (!hit) continue;
    // cut where the sink crosses stepSinkMm (interpolated between rings)
    const a = m[i1 - 1], b = m[i1];
    const f = Number.isFinite(a) && b > a ? (o.stepSinkMm - a) / (b - a) : 0;
    cut[sc] = (i1 - 1 + f + 0.5) * dr;
    found.push({ deg: (sc + 0.5) * o.stepSectorDeg, r: cut[sc], kind: hit });
  }
  // isolated single cut sectors are noise; a fragment spans at least 3 neighbouring sectors (15°)
  const keep = new Uint8Array(NS);
  for (let sc = 0; sc < NS; sc++) {
    if (!Number.isFinite(cut[sc])) continue;
    let run = 1;
    for (let k = 1; k < NS && Number.isFinite(cut[(sc + k) % NS]); k++) run++;
    for (let k = 1; k < NS && Number.isFinite(cut[(sc - k + NS) % NS]); k++) run++;
    if (run >= 3) keep[sc] = 1;
  }
  for (let sc = 0; sc < NS; sc++) if (!keep[sc]) cut[sc] = Infinity;
  return { cut, sectors: found.filter((f) => keep[Math.floor(f.deg / o.stepSectorDeg) % NS]) };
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
  if (o !== GLENOID_DEFAULTS) o = { ...GLENOID_DEFAULTS, ...o };
  if (o.lossSide === 'posterior') {
    // posterior bone loss: mirror anterior <-> posterior, measure, mirror back
    const m = measureOutline(outline.map(([x, y]) => [-x, y]), { ...o, lossSide: 'anterior', circle: o.circle ? { c: [-o.circle.c[0], o.circle.c[1]], r: o.circle.r } : null });
    if (!m.circle) return m;
    return { ...m, circle: { ...m.circle, c: [-m.circle.c[0], m.circle.c[1]] }, xa: -m.xp, xp: -m.xa, xMin: -m.xMax, xMax: -m.xMin, lossSide: 'posterior' };
  }
  let yMin = Infinity, yMax = -Infinity, xMin = Infinity, xMax = -Infinity;
  for (const [x, y] of outline) { yMin = Math.min(yMin, y); yMax = Math.max(yMax, y); xMin = Math.min(xMin, x); xMax = Math.max(xMax, x); }
  const height = o.heightMm || yMax - yMin; // o.heightMm: measured separately (strict cup), see analyzeGlenoid
  const yCut = yMin + o.inferiorFraction * (yMax - yMin);
  const inf = outline.filter(([, y]) => y <= yCut);
  // o.circle: a circle set by hand ({c:[x,y], r}); otherwise the automatic best-fit circle
  const fit = o.circle ? { c: o.circle.c.slice(), r: o.circle.r, rms: NaN, manual: true } : consensusCircle(inf, height, o);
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
    circle: { c: [cx, cy], r, rms: fit.rms, manual: !!fit.manual },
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
  // radius range from the glenoid height (height is kept by anterior bone loss): in normal glenoids the inferior
  // circle diameter is 2r = 0.768 x height - 1.2 mm (R2 0.82, PMID 38302596), ~0.68-0.77 x height; allow 0.60-0.80
  const rMin = Math.max(0.27 * height, (o.dhMin ?? 0.60) * height / 2), rMax = Math.min(0.44 * height, (o.dhMax ?? 0.80) * height / 2);
  const tolIn = o.inlierMm, tolOut = o.outsideMm;
  let seed = 12345;
  const rnd = () => { seed = (seed * 1103515245 + 12345) & 0x7fffffff; return seed / 0x7fffffff; };
  const [a0, a1] = o.intactArc || [0, 0];
  const intact = (x, y, c) => { let th = Math.atan2(y - c[1], x - c[0]) * DEG; if (th < 0) th += 360; return th >= a0 && th <= a1; };
  const score = (c, r) => {
    let inl = 0, out = 0, ins = 0;
    for (const [x, y] of pts) {
      const e = Math.hypot(x - c[0], y - c[1]) - r;
      if (Math.abs(e) < tolIn) inl++; else if (e > tolOut) out++;
      else if (e < -tolOut && o.insidePenalty && intact(x, y, c)) ins++;
    }
    return inl - o.outsidePenalty * out - (o.insidePenalty || 0) * ins;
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
    let f2 = fitCircle2(inl);
    if (f2 && (f2.r < rMin || f2.r > rMax)) f2 = fitCentre(inl, Math.max(rMin, Math.min(rMax, f2.r)), fit.c); // keep r in the plausible range
    if (!f2) break;
    fit = f2;
  }
  return fit;
}

/** Least-squares centre for a fixed radius (Gauss-Newton). */
function fitCentre(pts, r, c0) {
  let [cx, cy] = c0;
  for (let it = 0; it < 20; it++) {
    let a11 = 0, a12 = 0, a22 = 0, b1 = 0, b2 = 0;
    for (const [x, y] of pts) {
      const dx = cx - x, dy = cy - y, d = Math.hypot(dx, dy) || 1e-9, e = d - r, jx = dx / d, jy = dy / d;
      a11 += jx * jx; a12 += jx * jy; a22 += jy * jy; b1 -= jx * e; b2 -= jy * e;
    }
    const det = a11 * a22 - a12 * a12;
    if (Math.abs(det) < 1e-12) break;
    const sx = (a22 * b1 - a12 * b2) / det, sy = (a11 * b2 - a12 * b1) / det;
    cx += sx; cy += sy;
    if (Math.hypot(sx, sy) < 1e-4) break;
  }
  let ss = 0; for (const [x, y] of pts) ss += (Math.hypot(x - cx, y - cy) - r) ** 2;
  return { c: [cx, cy], r, rms: Math.sqrt(ss / pts.length) };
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

/**
 * 3D measures of the glenoid from its face point cloud (en-face coordinates: x anterior, y superior, z lateral):
 *  - surface3dLossPct: missing share of the best-fit circle measured on the concave articular surface (each en-face
 *    area element weighted by its true surface area on the cup sphere), cf. the anatomic concave surface area method
 *    (PMID 34159213: 3D surface method 9.4% vs 2D best-fit circle 14.3% in the same shoulders).
 *  - bssr: bony shoulder stability ratio (Moroder 2015; Wermers 2021): concavity depth d under the line joining the
 *    two rim apexes in a section through the circle centre, with the humeral head radius r:
 *    BSSR = tan(acos((r - d) / r)) (%). bssrAP: anterior-posterior section; bssrClock: by direction.
 */
export function glenoid3D(m, faceXYZ, rimXYZ, cup, headR) {
  const out = {};
  if (!m.circle || !faceXYZ || !faceXYZ.length) return out;
  const [cx, cy] = m.circle.c, r = m.circle.r;
  // 3D surface loss inside the circle
  if (cup) {
    const [ux, uy] = cup.c, Rc = cup.r, h = 0.25;
    let tot = 0, miss = 0;
    for (let y = cy - r; y <= cy + r; y += h) for (let x = cx - r; x <= cx + r; x += h) {
      if ((x - cx) ** 2 + (y - cy) ** 2 > r * r) continue;
      const rho2 = (x - ux) ** 2 + (y - uy) ** 2;
      const w = 1 / Math.sqrt(Math.max(0.05, 1 - rho2 / (Rc * Rc)));
      tot += w;
      if (x > cx && !inPoly(m.outline, x, y)) miss += w;
    }
    out.surface3dLossPct = (100 * miss) / Math.max(1e-9, tot);
  }
  // concavity sections
  const rimAt = (phi) => {
    // rim point whose direction from the circle centre is nearest phi
    let best = null, bd = Infinity;
    for (const p of rimXYZ) {
      let d = Math.atan2(p[1] - cy, p[0] - cx) - phi;
      d = Math.abs(Math.atan2(Math.sin(d), Math.cos(d)));
      if (d < bd) { bd = d; best = p; }
    }
    return best;
  };
  const section = (phi) => {
    const ux = Math.cos(phi), uy = Math.sin(phi);
    const a = rimAt(phi), b = rimAt(phi + Math.PI);
    if (!a || !b) return null;
    const sa = (a[0] - cx) * ux + (a[1] - cy) * uy, sb = (b[0] - cx) * ux + (b[1] - cy) * uy;
    if (!(sa > 3 && sb < -3)) return null;
    let depth = 0;
    for (const p of faceXYZ) {
      const dx = p[0] - cx, dy = p[1] - cy;
      if (Math.abs(-dx * uy + dy * ux) > 0.9) continue; // within 0.9 mm of the section plane
      const s = dx * ux + dy * uy;
      if (s <= sb || s >= sa) continue;
      const zl = b[2] + ((a[2] - b[2]) * (s - sb)) / (sa - sb); // rim-to-rim line
      depth = Math.max(depth, zl - p[2]);
    }
    const k = Math.max(0, Math.min(0.999, (headR - depth) / headR));
    return { depth, width: sa - sb, bssr: 100 * Math.tan(Math.acos(k)), rimA: a, rimB: b };
  };
  const ap = section(0);
  if (ap) { out.bssrAP = ap.bssr; out.concavityDepthAP = ap.depth; }
  out.bssrClock = [];
  for (let deg = 0; deg < 180; deg += 15) { const sc = section((deg * Math.PI) / 180); out.bssrClock.push({ deg, bssr: sc ? sc.bssr : null, depth: sc ? sc.depth : null }); }
  return out;
}
