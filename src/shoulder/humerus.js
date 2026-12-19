// Humeral head: shaft axis, best-fit sphere of the articular surface, deviation map, anatomical neck, Hill-Sachs lesion,
// rotator-cuff footprint margin and Hill-Sachs interval (HSI).
//
// Coordinates on the head are (beta, omega) about the humeral shaft axis through the head centre: beta = angle from
// the proximal shaft direction (0 = top), omega = azimuth (0 = lateral, +90 = posterior, 180 = medial). Moving
// "medially across the posterior head", the direction in which the glenoid track and the HSI are measured on a
// posterior view of the humerus, is moving in omega.
import { fitSphere, mulberry32, fibDirs } from './ctlib.js';
import { HUMERUS } from './segment.js';
import { sub, add, mul, dot, cross, len, unit, perpTo, pca3, DEG, RAD } from './vec.js';

export const HUMERUS_DEFAULTS = {
  betaStep: 1, omegaStep: 1, mapBetaMax: 100, // deviation map rows (beta 0..100)
  defectTolMm: 1.5, // minimum depth below the sphere for Hill-Sachs
  minHsAreaMm2: 25,
  // azimuth window (0 = lateral, 90 = posterior). Down to -15: a scan taken with the arm internally rotated turns a
  // posterolateral lesion towards lateral (real Hill-Sachs at -4..29 deg in the Zenodo 19077748 patients)
  omegaMin: -15, omegaMax: 165,
  minCapDepthMm: -99, // (cap position is too uncertain on real heads to require depth inside it)
  minDepthMm: 2.5, betaMax: 74, // lesion centroid in the upper head; the posterior "bare area" (normal) sits lower, β ≈ 72-77 in normal cadavers and VHP-M, true lesions 47-71
  maxDepthPerRootArea: 0.5, // near the top of the head (beta < deepBetaMin)
  maxDepthPerRootAreaLow: 0.7, deepBetaMin: 35, // posterolateral head, where real (sometimes deep) impaction lesions lie
  definiteDepthMm: 3.5, // shallower lesions are reported as "possible" (could be the normal bare-area sulcus)
  stepMm: 0.2,
  hsLinkCells: 3, // deficit cells up to this many map cells (1 deg) apart form one lesion
};

/** Shaft axis (distal unit vector) from humerus voxels well below the head. */
export function shaftAxis(seg, C) {
  const g = seg.grid, [nx, ny, nz] = g.dims, L = seg.labels;
  const far = [];
  for (let k = 0; k < nz; k += 1) for (let j = 0; j < ny; j += 1) for (let i = 0; i < nx; i += 1) {
    if (L[i + nx * (j + ny * k)] !== HUMERUS) continue;
    const p = g.toWorld(i, j, k);
    if (Math.hypot(p[0] - C[0], p[1] - C[1], p[2] - C[2]) > 45) far.push(p);
  }
  const voxMm3 = g.voxel ** 3;
  if (far.length * voxMm3 < 1500) return { s: [0, 0, -1], reliable: false, shaftLengthMm: 0 };
  const P = pca3(far);
  let s = unit(P.vecs[0]);
  if (dot(s, sub(P.c, C)) < 0) s = mul(s, -1);
  // length of shaft available below the head centre
  let maxAlong = 0;
  for (const p of far) maxAlong = Math.max(maxAlong, dot(sub(p, C), s));
  const reliable = maxAlong > 60 && P.vals[0] > 4 * P.vals[1];
  return { s, reliable, shaftLengthMm: maxAlong, shaftCentroid: P.c };
}

/** Outer humeral surface radius along direction d from centre C (ray from outside inwards). NaN if none. */
function surfaceRadius(g, cIdx, d, R, T, st) {
  const di = g.dirIdx(d);
  let hit = -1;
  for (let t = R + 14; t >= R - 12; t -= st) {
    if (g.label(cIdx[0] + di[0] * t, cIdx[1] + di[1] * t, cIdx[2] + di[2] * t) === HUMERUS) { hit = t; break; }
  }
  if (hit < 0) return NaN;
  const Sat = (t) => g.sample(cIdx[0] + di[0] * t, cIdx[1] + di[1] * t, cIdx[2] + di[2] * t);
  let lo = hit, hi = hit + st + 0.4; // lo inside (>= T), hi outside
  if (Sat(lo) >= T && Sat(hi) < T) { for (let it = 0; it < 8; it++) { const m = (lo + hi) / 2; if (Sat(m) >= T) lo = m; else hi = m; } }
  return (lo + hi) / 2;
}

export function analyzeHumerus(seg, head, opts = {}) {
  const o = { ...HUMERUS_DEFAULTS, ...opts };
  const g = seg.grid, T = seg.thr;
  let C = head.center, R = head.radius;
  // 1. refine the articular sphere from the segmented humerus surface
  const dirs = fibDirs(6000);
  const rng = mulberry32(4242);
  for (let pass = 0; pass < 2; pass++) {
    const cIdx = g.toIdx(C);
    const pts = new Float64Array(dirs.length);
    let n = 0;
    for (let q = 0; q < dirs.length / 3; q++) {
      const d = [dirs[3 * q], dirs[3 * q + 1], dirs[3 * q + 2]];
      const r = surfaceRadius(g, cIdx, d, R, T, 0.25);
      if (!Number.isFinite(r) || Math.abs(r - R) > 4) continue;
      pts[3 * n] = C[0] + d[0] * r; pts[3 * n + 1] = C[1] + d[1] * r; pts[3 * n + 2] = C[2] + d[2] * r; n++;
    }
    const fit = fitSphere(pts, n, { minR: R - 4, maxR: R + 4, tol: pass ? 0.6 : 1.0, iters: 1200, rng });
    if (!fit) break;
    C = fit.c; R = fit.r; head = { ...head, center: C, radius: R, rms: fit.rms, inliers: fit.nIn };
  }
  // 2. humeral frame
  const sh = shaftAxis(seg, C);
  const s = sh.s, up = mul(s, -1);
  let b2 = unit(perpTo([0, 1, 0], s)); // provisional posterior (scanner frame)
  // 3. deviation map on the (beta, omega) grid
  const nb = Math.floor(o.mapBetaMax / o.betaStep) + 1, nw = Math.round(360 / o.omegaStep);
  let b1 = unit(cross(b2, s)); // provisional
  const cIdx = g.toIdx(C);
  const dirOf = (beta, omega, B1 = b1) => {
    const sb = Math.sin(beta * RAD), cb = Math.cos(beta * RAD);
    return unit(add(mul(up, cb), add(mul(B1, sb * Math.cos(omega * RAD)), mul(b2, sb * Math.sin(omega * RAD)))));
  };
  const computeMap = (step) => {
    const dev = new Float32Array(nb * nw).fill(NaN);
    for (let bi = 0; bi < nb; bi++) for (let wi = 0; wi < nw; wi += step) {
      const r = surfaceRadius(g, cIdx, dirOf(bi * o.betaStep, wi * o.omegaStep - 180), R, T, o.stepMm);
      dev[bi * nw + wi] = r - R;
      for (let k = 1; k < step && wi + k < nw; k++) dev[bi * nw + wi + k] = r - R;
    }
    // 3x3 median of the deviation map (noise at clinical voxel sizes); NaN-aware
    const devS = new Float32Array(nb * nw).fill(NaN);
    const buf = [];
    for (let bi = 0; bi < nb; bi++) for (let wi = 0; wi < nw; wi++) {
      buf.length = 0;
      for (let db = -1; db <= 1; db++) for (let dw = -1; dw <= 1; dw++) {
        const bb = bi + db; if (bb < 0 || bb >= nb) continue;
        const v = dev[bb * nw + ((wi + dw + nw) % nw)];
        if (Number.isFinite(v)) buf.push(v);
      }
      if (buf.length >= 5) { buf.sort((a, b) => a - b); devS[bi * nw + wi] = buf[buf.length >> 1]; }
    }
    return { dev, devS };
  };
  // anatomical frame, independent of how the arm was rotated in the scanner: the greater tuberosity is the bone
  // standing proud of the sphere below the top of the head; the articular surface faces the opposite way. b1 is then
  // the anatomical lateral (opposite the articular centre), b2 posterior.
  let tubAz = null, hAz = null;
  {
    const pm = computeMap(3).devS;
    let cx = 0, cy = 0, wsum = 0;
    for (let bi = Math.round(35 / o.betaStep); bi < nb && bi * o.betaStep <= 85; bi++) {
      const sb = Math.sin(bi * o.betaStep * RAD);
      for (let wi = 0; wi < nw; wi++) {
        const v = pm[bi * nw + wi];
        if (!(v > 1.5)) continue;
        const om = (wi * o.omegaStep - 180) * RAD, wgt = Math.min(v, 8) * sb;
        cx += Math.cos(om) * wgt; cy += Math.sin(om) * wgt; wsum += wgt;
      }
    }
    if (wsum > 0 && Math.hypot(cx, cy) > 0.35 * wsum) tubAz = Math.atan2(cy, cx) * DEG;
    // provisional articular azimuth: the on-sphere surface away from the tuberosity (or, without a clear tuberosity,
    // the medial half in the scanner frame)
    const refAz = tubAz === null ? 180 : tubAz + 180;
    let ax = 0, ay = 0;
    for (let bi = 5; bi < nb && bi * o.betaStep <= 100; bi++) {
      const sb = Math.sin(bi * o.betaStep * RAD);
      for (let wi = 0; wi < nw; wi++) {
        if (!(Math.abs(pm[bi * nw + wi]) < 1.0)) continue;
        const om = wi * o.omegaStep - 180;
        if (Math.cos((om - refAz) * RAD) < 0.2) continue;
        ax += Math.cos(om * RAD) * sb; ay += Math.sin(om * RAD) * sb;
      }
    }
    hAz = ax || ay ? Math.atan2(ay, ax) * DEG : refAz;
    // re-base the frame: b1 opposite the articular azimuth, b2 = posterior-ish perpendicular
    const hdir = dirOf(90, hAz);
    const nb1 = mul(hdir, -1);
    let nb2 = unit(cross(s, nb1));
    if (dot(nb2, b2) < 0) nb2 = mul(nb2, -1);
    b1 = nb1; b2 = nb2;
  }
  const { dev, devS } = computeMap(1);
  const rho = dev.map((v) => v + R);
  const W = (omega) => ((Math.round((omega + 180) / o.omegaStep) % nw) + nw) % nw;
  const devAt = (beta, omega) => {
    const bi = Math.round(beta / o.betaStep);
    if (bi < 0 || bi >= nb) return NaN;
    return devS[bi * nw + W(omega)];
  };
  const toBO = (u) => {
    const beta = Math.acos(Math.max(-1, Math.min(1, dot(u, up)))) * DEG;
    const omega = Math.atan2(dot(u, b2), dot(u, b1)) * DEG;
    return [beta, omega];
  };
  // 4. articular cap axis h and anatomical-neck plane
  // articular axis: centre of the on-sphere surface on the MEDIAL half of the head (the tuberosities and the upper
  // metaphysis also lie near the sphere laterally and would pull a plain average upwards/laterally)
  // start: on-sphere cells away from the tuberosity side (|omega| > 70); then mean-shift: re-centre on the on-sphere
  // cells within 72 degrees of the current axis (an unbiased cap centre when the cap is roughly symmetric)
  const capCentre = (accept) => {
    const a3 = [0, 0, 0];
    for (let bi = 0; bi < nb; bi++) {
      const beta = bi * o.betaStep;
      if (beta < 5 || beta > 110) continue;
      const wgt = Math.sin(beta * RAD);
      for (let wi = 0; wi < nw; wi++) {
        if (!(Math.abs(devS[bi * nw + wi]) < 1.0)) continue;
        const om = wi * o.omegaStep - 180;
        const d = dirOf(beta, om);
        if (!accept(d, om)) continue;
        a3[0] += d[0] * wgt; a3[1] += d[1] * wgt; a3[2] += d[2] * wgt;
      }
    }
    return len(a3) > 0 ? unit(a3) : null;
  };
  // centroid of the on-sphere surface on the medial side (away from the tuberosity); measured inclination on real
  // heads 49-53 degrees from the shaft (neck-shaft ~130); an iterative re-centring drifts onto the head's top
  let h = capCentre((d, om) => Math.cos(om * RAD) < -0.2) || dirOf(45, 180);
  const scannerRotationDeg = hAz; // articular azimuth in the provisional scanner frame (180 = facing straight medially)
  // anatomical bounds on inclination (neck-shaft angle ~120-150 deg)
  {
    const bH = Math.acos(Math.max(-1, Math.min(1, dot(h, up)))) * DEG;
    if (bH < 30 || bH > 60) { const om = Math.atan2(dot(h, b2), dot(h, b1)) * DEG; h = dirOf(Math.max(30, Math.min(60, bH)), om); }
  }
  const hA = unit(perpTo(up, h)), hB = unit(cross(h, hA));
  const marg = [];
  for (let phi = 0; phi < 360; phi += 4) {
    let onSeen = false, runStart = -1, run = 0, m = -1;
    for (let a = 0; a <= 110; a += 0.5) {
      const u = unit(add(mul(h, Math.cos(a * RAD)), mul(add(mul(hA, Math.cos(phi * RAD)), mul(hB, Math.sin(phi * RAD))), Math.sin(a * RAD))));
      const [beta, omega] = toBO(u);
      const v = devAt(beta, omega);
      if (Math.abs(v) < 1.2) { onSeen = true; run = 0; runStart = -1; continue; }
      if (!onSeen) continue;
      if (!(v > -2.0)) { if (runStart < 0) runStart = a; run += 0.5; if (run >= 4) { m = runStart; break; } } else { run = 0; runStart = -1; }
    }
    if (m > 0) marg.push(add(C, mul(unit(add(mul(h, Math.cos(m * RAD)), mul(add(mul(hA, Math.cos(phi * RAD)), mul(hB, Math.sin(phi * RAD))), Math.sin(m * RAD)))), R)));
  }
  // cap half-angle: along each direction from h, the last angle that is still (mostly) on the sphere; a lower
  // percentile across directions ignores the lateral side, where the tuberosity continues near the sphere, and a
  // Hill-Sachs inside the cap does not shorten it (the articular surface resumes beyond the lesion)
  const lastOn = [];
  for (let phi = 0; phi < 360; phi += 4) {
    const dir2 = add(mul(hA, Math.cos(phi * RAD)), mul(hB, Math.sin(phi * RAD)));
    const on = [];
    for (let a2 = 0; a2 <= 100; a2 += 0.5) {
      const u = unit(add(mul(h, Math.cos(a2 * RAD)), mul(dir2, Math.sin(a2 * RAD))));
      const [beta, omega] = toBO(u);
      on.push(Math.abs(devAt(beta, omega)) < 1.2 ? 1 : 0);
    }
    let last = 0;
    for (let k = 8; k < on.length; k++) {
      let c = 0; for (let j = k - 8; j <= k; j++) c += on[j];
      if (on[k] && c >= 6) last = k * 0.5;
    }
    lastOn.push(last);
  }
  lastOn.sort((x, y) => x - y);
  // real heads are not perfect spheres (peripheral deviation > 1 mm is normal), so the estimate is floored at an
  // anatomical 70 degrees (articular arc ~150-160 degrees)
  const capHalf = Math.max(70, Math.min(85, lastOn[Math.floor(0.35 * lastOn.length)]));
  const dPlane = R * Math.cos(capHalf * RAD);
  const hN = h;
  // candidate cells may lie up to 8 degrees beyond the cap (lesions sit at the posterosuperior margin, and the cap
  // estimate is approximate); the lesion must still reach inside the cap (capDepth)
  const dCand = R * Math.cos(Math.min(89, capHalf + 15) * RAD);
  const articular = (u) => dot(u, hN) * R >= dCand - 0.3;
  h = hN;
  const capHalfAngle = Math.acos(Math.max(-1, Math.min(1, dPlane / R))) * DEG;
  // 5. Hill-Sachs: connected deficit on the articular side of the neck plane
  let rmsLocal = head.rms || 0.4;
  const tau = Math.max(o.defectTolMm, 3 * rmsLocal);
  const cand = new Uint8Array(nb * nw);
  for (let bi = 1; bi < nb; bi++) for (let wi = 0; wi < nw; wi++) {
    const v = devS[bi * nw + wi];
    const u = dirOf(bi * o.betaStep, wi * o.omegaStep - 180);
    if (!(v < -tau)) continue;
    if (articular(u)) cand[bi * nw + wi] = 1;
  }
  const compId = new Int32Array(nb * nw);
  const comps = [];
  for (let q = 0; q < nb * nw; q++) {
    if (!cand[q] || compId[q]) continue;
    const id = comps.length + 1, stack = [q], cells = [];
    compId[q] = id;
    while (stack.length) {
      const c = stack.pop(); cells.push(c);
      const bi = (c / nw) | 0, wi = c % nw;
      // deficit cells within L cells of each other belong to one lesion: the deep floor of a crater at the articular
      // margin hangs on by a thin neck of cells, which noise or a slightly different cut otherwise breaks (the depth
      // then halved: 6.8 -> 2.9 mm on one CT with 80 HU of added noise)
      const L = o.hsLinkCells;
      for (let db = -L; db <= L; db++) for (let dw = -L; dw <= L; dw++) {
        if (!db && !dw) continue;
        const b2i = bi + db; if (b2i < 0 || b2i >= nb) continue;
        const w2i = (wi + dw + nw) % nw, r = b2i * nw + w2i;
        if (cand[r] && !compId[r]) { compId[r] = id; stack.push(r); }
      }
    }
    let area = 0, depth = 0, vol = 0, sumB = 0, sumW = [0, 0], capDepth = -Infinity, noFloor = 0;
    for (const c of cells) {
      const bi = (c / nw) | 0, wi = c % nw, beta = bi * o.betaStep;
      const a = R * R * Math.sin(beta * RAD) * (o.betaStep * RAD) * (o.omegaStep * RAD);
      const dv = Number.isFinite(dev[c]) ? dev[c] : devS[c];
      if (!(dv > -11.4)) noFloor++;
      area += a; if (Number.isFinite(dv)) { depth = Math.max(depth, -dv); vol += -dv * a; } sumB += beta * a;
      const om = (wi * o.omegaStep - 180) * RAD; sumW[0] += Math.cos(om) * a; sumW[1] += Math.sin(om) * a;
      // how far inside the articular cap (above the anatomical-neck plane) the lesion reaches, at real depth
      if (-(Number.isFinite(dev[c]) ? dev[c] : devS[c]) > tau + 0.5) {
        const u = dirOf(beta, wi * o.omegaStep - 180);
        capDepth = Math.max(capDepth, dot(u, hN) * R - dPlane);
      }
    }
    comps.push({ id, cells, area, depth, vol, capDepth, noFloor: noFloor / cells.length, beta: sumB / area, omega: Math.atan2(sumW[1], sumW[0]) * DEG });
  }
  // the lesion: posterior / superior, big enough
  // A Hill-Sachs lesion is posterolateral and bites INTO the articular surface; the normal sulcus (bare area) along the
  // anatomical neck is shallow relative to the cap plane and lies at its edge.
  // Rays that find no floor at all (holes in thin cortex, the far side of the neck) are not a lesion.
  const hsCands = comps.filter((c) => c.area >= o.minHsAreaMm2 && c.depth >= Math.max(o.minDepthMm, tau + 0.3) && c.omega > o.omegaMin && c.omega < o.omegaMax
    && c.beta < o.betaMax && c.capDepth >= o.minCapDepthMm && c.noFloor < 0.3
    // impaction craters are wide for their depth; deep narrow clefts are sulci at the head-neck junction
    && c.depth <= (c.beta >= o.deepBetaMin ? o.maxDepthPerRootAreaLow : o.maxDepthPerRootArea) * Math.sqrt(c.area))
    .sort((a, b) => b.vol - a.vol);
  // reverse Hill-Sachs (McLaughlin) lesion of posterior dislocation: anteromedial articular surface, medial to the
  // lesser tuberosity and the bicipital groove (anatomical omega -172..-115; the groove and the lesser tuberosity margin
  // lie nearer -100 and must not count), on the articular cap
  const rhsCands = comps.filter((c) => c.area >= o.minHsAreaMm2 && c.depth >= Math.max(o.minDepthMm, tau + 0.3) && c.omega > -172 && c.omega < -115
    && c.beta > 25 && c.beta < 82 && c.noFloor < 0.3 && c.depth <= o.maxDepthPerRootAreaLow * Math.sqrt(c.area)).sort((a, b) => b.vol - a.vol);
  const rhsComp = rhsCands[0] || null;
  const hsComp = hsCands[0] || null;
  const hsMask = new Uint8Array(nb * nw);
  let hs = null;
  if (hsComp) {
    for (const c of hsComp.cells) hsMask[c] = 1;
    hs = measureHS(hsComp, { C, R, dev, nb, nw, o, dirOf, toBO, articular, s, up, b1, b2 });
    hs.grade = hsComp.depth >= o.definiteDepthMm ? 'definite' : 'possible';
  }
  let reverseHs = null;
  if (rhsComp) {
    for (const c of rhsComp.cells) if (!hsMask[c]) hsMask[c] = 2;
    const capArea = 2 * Math.PI * R * R * (1 - Math.cos(capHalfAngle * RAD));
    const pts = rhsComp.cells.map((c) => add(C, mul(dirOf(((c / nw) | 0) * o.betaStep, (c % nw) * o.omegaStep - 180), R)));
    const cen = unit(sub(pts.reduce((a, p) => add(a, p), [0, 0, 0]).map((v) => v / pts.length), C));
    reverseHs = { areaMm2: rhsComp.area, depthMm: rhsComp.depth, volumeMm3: rhsComp.vol, beta: rhsComp.beta, omega: rhsComp.omega,
      articularPct: (100 * rhsComp.area) / capArea, centre: add(C, mul(cen, R)), grade: rhsComp.depth >= o.definiteDepthMm ? 'definite' : 'possible' };
  }
  return {
    reverseHs,
    head: { center: C, radius: R, rms: head.rms, inliers: head.inliers }, tuberosityAz: tubAz, scannerRotationDeg,
    shaft: sh, s, up, b1, b2, h, capHalfAngle, neckPlane: { n: hN, d: dPlane },
    grid: { nb, nw, betaStep: o.betaStep, omegaStep: o.omegaStep, dev, hsMask },
    hs, tau,
    otherDefects: hsCands.slice(1).map((c) => ({ areaMm2: c.area, depthMm: c.depth, beta: c.beta, omega: c.omega })),
    dev, hsMaskFull: hsMask, comps: comps.filter((c) => c.area >= 10).map((c) => ({ area: c.area, depth: c.depth, beta: c.beta, omega: c.omega, capDepth: c.capDepth, noFloor: c.noFloor })),
  };
}

function robustPlane(pts, tol, accept = null) {
  if (pts.length < 8) return null;
  const rng = mulberry32(17);
  let best = null, bestN = 0;
  for (let it = 0; it < 400; it++) {
    const a = pts[(rng() * pts.length) | 0], b = pts[(rng() * pts.length) | 0], c = pts[(rng() * pts.length) | 0];
    const n = cross(sub(b, a), sub(c, a));
    if (len(n) < 1e-6) continue;
    const nu = unit(n);
    if (accept && !accept(nu, a)) continue;
    let cnt = 0;
    for (const p of pts) if (Math.abs(dot(sub(p, a), nu)) < tol) cnt++;
    if (cnt > bestN) { bestN = cnt; best = { a, n: nu }; }
  }
  if (!best) return null;
  const inl = pts.filter((p) => Math.abs(dot(sub(p, best.a), best.n)) < tol);
  const P = pca3(inl);
  return { c: P.c, n: unit(P.vecs[2]), inliers: inl.length, total: pts.length };
}

/** Hill-Sachs size, orientation, footprint margin and HSI. */
function measureHS(comp, ctx) {
  const { C, R, dev, nb, nw, o, dirOf, articular, s, up, b1, b2 } = ctx;
  const pts = [];
  const rows = new Map(); // beta index -> {wMin, wMax}
  for (const c of comp.cells) {
    const bi = (c / nw) | 0, wi = c % nw;
    const beta = bi * o.betaStep, omega = wi * o.omegaStep - 180;
    pts.push(add(C, mul(dirOf(beta, omega), R)));
    const r = rows.get(bi) || { wMin: Infinity, wMax: -Infinity };
    // unwrap omega around the component centre
    let om = omega; while (om - comp.omega > 180) om -= 360; while (om - comp.omega < -180) om += 360;
    r.wMin = Math.min(r.wMin, om); r.wMax = Math.max(r.wMax, om);
    rows.set(bi, r);
  }
  const P = pca3(pts);
  const centre = add(C, mul(unit(sub(P.c, C)), R));
  const nrm = unit(sub(centre, C));
  const ax1 = unit(perpTo(P.vecs[0], nrm)), ax2 = unit(cross(nrm, ax1));
  let a0 = Infinity, a1 = -Infinity, c0 = Infinity, c1 = -Infinity;
  for (const p of pts) { const d = sub(p, centre); const u = dot(d, ax1), v = dot(d, ax2); a0 = Math.min(a0, u); a1 = Math.max(a1, u); c0 = Math.min(c0, v); c1 = Math.max(c1, v); }
  const length = a1 - a0, width = c1 - c0;
  // orientation of the long axis relative to the humeral shaft (projected on the tangent plane)
  const shaftT = unit(perpTo(up, nrm));
  const orientDeg = Math.acos(Math.min(1, Math.abs(dot(ax1, shaftT)))) * DEG;
  // footprint margin and HSI per beta row: from the HS medial margin laterally to the cuff footprint
  let best = null;
  const rowList = [];
  for (const [bi, r] of rows) {
    const beta = bi * o.betaStep, sb = Math.sin(beta * RAD);
    if (sb < 0.2) continue;
    // walk laterally (decreasing omega) from the lesion's lateral edge
    let om = r.wMin, amOmega = null, minDev = Infinity, fp = null;
    const mmPerDeg = R * sb * RAD;
    for (let k = 0; k < 60 / o.omegaStep; k++) {
      om -= o.omegaStep;
      const u = dirOf(beta, om);
      const v = dev[bi * nw + ((((Math.round((om + 180) / o.omegaStep)) % nw) + nw) % nw)];
      if (amOmega === null) {
        if (!articular(u)) { amOmega = om; minDev = Number.isFinite(v) ? v : 0; }
        continue;
      }
      if (Number.isFinite(v)) minDev = Math.min(minDev, v);
      if ((amOmega - om) * mmPerDeg > 12) break;
      if (Number.isFinite(v) && (v >= -1.0 || v >= minDev + 1.5)) { fp = om; break; }
    }
    if (amOmega === null) amOmega = r.wMin;
    const fpOmega = fp ?? amOmega;
    const hsi = (r.wMax - fpOmega) * mmPerDeg;
    const row = { beta, medial: r.wMax, lateral: r.wMin, footprint: fpOmega, articularMargin: amOmega, hsi, width: (r.wMax - r.wMin) * mmPerDeg, bridge: Math.max(0, (r.wMin - fpOmega) * mmPerDeg) };
    rowList.push(row);
    // measured where the lesion reaches furthest medially (Mazzocca 2025; Di Giacomo 2014)
    if (!best || r.wMax > best.medial + 1e-6 || (Math.abs(r.wMax - best.medial) < 1e-6 && row.width > best.width)) best = row;
  }
  rowList.sort((a, b) => a.beta - b.beta);
  // footprint: median over the lesion's rows (one row's local geometry must not decide the HSI)
  if (best && rowList.length >= 3) {
    const fps = rowList.map((r) => r.footprint).sort((a, b) => a - b);
    const fpMed = fps[fps.length >> 1];
    const mmPerDeg = R * Math.sin(best.beta * RAD) * RAD;
    best = { ...best, footprint: Math.min(fpMed, best.lateral), hsi: (best.medial - Math.min(fpMed, best.lateral)) * mmPerDeg,
      bridge: Math.max(0, (best.lateral - fpMed) * mmPerDeg) };
  }
  // polyline points (3D) along the measured row for display
  const line = best ? [best.medial, best.footprint].map((w) => add(C, mul(dirOf(best.beta, w), R + 0.8))) : null;
  return {
    areaMm2: comp.area, depthMm: comp.depth, volumeMm3: comp.vol, depthPctRadius: (100 * comp.depth) / R,
    lengthMm: length, widthMm: width, orientationDeg: orientDeg,
    centre, normal: nrm, beta: comp.beta, omega: comp.omega,
    hsiMm: best ? best.hsi : null, bridgeMm: best ? best.bridge : null, hsiRow: best, rows: rowList, hsiLine: line,
    widthOmegaMm: rowList.length ? Math.max(...rowList.map((r) => r.width)) : null,
  };
}
