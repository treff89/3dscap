// Shoulder segmentation on a working grid: humeral head(s) in the whole volume, then per shoulder the humerus and the
// scapula as separate labelled bones, solid (marrow filled) for surface meshes.
import { castEdges, fitSphere, fibDirs, getSampler, densityCandidates, mulberry32, worldToIndex } from './ctlib.js';
import { gaussianBlurInt16, solidify, fillEnclosed } from '../core/morph.js';
import { labelComponents } from '../core/components.js';
import { marchingCubes } from '../core/mcubes.js';
import { taubinSmooth } from '../core/meshops.js';
import { Grid, workGrid } from './grid.js';
import { sub, add, mul, dot, len, unit, dist } from './vec.js';

const DIRS = fibDirs(2500);
export const HUMERUS = 1, SCAPULA = 2;

export function refineHead(S, c0, cfg) {
  let c = c0, r = null, fit = null, E = null;
  const rng = mulberry32(99173);
  for (let pass = 0; pass < 3; pass++) {
    const first = pass === 0;
    E = castEdges(S, c, DIRS, { tMax: first ? cfg.maxR + 22 : r + 8, step: 0.3, lo: cfg.lo, win: 2.5, minContrast: cfg.minContrast, enterFirst: true });
    if (E.n < 80) return null;
    fit = fitSphere(E.pts, E.n, {
      minR: first ? cfg.minR : Math.max(cfg.minR, r - 4), maxR: first ? cfg.maxR : Math.min(cfg.maxR, r + 4),
      tol: first ? 1.2 : 0.7, iters: 1500, rng,
    });
    if (!fit) return null;
    c = fit.c; r = fit.r;
  }
  // angular coverage of inliers (a head is a large spherical cap; vertebral bodies and blobs are not)
  const NB = 8, NF = 16, cnt = new Int32Array(NB * NF);
  for (let s = 0; s < fit.sel.length; s++) {
    const p = fit.sel[s] * 3;
    const d = unit([E.pts[p] - c[0], E.pts[p + 1] - c[1], E.pts[p + 2] - c[2]]);
    const b = Math.min(NB - 1, Math.floor(((d[2] + 1) / 2) * NB));
    const f = Math.min(NF - 1, Math.floor(((Math.atan2(d[1], d[0]) + Math.PI) / (2 * Math.PI)) * NF));
    cnt[b * NF + f]++;
  }
  let occ = 0;
  for (let i = 0; i < cnt.length; i++) if (cnt[i] >= 2) occ++;
  return { center: c, radius: r, rms: fit.rms, nIn: fit.nIn, inlierFraction: fit.nIn / E.nRays, coverage: occ / cnt.length };
}

/**
 * Outer-shell refit of a head sphere. With fatty marrow at sub-millimetre voxels the first bone met from the centre is
 * the resolved trabecular network, and the sphere comes out too small and off-centre. Per ray: the last bone sample
 * (>= 250 HU) in 0.6R..R+10 that has >= 5 mm of soft tissue (< 150 HU) beyond it - the outer cortex - then a robust
 * sphere through those points. Accepted only when clearly larger (>= R + 1.5, <= R + 6) and well supported, so that
 * heads which already fit are left as they are.
 */
function outerShellRefit(S, head, maxR) {
  const C = head.center, R = head.radius, nd = DIRS.length / 3, pts = new Float64Array(nd * 3);
  let n = 0;
  for (let q = 0; q < nd; q += 2) {
    const u = [DIRS[3 * q], DIRS[3 * q + 1], DIRS[3 * q + 2]];
    let last = -1, soft = 0, found = -1;
    for (let d = 0.6 * R; d <= R + 16; d += 0.3) {
      const v = S(C[0] + u[0] * d, C[1] + u[1] * d, C[2] + u[2] * d);
      if (v >= 250) { if (d <= R + 10) last = d; soft = 0; } else if (v < 150 && last > 0) { soft += 0.3; if (soft >= 5) { found = last; break; } } else soft = 0;
    }
    if (found > 0) { pts[3 * n] = C[0] + u[0] * found; pts[3 * n + 1] = C[1] + u[1] * found; pts[3 * n + 2] = C[2] + u[2] * found; n++; }
  }
  if (n < 120) return null;
  const fit = fitSphere(pts, n, { minR: R + 1, maxR: Math.min(maxR + 3, R + 7), tol: 1.0, iters: 1500, rng: mulberry32(7) });
  if (!fit || fit.r < R + 1.5 || fit.r > R + 6 || fit.nIn < 0.35 * n || dist(fit.c, C) > 8) return null;
  return { ...head, center: fit.c, radius: fit.r, refit: { from: R, nIn: fit.nIn, n } };
}

/**
 * Humeral heads in a CT volume: up to `max` sphere-like thick bones of humeral-head size.
 * Returns [{center, radius, rms, coverage, score}] best first, at least 90 mm apart.
 */
export function findHeads(volume, { max = 2, minR = 18.5, maxR = 31, midX = null, debug = null } = {}) {
  const S = getSampler(volume);
  // thick cancellous bone at several density levels (osteopenic heads and cadavers have faint marrow)
  const cands = [];
  // a humeral head is a ball of marrow inside a bony shell: most rays from its centre reach cortex within ~40 mm.
  // Contrast-filled heart, aorta, liver and kidneys are thick and dense too, but are surrounded by soft tissue.
  const shellDirs = fibDirs(40), nShell = shellDirs.length / 3;
  const bonyShell = (c) => {
    let hit = 0;
    for (let r = 0; r < nShell; r++) {
      const dx = shellDirs[3 * r], dy = shellDirs[3 * r + 1], dz = shellDirs[3 * r + 2];
      for (let t = Math.max(4, c.dt - 3); t <= 42; t += 1) {
        if (S(c.center[0] + dx * t, c.center[1] + dy * t, c.center[2] + dz * t) > 250) { hit++; break; }
      }
    }
    return hit >= 0.65 * nShell;
  };
  // in a scan wide enough to hold the trunk, humeral heads lie well lateral of the midline (spine, sternum, aorta,
  // mediastinum do not); test that first, it is free
  const accept = (c) => (!Number.isFinite(midX) || Math.abs(c.center[0] - midX) > 70) && bonyShell(c);
  const passes = [
    { thr: 130 }, { thr: 90 }, { thr: 55 },
    // fatty marrow (older adults): the head is a ring of bone in each axial slice around fat
    { thr: 150, fillHoles2D: true, minDt: 12, maxDt: maxR + 4 },
  ];
  for (const ps of passes) {
    for (const c of densityCandidates(volume, ps.thr, null, { cellMm: 2.4, minDt: ps.minDt || 7, maxDt: ps.maxDt, fillHoles2D: ps.fillHoles2D, cellMean: true, sepMm: 18, maxCand: 80, near: null, searchRadius: 0, accept, maxRejected: 4000 })) {
      if (!cands.some((o) => dist(o.center, c.center) < 12)) cands.push(c);
    }
  }
  // cheap sphere test on every candidate: first bone-to-soft-tissue exit along 60 rays, robust sphere fit. Only the
  // most sphere-like candidates get the full (expensive) refinement; a whole-body scan has hundreds of candidates.
  const qDirs = fibDirs(60), nQ = qDirs.length / 3, qrng = mulberry32(4711);
  const quick = (c) => {
    const pts = new Float64Array(nQ * 3);
    let n = 0;
    for (let r = 0; r < nQ; r++) {
      const dx = qDirs[3 * r], dy = qDirs[3 * r + 1], dz = qDirs[3 * r + 2];
      let inBone = false, soft = 0, exitT = -1;
      for (let t = 2; t <= 44; t += 1) {
        const v = S(c.center[0] + dx * t, c.center[1] + dy * t, c.center[2] + dz * t);
        if (v > 200) { inBone = true; soft = 0; } else if (inBone && v < 100) { if (++soft === 3) { exitT = t - 3; break; } } else soft = 0;
      }
      if (exitT > 0) { pts[3 * n] = c.center[0] + dx * exitT; pts[3 * n + 1] = c.center[1] + dy * exitT; pts[3 * n + 2] = c.center[2] + dz * exitT; n++; }
    }
    const f = n >= 24 ? fitSphere(pts, n, { minR: minR - 3, maxR: maxR + 3, tol: 2.5, iters: 300, rng: qrng }) : null;
    if (f) c.qc = f.c;
    return f ? f.nIn / nQ : 0;
  };
  for (const c of cands) c.q = quick(c);
  cands.sort((a, b) => b.q - a.q);
  if (cands.length > 24) cands.length = 24;
  const found = [];
  const gsp = [volume.stepX, volume.stepY, volume.stepZ].map((v) => len(v));
  for (const cd of cands) {
    const okFit = (r) => r && r.radius >= minR && r.radius <= maxR && r.rms <= 1.2 && r.inlierFraction >= 0.12 && r.coverage >= 0.22;
    // start from the quick sphere's centre when it is inside the bone (a far better start than an off-centre deep cell
    // near the top of a large head), else from the cell itself
    const starts = cd.qc && dist(cd.qc, cd.center) < maxR ? [cd.qc, cd.center] : [cd.center];
    let r = null;
    for (const st of starts) {
      r = refineHead(S, st, { minR, maxR, lo: 180, minContrast: 200 });
      // osteoporotic heads: thin, faint cortex and fatty marrow — retry with a lower bone level
      if (!okFit(r)) r = refineHead(S, st, { minR, maxR, lo: 120, minContrast: 140 });
      if (okFit(r)) break;
    }
    if (!okFit(r)) continue;
    if (found.some((o) => dist(o.center, r.center) < 10)) continue;
    r.score = r.nIn * (0.4 + r.coverage);
    // a fit pinned at the smallest allowed radius is usually the neck or a tuberosity just below the real head
    if (r.radius < minR + 0.6) r.score *= 0.6;
    // a sphere hanging out of the scanned volume is a bone cut by the field of view (a vertebral body or rib at the
    // edge of a dedicated shoulder CT); the humeral head of the scanned shoulder lies well inside
    {
      const ix = worldToIndex(volume, r.center);
      let m = Infinity;
      for (let a = 0; a < 3; a++) m = Math.min(m, ix[a] * gsp[a], (volume.dims[a] - 1 - ix[a]) * gsp[a]);
      if (m < 0.75 * r.radius) r.score *= 0.35;
    }
    if (debug) (debug.log ||= []).push(`${cd.center.map((v) => v.toFixed(0))} -> R${r.radius.toFixed(1)} @${r.center.map((v) => v.toFixed(0))} sc${r.score.toFixed(0)}`);
    found.push(r);
  }
  // overlapping spheres: the humeral head is the largest sphere in its neighbourhood (neck, tuberosities and the
  // glenoid vault give smaller fits next to it)
  for (const a of found) for (const b of found) {
    if (a === b || a.dropped || b.dropped) continue;
    // (a better-covered larger ball wins even at a lower score: the neck below a fatty-marrow head has more inliers)
    if (dist(a.center, b.center) < 0.9 * Math.max(a.radius, b.radius) && a.radius > b.radius + 2 &&
      (a.score > 0.45 * b.score || (a.coverage >= b.coverage + 0.05 && a.score > 0.25 * b.score))) b.dropped = true;
  }
  for (let i = found.length - 1; i >= 0; i--) if (found[i].dropped) found.splice(i, 1);
  // the spine: vertebral bodies give a vertical stack of similar spheres at one x/y; a humeral head is a single sphere
  // (the neck and shaft below it are too thin). Matters in dedicated shoulder CTs too narrow for the midline test.
  for (const f of found) {
    const stack = found.filter((g) => g !== f && Math.hypot(g.center[0] - f.center[0], g.center[1] - f.center[1]) < 20 &&
      Math.abs(g.center[2] - f.center[2]) > 18 && Math.abs(g.center[2] - f.center[2]) < 100 && g.radius > 0.75 * f.radius).length;
    if (stack >= 2) f.score *= 0.3;
  }
  // the humerus below its head: with fatty marrow and thick slices the shaft (or neck) seen end-on is a cortical ring
  // that fits a sphere with many inliers but little coverage; the head is the larger, better-covered sphere above it
  for (const b of found) {
    if (b.coverage >= 0.3) continue;
    const above = found.some((a) => a !== b && a.center[2] - b.center[2] > 15 && a.center[2] - b.center[2] < 150 &&
      Math.hypot(a.center[0] - b.center[0], a.center[1] - b.center[1]) < 80 && a.coverage >= 1.4 * b.coverage && a.radius >= b.radius);
    // likewise any poorly covered fit next to (within 90 mm of) a clearly better-covered, at least as large ball: a
    // cortical ring of the acromion, coracoid or clavicle can collect more inliers than the head itself
    const beside = found.some((a) => a !== b && dist(a.center, b.center) < 90 && a.coverage >= 1.5 * b.coverage && a.coverage >= 0.4 && a.radius >= b.radius);
    if (above || beside) b.score *= 0.4;
  }
  if (debug) { debug.cands = cands; debug.found = found.slice(); }
  // anatomy: humeral heads lie well lateral of the body midline (vertebral bodies do not), and are the most superior
  // good spheres in the scan (femoral heads in a whole-body CT lie ~40 cm lower)
  let good = found;
  if (Number.isFinite(midX)) good = good.filter((f) => Math.abs(f.center[0] - midX) > 55);
  if (good.length) {
    const best = Math.max(...good.map((f) => f.score));
    // only well-covered or head-sized balls set the level: with the arms overhead the elbow (trochlea, capitellum, radial
    // head) gives small (R 18.5-20.6), poorly covered (0.23-0.42) fits 20-30 cm above the shoulders, which must not push
    // the real heads (R 21-29, coverage 0.44-0.7) out
    let solid = good.filter((f) => f.score > 0.3 * best && (f.coverage >= 0.45 || f.radius >= 21.5));
    if (!solid.length) solid = good.filter((f) => f.score > 0.3 * best);
    const top = Math.max(...solid.map((f) => f.center[2]));
    good = good.filter((f) => f.center[2] > top - 160);
  }
  found.length = 0; found.push(...good);
  found.sort((a, b) => b.score - a.score);
  const out = [];
  for (const f of found) {
    if (out.some((o) => dist(o.center, f.center) < 90)) continue;
    // the other shoulder lies across the body (heads ~30-40 cm apart side to side) at about the same height
    if (out.length && !out.every((o) => Math.abs(o.center[0] - f.center[0]) > 230 && Math.abs(o.center[2] - f.center[2]) < 120)) continue;
    if (out.length && f.score < 0.25 * out[0].score) continue;
    out.push(outerShellRefit(S, f, maxR) || f);
    if (out.length >= max) break;
  }
  // the body midline is estimated from the voxels in the field of view; a one-sided scan reconstructed with a wide
  // field of view (half the chest in it) puts that estimate close to the head. Without any head, search without it.
  if (!out.length && Number.isFinite(midX)) return findHeads(volume, { max, minR, maxR, midX: null, debug });
  return out;
}

/** World box around a humeral head that contains the glenoid, coracoid, acromion, proximal shaft and part of the blade. */
export function shoulderBox(head, medialSign) {
  // medialSign: +1 if the patient's midline lies at +x (right shoulder), -1 for a left shoulder, 0 unknown
  const c = head.center;
  const ms = medialSign || 0;
  const xLo = ms > 0 ? c[0] - 55 : ms < 0 ? c[0] - 95 : c[0] - 85;
  const xHi = ms > 0 ? c[0] + 95 : ms < 0 ? c[0] + 55 : c[0] + 85;
  return { min: [xLo, c[1] - 75, c[2] - 105], max: [xHi, c[1] + 80, c[2] + 60] };
}

/** Breadth-first geodesic labelling helpers on a mask. */
function competitiveGrow(mask, dims, seeds, S) {
  // Priority flood: voxels are claimed brightest-first from the seed fronts (fronts meet at dark joint lines).
  const [nx, ny, nz] = dims, plane = nx * ny, N = mask.length;
  const lab = new Uint8Array(N);
  const BUCKETS = 64, lo = -200, hi = 1800, bw = (hi - lo) / BUCKETS;
  const qs = Array.from({ length: BUCKETS }, () => []);
  const bucketOf = (v) => Math.max(0, Math.min(BUCKETS - 1, Math.floor((hi - v) / bw)));
  for (const [idx, l] of seeds) { if (mask[idx] && !lab[idx]) { lab[idx] = l; qs[bucketOf(S[idx])].push(idx); } }
  for (let b = 0; b < BUCKETS; b++) {
    const q = qs[b];
    while (q.length) {
      const i = q.pop();
      const l = lab[i];
      const x = i % nx, t = (i / nx) | 0, y = t % ny, z = (t / ny) | 0;
      const nb = [];
      if (x > 0) nb.push(i - 1); if (x < nx - 1) nb.push(i + 1);
      if (y > 0) nb.push(i - nx); if (y < ny - 1) nb.push(i + nx);
      if (z > 0) nb.push(i - plane); if (z < nz - 1) nb.push(i + plane);
      for (const j of nb) {
        if (!mask[j] || lab[j]) continue;
        lab[j] = l;
        const bj = Math.max(b, bucketOf(S[j]));
        qs[bj].push(j);
      }
    }
  }
  return lab;
}

/**
 * Segment one shoulder. Returns { grid, head, thr, labels(Uint8: 1 humerus, 2 scapula), solid(Uint8), fragments, glenoidDir, fused }
 */
export function segmentShoulder(volume, head, { medialSign = 0, voxel = null, maxVoxels = 14e6, thr = null, onProgress = () => {} } = {}) {
  const box = shoulderBox(head, medialSign);
  const work = workGrid(volume, box, { voxel, maxVoxels });
  onProgress(0.15, 'Smoothing');
  // smoothing of a fixed physical width (bone-kernel shoulder CTs are sharp and noisy at sub-millimetre voxels)
  const S = gaussianBlurInt16(work.hu, work.dims, 0.6);
  const g = new Grid(work, S);
  const [nx, ny, nz] = g.dims, N = nx * ny * nz;
  const vx = g.voxel;
  // threshold: 200 HU by default; lowered for osteopenic bone if the head shell is faint
  const T = thr ?? 200;
  const mask = new Uint8Array(N);
  for (let i = 0; i < N; i++) mask[i] = S[i] >= T ? 1 : 0;
  onProgress(0.25, 'Finding bones');
  const cc = labelComponents(mask, g.dims, S, T + 100);
  const C = head.center, R = head.radius;
  // per component: voxels in the head shell, and voxels just outside the head (glenoid zone)
  const shell = new Int32Array(cc.count + 1), near = new Int32Array(cc.count + 1);
  const ci = g.toIdx(C), rv = (R + 16) / vx;
  const i0 = Math.max(0, Math.floor(ci[0] - rv)), i1 = Math.min(nx - 1, Math.ceil(ci[0] + rv));
  const j0 = Math.max(0, Math.floor(ci[1] - rv)), j1 = Math.min(ny - 1, Math.ceil(ci[1] + rv));
  const k0 = Math.max(0, Math.floor(ci[2] - rv)), k1 = Math.min(nz - 1, Math.ceil(ci[2] + rv));
  const dirSum = [0, 0, 0];
  for (let k = k0; k <= k1; k++) for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) {
    const q = i + nx * (j + ny * k);
    const l = cc.labels[q];
    if (!l) continue;
    const p = g.toWorld(i, j, k);
    const d = dist(p, C);
    if (Math.abs(d - R) < 2) shell[l]++;
  }
  let hl = 0;
  for (let l = 1; l <= cc.count; l++) if (shell[l] > (shell[hl] || 0)) hl = l;
  if (!hl) throw new Error('The humeral head could not be separated from the background.');
  // glenoid zone: bone 2.5..14 mm outside the head sphere that is NOT the humerus component
  for (let k = k0; k <= k1; k++) for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) {
    const q = i + nx * (j + ny * k);
    const l = cc.labels[q];
    if (!l || l === hl) continue;
    const p = g.toWorld(i, j, k);
    const d = dist(p, C);
    if (d > R + 1.5 && d < R + 14) { near[l]++; }
  }
  let sl = 0;
  for (let l = 1; l <= cc.count; l++) if (l !== hl && near[l] > (near[sl] || 0)) sl = l;
  const labels = new Uint8Array(N);
  let fused = false, gdirUsed = null;
  const minScap = 1500 / (vx * vx * vx); // a glenoid has well over 1.5 cm3 of bone near the head
  // a humerus reaches beyond its head only along the shaft (all in one direction from the centre); a head component that
  // also spreads out in other directions has swallowed the scapula, even if some other component (a contrast-filled
  // vessel, a rib, the clavicle) sits next to the head. Calibrated: separate humerus 0.98-1.00, fused 0.38-0.71
  let spreadN = 0; const spreadU = [0, 0, 0];
  for (let q = 0; q < N; q++) {
    if (cc.labels[q] !== hl) continue;
    const i = q % nx, t = (q / nx) | 0, j = t % ny, k = (t / ny) | 0;
    const dv = sub(g.toWorld(i, j, k), C), d = len(dv);
    if (d < R + 15 || d > R + 60) continue;
    spreadU[0] += dv[0] / d; spreadU[1] += dv[1] / d; spreadU[2] += dv[2] / d; spreadN++;
  }
  const spread = spreadN * vx * vx * vx > 20000 && len(spreadU) / spreadN < 0.85;
  // the other way round: with a thin osteoporotic cortex the head's shell breaks up, and the medial pieces can join the
  // scapula at the joint while the rest of the head is a separate component. A glenoid lies a cartilage width outside
  // the sphere, so a "scapula" with much of its bone ON the head sphere holds part of the head.
  const slInHead = !!sl && shell[sl] * vx * vx * vx > 400 && shell[sl] > 0.3 * shell[hl];
  // a spreading head component next to a whole separate scapula has swallowed something else (ribs through the chest
  // wall, contrast-filled vessels): the scapula then joins the growth instead of being dropped with the other components
  const slWhole = !!sl && spread && near[sl] >= minScap;
  if (!sl || near[sl] < minScap * 0.15 || spread || slInHead) {
    // humerus and scapula touch at this threshold: separate them by competitive growth from two seed sets
    fused = true;
    const inGrow = (l) => l === hl || ((slInHead || slWhole) && l === sl);
    // glenoid direction: mass of the humerus component 3..13 mm outside the sphere, excluding the lateral half
    const acc = [0, 0, 0];
    for (let k = k0; k <= k1; k++) for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) {
      const q = i + nx * (j + ny * k);
      if (!inGrow(cc.labels[q])) continue;
      const p = g.toWorld(i, j, k);
      const d = dist(p, C);
      if (d > R + 3 && d < R + 13) { const u = unit(sub(p, C)); if (!medialSign || u[0] * medialSign > -0.2) { acc[0] += u[0]; acc[1] += u[1]; acc[2] += u[2]; } }
    }
    const gdir = unit(acc);
    gdirUsed = gdir;
    const seeds = [];
    for (let q = 0; q < N; q++) {
      if (!inGrow(cc.labels[q])) continue;
      const i = q % nx, t = (q / nx) | 0, j = t % ny, k = (t / ny) | 0;
      const p = g.toWorld(i, j, k);
      const dv = sub(p, C), d = len(dv);
      if (d < R - 1.5) seeds.push([q, HUMERUS]);
      // the head's own shell away from the glenoid: with fatty marrow there is little bone inside the sphere to seed
      // from, and the scapula's front would otherwise flood the thin shell
      else if (d < R + 5 && dot(dv, gdir) / d < Math.cos(75 * Math.PI / 180)) seeds.push([q, HUMERUS]);
      // and the shell right on the sphere outside the joint contact (the glenoid sits a cartilage width away, within
      // ~45 deg of its centre on a tall glenoid)
      else if (d > R - 1.5 && d < R + 1.2 && dot(dv, gdir) / d < Math.cos(55 * Math.PI / 180)) seeds.push([q, HUMERUS]);
      // nearer the joint only the inner half of the shell: the glenoid's subchondral plate lies a joint space outside
      // the sphere, never inside it
      else if (d > R - 2.5 && d < R - 0.5 && dot(dv, gdir) / d < Math.cos(30 * Math.PI / 180)) seeds.push([q, HUMERUS]);
      else if (d > R + 6 && dot(dv, gdir) / d > Math.cos(55 * Math.PI / 180) && d < R + 40) seeds.push([q, SCAPULA]);
      else if (d > R + 40 && dot(dv, gdir) / d < 0) seeds.push([q, HUMERUS]); // shaft
    }
    const m2 = new Uint8Array(N);
    for (let q = 0; q < N; q++) m2[q] = inGrow(cc.labels[q]) ? 1 : 0;
    const lab = competitiveGrow(m2, g.dims, seeds, S);
    for (let q = 0; q < N; q++) labels[q] = lab[q];
  } else {
    for (let q = 0; q < N; q++) { const l = cc.labels[q]; labels[q] = l === hl ? HUMERUS : l === sl ? SCAPULA : 0; }
  }
  // pieces of the head's own shell (thin osteoporotic cortex, coarse voxels, a Hill-Sachs breaking the shell) that came
  // out as separate components: re-attach any piece lying mostly inside the head sphere
  {
    const inside = new Int32Array(cc.count + 1);
    for (let k = k0; k <= k1; k++) for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) {
      const q = i + nx * (j + ny * k);
      const l = cc.labels[q];
      if (!l || l === hl || l === sl) continue;
      if (dist(g.toWorld(i, j, k), C) < R - 1) inside[l]++;
    }
    const join = new Uint8Array(cc.count + 1);
    for (let l = 1; l <= cc.count; l++) if (inside[l] && inside[l] > 0.7 * cc.size[l]) join[l] = 1;
    for (let q = 0; q < N; q++) { const l = cc.labels[q]; if (l && join[l] && !labels[q]) labels[q] = HUMERUS; }
  }
  // fragments: small components near (but not part of) the scapula / humerus, e.g. a bony Bankart fragment
  const fragments = [];
  const voxMm3 = vx * vx * vx;
  for (let l = 1; l <= cc.count; l++) {
    if (l === hl || l === sl) continue;
    const vol = cc.size[l] * voxMm3;
    if (vol < 15 || vol > 4000) continue;
    const b = cc.bbox;
    const cx = (b[6 * l] + b[6 * l + 3]) / 2, cy = (b[6 * l + 1] + b[6 * l + 4]) / 2, cz = (b[6 * l + 2] + b[6 * l + 5]) / 2;
    const p = g.toWorld(cx, cy, cz);
    const d = dist(p, C);
    if (d < R + 25) fragments.push({ center: p, volumeMm3: Math.round(vol), label: l, distFromHead: d - R });
  }
  g.labels = labels;
  g.ccLabels = cc.labels; // kept for fragment meshes (released after meshing)
  return { grid: g, thr: T, labels, fused, fragments, scapulaFound: !!sl || fused, gdir: gdirUsed };
}

/** Solid (marrow-filled) copies of the bone labels, never fusing the two bones. */
export function solidLabels(seg) {
  const g = seg.grid;
  const lab = new Int32Array(seg.labels.length);
  for (let i = 0; i < lab.length; i++) lab[i] = seg.labels[i];
  solidify(lab, g.dims, Math.max(1, Math.round(1.2 / g.voxel)), { fillCavities: true, separateJoints: true, nParts: 2 });
  fillEnclosed(lab, g.dims);
  const out = new Uint8Array(lab.length);
  for (let i = 0; i < lab.length; i++) out[i] = lab[i];
  return out;
}

/**
 * Surface mesh of one label of a Uint8 label volume, in WORLD mm. Smoothed. Optionally decimated by voxel stride.
 * Returns { positions: Float32Array, indices: Uint32Array }.
 */
export function labelMesh(g, labels, value, { smoothIters = 8, stride = 1 } = {}) {
  const [nx, ny, nz] = g.dims;
  // bounding box of the label
  let lo = [nx, ny, nz], hi = [-1, -1, -1];
  for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) {
    const b = nx * (j + ny * k);
    for (let i = 0; i < nx; i++) if (labels[b + i] === value) {
      if (i < lo[0]) lo[0] = i; if (j < lo[1]) lo[1] = j; if (k < lo[2]) lo[2] = k;
      if (i > hi[0]) hi[0] = i; if (j > hi[1]) hi[1] = j; if (k > hi[2]) hi[2] = k;
    }
  }
  if (hi[0] < 0) return { positions: new Float32Array(0), indices: new Uint32Array(0) };
  const st = Math.max(1, stride | 0);
  const md = [0, 1, 2].map((a) => Math.floor((hi[a] - lo[a]) / st) + 1);
  const [mx, my, mz] = md;
  // binary field -> smoothed Int16 field (positive inside)
  const F0 = new Int16Array(mx * my * mz);
  for (let k = 0; k < mz; k++) for (let j = 0; j < my; j++) for (let i = 0; i < mx; i++) {
    let inside = 0;
    if (st === 1) inside = labels[(lo[0] + i) + nx * ((lo[1] + j) + ny * (lo[2] + k))] === value ? 1 : 0;
    else {
      let c = 0, t = 0;
      for (let dk = 0; dk < st; dk++) for (let dj = 0; dj < st; dj++) for (let di = 0; di < st; di++) {
        const x = lo[0] + i * st + di, y = lo[1] + j * st + dj, z = lo[2] + k * st + dk;
        if (x >= nx || y >= ny || z >= nz) continue;
        t++; if (labels[x + nx * (y + ny * z)] === value) c++;
      }
      inside = c * 2 >= t ? 1 : 0;
    }
    F0[i + mx * (j + my * k)] = inside ? 1000 : -1000;
  }
  const F = gaussianBlurInt16(F0, md, 0.7);
  for (let i = 0; i < F.length; i++) if (F[i] === 0) F[i] = -1;
  const mc = marchingCubes(F, md, null);
  const pos = mc.positions, idx = mc.indices;
  // index coords (unpadded) -> world
  const out = new Float32Array(pos.length);
  for (let v = 0; v < pos.length; v += 3) {
    const i = lo[0] + pos[v] * st, j = lo[1] + pos[v + 1] * st, k = lo[2] + pos[v + 2] * st;
    const w = g.toWorld(i, j, k);
    out[v] = w[0]; out[v + 1] = w[1]; out[v + 2] = w[2];
  }
  if (smoothIters) taubinSmooth(out, idx, smoothIters);
  // winding: marching cubes winds CCW in index space; flip if the grid axes are left-handed in world space
  const sx = g.stepX, sy = g.stepY, sz = g.stepZ;
  const det = sx[0] * (sy[1] * sz[2] - sy[2] * sz[1]) - sx[1] * (sy[0] * sz[2] - sy[2] * sz[0]) + sx[2] * (sy[0] * sz[1] - sy[1] * sz[0]);
  if (det < 0) for (let t = 0; t < idx.length; t += 3) { const a = idx[t + 1]; idx[t + 1] = idx[t + 2]; idx[t + 2] = a; }
  return { positions: out, indices: idx };
}
