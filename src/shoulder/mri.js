// Automatic MRI: every sequence of the study (sagittal, coronal, axial; PD/T2 fat-suppressed, T1, T2) is sampled into
// one world grid. The humeral head is found by a 3D Hough transform on the edges of all sequences; the bone marrow's
// signal in each sequence is then learnt inside the head (k-means: fatty and red marrow), with muscle (deltoid) and the
// glenoid's own marrow (often red in the young) learnt alongside. Every voxel is classified against the marrow
// prototypes (weighted towards the sequences that have a slice close to it, i.e. the sharpest; a sequence that
// separates marrow from muscle always counts in full), fat outside the body wall is removed, the glenoid is grown
// through bone that is dark in every sequence (sclerotic/subchondral) up to the joint line, the cortex is added as a
// shell, and the result is written as a CT-like volume (bone ≈ 700 HU, soft tissue
// 0 HU). The CT analysis (glenoid, Hill-Sachs, track, posterior morphology, 3D) then runs on that volume.
//
// Limits: 2-4 mm MRI slices blur the bone edges (≈1 mm uncertainty on the rim); marrow that differs from the head's
// (red marrow in the young, oedema) can be missed; the medial scapula is usually outside an MRI field of view.

const lin3 = (a, b, t) => a + (b - a) * t;

/** Prepare one MR volume: world<->index maps, intensities scaled to [0, ~1] by a robust maximum inside the body. */
export function prepSeries(vol, desc = '') {
  const [nx, ny, nz] = vol.dims;
  const A = [vol.stepX, vol.stepY, vol.stepZ];
  // inverse of the 3x3 step matrix (columns = steps)
  const m = [[A[0][0], A[1][0], A[2][0]], [A[0][1], A[1][1], A[2][1]], [A[0][2], A[1][2], A[2][2]]];
  const det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
  const inv = [
    [(m[1][1] * m[2][2] - m[1][2] * m[2][1]) / det, (m[0][2] * m[2][1] - m[0][1] * m[2][2]) / det, (m[0][1] * m[1][2] - m[0][2] * m[1][1]) / det],
    [(m[1][2] * m[2][0] - m[1][0] * m[2][2]) / det, (m[0][0] * m[2][2] - m[0][2] * m[2][0]) / det, (m[0][2] * m[1][0] - m[0][0] * m[1][2]) / det],
    [(m[1][0] * m[2][1] - m[1][1] * m[2][0]) / det, (m[0][1] * m[2][0] - m[0][0] * m[2][1]) / det, (m[0][0] * m[1][1] - m[0][1] * m[1][0]) / det],
  ];
  const d = vol.data, N = d.length;
  // robust scale: 99.5th percentile of the voxels above a background level
  let mx = 1; for (let i = 0; i < N; i += 13) if (d[i] > mx) mx = d[i];
  const H = new Uint32Array(2048);
  for (let i = 0; i < N; i += 3) H[Math.max(0, Math.min(2047, Math.floor((d[i] / mx) * 2047)))]++;
  let tot = 0; for (let b = 20; b < 2048; b++) tot += H[b];
  let acc = 0, hi = 2047; for (let b = 20; b < 2048; b++) { acc += H[b]; if (acc >= 0.995 * tot) { hi = b; break; } }
  const scale = 1 / Math.max(1e-6, (hi / 2047) * mx);
  const f = new Float32Array(N);
  for (let i = 0; i < N; i++) f[i] = d[i] * scale;
  const px = Math.hypot(...vol.stepX), gap = Math.hypot(...vol.stepZ);
  const corners = [];
  for (const i of [0, nx - 1]) for (const j of [0, ny - 1]) for (const k of [-0.5, nz - 0.5]) corners.push([0, 1, 2].map((a) => vol.origin[a] + i * A[0][a] + j * A[1][a] + k * A[2][a]));
  const lo = [0, 1, 2].map((a) => Math.min(...corners.map((c) => c[a]))), hiB = [0, 1, 2].map((a) => Math.max(...corners.map((c) => c[a])));
  return { dims: vol.dims, data: f, origin: vol.origin, inv, px, gap, box: { lo, hi: hiB }, desc, fs: /(^|[^a-z])(fs|fat|stir|spair|tirm|spir|dixon_w)/i.test(desc) };
}

/** Sample series s at world point p: { v, dz } (dz = mm to the nearest slice) or null outside. */
function sampleSeries(s, p) {
  const o = s.origin, q = [p[0] - o[0], p[1] - o[1], p[2] - o[2]], M = s.inv;
  const fi = M[0][0] * q[0] + M[0][1] * q[1] + M[0][2] * q[2];
  const fj = M[1][0] * q[0] + M[1][1] * q[1] + M[1][2] * q[2];
  const fk = M[2][0] * q[0] + M[2][1] * q[1] + M[2][2] * q[2];
  const [nx, ny, nz] = s.dims;
  if (fi < 0 || fj < 0 || fi > nx - 1 || fj > ny - 1 || fk < -0.5 || fk > nz - 0.5) return null;
  const i0 = Math.min(nx - 2, Math.floor(fi)), j0 = Math.min(ny - 2, Math.floor(fj));
  const ti = fi - i0, tj = fj - j0;
  const k0 = Math.max(0, Math.min(nz - 1, Math.floor(fk))), k1 = Math.min(nz - 1, k0 + 1), tk = Math.max(0, Math.min(1, fk - k0));
  const D = s.data, pl = nx * ny;
  const at = (k) => {
    const b = k * pl + j0 * nx + i0;
    return lin3(lin3(D[b], D[b + 1], ti), lin3(D[b + nx], D[b + nx + 1], ti), tj);
  };
  const v = nz === 1 ? at(0) : lin3(at(k0), at(k1), tk);
  return { v, dz: Math.abs(fk - Math.round(fk)) * s.gap };
}

/** World box for the fused grid: where at least two series overlap (or the largest series), at most size mm wide. */
export function fusedBox(S, size = 170) {
  const cnt = (p) => S.reduce((n, s) => n + (p[0] >= s.box.lo[0] && p[0] <= s.box.hi[0] && p[1] >= s.box.lo[1] && p[1] <= s.box.hi[1] && p[2] >= s.box.lo[2] && p[2] <= s.box.hi[2] ? 1 : 0), 0);
  const lo = [0, 1, 2].map((a) => Math.min(...S.map((s) => s.box.lo[a]))), hi = [0, 1, 2].map((a) => Math.max(...S.map((s) => s.box.hi[a])));
  // centre: mean of 4 mm lattice points covered by the most series
  let best = 0, acc = [0, 0, 0], n = 0;
  for (let x = lo[0]; x <= hi[0]; x += 4) for (let y = lo[1]; y <= hi[1]; y += 4) for (let z = lo[2]; z <= hi[2]; z += 4) {
    const c = cnt([x, y, z]);
    if (c > best) { best = c; acc = [x, y, z]; n = 1; } else if (c === best) { acc[0] += x; acc[1] += y; acc[2] += z; n++; }
  }
  const c = acc.map((v) => v / Math.max(1, n));
  const h = size / 2;
  return { lo: [0, 1, 2].map((a) => Math.max(lo[a], c[a] - h)), hi: [0, 1, 2].map((a) => Math.min(hi[a], c[a] + h)), centre: c };
}

/** Coarse multi-channel grid: per series value (NaN where not covered). */
export function coarseGrid(S, box, v) {
  const dims = [0, 1, 2].map((a) => Math.max(2, Math.floor((box.hi[a] - box.lo[a]) / v) + 1));
  const N = dims[0] * dims[1] * dims[2];
  const ch = S.map(() => new Float32Array(N).fill(NaN));
  let q = 0;
  for (let k = 0; k < dims[2]; k++) for (let j = 0; j < dims[1]; j++) for (let i = 0; i < dims[0]; i++, q++) {
    const p = [box.lo[0] + i * v, box.lo[1] + j * v, box.lo[2] + k * v];
    for (let s = 0; s < S.length; s++) { const r = sampleSeries(S[s], p); if (r) ch[s][q] = r.v; }
  }
  return { dims, v, origin: box.lo, ch, fs: S.map((s) => s.fs) };
}

/** 3D Hough transform for the humeral head (sphere of radius 17-32 mm) on the edges of every channel. */
export function houghHead(G, { rMin = 18, rMax = 31 } = {}) {
  const [nx, ny, nz] = G.dims, v = G.v, N = nx * ny * nz, pl = nx * ny;
  const accu = new Float32Array(N);
  const edges = []; // {p:[i,j,k] (grid), g:[unit], w}
  const thrs = G.ch.map(() => Infinity);
  for (const [ci, c] of G.ch.entries()) {
    const mags = new Float32Array(N);
    const gr = new Float32Array(3 * N);
    let m = 0;
    for (let k = 1; k < nz - 1; k++) for (let j = 1; j < ny - 1; j++) for (let i = 1; i < nx - 1; i++) {
      const q = i + nx * (j + ny * k);
      const gx = c[q + 1] - c[q - 1], gy = c[q + nx] - c[q - nx], gz = c[q + pl] - c[q - pl];
      const g = Math.hypot(gx, gy, gz);
      if (!Number.isFinite(g)) continue;
      mags[q] = g; gr[3 * q] = gx; gr[3 * q + 1] = gy; gr[3 * q + 2] = gz; m++;
    }
    if (m < 1000) continue;
    // top 7% of the gradient magnitudes
    const sample = []; for (let q = 0; q < N; q += 7) if (mags[q] > 0) sample.push(mags[q]);
    sample.sort((a, b) => a - b);
    const thr = sample[Math.floor(0.93 * sample.length)] || 0;
    thrs[ci] = thr;
    for (let q = 0; q < N; q++) {
      const g = mags[q]; if (g < thr || g === 0) continue;
      const i = q % nx, j = ((q / nx) | 0) % ny, k = (q / pl) | 0;
      const u = [gr[3 * q] / g, gr[3 * q + 1] / g, gr[3 * q + 2] / g];
      const w = Math.min(1, g / (2 * thr));
      edges.push({ i, j, k, u, w });
      for (let r = rMin; r <= rMax; r += v) for (const sg of [-1, 1]) {
        const a = Math.round(i + (sg * r * u[0]) / v), b = Math.round(j + (sg * r * u[1]) / v), cc = Math.round(k + (sg * r * u[2]) / v);
        if (a < 0 || b < 0 || cc < 0 || a >= nx || b >= ny || cc >= nz) continue;
        accu[a + nx * (b + ny * cc)] += w;
      }
    }
  }
  // 3x3x3 box smoothing of the accumulator
  const sm = new Float32Array(N);
  for (let k = 1; k < nz - 1; k++) for (let j = 1; j < ny - 1; j++) for (let i = 1; i < nx - 1; i++) {
    let s = 0; for (let c = -1; c <= 1; c++) for (let b = -1; b <= 1; b++) for (let a = -1; a <= 1; a++) s += accu[(i + a) + nx * ((j + b) + ny * (k + c))];
    sm[i + nx * (j + ny * k)] = s;
  }
  // candidate centres: local maxima, 15 mm apart
  const order = []; for (let q = 0; q < N; q++) if (sm[q] > 0) order.push(q);
  order.sort((a, b) => sm[b] - sm[a]);
  const cands = [];
  for (const q of order.slice(0, 4000)) {
    const i = q % nx, j = ((q / nx) | 0) % ny, k = (q / pl) | 0;
    if (cands.some((c) => Math.hypot(c.i - i, c.j - j, c.k - k) * v < 15)) continue;
    cands.push({ i, j, k, votes: sm[q] });
    if (cands.length >= 6) break;
  }
  // each candidate: radial edges -> radius histogram, coverage of the sphere, least-squares refinement
  const toW = (i, j, k) => [G.origin[0] + i * v, G.origin[1] + j * v, G.origin[2] + k * v];
  let best = null; const all = [];
  for (const c of cands) {
    let C = toW(c.i, c.j, c.k), R = 0;
    for (let it = 0; it < 3; it++) {
      const hist = new Float32Array(40);
      const rad = [];
      for (const e of edges) {
        const p = toW(e.i, e.j, e.k), d = [p[0] - C[0], p[1] - C[1], p[2] - C[2]], L = Math.hypot(...d);
        if (L < rMin - 3 || L > rMax + 3) continue;
        const cs = Math.abs((d[0] * e.u[0] + d[1] * e.u[1] + d[2] * e.u[2]) / L);
        if (cs < 0.8) continue;
        hist[Math.min(39, Math.floor(L))] += e.w; rad.push([p, L, e.w]);
      }
      let rb = rMin; for (let r = rMin; r <= rMax; r++) if (hist[r - 1] + hist[r] + hist[r + 1] > hist[rb - 1] + hist[rb] + hist[rb + 1]) rb = r;
      R = it ? R : rb + 0.5;
      const pts = rad.filter(([, L]) => Math.abs(L - R) < 2.5);
      if (pts.length < 30) break;
      // linear least-squares sphere through the shell points
      const f = fitSphereLS(pts.map(([p]) => p));
      if (!f || f.r < rMin - 2 || f.r > rMax + 2 || Math.hypot(f.c[0] - C[0], f.c[1] - C[1], f.c[2] - C[2]) > 8) break;
      C = f.c; R = f.r;
    }
    if (!R) continue;
    // coverage: share of 200 directions with a radial edge (gradient along the radius, above the edge threshold)
    // within 2.5 mm of the sphere, in any channel
    let hit = 0; const ND = 200;
    for (let t = 0; t < ND; t++) {
      const z = 1 - (2 * (t + 0.5)) / ND, rr = Math.sqrt(1 - z * z), ph = t * 2.399963;
      const u = [rr * Math.cos(ph), rr * Math.sin(ph), z];
      let ok = false;
      for (let dr = -2.5; dr <= 2.5 && !ok; dr += 0.8) {
        const p = [C[0] + u[0] * (R + dr), C[1] + u[1] * (R + dr), C[2] + u[2] * (R + dr)];
        const a = Math.round((p[0] - G.origin[0]) / v), b = Math.round((p[1] - G.origin[1]) / v), cc = Math.round((p[2] - G.origin[2]) / v);
        if (a < 1 || b < 1 || cc < 1 || a >= nx - 1 || b >= ny - 1 || cc >= nz - 1) continue;
        const q = a + nx * (b + ny * cc);
        G.ch.forEach((ch, ci) => {
          if (ok) return;
          const gx = ch[q + 1] - ch[q - 1], gy = ch[q + nx] - ch[q - nx], gz = ch[q + pl] - ch[q - pl], g = Math.hypot(gx, gy, gz);
          if (g > thrs[ci] && Math.abs(gx * u[0] + gy * u[1] + gz * u[2]) > 0.7 * g) ok = true;
        });
      }
      if (ok) hit++;
    }
    // homogeneity of the interior (marrow): low spread inside 0.55 R in every channel
    let spread = 0, nch = 0;
    for (const ch of G.ch) {
      const vals = [];
      for (let t = 0; t < 120; t++) {
        const z = 1 - (2 * (t + 0.5)) / 120, rr = Math.sqrt(1 - z * z), ph = t * 2.399963, s = 0.55 * R * ((t % 5) + 1) / 5;
        const p = [C[0] + rr * Math.cos(ph) * s, C[1] + rr * Math.sin(ph) * s, C[2] + z * s];
        const a = Math.round((p[0] - G.origin[0]) / v), b = Math.round((p[1] - G.origin[1]) / v), cc = Math.round((p[2] - G.origin[2]) / v);
        if (a < 0 || b < 0 || cc < 0 || a >= nx || b >= ny || cc >= nz) continue;
        const x = ch[a + nx * (b + ny * cc)]; if (Number.isFinite(x)) vals.push(x);
      }
      if (vals.length < 60) continue;
      vals.sort((x, y) => x - y);
      spread += (vals[Math.floor(0.84 * vals.length)] - vals[Math.floor(0.16 * vals.length)]) / Math.max(0.05, vals[vals.length >> 1]); nch++;
    }
    const homog = nch ? spread / nch : 1;
    const score = (hit / ND) ** 2 * c.votes ** 0.5 / (0.3 + homog);
    const cand = { center: C, radius: R, coverage: hit / ND, votes: c.votes, homog, score };
    all.push(cand);
    if (!best || score > best.score) best = cand;
  }
  if (best) best.candidates = all;
  return best;
}

function fitSphereLS(P) {
  // |p|^2 = 2 c.p + (r^2 - |c|^2): linear in (c, k)
  const A = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]], b = [0, 0, 0, 0];
  for (const p of P) {
    const row = [2 * p[0], 2 * p[1], 2 * p[2], 1], y = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
    for (let a = 0; a < 4; a++) { b[a] += row[a] * y; for (let c = 0; c < 4; c++) A[a][c] += row[a] * row[c]; }
  }
  const x = solve4(A, b); if (!x) return null;
  const c = [x[0], x[1], x[2]], r2 = x[3] + c[0] * c[0] + c[1] * c[1] + c[2] * c[2];
  return r2 > 0 ? { c, r: Math.sqrt(r2) } : null;
}
function solve4(A, b) {
  const M = A.map((r, i) => [...r, b[i]]);
  for (let c = 0; c < 4; c++) {
    let p = c; for (let r = c + 1; r < 4; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
    if (Math.abs(M[p][c]) < 1e-12) return null;
    [M[c], M[p]] = [M[p], M[c]];
    for (let r = 0; r < 4; r++) if (r !== c) { const f = M[r][c] / M[c][c]; for (let k = c; k < 5; k++) M[r][k] -= f * M[c][k]; }
  }
  return M.map((r, i) => r[4] / r[i]);
}

/** Prototype (per-channel median and robust spread, sd clamped) of a set of voxel rows. */
function protoOf(rows, nch, minSd = 0.035) {
  const med = new Float64Array(nch).fill(NaN), sd = new Float64Array(nch).fill(NaN);
  for (let c = 0; c < nch; c++) {
    const v = rows.map((r) => r[c]).filter(Number.isFinite);
    if (v.length < Math.max(20, 0.5 * rows.length)) continue;
    v.sort((a, b) => a - b);
    const m = v[v.length >> 1];
    const mad = v.map((x) => Math.abs(x - m)).sort((a, b) => a - b)[v.length >> 1];
    med[c] = m; sd[c] = Math.min(0.12, Math.max(minSd, 1.4826 * mad));
  }
  return { med, sd, n: rows.length };
}

/** k-means of complete sample vectors; returns clusters (largest first) as prototypes. */
function kmeans(rows, nch, K = 2, minShare = 0.15) {
  const ok = rows.filter((r) => { for (let c = 0; c < nch; c++) if (!Number.isFinite(r[c])) return false; return true; });
  if (ok.length < 30 * K) return ok.length >= 20 ? [protoOf(ok, nch)] : [];
  const sum = (r) => r.reduce((a, b) => a + b, 0);
  ok.sort((a, b) => sum(a) - sum(b));
  let C = Array.from({ length: K }, (_, k) => Array.from(ok[Math.floor(((k + 0.5) / K) * ok.length)]));
  const lab = new Uint8Array(ok.length);
  for (let it = 0; it < 20; it++) {
    for (let i = 0; i < ok.length; i++) { let bd = Infinity; for (let k = 0; k < K; k++) { let d = 0; for (let c = 0; c < nch; c++) d += (ok[i][c] - C[k][c]) ** 2; if (d < bd) { bd = d; lab[i] = k; } } }
    C = C.map((ck, k) => { const m = new Array(nch).fill(0); let n = 0; for (let i = 0; i < ok.length; i++) if (lab[i] === k) { n++; for (let c = 0; c < nch; c++) m[c] += ok[i][c]; } return n ? m.map((x) => x / n) : ck; });
  }
  const out = [];
  for (let k = 0; k < K; k++) { const rs = ok.filter((_, i) => lab[i] === k); if (rs.length >= minShare * ok.length) out.push(protoOf(rs, nch)); }
  return out.sort((a, b) => b.n - a.n);
}
const kmeans2 = (rows, nch) => kmeans(rows, nch, 2);

/** Squared distance (mean of z^2 over the channels the prototype models) of vector v (weights w) to prototype P. */
function protoD2(P, v, w, k) {
  let sw = 0, sl = 0, zmax = 0, wm = 0;
  for (let c = 0; c < v.length; c++) {
    if (!(w[c] > 0) || !Number.isFinite(P.med[c])) continue;
    const z = (v[c] - P.med[c]) / (k * P.sd[c]);
    sl += w[c] * z * z; sw += w[c];
    if (w[c] > wm) wm = w[c];
  }
  for (let c = 0; c < v.length; c++) if (w[c] > 0.5 * wm && Number.isFinite(P.med[c])) { const z = (v[c] - P.med[c]) / (k * P.sd[c]); zmax = Math.max(zmax, z * z); }
  return sw ? 0.6 * sl / sw + 0.4 * zmax : Infinity;
}

/**
 * Tissue prototypes from the coarse grid: head marrow (two clusters inside the head), muscle (deltoid, lateral to the
 * head) and the glenoid's marrow (red marrow in the young: unlike the head's), found as the largest connected cluster
 * across the joint that is unlike muscle, fat, fluid and cortex.
 */
function learnPrototypes(G, head) {
  const [nx, ny, nz] = G.dims, v = G.v, nch = G.ch.length, pl = nx * ny;
  const C = head.center, R = head.radius;
  const vec = (q) => { const r = new Float32Array(nch); for (let c = 0; c < nch; c++) r[c] = G.ch[c][q]; return r; };
  const W = (i, j, k) => [G.origin[0] + i * v, G.origin[1] + j * v, G.origin[2] + k * v];
  // medial direction: from the head centre towards the centroid of covered, non-dark tissue
  const acc = [0, 0, 0]; let na = 0;
  const headRows = [], latRows = [], airRows = [];
  for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const q = i + nx * (j + ny * k);
    let cov = 0, mx = 0; for (let c = 0; c < nch; c++) if (Number.isFinite(G.ch[c][q])) { cov++; mx = Math.max(mx, G.ch[c][q]); }
    if (cov < nch / 2 || mx < 0.1) continue;
    const p = W(i, j, k);
    acc[0] += p[0]; acc[1] += p[1]; acc[2] += p[2]; na++;
    const d = Math.hypot(p[0] - C[0], p[1] - C[1], p[2] - C[2]);
    if (d < 0.7 * R) headRows.push(vec(q));
  }
  const cen = acc.map((x) => x / Math.max(1, na));
  let med = [cen[0] - C[0], cen[1] - C[1], 0];
  const Lm = Math.hypot(...med) || 1; med = med.map((x) => x / Lm);
  for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const p = W(i, j, k), d = [p[0] - C[0], p[1] - C[1], p[2] - C[2]], L = Math.hypot(...d);
    if (L < R + 8 || L > R + 20) continue;
    if ((d[0] * med[0] + d[1] * med[1] + d[2] * med[2]) / L > -0.6) continue; // lateral cone: deltoid
    const x = vec(i + nx * (j + ny * k));
    // not air: past a thin deltoid (or around an oversized head sphere) the cone leaves the body, and an "air muscle"
    // would let any tissue pass the glenoid tests below.
    let nDark = 0, nOk = 0; for (let c = 0; c < nch; c++) if (Number.isFinite(x[c])) { nOk++; if (x[c] < 0.08) nDark++; }
    if (!nOk || nDark * 2 >= nOk) { airRows.push(x); continue; } // dark on most series (noise and ghosting keep one channel above zero)
    latRows.push(x);
  }
  if (latRows.length < 100) latRows.push(...airRows); // hardly any tissue in the cone: keep what there is
  const marrow = kmeans2(headRows, nch);
  const muscle = kmeans(latRows, nch, 3, 0.1)[0] || protoOf(latRows, nch, 0.03); // the commonest tissue lateral to the head: deltoid
  // glenoid: medial cone across the joint. The Hough radius can be a millimetre or two short (the edge sits on the
  // cartilage or the subchondral plate), and then the shell starts in the joint: one retry 2 mm further out.
  const w1 = new Float32Array(nch).fill(1);
  const findGlenoid = (off) => {
    const cand = new Uint8Array(nx * ny * nz);
    for (let k = 1; k < nz - 1; k++) for (let j = 1; j < ny - 1; j++) for (let i = 1; i < nx - 1; i++) {
      const p = W(i, j, k), d = [p[0] - C[0], p[1] - C[1], p[2] - C[2]], L = Math.hypot(...d);
      if (L < R + off || L > R + off + 10) continue; // just across the joint line: glenoid subchondral bone and vault
      if ((d[0] * med[0] + d[1] * med[1] + d[2] * med[2]) / L < Math.cos(65 * Math.PI / 180)) continue;
      const q = i + nx * (j + ny * k), x = vec(q);
      let ok = true, mx = 0, w = new Float32Array(nch);
      for (let c = 0; c < nch; c++) { if (!Number.isFinite(x[c])) { ok = false; break; } mx = Math.max(mx, x[c]); w[c] = 1; }
      if (!ok || mx < 0.42) continue; // dark or grey: cortex, tendon, labrum, capsule, partial volume
      if (mx > 1.1 || G.fs.some((f, c) => !f && x[c] > 0.85)) continue; // fluid: bright on non-fat-suppressed T2
      if (protoD2(muscle, x, w, 1.8) < 6) continue;
      if (marrow.some((m) => protoD2(m, x, w, 1.6) < 4)) continue; // already modelled (and fat looks like fatty marrow)
      cand[q] = 1;
    }
    // largest connected cluster of candidates
    const seen = new Uint8Array(cand.length); let bestC = null;
    for (let s0 = 0; s0 < cand.length; s0++) {
      if (!cand[s0] || seen[s0]) continue;
      const comp = [], st = [s0]; seen[s0] = 1;
      while (st.length) { const q = st.pop(); comp.push(q); const i = q % nx, j = ((q / nx) | 0) % ny, k = (q / pl) | 0;
        for (let c = -1; c <= 1; c++) for (let b = -1; b <= 1; b++) for (let a = -1; a <= 1; a++) { const r = (i + a) + nx * ((j + b) + ny * (k + c)); if (r >= 0 && r < cand.length && cand[r] && !seen[r]) { seen[r] = 1; st.push(r); } } }
      if (!bestC || comp.length > bestC.length) bestC = comp;
    }
    let g = null;
    if (bestC && bestC.length * v ** 3 > 250) {
      // the largest cluster that passes both tests (the shell across the joint also catches capsule and muscle, and
      // which of them is the bigger cluster changes with a millimetre of head radius)
      g = kmeans(bestC.map(vec), nch, 2, 0.2).find((p) =>
        // a glenoid prototype that is close to muscle would pull muscle into bone
        protoD2(muscle, Float32Array.from(p.med), w1, 1.8) >= 6 &&
        // marrow (red or fatty) holds fat: on a sequence without fat suppression it is brighter than muscle. A darker
        // "glenoid" is cortex, tendon or capsule.
        !G.fs.some((f, c) => !f && Number.isFinite(p.med[c]) && Number.isFinite(muscle.med[c]) && p.med[c] < muscle.med[c] + 1.5 * muscle.sd[c])) || null;
    }
    return { g, n: bestC ? bestC.length : 0 };
  };
  let gl = findGlenoid(3);
  if (!gl.g) { const g2 = findGlenoid(5); if (g2.g) gl = g2; }
  const glenoid = gl.g;
  return { marrow, muscle, glenoid, medialDir: med, glenoidVoxels: gl.n };
}

/**
 * vols: [{ dims, data, origin, stepX, stepY, stepZ, desc }] (one per MR series of the study).
 * Returns { volume (CT-like, Int16 HU), head, stats, box, notes } or throws.
 */
export function mriToPseudoCT(vols, { voxel = 0.7, coarse = 1.6, k = 1.6, pThr = 0.45, onProgress = () => {} } = {}) {
  const S = vols.map((v) => prepSeries(v, v.desc || ''));
  const box = fusedBox(S);
  onProgress(0.1, 'MRI: fusing the sequences');
  const G = coarseGrid(S, box, coarse);
  onProgress(0.3, 'MRI: finding the humeral head');
  const head = houghHead(G);
  if (!head) throw new Error('No humeral head was found in the MRI.');
  const protos = learnPrototypes(G, head);
  const P = [...protos.marrow, ...(protos.glenoid ? [protos.glenoid] : [])];
  const stats = P.map((p) => ({ med: Array.from(p.med), sd: Array.from(p.sd) }));
  onProgress(0.45, 'MRI: classifying bone marrow');
  // fine grid
  const dims = [0, 1, 2].map((a) => Math.max(2, Math.floor((box.hi[a] - box.lo[a]) / voxel) + 1));
  const [nx, ny, nz] = dims, N = nx * ny * nz;
  const prob = new Float32Array(N), air = new Uint8Array(N), dark = new Uint8Array(N), nCov = new Uint8Array(N);
  const minCov = S.length >= 3 ? 2 : 1; // a voxel seen by one series only (field-of-view edges) is not trusted
  const vv = new Float32Array(S.length), ww = new Float32Array(S.length);
  // channels that separate each marrow prototype from muscle (null: none does; then every channel counts)
  const mu = protos.muscle;
  const disc = P.map((pr) => {
    const d = S.map((_, c) => Number.isFinite(pr.med[c]) && Number.isFinite(mu.med[c]) && Math.abs(pr.med[c] - mu.med[c]) > 2.5 * Math.max(pr.sd[c], mu.sd[c]));
    return d.some(Boolean) ? d : null;
  });
  // well below muscle where muscle is bright (fluid-sensitive), and dark in absolute terms everywhere
  const dimLvl = S.map((_, c) => Math.min(0.3, Number.isFinite(protos.muscle.med[c]) && protos.muscle.med[c] > 0.4 ? 0.55 * protos.muscle.med[c] : 0.3));
  const darkLvl = S.map((_, c) => Math.min(0.22, 0.5 * Math.min(...P.map((p) => (Number.isFinite(p.med[c]) ? p.med[c] : 1)))));
  let q = 0;
  for (let kk = 0; kk < nz; kk++) {
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++, q++) {
      const p = [box.lo[0] + i * voxel, box.lo[1] + j * voxel, box.lo[2] + kk * voxel];
      let allLow = true, any = false, sw = 0, sDark = 0, allDim = true;
      for (let s = 0; s < S.length; s++) {
        const r = sampleSeries(S[s], p);
        if (!r) { ww[s] = 0; continue; }
        any = true;
        const w = (0.2 + Math.exp(-((r.dz / (0.35 * S[s].gap)) ** 2))) / Math.sqrt(S[s].gap * S[s].px);
        vv[s] = r.v; ww[s] = w; sw += w; nCov[q]++;
        if (r.v > 0.07) allLow = false;
        if (r.v < darkLvl[s]) sDark += w;
        if (r.v > dimLvl[s]) allDim = false;
      }
      if (!any) { air[q] = 2; continue; } // not covered
      // marrow must match in every sequence: mean and worst (well-sampled) squared z-score
      let d2 = Infinity;
      for (let pi = 0; pi < P.length; pi++) {
        // only where a sequence that separates this marrow from muscle is sampled well enough
        if (disc[pi]) { let wd = 0; for (let c = 0; c < S.length; c++) if (disc[pi][c]) wd += ww[c]; if (wd < 0.3 * sw) continue; }
        let dp = protoD2(P[pi], vv, ww, k);
        // a separating sequence counts in full wherever it is sampled at all (between its slices its weight is low)
        if (disc[pi]) for (let c = 0; c < S.length; c++) if (disc[pi][c] && ww[c] > 0) { const z = (vv[c] - P[pi].med[c]) / (k * P[pi].sd[c]); dp = Math.max(dp, 0.5 * z * z); }
        d2 = Math.min(d2, dp);
      }
      prob[q] = Number.isFinite(d2) ? Math.exp(-0.5 * d2) : 0;
      if (allLow) air[q] = 1;
      if (sw && sDark / sw > 0.6) dark[q] = 1;
      else if (allDim && nCov[q] >= minCov) dark[q] = 2; // dim in every sequence: sclerotic/cortical bone, or labrum/capsule
    }
    if (kk % 16 === 0) onProgress(0.45 + 0.3 * (kk / nz), 'MRI: classifying bone marrow');
  }
  onProgress(0.78, 'MRI: separating the bones');
  // red marrow is speckled (trabeculae, partial volume): smooth the probability before thresholding
  const probS = blur3(prob, dims);
  prob.set(probS);
  const mask = new Uint8Array(N);
  // across the joint (glenoid, which is thin and red-marrowed in the young) a lower threshold
  const C0 = head.center, R0 = head.radius, md = protos.medialDir;
  for (let kk = 0, i = 0; kk < nz; kk++) for (let j = 0; j < ny; j++) for (let ii = 0; ii < nx; ii++, i++) {
    let t = pThr;
    if (prob[i] > 0.2 && prob[i] <= pThr) {
      const d = [box.lo[0] + ii * voxel - C0[0], box.lo[1] + j * voxel - C0[1], box.lo[2] + kk * voxel - C0[2]], L = Math.hypot(...d);
      if (L > R0 + 2 && L < R0 + 35 && (d[0] * md[0] + d[1] * md[1] + d[2] * md[2]) / L > 0.35) t = 0.7 * pThr;
    }
    mask[i] = prob[i] > t && nCov[i] >= minCov ? 1 : 0;
  }
  // fat under the skin is marrow-like too: drop everything within 6 mm of air, break thin bridges (intermuscular fat,
  // partial volume through thin cortex) by an erosion, keep the components that stay clear of the body wall, then grow
  // them back inside the original mask
  // air = dark voxels connected to the edge of the grid (outside the body); cortex and tendons are dark too but enclosed
  const airM = new Uint8Array(N);
  {
    const st = [];
    const push = (q) => { if (!airM[q] && air[q]) { airM[q] = 1; st.push(q); } };
    for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) if (i === 0 || j === 0 || k === 0 || i === nx - 1 || j === ny - 1 || k === nz - 1) push(i + nx * (j + ny * k));
    const pl = nx * ny;
    while (st.length) {
      const q = st.pop(), i = q % nx, j = ((q / nx) | 0) % ny, k = (q / pl) | 0;
      if (i > 0) push(q - 1); if (i < nx - 1) push(q + 1); if (j > 0) push(q - nx); if (j < ny - 1) push(q + nx); if (k > 0) push(q - pl); if (k < nz - 1) push(q + pl);
    }
    for (let i = 0; i < N; i++) if (air[i] === 2) airM[i] = 0; // not covered: unknown, not air
  }
  const nearAir = dilate(airM, dims, Math.round(6 / voxel));
  const core = new Uint8Array(N); for (let i = 0; i < N; i++) core[i] = mask[i] && !nearAir[i] ? 1 : 0;
  const er = erode(core, dims, Math.max(1, Math.round(1.2 / voxel)));
  const cc = components26(er, dims);
  const near2 = dilate(airM, dims, Math.round(9 / voxel));
  // subcutaneous fat lies (almost) entirely within 9 mm of the skin; bone mostly deeper
  const nNear = new Int32Array(cc.count + 1);
  for (let i = 0; i < N; i++) if (cc.labels[i] && near2[i]) nNear[cc.labels[i]]++;
  const bad = new Uint8Array(cc.count + 1);
  for (let l = 1; l <= cc.count; l++) if (nNear[l] > 0.3 * cc.size[l]) bad[l] = 1;
  const minVox = 120 / voxel ** 3;
  let keep = new Uint8Array(N);
  for (let i = 0; i < N; i++) { const l = cc.labels[i]; if (l && !bad[l] && cc.size[l] >= minVox) keep[i] = 1; }
  for (let it = 0; it < Math.max(1, Math.round(1.2 / voxel)) + 1; it++) { const d1 = dilate(keep, dims, 1); for (let i = 0; i < N; i++) d1[i] = d1[i] && mask[i] ? 1 : 0; keep = d1; }
  mask.set(keep);
  const cnt = (m) => { let n = 0; for (let i = 0; i < N; i++) if (m[i]) n++; return n; };
  if (globalThis.MRI_DEBUG) console.log('mask', cnt(core), 'eroded', cnt(er), 'comps', cc.count, 'bad', bad.reduce((a, b) => a + b, 0), 'kept', cnt(keep), 'air', cnt(airM));
  // dark glenoid bone (sclerotic or fat-suppressed fatty marrow is dark in every sequence): grow from the marrow through
  // voxels that are dark in all sequences, up to 5 mm, across the joint only (medial cone, 2-22 mm off the head)
  {
    const C0 = head.center, R0 = head.radius, md = protos.medialDir;
    const okZone = (q) => {
      const i = q % nx, j = ((q / nx) | 0) % ny, kq = (q / (nx * ny)) | 0;
      const d = [box.lo[0] + i * voxel - C0[0], box.lo[1] + j * voxel - C0[1], box.lo[2] + kq * voxel - C0[2]], L = Math.hypot(...d);
      return L > R0 + 2 && L < R0 + 22 && (d[0] * md[0] + d[1] * md[1] + d[2] * md[2]) / L > 0.3;
    };
    let front = [];
    for (let q = 0; q < N; q++) if (mask[q] && okZone(q)) front.push(q);
    const pl = nx * ny;
    for (let it = 0; it < Math.round(6 / voxel); it++) {
      const nxt = [];
      for (const q of front) for (const r of [q - 1, q + 1, q - nx, q + nx, q - pl, q + pl]) {
        if (r < 0 || r >= N || mask[r] || !dark[r] || airM[r]) continue;
        if (!okZone(r)) continue;
        mask[r] = 1; nxt.push(r);
      }
      front = nxt;
    }
  }
  // subchondral glenoid: the articular plate is dark (and sclerotic) on MRI, so the marrow ends a few mm short of the
  // joint. Across the joint (medial hemisphere), where marrow starts within 7 mm of the head surface, the bone is
  // filled out to the joint line, kept at least gapMm off the head sphere (CT joint space at the bone threshold ~2 mm).
  {
    const C0 = head.center, R0 = head.radius, md = protos.medialDir, gapMm = 2.2, st = 0.35;
    const ND = 6000;
    for (let t = 0; t < ND; t++) {
      const z = 1 - (2 * (t + 0.5)) / ND, rr = Math.sqrt(1 - z * z), ph = t * 2.399963;
      const u = [rr * Math.cos(ph), rr * Math.sin(ph), z];
      if (u[0] * md[0] + u[1] * md[1] + u[2] * md[2] < 0.15) continue;
      const idx = (r) => {
        const i = Math.round((C0[0] + u[0] * r - box.lo[0]) / voxel), j = Math.round((C0[1] + u[1] * r - box.lo[1]) / voxel), kq = Math.round((C0[2] + u[2] * r - box.lo[2]) / voxel);
        return i < 0 || j < 0 || kq < 0 || i >= nx || j >= ny || kq >= nz ? -1 : i + nx * (j + ny * kq);
      };
      let t1 = -1;
      for (let r = R0 + gapMm; r <= R0 + 7; r += st) { const q = idx(r); if (q >= 0 && mask[q]) { t1 = r; break; } }
      if (t1 < 0) continue;
      // only where it is the glenoid's own marrow that continues (not a sliver): 3 mm of marrow beyond
      let deep = 0; for (let r = t1; r <= t1 + 3; r += st) { const q = idx(r); if (q >= 0 && mask[q]) deep++; }
      if (deep < 0.7 * (3 / st)) continue;
      for (let r = Math.max(R0 + gapMm, t1 - 3.5); r < t1; r += st * 0.7) { const q = idx(r); if (q >= 0) mask[q] = 1; }
    }
  }
  // cortex: a shell of dark voxels (all sequences) up to 1.4 mm outside the marrow
  let bone = mask;
  for (let it = 0; it < Math.round(1.4 / voxel); it++) {
    const d1 = dilate(bone, dims, 1);
    for (let i = 0; i < N; i++) if (d1[i] && !bone[i] && !dark[i] && it > 0) d1[i] = 0;
    bone = d1;
  }
  // smooth to a CT-like volume (bone 700, soft tissue 0)
  const hu = new Int16Array(N);
  const sm = blur3(bone, dims);
  for (let i = 0; i < N; i++) hu[i] = airM[i] ? -800 : Math.round(-20 + 760 * sm[i]);
  onProgress(0.85, 'MRI: done');
  return {
    volume: { dims, data: hu, origin: box.lo.slice(), stepX: [voxel, 0, 0], stepY: [0, voxel, 0], stepZ: [0, 0, voxel], spacing: [voxel, voxel, voxel], info: { modality: 'MR-derived' } },
    head: { center: head.center, radius: head.radius, rms: 1, inliers: 0, coverage: head.coverage, candidates: head.candidates },
    stats, series: S.map((x) => x.desc), protos, box, prob, dims, voxel, coarse: G,
  };
}

function dilate(m, dims, r) {
  if (r <= 0) return m.slice();
  const [nx, ny, nz] = dims, pl = nx * ny;
  let cur = m.slice();
  for (let it = 0; it < r; it++) {
    const nxt = cur.slice();
    for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      const q = i + nx * (j + ny * k);
      if (cur[q]) continue;
      if ((i > 0 && cur[q - 1]) || (i < nx - 1 && cur[q + 1]) || (j > 0 && cur[q - nx]) || (j < ny - 1 && cur[q + nx]) || (k > 0 && cur[q - pl]) || (k < nz - 1 && cur[q + pl])) nxt[q] = 1;
    }
    cur = nxt;
  }
  return cur;
}

function erode(m, dims, r) {
  const inv = new Uint8Array(m.length); for (let i = 0; i < m.length; i++) inv[i] = m[i] ? 0 : 1;
  const d = dilate(inv, dims, r); const out = new Uint8Array(m.length);
  for (let i = 0; i < m.length; i++) out[i] = d[i] ? 0 : 1;
  return out;
}

function components26(mask, dims) {
  const [nx, ny, nz] = dims, pl = nx * ny, N = mask.length;
  const labels = new Int32Array(N), size = [0];
  const st = new Int32Array(N);
  let count = 0;
  for (let s = 0; s < N; s++) {
    if (!mask[s] || labels[s]) continue;
    count++; let n = 0, sp = 0; st[sp++] = s; labels[s] = count;
    while (sp) {
      const q = st[--sp]; n++;
      const i = q % nx, j = ((q / nx) | 0) % ny, k = (q / pl) | 0;
      for (let c = -1; c <= 1; c++) { const kk = k + c; if (kk < 0 || kk >= nz) continue;
        for (let b = -1; b <= 1; b++) { const jj = j + b; if (jj < 0 || jj >= ny) continue;
          for (let a = -1; a <= 1; a++) { const ii = i + a; if (ii < 0 || ii >= nx) continue;
            const r = ii + nx * (jj + ny * kk);
            if (mask[r] && !labels[r]) { labels[r] = count; st[sp++] = r; } } } }
    }
    size.push(n);
  }
  return { labels, size, count };
}

function blur3(m, dims) {
  // separable [1 2 1]/4 on a 0/1 mask, twice (≈ Gaussian sigma 1 voxel)
  const [nx, ny, nz] = dims, pl = nx * ny, N = m.length;
  let a = Float32Array.from(m), b = new Float32Array(N);
  for (let pass = 0; pass < 2; pass++) for (const [st, n, dimI] of [[1, nx, 0], [nx, ny, 1], [pl, nz, 2]]) {
    for (let q = 0; q < N; q++) {
      const c = dimI === 0 ? q % nx : dimI === 1 ? ((q / nx) | 0) % ny : (q / pl) | 0;
      const l = c > 0 ? a[q - st] : a[q], r = c < n - 1 ? a[q + st] : a[q];
      b[q] = 0.25 * l + 0.5 * a[q] + 0.25 * r;
    }
    [a, b] = [b, a];
  }
  return a;
}
export const sampleAt = sampleSeries;
