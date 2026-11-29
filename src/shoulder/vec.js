// Small 3D / 2D math helpers (plain arrays). World coordinates are DICOM patient LPS millimetres:
// +x = patient left, +y = posterior, +z = superior.

export const DEG = 180 / Math.PI;
export const RAD = Math.PI / 180;

export const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
export const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
export const mul = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
export const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
export const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
export const len = (a) => Math.hypot(a[0], a[1], a[2]);
export const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
export const unit = (a) => { const l = len(a) || 1; return [a[0] / l, a[1] / l, a[2] / l]; };
export const lerp = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
export const neg = (a) => [-a[0], -a[1], -a[2]];
export const angle = (a, b) => Math.acos(Math.max(-1, Math.min(1, dot(unit(a), unit(b))))) * DEG;
/** Component of v perpendicular to unit axis n. */
export const perpTo = (v, n) => sub(v, mul(n, dot(v, n)));
export const madd = (a, b, s) => [a[0] + b[0] * s, a[1] + b[1] * s, a[2] + b[2] * s];

/** Any unit vector perpendicular to n. */
export function anyPerp(n) {
  const a = Math.abs(n[0]) < 0.6 ? [1, 0, 0] : [0, 1, 0];
  return unit(cross(n, a));
}

// ---- 3x3 matrices, row-major arrays of 9 ----
export const I3 = () => [1, 0, 0, 0, 1, 0, 0, 0, 1];
export function mmul(A, B) {
  const C = new Array(9);
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) C[3 * i + j] = A[3 * i] * B[j] + A[3 * i + 1] * B[3 + j] + A[3 * i + 2] * B[6 + j];
  return C;
}
export const mvec = (A, v) => [A[0] * v[0] + A[1] * v[1] + A[2] * v[2], A[3] * v[0] + A[4] * v[1] + A[5] * v[2], A[6] * v[0] + A[7] * v[1] + A[8] * v[2]];
export const transpose = (A) => [A[0], A[3], A[6], A[1], A[4], A[7], A[2], A[5], A[8]];
/** Rotation by angle (radians) about unit axis (right-hand rule). */
export function rotAxis(axis, ang) {
  const [x, y, z] = unit(axis), c = Math.cos(ang), s = Math.sin(ang), t = 1 - c;
  return [t * x * x + c, t * x * y - s * z, t * x * z + s * y,
    t * x * y + s * z, t * y * y + c, t * y * z - s * x,
    t * x * z - s * y, t * y * z + s * x, t * z * z + c];
}
/** Matrix whose ROWS are the given unit vectors (world -> local coordinates). */
export const rowsOf = (a, b, c) => [a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2]];
/** Matrix whose COLUMNS are the given vectors (local -> world). */
export const colsOf = (a, b, c) => [a[0], b[0], c[0], a[1], b[1], c[1], a[2], b[2], c[2]];
/** Rotation taking orthonormal frame (a1,b1,c1) onto (a2,b2,c2). */
export const frameToFrame = (f1, f2) => mmul(colsOf(...f2), rowsOf(...f1));
/** Shortest rotation taking unit u onto unit v. */
export function rotBetween(u, v) {
  const c = dot(u, v);
  if (c > 1 - 1e-12) return I3();
  if (c < -1 + 1e-12) return rotAxis(anyPerp(u), Math.PI);
  return rotAxis(cross(u, v), Math.acos(c));
}

// ---- symmetric 3x3 eigen (Jacobi) ----
export function eigSym3(C) {
  const A = [[C[0], C[1], C[2]], [C[3], C[4], C[5]], [C[6], C[7], C[8]]];
  const V = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
  for (let sweep = 0; sweep < 40; sweep++) {
    const off = Math.abs(A[0][1]) + Math.abs(A[0][2]) + Math.abs(A[1][2]);
    if (off < 1e-14) break;
    for (const [p, q] of [[0, 1], [0, 2], [1, 2]]) {
      if (Math.abs(A[p][q]) < 1e-16) continue;
      const th = (A[q][q] - A[p][p]) / (2 * A[p][q]);
      const t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1));
      const c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < 3; k++) { const akp = A[k][p], akq = A[k][q]; A[k][p] = c * akp - s * akq; A[k][q] = s * akp + c * akq; }
      for (let k = 0; k < 3; k++) { const apk = A[p][k], aqk = A[q][k]; A[p][k] = c * apk - s * aqk; A[q][k] = s * apk + c * aqk; }
      for (let k = 0; k < 3; k++) { const vkp = V[k][p], vkq = V[k][q]; V[k][p] = c * vkp - s * vkq; V[k][q] = s * vkp + c * vkq; }
    }
  }
  const vals = [A[0][0], A[1][1], A[2][2]];
  const order = [0, 1, 2].sort((a, b) => vals[b] - vals[a]);
  return { vals: order.map((i) => vals[i]), vecs: order.map((i) => [V[0][i], V[1][i], V[2][i]]) };
}

/** PCA of a point list (array of [x,y,z]). Returns centroid, eigenvalues (desc) and eigenvectors. */
export function pca3(pts) {
  const c = [0, 0, 0];
  for (const p of pts) { c[0] += p[0]; c[1] += p[1]; c[2] += p[2]; }
  const n = pts.length || 1;
  c[0] /= n; c[1] /= n; c[2] /= n;
  const C = new Array(9).fill(0);
  for (const p of pts) {
    const x = p[0] - c[0], y = p[1] - c[1], z = p[2] - c[2];
    C[0] += x * x; C[1] += x * y; C[2] += x * z; C[4] += y * y; C[5] += y * z; C[8] += z * z;
  }
  C[3] = C[1]; C[6] = C[2]; C[7] = C[5];
  for (let i = 0; i < 9; i++) C[i] /= n;
  return { c, ...eigSym3(C) };
}

/** Least-squares plane: { c, n } (n = smallest-variance direction). */
export function fitPlane(pts) {
  const p = pca3(pts);
  return { c: p.c, n: unit(p.vecs[2]), axes: p.vecs, vals: p.vals };
}

// ---- 2D ----
export const d2 = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1]);

/** Algebraic (Kasa) circle fit then Gauss-Newton geometric refinement. pts: [[x,y],...]. */
export function fitCircle2(pts, iters = 20) {
  const n = pts.length;
  if (n < 3) return null;
  let mx = 0, my = 0;
  for (const p of pts) { mx += p[0]; my += p[1]; }
  mx /= n; my /= n;
  let Suu = 0, Svv = 0, Suv = 0, Suuu = 0, Svvv = 0, Suvv = 0, Svuu = 0;
  for (const p of pts) {
    const u = p[0] - mx, v = p[1] - my;
    Suu += u * u; Svv += v * v; Suv += u * v; Suuu += u * u * u; Svvv += v * v * v; Suvv += u * v * v; Svuu += v * u * u;
  }
  const det = Suu * Svv - Suv * Suv;
  if (Math.abs(det) < 1e-12) return null;
  const b1 = 0.5 * (Suuu + Suvv), b2 = 0.5 * (Svvv + Svuu);
  let cx = (b1 * Svv - b2 * Suv) / det + mx, cy = (Suu * b2 - Suv * b1) / det + my;
  let r = 0;
  for (const p of pts) r += Math.hypot(p[0] - cx, p[1] - cy);
  r /= n;
  for (let it = 0; it < iters; it++) {
    let A00 = 0, A01 = 0, A02 = 0, A11 = 0, A12 = 0, A22 = 0, g0 = 0, g1 = 0, g2 = 0;
    for (const p of pts) {
      const dx = p[0] - cx, dy = p[1] - cy, d = Math.hypot(dx, dy) || 1e-9;
      const J0 = -dx / d, J1 = -dy / d, J2 = -1, e = d - r;
      A00 += J0 * J0; A01 += J0 * J1; A02 += J0 * J2; A11 += J1 * J1; A12 += J1 * J2; A22 += J2 * J2;
      g0 -= J0 * e; g1 -= J1 * e; g2 -= J2 * e;
    }
    const x = solve3([A00, A01, A02, A01, A11, A12, A02, A12, A22], [g0, g1, g2]);
    if (!x) break;
    cx += x[0]; cy += x[1]; r += x[2];
    if (Math.abs(x[0]) + Math.abs(x[1]) + Math.abs(x[2]) < 1e-7) break;
  }
  let ss = 0;
  for (const p of pts) { const e = Math.hypot(p[0] - cx, p[1] - cy) - r; ss += e * e; }
  return { c: [cx, cy], r, rms: Math.sqrt(ss / n) };
}

export function solve3(A, b) {
  const M = [[A[0], A[1], A[2], b[0]], [A[3], A[4], A[5], b[1]], [A[6], A[7], A[8], b[2]]];
  for (let c = 0; c < 3; c++) {
    let p = c;
    for (let r = c + 1; r < 3; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
    if (Math.abs(M[p][c]) < 1e-14) return null;
    [M[c], M[p]] = [M[p], M[c]];
    for (let r = c + 1; r < 3; r++) { const f = M[r][c] / M[c][c]; for (let k = c; k < 4; k++) M[r][k] -= f * M[c][k]; }
  }
  const x = [0, 0, 0];
  for (let i = 2; i >= 0; i--) { let s = M[i][3]; for (let k = i + 1; k < 3; k++) s -= M[i][k] * x[k]; x[i] = s / M[i][i]; }
  return x;
}

/** Signed area of a 2D polygon (counter-clockwise positive). */
export function polyArea(poly) {
  let a = 0;
  for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) a += (poly[j][0] + poly[i][0]) * (poly[j][1] - poly[i][1]);
  return -a / 2;
}

/** Point-in-polygon (even-odd). */
export function inPoly(poly, x, y) {
  let inside = false;
  for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) {
    const xi = poly[i][0], yi = poly[i][1], xj = poly[j][0], yj = poly[j][1];
    if ((yi > y) !== (yj > y) && x < ((xj - xi) * (y - yi)) / (yj - yi) + xi) inside = !inside;
  }
  return inside;
}

/** x-coordinates where the horizontal line y = y0 crosses the polygon, sorted. */
export function polyCrossingsX(poly, y0) {
  const xs = [];
  for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) {
    const [xi, yi] = poly[i], [xj, yj] = poly[j];
    if ((yi > y0) !== (yj > y0)) xs.push(xi + ((y0 - yi) * (xj - xi)) / (yj - yi));
  }
  return xs.sort((a, b) => a - b);
}

export function mulberry32(a) {
  return () => {
    a = (a + 0x6D2B79F5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** Gaussian random (Box-Muller) from a uniform rng. */
export function gauss(rng) {
  const u = Math.max(1e-12, rng()), v = rng();
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
}
