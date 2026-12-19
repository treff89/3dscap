// Latarjet planning: the patient's own coracoid is found on the scan, the graft is cut at the usual osteotomy level
// (near-coronal cut at the knee, just anterior of the coracoclavicular ligaments), and placed on the anteroinferior glenoid, flush with the
// articular surface, in the classic (lateral surface articular) or congruent-arc (inferior surface articular)
// orientation. The reconstructed glenoid outline then feeds the same glenoid-track and engagement simulation as the
// native glenoid.
//
// Worker side: findCoracoid (segmentation). Page side: placeGraft / reconstructedGlenoid / romMap (pure geometry, so
// the surgeon can change the orientation and the position live).
import { SCAPULA } from './segment.js';
import { sub, add, mul, dot, cross, unit, pca3, polyCrossingsX } from './vec.js';
import { K } from './constants.js';
import { anteriorRim, trackStatus } from './track.js';
import { poseMatrix, contactAt, isEngaged } from './kinematics.js';

export const LATARJET_DEFAULTS = {
  // cut where the axis meets the plane: tip to the trapezoid insertion 25.4 mm and grafts ~25 mm (Sahu 2019,
  // PMID 30509610), measured on bone; on CT the tip and the cut face read ~1-2 mm long each at the bone threshold
  graftLengthMm: 22,
  minLengthMm: 15,
  centreClock: 4, // graft centred at 4 o'clock (right-shoulder clock): 3-5 o'clock, ~70-90% below the equator
};

/**
 * Find the coracoid process on the segmented scapula and cut the graft.
 * seg: segmentShoulder() result; labels: solid labels; gl: analyzeGlenoid() result (with at3).
 * Returns { ok, graftMask (Uint8, 1 = graft voxel), tip, base, axis, e2, e3, dInf, centroid, lengthMm, widthMm,
 * thicknessMm, volumeMm3, notes }.
 */
export function findCoracoid(seg, labels, gl, o = {}) {
  const opt = { ...LATARJET_DEFAULTS, ...o };
  const out = { ok: false, notes: [] };
  if (!gl.circle) { out.notes.push('No glenoid circle: the coracoid could not be located.'); return out; }
  const g = seg.grid, [nx, ny, nz] = g.dims, v = g.voxel, plane = nx * ny;
  const O = gl.at3(gl.circle.c[0], gl.circle.c[1]), r = gl.circle.r;
  const ant = gl.ant, sup = gl.sup, n = gl.n;
  // candidate scapular bone: anterior of the native glenoid circle, not far medial (the blade), from just below the
  // glenoid centre to well above it
  const xMin = r + 4;
  const supRim = gl.at3(gl.circle.c[0], gl.circle.c[1] + 0.5 * gl.height);
  const cand = new Uint8Array(labels.length);
  let nc = 0;
  for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const q = i + nx * (j + ny * k);
    if (labels[q] !== SCAPULA) continue;
    const d = sub(g.toWorld(i, j, k), O);
    const x = dot(d, ant), y = dot(d, sup), z = dot(d, n);
    // in front of the glenoid, or (the coracoid's base and knee) above it and anterior of its centre
    if (((x > xMin && y > -15) || (x > 2 && y > 0.4 * gl.height)) && x < 60 && y < 55 && z > -32 && z < 30) { cand[q] = 1; nc++; }
  }
  if (nc * v ** 3 < 400) { out.notes.push('No bone anterior of the glenoid that could be the coracoid (it may be outside the scan).'); return out; }
  // connected components (6-neighbour), keep the largest that reaches well anterior
  const comp = new Int32Array(labels.length);
  let best = null, nComp = 0;
  for (let s = 0; s < cand.length; s++) {
    if (!cand[s] || comp[s]) continue;
    nComp++;
    const st = [s], mem = [];
    comp[s] = nComp;
    let maxX = -Infinity, near = Infinity;
    while (st.length) {
      const q = st.pop(); mem.push(q);
      const i = q % nx, j = ((q / nx) | 0) % ny, k = (q / plane) | 0;
      const pw = g.toWorld(i, j, k), x = dot(sub(pw, O), ant); if (x > maxX) maxX = x;
      const dn = Math.hypot(...sub(pw, supRim)); if (dn < near) near = dn;
      const nb = [];
      if (i > 0) nb.push(q - 1); if (i < nx - 1) nb.push(q + 1);
      if (j > 0) nb.push(q - nx); if (j < ny - 1) nb.push(q + nx);
      if (k > 0) nb.push(q - plane); if (k < nz - 1) nb.push(q + plane);
      for (const w of nb) if (cand[w] && !comp[w]) { comp[w] = nComp; st.push(w); }
    }
    // the coracoid arises from the superior glenoid neck; the clavicle (when joined to the acromion) does not
    if (maxX < r + 6 || maxX > 55 || near > 22) continue; // a bar that runs on beyond 55 mm is the clavicle
    if (!best || mem.length > best.length) best = mem;
  }
  if (!best || best.length * v ** 3 < 600) { out.notes.push('The coracoid process was not found anterior of the glenoid.'); return out; }
  const P = best.map((q) => g.toWorld(q % nx, ((q / nx) | 0) % ny, (q / plane) | 0));
  const X = P.map((p) => dot(sub(p, O), ant));
  // tip: the most anterior point; base: where the process leaves the candidate region (nearest the glenoid)
  let ti = 0; for (let q = 1; q < P.length; q++) if (X[q] > X[ti]) ti = q;
  const tip = P[ti];
  const baseP = P.filter((_, q) => X[q] < 10);
  const base = baseP.length ? mul(baseP.reduce((a, p) => add(a, p), [0, 0, 0]), 1 / baseP.length) : O;
  // axis of the horizontal limb: the 30 mm nearest the tip
  const near = P.filter((p) => Math.hypot(...sub(p, tip)) < 30);
  if (near.length < 30) { out.notes.push('The coracoid is too small on this scan to plan a graft.'); return out; }
  const A = pca3(near);
  let e1 = unit(A.vecs[0]);
  if (dot(e1, sub(base, tip)) < 0) e1 = mul(e1, -1);
  // available length along the axis
  let tMax = 0;
  for (const p of P) { const d = sub(p, tip), t = dot(d, e1); if (t > tMax && Math.hypot(...sub(d, mul(e1, t))) < 12) tMax = t; }
  const L = Math.max(opt.minLengthMm, Math.min(opt.graftLengthMm, tMax - 3));
  if (tMax < opt.minLengthMm + 2) out.notes.push(`The coracoid on the scan is short (${tMax.toFixed(0)} mm from the tip): the graft may be shorter than planned.`);
  // osteotomy: a near-coronal plane (normal = the patient's anterior, LPS -y, turned at most 45 deg towards the
  // coracoid's axis) at the knee, crossing the axis L from the tip. Everything in front of it that is joined to the
  // tip goes with the graft - the whole cross-section, as with a saw cut, not a cylinder around the axis.
  const antP = [0, -1, 0];
  let cn = mul(e1, -1);
  const cosA = dot(cn, antP);
  if (cosA < Math.SQRT1_2) {
    // rotate from antP towards -e1 until within 45 deg
    const w = unit(sub(cn, mul(antP, cosA)));
    cn = cosA > -0.5 ? unit(add(mul(antP, Math.SQRT1_2), mul(w, Math.SQRT1_2))) : cn;
  } else cn = antP;
  const cutP = add(tip, mul(e1, L));
  const keep = new Uint8Array(labels.length), idx = new Map();
  for (let q = 0; q < best.length; q++) if (dot(sub(P[q], cutP), cn) > 0 && Math.hypot(...sub(P[q], tip)) < L + 15) { keep[best[q]] = 1; idx.set(best[q], q); }
  const graftMask = new Uint8Array(labels.length);
  const G = [];
  const st = [best[ti]];
  if (keep[best[ti]]) graftMask[best[ti]] = 1;
  while (st.length) {
    const q = st.pop(); G.push(P[idx.get(q)]);
    const i = q % nx, j = ((q / nx) | 0) % ny, k = (q / plane) | 0;
    const nb = [];
    if (i > 0) nb.push(q - 1); if (i < nx - 1) nb.push(q + 1);
    if (j > 0) nb.push(q - nx); if (j < ny - 1) nb.push(q + nx);
    if (k > 0) nb.push(q - plane); if (k < nz - 1) nb.push(q + plane);
    for (const w of nb) if (keep[w] && !graftMask[w]) { graftMask[w] = 1; st.push(w); }
  }
  if (G.length < 30) { out.notes.push('The coracoid is too small on this scan to plan a graft.'); return out; }
  // also the voxels of the tip that fall outside the candidate region (rare: the tip curling below y = -15)
  // the graft's own frame (after the oblique cut it differs from the tip axis): long axis tip -> cut, thinnest axis
  const B = pca3(G);
  const tipAxis = e1;
  e1 = unit(B.vecs[0]);
  if (dot(e1, tipAxis) < 0) e1 = mul(e1, -1);
  let e2 = unit(B.vecs[1]), e3 = unit(B.vecs[2]);
  const ext = (e) => { const t = G.map((p) => dot(p, e)).sort((a, b) => a - b); return t[Math.floor(0.99 * (t.length - 1))] - t[Math.floor(0.01 * (t.length - 1))] + v; };
  const centroid = mul(G.reduce((a, p) => add(a, p), [0, 0, 0]), 1 / G.length);
  // the coracoid's broad undersurface (articular in the congruent-arc orientation): its normal is the thinnest axis,
  // turned to point down
  let dInf = e3;
  if (dot(dInf, [0, 0, -1]) < 0) dInf = mul(dInf, -1);
  e3 = dInf; e2 = unit(cross(e3, e1));
  Object.assign(out, {
    ok: true, graftMask, tip, base, axis: e1, tipAxis, e2, e3, dInf, centroid,
    lengthMm: ext(e1), widthMm: ext(e2), thicknessMm: ext(e3), volumeMm3: G.length * v ** 3,
    availableMm: tMax, plannedLengthMm: L, cutNormal: cn, cutPoint: cutP,
  });
  if (out.widthMm > 24 || out.thicknessMm > 20 || out.lengthMm > 36) { out.ok = false; out.notes.push('The bone found anterior of the glenoid does not have a coracoid shape (other bone may be joined to it).'); }
  return out;
}

/**
 * Bone around the glenoid for seating the graft and measuring the screws on the page: the scapula after the coracoid
 * osteotomy (graftMask removed), sampled on a 0.5 mm box in the en-face frame (x = ant, y = sup, z = n from
 * gl.origin). Returns { o: [x, y, z] of the first sample, n: [nx, ny, nz], step, data: Uint8Array (1 = bone) }.
 */
export function boneBox(seg, labels, gl, graftMask = null) {
  if (!gl.circle) return null;
  const g = seg.grid, [cx, cy] = gl.circle.c, r = gl.circle.r, step = 0.5;
  const o = [cx - r - 36, cy - 34, gl.zMean - 24];
  const n = [Math.ceil((2 * r + 54) / step), Math.ceil(60 / step), Math.ceil(30 / step)];
  const data = new Uint8Array(n[0] * n[1] * n[2]);
  const [nx, ny, nz] = g.dims;
  // a stepped-off (malunited) rim fragment is excised before the graft goes on: not bone to seat on
  const so = gl.stepOff && gl.stepOff.cells && gl.stepOff.cells.length ? new Set(gl.stepOff.cells.map(([x, y]) => x + ':' + y)) : null;
  const inFrag = (x, y, z) => so && z > gl.zMean - 9 && z < gl.zMean + 4 && so.has(Math.round(x) + ':' + Math.round(y));
  for (let k = 0; k < n[2]; k++) for (let j = 0; j < n[1]; j++) {
    const y = o[1] + j * step, z = o[2] + k * step;
    const base = add(add(gl.origin, mul(gl.sup, y)), mul(gl.n, z));
    for (let i = 0; i < n[0]; i++) {
      if (so && inFrag(o[0] + i * step, y, z)) continue;
      const q = g.toIdx(add(base, mul(gl.ant, o[0] + i * step)));
      const a = Math.round(q[0]), bb = Math.round(q[1]), c = Math.round(q[2]);
      if (a < 0 || bb < 0 || c < 0 || a >= nx || bb >= ny || c >= nz) continue;
      const v = a + nx * (bb + ny * c);
      if (labels[v] === SCAPULA && !(graftMask && graftMask[v])) data[i + n[0] * (j + n[1] * k)] = 1;
    }
  }
  return { o, n, step, data };
}

/** Bone lookup in a boneBox (nearest sample; false outside the box). */
function boneAt(B, x, y, z) {
  const i = Math.round((x - B.o[0]) / B.step), j = Math.round((y - B.o[1]) / B.step), k = Math.round((z - B.o[2]) / B.step);
  if (i < 0 || j < 0 || k < 0 || i >= B.n[0] || j >= B.n[1] || k >= B.n[2]) return false;
  return B.data[i + B.n[0] * (j + B.n[1] * k)] === 1;
}

/** Anterior bone surface: for rays along -ant at (y, z), the x of the first bone met from the front (cached). */
const surfCache = new WeakMap();
function anteriorSurface(B) {
  let S = surfCache.get(B);
  if (S) return S;
  const [nx, ny, nz] = B.n, xa = new Float32Array(ny * nz).fill(NaN);
  for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) {
    const row = nx * (j + ny * k);
    if (B.data[row + nx - 1]) continue; // starts inside bone: no clean surface on this ray
    for (let i = nx - 1; i >= 0; i--) if (B.data[row + i]) { xa[j + ny * k] = B.o[0] + i * B.step; break; }
  }
  S = { xa, at: (y, z) => { const j = Math.round((y - B.o[1]) / B.step), k = Math.round((z - B.o[2]) / B.step); return j < 0 || k < 0 || j >= ny || k >= nz ? NaN : xa[j + ny * k]; } };
  surfCache.set(B, S);
  return S;
}

/** Screws: two 4.0 mm cannulated screws, ~10 mm apart. */
export const SCREW = { diameterMm: 4, headMm: 7, spacingMm: 10, beyondCortexMm: 1, longWarnMm: 40, safeAngleDeg: 10 };
/** Decortication: the graft's undersurface sinks this far into the prepared neck. */
const SEAT_SINK_MM = 1;
/** The automatic tilt onto a sloping neck is capped: the graft is drilled square and fixed with screws parallel to the
 * face, and the surgeon burrs the neck flat rather than laying the graft fully along its slope. */
const MAX_TILT_DEG = 20;

// ───────────── page side: placement, reconstructed glenoid, track and range of motion ─────────────

/** Literature-mean graft (used when the patient's coracoid was not found): L 25, W 14, T 10 mm. */
export const GENERIC_GRAFT = { lengthMm: 25, widthMm: 14, thicknessMm: 10 };

/** Box mesh of the generic graft, in its own frame (e1 = length, e2 = width, e3 = thickness), centred. */
export function genericGraftMesh(g = GENERIC_GRAFT) {
  const [a, b, c] = [g.lengthMm / 2, g.widthMm / 2, g.thicknessMm / 2];
  const P = [];
  for (const z of [-c, c]) for (const y of [-b, b]) for (const x of [-a, a]) P.push(x, y, z);
  const F = [[0, 1, 3, 2], [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6], [0, 2, 6, 4], [1, 5, 7, 3]];
  const I = [];
  for (const [p, q, r, s] of F) I.push(p, q, r, p, r, s);
  return { positions: Float32Array.from(P), indices: Uint32Array.from(I) };
}

/** Points every 1 mm over the generic graft's box (its 8 corners alone would give a two-point footprint). */
function boxSamples(g) {
  const [a, b, c] = [g.lengthMm / 2, g.widthMm / 2, g.thicknessMm / 2], out = [];
  for (let x = -a; x <= a + 1e-6; x += 1) for (let y = -b; y <= b + 1e-6; y += 1) for (let z = -c; z <= c + 1e-6; z += 1) {
    if (Math.abs(Math.abs(x) - a) < 0.5 || Math.abs(Math.abs(y) - b) < 0.5 || Math.abs(Math.abs(z) - c) < 0.5) out.push(x, y, z);
  }
  return Float32Array.from(out);
}

/** 3x3 row-major helpers. */
export const mm3 = (A, B) => [0, 1, 2].map((r) => [0, 1, 2].map((c) => A[3 * r] * B[c] + A[3 * r + 1] * B[3 + c] + A[3 * r + 2] * B[6 + c])).flat();
const mv3 = (A, p) => [A[0] * p[0] + A[1] * p[1] + A[2] * p[2], A[3] * p[0] + A[4] * p[1] + A[5] * p[2], A[6] * p[0] + A[7] * p[1] + A[8] * p[2]];
export const rotAxis = (k, deg) => {
  const t = (deg * Math.PI) / 180, c = Math.cos(t), s = Math.sin(t), C = 1 - c, [x, y, z] = k;
  return [c + x * x * C, x * y * C - z * s, x * z * C + y * s, y * x * C + z * s, c + y * y * C, y * z * C - x * s, z * x * C - y * s, z * y * C + x * s, c + z * z * C];
};
/**
 * A gizmo turn of deg about the world axis gl.ant / gl.sup / gl.n (axis 0, 1, 2), as the en-face user rotation that
 * placeGraft applies, accumulated onto Rprev. The en-face frame (ant, sup, n) is mirrored on one side (ant = n x sup
 * flipped to point anterior), and there a world turn by deg is a turn by -deg in frame coordinates.
 */
export function gizmoTurn(gl, axis, deg, Rprev = null) {
  const [x, y, z] = [gl.ant, gl.sup, gl.n];
  const hand = Math.sign(x[0] * (y[1] * z[2] - y[2] * z[1]) - x[1] * (y[0] * z[2] - y[2] * z[0]) + x[2] * (y[0] * z[1] - y[1] * z[0])) || 1;
  const k = [0, 0, 0]; k[axis] = 1;
  return mm3(rotAxis(k, hand * deg), Rprev || [1, 0, 0, 0, 1, 0, 0, 0, 1]);
}
const pctOf = (a, p) => { if (!a.length) return NaN; const t = Float64Array.from(a).sort(); return t[Math.min(t.length - 1, Math.max(0, Math.round(p * (t.length - 1))))]; };

/** No user adjustment. adj: dx, dy, dz (mm along ant, sup, n from the seated position); the rotation about the graft
 * centre either as R (3x3 row-major, en-face frame: accumulated gizmo turns) or rx, ry, rz (deg about ant, sup, n). */
export const NO_ADJ = { dx: 0, dy: 0, dz: 0, rx: 0, ry: 0, rz: 0, R: null };

/**
 * Place the graft. s: shoulder result (glenoid, latarjet with boneBox, meshes.graft), o: { orient: 'classic' |
 * 'congruent', clock (3-6, right-shoulder clock), medialMm (graft surface below the glenoid surface), remodel, adj }.
 * Automatic seating: long axis parallel to the joint line (superior), centred at the clock position; the articular
 * surface flush with the native rim (75th percentile of the graft's top surface, so one bump does not set it); the
 * undersurface against the patient's anterior neck (ray-cast on the bone box), sunk 1 mm into the decorticated bone.
 * The user's rotations (about the graft centre) are applied before seating, so a turned graft is re-seated; the
 * user's translations are offsets from the seated position.
 * Returns { R (3x3 row-major), c0, T (world = R (p - c0) + T), footprint [{y, x0, x1}], zTop, zArt, xPlane, yc,
 * screws, seat, ... }.
 */
export function placeGraft(s, o = {}) {
  const orient = o.orient || 'classic', clock = o.clock ?? LATARJET_DEFAULTS.centreClock, medialMm = o.medialMm ?? 0;
  const adj = { ...NO_ADJ, ...(o.adj || {}) };
  const gl = s.glenoid, lt = s.latarjet || {}, B = lt.boneBox || null;
  const generic = !lt.ok || !s.meshes.graft || !s.meshes.graft.positions.length;
  // source frame (world): e1 tip -> base, e2 width, e3 inferior-surface normal
  const e1 = generic ? [1, 0, 0] : lt.axis, e3 = generic ? [0, 0, 1] : lt.e3, e2 = generic ? [0, 1, 0] : lt.e2;
  const c0 = generic ? [0, 0, 0] : lt.centroid;
  // target frame: base superior (tip inferior, the conjoint tendon hanging down), long axis along the joint line
  const T1 = gl.sup;
  const T3 = orient === 'congruent' ? gl.n : mul(gl.ant, -1); // inferior surface: articular (CA) or on the neck (classic)
  const T2 = cross(T3, T1);
  const R0 = [0, 1, 2].map((r) => [0, 1, 2].map((c) => T1[r] * e1[c] + T2[r] * e2[c] + T3[r] * e3[c])).flat();
  // en-face basis E (columns ant, sup, n) and the user's rotation in en-face coordinates
  const E = [gl.ant[0], gl.sup[0], gl.n[0], gl.ant[1], gl.sup[1], gl.n[1], gl.ant[2], gl.sup[2], gl.n[2]];
  const Et = [E[0], E[3], E[6], E[1], E[4], E[7], E[2], E[5], E[8]];
  const Ruser = adj.R || mm3(rotAxis([0, 0, 1], adj.rz), mm3(rotAxis([0, 1, 0], adj.ry), rotAxis([1, 0, 0], adj.rx)));
  const M0 = mm3(Et, R0); // source -> en-face, before any tilt
  // graft vertices in the en-face frame (relative to c0), as oriented by the frame alone
  const pos = generic ? boxSamples(GENERIC_GRAFT) : s.meshes.graft.positions;
  const Vp = [];
  for (let i = 0; i < pos.length; i += 3) Vp.push(mv3(M0, [pos[i] - c0[0], pos[i + 1] - c0[1], pos[i + 2] - c0[2]]));
  const ext = (A, k) => [pctOf(A.map((p) => p[k]), 0.02), pctOf(A.map((p) => p[k]), 0.98)];
  // target: centred on the clock position along the anterior rim
  const [cx, cy] = gl.circle.c, r = gl.circle.r;
  const th = (-(clock - 3) * 30 * Math.PI) / 180;
  const yc = cy + r * Math.sin(th);
  const [py0, py1] = ext(Vp, 1), half = (py1 - py0) / 2;
  const xs = [], zs = [];
  for (let y = yc - half; y <= yc + half; y += 1) { const c = polyCrossingsX(gl.outline, y); if (c.length) xs.push(c[c.length - 1]); }
  for (const [x, y, z] of gl.rimXYZ) if (x > cx && y > yc - half && y < yc + half) zs.push(z);
  const med = (a, d) => (a.length ? pctOf(a, 0.5) : d);
  const xPlane = med(xs, cx + r * Math.cos(th));
  const zArt = med(zs, gl.zMean); // the native articular level along the graft
  const zTop = zArt - medialMm;
  // automatic tilt about the long axis: the undersurface lies on the patient's anterior neck, which slopes away
  // medially (Theil-Sen slope of the neck's anterior surface, x against depth, over the graft's middle half), up to
  // MAX_TILT_DEG
  let tiltDeg = 0;
  if (B) {
    const S = anteriorSurface(B), rows = [];
    for (let z = zArt - 12; z <= zArt - 1.5; z += 0.5) {
      const xv = [];
      for (let y = yc - half / 2; y <= yc + half / 2; y += 0.5) { const xa = S.at(y, z); if (Number.isFinite(xa) && Math.abs(xa - xPlane) < 15) xv.push(xa); }
      if (xv.length >= 4) rows.push([z, pctOf(xv, 0.5)]);
    }
    if (rows.length >= 8) {
      const sl = [];
      for (let a = 0; a < rows.length; a++) for (let b = a + 4; b < rows.length; b++) sl.push((rows[b][1] - rows[a][1]) / (rows[b][0] - rows[a][0]));
      tiltDeg = Math.max(-10, Math.min(MAX_TILT_DEG, (Math.atan(pctOf(sl, 0.5)) * 180) / Math.PI));
    }
  }
  const Rauto = rotAxis([0, 1, 0], tiltDeg);
  const Radj = mm3(Ruser, Rauto);
  const R = mm3(E, mm3(Radj, M0));
  const Va = Vp.map((w) => mv3(Rauto, w)), V = Va.map((w) => mv3(Ruser, w));
  const [x0, x1] = ext(V, 0), [y0, y1] = ext(V, 1), [z0, z1] = ext(V, 2);
  // top surface: the highest point per 1 mm (x, y) cell; flush = its 75th percentile at the articular level
  const topOf = (A) => { const m = new Map(); for (const [x, y, z] of A) { const key = Math.round(x) + ':' + Math.round(y); const v = m.get(key); if (v === undefined || z > v) m.set(key, z); } return pctOf([...m.values()], 0.75); };
  const top = topOf(V);
  const sy = yc - (y0 + y1) / 2 + adj.dy;
  const sz = zTop - top + adj.dz;
  // seat on the neck: per 0.5 mm (y, z) cell the graft's most posterior point against the bone surface on that ray
  let sx = xPlane - SEAT_SINK_MM - x0, seat = { method: 'rim', cells: 0, contactPct: null, meanGapMm: null };
  if (B) {
    const S = anteriorSurface(B), under = new Map();
    for (const [x, y, z] of V) {
      const yy = y + sy, zz = z + sz;
      if (zz > zArt - 0.5) continue; // above the articular level there is no neck to sit on
      const key = Math.round(2 * yy) + ':' + Math.round(2 * zz);
      const u = under.get(key);
      if (!u || x < u.x) under.set(key, { x, y: yy, z: zz });
    }
    const gaps = [];
    for (const u of under.values()) { const xa = S.at(u.y, u.z); if (Number.isFinite(xa) && Math.abs(u.x - xa) < 45) gaps.push(u.x - xa); }
    if (gaps.length >= 12) {
      const g20 = pctOf(gaps, 0.2);
      sx = -SEAT_SINK_MM - g20;
      const after = gaps.map((g) => g + sx + adj.dx);
      seat = { method: 'bone', cells: gaps.length, contactPct: (100 * after.filter((g) => g <= 1).length) / after.length, meanGapMm: after.reduce((a, g) => a + Math.max(0, g), 0) / after.length };
    }
  }
  sx += adj.dx;
  const shift = [sx, sy, sz];
  const Vw = V.map(([x, y, z]) => [x + sx, y + sy, z + sz]);
  // footprint at the articular level (within 4 mm below the native surface): extent in x per 1 mm of height
  const bins = new Map();
  for (const [x, y, z] of Vw) {
    if (z < zArt - 4) continue;
    const yy = Math.round(y), b = bins.get(yy);
    if (!b) bins.set(yy, { x0: x, x1: x }); else { if (x < b.x0) b.x0 = x; if (x > b.x1) b.x1 = x; }
  }
  let xCap = Infinity;
  if (o.remodel) {
    // remodelling: the overhang beyond the native glenoid is resorbed; at ~2 years the glenoid diameter was 114% of
    // native (122.8% at 6 weeks; Plath 2018)
    const c = polyCrossingsX(gl.outline, cy), xp = c.length ? c[0] : cx - r;
    xCap = xp + 1.139 * gl.D;
  }
  const footprint = [...bins.entries()].sort((a, b) => a[0] - b[0]).map(([y, b]) => ({ y, x0: b.x0, x1: Math.min(xCap, b.x1) }));
  const at = (x, y, z) => add(add(add(gl.origin, mul(gl.ant, x)), mul(gl.sup, y)), mul(gl.n, z));
  const T = at(sx, sy, sz);
  // screws, defined in the graft before the user's rotation (parallel to the face, along -ant, through the middle of
  // the graft's depth, the inferior one 5.5 mm from the tip end, the superior one 10 mm above), turned with it
  const Y0 = pctOf(Va.map((p) => p[1]), 0.02), Y1 = pctOf(Va.map((p) => p[1]), 0.98);
  const topP = topOf(Va), Z0 = pctOf(Va.map((p) => p[2]), 0.02);
  const zScr = Math.max(topP - 9, Math.min(topP - 5, (Z0 + topP) / 2));
  const yA = Y0 + 5.5, yB = Math.min(yA + SCREW.spacingMm, Y1 - 5);
  const dir = mv3(Ruser, [-1, 0, 0]); // the automatic tilt does not turn the screws: they stay parallel to the face
  const screws = [yA, yB].map((ys, i) => {
    const P = add(mv3(Ruser, [0, ys, zScr]), shift);
    // entry: the graft surface on the line (the most anterior graft point within 1.6 mm of it)
    let tmin = Infinity;
    for (const v of Vw) { const d = sub(v, P), t = dot(d, dir); if (Math.hypot(...sub(d, mul(dir, t))) < 1.6 && t < tmin) tmin = t; }
    if (!Number.isFinite(tmin)) tmin = -10;
    const headE = add(P, mul(dir, tmin));
    let lengthMm = null, tipT = tmin + 34, inBone = false, last = null;
    if (B) {
      for (let t = tmin; t < tmin + 75; t += 0.25) {
        const q = add(P, mul(dir, t));
        if (boneAt(B, q[0], q[1], q[2])) { inBone = true; last = t; } else if (inBone && t - last > 3) break;
      }
      if (last !== null) { lengthMm = last - tmin + SCREW.beyondCortexMm; tipT = last + SCREW.beyondCortexMm; }
    }
    const tipE = add(P, mul(dir, tipT));
    return {
      name: i === 0 ? 'inferior' : 'superior', head: at(...headE), tip: at(...tipE), lengthMm,
      orderMm: lengthMm === null ? null : Math.round(lengthMm / 2) * 2,
      depthMm: zArt - headE[2], // below the native articular surface
      faceAngleDeg: (Math.asin(Math.min(1, Math.abs(dir[2]))) * 180) / Math.PI, // to the glenoid face
      measured: !!B,
    };
  });
  const topNow = top + sz;
  return {
    R, c0, T, footprint, zTop, zArt, xPlane, yc, generic, orient, clock, medialMm, remodel: !!o.remodel, adj, screws,
    seat: { ...seat, stepMm: topNow - zArt, tiltDeg }, // step: + proud, - medial of the native articular surface
    pivot: T, protrusionMm: x1 - x0 - SEAT_SINK_MM, heightMm: y1 - y0, depthMm: z1 - z0,
    dims: generic ? GENERIC_GRAFT : { lengthMm: lt.lengthMm, widthMm: lt.widthMm, thicknessMm: lt.thicknessMm },
  };
}

/** Glenoid outline after the graft (union of the native outline and the graft's footprint), and its 3D rim. */
export function reconstructedGlenoid(s, plan) {
  const gl = s.glenoid, fp = plan.footprint;
  const fx = (y) => {
    // linear interpolation of the footprint's anterior edge at height y
    if (!fp.length || y < fp[0].y - 0.5 || y > fp[fp.length - 1].y + 0.5) return null;
    let k = 0; while (k < fp.length - 1 && fp[k + 1].y < y) k++;
    const a = fp[k], b = fp[Math.min(fp.length - 1, k + 1)];
    const t = b.y === a.y ? 0 : Math.max(0, Math.min(1, (y - a.y) / (b.y - a.y)));
    return { x0: a.x0, x1: a.x1 + (b.x1 - a.x1) * t };
  };
  const inGraft = (x, y) => { const f = fx(y); return !!f && x >= f.x0 && x <= f.x1; };
  const outline = [], rim3 = [], rimXYZ = [];
  const at = (x, y, z) => add(add(add(gl.origin, mul(gl.ant, x)), mul(gl.sup, y)), mul(gl.n, z));
  let changed = 0;
  for (let b = 0; b < gl.outline.length; b++) {
    const [x, y] = gl.outline[b], r0 = Math.hypot(x, y), ux = x / (r0 || 1), uy = y / (r0 || 1);
    let rr = r0;
    // the graft extends the outline only where it touches it (a graft standing off the rim adds nothing)
    if (ux > 0) {
      let started = false;
      for (let r = r0 - 1; r < r0 + 30; r += 0.25) {
        const g = inGraft(r * ux, r * uy);
        if (g) { started = true; if (r > rr) rr = r; } else if (started || r > r0 + 4) break; // up to 4 mm off the traced rim (e.g. on a malunited fragment)
      }
    }
    if (rr > r0 + 0.2) {
      changed++;
      outline.push([rr * ux, rr * uy]);
      rimXYZ.push([rr * ux, rr * uy, plan.zTop]);
      rim3.push(at(rr * ux, rr * uy, plan.zTop));
    } else { outline.push([x, y]); rimXYZ.push(gl.rimXYZ[b]); rim3.push(gl.rim3[b]); }
  }
  const [cx, cy] = gl.circle.c, D = gl.D;
  const c = polyCrossingsX(outline, cy);
  const width = c.length >= 2 ? c[c.length - 1] - c[0] : gl.widthAtCentre;
  const dPost = D - width; // negative: the graft extends the glenoid beyond the native circle
  const GT = K.trackFactor * Math.max(D, width) - Math.max(0, dPost);
  return { outline, rim3, rimXYZ, width, dPost, GT, restoredPct: (100 * width) / D, lossPct: Math.max(0, (100 * dPost) / D), changed, cx, cy };
}

/** Kinematic model after the graft: the anterior rim and the glenoid's direction patch both include the graft. */
export function kinematicsAfter(s, plan, rec) {
  const kin = s.kin, gl = s.glenoid, C = kin.C, P = kin.patch;
  const antRim = anteriorRim({ circle: gl.circle, outline: rec.outline, rim3: rec.rim3 }, C);
  const mask = Uint8Array.from(P.mask);
  const at = (x, y, z) => add(add(add(gl.origin, mul(gl.ant, x)), mul(gl.sup, y)), mul(gl.n, z));
  for (const f of plan.footprint) for (let x = f.x0; x <= f.x1; x += 0.5) {
    const w = unit(sub(at(x, f.y, plan.zTop), C)), cg = dot(w, P.g);
    if (cg <= 0.2) continue;
    const a = Math.round((dot(w, P.e1) / cg + P.half) / P.step), b = Math.round((dot(w, P.e2) / cg + P.half) / P.step);
    for (const [da, db] of [[0, 0], [1, 0], [-1, 0], [0, 1], [0, -1]]) {
      const aa = a + da, bb = b + db;
      if (aa >= 0 && bb >= 0 && aa < P.size && bb < P.size) mask[aa + P.size * bb] = 1;
    }
  }
  // engagement: the native rim moved medially on the head by the gain in glenoid track (see humCellShifted)
  const hs = s.humerus.hs;
  let sign = 1;
  if (hs && hs.hsiRow) {
    const H = kin.hum; let sx = 0, sy = 0;
    for (let q = 0; q < kin.hsMask.length; q++) if (kin.hsMask[q] === 1) { const om = ((q % H.nw) * H.omegaStep - 180) * Math.PI / 180; sx += Math.cos(om); sy += Math.sin(om); }
    const mean = (Math.atan2(sy, sx) * 180) / Math.PI;
    sign = Math.sin(((mean - hs.hsiRow.footprint) * Math.PI) / 180) >= 0 ? 1 : -1;
  }
  const mm = Math.max(0, rec.GT - s.track.GT);
  return { ...kin, antRimDrawn: antRim, patch: { ...P, mask }, omegaShift: { mm, sign } };
}

/**
 * Engagement over the range of motion: elevation 0-120 deg (glenohumeral share), ER 0-120 deg, horizontal extension
 * 0 and 30 deg. Returns { elev, er, eta, cells: Uint8 (0 clear, 1 rim at the lesion edge, 2 engaged), first90 (first
 * engaging ER at 90 deg elevation, or null), engagedInRange (any engagement up to the end of the track) }.
 */
export function romMap(kin, hs, { ghShare = 2 / 3 } = {}) {
  const elev = [], er = [], eta = [0, 30];
  for (let e = 0; e <= 120; e += 10) elev.push(e);
  for (let g = 0; g <= 120; g += 5) er.push(g);
  const cells = new Uint8Array(eta.length * elev.length * er.length);
  let first90 = null, engagedInRange = false, q = 0;
  for (const h of eta) for (const e of elev) for (const g of er) {
    let v = 0;
    if (hs) {
      const c = contactAt(kin, poseMatrix(kin, e * ghShare, g, h));
      v = isEngaged(c, hs) ? 2 : c.engagedLen > 0.5 ? 1 : 0;
      if (v === 2 && h === 0 && e === 90 && first90 === null) first90 = g;
      if (v === 2 && h === 0 && e === 90 && g <= kin.erMax + 0.5) engagedInRange = true;
    }
    cells[q++] = v;
  }
  return { elev, er, eta, cells, first90, engagedInRange, erMax: kin.erMax };
}

/** Whole simulation for the current options. */
export function simulateLatarjet(s, o = {}) {
  const plan = placeGraft(s, o);
  const rec = reconstructedGlenoid(s, plan);
  const kinPost = kinematicsAfter(s, plan, rec);
  const hs = s.humerus.hs;
  const pre = { GT: s.track.GT, ...trackStatus(s.track.GT, hs), width: s.glenoid.widthAtCentre, lossPct: s.glenoid.boneLossWidthPct, rom: romMap(s.kin, hs, o) };
  const post = { ...trackStatus(rec.GT, hs), GT: rec.GT, width: rec.width, lossPct: rec.lossPct, restoredPct: rec.restoredPct, rom: romMap(kinPost, hs, o) };
  return { plan, rec, kinPost, pre, post };
}
