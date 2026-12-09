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
 * Screw corridors for the graft screws: for rays parallel to the glenoid face (direction -ant, as recommended to
 * spare the suprascapular nerve), over the anteroinferior glenoid, the en-face x where the ray first meets the
 * scapula from the front (xa) and where it leaves the posterior cortex (xp). Grid: y = y0 + j, z = z0 + k (1 mm,
 * en-face frame of gl.origin). Plain arrays (sent to the page).
 */
export function screwCorridors(seg, labels, gl) {
  if (!gl.circle) return null;
  const g = seg.grid, [cx, cy] = gl.circle.c, r = gl.circle.r;
  const y0 = Math.round(cy - 30), ny = 50, z0 = Math.round(gl.zMean - 16), nz = 16;
  const xa = new Array(ny * nz).fill(null), xp = new Array(ny * nz).fill(null);
  const saved = g.labels; g.labels = labels;
  for (let j = 0; j < ny; j++) for (let k = 0; k < nz; k++) {
    const y = y0 + j, z = z0 + k;
    let a = null, last = null;
    for (let x = cx + r + 8; x > cx - r - 40; x -= 0.5) {
      const p = add(add(add(gl.origin, mul(gl.ant, x)), mul(gl.sup, y)), mul(gl.n, z));
      const q = g.toIdx(p);
      if (g.label(q[0], q[1], q[2]) === SCAPULA) { if (a === null) a = x; last = x; }
      else if (last !== null && last - x > 3) break; // past the posterior cortex (gaps < 3 mm are cancellous holes)
    }
    xa[j * nz + k] = a; xp[j * nz + k] = last;
  }
  g.labels = saved;
  return { y0, z0, ny, nz, xa, xp };
}

/** Screws: two 4.0 mm cannulated screws, ~10 mm apart. */
export const SCREW = { diameterMm: 4, headMm: 7, spacingMm: 10, beyondCortexMm: 1, longWarnMm: 40 };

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

/**
 * Place the graft. s: shoulder result (glenoid, latarjet, meshes.graft), o: { orient: 'classic'|'congruent',
 * clock (3-6, right-shoulder clock), medialMm (graft surface below the glenoid surface), remodel (bool) }.
 * Returns { R (3x3 row-major, graft rotation in world), T (translation: world = R (p - c0) + T), c0, footprint:
 * [{y, x0, x1}], zTop, xPlane, yc, dims, generic }.
 */
export function placeGraft(s, o = {}) {
  const orient = o.orient || 'classic', clock = o.clock ?? LATARJET_DEFAULTS.centreClock, medialMm = o.medialMm ?? 0;
  const gl = s.glenoid, lt = s.latarjet || {};
  const generic = !lt.ok || !s.meshes.graft || !s.meshes.graft.positions.length;
  // source frame (world): e1 tip -> base, e2 width, e3 inferior-surface normal
  const e1 = generic ? [1, 0, 0] : lt.axis, e3 = generic ? [0, 0, 1] : lt.e3, e2 = generic ? [0, 1, 0] : lt.e2;
  const c0 = generic ? [0, 0, 0] : lt.centroid;
  // target frame: base superior (tip inferior, the conjoint tendon hanging down)
  const T1 = gl.sup;
  const T3 = orient === 'congruent' ? gl.n : mul(gl.ant, -1); // inferior surface: articular (CA) or on the neck (classic)
  const T2 = cross(T3, T1);
  // R = T * S^T  (S2 = e3 x e1 = e2 by construction)
  const R = [0, 1, 2].map((r) => [0, 1, 2].map((c) => T1[r] * e1[c] + T2[r] * e2[c] + T3[r] * e3[c])).flat();
  const rot = (p) => [R[0] * p[0] + R[1] * p[1] + R[2] * p[2], R[3] * p[0] + R[4] * p[1] + R[5] * p[2], R[6] * p[0] + R[7] * p[1] + R[8] * p[2]];
  // graft vertices in the en-face frame (relative, before translation)
  const pos = generic ? boxSamples(GENERIC_GRAFT) : s.meshes.graft.positions;
  const V = [];
  for (let i = 0; i < pos.length; i += 3) {
    const w = rot([pos[i] - c0[0], pos[i + 1] - c0[1], pos[i + 2] - c0[2]]);
    V.push([dot(w, gl.ant), dot(w, gl.sup), dot(w, gl.n)]);
  }
  // robust extents (2nd-98th percentile of the surface vertices: no single stray vertex sets the size)
  const pct = (k, lo) => { const t = V.map((p) => p[k]).sort((a, b) => a - b); return t[Math.round((lo ? 0.02 : 0.98) * (t.length - 1))]; };
  const x0 = pct(0, true), x1 = pct(0, false), y0 = pct(1, true), y1 = pct(1, false), z0 = pct(2, true), z1 = pct(2, false);
  // target: centred on the clock position along the anterior rim, against the (decorticated) anterior neck, its
  // articular surface flush with the rim
  const [cx, cy] = gl.circle.c, r = gl.circle.r;
  const th = (-(clock - 3) * 30 * Math.PI) / 180;
  const yc = cy + r * Math.sin(th);
  const half = (y1 - y0) / 2;
  const xs = [], zs = [];
  for (let y = yc - half; y <= yc + half; y += 1) { const c = polyCrossingsX(gl.outline, y); if (c.length) xs.push(c[c.length - 1]); }
  const rimX = gl.rimXYZ;
  for (let b = 0; b < rimX.length; b++) { const [x, y, z] = rimX[b]; if (x > cx && y > yc - half && y < yc + half) zs.push(z); }
  const med = (a, d) => { if (!a.length) return d; const t = a.slice().sort((p, q) => p - q); return t[t.length >> 1]; };
  const xPlane = med(xs, cx + r * Math.cos(th));
  const zTop = med(zs, gl.zMean) - medialMm;
  // the undersurface is decorticated and sits ~1 mm into the decorticated neck
  const shift = [xPlane - 1 - x0, yc - (y0 + y1) / 2, zTop - z1];
  // footprint near the articular level: graft extent in x per 1 mm of height
  const bins = new Map();
  for (const [x, y, z] of V) {
    if (z < z1 - 3 || x > x1 + 0.5) continue;
    const yy = Math.round(y + shift[1]), xx = x + shift[0];
    const b = bins.get(yy); if (!b || xx > b) bins.set(yy, xx);
  }
  let xCap = Infinity;
  if (o.remodel) {
    // remodelling: the overhang beyond the native glenoid is resorbed; at ~2 years the glenoid diameter was 114% of
    // native (122.8% at 6 weeks; Plath 2018)
    const c = polyCrossingsX(gl.outline, cy), xp = c.length ? c[0] : cx - r;
    xCap = xp + 1.139 * gl.D;
  }
  const footprint = [...bins.entries()].sort((a, b) => a[0] - b[0]).map(([y, x]) => ({ y, x0: xPlane - 1, x1: Math.min(xCap, x) }));
  const at = (x, y, z) => add(add(add(gl.origin, mul(gl.ant, x)), mul(gl.sup, y)), mul(gl.n, z));
  // screws: parallel to the glenoid face, through the middle of the graft's depth, the inferior one ~5.5 mm from
  // the tip end and the superior one ~10 mm above it; length from the graft's anterior surface to 1 mm through the
  // posterior glenoid cortex (bicortical), measured on the patient's scapula
  const ys0 = y0 + shift[1], ys1 = y1 + shift[1];
  const zScr = Math.max(zTop - 9, Math.min(zTop - 5, (z0 + z1) / 2 + shift[2]));
  const yA = ys0 + 5.5, yB = Math.min(yA + SCREW.spacingMm, ys1 - 5);
  const cor = lt.corridors;
  const screws = [yA, yB].map((ys, i) => {
    let xh = -Infinity;
    for (const [x, y, z] of V) if (Math.abs(y + shift[1] - ys) < 1.5 && Math.abs(z + shift[2] - zScr) < 2.5 && x + shift[0] > xh) xh = x + shift[0];
    if (!Number.isFinite(xh)) xh = x1 + shift[0];
    let xp = null;
    if (cor) {
      const j = Math.round(ys - cor.y0), k = Math.round(zScr - cor.z0);
      if (j >= 0 && j < cor.ny && k >= 0 && k < cor.nz) xp = cor.xp[j * cor.nz + k];
      if (xp !== null && xp > xPlane - 4) xp = null; // the ray never crossed the glenoid neck
    }
    const lengthMm = xp === null ? null : xh - xp + SCREW.beyondCortexMm;
    return {
      name: i === 0 ? 'inferior' : 'superior', y: ys, z: zScr, head: at(xh, ys, zScr),
      tip: at(xp === null ? xh - 34 : xp - SCREW.beyondCortexMm, ys, zScr), lengthMm,
      orderMm: lengthMm === null ? null : Math.round(lengthMm / 2) * 2,
      depthMm: zTop + medialMm - zScr, // below the articular surface
    };
  });
  // world translation: the graft centroid c0 goes to the shifted centroid position
  const T = at(shift[0], shift[1], shift[2]);
  const Tw = sub(T, gl.origin); // en-face shift expressed as a world offset from the origin
  return {
    R, c0, T: add(gl.origin, Tw), footprint, zTop, xPlane, yc, generic, orient, clock, medialMm, remodel: !!o.remodel, screws,
    protrusionMm: x1 - x0 - 1, heightMm: y1 - y0, depthMm: z1 - z0,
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
    if (ux > 0) for (let r = r0 + 0.25; r < r0 + 30; r += 0.25) if (inGraft(r * ux, r * uy)) rr = r;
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
