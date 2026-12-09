// Glenohumeral kinematics and glenoid-humeral contact for the tracking animation (used in the worker for key frames
// and in the page for live playback). Model: the humerus turns about the head centre (concentric joint, no
// translation); the scapula stays as scanned.
//
// Pose (alpha, gamma, eta):
//   alpha  glenohumeral abduction in the plane of the glenoid (deg); arm elevation ~ 1.5 x alpha (2:1 rhythm)
//   gamma  external rotation about the humeral shaft (deg; 0 = forearm pointing forwards)
//   eta    horizontal extension (deg; arm taken backwards about the trunk's vertical axis)
import { sub, add, mul, dot, cross, unit, perpTo, rotAxis, mmul, mvec, transpose, frameToFrame, DEG, RAD } from './vec.js';

/** Build the serialisable kinematic model from the analysis. */
export function buildKinematicModel(gl, hu, { side, retroversionDeg = 25 }) {
  const sigma = side === 'L' ? -1 : 1;
  const C = hu.head.center;
  const n = gl.n, sup = gl.sup;
  const s0 = mul(sup, -1);
  const f0 = unit(perpTo([0, -1, 0], s0));
  const s = hu.s;
  const hPerp = unit(perpTo(hu.h, s));
  const m = mvec(rotAxis(s, sigma * retroversionDeg * RAD), hPerp);
  const f = mul(cross(s, m), sigma);
  const R0 = frameToFrame([s, f, cross(s, f)], [s0, f0, cross(s0, f0)]);
  const aAbd = unit(cross(s0, n));
  return {
    sigma, C, R: hu.head.radius, n, sup, ant: gl.ant, s0, f0, aAbd, R0: R0, retroversionDeg,
    hum: { s: hu.s, up: hu.up, b1: hu.b1, b2: hu.b2, nb: hu.grid.nb, nw: hu.grid.nw, betaStep: hu.grid.betaStep, omegaStep: hu.grid.omegaStep },
    dev: hu.grid.dev, hsMask: hu.grid.hsMask,
    patch: gl.patch,
    antRim: gl.antRim,
    erMax: 90,
  };
}

/** Rotation applied to humeral vectors (p - C, CT frame) for a pose, scapula fixed. */
export function poseMatrix(K, alpha, gamma, eta = 0) {
  const Rabd = rotAxis(K.aAbd, alpha * RAD);
  const sAbd = mvec(Rabd, K.s0);
  const Rer = rotAxis(sAbd, K.sigma * gamma * RAD);
  const Rh = rotAxis([0, 0, 1], -K.sigma * eta * RAD);
  return mmul(Rh, mmul(Rer, mmul(Rabd, K.R0)));
}

/** Pose of the CT itself (identity) expressed as the nearest (alpha, gamma) — for the "as scanned" key frame. */
export function scannedPose() { return { alpha: null, gamma: null, eta: null, identity: true }; }

/** Is world direction w (from C, scapula frame) inside the glenoid patch? */
export function inPatch(P, w) {
  const c = dot(w, P.g);
  if (c <= 0.2) return false;
  const a = Math.round((dot(w, P.e1) / c + P.half) / P.step), b = Math.round((dot(w, P.e2) / c + P.half) / P.step);
  if (a < 0 || b < 0 || a >= P.size || b >= P.size) return false;
  return P.mask[a + P.size * b] === 1;
}

/** Humeral (beta, omega) grid index of a humeral-frame unit vector u (CT frame). */
export function humCell(K, u) {
  const H = K.hum;
  const beta = Math.acos(Math.max(-1, Math.min(1, dot(u, H.up)))) * DEG;
  const omega = Math.atan2(dot(u, H.b2), dot(u, H.b1)) * DEG;
  const bi = Math.round(beta / H.betaStep);
  if (bi < 0 || bi >= H.nb) return -1;
  const wi = ((Math.round((omega + 180) / H.omegaStep) % H.nw) + H.nw) % H.nw;
  return bi * H.nw + wi;
}

/**
 * Humeral cell of u after moving it by mm millimetres around the shaft axis, towards medial (sign: +1 when medial is
 * increasing omega). Used to model a wider glenoid (bone block): its anterior rim lies that much further medial on
 * the head at every pose, which is the same as the glenoid track growing by mm.
 */
export function humCellShifted(K, u, { mm, sign }) {
  const H = K.hum;
  const beta = Math.acos(Math.max(-1, Math.min(1, dot(u, H.up)))) * DEG;
  let omega = Math.atan2(dot(u, H.b2), dot(u, H.b1)) * DEG;
  const sb = Math.sin(beta * RAD);
  if (sb > 0.05) omega += (sign * mm * DEG) / (K.R * sb); // the rim now sits that far further medial on the head
  const bi = Math.round(beta / H.betaStep);
  if (bi < 0 || bi >= H.nb) return -1;
  const wi = ((Math.round((omega + 180) / H.omegaStep) % H.nw) + H.nw) % H.nw;
  return bi * H.nw + wi;
}

/**
 * Contact state at a pose: length of anterior glenoid rim lying over the Hill-Sachs lesion, how deep the lesion is
 * under it, and the share of the lesion covered by the glenoid.
 */
export function contactAt(K, M) {
  const Mt = transpose(M);
  let engagedLen = 0, maxDepth = 0, prevIn = false, prev = null;
  const rim = K.antRim;
  for (let k = 0; k < rim.length; k++) {
    const w = rim[k];
    const u = mvec(Mt, w);
    const q = K.omegaShift ? humCellShifted(K, u, K.omegaShift) : humCell(K, u);
    const inside = q >= 0 && K.hsMask[q] === 1;
    if (inside) {
      const d = -K.dev[q];
      if (d > maxDepth) maxDepth = d;
      if (prevIn && prev) engagedLen += K.R * Math.acos(Math.max(-1, Math.min(1, dot(prev, w))));
    }
    prevIn = inside; prev = w;
  }
  return { engagedLen, maxDepth };
}

/** Share of Hill-Sachs cells covered by the glenoid patch at pose M. */
export function hsCoverage(K, M, hsDirs) {
  if (!hsDirs || !hsDirs.length) return 0;
  let c = 0;
  for (const u of hsDirs) if (inPatch(K.patch, mvec(M, u))) c++;
  return c / hsDirs.length;
}

/** Unit directions (humeral CT frame) of the Hill-Sachs cells. */
export function hsDirections(K) {
  const H = K.hum, out = [];
  for (let bi = 0; bi < H.nb; bi++) for (let wi = 0; wi < H.nw; wi++) {
    if (K.hsMask[bi * H.nw + wi] !== 1) continue;
    const beta = bi * H.betaStep * RAD, omega = (wi * H.omegaStep - 180) * RAD;
    out.push(unit(add(mul(H.up, Math.cos(beta)), add(mul(H.b1, Math.sin(beta) * Math.cos(omega)), mul(H.b2, Math.sin(beta) * Math.sin(omega))))));
  }
  return out;
}

/** Engagement criterion: enough anterior rim over a lesion deep enough to catch it. */
export function isEngaged(c, hs) {
  if (!hs) return false;
  const need = Math.max(4, 0.3 * (hs.lengthMm || 10));
  return c.engagedLen >= need && c.maxDepth >= 1.5;
}

/**
 * Sweep ER at a given abduction: first ER at which the anterior rim engages the lesion, and the ER at which the
 * anterior rim reaches the published glenoid-track margin (the "end of the track").
 */
export function sweepER(K, hs, { alpha = 60, eta = 0, from = 0, to = 150, step = 2 } = {}) {
  const out = [];
  let onset = null, maxLen = 0, maxAt = null;
  for (let g = from; g <= to; g += step) {
    const c = contactAt(K, poseMatrix(K, alpha, g, eta));
    out.push({ gamma: g, ...c });
    if (isEngaged(c, hs) && onset === null) onset = g;
    if (c.engagedLen > maxLen) { maxLen = c.engagedLen; maxAt = g; }
  }
  return { samples: out, onset, maxAt, maxLen };
}

/**
 * Calibrate the maximal ER (end of the glenoid track) so that, at 60 degrees glenohumeral abduction, the anterior
 * glenoid rim sits a distance GT medial to the rotator-cuff footprint at the level of the lesion (Yamamoto 2007,
 * Di Giacomo 2014). Returns ER in degrees, or null if it cannot be determined.
 */
export function calibrateErMax(K, hsRow, GT, { alpha = 60 } = {}) {
  if (!hsRow || !Number.isFinite(GT)) return null;
  const H = K.hum, R = K.R;
  const sb = Math.sin(hsRow.beta * RAD);
  const target = hsRow.footprint + (GT / (R * sb)) * DEG; // omega of the track's medial margin at this beta
  // anterior rim omega at the lesion's beta, as a function of ER
  const rimOmega = (gamma) => {
    const Mt = transpose(poseMatrix(K, alpha, gamma, 0));
    let best = null, bd = Infinity;
    for (const w of K.antRim) {
      const u = mvec(Mt, w);
      const beta = Math.acos(Math.max(-1, Math.min(1, dot(u, H.up)))) * DEG;
      const d = Math.abs(beta - hsRow.beta);
      if (d < bd) { bd = d; best = Math.atan2(dot(u, H.b2), dot(u, H.b1)) * DEG; }
    }
    return bd < 4 ? best : null;
  };
  // every crossing of the target; the physiological one is nearest 90 degrees of ER
  let prev = null, prevG = null, best = null;
  for (let g = -40; g <= 170; g += 2) {
    let w = rimOmega(g);
    if (w === null) { prev = null; continue; }
    while (w - target > 180) w -= 360; while (w - target < -180) w += 360;
    if (prev !== null && (prev - target) * (w - target) <= 0) {
      const t = (target - prev) / (w - prev || 1e-9);
      const gx = prevG + t * (g - prevG);
      if (best === null || Math.abs(gx - 90) < Math.abs(best - 90)) best = gx;
    }
    prev = w; prevG = g;
  }
  return best;
}
