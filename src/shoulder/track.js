// Glenoid track, on/off-track status, engagement simulation and key frames from the glenoid measurements, the
// Hill-Sachs lesion and the kinematic model. Shared by the worker (automatic analysis) and the page (when the surgeon
// adjusts the best-fit circle, everything downstream is recomputed live).
import { K } from './constants.js';
import { sweepER, calibrateErMax, poseMatrix, contactAt, hsDirections, hsCoverage, isEngaged } from './kinematics.js';
import { sub, unit, DEG } from './vec.js';

/** Directions (from the head centre) of the anterior glenoid rim: outline points anterior of the circle centre. */
export function anteriorRim(gl, C) {
  const out = [];
  if (!gl.circle || !gl.rim3) return out;
  const [cx, cy] = gl.circle.c;
  for (let b = 0; b < gl.outline.length; b++) {
    const [x, y] = gl.outline[b];
    const th = Math.atan2(y - cy, x - cx) * DEG;
    if (th > -85 && th < 75) out.push(unit(sub(gl.rim3[b], C)));
  }
  return out;
}

/** Track status from GT and the lesion (no simulation). */
export function trackStatus(GT, hs) {
  const HSI = hs ? hs.hsiMm : null;
  const t = { GT, HSI, status: !hs ? 'no-lesion' : HSI > GT ? 'off' : 'on', dto: hs && Number.isFinite(GT) ? GT - HSI : null };
  if (t.status === 'on' && t.dto < K.periTrackMm) t.peri = true;
  return t;
}

/**
 * gl: glenoid measurements ({D, defectWidth, circle, outline, rim3}); hs: Hill-Sachs or null; kin: kinematic model
 * (modified in place: antRim, erMax, erCalibrated). Returns { track, sim, keyFrames }.
 */
export function computeTrack(gl, hs, kin) {
  const D = gl.D, d = gl.defectWidth;
  const GT = Number.isFinite(D) ? K.trackFactor * D - d : null;
  const track = { ...trackStatus(GT, hs), D, d };
  kin.antRim = anteriorRim(gl, kin.C);
  const erMax = hs ? calibrateErMax(kin, hs.hsiRow, GT) : null;
  kin.erMax = Number.isFinite(erMax) ? Math.max(30, Math.min(150, erMax)) : 90;
  kin.erCalibrated = Number.isFinite(erMax);
  const sweep = hs ? sweepER(kin, hs, { alpha: 60 }) : null;
  const hsDirs = hs ? hsDirections(kin) : [];
  const keyFrames = [
    { id: 'side', label: 'Arm by the side', alpha: 0, gamma: 0, eta: 0 },
    { id: 'abd', label: '90° abduction', alpha: 60, gamma: 0, eta: 0 },
  ];
  if (sweep && sweep.onset !== null) keyFrames.push({ id: 'onset', label: `Engagement begins (ER ${Math.round(sweep.onset)}°)`, alpha: 60, gamma: sweep.onset, eta: 0, engaged: true });
  keyFrames.push({ id: 'end', label: `End of track (ER ${Math.round(kin.erMax)}°)`, alpha: 60, gamma: kin.erMax, eta: 0 });
  keyFrames.push({ id: 'ext', label: '+ 30° horizontal extension', alpha: 60, gamma: kin.erMax, eta: 30 });
  for (const kf of keyFrames) {
    const M = poseMatrix(kin, kf.alpha, kf.gamma, kf.eta);
    const c = contactAt(kin, M);
    kf.engagedLen = c.engagedLen; kf.maxDepth = c.maxDepth; kf.engaged = isEngaged(c, hs);
    kf.hsCovered = hsCoverage(kin, M, hsDirs);
  }
  const sim = {
    engagesWithinTrack: sweep ? sweep.onset !== null && sweep.onset <= kin.erMax + 0.5 : false,
    onset: sweep ? sweep.onset : null, maxAt: sweep ? sweep.maxAt : null, maxLen: sweep ? sweep.maxLen : 0,
    erMax: kin.erMax, erCalibrated: kin.erCalibrated,
  };
  return { track, sim, keyFrames };
}
