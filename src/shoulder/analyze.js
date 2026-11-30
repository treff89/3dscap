// Orchestration: volume -> shoulders -> segmentation -> glenoid + humerus -> track -> meshes + kinematic model.
import { findHeads, segmentShoulder, solidLabels, labelMesh, HUMERUS, SCAPULA } from './segment.js';
import { analyzeGlenoid, compareGlenoids } from './glenoid.js';
import { analyzeHumerus } from './humerus.js';
import { buildKinematicModel, sweepER, calibrateErMax, poseMatrix, contactAt, hsDirections, hsCoverage, isEngaged } from './kinematics.js';
import { K } from './constants.js';
import { sub, dot, dist, unit, len } from './vec.js';

/** Which side is a head on? Uses the body midline (mean x of tissue) when available, else the glenoid position. */
function bodyMidlineX(volume) {
  const [nx, ny, nz] = volume.dims, d = volume.data;
  let sx = 0, n = 0;
  const st = Math.max(1, Math.floor(nz / 24));
  for (let k = 0; k < nz; k += st) for (let j = 0; j < ny; j += 4) for (let i = 0; i < nx; i += 4) {
    if (d[i + nx * (j + ny * k)] > -300) {
      const o = volume.origin, a = volume.stepX, b = volume.stepY, c = volume.stepZ;
      sx += o[0] + i * a[0] + j * b[0] + k * c[0]; n++;
    }
  }
  return n ? sx / n : null;
}

/**
 * Analyse every shoulder in a volume. opts: { maxShoulders=2, voxel, onProgress(fraction,label), meshStride }
 * Returns { shoulders: [result...], warnings }
 */
export function analyzeVolume(volume, opts = {}) {
  const prog = opts.onProgress || (() => {});
  const warnings = [];
  prog(0.02, 'Looking for the humeral head');
  const mid = bodyMidlineX(volume);
  // the midline is only meaningful when the scan is wide enough to contain the trunk
  const fovX = volume.dims[0] * Math.hypot(...volume.stepX);
  const heads = findHeads(volume, { max: opts.maxShoulders ?? 2, midX: fovX > 300 ? mid : null });
  if (!heads.length) throw new Error('No humeral head was found in this scan. Is it a shoulder CT that includes the glenohumeral joint?');
  const results = [];
  heads.forEach((h, idx) => {
    const span = 1 / heads.length, base = idx * span;
    const p = (f, l) => prog(base + f * span, (heads.length > 1 ? `Shoulder ${idx + 1}: ` : '') + l);
    try {
      results.push(analyzeShoulder(volume, h, { ...opts, midX: heads.length > 1 ? (heads[0].center[0] + heads[1].center[0]) / 2 : mid, onProgress: p }));
    } catch (e) {
      warnings.push(`A possible shoulder could not be analysed: ${e.message}`);
    }
  });
  if (!results.length) throw new Error(warnings[0] || 'The shoulder could not be analysed.');
  return { shoulders: results, warnings };
}

export function analyzeShoulder(volume, head, opts = {}) {
  const prog = opts.onProgress || (() => {});
  const warnings = [];
  // side: a right shoulder lies at -x (patient right) of the midline
  let medialSign = 0;
  if (Number.isFinite(opts.midX) && Math.abs(head.center[0] - opts.midX) > 40) medialSign = head.center[0] < opts.midX ? 1 : -1;
  prog(0.05, 'Segmenting humerus and scapula');
  const seg = segmentShoulder(volume, head, { medialSign, voxel: opts.voxel, maxVoxels: opts.maxVoxels, onProgress: (f, l) => prog(0.05 + 0.25 * f, l) });
  if (seg.fused) warnings.push('Humerus and scapula touch somewhere at the bone threshold; they were separated along the darkest line between them — check the en-face view.');
  prog(0.32, 'Tracing the glenoid surface');
  const gl = analyzeGlenoid(seg, head);
  // plausibility of the traced glenoid (adult glenoids: height ~28-48 mm, width ~20-35 mm, width/height ~0.6-0.8)
  {
    const H = gl.height, W = gl.width;
    if (!(H >= 24 && H <= 54 && W >= 15 && W <= 42 && W / H >= 0.45)) {
      gl.implausible = true;
      warnings.unshift(`The traced glenoid does not look like a whole glenoid (height ${Number.isFinite(H) ? H.toFixed(0) : '?'} mm, width ${Number.isFinite(W) ? W.toFixed(0) : '?'} mm). The scapula was probably not separated correctly (very thin osteoporotic bone, a fracture, a low-dose or thick-slice scan). Do not use these numbers without checking the en-face view.`);
    }
  }
  // side from anatomy: the glenoid lies medial to the head
  const side = medialSign ? (medialSign > 0 ? 'R' : 'L') : (gl.origin[0] > head.center[0] ? 'R' : 'L');
  prog(0.45, 'Measuring the humeral head');
  // the head surface is read from the solid (gap-closed, marrow-filled) bones: thin osteoporotic cortex has gaps
  // through which rays would otherwise fall into the marrow and fake a deep lesion
  const solid = solidLabels(seg);
  const rawLabels = seg.grid.labels;
  seg.grid.labels = solid;
  let hu;
  try { hu = analyzeHumerus(seg, head); } finally { seg.grid.labels = rawLabels; }
  if (!hu.shaft.reliable) warnings.push('Little of the humeral shaft is in the scan: the shaft axis (and so the Hill-Sachs interval direction and the arm movements) is approximate.');
  const g = gl;
  const D = g.D, d = g.defectWidth;
  const hs = hu.hs;
  const GT = Number.isFinite(D) ? K.trackFactor * D - d : null;
  const HSI = hs ? hs.hsiMm : null;
  const track = {
    GT, HSI, D, d,
    status: !hs ? 'no-lesion' : HSI > GT ? 'off' : 'on',
    dto: hs && Number.isFinite(GT) ? GT - HSI : null,
  };
  if (track.status === 'on' && track.dto < K.periTrackMm) track.peri = true;
  prog(0.6, 'Building the arm-movement model');
  const kin = buildKinematicModel(gl, hu, { side, retroversionDeg: opts.retroversionDeg ?? K.retroversionDeg });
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
  // meshes
  prog(0.7, 'Building surface models');
  const stride = opts.meshStride || (seg.grid.voxel < 0.55 ? 2 : 1);
  const meshes = {
    humerus: labelMesh(seg.grid, solid, HUMERUS, { stride }),
    scapula: labelMesh(seg.grid, solid, SCAPULA, { stride }),
  };
  // bony Bankart candidates: fragments near the anterior-inferior glenoid rim
  const fragments = [];
  for (const f of seg.fragments) {
    const v = sub(f.center, gl.origin);
    const x = dot(v, gl.ant), y = dot(v, gl.sup), z = dot(v, gl.n);
    if (Math.hypot(x, y) < 35 && x > 0 && z > -15 && z < 12) fragments.push({ volumeMm3: f.volumeMm3, x, y, z, center: f.center });
  }
  if (fragments.length) {
    const lab = seg.grid.ccLabels;
    const fm = new Uint8Array(lab.length);
    const want = new Set(seg.fragments.filter((f) => fragments.some((q) => q.center === f.center)).map((f) => f.label));
    for (let i = 0; i < lab.length; i++) if (want.has(lab[i])) fm[i] = 3;
    meshes.fragments = labelMesh(seg.grid, fm, 3, { stride: 1, smoothIters: 4 });
  }
  prog(0.95, 'Done');
  const { at3, ...glOut } = gl;
  return {
    side, head: hu.head, voxel: seg.grid.voxel, threshold: seg.thr, fused: seg.fused,
    glenoid: glOut,
    humerus: { ...hu, grid: { nb: hu.grid.nb, nw: hu.grid.nw, betaStep: hu.grid.betaStep, omegaStep: hu.grid.omegaStep } },
    track, sim, keyFrames, kin, fragments, meshes, warnings,
  };
}

/** Pair a two-shoulder (or two-scan) analysis: injured = larger bone loss / lesion, unless told. */
export function pairShoulders(a, b, injured = null) {
  let inj = a, con = b;
  if (injured === 'b') { inj = b; con = a; } else if (injured !== 'a') {
    const score = (r) => (r.glenoid.boneLossWidthPct || 0) + (r.humerus.hs ? 5 + r.humerus.hs.depthMm : 0);
    if (score(b) > score(a)) { inj = b; con = a; }
  }
  const cmp = compareGlenoids(inj.glenoid, con.glenoid);
  if (cmp) {
    // the "true" glenoid track uses the contralateral intact diameter
    const D = cmp.contralateralD;
    const dTrue = Math.max(0, D - inj.glenoid.widthAtCentre);
    cmp.trueGT = K.trackFactor * D - dTrue;
    cmp.trueDefectWidth = dTrue;
  }
  return { injured: inj, contralateral: con, comparison: cmp };
}
