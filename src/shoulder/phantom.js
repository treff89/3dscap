// Synthetic shoulder CT with KNOWN anterior glenoid bone loss and Hill-Sachs lesion.
// Used by the test suite (ground truth) and by the "synthetic example" button. It is a geometric caricature —
// humeral head, anatomical neck, greater tuberosity, shaft; pear-shaped concave glenoid on a neck and blade,
// acromion and coracoid — not a scan of anyone.
//
// buildPhantom(opts) -> { volume (loader format), truth }
import { add, sub, mul, dot, cross, unit, perpTo, rotAxis, mvec, RAD, mulberry32, gauss } from './vec.js';
import { measureWithAxis } from './glenoid.js';

const clamp = (v, a, b) => (v < a ? a : v > b ? b : v);

// signed-distance primitives (negative inside)
const sdSphere = (p, c, r) => Math.hypot(p[0] - c[0], p[1] - c[1], p[2] - c[2]) - r;
function sdCapsuleCone(p, a, b, ra, rb) {
  // rounded cone between a (radius ra) and b (radius rb); approximate (exact enough for small slope)
  const ba = sub(b, a), pa = sub(p, a);
  const L2 = dot(ba, ba);
  const h = clamp(dot(pa, ba) / L2, 0, 1);
  const q = sub(pa, mul(ba, h));
  return Math.hypot(q[0], q[1], q[2]) - (ra + (rb - ra) * h);
}
function sdEllipsoid(p, c, ax, radii) {
  // ax: three unit axes; radii: three radii. Approximate SDF (scaled).
  const d = sub(p, c);
  const x = dot(d, ax[0]) / radii[0], y = dot(d, ax[1]) / radii[1], z = dot(d, ax[2]) / radii[2];
  const k = Math.hypot(x, y, z);
  return (k - 1) * Math.min(radii[0], radii[1], radii[2]);
}
function sdBoxLocal(x, y, z, hx, hy, hz) {
  const qx = Math.abs(x) - hx, qy = Math.abs(y) - hy, qz = Math.abs(z) - hz;
  const o = Math.hypot(Math.max(qx, 0), Math.max(qy, 0), Math.max(qz, 0));
  return o + Math.min(Math.max(qx, qy, qz), 0);
}
const smin = (a, b, k) => { const h = clamp(0.5 + (0.5 * (b - a)) / k, 0, 1); return b + (a - b) * h - k * h * (1 - h); };

export const PHANTOM_DEFAULTS = {
  side: 'R', // 'R' | 'L'
  center: null, // head centre (world); default chosen from side
  headR: 24,
  retroversionDeg: 25,
  // glenoid (en-face outline in mm: inferior circle + superior ellipse)
  circleR: 13, circleY: -5, supEllipse: [8.5, 12], supY: 7,
  glenoidCurvR: 32, jointGap: 3,
  glenoidAntevDeg: 25, glenoidInclDeg: 5,
  defectMm: 6, // anterior glenoid defect width measured at the best-fit circle centre level (0 = intact)
  defectTiltDeg: 12,
  // Hill-Sachs
  hs: { depth: 5, width: 14, length: 26 }, // null = intact
  voxel: 0.7,
  noise: 18,
  seed: 7,
  age: 23, sex: 'M',
};

/** Geometry of one shoulder (functions + frames), shared by the volume builder and the ground truth. */
export function shoulderModel(o) {
  const s = o.side === 'L' ? -1 : 1; // sigma: +1 right, -1 left
  const C = o.center || [-s * 120, 0, 0];
  const lat = [-s, 0, 0], med = [s, 0, 0], ant = [0, -1, 0], post = [0, 1, 0], up = [0, 0, 1];
  const sh = [0, 0, -1]; // distal shaft axis (arm by side)
  const rH = o.headR;
  // head axis: retroverted by psi (posterior of medial), 45 deg above the horizontal (neck-shaft 135)
  const hPerp = mvec(rotAxis(sh, -s * o.retroversionDeg * RAD), med);
  const h = unit(add(mul(hPerp, Math.SQRT1_2), mul(up, Math.SQRT1_2)));
  const capOff = 5;
  const latH = unit(perpTo(lat, sh));
  const shaftTop = add(add(C, mul(latH, 4)), mul(up, -1));
  const shaftMid = add(add(C, mul(latH, 7)), mul(sh, 45));
  const shaftEnd = add(add(C, mul(latH, 7)), mul(sh, 160));
  const gtC = add(add(add(C, mul(latH, 15)), mul(up, 8)), mul(post, 2));
  const gtAx = [latH, up, unit(cross(latH, up))];

  // glenoid frame
  let nG = add(mul(lat, Math.cos(o.glenoidAntevDeg * RAD)), mul(ant, Math.sin(o.glenoidAntevDeg * RAD)));
  nG = unit(add(nG, mul(up, Math.tan(o.glenoidInclDeg * RAD))));
  const supG = unit(perpTo(up, nG));
  let antG = unit(cross(nG, supG));
  if (dot(antG, ant) < 0) antG = mul(antG, -1);
  const faceDist = rH + o.jointGap;
  const G0 = sub(C, mul(nG, faceDist)); // glenoid face centre (deepest point)
  const Cg = add(G0, mul(nG, o.glenoidCurvR)); // centre of curvature of the glenoid face (lateral)

  // en-face outline signed distance (2D, negative inside), before the defect
  const cR = o.circleR, cY = o.circleY, [ea, eb] = o.supEllipse, eY = o.supY;
  const outline2 = (x, y) => {
    const dc = Math.hypot(x, y - cY) - cR;
    const k = Math.hypot(x / ea, (y - eY) / eb);
    const de = (k - 1) * Math.min(ea, eb);
    return smin(dc, de, 4);
  };
  const xCut = cR - o.defectMm;
  const tilt = Math.tan(o.defectTiltDeg * RAD);
  const cutLine = (y) => xCut + (y - cY) * tilt;
  const defect2 = (x, y) => (o.defectMm > 0 ? cutLine(y) - x : 1e9); // >0 = kept side (no defect: kept everywhere)
  const glenoid2 = (x, y) => Math.max(outline2(x, y), -defect2(x, y));

  // Hill-Sachs trough on the head (direction-based), arm-by-side frame
  const uHS = unit(add(add(mul(up, 0.55), mul(post, 0.7)), mul(latH, 0.45)));
  const LHS = unit(perpTo(add(mul(up, -0.75), mul(med, 0.25)), uHS));
  const BHS = unit(cross(uHS, LHS));
  const hsDepth = (u) => {
    if (!o.hs) return 0;
    const c = dot(u, uHS);
    if (c < 0.5) return 0;
    const a = Math.atan2(dot(u, LHS), c) * rH, b = Math.atan2(dot(u, BHS), c) * rH; // arc mm from the centre
    const q = 1 - (a / (o.hs.length / 2)) ** 2 - (b / (o.hs.width / 2)) ** 2;
    return q > 0 ? o.hs.depth * Math.sqrt(q) : 0;
  };

  const humerusSdf = (p) => {
    const d = sub(p, C);
    const rr = Math.hypot(d[0], d[1], d[2]);
    let head = rr - rH;
    head = Math.max(head, capOff - dot(d, h) - 0.0); // cap
    let met = sdCapsuleCone(p, shaftTop, shaftMid, 21.5, 11.5);
    const shaft = sdCapsuleCone(p, shaftMid, shaftEnd, 11.5, 11);
    const gt = sdEllipsoid(p, gtC, gtAx, [10, 12, 11]);
    let v = smin(Math.min(head, met), gt, 3);
    v = Math.min(v, shaft);
    if (o.hs && rr > rH - o.hs.depth - 2 && rr > 1) {
      const u = [d[0] / rr, d[1] / rr, d[2] / rr];
      const dep = hsDepth(u);
      if (dep > 0) v = Math.max(v, rr - (rH - dep));
    }
    return v;
  };
  const humerusMarrow = (p) => sdCapsuleCone(p, shaftMid, shaftEnd, 7.5, 7.5) < 0 && dot(sub(p, shaftMid), sh) > 10;

  // scapula, in glenoid coordinates: x = antG, y = supG, t = depth medial from G0 (positive medial)
  const toG = (p) => { const d = sub(p, G0); return [dot(d, antG), dot(d, supG), -dot(d, nG)]; };
  const scapulaSdf = (p) => {
    const [x, y, t] = toG(p);
    // concave face: sphere of radius Rcurv centred at Cg; bone is outside that sphere (medial of the face)
    const face = o.glenoidCurvR - Math.hypot(p[0] - Cg[0], p[1] - Cg[1], p[2] - Cg[2]);
    // glenoid body: outline extruded medially, tapering into the neck
    const k = t < 4 ? 1 : t > 16 ? 0.72 : 1 - (0.28 * (t - 4)) / 12;
    let body = Math.max(glenoid2(x / k, (y - 2) / k + 2) * k, face);
    body = Math.max(body, t - 24, -t - 8);
    // neck to blade: thick lateral pillar (inferior) + blade plate in the scapular plane (normal ~ antG)
    const pillar = sdCapsuleCone([x, y, t], [0, -6, 14], [-4, -95, 70], 7, 4);
    const blade = sdBoxLocal(x + 2, y + 25, t - 70, 2.5, 55, 50);
    const neck = sdCapsuleCone([x, y, t], [0, 0, 12], [0, 2, 40], 11, 7);
    const spine = sdCapsuleCone([x, y, t], [-14, 24, 30], [-12, 40, 110], 5, 4);
    const acrom = sdEllipsoid([x, y, t], [-22, 46, -6], [[1, 0, 0], [0, 1, 0], [0, 0, 1]], [14, 5, 26]);
    const corac = sdCapsuleCone([x, y, t], [6, 20, 10], [30, 22, -12], 7, 5);
    let v = body;
    v = smin(v, neck, 2);
    v = smin(v, pillar, 3);
    v = smin(v, blade, 3);
    v = smin(v, spine, 3);
    v = smin(v, acrom, 4);
    v = smin(v, corac, 2);
    // keep the face clean: nothing of the neck/blade may protrude lateral of the face sphere near the glenoid
    if (Math.hypot(x, y) < 30 && t < 10) v = Math.max(v, face);
    return v;
  };

  return {
    s, C, rH, h, sh, lat, med, ant, up, nG, supG, antG, G0, Cg, outline2, glenoid2, uHS, LHS, BHS, hsDepth,
    humerusSdf, humerusMarrow, scapulaSdf, toG,
  };
}

function huOf(sd, cancellous) {
  // cortex 1.5 mm at ~1150 HU over cancellous bone; 0.35 mm ramp to soft tissue (partial volume)
  if (sd > 0.35) return null;
  if (sd > -0.35) { const t = (0.35 - sd) / 0.7; return 40 + t * (1150 - 40); }
  if (sd > -1.5) return 1150;
  if (sd > -2.2) { const t = (sd + 2.2) / 0.7; return cancellous + t * (1150 - cancellous); }
  return cancellous;
}

/** The en-face measurements applied to the exact (analytic) outline: what a perfect segmentation would give. */
export function outlineTruth(f2) {
  const outline = [];
  for (let b = 0; b < 720; b++) {
    const th = ((b + 0.5) / 720) * 2 * Math.PI - Math.PI;
    let r = 0;
    for (; r < 40; r += 0.02) if (f2(r * Math.cos(th), r * Math.sin(th)) > 0) break;
    outline.push([r * Math.cos(th), r * Math.sin(th)]);
  }
  const m = measureWithAxis(outline);
  return { D: m.D, defectWidth: m.defectWidth, boneLossWidthPct: m.boneLossWidthPct, boneLossAreaPct: m.boneLossAreaPct, height: m.height, width: m.width, widthAtCentre: m.widthAtCentre };
}

/** Build a phantom shoulder CT (one shoulder, or two with opts.bilateral = {defectMm:0, hs:null}). */
export function buildPhantom(opts = {}) {
  const o = { ...PHANTOM_DEFAULTS, ...opts, hs: opts.hs === undefined ? PHANTOM_DEFAULTS.hs : opts.hs };
  const models = [shoulderModel(o)];
  if (opts.bilateral) {
    const oc = { ...o, ...opts.bilateral, side: o.side === 'R' ? 'L' : 'R', center: null };
    oc.hs = opts.bilateral.hs === undefined ? null : opts.bilateral.hs;
    oc.center = [-models[0].C[0], models[0].C[1], models[0].C[2]];
    models.push(shoulderModel(oc));
  }
  const vx = o.voxel;
  // bounding box around each shoulder (head centre ± extents), union
  const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (const m of models) {
    const ext = [[-75, 75], [-80, 85], [-125, 70]];
    for (let a = 0; a < 3; a++) {
      const sgn = a === 0 ? m.s : 1;
      const e0 = a === 0 ? (sgn > 0 ? -55 : -130) : ext[a][0], e1 = a === 0 ? (sgn > 0 ? 130 : 55) : ext[a][1];
      lo[a] = Math.min(lo[a], m.C[a] + e0);
      hi[a] = Math.max(hi[a], m.C[a] + e1);
    }
  }
  const dims = [0, 1, 2].map((a) => Math.ceil((hi[a] - lo[a]) / vx) + 1);
  const [nx, ny, nz] = dims;
  const data = new Int16Array(nx * ny * nz);
  const rng = mulberry32(o.seed);
  // soft-tissue envelope + noise, voxel by voxel (cheap)
  const p = [0, 0, 0];
  for (let k = 0; k < nz; k++) {
    p[2] = lo[2] + k * vx;
    for (let j = 0; j < ny; j++) {
      p[1] = lo[1] + j * vx;
      let q = nx * (j + ny * k);
      for (let i = 0; i < nx; i++, q++) {
        p[0] = lo[0] + i * vx;
        let v = -1000;
        for (const m of models) {
          const dx = (p[0] - m.C[0]) * m.s, dy = p[1] - m.C[1];
          if (((dx + 30) / 85) ** 2 + (dy / 78) ** 2 < 1 || (dx > 20 && Math.abs(dy) < 95)) { v = 30; break; }
        }
        data[q] = Math.round(v + gauss(rng) * o.noise);
      }
    }
  }
  // bones: block-wise. The SDFs are only evaluated voxel by voxel in blocks near a surface.
  const B = 6, half = (B * vx * Math.sqrt(3)) / 2, far = 1.7 * half + 0.6, deep = 1.7 * half + 2.6;
  const bones = [];
  for (const m of models) {
    bones.push({ sdf: m.humerusSdf, canc: (pp) => (m.humerusMarrow(pp) ? -40 : 260), C: m.C });
    bones.push({ sdf: m.scapulaSdf, canc: () => 240, C: m.C });
  }
  const pc = [0, 0, 0];
  for (let bk = 0; bk < nz; bk += B) for (let bj = 0; bj < ny; bj += B) for (let bi = 0; bi < nx; bi += B) {
    pc[0] = lo[0] + (bi + B / 2) * vx; pc[1] = lo[1] + (bj + B / 2) * vx; pc[2] = lo[2] + (bk + B / 2) * vx;
    for (const bone of bones) {
      const d = sub(pc, bone.C);
      if (Math.abs(d[0]) > 170 || Math.abs(d[1]) > 110 || d[2] < -180 || d[2] > 90) continue;
      const sc = bone.sdf(pc);
      if (sc > far) continue;
      const deepIn = sc < -deep;
      for (let k = bk; k < Math.min(nz, bk + B); k++) {
        p[2] = lo[2] + k * vx;
        for (let j = bj; j < Math.min(ny, bj + B); j++) {
          p[1] = lo[1] + j * vx;
          for (let i = bi; i < Math.min(nx, bi + B); i++) {
            p[0] = lo[0] + i * vx;
            const q = i + nx * (j + ny * k);
            const hu = deepIn ? bone.canc(p) : huOf(bone.sdf(p), bone.canc(p));
            if (hu === null) continue;
            const noisy = Math.round(hu + gauss(rng) * o.noise);
            if (noisy > data[q] || data[q] < 100) data[q] = Math.max(data[q], noisy);
          }
        }
      }
    }
  }
  const volume = {
    dims, data, origin: lo.slice(), stepX: [vx, 0, 0], stepY: [0, vx, 0], stepZ: [0, 0, vx], spacing: [vx, vx, vx],
    info: { description: 'Synthetic shoulder phantom', modality: 'CT', numSlices: nz, sliceThickness: vx, warnings: [] },
    demographics: { age: o.age, sex: o.sex },
  };
  const truth = models.map((m, idx) => {
    const oo = idx === 0 ? o : { ...o, ...opts.bilateral };
    const defect = idx === 0 ? o.defectMm : (opts.bilateral.defectMm || 0);
    return {
      side: m.s > 0 ? 'R' : 'L',
      headCenter: m.C, headR: m.rH,
      circleD: 2 * oo.circleR,
      defectMm: defect,
      boneLossPct: (100 * defect) / (2 * oo.circleR),
      glenoidHeight: oo.supY + oo.supEllipse[1] - (oo.circleY - oo.circleR),
      glenoidNormal: m.nG, glenoidCenter: m.G0,
      hs: idx === 0 ? o.hs : (opts.bilateral.hs || null),
      method: outlineTruth(m.glenoid2),
      intact: outlineTruth(m.outline2),
    };
  });
  return { volume, truth, models };
}
