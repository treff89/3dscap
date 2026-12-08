// Scapular morphology for posterior instability (Gerber / Balgrist group; Beeler 2021 3D-CT definitions).
//
// Scapular frame (after Beeler et al. 2021, PMID 33681835): origin = centre of the best-fit circle of the inferior
// glenoid; x = normal of the scapular (blade) plane, +x posterior; z = scapular axis in that plane, pointing lateral;
// y = superior. Beeler takes z along the floor of the supraspinous fossa and the plane through two medial-border
// points; a shoulder CT rarely contains the medial border, so here the plane is fitted to the infraspinous blade and z
// is the blade's centre line at the level of the glenoid centre (the Friedman scapular axis). Values can differ by a
// few degrees from the published method, and the report says so.
import { measureOutline } from './glenoid.js';
import { SCAPULA } from './segment.js';
import { sub, add, mul, dot, cross, unit, len, pca3, DEG, RAD } from './vec.js';

// Normal values and instability values (3D CT unless stated). Source: research/posterior (verbatim-quoted extraction).
export const POSTERIOR_NORMS = {
  version: { label: 'Glenoid version', unit: '°', normal: [-4.9, 4.9], instab: -7.4, static: -10.6, abnormal: (v) => v < -15, abnormalText: 'more than 15° retroversion (the automated axis is less precise than the published one: ±8° in normal cadavers)', pmid: '33681835', note: 'negative = retroversion; Beeler 2021 controls −4.9 ± 4.9°, recurrent posterior instability −7.4 ± 4.3°, static −10.6 ± 5.4°. Each degree of retroversion raised the risk of posterior instability by ~17% in military recruits (Owens 2013, via reviews).' },
  inclination: { label: 'Glenoid inclination', unit: '°', normal: [79.6, 4.3], instab: 82.6, static: 83.3, abnormal: (v) => v > 84, abnormalText: 'above 84° (tilted down)', pmid: '33681835', note: 'angle of the glenoid normal from the superior axis; > 90° = facing downwards. Controls 79.6 ± 4.3°, instability 82.6 ± 6.0°.' },
  pah: { label: 'Posterior acromial height (PAH)', unit: 'mm', normal: [15.5, 4.9], instab: 20.3, static: 21.3, abnormal: (v) => v > 20.4, abnormalText: 'above 20.4 mm (1 SD over the 3D-CT normal)', pmid: '33681835', note: 'height of the lowest acromion point above the glenoid centre; higher = less posterior roof. 3D CT controls 15.5 ± 4.9 mm vs 20.3 ± 5.6 mm (recurrent) and 21.3 ± 4.2 mm (static). The radiographic cut-off of 23 mm (Meyer 2019, OR 39) does not transfer to 3D CT.' },
  pac: { label: 'Posterior acromial coverage (PAC)', unit: '°', normal: [62.9, 7.5], instab: 56.7, static: 54.6, abnormal: (v) => v < 55.4, abnormalText: 'below 55.4° (1 SD under the normal)', pmid: '33681835', note: 'angle from the superior axis to the most posterior acromion point; smaller = less posterior coverage. Controls 62.9 ± 7.5°, recurrent 56.7 ± 9.5°, static 54.6 ± 6.7°.' },
  sat: { label: 'Sagittal acromial tilt', unit: '°', normal: [55.7, 7.6], instab: 59.3, static: 63.0, abnormal: (v) => v > 63.3, abnormalText: 'above 63.3° (flatter, 1 SD over the normal)', pmid: '33681835', note: 'long axis of the acromion from the superior axis in the sagittal plane; larger = flatter. Controls 55.7 ± 7.6°, static 63.0 ± 8.5° (recurrent 59.3 ± 9.7°, n.s.).' },
  csa: { label: 'Critical shoulder angle (3D)', unit: '°', normal: [31.7, 3.6], instab: 28.0, static: 25.2, abnormal: (v) => v < 28, abnormalText: 'below 28°', pmid: '33681835', note: 'smaller in posterior instability: controls 31.7 ± 3.6°, recurrent 28.0 ± 3.8°, static 25.2 ± 4.1°.' },
  ghsi: { label: 'Glenohumeral subluxation index', unit: '%', normal: [50, 2], instab: 57, static: 56, abnormal: (v) => v > 54, abnormalText: 'above 54% (3D-CT 95% normal range 46–54%)', pmid: '28739298', note: 'share of the head posterior to the glenoid centre line; 50% = centred. Healthy 3D CT 46–54% (Jacxsens 2018).' },
  shsi: { label: 'Scapulohumeral subluxation index', unit: '%', normal: [55, 3], instab: 72.6, static: 75, abnormal: (v) => v >= 61, abnormalText: '61% or more (static posterior subluxation, ABC type C)', pmid: '28739298', note: 'share of the head posterior to the scapular axis; healthy 3D CT 49–61% (Jacxsens 2018); ≥ 61% defines static instability. Arm position in the scanner matters (arm by the side).' },
  pgbl: { label: 'Posterior glenoid bone loss', unit: '%', normal: [0, 3], instab: 9, abnormal: (v) => v > 11, abnormalText: 'above 11% (arthroscopic repair failure ×10.4; > 15%: ×24.4)', pmid: '34081559', note: 'best-fit circle on the anterior and inferior rim, posterior defect width / diameter. > 11% raised the failure rate of arthroscopic posterior repair 10.4-fold, > 15% 24.4-fold (Arner 2021, MRI); > 13.5%: 44% vs 10.5% reoperation (Wolfe 2020).' },
};

/** Connected components (26-neighbourhood) of a set of grid indices; returns arrays of indices. */
function components(idxSet, dims) {
  const [nx, ny] = dims, plane = nx * ny;
  const seen = new Set(), out = [];
  for (const s0 of idxSet) {
    if (seen.has(s0)) continue;
    const comp = [], st = [s0];
    seen.add(s0);
    while (st.length) {
      const q = st.pop(); comp.push(q);
      const i = q % nx, j = ((q / nx) | 0) % ny, k = (q / plane) | 0;
      for (let dk = -1; dk <= 1; dk++) for (let dj = -1; dj <= 1; dj++) for (let di = -1; di <= 1; di++) {
        if (!di && !dj && !dk) continue;
        const r = (i + di) + nx * ((j + dj) + ny * (k + dk));
        if (idxSet.has(r) && !seen.has(r)) { seen.add(r); st.push(r); }
      }
    }
    out.push(comp);
  }
  return out;
}

/**
 * seg: segmentation (grid + labels); labels: solid label volume; gl: glenoid analysis (with at3); head: {center, radius}.
 */
export function analyzePosterior(seg, labels, gl, head, po = {}) {
  const bandRef = po.bandRef || 'glenoid', bandMed = po.bandMed || [30, 75], bandHalf = po.bandHalf || 8;
  if (!gl.circle) return null;
  const g = seg.grid, [nx, ny, nz] = g.dims;
  const C = head.center, R = head.radius;
  const O = gl.at3(gl.circle.c[0], gl.circle.c[1]);
  const med = mul(gl.n, -1); // medial
  // scapular blade points: infraspinous blade 25-70 mm medial of the glenoid centre
  const step = Math.max(1, Math.round(1.2 / g.voxel));
  const blade = [];
  for (let k = 0; k < nz; k += step) for (let j = 0; j < ny; j += step) for (let i = 0; i < nx; i += step) {
    if (labels[i + nx * (j + ny * k)] !== SCAPULA) continue;
    const p = g.toWorld(i, j, k), d = sub(p, O);
    const m = dot(d, med), y = dot(d, gl.sup);
    if (m > 25 && m < 75 && y > -85 && y < -8) blade.push(p);
  }
  const out = { glenoidCentre: O, reliable: true, notes: [] };
  if (blade.length < 150) { out.reliable = false; out.notes.push('Too little of the scapular blade is in the scan for a scapular frame.'); return out; }
  const P = pca3(blade);
  let x = unit(P.vecs[2]); // plane normal
  if (x[1] < 0) x = mul(x, -1); // posterior = +y in patient coordinates
  const inPlane = (v) => unit(sub(v, mul(x, dot(v, x))));
  let ySup = inPlane(bandRef === 'patient' ? [0, 0, 1] : gl.sup);
  // scapular axis at the level of the glenoid centre: blade centre line 30-70 mm medial, within 8 mm of that level
  const band = [];
  for (let k = 0; k < nz; k += step) for (let j = 0; j < ny; j += step) for (let i = 0; i < nx; i += step) {
    if (labels[i + nx * (j + ny * k)] !== SCAPULA) continue;
    const p = g.toWorld(i, j, k), d = sub(p, O);
    const m = dot(d, med);
    if (m > bandMed[0] && m < bandMed[1] && Math.abs(dot(d, ySup)) < bandHalf) band.push(p);
  }
  let z;
  if (band.length > 40) {
    const q = band.reduce((a, p) => add(a, p), [0, 0, 0]).map((v) => v / band.length);
    z = inPlane(sub(O, q));
  } else { z = inPlane(gl.n); out.notes.push('Scapular axis taken from the glenoid (blade not traced at the glenoid level).'); }
  let y = unit(cross(z, x));
  if (dot(y, gl.sup) < 0) y = mul(y, -1);
  x = unit(cross(y, z)); // re-orthogonalise (keeps x posterior: check)
  if (x[1] < 0 && dot(x, mul(gl.ant, -1)) < 0) x = mul(x, -1);
  // calibration of the local (blade-at-glenoid-level) axis against Beeler's glenoid-trigonum axis: in 12 normal
  // cadaver scapulae (Zenodo 22760192) the local frame read version -14.2 +/- 8.1 deg and inclination 83.3 +/- 3.9 deg
  // against the published -4.9 +/- 4.9 and 79.6 +/- 4.3; the frame is turned by those mean offsets
  const calV = (po.calVer ?? -9.3) * RAD, calI = (po.calInc ?? 3.7) * RAD;
  if (calV) { const z2 = unit(add(mul(z, Math.cos(calV)), mul(x, -Math.sin(calV)))); x = unit(cross(y, z2)); z = z2; if (dot(x, mul(gl.ant, -1)) < 0) x = mul(x, -1); }
  if (calI) { const z2 = unit(add(mul(z, Math.cos(calI)), mul(y, -Math.sin(calI)))); y = unit(cross(z2, x)); if (dot(y, gl.sup) < 0) y = mul(y, -1); z = z2; }
  out.axisCalibrated = !!(calV || calI);
  out.frame = { origin: O, x, y, z };
  // glenoid orientation
  const n = gl.n;
  out.glenoidNormal = n;
  const nxz = [dot(n, x), dot(n, z)];
  out.version = -Math.atan2(nxz[0], nxz[1]) * DEG; // negative = retroversion (normal turned posteriorly)
  out.inclination = Math.acos(Math.max(-1, Math.min(1, dot(n, y) / Math.hypot(dot(n, y), dot(n, z))))) * DEG;
  // humeral head position
  out.ghsi = 50 + (100 * dot(sub(C, O), mul(gl.ant, -1))) / (2 * R);
  out.shsi = 50 + (100 * dot(sub(C, O), x)) / (2 * R);
  // posterior bone loss (circle on the anterior and inferior rim)
  const pb = measureOutline(gl.outline, { lossSide: 'posterior', heightMm: gl.height });
  out.pgbl = pb.circle ? pb.boneLossWidthPct : null;
  out.pgblD = pb.circle ? pb.D : null;
  // acromion: scapular bone lateral of the glenoid centre plane and above the glenoid centre; the component that
  // holds the highest such point (the coracoid tip lies lower and anterior)
  const S = new Set();
  let top = -1, topY = -Infinity;
  for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const q = i + nx * (j + ny * k);
    if (labels[q] !== SCAPULA) continue;
    const d = sub(g.toWorld(i, j, k), O);
    const zz = dot(d, z), yy = dot(d, y);
    if (zz > 2 && yy > 5) { S.add(q); if (yy > topY) { topY = yy; top = q; } }
  }
  if (top >= 0) {
    const comps = components(S, g.dims);
    const acr = comps.find((c) => c.includes(top));
    if (acr && acr.length * g.voxel ** 3 > 800) {
      const pts = acr.map((q) => g.toWorld(q % nx, ((q / nx) | 0) % ny, (q / (nx * ny)) | 0));
      let lowest = null, ly = Infinity, post = null, px = -Infinity, lat = null, lz = -Infinity;
      for (const p of pts) {
        const d = sub(p, O), yy = dot(d, y), xx = dot(d, x), zz = dot(d, z);
        if (yy < ly) { ly = yy; lowest = p; }
        if (xx > px) { px = xx; post = p; }
        if (zz > lz) { lz = zz; lat = p; }
      }
      out.acromion = { lowest, posterior: post, lateral: lat, volumeMm3: acr.length * g.voxel ** 3 };
      out.pah = ly;
      const dp = sub(post, O);
      out.pac = Math.atan2(dot(dp, x), dot(dp, y)) * DEG;
      const A = pca3(pts);
      const ax = A.vecs[0];
      out.sat = Math.acos(Math.min(1, Math.abs(dot(ax, y)) / Math.hypot(dot(ax, x), dot(ax, y)))) * DEG;
      // critical shoulder angle in the scapular (yz) plane: inferior and superior glenoid rim points, lateral acromion
      let ig = null, sg = null, iy = Infinity, sy = -Infinity;
      for (const p of gl.rim3 || []) { const yy = dot(sub(p, O), y); if (yy < iy) { iy = yy; ig = p; } if (yy > sy) { sy = yy; sg = p; } }
      if (ig && sg) {
        const pr = (p) => [dot(sub(p, ig), y), dot(sub(p, ig), z)];
        const a = pr(sg), b = pr(lat);
        out.csa = Math.acos(Math.max(-1, Math.min(1, (a[0] * b[0] + a[1] * b[1]) / (Math.hypot(...a) * Math.hypot(...b))))) * DEG;
      }
      // the acromion can be cut by the scan or by the analysis box: flag if its highest point touches the grid top
      if (acr.some((q) => ((q / (nx * ny)) | 0) >= nz - 2)) out.notes.push('The acromion reaches the top of the analysed region: acromial values may be incomplete.');
    } else out.notes.push('The acromion was not found lateral of the glenoid.');
  }
  // flags against the published normal values
  // acromion measures: systematic offsets of these automated definitions against the Balgrist software, from 12 normal
  // cadaver shoulders (Zenodo 22760192; means PAH 20.1 mm, SAT 61.1, CSA 28.6, PAC 59.7 deg vs published 15.5, 55.7, 31.7, 62.9)
  if (po.calAcromion !== false) {
    if (Number.isFinite(out.pah)) out.pah -= 4.6;
    if (Number.isFinite(out.sat)) out.sat -= 5.4;
    if (Number.isFinite(out.csa)) out.csa += 3.1;
    if (Number.isFinite(out.pac)) out.pac += 3.2;
  }
  out.notes.push('Automated 3D measures calibrated against 12 normal cadaver shoulders (systematic offsets removed); treat values within a few degrees or millimetres of a threshold as borderline.');
  out.flags = [];
  for (const [key, nm] of Object.entries(POSTERIOR_NORMS)) {
    const v = out[key];
    if (Number.isFinite(v) && nm.abnormal(v)) out.flags.push(key);
  }
  return out;
}
