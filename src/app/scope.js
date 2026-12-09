// Simulated arthroscopy. Built only when its tab is opened (nothing is computed at load).
//
// The bones and the Hill-Sachs lesion come from the CT. Everything else is MODELLED, not imaged, because CT shows no
// soft tissue: articular cartilage (head 1.3 mm; glenoid thicker at the rim than at the bare spot), the labrum
// along the traced bony rim, the long head of biceps, and the capsule.
//
// Distension: the pump fills the capsule, which is flexible but barely elastic. The capsule modulus is 62 MPa and its
// failure strain about 33% (Smeets 2017, PMID 28359668). At a 50 mmHg pump pressure the hoop strain of a 1.5 mm
// capsule of 25 mm radius is about 0.2%. The capsule is therefore treated as inextensible meridians from the glenoid
// neck to the humeral neck, with more slack in the axillary pouch and the anterior and posterior recesses. Under
// pressure, the joint takes the shape that holds the most fluid for that capsule. The head then moves away from the
// glenoid until the meridians are taut. The slack is scaled so that the distended joint holds the arthrographic
// volume: 23 ml in controls, 30 ml in instability (Güçlü 2024, PMID 39336549).
//
// Tissue colours were matched to CC-BY 4.0 arthroscopic photographs (Hantes & Raoulis 2017, Open Orthop J,
// PMC5366393). The light is a point source at the scope tip with inverse-square fall-off.
import * as THREE from 'three';
import { poseMatrix, humCell } from '../shoulder/kinematics.js';
import { sub, add, mul, dot, cross, unit, len, mvec, rotAxis, RAD, mulberry32 } from '../shoulder/vec.js';

export const SCOPE_EVIDENCE = {
  volumeMl: { normal: 23.2, lax: 29.9 },
  capsuleModulusMPa: 62, capsuleThicknessMm: 1.5, pumpMmHg: 50, tractionMm: 6,
};
const CART_HEAD = 1.3;
const COL = {
  cartilage: [0.94, 0.92, 0.91], bareSpot: [0.84, 0.8, 0.79], labrum: [0.92, 0.82, 0.82], labrumTorn: [0.8, 0.52, 0.5],
  synov: [0.8, 0.44, 0.4], synovDeep: [0.6, 0.27, 0.24], cuff: [0.9, 0.82, 0.8], tendon: [0.96, 0.95, 0.91],
  bone: [0.9, 0.74, 0.64], blood: [0.62, 0.1, 0.1],
};
const lin = (c) => new THREE.Color().setRGB(c[0], c[1], c[2], THREE.SRGBColorSpace);
const v3 = (p) => new THREE.Vector3(p[0], p[1], p[2]);
const mix = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
const clamp = (x, a, b) => Math.max(a, Math.min(b, x));

// ───────────── capsule distension (pure; testable without a browser) ─────────────

/** Circular arc of length L (>= chord) from a to b in the meridian (z, rho) plane, bulging away from the axis. */
function arc2(a, b, L, K = 14) {
  const dz = b[0] - a[0], dr = b[1] - a[1], c = Math.hypot(dz, dr);
  if (c < 1e-6 || L <= c * 1.0005) { const o = []; for (let k = 0; k <= K; k++) o.push([a[0] + (dz * k) / K, a[1] + (dr * k) / K]); return o; }
  let lo = 1e-6, hi = Math.PI - 1e-6;
  for (let it = 0; it < 50; it++) { const m = (lo + hi) / 2; if (m / Math.sin(m) < L / c) lo = m; else hi = m; }
  const al = (lo + hi) / 2, r = c / (2 * Math.sin(al));
  let m = [-dr / c, dz / c]; if (m[1] < 0) m = [-m[0], -m[1]];
  const M = [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2], Q = [M[0] - m[0] * r * Math.cos(al), M[1] - m[1] * r * Math.cos(al)];
  const g = [a[0] - Q[0], a[1] - Q[1]];
  const rot = (v, t) => [v[0] * Math.cos(t) - v[1] * Math.sin(t), v[0] * Math.sin(t) + v[1] * Math.cos(t)];
  const sp = rot(g, al), sm = rot(g, -al), sg = sp[0] * m[0] + sp[1] * m[1] >= sm[0] * m[0] + sm[1] * m[1] ? 1 : -1;
  const o = [];
  for (let k = 0; k <= K; k++) { const p = rot(g, (sg * 2 * al * k) / K); o.push([Q[0] + p[0], Q[1] + p[1]]); }
  return o;
}

/** Integral of rho dA over a closed (z, rho) polygon: times d-theta it is the swept volume. */
function rhoArea(poly) {
  let s = 0;
  for (let i = 0; i < poly.length; i++) {
    const [z1, r1] = poly[i], [z2, r2] = poly[(i + 1) % poly.length];
    s -= ((z2 - z1) * (r1 * r1 + r1 * r2 + r2 * r2)) / 6;
  }
  return Math.abs(s);
}

/** Chaikin-smoothed polyline (keeps the end points). */
function smooth(pts, it = 3) {
  let p = pts;
  for (let k = 0; k < it; k++) {
    const q = [p[0]];
    for (let i = 0; i < p.length - 1; i++) {
      const [a, b] = [p[i], p[i + 1]];
      q.push([0.75 * a[0] + 0.25 * b[0], 0.75 * a[1] + 0.25 * b[1]], [0.25 * a[0] + 0.75 * b[0], 0.25 * a[1] + 0.75 * b[1]]);
    }
    q.push(p[p.length - 1]);
    p = q;
  }
  return p;
}

/**
 * m: per meridian { zG, rG, zH, rH, w } (glenoid and humeral attachments in meridian coordinates, slack weight),
 * zc: head centre on the axis, Rc: head radius over the cartilage.
 * The capsule is inextensible in both directions (strain eps only): each meridian has length L = rest chord x
 * (1 + kappa w), and the hoop length limits how far it can bulge from the axis (rho <= max(rG, rH) x (1 + kappa w)).
 * Under pressure the joint takes the shape holding the most fluid: each meridian runs out to its hoop limit, along
 * it, and back in to the neck, and the head moves away from the glenoid until the first meridian is taut. kappa is
 * found so the distended joint holds the target volume. Returns the distension d (mm), the volume (ml) and the
 * meridian profiles.
 */
export function distendCapsule(m, zc, Rc, { volumeMl = SCOPE_EVIDENCE.volumeMl.normal, eps = 0.002 } = {}) {
  const N = m.length, dth = (2 * Math.PI) / N;
  const c0 = m.map((q) => Math.hypot(q.zH - q.zG, q.rH - q.rG));
  const profile = (i, d, L, rMax) => {
    const q = m[i], G = [q.zG, q.rG], H = [q.zH + d, q.rH];
    const box = (rMax - q.rG) + Math.max(0, H[0] - G[0]) + (rMax - q.rH);
    if (L >= box) return smooth([G, [G[0], rMax], [H[0], rMax], H]);
    // not enough length to reach the hoop limit: a circular arc, held inside it
    return arc2(G, H, L, 14).map(([z, r]) => [z, Math.min(r, rMax)]);
  };
  const volumeOf = (i, d, prof) => {
    const q = m[i], phH = Math.atan2(q.rH, q.zH - zc), poly = [[0, 0], ...prof];
    for (let k = 1; k <= 8; k++) { const ph = phH + ((Math.PI - phH) * k) / 8; poly.push([zc + d + Rc * Math.cos(ph), Rc * Math.sin(ph)]); }
    return rhoArea(poly) * dth;
  };
  const solve = (kappa) => {
    const L = m.map((q, i) => c0[i] * (1 + kappa * q.w) * (1 + eps));
    const rMax = m.map((q) => Math.max(q.rG, q.rH) * (1 + kappa * q.w) * (1 + eps));
    let dTaut = 30;
    for (let i = 0; i < N; i++) {
      const q = m[i], dr = q.rH - q.rG, lz = Math.sqrt(Math.max(0, L[i] * L[i] - dr * dr));
      dTaut = Math.min(dTaut, q.zG + lz - q.zH);
    }
    // the fluid lifts the head off the glenoid until the first meridian is taut
    const d = Math.max(0, dTaut);
    let V = 0;
    for (let i = 0; i < N; i++) V += volumeOf(i, d, profile(i, d, L[i], rMax[i]));
    return { V: V / 1000, d, L, rMax };
  };
  let lo = 0, hi = 3, r = solve(hi);
  if (r.V >= volumeMl) {
    for (let it = 0; it < 22; it++) { const k = (lo + hi) / 2; const t = solve(k); if (t.V < volumeMl) lo = k; else { hi = k; r = t; } }
  }
  const prof = (i, d) => {
    // beyond the fluid distension (traction) the bands are pulled straight: lengthen to just over the chord
    const q = m[i], chord = Math.hypot(q.zH + d - q.zG, q.rH - q.rG);
    const p = profile(i, d, Math.max(r.L[i], 1.03 * chord), Math.max(r.rMax[i], q.rG, q.rH));
    // resample to 15 points evenly along the length (for the mesh)
    const cum = [0];
    for (let k = 1; k < p.length; k++) cum.push(cum[k - 1] + Math.hypot(p[k][0] - p[k - 1][0], p[k][1] - p[k - 1][1]));
    const out = [], T = cum[cum.length - 1];
    for (let j = 0, k = 1; j <= 14; j++) {
      const s = (T * j) / 14;
      while (k < p.length - 1 && cum[k] < s) k++;
      const t = (s - cum[k - 1]) / Math.max(1e-9, cum[k] - cum[k - 1]);
      out.push([p[k - 1][0] + (p[k][0] - p[k - 1][0]) * t, p[k - 1][1] + (p[k][1] - p[k - 1][1]) * t]);
    }
    return out;
  };
  return { d: r.d, kappa: hi, volumeMl: r.V, eps, arc: prof };
}

// ───────────── geometry helpers ─────────────

/** Sub-mesh of the triangles whose three vertices pass keep(x,y,z), re-indexed, positions minus offset. */
function subMesh(m, keep, offset = [0, 0, 0]) {
  const P = m.positions, I = m.indices, map = new Int32Array(P.length / 3).fill(-1), pos = [], idx = [];
  const ok = new Uint8Array(P.length / 3);
  for (let v = 0; v < ok.length; v++) ok[v] = keep(P[3 * v], P[3 * v + 1], P[3 * v + 2]) ? 1 : 0;
  for (let t = 0; t < I.length; t += 3) {
    const a = I[t], b = I[t + 1], c = I[t + 2];
    if (!ok[a] || !ok[b] || !ok[c]) continue;
    for (const v of [a, b, c]) {
      if (map[v] < 0) { map[v] = pos.length / 3; pos.push(P[3 * v] - offset[0], P[3 * v + 1] - offset[1], P[3 * v + 2] - offset[2]); }
      idx.push(map[v]);
    }
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(new Float32Array(pos), 3));
  g.setIndex(idx);
  g.computeVertexNormals();
  return g;
}

/** Red vessel streaks for the synovium (u around the joint, v along the capsule). */
function vesselTexture(seed = 7) {
  const W = 512, H = 128, cv = document.createElement('canvas');
  cv.width = W; cv.height = H;
  const c = cv.getContext('2d'), rng = mulberry32(seed);
  c.fillStyle = '#fff'; c.fillRect(0, 0, W, H);
  for (let k = 0; k < 900; k++) { // mottling
    c.fillStyle = `rgba(${200 + rng() * 55},${150 + rng() * 60},${150 + rng() * 60},${0.25 * rng()})`;
    c.beginPath(); c.arc(rng() * W, rng() * H, 2 + rng() * 7, 0, 2 * Math.PI); c.fill();
  }
  for (let k = 0; k < 70; k++) { // branching vessels
    let x = rng() * W, y = rng() * H, a = rng() * 2 * Math.PI;
    c.strokeStyle = `rgba(${150 + rng() * 60},${40 + rng() * 30},${40 + rng() * 30},${0.15 + 0.3 * rng()})`;
    c.lineWidth = 0.5 + rng() * 1.2;
    c.beginPath(); c.moveTo(x, y);
    for (let s = 0; s < 14; s++) { a += (rng() - 0.5) * 0.9; x += Math.cos(a) * 6; y += Math.sin(a) * 3; c.lineTo(x, y); }
    c.stroke();
  }
  const t = new THREE.CanvasTexture(cv);
  t.colorSpace = THREE.SRGBColorSpace; t.wrapS = THREE.RepeatWrapping; t.anisotropy = 4;
  return t;
}

// ───────────── the scene ─────────────

export class ArthroScope {
  /** viewer: the ShoulderViewer (renderer, canvas, labels); mr: MRI labrum result ({ cells: [{hour, flag}] }) or null */
  constructor(viewer, { volumeMl = SCOPE_EVIDENCE.volumeMl.normal, mr = null, traction = SCOPE_EVIDENCE.tractionMm } = {}) {
    this.v = viewer; this.s = viewer.s; this.volumeMl = volumeMl; this.mr = mr || (viewer.s && viewer.s.labrum) || null; this.traction = traction;
    this.scene = new THREE.Scene();
    this.scene.background = new THREE.Color(0x1c0705); // deep recesses fade into fluid
    this.scene.fog = new THREE.Fog(0x1c0705, 14, 70);
    this.camera = new THREE.PerspectiveCamera(82, 1, 0.3, 400);
    this.light = new THREE.PointLight(0xfff2e6, 130, 0, 2);
    this.scene.add(this.light);
    this.scene.add(new THREE.AmbientLight(0x6a3a34, 0.12));
    this.arm = { mode: 'side', er: 0 };
    this.labelsOn = true;
    this._build();
    this.preset('anchor');
    this._pointer();
  }

  // ── build ──
  _build() {
    this.root = null;
    const s = this.s, gl = s.glenoid, hu = s.humerus, K = s.kin;
    const C = s.head.center, R = s.head.radius;
    const n = gl.n, ant = gl.ant, sup = gl.sup;
    const rim = gl.rimXYZ;
    let cx = 0, cy = 0;
    for (const p of rim) { cx += p[0]; cy += p[1]; }
    cx /= rim.length; cy /= rim.length;
    const zRim = rim.reduce((a, p) => a + p[2], 0) / rim.length;
    const P0 = add(add(add(gl.origin, mul(ant, cx)), mul(sup, cy)), mul(n, zRim));
    this.P0 = P0; this.n = n; this.ant = ant; this.sup = sup; this.C = C; this.R = R;
    const eOf = (th) => add(mul(ant, Math.cos(th)), mul(sup, Math.sin(th)));
    const thOf = (p) => { const d = sub(p, P0); return Math.atan2(dot(d, sup), dot(d, ant)); };
    const zr = (p) => { const d = sub(p, P0), z = dot(d, n); return [z, len(sub(d, mul(n, z)))]; };
    // rim resampled by angle about the rim centre (en-face coordinates -> world)
    const rimW = rim.map((p) => add(add(add(gl.origin, mul(ant, p[0])), mul(sup, p[1])), mul(n, p[2])));
    const rimAng = rim.map((p) => Math.atan2(p[1] - cy, p[0] - cx));
    const rimAt = (th) => { // the rim at angle th, Gaussian-smoothed over about 6 degrees (the traced rim is voxel-noisy)
      let sw = 0, acc = [0, 0, 0];
      for (let k = 0; k < rimAng.length; k++) {
        const d = Math.atan2(Math.sin(rimAng[k] - th), Math.cos(rimAng[k] - th)) / (6 * RAD);
        if (Math.abs(d) > 3) continue;
        const w = Math.exp(-0.5 * d * d); sw += w; acc = add(acc, mul(rimW[k], w));
      }
      if (sw > 0) return mul(acc, 1 / sw);
      let best = 0, bd = 9;
      for (let k = 0; k < rimAng.length; k++) { const d = Math.abs(Math.atan2(Math.sin(rimAng[k] - th), Math.cos(rimAng[k] - th))); if (d < bd) { bd = d; best = k; } }
      return rimW[best];
    };
    this.rimAt = rimAt;
    // humeral attachment: the anatomical neck (articular margin), moving distally on the inferior (axillary) side
    const h = hu.h || unit(sub(gl.origin, C)), capHalf = (hu.capHalfAngle || 75) * RAD;
    // ring at the articular margin around the head's own axis, with its azimuth taken from the glenoid frame
    // (ant/sup projected off h), so that each band joins matching sides of the glenoid and the head and none cross
    const hh = dot(h, n) < 0 ? h : mul(h, -1); // points from the head towards the glenoid
    const antH = unit(sub(ant, mul(hh, dot(ant, hh)))), supH = unit(sub(sub(sup, mul(hh, dot(sup, hh))), mul(antH, dot(sup, antH))));
    const shaftDown = hu.up ? mul(hu.up, -1) : mul(sup, -1);
    const N = 48, mer = [];
    this.thetas = [];
    for (let i = 0; i < N; i++) {
      const th = -Math.PI + ((i + 0.5) * 2 * Math.PI) / N;
      this.thetas.push(th);
      const e = eOf(th);
      const G = add(add(rimAt(th), mul(e, 4)), mul(n, -2));
      const eh = add(mul(antH, Math.cos(th)), mul(supH, Math.sin(th)));
      const u = unit(add(mul(hh, Math.cos(capHalf)), mul(eh, Math.sin(capHalf))));
      const inf = Math.max(0, -Math.sin(th));
      const H = add(add(C, mul(u, R)), mul(shaftDown, 9 * inf * inf)); // inferiorly the capsule inserts on the neck
      const [zG, rG] = zr(G), [zH, rH] = zr(H);
      // slack: axillary pouch most, anterior (subscapular) and posterior recesses next, least under the cuff
      const sn = Math.sin(th), cs = Math.cos(th);
      const w = 0.25 + 1.0 * Math.pow(Math.max(0, -sn), 1.5) + 0.35 * cs * cs + 0.25 * Math.max(0, cs) * Math.max(0, sn);
      mer.push({ zG, rG, zH, rH, w, eG: unit(sub(sub(G, P0), mul(n, zG))), eH: unit(sub(sub(H, P0), mul(n, zH))) });
    }
    const zc = dot(sub(C, P0), n);
    const P = SCOPE_EVIDENCE, rM = 0.025, eps = (P.pumpMmHg * 133.3 * rM) / (P.capsuleThicknessMm / 1000) / (P.capsuleModulusMPa * 1e6);
    const dist = distendCapsule(mer, zc, R + CART_HEAD, { volumeMl: this.volumeMl, eps });
    this.dist = dist; this.mer = mer;
    // traction on the arm (lateral decubitus) opens the joint further than the fluid alone: added along the glenoid
    // normal so that the labrum and glenoid are not hidden behind the head
    const d = dist.d + (this.traction || 0), D = mul(n, d);
    this.D = D;

    const root = new THREE.Group();
    this.root = root; this.scene.add(root);
    const matV = (rough) => new THREE.MeshStandardMaterial({ vertexColors: true, roughness: rough, metalness: 0 });

    // capsule (vertex colours by region x vessel texture)
    const toW = (i, z, r, t) => add(add(P0, mul(n, z)), mul(unit(add(mul(mer[i].eG, 1 - t), mul(mer[i].eH, t))), r));
    const Kp = 14, pos = [], col = [], uv = [], idx = [];
    const regionCol = (th, t) => {
      const hr = ((3 - (th / RAD) / 30) % 12 + 12) % 12; // clock hour, 12 superior, 3 anterior
      const near = (a, b) => { const x = Math.abs(((hr - a) % 12 + 18) % 12 - 6); return clamp(1 - x / b, 0, 1); };
      let c = mix(COL.synov, COL.synovDeep, 0.35 * t);
      c = mix(c, COL.cuff, near(0, 1.7) * clamp((t - 0.25) * 2, 0, 1) * 0.85); // rotator cuff undersurface
      c = mix(c, COL.tendon, near(2.5, 0.9) * clamp(1 - Math.abs(t - 0.55) / 0.2, 0, 1) * 0.8); // subscapularis
      c = mix(c, COL.cuff, near(4.6, 0.8) * 0.45); // anterior band of the IGHL
      return c;
    };
    for (let i = 0; i < N; i++) {
      const a = dist.arc(i, d);
      for (let k = 0; k <= Kp; k++) {
        const t = k / Kp, [z, r] = a[k], p = toW(i, z, r, t);
        pos.push(...p);
        const c = lin(regionCol(this.thetas[i], t));
        col.push(c.r, c.g, c.b);
        uv.push((i / N) * 4, t);
      }
    }
    for (let i = 0; i < N; i++) {
      const j = (i + 1) % N;
      for (let k = 0; k < Kp; k++) {
        const a = i * (Kp + 1) + k, b = j * (Kp + 1) + k;
        idx.push(a, b, a + 1, b, b + 1, a + 1);
      }
    }
    const cg = new THREE.BufferGeometry();
    cg.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3));
    cg.setAttribute('color', new THREE.Float32BufferAttribute(col, 3));
    cg.setAttribute('uv', new THREE.Float32BufferAttribute(uv, 2));
    cg.setIndex(idx); cg.computeVertexNormals();
    this.vessels = vesselTexture();
    this.capsule = new THREE.Mesh(cg, new THREE.MeshStandardMaterial({ vertexColors: true, map: this.vessels, roughness: 0.62, metalness: 0, side: THREE.DoubleSide }));
    this.capsule.name = 'capsule';
    root.add(this.capsule);
    this.capPoint = (th, t) => { // a point on the capsule at clock angle th, fraction t from glenoid to humerus
      const i = Math.round((th + Math.PI) / ((2 * Math.PI) / N) - 0.5);
      const ii = ((i % N) + N) % N, a = dist.arc(ii, d), k = Math.round(t * (a.length - 1));
      return toW(ii, a[k][0], a[k][1], t);
    };

    // glenoid: scapula near the joint; the articular face as cartilage (thicker at the rim), bare spot greyer
    const rimPoly = rim.map((p) => [p[0], p[1]]);
    const inPolyXY = (x, y) => { let c = false; for (let i = 0, j = rimPoly.length - 1; i < rimPoly.length; j = i++) { const [xi, yi] = rimPoly[i], [xj, yj] = rimPoly[j]; if ((yi > y) !== (yj > y) && x < ((xj - xi) * (y - yi)) / (yj - yi) + xi) c = !c; } return c; };
    const sg = subMesh(s.meshes.scapula, (x, y, z) => len(sub([x, y, z], P0)) < 40);
    {
      const pa = sg.attributes.position.array, na = sg.attributes.normal.array, nv = pa.length / 3, ca = new Float32Array(nv * 3);
      const soSet = gl.stepOff && gl.stepOff.cells ? new Set(gl.stepOff.cells.map(([a, b]) => a + ':' + b)) : null;
      const circ = gl.circle, rr = rim.reduce((a, p) => a + Math.hypot(p[0] - cx, p[1] - cy), 0) / rim.length;
      for (let v = 0; v < nv; v++) {
        const p = [pa[3 * v], pa[3 * v + 1], pa[3 * v + 2]], dd = sub(p, gl.origin);
        const x = dot(dd, ant), y = dot(dd, sup), z = dot(dd, n);
        const facing = na[3 * v] * n[0] + na[3 * v + 1] * n[1] + na[3 * v + 2] * n[2];
        const inside = inPolyXY(x, y), face = inside && z > zRim - 9 && facing > 0.25;
        let c = COL.synovDeep;
        if (!inside && z > zRim - 7) { // just outside the traced rim: the labrum's base covers it
          let dm = 1e9;
          for (let k = 0; k < rimPoly.length; k++) { const q = rimPoly[k]; dm = Math.min(dm, (q[0] - x) ** 2 + (q[1] - y) ** 2); }
          if (dm < 25) c = mix(COL.labrum, COL.synov, clamp((Math.sqrt(dm) - 2.5) / 2.5, 0, 1));
        }
        if (soSet && z > zRim - 9 && soSet.has(Math.round(x) + ':' + Math.round(y))) {
          // stepped-off (malunited) rim fragment: below the concavity, covered by scar rather than cartilage
          c = mix(COL.bone, COL.synov, 0.3);
          const L = lin(c); ca[3 * v] = L.r; ca[3 * v + 1] = L.g; ca[3 * v + 2] = L.b;
          continue;
        }
        if (face) {
          const rel = clamp(Math.hypot(x - cx, y - cy) / rr, 0, 1);
          const off = 0.8 + 1.3 * rel; // cartilage thinner centrally
          pa[3 * v] += n[0] * off; pa[3 * v + 1] += n[1] * off; pa[3 * v + 2] += n[2] * off;
          c = COL.cartilage;
          if (circ && Math.hypot(x - circ.c[0], y - circ.c[1]) < 2.6) c = COL.bareSpot;
        }
        const L = lin(c); ca[3 * v] = L.r; ca[3 * v + 1] = L.g; ca[3 * v + 2] = L.b;
      }
      sg.setAttribute('color', new THREE.BufferAttribute(ca, 3));
      sg.computeVertexNormals();
    }
    this.glen = new THREE.Mesh(sg, matV(0.34));
    this.glen.name = 'glen';
    root.add(this.glen);
    if (s.meshes.fragments && s.meshes.fragments.indices.length) {
      const fg = subMesh(s.meshes.fragments, () => true);
      const L = lin(COL.bone), ca = new Float32Array(fg.attributes.position.count * 3);
      for (let v = 0; v < ca.length; v += 3) { ca[v] = L.r; ca[v + 1] = L.g; ca[v + 2] = L.b; }
      fg.setAttribute('color', new THREE.BufferAttribute(ca, 3));
      root.add(new THREE.Mesh(fg, matV(0.6)));
    }

    // labrum: a rounded wedge on the bony rim, lower and meniscoid superiorly, a bumper inferiorly; detached and
    // displaced medially where the MRI flagged it
    // torn where the surgeon marked a tear on the MRI clock face, or (unmarked) where the automatic fluid hint fired
    const marks = (this.mr && this.mr.marks) || {};
    const torn = new Set(((this.mr && this.mr.cells) || []).filter((c) => marks[c.hour] === 'tear' || (c.flag && !marks[c.hour])).map((c) => c.hour));
    const tornW = (th) => {
      const hr = ((3 - (th / RAD) / 30) % 12 + 12) % 12;
      let w = 0; for (const t of torn) { const x = Math.abs(((hr - t) % 12 + 18) % 12 - 6); w = Math.max(w, clamp(1.4 - x, 0, 1)); }
      return w;
    };
    const prof = [[-2.0, 2.4], [-1.0, 4.4], [0.4, 5.2], [2.0, 4.6], [3.6, 2.0], [3.0, -1.0]]; // mm (outward, lateral) from the bony rim
    const NL = 120, lp = [], lc = [], li = [];
    for (let i = 0; i < NL; i++) {
      const th = -Math.PI + (i * 2 * Math.PI) / NL, e = eOf(th), base = rimAt(th);
      const hgt = 1 + 0.2 * Math.max(0, -Math.sin(th)) - 0.28 * Math.max(0, Math.sin(th));
      const tw = tornW(th), shift = add(mul(n, -3.5 * tw), mul(e, 1.8 * tw));
      const c = lin(mix(COL.labrum, COL.labrumTorn, tw));
      for (const [r, z] of prof) { lp.push(...add(add(add(base, mul(e, r)), mul(n, z * hgt)), shift)); lc.push(c.r, c.g, c.b); }
    }
    const np = prof.length;
    for (let i = 0; i < NL; i++) {
      const j = (i + 1) % NL;
      for (let k = 0; k < np; k++) { const k2 = (k + 1) % np, a = i * np + k, b = j * np + k, a2 = i * np + k2, b2 = j * np + k2; li.push(a, a2, b, b, a2, b2); }
    }
    const lg = new THREE.BufferGeometry();
    lg.setAttribute('position', new THREE.Float32BufferAttribute(lp, 3));
    lg.setAttribute('color', new THREE.Float32BufferAttribute(lc, 3));
    lg.setIndex(li); lg.computeVertexNormals();
    this.labrum = new THREE.Mesh(lg, new THREE.MeshStandardMaterial({ vertexColors: true, roughness: 0.5, metalness: 0, side: THREE.DoubleSide }));
    this.labrum.name = 'labrum';
    root.add(this.labrum);

    // humeral head (moves with the arm and the distension): cartilage over the articular cap, exposed bone in
    // the Hill-Sachs (and reverse Hill-Sachs) lesion, synovium over the bare area and neck
    this.headPivot = new THREE.Group();
    root.add(this.headPivot);
    const hg = subMesh(s.meshes.humerus, (x, y, z) => len(sub([x, y, z], C)) < R + 16, C);
    {
      const pa = hg.attributes.position.array, nv = pa.length / 3, ca = new Float32Array(nv * 3), rng = mulberry32(11);
      const cosCap = Math.cos(capHalf);
      for (let v = 0; v < nv; v++) {
        const p = [pa[3 * v], pa[3 * v + 1], pa[3 * v + 2]], r = len(p), u = mul(p, 1 / r);
        const cell = humCell(K, u), mask = cell >= 0 && K.hsMask ? K.hsMask[cell] : 0;
        let c;
        if (mask) c = rng() < 0.18 ? COL.blood : mix(COL.bone, COL.synov, 0.25 * rng());
        else if (dot(u, h) >= cosCap && r > R - 2.5) {
          c = COL.cartilage;
          const k = (r + CART_HEAD) / r; pa[3 * v] *= k; pa[3 * v + 1] *= k; pa[3 * v + 2] *= k;
        } else if (dot(u, h) >= cosCap - 0.18) c = mix(COL.bone, COL.synov, 0.55); // bare area
        else c = COL.synov;
        const L = lin(c); ca[3 * v] = L.r; ca[3 * v + 1] = L.g; ca[3 * v + 2] = L.b;
      }
      hg.setAttribute('color', new THREE.BufferAttribute(ca, 3));
      hg.computeVertexNormals();
    }
    this.head = new THREE.Mesh(hg, matV(0.3));
    this.head.name = 'head';
    this.headPivot.add(this.head);

    // long head of biceps: supraglenoid tubercle, over the head, out through the rotator interval
    const top = rimAt(Math.PI / 2), Cd = add(C, D);
    const B0 = add(add(top, mul(n, 2.2)), mul(sup, 1.0));
    const E = this.capPoint(62 * RAD, 0.85);
    const a0 = unit(sub(B0, Cd)), a1 = unit(sub(E, Cd)), r0 = len(sub(B0, Cd)), r1 = len(sub(E, Cd));
    const om = Math.acos(clamp(dot(a0, a1), -1, 1)), pts = [];
    for (let k = 0; k <= 30; k++) {
      const t = k / 30, s0 = Math.sin((1 - t) * om) / Math.sin(om), s1 = Math.sin(t * om) / Math.sin(om);
      const u = unit(add(mul(a0, s0), mul(a1, s1)));
      pts.push(v3(add(Cd, mul(u, Math.max(R + CART_HEAD + 2.7, r0 + (r1 - r0) * t)))));
    }
    this.bicepsPts = pts;
    const tube = new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts), 60, 2.6, 14, false);
    this.biceps = new THREE.Mesh(tube, new THREE.MeshPhysicalMaterial({ color: lin(COL.tendon), roughness: 0.28, clearcoat: 0.6, clearcoatRoughness: 0.3, }));
    this.biceps.name = 'biceps';
    root.add(this.biceps);

    // labels (toggle)
    this.labelGroup = new THREE.Group();
    root.add(this.labelGroup);
    const V = this.v;
    const circ = gl.circle ? add(add(add(gl.origin, mul(ant, gl.circle.c[0])), mul(sup, gl.circle.c[1])), mul(n, zRim + 1.5)) : P0;
    V._label(this.labelGroup, circ, 'Glenoid', '#fff', false, 'scope');
    V._label(this.labelGroup, add(add(rimAt(-25 * RAD), mul(n, 3)), mul(eOf(-25 * RAD), 1)), 'Anterior labrum', '#fff', false, 'scope');
    V._label(this.labelGroup, pts[14].toArray(), 'Biceps', '#fff', false, 'scope');
    if (gl.stepOff && gl.stepOff.centre) { const c = gl.stepOff.centre; V._label(this.labelGroup, add(add(add(gl.origin, mul(ant, c[0])), mul(sup, c[1])), mul(n, c[2] + 2)), 'Malunited rim fragment', '#ffcc80', false, 'scope'); }
    V._label(this.labelGroup, add(rimAt(-Math.PI / 2), mul(n, 7)), 'Axillary pouch', '#fff', false, 'scope');
    this.headLabels = new THREE.Group();
    this.headPivot.add(this.headLabels);
    V._label(this.headLabels, mul(unit(sub(P0, C)), R + 2), 'Humeral head', '#fff', false, 'scope');
    if (hu.hs) V._label(this.headLabels, sub(add(hu.hs.centre, mul(unit(sub(hu.hs.centre, C)), 1.5)), C), 'Hill-Sachs', '#ffd0c8', false, 'scope');
    this._setArm();
  }

  // ── arm and scope state ──
  setArm(mode, er = this.arm.er) { this.arm = { mode, er }; this._setArm(); this._clampTip(); this.v.requestRender(); }
  _setArm() {
    const K = this.s.kin;
    const M = this.arm.mode === 'side' ? [1, 0, 0, 0, 1, 0, 0, 0, 1] : poseMatrix(K, 60, this.arm.er, 0);
    const m4 = new THREE.Matrix4().set(M[0], M[1], M[2], 0, M[3], M[4], M[5], 0, M[6], M[7], M[8], 0, 0, 0, 0, 1);
    this.headPivot.quaternion.setFromRotationMatrix(m4);
    this.headPivot.position.copy(v3(add(this.C, this.D)));
    this.headPivot.updateMatrixWorld(true);
  }

  /** Point the scope from a portal at a target: posterior or anterosuperior portal. */
  /** Portal on the capsule, chosen once per portal within its anatomical zone (posterior soft spot; rotator interval
   * in front of the biceps) as the spot with a clear line of sight to the centre of the joint. */
  _portal(portal) {
    this._portals = this._portals || {};
    if (this._portals[portal]) return this._portals[portal];
    const T = add(add(this.P0, mul(this.n, 2.5)), mul(this.sup, -2));
    const zone = portal === 'as' ? { th: [10, 55], t: [0.2, 0.7], th0: 30, t00: 0.4 } : { th: [150, 195], t: [0.25, 0.7], th0: 170, t00: 0.45 };
    const objs = [this.head, this.glen, this.labrum, this.biceps, this.capsule];
    let best = null;
    for (let th = zone.th[0]; th <= zone.th[1]; th += 5) for (let t = zone.t[0]; t <= zone.t[1] + 1e-9; t += 0.05) {
      const F = this.capPoint(th * RAD, t), dir = unit(sub(T, F)), far = len(sub(T, F));
      const hit = new THREE.Raycaster(v3(add(F, mul(dir, 1))), v3(dir), 0, 200).intersectObjects(objs, false);
      const free = (hit.length ? hit[0].distance + 1 : 200) >= far - 2;
      const cost = (free ? 0 : 1000) + Math.abs(th - zone.th0) / 5 + Math.abs(t - zone.t00) * 20;
      if (!best || cost < best.cost) best = { F, cost, th, t, hitName: hit.length ? hit[0].object.name : '', hitD: hit.length ? hit[0].distance : -1, far };
    }
    this.portalInfo = { ...(this.portalInfo || {}), [portal]: { cost: best.cost, th: best.th, t: best.t, hit: best.hitName, hitD: best.hitD, far: best.far } };
    return (this._portals[portal] = best.F);
  }

  aim(portal, target, depth) {
    this.portal = portal;
    this.F = this._portal(portal);
    this.inward = unit(sub(add(this.P0, mul(this.n, 6)), this.F));
    this.psi = 0;
    let u = unit(sub(target, this.F));
    this.s0 = depth;
    // the 30-degree lens looks off the shaft: turn the shaft so that the view, not the shaft, meets the target
    for (let it = 0; it < 6; it++) {
      this.u = u; const tip = add(this.F, mul(u, this.s0)), want = unit(sub(target, tip)), have = this._viewDir();
      const ax = cross(have, want), sa = len(ax);
      if (sa < 1e-4) break;
      u = unit(mvec(rotAxis(ax, Math.asin(Math.min(1, sa))), u));
    }
    this.u = u;
    this._clampTip();
    if (this.s0 < depth - 0.5) { // the tip had to stop short: aim again from there
      for (let it = 0; it < 4; it++) {
        const tip = add(this.F, mul(this.u, this.s0)), want = unit(sub(target, tip)), have = this._viewDir();
        const ax = cross(have, want), sa = len(ax);
        if (sa < 1e-4) break;
        this.u = unit(mvec(rotAxis(ax, Math.asin(Math.min(1, sa))), this.u));
      }
      this._clampTip();
    }
    this.v.requestRender();
  }

  preset(name) {
    const hs = this.s.humerus.hs, eOf = (th) => add(mul(this.ant, Math.cos(th)), mul(this.sup, Math.sin(th)));
    if (name === 'anchor') { this.setArm('side', 0); this.aim('post', this.bicepsPts[1].toArray(), 5); }
    else if (name === 'antlab') { this.setArm('side', 0); this.aim('post', add(this.rimAt(-20 * RAD), mul(this.n, 2)), 9); }
    else if (name === 'inf') { this.setArm('side', 0); this.aim('post', add(add(this.rimAt(-Math.PI / 2), mul(this.n, 6)), mul(eOf(-Math.PI / 2), 4)), 14); }
    else if (name === 'hs') {
      this.setArm('side', 0);
      const t = hs ? add(add(hs.centre, this.D), mul(unit(sub(hs.centre, this.C)), 2)) : add(add(this.C, this.D), mul(unit(sub(this.capPoint(180 * RAD, 1), this.C)), this.R));
      this.aim('post', t, 4);
    } else if (name === 'engage') { this.setArm('aber', 90); this.aim('post', add(this.rimAt(-15 * RAD), mul(this.n, 4)), 10); }
    else if (name === 'glenoid') { this.setArm('side', 0); this.aim('as', add(this.P0, mul(this.n, 1)), 7); }
  }

  _viewDir() {
    const u = this.u, ref = Math.abs(dot(u, this.sup)) < 0.9 ? this.sup : this.ant;
    const p0 = unit(sub(ref, mul(u, dot(ref, u)))); // lens looks "up" at psi 0
    const p = mvec(rotAxis(u, this.psi * RAD), p0);
    return unit(add(mul(u, Math.cos(30 * RAD)), mul(p, Math.sin(30 * RAD))));
  }

  _clampTip() {
    if (!this.F) return;
    const ray = new THREE.Raycaster(v3(add(this.F, mul(this.u, 0.8))), v3(this.u), 0, 200);
    const hit = ray.intersectObjects([this.head, this.glen, this.labrum, this.biceps, this.capsule], false);
    const lim = hit.length ? hit[0].distance + 0.8 - 3 : 60; // the lens stays a few mm off tissue
    this.s0 = clamp(this.s0, 1.2, Math.max(1.2, lim));
  }

  // ── interaction: drag steers the scope about the portal, right-drag turns the lens, wheel advances ──
  _pointer() {
    const cv = this.v.canvas;
    let drag = null;
    this._down = (e) => {
      if (!this.active) return;
      drag = { x: e.clientX, y: e.clientY, lens: e.button === 2 || e.shiftKey };
      cv.setPointerCapture(e.pointerId); e.preventDefault();
    };
    this._move = (e) => {
      if (!this.active || !drag) return;
      const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
      drag.x = e.clientX; drag.y = e.clientY;
      if (drag.lens) this.psi = (this.psi + dx * 0.6) % 360;
      else {
        const cam = this.camera, up = v3([0, 1, 0]).applyQuaternion(cam.quaternion), right = v3([1, 0, 0]).applyQuaternion(cam.quaternion);
        let u = mvec(rotAxis(up.toArray(), -dx * 0.25 * RAD), this.u);
        u = mvec(rotAxis(right.toArray(), -dy * 0.25 * RAD), u);
        // the portal is a fulcrum in the capsule and deltoid: the shaft can swing only so far
        if (dot(unit(u), this.inward) > Math.cos(55 * RAD)) this.u = unit(u);
      }
      this._clampTip();
      this.v.requestRender();
    };
    this._up = (e) => { drag = null; try { cv.releasePointerCapture(e.pointerId); } catch { /* */ } };
    this._wheel = (e) => {
      if (!this.active) return;
      e.preventDefault();
      this.s0 -= e.deltaY * 0.02;
      this._clampTip();
      this.v.requestRender();
    };
    this._ctx = (e) => { if (this.active) e.preventDefault(); };
    cv.addEventListener('pointerdown', this._down);
    cv.addEventListener('pointermove', this._move);
    cv.addEventListener('pointerup', this._up);
    cv.addEventListener('pointercancel', this._up);
    cv.addEventListener('wheel', this._wheel, { passive: false });
    cv.addEventListener('contextmenu', this._ctx);
  }

  /** Debug: what a ray from a to b passes through. */
  probe(a, b) {
    const dir = unit(sub(b, a));
    return new THREE.Raycaster(v3(a), v3(dir), 0, 200).intersectObjects([this.head, this.glen, this.labrum, this.biceps, this.capsule], false)
      .map((h) => `${h.object.name}@${h.distance.toFixed(1)}`).join(' ') + ` | far ${len(sub(b, a)).toFixed(1)}`;
  }

  setLabels(on) { this.labelsOn = on; this.labelGroup.visible = on; this.headLabels.visible = on; this.v.requestRender(); }

  info() {
    return { distensionMm: this.dist.d, tractionMm: this.traction || 0, volumeMl: this.dist.volumeMl, strainPct: 100 * this.dist.eps, depthMm: this.s0, portal: this.portal };
  }

  render(renderer) {
    const cv = this.v.canvas, cam = this.camera;
    cam.aspect = cv.clientWidth / Math.max(1, cv.clientHeight); cam.updateProjectionMatrix();
    const tip = add(this.F, mul(this.u, this.s0)), vd = this._viewDir();
    cam.position.copy(v3(tip));
    let up = sub(this.sup, mul(vd, dot(this.sup, vd)));
    if (len(up) < 0.2) up = sub(this.ant, mul(vd, dot(this.ant, vd)));
    cam.up.copy(v3(unit(up)));
    cam.lookAt(v3(add(tip, vd)));
    this.light.position.copy(cam.position);
    // automatic gain, as on an arthroscopy camera: what the lens looks at is exposed the same near or far
    const ray = new THREE.Raycaster(v3(tip), v3(vd), 0, 200);
    const hit = ray.intersectObjects([this.head, this.glen, this.labrum, this.biceps, this.capsule], false);
    const dv = hit.length ? hit[0].distance : 25;
    this.viewHit = hit.length ? hit[0].object.name : '';
    this.light.intensity = 130 * clamp((dv / 15) ** 2, 0.04, 2.5);
    const tm = renderer.toneMapping, te = renderer.toneMappingExposure;
    renderer.toneMapping = THREE.ACESFilmicToneMapping; renderer.toneMappingExposure = 1.0;
    renderer.render(this.scene, cam);
    renderer.toneMapping = tm; renderer.toneMappingExposure = te;
  }

  dispose() {
    const cv = this.v.canvas;
    cv.removeEventListener('pointerdown', this._down);
    cv.removeEventListener('pointermove', this._move);
    cv.removeEventListener('pointerup', this._up);
    cv.removeEventListener('pointercancel', this._up);
    cv.removeEventListener('wheel', this._wheel);
    cv.removeEventListener('contextmenu', this._ctx);
    this.v.labels = this.v.labels.filter((L) => { if (L.group === 'scope') { L.el.remove(); return false; } return true; });
    this.scene.traverse((o) => { if (o.geometry) o.geometry.dispose(); if (o.material) o.material.dispose(); });
    if (this.vessels) this.vessels.dispose();
  }
}
