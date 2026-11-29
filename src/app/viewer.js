// three.js viewer: en-face glenoid (humerus removed), Hill-Sachs view, tracking animation and free 3D.
import * as THREE from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import { poseMatrix, inPatch, humCell, contactAt, isEngaged } from '../shoulder/kinematics.js';
import { sub, add, mul, dot, cross, unit, len, mvec, transpose, perpTo, RAD, DEG } from '../shoulder/vec.js';

const BONE = new THREE.Color(0xe6dccb);
const C_COVER = new THREE.Color(0x58c98a);
const C_HS = new THREE.Color(0xd8473b);
const C_HS_COVER = new THREE.Color(0xf2b84b);
const C_ENGAGE = new THREE.Color(0xff2a2a);

function v3(p) { return new THREE.Vector3(p[0], p[1], p[2]); }

function meshGeometry(m, offset = [0, 0, 0]) {
  const g = new THREE.BufferGeometry();
  const pos = new Float32Array(m.positions.length);
  for (let i = 0; i < pos.length; i += 3) { pos[i] = m.positions[i] - offset[0]; pos[i + 1] = m.positions[i + 1] - offset[1]; pos[i + 2] = m.positions[i + 2] - offset[2]; }
  g.setAttribute('position', new THREE.BufferAttribute(pos, 3));
  g.setIndex(new THREE.BufferAttribute(m.indices, 1));
  g.computeVertexNormals();
  return g;
}

function line(points, color, { width = 2, dashed = false, depthTest = false, opacity = 1 } = {}) {
  const g = new THREE.BufferGeometry().setFromPoints(points.map(v3));
  const mat = dashed
    ? new THREE.LineDashedMaterial({ color, dashSize: 1.2, gapSize: 0.8, depthTest, transparent: opacity < 1, opacity, linewidth: width })
    : new THREE.LineBasicMaterial({ color, depthTest, transparent: opacity < 1, opacity, linewidth: width });
  const l = new THREE.Line(g, mat);
  if (dashed) l.computeLineDistances();
  l.renderOrder = 10;
  return l;
}

/** Thick polyline as a flat ribbon facing direction `normal` (WebGL lines are 1 px on most platforms). */
function ribbon(points, color, widthMm, normal, { opacity = 1, depthTest = false } = {}) {
  const pos = [], idx = [];
  const nrm = unit(normal);
  for (let i = 0; i < points.length; i++) {
    const a = points[Math.max(0, i - 1)], b = points[Math.min(points.length - 1, i + 1)];
    const t = unit(sub(b, a));
    const side = mul(unit(cross(nrm, t)), widthMm / 2);
    const p = points[i];
    pos.push(...add(p, side), ...sub(p, side));
    if (i > 0) { const k = 2 * i; idx.push(k - 2, k - 1, k, k - 1, k + 1, k); }
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3));
  g.setIndex(idx);
  const m = new THREE.Mesh(g, new THREE.MeshBasicMaterial({ color, side: THREE.DoubleSide, depthTest, transparent: opacity < 1, opacity }));
  m.renderOrder = 11;
  return m;
}

export class ShoulderViewer {
  constructor(canvas, labelsEl, legendEl, engageEl) {
    this.canvas = canvas; this.labelsEl = labelsEl; this.legendEl = legendEl; this.engageEl = engageEl;
    this.renderer = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: true, preserveDrawingBuffer: true });
    this.renderer.localClippingEnabled = true;
    this.renderer.setPixelRatio(Math.min(2, window.devicePixelRatio || 1));
    this.scene = new THREE.Scene();
    this.persp = new THREE.PerspectiveCamera(35, 1, 1, 5000);
    this.ortho = new THREE.OrthographicCamera(-50, 50, 50, -50, -2000, 2000);
    this.camera = this.persp;
    this.scene.add(new THREE.HemisphereLight(0xffffff, 0x404858, 1.6));
    this.key = new THREE.DirectionalLight(0xffffff, 1.6);
    this.scene.add(this.key);
    this.controls = new OrbitControls(this.persp, canvas);
    this.controls.enableDamping = false;
    this.controls.addEventListener('change', () => this.render());
    this.labels = [];
    this.pose = { alpha: 0, gamma: 0, eta: 0 };
    this.view = 'enface';
    this.onPoseDrag = null;
    this._setupDrag();
    new ResizeObserver(() => this.resize()).observe(canvas.parentElement);
  }

  resize() {
    const el = this.canvas.parentElement;
    const w = el.clientWidth, h = el.clientHeight;
    if (!w || !h) return;
    this.renderer.setSize(w, h, false);
    this.persp.aspect = w / h; this.persp.updateProjectionMatrix();
    this._fitOrtho();
    this.render();
  }

  clear() {
    if (this.root) { this.scene.remove(this.root); this.root.traverse((o) => { if (o.geometry) o.geometry.dispose(); if (o.material) o.material.dispose(); }); }
    this.root = null;
    this.labels = [];
    this.labelsEl.innerHTML = '';
  }

  /** s: analysis result of one shoulder; pair: { comparison, isInjured } or null. */
  setShoulder(s, pair = null) {
    this.clear();
    this.s = s; this.K = s.kin; this.pair = pair;
    const C = s.head.center, gl = s.glenoid;
    this.C = C;
    const root = new THREE.Group();
    this.root = root;
    this.scene.add(root);
    // scapula
    this.scapMat = new THREE.MeshStandardMaterial({ color: BONE, roughness: 0.75, metalness: 0.0, transparent: true, opacity: 1 });
    this.scap = new THREE.Mesh(meshGeometry(s.meshes.scapula), this.scapMat);
    root.add(this.scap);
    if (s.meshes.fragments && s.meshes.fragments.indices.length) {
      this.frag = new THREE.Mesh(meshGeometry(s.meshes.fragments), new THREE.MeshStandardMaterial({ color: 0xf0a23b, roughness: 0.7 }));
      root.add(this.frag);
    }
    // humerus in a pivot group at the head centre
    this.humPivot = new THREE.Group();
    this.humPivot.position.copy(v3(C));
    root.add(this.humPivot);
    const hg = meshGeometry(s.meshes.humerus, C);
    const nv = hg.attributes.position.count;
    const colors = new Float32Array(nv * 3);
    hg.setAttribute('color', new THREE.BufferAttribute(colors, 3));
    this.humMat = new THREE.MeshStandardMaterial({ vertexColors: true, roughness: 0.7, metalness: 0.0 });
    this.hum = new THREE.Mesh(hg, this.humMat);
    this.humPivot.add(this.hum);
    // head vertices: direction from the centre and their cell of the humeral (beta, omega) grid
    const R = s.head.radius, P = hg.attributes.position.array;
    const headIdx = [], headDir = [], headCell = [], headDev = [];
    for (let i = 0; i < nv; i++) {
      const x = P[3 * i], y = P[3 * i + 1], z = P[3 * i + 2], r = Math.hypot(x, y, z);
      if (r < R - 9 || r > R + 3) continue;
      const u = [x / r, y / r, z / r];
      const q = humCell(this.K, u);
      headIdx.push(i); headDir.push(u); headCell.push(q); headDev.push(r - R);
    }
    this.head = { idx: headIdx, dir: headDir, cell: headCell, dev: headDev };
    this._buildOverlays();
    this.setView(this.view, true);
  }

  _buildOverlays() {
    const s = this.s, gl = s.glenoid, root = this.root;
    const n = gl.n;
    // --- en-face overlays (in the glenoid plane, a little lateral of the rim so they draw on top) ---
    const ef = new THREE.Group();
    const lift = (p) => add(p, mul(n, 3));
    const at = (x, y) => lift(add(add(add(gl.origin, mul(gl.ant, x)), mul(gl.sup, y)), mul(n, gl.zMean)));
    ef.add(ribbon(gl.outline.concat([gl.outline[0]]).map(([x, y]) => at(x, y)), 0xff9f1c, 0.7, n));
    // en face, structures lateral of the glenoid face (acromion, coracoid tip) are clipped away, as on a standard
    // en-face 3D reconstruction; the plane sits 4 mm lateral of the rim
    const off = dot(n, gl.origin) + gl.zMean + 4;
    this.enfaceClip = new THREE.Plane(new THREE.Vector3(-n[0], -n[1], -n[2]), off);
    if (gl.circle) {
      const [cx, cy] = gl.circle.c, R = gl.circle.r;
      const circ = [];
      for (let k = 0; k <= 120; k++) { const t = (k / 120) * 2 * Math.PI; circ.push(at(cx + R * Math.cos(t), cy + R * Math.sin(t))); }
      ef.add(ribbon(circ, 0x46c7e8, 0.55, n));
      // defect area: between the outline and the circle on the anterior side
      const pos = [], idx = [];
      const rayHit = (th) => {
        // distance from circle centre to the outline along direction th
        const dx = Math.cos(th), dy = Math.sin(th);
        let best = null;
        const O = gl.outline;
        for (let i = 0, j = O.length - 1; i < O.length; j = i++) {
          const ax = O[j][0] - cx, ay = O[j][1] - cy, bx = O[i][0] - cx, by = O[i][1] - cy;
          const ex = bx - ax, ey = by - ay, den = dx * ey - dy * ex;
          if (Math.abs(den) < 1e-9) continue;
          const t = (ax * ey - ay * ex) / den, u = (ax * dy - ay * dx) / den;
          if (t > 0 && u >= 0 && u <= 1 && (best === null || t > best)) best = t;
        }
        return best;
      };
      let k = 0;
      for (let a = -100; a <= 100; a += 1) {
        const th = a * RAD, r0 = rayHit(th);
        const ro = r0 === null ? 0 : Math.min(R, r0);
        pos.push(...at(cx + ro * Math.cos(th), cy + ro * Math.sin(th)), ...at(cx + R * Math.cos(th), cy + R * Math.sin(th)));
        if (k > 0) idx.push(2 * k - 2, 2 * k - 1, 2 * k, 2 * k - 1, 2 * k + 1, 2 * k);
        k++;
      }
      const g = new THREE.BufferGeometry();
      g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3));
      g.setIndex(idx);
      const fill = new THREE.Mesh(g, new THREE.MeshBasicMaterial({ color: 0xff4d4d, transparent: true, opacity: 0.38, side: THREE.DoubleSide, depthTest: false }));
      fill.renderOrder = 9;
      ef.add(fill);
      // D and d on the horizontal line through the centre
      ef.add(ribbon([at(cx - R, cy), at(cx + R, cy)], 0x46c7e8, 0.25, n));
      if (gl.defectWidth > 0.2) ef.add(ribbon([at(gl.xa, cy), at(cx + R, cy)], 0xff5a4f, 0.8, n));
      this._label(ef, at(cx, cy + 2.2), `D ${gl.D.toFixed(1)} mm`, '#7fe0f5');
      if (gl.defectWidth > 0.2) this._label(ef, at(cx + R + 4.5, cy - 2), `d ${gl.defectWidth.toFixed(1)} mm`, '#ff8a80');
      this._label(ef, at(cx, gl.yMin - 4), `Bone loss ${gl.boneLossWidthPct.toFixed(1)}% (width) · ${gl.boneLossAreaPct.toFixed(1)}% (area)`, '#ffffff', true);
    }
    // anatomical directions
    this._label(ef, at(gl.xMax + 9, 0), 'A', '#9aa6b4');
    this._label(ef, at(gl.xMin - 9, 0), 'P', '#9aa6b4');
    this._label(ef, at(0, gl.yMax + 6), 'S', '#9aa6b4');
    // contralateral outline (registered)
    const cmp = this.pair && this.pair.comparison;
    if (cmp && this.pair.isInjured && cmp.registeredOutline) {
      const pts = cmp.registeredOutline.concat([cmp.registeredOutline[0]]).map(([x, y]) => at(x, y));
      const l = line(pts, 0x7dffa8, { dashed: true });
      ef.add(l);
    }
    ef.visible = false;
    root.add(ef);
    this.efGroup = ef;
    // --- Hill-Sachs overlays (humerus frame; attached to the pivot so they move with it) ---
    const hsG = new THREE.Group();
    const hs = s.humerus.hs, K = this.K, C = this.C, R = s.head.radius;
    if (hs && hs.hsiRow) {
      const H = K.hum;
      const dirOf = (beta, omega) => unit(add(mul(H.up, Math.cos(beta * RAD)), add(mul(H.b1, Math.sin(beta * RAD) * Math.cos(omega * RAD)), mul(H.b2, Math.sin(beta * RAD) * Math.sin(omega * RAD)))));
      const row = hs.hsiRow, sb = Math.sin(row.beta * RAD);
      const arc = (w0, w1, rr) => { const pts = []; const nn = Math.max(2, Math.ceil(Math.abs(w1 - w0))); for (let k = 0; k <= nn; k++) pts.push(mul(dirOf(row.beta, w0 + ((w1 - w0) * k) / nn), rr)); return pts; };
      const nrm = mul(dirOf(row.beta, (row.medial + row.footprint) / 2), 1);
      hsG.add(ribbon(arc(row.footprint, row.medial, R + 1.2), 0xffd54f, 0.7, nrm));
      // footprint tick and track margin tick
      const tick = (w, col) => ribbon([mul(dirOf(row.beta - 5, w), R + 1.2), mul(dirOf(row.beta + 5, w), R + 1.2)], col, 0.7, nrm);
      hsG.add(tick(row.footprint, 0x46c7e8));
      hsG.add(tick(row.medial, 0xffd54f));
      const GT = s.track.GT;
      if (Number.isFinite(GT)) {
        const wT = row.footprint + (GT / (R * sb)) * DEG;
        hsG.add(tick(wT, 0x58c98a));
        this._label(hsG, mul(dirOf(row.beta + 14, wT + 4), R + 2), `track margin (GT ${GT.toFixed(1)} mm)`, '#7ee2a8', false, true);
      }
      this._label(hsG, mul(dirOf(row.beta - 12, (row.medial + row.footprint) / 2), R + 2), `HSI ${hs.hsiMm.toFixed(1)} mm`, '#ffe082', true, true);
      this._label(hsG, mul(dirOf(row.beta + 14, row.footprint - 4), R + 2), 'cuff footprint', '#7fe0f5', false, true);
    }
    hsG.visible = false;
    this.humPivot.add(hsG);
    this.hsGroup = hsG;
    // --- tracking overlays: anterior glenoid rim ---
    const rimPts = (gl.antRim || []).map((u) => add(C, mul(u, R + 2.2)));
    this.rimLine = rimPts.length > 1 ? ribbon(rimPts, 0xffe14d, 0.9, n, { depthTest: false }) : null;
    if (this.rimLine) { this.rimLine.visible = false; root.add(this.rimLine); }
    // whole rim, projected onto a sphere just outside the head (glenoid's-eye view)
    const rim3 = (gl.rim3 || []).map((p) => add(C, mul(unit(sub(p, C)), R + 1.6)));
    this.fullRim = rim3.length > 2 ? ribbon(rim3.concat([rim3[0]]), 0x7fe0f5, 0.6, n, { depthTest: false }) : null;
    if (this.fullRim) { this.fullRim.visible = false; root.add(this.fullRim); }
  }

  _label(parent, p, text, color = '#fff', big = false, local = false) {
    const el = document.createElement('div');
    el.className = 'lbl' + (big ? ' big' : '');
    el.textContent = text;
    el.style.color = color;
    this.labelsEl.appendChild(el);
    const anchor = new THREE.Object3D();
    anchor.position.copy(v3(p));
    parent.add(anchor);
    this.labels.push({ el, anchor, parent });
  }

  _placeLabels() {
    const w = this.canvas.clientWidth, h = this.canvas.clientHeight;
    const v = new THREE.Vector3();
    for (const L of this.labels) {
      let vis = true, o = L.anchor;
      while (o) { if (!o.visible) { vis = false; break; } o = o.parent; }
      if (!vis) { L.el.style.display = 'none'; continue; }
      L.anchor.getWorldPosition(v);
      v.project(this.camera);
      if (v.z > 1) { L.el.style.display = 'none'; continue; }
      L.el.style.display = '';
      L.el.style.left = `${((v.x + 1) / 2) * w}px`;
      L.el.style.top = `${((1 - v.y) / 2) * h}px`;
    }
  }

  _fitOrtho() {
    const el = this.canvas.parentElement;
    const asp = el.clientWidth / Math.max(1, el.clientHeight);
    const half = this.orthoHalf || 30;
    this.ortho.left = -half * asp; this.ortho.right = half * asp; this.ortho.top = half; this.ortho.bottom = -half;
    this.ortho.updateProjectionMatrix();
  }

  setView(view, reset = false) {
    this.view = view;
    if (!this.s) return;
    const s = this.s, gl = s.glenoid, C = this.C;
    this.efGroup.visible = view === 'enface';
    this.hsGroup.visible = view === 'hs';
    if (this.rimLine) this.rimLine.visible = view === 'track';
    const eye = view === 'track' && this.eye;
    if (this.fullRim) this.fullRim.visible = eye;
    this.hum.visible = view !== 'enface';
    this.scap.visible = view !== 'hs' && !eye;
    if (this.frag) this.frag.visible = view !== 'hs';
    this.scapMat.opacity = view === 'track' ? 0.62 : 1;
    this.scapMat.clippingPlanes = view === 'enface' && this.enfaceClip ? [this.enfaceClip] : [];
    this.scapMat.needsUpdate = true;
    this.scapMat.depthWrite = view !== 'track';
    this.controls.object = view === 'enface' || view === 'hs' || eye ? this.ortho : this.persp;
    this.camera = this.controls.object;
    if (view === 'enface') {
      const c = gl.circle ? add(add(gl.origin, mul(gl.ant, gl.circle.c[0])), mul(gl.sup, gl.circle.c[1] + 4)) : gl.origin;
      this._look(c, gl.n, gl.sup, 240);
      this.orthoHalf = 30;
      this.setPose(0, 0, 0, true);
    } else if (view === 'hs') {
      this.setPose(null);
      const hs = s.humerus.hs;
      const H = this.K.hum;
      // posterior view of the humerus (as for the HSI on 3D CT), centred on the lesion
      const target = hs ? hs.centre : add(C, mul(H.b2, s.head.radius));
      this._look(target, H.b2, H.up, 240);
      this.orthoHalf = 34;
    } else if (view === 'track' && eye) {
      // glenoid's-eye view: from medial, through the (hidden) glenoid, looking at the humeral head
      this._look(C, mul(gl.n, -1), gl.sup, 240);
      this.orthoHalf = 30;
      this.setPose(this.pose.alpha, this.pose.gamma, this.pose.eta, true);
    } else if (view === 'track') {
      // from above (as an axial view in abduction-external rotation), a little posterior and lateral
      const dir = unit(add(add(mul(gl.n, 0.25), mul([0, 1, 0], 0.45)), [0, 0, 1]));
      if (reset || !this._trackCam) this._look(add(C, mul(gl.n, -8)), dir, [0, -1, 0], 230);
      this._trackCam = true;
      this.setPose(this.pose.alpha, this.pose.gamma, this.pose.eta, true);
    } else {
      this.setPose(null);
      this._look(add(C, mul(gl.n, -15)), unit(add(gl.n, mul(gl.ant, 0.6))), [0, 0, 1], 330);
    }
    this._fitOrtho();
    this._legend();
    this.render();
  }

  setEye(on) { this.eye = !!on; this._trackCam = false; this.setView(this.view, true); }

  _look(target, dir, up, dist) {
    const cam = this.camera;
    cam.position.copy(v3(add(target, mul(unit(dir), dist))));
    cam.up.copy(v3(up));
    this.controls.target.copy(v3(target));
    cam.lookAt(this.controls.target);
    this.controls.update();
  }

  /** Set a pose (alpha GH abduction, gamma ER, eta horizontal extension), or null = as scanned. */
  setPose(alpha, gamma = 0, eta = 0, silent = false) {
    if (!this.s) return;
    let M;
    if (alpha === null) M = [1, 0, 0, 0, 1, 0, 0, 0, 1];
    else { this.pose = { alpha, gamma, eta }; M = poseMatrix(this.K, alpha, gamma, eta); }
    this.M = M;
    const m4 = new THREE.Matrix4().set(M[0], M[1], M[2], 0, M[3], M[4], M[5], 0, M[6], M[7], M[8], 0, 0, 0, 0, 1);
    this.humPivot.quaternion.setFromRotationMatrix(m4);
    this._colourHumerus();
    if (!silent) this.render();
  }

  _colourHumerus() {
    const col = this.hum.geometry.attributes.color;
    const a = col.array;
    for (let i = 0; i < a.length; i += 3) { a[i] = BONE.r; a[i + 1] = BONE.g; a[i + 2] = BONE.b; }
    const K = this.K, hd = this.head, view = this.view;
    const tmp = new THREE.Color();
    let engaged = null;
    if (view === 'track' && this.s.humerus.hs) {
      const c = contactAt(K, this.M);
      engaged = { ...c, on: isEngaged(c, this.s.humerus.hs) };
    }
    for (let k = 0; k < hd.idx.length; k++) {
      const i = hd.idx[k], q = hd.cell[k];
      const isHS = q >= 0 && K.hsMask[q] === 1;
      if (view === 'hs' || view === 'free') {
        if (q < 0) continue;
        const dv = K.dev[q];
        if (isHS) tmp.copy(C_HS).lerp(new THREE.Color(0x7a1020), Math.min(1, Math.max(0, (-dv - 1) / 6)));
        else if (dv < -1.2 && view === 'hs') tmp.copy(BONE).lerp(new THREE.Color(0x6f8fb8), 0.35);
        else continue;
      } else if (view === 'track') {
        const covered = inPatch(K.patch, mvec(this.M, hd.dir[k]));
        if (isHS) tmp.copy(covered ? C_HS_COVER : C_HS);
        else if (covered) tmp.copy(BONE).lerp(C_COVER, 0.65);
        else continue;
        if (isHS && engaged && engaged.on) tmp.lerp(C_ENGAGE, 0.6);
      } else continue;
      a[3 * i] = tmp.r; a[3 * i + 1] = tmp.g; a[3 * i + 2] = tmp.b;
    }
    col.needsUpdate = true;
    if (this.rimLine) this.rimLine.material.color.set(engaged && engaged.on ? 0xff2a2a : 0xffe14d);
    if (this.engageEl) {
      if (view === 'track' && engaged) {
        this.engageEl.hidden = false;
        const p = this.pose;
        const beyond = p.gamma > this.K.erMax + 0.5 && p.alpha >= 45;
        this.engageEl.className = 'engage ' + (engaged.on ? 'bad' : 'good');
        this.engageEl.textContent = engaged.on
          ? `Engaging: anterior rim over ${engaged.engagedLen.toFixed(0)} mm of the lesion${beyond ? ' (beyond the end of the track)' : ''}`
          : engaged.engagedLen > 0.5 ? `Rim over the lesion edge (${engaged.engagedLen.toFixed(0)} mm) — not engaging` : 'Not engaging';
      } else this.engageEl.hidden = true;
    }
    this.lastEngaged = engaged;
  }

  _legend() {
    const L = this.legendEl;
    const row = (c, t) => `<div><i data-c="${c}"></i>${t}</div>`;
    if (this.view === 'enface') L.innerHTML = row('#ff9f1c', 'glenoid rim (en face, humerus removed)') + row('#46c7e8', 'best-fit circle (inferior glenoid)') + row('#ff4d4d', 'missing bone (anterior)') + (this.pair && this.pair.isInjured ? row('#7dffa8', 'other side, superimposed') : '');
    else if (this.view === 'hs') L.innerHTML = row('#d8473b', 'Hill-Sachs lesion (below the head sphere)') + row('#ffd54f', 'Hill-Sachs interval') + row('#46c7e8', 'medial margin of the cuff footprint') + row('#58c98a', 'medial margin of the glenoid track');
    else if (this.view === 'track') L.innerHTML = row('#9fd9b4', 'humeral head under the glenoid') + row('#d8473b', 'Hill-Sachs, uncovered') + row('#f2b84b', 'Hill-Sachs under the glenoid') + row('#ffe14d', 'anterior glenoid rim (red = engaging)');
    else L.innerHTML = row('#d8473b', 'Hill-Sachs lesion') + (this.frag ? row('#f0a23b', 'separate fragment near the anterior rim') : '');
    L.querySelectorAll('i[data-c]').forEach((i) => { i.style.background = i.dataset.c; });
  }

  _setupDrag() {
    const ray = new THREE.Raycaster();
    let drag = null;
    const ndc = (e) => { const r = this.canvas.getBoundingClientRect(); return new THREE.Vector2(((e.clientX - r.left) / r.width) * 2 - 1, -((e.clientY - r.top) / r.height) * 2 + 1); };
    this.canvas.addEventListener('pointerdown', (e) => {
      if (this.view !== 'track' || !this.hum) return;
      ray.setFromCamera(ndc(e), this.camera);
      const hit = ray.intersectObject(this.hum, false);
      if (!hit.length) return;
      drag = { x: e.clientX, y: e.clientY, pose: { ...this.pose } };
      this.controls.enabled = false;
      this.canvas.setPointerCapture(e.pointerId);
      e.preventDefault();
    }, true);
    this.canvas.addEventListener('pointermove', (e) => {
      if (!drag) return;
      const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
      const elev = Math.max(0, Math.min(150, drag.pose.alpha * 1.5 - dy * 0.5));
      const er = Math.max(-60, Math.min(150, drag.pose.gamma + dx * 0.5));
      if (this.onPoseDrag) this.onPoseDrag(elev / 1.5, er, drag.pose.eta);
    });
    const end = (e) => { if (drag) { drag = null; this.controls.enabled = true; try { this.canvas.releasePointerCapture(e.pointerId); } catch { /* */ } } };
    this.canvas.addEventListener('pointerup', end);
    this.canvas.addEventListener('pointercancel', end);
  }

  render() {
    if (!this.renderer) return;
    this.key.position.copy(this.camera.position);
    this.renderer.render(this.scene, this.camera);
    this._placeLabels();
  }

  snapshot() { this.render(); return this.canvas.toDataURL('image/png'); }
}
