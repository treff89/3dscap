// three.js viewer: en-face glenoid (humerus removed, adjustable best-fit circle), Hill-Sachs view, live glenoid-track
// simulation, free 3D and posterior-instability morphology.
//
// Mouse (as in 3dbones): left-drag turns the view about the structure of interest, right-drag pans, the wheel zooms
// towards the cursor, double-click re-centres on the point under the cursor. In the Tracking and 3D views, dragging
// the humerus moves the arm so that the grabbed point follows the cursor. In the en-face view the best-fit circle's
// centre and edge can be dragged.
import * as THREE from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import { poseMatrix, inPatch, humCell, contactAt, isEngaged } from '../shoulder/kinematics.js';
import { sub, add, mul, dot, cross, unit, len, mvec, transpose, RAD, DEG } from '../shoulder/vec.js';
import { ArthroScope } from './scope.js';
import { genericGraftMesh } from '../shoulder/latarjet.js';

const BONE = new THREE.Color(0xe6dccb);
const C_COVER = new THREE.Color(0x3fcf7f);
const C_TRACK = new THREE.Color(0x8fd9a8);
const C_HS = new THREE.Color(0xd8473b);
const C_HS_IN = new THREE.Color(0xf2b84b);
const C_ENGAGE = new THREE.Color(0xff1f1f);
const C_RHS = new THREE.Color(0xb06ee8);
const C_GRAFT = new THREE.Color(0x5fb6e8);
const Z = [0, 0, 1];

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

function line(points, color, { dashed = false, depthTest = false, opacity = 1 } = {}) {
  const g = new THREE.BufferGeometry().setFromPoints(points.map(v3));
  const mat = dashed
    ? new THREE.LineDashedMaterial({ color, dashSize: 1.2, gapSize: 0.8, depthTest, transparent: true, opacity })
    : new THREE.LineBasicMaterial({ color, depthTest, transparent: true, opacity });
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
  const m = new THREE.Mesh(g, new THREE.MeshBasicMaterial({ color, side: THREE.DoubleSide, depthTest, depthWrite: false, transparent: true, opacity }));
  m.renderOrder = 11;
  return m;
}

function disc(p, normal, r, color) {
  const g = new THREE.CircleGeometry(r, 28);
  const m = new THREE.Mesh(g, new THREE.MeshBasicMaterial({ color, depthTest: false, depthWrite: false, transparent: true, side: THREE.DoubleSide }));
  m.position.copy(v3(p));
  m.lookAt(v3(add(p, normal)));
  m.renderOrder = 12;
  return m;
}

const fmt = (v, d = 1) => (Number.isFinite(v) ? v.toFixed(d) : '—');

export class ShoulderViewer {
  /** els: { canvas, labels, legend, hud } */
  constructor(els) {
    this.canvas = els.canvas; this.labelsEl = els.labels; this.legendEl = els.legend; this.hudEl = els.hud;
    const canvas = this.canvas;
    this.renderer = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: true, preserveDrawingBuffer: true });
    this.renderer.localClippingEnabled = true;
    this.renderer.setPixelRatio(Math.min(2, window.devicePixelRatio || 1));
    this.scene = new THREE.Scene();
    this.persp = new THREE.PerspectiveCamera(30, 1, 1, 5000);
    this.ortho = new THREE.OrthographicCamera(-50, 50, 50, -50, -3000, 3000);
    this.camera = this.persp;
    this.scene.add(new THREE.HemisphereLight(0xffffff, 0x404858, 1.6));
    this.key = new THREE.DirectionalLight(0xffffff, 1.6);
    this.scene.add(this.key);
    // leader lines for call-outs
    this.svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
    this.svg.setAttribute('class', 'leaders');
    this.labelsEl.appendChild(this.svg);
    this.labels = [];
    this.pose = { alpha: 0, gamma: 0, eta: 0 };
    this.view = 'track';
    this.latCam = 'front';
    this.onPoseDrag = null;
    this.onCircleEdit = null;
    this.onUserInteract = null;
    this.trackInfo = null;
    this.needsRender = true;
    // graft adjustment handles (Latarjet): take the drag before the orbit controls and the arm drag
    this.gizmo = new THREE.Group();
    this.gizmo.matrixAutoUpdate = false;
    this.scene.add(this.gizmo);
    this._giz = null;
    this.onGizmoDrag = null; this.onGizmoCommit = null;
    canvas.addEventListener('pointerdown', (e) => this._gizDown(e), { capture: true });
    canvas.addEventListener('pointermove', (e) => this._gizMove(e), { capture: true });
    canvas.addEventListener('pointerup', (e) => this._gizUp(e), { capture: true });
    canvas.addEventListener('pointercancel', (e) => this._gizUp(e, true), { capture: true });
    this._setupPointer();
    new ResizeObserver(() => this.resize()).observe(canvas.parentElement);
    const loop = () => {
      requestAnimationFrame(loop);
      const moved = this.controls ? this.controls.update() : false;
      if (moved || this.needsRender) { this.needsRender = false; this._render(); }
    };
    requestAnimationFrame(loop);
  }

  requestRender() { this.needsRender = true; }

  resize() {
    const el = this.canvas.parentElement;
    const w = el.clientWidth, h = el.clientHeight;
    if (!w || !h) return;
    this.renderer.setSize(w, h, false);
    this.persp.aspect = w / h; this.persp.updateProjectionMatrix();
    this._fitOrtho();
    this.requestRender();
  }

  clear() {
    if (this._giz) this.setGizmo(null);
    if (this.scope) { this.scope.dispose(); this.scope = null; }
    if (this.root) { this.scene.remove(this.root); this.root.traverse((o) => { if (o.geometry) o.geometry.dispose(); if (o.material) o.material.dispose(); }); }
    this.root = null;
    for (const L of this.labels) L.el.remove();
    this.labels = [];
    this.svg.innerHTML = '';
  }

  /** s: analysis result of one shoulder; pair: { comparison, isInjured } or null. */
  setShoulder(s, pair = null) {
    this.clear();
    this.s = s; this.K = s.kin; this.pair = pair;
    const C = s.head.center;
    this.C = C;
    const root = new THREE.Group();
    this.root = root;
    this.scene.add(root);
    this.scapMat = new THREE.MeshStandardMaterial({ color: BONE, roughness: 0.75, metalness: 0.0, transparent: true, opacity: 1, side: THREE.DoubleSide });
    const sgeo = meshGeometry(s.meshes.scapula);
    this.scap = new THREE.Mesh(sgeo, this.scapMat);
    root.add(this.scap);
    this._colourStepOff();
    if (s.meshes.fragments && s.meshes.fragments.indices.length) {
      this.frag = new THREE.Mesh(meshGeometry(s.meshes.fragments), new THREE.MeshStandardMaterial({ color: 0xf0a23b, roughness: 0.7 }));
      root.add(this.frag);
    } else this.frag = null;
    // humerus in a pivot group at the head centre
    this.humPivot = new THREE.Group();
    this.humPivot.position.copy(v3(C));
    root.add(this.humPivot);
    const hg = meshGeometry(s.meshes.humerus, C);
    const nv = hg.attributes.position.count;
    hg.setAttribute('color', new THREE.BufferAttribute(new Float32Array(nv * 3), 3));
    this.humMat = new THREE.MeshStandardMaterial({ vertexColors: true, roughness: 0.7, metalness: 0.0 });
    this.hum = new THREE.Mesh(hg, this.humMat);
    this.humPivot.add(this.hum);
    // head vertices: direction from the centre and their cell of the humeral (beta, omega) grid
    const R = s.head.radius, P = hg.attributes.position.array;
    const headIdx = [], headDir = [], headCell = [];
    for (let i = 0; i < nv; i++) {
      const x = P[3 * i], y = P[3 * i + 1], z = P[3 * i + 2], r = Math.hypot(x, y, z);
      if (r < R - 12 || r > R + 3) continue;
      const u = [x / r, y / r, z / r];
      headIdx.push(i); headDir.push(u); headCell.push(humCell(this.K, u));
    }
    this.head = { idx: headIdx, dir: headDir, cell: headCell, track: null };
    this._computeTrackBand();
    this._buildEnface();
    this._buildHumeralOverlays();
    this._buildTrackOverlays();
    this._buildPosterior();
    this._buildLatarjet();
    this.setView(this.view, true);
  }

  /** Latarjet simulation: scapula without the graft, the graft (placed by setLatarjet), its ghost at the coracoid. */
  _buildLatarjet() {
    const s = this.s, m = s.meshes;
    const g = new THREE.Group();
    g.visible = false;
    this.latGroup = g;
    this.root.add(g);
    this.latMat = new THREE.MeshStandardMaterial({ color: BONE, roughness: 0.75, metalness: 0, transparent: true, opacity: 1, side: THREE.DoubleSide });
    this.latCut = m.scapulaCut && m.scapulaCut.indices.length ? new THREE.Mesh(meshGeometry(m.scapulaCut), this.latMat) : null;
    if (this.latCut) g.add(this.latCut);
    const own = m.graft && m.graft.indices.length;
    const gm = own ? m.graft : genericGraftMesh();
    this.graftMat = new THREE.MeshStandardMaterial({ color: C_GRAFT, roughness: 0.6, metalness: 0 });
    this.graft = new THREE.Mesh(meshGeometry(gm), this.graftMat);
    this.graft.matrixAutoUpdate = false;
    g.add(this.graft);
    // where it comes from: the graft at the coracoid, highlighted (before) or as a faint ghost (after)
    this.graftGhostMat = new THREE.MeshStandardMaterial({ color: C_GRAFT, roughness: 0.6, transparent: true, opacity: 0.25, depthWrite: false, polygonOffset: true, polygonOffsetFactor: -2, polygonOffsetUnits: -2 });
    this.graftGhost = own ? new THREE.Mesh(meshGeometry(gm), this.graftGhostMat) : null;
    if (this.graftGhost) g.add(this.graftGhost);
    this.latRim = null;
    this.latAfter = false;
    // two 4.0 mm cannulated screws (rebuilt by setLatarjet); always drawn on top-ish so they read through bone
    this.screwMat = new THREE.MeshStandardMaterial({ color: 0xc9ced6, roughness: 0.35, metalness: 0.6 });
    this.screwGroup = new THREE.Group();
    this.screwGroup.matrixAutoUpdate = false;
    g.add(this.screwGroup);
  }

  _buildScrews(screws) {
    const sg = this.screwGroup;
    for (const c of [...sg.children]) { sg.remove(c); c.geometry.dispose(); }
    for (const q of screws || []) {
      const d = sub(q.tip, q.head), L = len(d);
      if (!(L > 5)) continue;
      const u = mul(d, 1 / L);
      const shaft = new THREE.Mesh(new THREE.CylinderGeometry(2, 2, L, 16), this.screwMat);
      const head = new THREE.Mesh(new THREE.CylinderGeometry(3.5, 3.5, 2.5, 20), this.screwMat);
      const qn = new THREE.Quaternion().setFromUnitVectors(new THREE.Vector3(0, 1, 0), new THREE.Vector3(...u));
      shaft.quaternion.copy(qn); head.quaternion.copy(qn);
      shaft.position.set(...add(q.head, mul(u, L / 2)));
      head.position.set(...add(q.head, mul(u, -1.25)));
      sg.add(shaft, head);
    }
  }

  /** sim: simulateLatarjet() result; after: show the reconstruction (true) or the shoulder as it is (false). */
  setLatarjet(sim, after) {
    this.latSim = sim; this.latAfter = !!after;
    if (!this.latGroup) return;
    const { R, c0, T } = sim.plan;
    // world = R (p - c0) + T
    const t = sub(T, [R[0] * c0[0] + R[1] * c0[1] + R[2] * c0[2], R[3] * c0[0] + R[4] * c0[1] + R[5] * c0[2], R[6] * c0[0] + R[7] * c0[1] + R[8] * c0[2]]);
    this.graft.matrix.set(R[0], R[1], R[2], t[0], R[3], R[4], R[5], t[1], R[6], R[7], R[8], t[2], 0, 0, 0, 1);
    this.graft.matrixWorldNeedsUpdate = true;
    this.screwGroup.matrix.identity(); this.screwGroup.matrixWorldNeedsUpdate = true;
    this._buildScrews(sim.plan.screws);
    this._latGizmo();
    if (this.latRim) { this.latGroup.remove(this.latRim); this.latRim.geometry.dispose(); this.latRim.material.dispose(); }
    const C = this.C, Rh = this.s.head.radius;
    const rim = (after ? sim.kinPost.antRimDrawn : this.s.kin.antRim) || [];
    this.latRim = rim.length > 1 ? ribbon(rim.map((u) => add(C, mul(u, Rh + 2.2))), 0xffe14d, 0.9, this.s.glenoid.n, { depthTest: false }) : null;
    if (this.latRim) this.latGroup.add(this.latRim);
    if (this.view === 'latarjet') { this.K = after ? sim.kinPost : this.s.kin; this._applyVisibility(); this._colourHumerus(); this._hud(); }
    this.requestRender();
  }

  /** The graft's 6-axis handles: shown on the graft after the Latarjet, in the glenoid's frame. */
  _latGizmo() {
    const sim = this.latSim, gl = this.s && this.s.glenoid;
    if (!sim || !this.latAfter || this.view !== 'latarjet' || !gl) { if (this._giz) this.setGizmo(null); return; }
    const X = 0xe5484d, Y = 0x30a46c, Z = 0x3e8ef7;
    this.setGizmo({
      pivot: sim.plan.pivot,
      targets: [this.graft, this.screwGroup],
      handles: [
        { id: 'dx', type: 'move', dir: gl.ant, color: X }, { id: 'dy', type: 'move', dir: gl.sup, color: Y }, { id: 'dz', type: 'move', dir: gl.n, color: Z },
        { id: 'rx', type: 'turn', dir: gl.ant, color: X }, { id: 'ry', type: 'turn', dir: gl.sup, color: Y }, { id: 'rz', type: 'turn', dir: gl.n, color: Z },
      ],
    });
  }

  /** Stepped-off (malunited) rim fragment: scapula vertices over its en-face footprint, coloured like a fragment. */
  _colourStepOff() {
    const gl = this.s.glenoid, so = gl.stepOff, geo = this.scap.geometry;
    if (!so || !so.cells || !so.cells.length) { this.scapMat.vertexColors = false; this.scapMat.color = BONE; return; }
    const set = new Set(so.cells.map(([x, y]) => x + ':' + y));
    const P = geo.attributes.position.array, nv = P.length / 3, col = new Float32Array(nv * 3);
    const FR = new THREE.Color(0xf0a23b);
    for (let v = 0; v < nv; v++) {
      const d = [P[3 * v] - gl.origin[0], P[3 * v + 1] - gl.origin[1], P[3 * v + 2] - gl.origin[2]];
      const x = dot(d, gl.ant), y = dot(d, gl.sup), z = dot(d, gl.n);
      const hit = z > gl.zMean - 9 && z < gl.zMean + 4 && set.has(Math.round(x) + ':' + Math.round(y));
      const c = hit ? FR : BONE;
      col[3 * v] = c.r; col[3 * v + 1] = c.g; col[3 * v + 2] = c.b;
    }
    geo.setAttribute('color', new THREE.BufferAttribute(col, 3));
    this.scapMat.vertexColors = true; this.scapMat.color = new THREE.Color(0xffffff); this.scapMat.needsUpdate = true;
  }

  /** Called by the page after the surgeon edits the circle: new glenoid measures + recomputed track/kinematics. */
  updateGlenoid(s) {
    this.s = s; this.K = s.kin;
    for (const g of [this.efGroup, this.hsGroup, this.rimLine, this.fullRim]) if (g) { g.parent && g.parent.remove(g); }
    this.labels = this.labels.filter((L) => { const keep = L.group !== 'ef' && L.group !== 'hs' && L.group !== 'callout'; if (!keep) L.el.remove(); return keep; });
    this.svg.innerHTML = '';
    if (this.scope) { this.scope.dispose(); this.scope = null; }
    this._computeTrackBand();
    this._buildEnface();
    this._buildHumeralOverlays();
    this._buildTrackOverlays();
    this._applyVisibility();
    this._colourHumerus();
    this.requestRender();
  }

  setTrackInfo(info) { this.trackInfo = info; this._hud(); this._updateCallout(); }

  // ───────────── overlays ─────────────
  _computeTrackBand() {
    // glenoid track: the part of the head the glenoid covers at 90 deg of arm elevation (60 deg glenohumeral
    // abduction) over the whole range of external rotation up to the end of the track (Yamamoto 2007)
    const K = this.K, hd = this.head;
    const poses = [];
    for (let g = 0; g <= K.erMax + 0.01; g += 4) poses.push(poseMatrix(K, 60, g, 0));
    hd.track = hd.dir.map((u) => poses.some((M) => inPatch(K.patch, mvec(M, u))));
  }

  _buildEnface() {
    const s = this.s, gl = s.glenoid, root = this.root;
    const n = gl.n;
    const ef = new THREE.Group();
    const lift = (p) => add(p, mul(n, 3));
    const at = (x, y) => lift(add(add(add(gl.origin, mul(gl.ant, x)), mul(gl.sup, y)), mul(n, gl.zMean)));
    this.efAt = at;
    ef.add(ribbon(gl.outline.concat([gl.outline[0]]).map(([x, y]) => at(x, y)), 0xff9f1c, 0.7, n));
    // structures lateral of the glenoid face (acromion, coracoid tip) are clipped away, as on a standard en-face 3D
    // reconstruction; the plane sits 4 mm lateral of the rim
    const off = dot(n, gl.origin) + gl.zMean + 4;
    this.enfaceClip = new THREE.Plane(new THREE.Vector3(-n[0], -n[1], -n[2]), off);
    if (gl.circle) {
      const [cx, cy] = gl.circle.c, R = gl.circle.r;
      const circ = [];
      for (let k = 0; k <= 120; k++) { const t = (k / 120) * 2 * Math.PI; circ.push(at(cx + R * Math.cos(t), cy + R * Math.sin(t))); }
      ef.add(ribbon(circ, gl.circle.manual ? 0xb388ff : 0x46c7e8, 0.55, n));
      // missing bone: between the outline and the circle on the anterior side
      const pos = [], idx = [];
      const rayHit = (th) => {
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
      ef.add(ribbon([at(cx - R, cy), at(cx + R, cy)], 0x46c7e8, 0.25, n));
      if (gl.defectWidth > 0.2) ef.add(ribbon([at(gl.xa, cy), at(cx + R, cy)], 0xff5a4f, 0.8, n));
      // drag handles: centre and edge (posterior, where the circle should follow the rim)
      this.hCentre = disc(at(cx, cy), n, 1.1, 0xffffff);
      this.hEdge = disc(at(cx - R, cy), n, 1.0, 0xffffff);
      ef.add(this.hCentre, this.hEdge);
      this._label(ef, at(cx, cy + 2.4), `D ${fmt(gl.D)} mm`, '#7fe0f5', false, 'ef');
      if (gl.defectWidth > 0.2) this._label(ef, at(cx + R + 4.5, cy - 2), `d ${fmt(gl.defectWidth)} mm`, '#ff8a80', false, 'ef');
      this._label(ef, at(cx, gl.yMin - 4), `Bone loss ${fmt(gl.boneLossWidthPct)}% (width) · ${fmt(gl.boneLossAreaPct)}% (area)${gl.circle.manual ? ' · circle set by hand' : ''}`, '#ffffff', true, 'ef');
    }
    if (gl.stepOff && gl.stepOff.centre) {
      const c = gl.stepOff.centre;
      this._label(ef, at(c[0] + 6, c[1]), `stepped-off fragment (${fmt(gl.stepOff.meanSinkMm)} mm below the concavity) — counted as bone loss`, '#f0a23b', false, 'ef');
    }
    this._label(ef, at(gl.xMax + 9, 0), 'A', '#9aa6b4', false, 'ef');
    this._label(ef, at(gl.xMin - 9, 0), 'P', '#9aa6b4', false, 'ef');
    this._label(ef, at(0, gl.yMax + 6), 'S', '#9aa6b4', false, 'ef');
    const cmp = this.pair && this.pair.comparison;
    if (cmp && this.pair.isInjured && cmp.registeredOutline) {
      ef.add(line(cmp.registeredOutline.concat([cmp.registeredOutline[0]]).map(([x, y]) => at(x, y)), 0x7dffa8, { dashed: true }));
    }
    root.add(ef);
    this.efGroup = ef;
  }

  _hsDirOf() {
    const H = this.K.hum;
    return (beta, omega) => unit(add(mul(H.up, Math.cos(beta * RAD)), add(mul(H.b1, Math.sin(beta * RAD) * Math.cos(omega * RAD)), mul(H.b2, Math.sin(beta * RAD) * Math.sin(omega * RAD)))));
  }

  _buildHumeralOverlays() {
    // Hill-Sachs interval and track margin (humerus frame; attached to the pivot so they move with the arm)
    const s = this.s;
    const hsG = new THREE.Group();
    const hs = s.humerus.hs, R = s.head.radius;
    if (hs && hs.hsiRow) {
      const dirOf = this._hsDirOf();
      const row = hs.hsiRow, sb = Math.sin(row.beta * RAD);
      const arc = (w0, w1, rr) => { const pts = []; const nn = Math.max(2, Math.ceil(Math.abs(w1 - w0))); for (let k = 0; k <= nn; k++) pts.push(mul(dirOf(row.beta, w0 + ((w1 - w0) * k) / nn), rr)); return pts; };
      const nrm = dirOf(row.beta, (row.medial + row.footprint) / 2);
      hsG.add(ribbon(arc(row.footprint, row.medial, R + 1.2), 0xffd54f, 0.7, nrm));
      const tick = (w, col) => ribbon([mul(dirOf(row.beta - 5, w), R + 1.2), mul(dirOf(row.beta + 5, w), R + 1.2)], col, 0.7, nrm);
      hsG.add(tick(row.footprint, 0x46c7e8));
      hsG.add(tick(row.medial, 0xffd54f));
      const GT = s.track.GT;
      if (Number.isFinite(GT)) {
        const wT = row.footprint + (GT / (R * sb)) * DEG;
        hsG.add(tick(wT, 0x58c98a));
        hsG.add(ribbon(arc(row.footprint, wT, R + 0.6), 0x58c98a, 0.35, nrm, { opacity: 0.8 }));
        this._label(hsG, mul(dirOf(row.beta + 14, wT + 4), R + 2), `track margin (GT ${fmt(GT)} mm)`, '#7ee2a8', false, 'hs');
      }
      this._label(hsG, mul(dirOf(row.beta - 12, (row.medial + row.footprint) / 2), R + 2), `HSI ${fmt(hs.hsiMm)} mm`, '#ffe082', true, 'hs');
      this._label(hsG, mul(dirOf(row.beta + 14, row.footprint - 4), R + 2), 'cuff footprint', '#7fe0f5', false, 'hs');
    }
    this.humPivot.add(hsG);
    this.hsGroup = hsG;
    // floating Hill-Sachs call-out, anchored on the lesion (moves with the arm)
    this.callout = null;
    if (hs) {
      const anchor = new THREE.Object3D();
      anchor.position.copy(v3(mul(unit(sub(hs.centre, this.C)), R + 1)));
      this.humPivot.add(anchor);
      const el = document.createElement('div');
      el.className = 'callout';
      this.labelsEl.appendChild(el);
      const ln = document.createElementNS('http://www.w3.org/2000/svg', 'line');
      this.svg.appendChild(ln);
      this.callout = { el, anchor, line: ln };
      this.labels.push({ el, anchor, group: 'callout', callout: true, line: ln });
      this._updateCallout();
    }
  }

  _updateCallout() {
    if (!this.callout || !this.s) return;
    const hs = this.s.humerus.hs, t = this.trackInfo || {};
    const st = t.status || this.s.track.status;
    const word = { off: 'OFF-TRACK', peri: 'ON-TRACK · near', on: 'ON-TRACK', none: '' }[st] || '';
    this.callout.el.className = `callout ${st}`;
    this.callout.el.innerHTML = `<b>Hill-Sachs${hs.grade === 'possible' ? ' (possible)' : ''}</b>
      <span>${fmt(hs.widthOmegaMm)} mm wide · ${fmt(hs.depthMm)} mm deep · ${fmt(hs.areaMm2, 0)} mm²</span>
      <span>HSI ${fmt(hs.hsiMm)} mm vs track ${fmt(t.GT ?? this.s.track.GT)} mm</span>
      ${word ? `<span class="st">${word}${Number.isFinite(t.dtd) ? ` · ${t.dtd >= 0 ? '' : '−'}${fmt(Math.abs(t.dtd))} mm ${t.dtd >= 0 ? 'to spare' : 'over'}` : ''}</span>` : ''}`;
  }

  _buildTrackOverlays() {
    const s = this.s, gl = s.glenoid, C = this.C, R = s.head.radius, n = gl.n;
    const rimPts = (this.K.antRim || []).map((u) => add(C, mul(u, R + 2.2)));
    this.rimLine = rimPts.length > 1 ? ribbon(rimPts, 0xffe14d, 0.9, n, { depthTest: false }) : null;
    if (this.rimLine) this.root.add(this.rimLine);
    const rim3 = (gl.rim3 || []).map((p) => add(C, mul(unit(sub(p, C)), R + 1.6)));
    this.fullRim = rim3.length > 2 ? ribbon(rim3.concat([rim3[0]]), 0x7fe0f5, 0.6, n, { depthTest: false }) : null;
    if (this.fullRim) this.root.add(this.fullRim);
  }

  _buildPosterior() {
    // posterior-instability morphology overlays (scapular frame, acromion points, version and coverage lines)
    const pm = this.s.posterior;
    const g = new THREE.Group();
    this.postGroup = g;
    this.root.add(g);
    if (!pm || !pm.frame) return;
    const F = pm.frame, O = F.origin;
    const P = (x, y, z) => add(add(add(O, mul(F.x, x)), mul(F.y, y)), mul(F.z, z));
    // axes: z lateral (scapular axis), y superior, x posterior
    g.add(ribbon([P(0, 0, -70), P(0, 0, 12)], 0x7fe0f5, 0.5, F.x));
    g.add(ribbon([P(0, -10, 0), P(0, 45, 0)], 0x9aa6b4, 0.35, F.x));
    this._label(g, P(0, 0, -72), 'scapular axis', '#7fe0f5', false, 'post');
    // glenoid normal (version) projected on the axial (xz) plane
    if (pm.glenoidNormal) {
      const nn = pm.glenoidNormal, nx = dot(nn, F.x), nz = dot(nn, F.z), L = Math.hypot(nx, nz) || 1;
      g.add(ribbon([P(0, 0, 0), P((28 * nx) / L, 0, (28 * nz) / L)], 0xffb74d, 0.6, F.y));
      this._label(g, P((32 * nx) / L, 0, (32 * nz) / L), `version ${fmt(pm.version)}°`, '#ffcc80', false, 'post');
    }
    if (pm.acromion && pm.acromion.lowest) {
      const a = pm.acromion;
      g.add(disc(a.lowest, F.z, 1.4, 0xff8a80));
      g.add(ribbon([P(0, 0, 0), add(O, mul(F.y, dot(sub(a.lowest, O), F.y)))], 0xff8a80, 0.4, F.z));
      this._label(g, sub(a.lowest, mul(F.y, 5)), `PAH ${fmt(pm.pah)} mm`, '#ff8a80', false, 'post');
      if (a.posterior) {
        g.add(ribbon([O, a.posterior], 0xce93d8, 0.4, F.z));
        this._label(g, add(a.posterior, mul(F.y, 7)), `PAC ${fmt(pm.pac)}°`, '#ce93d8', false, 'post');
      }
    }
  }

  _label(parent, p, text, color = '#fff', big = false, group = '') {
    const el = document.createElement('div');
    el.className = 'lbl' + (big ? ' big' : '');
    el.textContent = text;
    el.style.color = color;
    this.labelsEl.appendChild(el);
    const anchor = new THREE.Object3D();
    anchor.position.copy(v3(p));
    parent.add(anchor);
    this.labels.push({ el, anchor, group });
  }

  _placeLabels() {
    const w = this.canvas.clientWidth, h = this.canvas.clientHeight;
    const v = new THREE.Vector3();
    for (const L of this.labels) {
      let vis = true, o = L.anchor;
      while (o) { if (!o.visible) { vis = false; break; } o = o.parent; }
      if (L.callout && !this.showCallout) vis = false;
      if (!vis) { L.el.style.display = 'none'; if (L.line) L.line.setAttribute('visibility', 'hidden'); continue; }
      L.anchor.getWorldPosition(v);
      v.project(this.camera);
      if (v.z > 1) { L.el.style.display = 'none'; continue; }
      const x = ((v.x + 1) / 2) * w, y = ((1 - v.y) / 2) * h;
      L.el.style.display = '';
      if (L.callout) {
        // card up and to the side of the lesion, away from the screen centre, with a leader line
        const j = new THREE.Vector3().copy(v3(this.s.glenoid.origin));
        this.root.localToWorld(j); j.project(this.camera);
        const jx = ((j.x + 1) / 2) * w;
        const dx = Math.abs(x - jx) < 4 ? (x < w / 2 ? -1 : 1) : x < jx ? -1 : 1;
        let cx = Math.max(8, Math.min(w - 220, x + dx * 90 - (dx < 0 ? 210 : 0))), cy = Math.max(8, Math.min(h - 120, y - 130));
        const hb = this.hudEl && !this.hudEl.hidden ? { r: this.hudEl.offsetLeft + this.hudEl.offsetWidth, b: this.hudEl.offsetTop + this.hudEl.offsetHeight } : null;
        if (hb && cx < hb.r + 6 && cy < hb.b + 6) { if (y > hb.b + 40) cy = Math.min(h - 120, Math.max(hb.b + 10, y + 40)); else cx = Math.min(w - 220, hb.r + 12); }
        L.el.style.left = `${cx}px`; L.el.style.top = `${cy}px`;
        L.line.setAttribute('x1', x); L.line.setAttribute('y1', y);
        L.line.setAttribute('x2', dx < 0 ? cx + 210 : cx); L.line.setAttribute('y2', cy + 40);
        L.line.setAttribute('visibility', 'visible');
      } else { L.el.style.left = `${x}px`; L.el.style.top = `${y}px`; }
    }
  }

  _fitOrtho() {
    const el = this.canvas.parentElement;
    const asp = el.clientWidth / Math.max(1, el.clientHeight);
    const half = this.orthoHalf || 30;
    this.ortho.left = -half * asp; this.ortho.right = half * asp; this.ortho.top = half; this.ortho.bottom = -half;
    this.ortho.updateProjectionMatrix();
  }

  // ───────────── views ─────────────
  _applyVisibility() {
    const view = this.view, eye = view === 'track' && this.eye;
    if (this.root) this.root.visible = view !== 'scope';
    if (this.scope) { this.scope.active = view === 'scope'; this.scope.root.visible = view === 'scope'; }
    if (this.efGroup) this.efGroup.visible = view === 'enface';
    if (this.hsGroup) this.hsGroup.visible = view === 'hs';
    if (this.postGroup) this.postGroup.visible = view === 'posterior';
    if (this.rimLine) this.rimLine.visible = view === 'track';
    if (this.fullRim) this.fullRim.visible = eye;
    this.hum.visible = view !== 'enface';
    this.humMat.transparent = view === 'posterior'; this.humMat.opacity = view === 'posterior' ? 0.35 : 1;
    this.humMat.depthWrite = view !== 'posterior'; this.humMat.needsUpdate = true;
    this.scap.visible = view !== 'hs' && !eye;
    if (this.frag) this.frag.visible = view !== 'hs';
    this.scapMat.opacity = view === 'track' ? 0.55 : 1;
    this.scapMat.clippingPlanes = view === 'enface' && this.enfaceClip ? [this.enfaceClip] : [];
    this.scapMat.needsUpdate = true;
    this.scapMat.depthWrite = view !== 'track';
    this.showCallout = view === 'hs' || view === 'track' || view === 'free';
    const lat = view === 'latarjet';
    if (this.latGroup) {
      this.latGroup.visible = lat;
      if (lat) {
        const after = this.latAfter && this.latSim;
        const front = this.latCam === 'front';
        if (this.latCut) this.latCut.visible = !!after;
        this.scap.visible = !(after && this.latCut);
        this.graft.visible = !!after;
        this.screwGroup.visible = !!after;
        if (this.graftGhost) { this.graftGhost.visible = true; this.graftGhostMat.opacity = after ? 0.22 : 0.85; this.graftGhostMat.depthWrite = !after; this.graftGhostMat.transparent = !!after; this.graftGhostMat.needsUpdate = true; }
        const op = front ? 1 : 0.55;
        this.scapMat.opacity = op; this.scapMat.depthWrite = op === 1; this.latMat.opacity = op; this.latMat.depthWrite = op === 1; this.latMat.needsUpdate = true;
        this.hum.visible = !front; // the graft on the glenoid face, humerus removed (as at surgery, retracted)
        if (this.frag) this.frag.visible = !after;
        if (this.latRim) this.latRim.visible = !front;
      }
    }
    if (!lat && this.s && this.K !== this.s.kin) this.K = this.s.kin;
  }

  /** Re-create the orbit controls for a camera, pivot and up direction (OrbitControls fixes "up" at creation). */
  _controlsFor(cam, target, dir, up, dist) {
    if (this.controls) this.controls.dispose();
    this.camera = cam;
    cam.up.copy(v3(unit(up)));
    cam.position.copy(v3(add(target, mul(unit(dir), dist))));
    cam.lookAt(v3(target));
    if (cam.isOrthographicCamera) { cam.zoom = 1; cam.updateProjectionMatrix(); }
    const c = new OrbitControls(cam, this.canvas);
    c.enableDamping = true; c.dampingFactor = 0.12;
    c.rotateSpeed = 0.9; c.zoomSpeed = 1.1; c.panSpeed = 0.9;
    c.screenSpacePanning = true; c.zoomToCursor = true;
    c.minDistance = 40; c.maxDistance = 1200; c.minZoom = 0.25; c.maxZoom = 12;
    c.target.copy(v3(target));
    c.addEventListener('change', () => this.requestRender());
    c.addEventListener('start', () => { if (this.onUserInteract) this.onUserInteract('orbit'); });
    c.update();
    this.controls = c;
  }

  setView(view, reset = false) {
    this.view = view;
    if (!this.s) return;
    const s = this.s, gl = s.glenoid, C = this.C, H = this.K.hum;
    this._applyVisibility();
    if (this.latGroup) this._latGizmo();
    const eye = view === 'track' && this.eye;
    if (view === 'scope') {
      // simulated arthroscopy: built on first use only
      if (!this.scope) { this.scope = new ArthroScope(this, this.scopeOpts || {}); this._applyVisibility(); }
      if (this.controls) { this.controls.dispose(); this.controls = null; }
      this._trackCam = false;
      this.camera = this.scope.camera;
      this._legend(); this._hud(); this.requestRender();
      if (this.onScope) this.onScope(this.scope);
      return;
    }
    if (view === 'enface') {
      const c = gl.circle ? this.efAt(gl.circle.c[0], gl.circle.c[1] + 4) : gl.origin;
      this.orthoHalf = 30; this._fitOrtho();
      this._controlsFor(this.ortho, c, gl.n, gl.sup, 300);
      this.setPose(0, 0, 0, true);
    } else if (view === 'hs') {
      this.setPose(null, 0, 0, true);
      const hs = s.humerus.hs;
      // looking at the lesion (posterior head, as for the HSI on 3D CT), turning about the head centre
      const dir = hs ? unit(add(mul(unit(sub(hs.centre, C)), 1), mul(H.b2, 0.4))) : H.b2;
      this.orthoHalf = 36; this._fitOrtho();
      this._controlsFor(this.ortho, C, dir, H.up, 300);
    } else if (eye) {
      // glenoid's-eye view: from medial, through the (hidden) glenoid, looking at the humeral head
      this.orthoHalf = 32; this._fitOrtho();
      this._controlsFor(this.ortho, C, mul(gl.n, -1), gl.sup, 300);
      this.setPose(this.pose.alpha, this.pose.gamma, this.pose.eta, true);
    } else if (view === 'track') {
      // from behind, slightly lateral and above: the posterior head with its Hill-Sachs turning towards the rim
      const dir = unit(add(add(mul(gl.ant, -0.85), mul(gl.n, 0.35)), mul(Z, 0.45)));
      if (reset || !this._trackCam) this._controlsFor(this.persp, C, dir, Z, 240);
      this._trackCam = true;
      this.setPose(this.pose.alpha, this.pose.gamma, this.pose.eta, true);
    } else if (view === 'latarjet') {
      if (this.latSim) this.K = this.latAfter ? this.latSim.kinPost : s.kin;
      if (this.latCam === 'front') {
        // from anterolateral and below: the graft on the anterior glenoid, the humerus see-through
        const dir = unit(add(add(mul(gl.ant, 0.55), mul(gl.n, 0.8)), mul(gl.sup, -0.15)));
        this._controlsFor(this.persp, add(gl.origin, mul(gl.ant, 6)), dir, gl.sup, 190);
      } else {
        const dir = unit(add(add(mul(gl.ant, -0.85), mul(gl.n, 0.35)), mul(Z, 0.45)));
        this._controlsFor(this.persp, C, dir, Z, 240);
      }
      this._applyVisibility();
      this.setPose(this.pose.alpha ?? 0, this.pose.gamma ?? 0, this.pose.eta ?? 0, true);
    } else if (view === 'posterior') {
      this.setPose(null, 0, 0, true);
      const pm = s.posterior;
      const tgt = pm && pm.frame ? pm.frame.origin : gl.origin;
      // scapular Y-view: from lateral along the scapular plane, humerus see-through, so the head's position on the
      // glenoid (centring), the acromion over it and the posterior coverage read as on a Y radiograph
      const F = pm && pm.frame;
      const dir = F ? unit(add(F.z, mul(F.y, 0.08))) : gl.n;
      this._controlsFor(this.persp, add(tgt, mul(F ? F.y : Z, 10)), dir, F ? F.y : Z, 300);
    } else {
      this.setPose(this.pose.alpha ?? 0, this.pose.gamma ?? 0, this.pose.eta ?? 0, true);
      const tgt = add(mul(add(C, gl.origin), 0.5), mul(Z, -10));
      const dir = unit(add(add(gl.n, mul(gl.ant, 0.7)), mul(Z, 0.35)));
      this._controlsFor(this.persp, tgt, dir, Z, 360);
    }
    this._legend();
    this._hud();
    this.requestRender();
  }

  setEye(on) { this.eye = !!on; this._trackCam = false; this.setView(this.view, true); }

  /** Set a pose (alpha GH abduction, gamma ER, eta horizontal extension), or alpha null = as scanned. */
  setPose(alpha, gamma = 0, eta = 0, silent = false) {
    if (!this.s) return;
    let M;
    if (alpha === null) { M = [1, 0, 0, 0, 1, 0, 0, 0, 1]; this.asScanned = true; } else { this.pose = { alpha, gamma, eta }; M = poseMatrix(this.K, alpha, gamma, eta); this.asScanned = false; }
    this.M = M;
    const m4 = new THREE.Matrix4().set(M[0], M[1], M[2], 0, M[3], M[4], M[5], 0, M[6], M[7], M[8], 0, 0, 0, 0, 1);
    this.humPivot.quaternion.setFromRotationMatrix(m4);
    this._colourHumerus();
    this._hud();
    this.requestRender();
  }

  _colourHumerus() {
    const col = this.hum.geometry.attributes.color;
    const a = col.array;
    for (let i = 0; i < a.length; i += 3) { a[i] = BONE.r; a[i + 1] = BONE.g; a[i + 2] = BONE.b; }
    const K = this.K, hd = this.head, view = this.view;
    const tmp = new THREE.Color();
    let engaged = null;
    const hasHS = !!this.s.humerus.hs;
    if ((view === 'track' || view === 'free' || view === 'latarjet') && hasHS && !this.asScanned) {
      const c = contactAt(K, this.M);
      engaged = { ...c, on: isEngaged(c, this.s.humerus.hs) };
    }
    const live = (view === 'track' || view === 'latarjet') && !this.asScanned;
    for (let k = 0; k < hd.idx.length; k++) {
      const i = hd.idx[k], q = hd.cell[k];
      const isHS = q >= 0 && K.hsMask[q] === 1;
      const inTrack = hd.track && hd.track[k];
      if (view === 'enface') continue;
      if (q >= 0 && K.hsMask[q] === 2 && this.s.humerus.reverseHs) { // reverse Hill-Sachs (posterior instability)
        tmp.copy(C_RHS); a[3 * i] = tmp.r; a[3 * i + 1] = tmp.g; a[3 * i + 2] = tmp.b; continue;
      }
      if (view === 'posterior') continue;
      if (isHS) {
        const dv = K.dev[q];
        if (view === 'hs') tmp.copy(C_HS).lerp(new THREE.Color(0x7a1020), Math.min(1, Math.max(0, (-dv - 1) / 6)));
        else tmp.copy(inTrack ? C_HS_IN : C_HS);
        if (live && engaged && engaged.on && inPatch(K.patch, mvec(this.M, hd.dir[k]))) tmp.copy(C_ENGAGE);
      } else if (live && inPatch(K.patch, mvec(this.M, hd.dir[k]))) tmp.copy(BONE).lerp(C_COVER, 0.75);
      else if (inTrack) tmp.copy(BONE).lerp(C_TRACK, 0.45);
      else continue;
      a[3 * i] = tmp.r; a[3 * i + 1] = tmp.g; a[3 * i + 2] = tmp.b;
    }
    col.needsUpdate = true;
    if (this.rimLine) this.rimLine.material.color.set(engaged && engaged.on ? 0xff2a2a : 0xffe14d);
    if (this.latRim) this.latRim.material.color.set(engaged && engaged.on ? 0xff2a2a : 0xffe14d);
    this.lastEngaged = engaged;
  }

  _hud() {
    const el = this.hudEl;
    if (!el || !this.s) return;
    const view = this.view;
    if (view === 'enface' || view === 'posterior' || view === 'scope') { el.hidden = true; return; }
    const t = this.trackInfo || {};
    const st = t.status || 'none';
    const word = { off: 'Off-track', peri: 'On-track (near-track)', on: 'On-track', none: 'No Hill-Sachs lesion' }[st];
    let html = `<div class="hud-st ${st}">${word}</div>`;
    if (view === 'latarjet') { /* replaced below */ } else if (st !== 'none') html += `<div class="hud-n">HSI ${fmt(t.HSI)} mm · glenoid track ${fmt(t.GT)} mm · ${Number.isFinite(t.dtd) ? (t.dtd >= 0 ? `${fmt(t.dtd)} mm to spare` : `${fmt(-t.dtd)} mm over`) : ''}</div>`;
    else html += `<div class="hud-n">Glenoid track ${fmt(t.GT)} mm</div>`;
    if (view === 'latarjet' && this.latSim) {
      const P = this.latAfter ? this.latSim.post : this.latSim.pre;
      const st2 = P.status === 'no-lesion' ? 'none' : P.status === 'off' ? 'off' : P.peri ? 'peri' : 'on';
      html = `<div class="hud-st ${st2}">${this.latAfter ? 'After Latarjet' : 'Before'} — ${{ off: 'off-track', peri: 'on-track (near)', on: 'on-track', none: 'no Hill-Sachs' }[st2]}</div><div class="hud-n">Glenoid track ${fmt(P.GT)} mm${Number.isFinite(P.HSI) ? ` · HSI ${fmt(P.HSI)} mm` : ''}</div>`;
    }
    if (!this.asScanned && (view === 'track' || view === 'free' || view === 'latarjet')) {
      const p = this.pose;
      html += `<div class="hud-pose">Elevation ${Math.round(p.alpha * 1.5)}° · ER ${Math.round(p.gamma)}° · horizontal ext. ${Math.round(p.eta)}°</div>`;
      const e = this.lastEngaged;
      if (e) {
        const beyond = p.gamma > this.K.erMax + 0.5 && p.alpha >= 45;
        html += `<div class="hud-eng ${e.on ? 'bad' : 'good'}">${e.on ? `Engaging — anterior rim over ${e.engagedLen.toFixed(0)} mm of the lesion${beyond ? ' (beyond the end of the track)' : ''}` : e.engagedLen > 0.5 ? `Rim at the lesion edge (${e.engagedLen.toFixed(0)} mm), not engaging` : 'Rim clear of the lesion'}</div>`;
      }
    } else if (view === 'hs') html += '<div class="hud-pose">Arm as scanned</div>';
    el.innerHTML = html;
    el.hidden = false;
  }

  _legend() {
    const L = this.legendEl;
    const row = (c, t) => `<div><i data-c="${c}"></i>${t}</div>`;
    const v = this.view;
    if (v === 'enface') L.innerHTML = row('#ff9f1c', 'glenoid rim (en face, humerus removed)') + row(this.s.glenoid.circle && this.s.glenoid.circle.manual ? '#b388ff' : '#46c7e8', 'best-fit circle — drag its centre or edge') + row('#ff4d4d', 'missing bone (anterior)') + (this.pair && this.pair.isInjured ? row('#7dffa8', 'other side, superimposed') : '');
    else if (v === 'hs') L.innerHTML = row('#d8473b', 'Hill-Sachs lesion (darker = deeper)') + row('#8fd9a8', 'glenoid track (90° elevation, full ER)') + row('#ffd54f', 'Hill-Sachs interval') + row('#46c7e8', 'medial margin of the cuff footprint') + row('#58c98a', 'medial margin of the track');
    else if (v === 'track') L.innerHTML = row('#3fcf7f', 'head under the glenoid now') + row('#8fd9a8', 'glenoid track') + row('#d8473b', 'Hill-Sachs outside the track') + row('#f2b84b', 'Hill-Sachs inside the track') + row('#ffe14d', 'anterior glenoid rim (red = engaging)');
    else if (v === 'scope') L.innerHTML = row('#efe9e6', 'cartilage') + row('#d98a80', 'synovium / capsule') + row('#e8d0cc', 'labrum, cuff, tendons (modelled)') + row('#c0402f', 'Hill-Sachs: exposed bone (from the scan)');
    else if (v === 'latarjet') L.innerHTML = row('#5fb6e8', this.s.latarjet && this.s.latarjet.ok ? "coracoid graft (the patient's own)" : 'coracoid graft (average size: coracoid not found)') + row('#3fcf7f', 'head under the glenoid now') + row('#d8473b', 'Hill-Sachs lesion') + row('#ffe14d', 'anterior glenoid rim (red = engaging)');
    else if (v === 'posterior') L.innerHTML = row('#7fe0f5', 'scapular axis') + row('#ffb74d', 'glenoid normal (version)') + row('#ff8a80', 'posterior acromial height') + row('#ce93d8', 'posterior acromial coverage') + (this.s.humerus.reverseHs ? row('#b06ee8', 'reverse Hill-Sachs (anteromedial head)') : '');
    else L.innerHTML = row('#d8473b', 'Hill-Sachs lesion') + row('#8fd9a8', 'glenoid track') + (this.frag ? row('#f0a23b', 'separate fragment near the anterior rim') : '');
    L.querySelectorAll('i[data-c]').forEach((i) => { i.style.background = i.dataset.c; });
  }

  // ───────────── pointer: arm drag, circle edit, double-click re-centre ─────────────
  _ndc(e) { const r = this.canvas.getBoundingClientRect(); return new THREE.Vector2(((e.clientX - r.left) / r.width) * 2 - 1, -((e.clientY - r.top) / r.height) * 2 + 1); }
  _px(p) { const v = v3(p).project(this.camera); return [((v.x + 1) / 2) * this.canvas.clientWidth, ((1 - v.y) / 2) * this.canvas.clientHeight]; }

  _enfaceXY(e) {
    const gl = this.s.glenoid;
    const ray = new THREE.Raycaster();
    ray.setFromCamera(this._ndc(e), this.camera);
    const o = v3(this.efAt(0, 0));
    const plane = new THREE.Plane().setFromNormalAndCoplanarPoint(v3(gl.n), o);
    const hit = new THREE.Vector3();
    if (!ray.ray.intersectPlane(plane, hit)) return null;
    const d = sub([hit.x, hit.y, hit.z], [o.x, o.y, o.z]);
    return [dot(d, gl.ant), dot(d, gl.sup)];
  }

  _circleHit(e) {
    const gl = this.s && this.s.glenoid;
    if (!gl || !gl.circle || this.view !== 'enface') return null;
    const xy = this._enfaceXY(e);
    if (!xy) return null;
    const [cx, cy] = gl.circle.c, r = gl.circle.r, dd = Math.hypot(xy[0] - cx, xy[1] - cy);
    // tolerance in mm from the current zoom (about 9 px)
    const mmPerPx = (2 * (this.ortho.top - this.ortho.bottom)) / (this.ortho.zoom * this.canvas.clientHeight * 2);
    const tol = Math.max(0.8, 9 * mmPerPx);
    if (dd < 1.6 * tol) return { mode: 'move', xy, c0: [cx, cy], r0: r };
    if (Math.abs(dd - r) < tol) return { mode: 'size', xy, c0: [cx, cy], r0: r };
    return null;
  }

  _setupPointer() {
    const ray = new THREE.Raycaster();
    let drag = null;
    const cv = this.canvas;
    cv.addEventListener('pointerdown', (e) => {
      if (!this.s || e.button !== 0) return;
      const ch = this._circleHit(e);
      if (ch) {
        drag = { kind: 'circle', ...ch };
      } else if ((this.view === 'track' || this.view === 'free') && this.hum.visible && !this.eye) {
        ray.setFromCamera(this._ndc(e), this.camera);
        const hit = ray.intersectObject(this.hum, false);
        if (!hit.length) return;
        const p = [hit[0].point.x, hit[0].point.y, hit[0].point.z];
        if (this.asScanned) this.setPose(0, 0, 0, true);
        const u = mvec(transpose(this.M), sub(p, this.C));
        drag = { kind: 'arm', u, x: e.clientX, y: e.clientY };
        if (this.onUserInteract) this.onUserInteract('arm');
      } else return;
      this.controls.enabled = false;
      cv.setPointerCapture(e.pointerId);
      e.preventDefault();
    }, true);
    cv.addEventListener('pointermove', (e) => {
      if (!drag) {
        if (this.view === 'enface' && this.s) { const ch = this._circleHit(e); cv.style.cursor = ch ? (ch.mode === 'move' ? 'move' : 'ew-resize') : ''; }
        return;
      }
      if (drag.kind === 'circle') {
        const xy = this._enfaceXY(e);
        if (!xy) return;
        let c = drag.c0, r = drag.r0;
        if (drag.mode === 'move') c = [drag.c0[0] + xy[0] - drag.xy[0], drag.c0[1] + xy[1] - drag.xy[1]];
        else r = Math.max(6, Math.min(25, Math.hypot(xy[0] - drag.c0[0], xy[1] - drag.c0[1])));
        if (this.onCircleEdit) this.onCircleEdit({ c, r });
        return;
      }
      // arm: solve for (elevation, rotation, horizontal extension) so the grabbed point follows the cursor: damped
      // minimum-norm least squares on the 2x3 screen-space Jacobian, whatever the side, view or current pose. A point
      // on the shaft moves with elevation and horizontal extension; a point on the head also turns the arm.
      const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
      drag.x = e.clientX; drag.y = e.clientY;
      const K = this.K, p = this.pose;
      const at = (a, g, h) => this._px(add(this.C, mvec(poseMatrix(K, a, g, h), drag.u)));
      const p0 = at(p.alpha, p.gamma, p.eta), cols = [at(p.alpha + 1, p.gamma, p.eta), at(p.alpha, p.gamma + 1, p.eta), at(p.alpha, p.gamma, p.eta + 1)].map((q) => [q[0] - p0[0], q[1] - p0[1]]);
      // J J^T (2x2) + damping
      // prioritised: elevation and rotation solve the drag first (2x2 damped least squares); horizontal extension
      // takes only the movement they cannot follow (e.g. a sideways drag of the shaft)
      const [ca, cg, ce] = cols;
      const a11 = ca[0] * ca[0] + ca[1] * ca[1], a12 = ca[0] * cg[0] + ca[1] * cg[1], a22 = cg[0] * cg[0] + cg[1] * cg[1];
      const lam = 0.02 * (a11 + a22) + 0.05;
      const b1 = ca[0] * dx + ca[1] * dy, b2 = cg[0] * dx + cg[1] * dy;
      const det = (a11 + lam) * (a22 + lam) - a12 * a12;
      if (Math.abs(det) < 1e-9) return;
      const da = Math.max(-8, Math.min(8, ((a22 + lam) * b1 - a12 * b2) / det)), dg = Math.max(-8, Math.min(8, ((a11 + lam) * b2 - a12 * b1) / det));
      const rx = dx - ca[0] * da - cg[0] * dg, ry = dy - ca[1] * da - cg[1] * dg;
      const ee = ce[0] * ce[0] + ce[1] * ce[1];
      const de = Math.max(-8, Math.min(8, (ce[0] * rx + ce[1] * ry) / (ee + 0.05 + 0.02 * ee)));
      const dq = [da, dg, de];
      const alpha = Math.max(0, Math.min(100, p.alpha + dq[0])), gamma = Math.max(-60, Math.min(150, p.gamma + dq[1]));
      const eta = Math.max(-20, Math.min(45, (p.eta || 0) + dq[2]));
      if (this.onPoseDrag) this.onPoseDrag(alpha, gamma, eta); else this.setPose(alpha, gamma, eta);
    });
    const end = (e) => { if (drag) { drag = null; this.controls.enabled = true; try { cv.releasePointerCapture(e.pointerId); } catch { /* */ } } };
    cv.addEventListener('pointerup', end);
    cv.addEventListener('pointercancel', end);
    // double-click: re-centre the rotation on the point under the cursor
    cv.addEventListener('dblclick', (e) => {
      if (!this.s || !this.controls) return;
      ray.setFromCamera(this._ndc(e), this.camera);
      const objs = [this.hum, this.scap].filter((o) => o.visible);
      const hit = ray.intersectObjects(objs, false);
      if (!hit.length) return;
      const p = hit[0].point, c = this.controls;
      const shift = p.clone().sub(c.target);
      c.target.add(shift); this.camera.position.add(shift);
      c.update(); this.requestRender();
    });
  }

  // ───────────── 6-axis handles for the Latarjet graft (arrows: move, rings: turn about the graft centre) ─────────────
  /**
   * spec: { pivot: [x,y,z], handles: [{ id, type: 'move' | 'turn', dir: [x,y,z], color }], targets: [Object3D] } or
   * null. Dragging an arrow moves along dir, a ring turns about dir through the pivot; the targets follow at once and
   * onGizmoCommit(handle, value) reports the result on release (mm, or degrees).
   */
  setGizmo(spec) {
    this._gizCancelPreview();
    for (const c of [...this.gizmo.children]) { this.gizmo.remove(c); c.traverse((o) => { if (o.geometry) o.geometry.dispose(); if (o.material) o.material.dispose(); }); }
    this._giz = null;
    if (spec && spec.handles && spec.handles.length) {
      const inner = new THREE.Group();
      inner.matrixAutoUpdate = false;
      const picks = [];
      const mat = (c) => new THREE.MeshBasicMaterial({ color: c, depthTest: false, transparent: true, opacity: 0.95 });
      const pickMat = new THREE.MeshBasicMaterial({ transparent: true, opacity: 0, depthTest: false, depthWrite: false });
      for (const h of spec.handles) {
        const g = new THREE.Group(), m = mat(h.color);
        if (h.type === 'move') {
          const shaft = new THREE.Mesh(new THREE.CylinderGeometry(0.055, 0.055, 1.7, 10), m);
          const c1 = new THREE.Mesh(new THREE.ConeGeometry(0.15, 0.34, 16), m); c1.position.y = 0.95;
          const c2 = new THREE.Mesh(new THREE.ConeGeometry(0.15, 0.34, 16), m); c2.position.y = -0.95; c2.rotation.x = Math.PI;
          const pick = new THREE.Mesh(new THREE.CylinderGeometry(0.24, 0.24, 2.3, 8), pickMat);
          g.add(shaft, c1, c2, pick);
          g.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), v3(h.dir).normalize());
          pick.userData.handle = h; picks.push(pick);
        } else {
          const ring = new THREE.Mesh(new THREE.TorusGeometry(0.78, 0.04, 8, 64), m);
          const pick = new THREE.Mesh(new THREE.TorusGeometry(0.78, 0.16, 6, 48), pickMat);
          g.add(ring, pick);
          g.quaternion.setFromUnitVectors(new THREE.Vector3(0, 0, 1), v3(h.dir).normalize());
          pick.userData.handle = h; picks.push(pick);
        }
        g.traverse((o) => { o.renderOrder = 40; });
        g.userData.handle = h;
        inner.add(g);
      }
      this.gizmo.add(inner);
      this._giz = { spec, inner, picks, drag: null, D: new THREE.Matrix4() };
    }
    this.requestRender();
  }

  /** Keep the handles on the pivot at a constant size on screen. */
  _gizSync() {
    const G = this._giz;
    if (!G) return;
    const P = v3(G.spec.pivot);
    const sc = Math.max(4.5, this.camera.isOrthographicCamera ? 0.08 * (this.camera.top - this.camera.bottom) / this.camera.zoom * 1.6 : this.camera.position.distanceTo(P) * 0.08);
    const M = new THREE.Matrix4().makeTranslation(P.x, P.y, P.z).multiply(new THREE.Matrix4().makeScale(sc, sc, sc));
    G.inner.matrix.copy(G.D).multiply(M);
    G.inner.matrixWorldNeedsUpdate = true;
    const view = P.clone().sub(this.camera.position).normalize();
    for (const g of G.inner.children) {
      const h = g.userData.handle;
      if (h && h.type === 'move') g.visible = Math.abs(v3(h.dir).normalize().dot(view)) < 0.95; // end-on arrow: a dot
    }
  }

  _gizRay(e) {
    const G = this._giz;
    if (!G || !this.gizmo.visible) return null;
    const rc = new THREE.Raycaster();
    rc.setFromCamera(this._ndc(e), this.camera);
    this._gizSync();
    this.gizmo.updateMatrixWorld(true);
    return rc.intersectObjects(G.picks.filter((p) => p.parent.visible), false)[0] || null;
  }

  _pxV(v) { const p = v.clone().project(this.camera); return new THREE.Vector2(((p.x + 1) / 2) * this.canvas.clientWidth, ((1 - p.y) / 2) * this.canvas.clientHeight); }

  _gizDown(e) {
    if (e.button !== 0) return;
    const h = this._gizRay(e);
    if (!h) return;
    const G = this._giz, hd = h.object.userData.handle;
    e.stopImmediatePropagation(); e.preventDefault();
    if (this.controls) this.controls.enabled = false;
    this.canvas.setPointerCapture(e.pointerId);
    const Pw = v3(G.spec.pivot), kW = v3(hd.dir).normalize();
    // pixels per unit of motion: per mm along an arrow, per radian round a ring
    let rate;
    if (hd.type === 'move') rate = this._pxV(Pw.clone().add(kW)).sub(this._pxV(Pw));
    else {
      const q = h.point.clone(), tang = kW.clone().cross(q.clone().sub(Pw));
      rate = this._pxV(q.clone().addScaledVector(tang, 0.01)).sub(this._pxV(q)).multiplyScalar(100);
    }
    const right = new THREE.Vector3().setFromMatrixColumn(this.camera.matrixWorld, 0);
    const faceOn = this._pxV(Pw.clone().add(right)).sub(this._pxV(Pw)).length() * (hd.type === 'move' ? 1 : h.point.distanceTo(Pw));
    const minRate = Math.max(0.35 * faceOn, hd.type === 'move' ? 12 : 4 * (180 / Math.PI)); // fine enough for bone work
    if (rate.length() > 1e-6 && rate.length() < minRate) rate.setLength(minRate);
    G.drag = { hd, x0: e.clientX, y0: e.clientY, rate, value: 0, P: Pw, pointerId: e.pointerId };
    G.preview = (G.spec.targets || []).filter(Boolean).map((obj) => ({ obj, orig: obj.matrix.clone() })); // matrixAutoUpdate off
  }

  _gizMove(e) {
    const G = this._giz;
    if (!G) return;
    if (!G.drag) { const h = this._gizRay(e); if (h) this.canvas.style.cursor = 'grab'; else if (this.canvas.style.cursor === 'grab') this.canvas.style.cursor = ''; return; }
    e.stopImmediatePropagation();
    const d = G.drag, r = d.rate, rr = r.lengthSq();
    if (rr < 0.04) return;
    let v = new THREE.Vector2(e.clientX - d.x0, e.clientY - d.y0).dot(r) / rr;
    if (d.hd.type === 'turn') v *= 180 / Math.PI;
    if (e.shiftKey) v *= 0.2; // fine adjustment
    const step = d.hd.type === 'turn' ? 1 : 0.1;
    v = Math.round(v / step) * step;
    if (v === d.value) return;
    d.value = v;
    const k = v3(d.hd.dir).normalize();
    if (d.hd.type === 'move') G.D.makeTranslation(k.x * v, k.y * v, k.z * v);
    else G.D.makeTranslation(d.P.x, d.P.y, d.P.z).multiply(new THREE.Matrix4().makeRotationAxis(k, (v * Math.PI) / 180)).multiply(new THREE.Matrix4().makeTranslation(-d.P.x, -d.P.y, -d.P.z));
    for (const t of G.preview || []) { t.obj.matrix.multiplyMatrices(G.D, t.orig); t.obj.matrixWorldNeedsUpdate = true; }
    this.canvas.style.cursor = 'grabbing';
    if (this.onGizmoDrag) this.onGizmoDrag(d.hd, v);
    this.requestRender();
  }

  _gizUp(e, cancel = false) {
    const G = this._giz;
    if (!G || !G.drag) return;
    e.stopImmediatePropagation();
    const d = G.drag;
    G.drag = null;
    try { this.canvas.releasePointerCapture(d.pointerId); } catch { /* already released */ }
    if (this.controls) this.controls.enabled = true;
    this.canvas.style.cursor = '';
    if (cancel || !d.value) { this._gizCancelPreview(); this.requestRender(); return; }
    if (this.onGizmoCommit) this.onGizmoCommit(d.hd, d.value); // the re-placed graft replaces the preview
  }

  _gizCancelPreview() {
    const G = this._giz;
    if (!G) return;
    for (const t of G.preview || []) { t.obj.matrix.copy(t.orig); t.obj.matrixWorldNeedsUpdate = true; }
    G.preview = null;
    G.D.identity();
  }

  _render() {
    if (!this.renderer) return;
    this._gizSync();
    if (this.view === 'scope' && this.scope) this.scope.render(this.renderer);
    else { this.key.position.copy(this.camera.position); this.renderer.render(this.scene, this.camera); }
    this._placeLabels();
  }

  render() { this.requestRender(); }

  snapshot() { this._render(); return this.canvas.toDataURL('image/png'); }
}
