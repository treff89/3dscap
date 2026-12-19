import { test } from 'node:test';
import assert from 'node:assert/strict';
import { placeGraft, reconstructedGlenoid, gizmoTurn, rotAxis, mm3 } from '../src/shoulder/latarjet.js';
import { K } from '../src/shoulder/constants.js';

// en-face glenoid: circle r 13 centred at the origin, anterior defect cut flat at x = 7 (d = 6 mm)
function shoulder() {
  const outline = [], rimXYZ = [], rim3 = [];
  for (let b = 0; b < 360; b++) {
    const t = ((b + 0.5) / 360) * 2 * Math.PI - Math.PI;
    let x = 13 * Math.cos(t), y = 13 * Math.sin(t);
    if (x > 7) { y = y * (7 / x); x = 7; }
    outline.push([x, y]); rimXYZ.push([x, y, 0]); rim3.push([x, y, 0]);
  }
  const glenoid = { outline, rimXYZ, rim3, origin: [0, 0, 0], ant: [1, 0, 0], sup: [0, 1, 0], n: [0, 0, 1], circle: { c: [0, 0], r: 13 }, D: 26, zMean: 0, widthAtCentre: 20 };
  return { glenoid, latarjet: { ok: false }, meshes: {} };
}

test('classic Latarjet: an average graft (thickness 10) restores a 6 mm defect and adds ~3 mm', () => {
  const s = shoulder();
  const plan = placeGraft(s, { orient: 'classic', clock: 4 });
  assert.ok(plan.generic);
  assert.ok(Math.abs(plan.xPlane - 7) < 0.6, `plane ${plan.xPlane}`);
  const rec = reconstructedGlenoid(s, plan);
  // width 20 -> 20 - 1 (into the neck) + ~10 = ~29
  assert.ok(rec.width > 27 && rec.width < 31, `width ${rec.width}`);
  assert.ok(rec.dPost < 0 && rec.lossPct === 0);
  assert.ok(Math.abs(rec.GT - K.trackFactor * rec.width) < 1e-6, `GT ${rec.GT}`);
});

test('congruent-arc adds the graft width (14) instead of its thickness', () => {
  const s = shoulder();
  const c = reconstructedGlenoid(s, placeGraft(s, { orient: 'classic' }));
  const a = reconstructedGlenoid(s, placeGraft(s, { orient: 'congruent' }));
  assert.ok(a.width - c.width > 2.5, `classic ${c.width} congruent ${a.width}`);
});

test('graft at 4 o\'clock lies mostly below the equator (as in clinical series)', () => {
  const s = shoulder();
  const fp = placeGraft(s, { clock: 4 }).footprint;
  const below = fp.filter((f) => f.y < 0).length / fp.length;
  assert.ok(below > 0.6 && below < 0.9, `below ${below}`);
});

// synthetic neck: bone for -14 <= x <= 7 (flat anterior surface at the defect), below the face (z <= 0), |y| < 20
function withBone(s) {
  const o = [-30, -34, -24], step = 0.5, n = [100, 120, 60], data = new Uint8Array(n[0] * n[1] * n[2]);
  for (let k = 0; k < n[2]; k++) for (let j = 0; j < n[1]; j++) for (let i = 0; i < n[0]; i++) {
    const x = o[0] + i * step, y = o[1] + j * step, z = o[2] + k * step;
    if (x >= -14 && x <= 7 && z <= 0 && Math.abs(y) < 20) data[i + n[0] * (j + n[1] * k)] = 1;
  }
  s.latarjet.boneBox = { o, n, step, data };
  return s;
}

test('seated on the bone: undersurface 1 mm into the neck, top flush, contact over the undersurface', () => {
  const s = withBone(shoulder());
  const p = placeGraft(s, { orient: 'classic', clock: 4 });
  assert.equal(p.seat.method, 'bone');
  assert.ok(p.seat.contactPct > 80, `contact ${p.seat.contactPct}`);
  assert.ok(Math.abs(p.seat.stepMm) < 0.6, `step ${p.seat.stepMm}`);
  // the graft's posterior face at x = 7 - 1
  const fp = p.footprint.filter((f) => Math.abs(f.y - p.yc) < 5);
  assert.ok(fp.every((f) => Math.abs(f.x0 - 6) < 0.8), fp.map((f) => f.x0).join(','));
});

test('two screws parallel to the face, 10 mm apart, length to 1 mm through the posterior cortex', () => {
  const s = withBone(shoulder());
  const p = placeGraft(s, { orient: 'classic', clock: 4 });
  assert.equal(p.screws.length, 2);
  const [a, b] = p.screws;
  assert.ok(Math.abs(b.head[1] - a.head[1] - 10) < 1e-6, `spacing ${b.head[1] - a.head[1]}`);
  // generic graft 10 mm thick from x = 6: anterior surface 16, so 16 + 14 + 1 = 31
  assert.ok(a.lengthMm > 29.5 && a.lengthMm < 32.5, `length ${a.lengthMm}`);
  assert.equal(a.orderMm % 2, 0);
  assert.ok(a.faceAngleDeg < 1e-6 && Math.abs(a.head[2] - a.tip[2]) < 1e-6, 'parallel to the face');
  assert.ok(a.depthMm >= 5 && a.depthMm <= 9, `depth ${a.depthMm}`);
});

test('user adjustment: a rotation is re-seated, a translation is an offset; a graft off the rim adds nothing', () => {
  const s = withBone(shoulder());
  const base = placeGraft(s, {});
  const turned = placeGraft(s, { adj: { rz: 10 } });
  assert.ok(turned.seat.method === 'bone' && turned.seat.contactPct > 20, `contact ${turned.seat.contactPct}`);
  assert.ok(Math.abs(turned.screws[0].faceAngleDeg) < 1e-6, 'rz turns the screws within the face plane');
  const tilted = placeGraft(s, { adj: { ry: 15 } });
  assert.ok(Math.abs(tilted.screws[0].faceAngleDeg - 15) < 0.01, `angle ${tilted.screws[0].faceAngleDeg}`);
  const off = placeGraft(s, { adj: { dx: 7 } }); // 6 mm clear of the rim
  assert.ok(Math.abs(off.T[0] - base.T[0] - 7) < 1e-6);
  const rec = reconstructedGlenoid(s, off);
  assert.equal(rec.changed, 0);
});

test('gizmo turn: the committed graft turns the way the handle showed, on both sides (mirrored en-face frame)', () => {
  for (const mirrored of [false, true]) {
    const s = shoulder();
    if (mirrored) s.glenoid.ant = [-1, 0, 0]; // (ant, sup, n) left-handed, as on one side of real scans
    const g = s.glenoid, R0 = placeGraft(s, {}).R;
    for (const [axis, k] of [[0, g.ant], [1, g.sup], [2, g.n]]) {
      const R = placeGraft(s, { adj: { R: gizmoTurn(g, axis, 20) } }).R;
      const want = mm3(rotAxis(k, 20), R0); // the preview: the world turn about the handle's axis
      for (let i = 0; i < 9; i++) assert.ok(Math.abs(R[i] - want[i]) < 1e-9, `mirrored ${mirrored} axis ${axis} entry ${i}: ${R[i]} vs ${want[i]}`);
    }
  }
});
