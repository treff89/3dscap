import { test } from 'node:test';
import assert from 'node:assert/strict';
import { placeGraft, reconstructedGlenoid } from '../src/shoulder/latarjet.js';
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
