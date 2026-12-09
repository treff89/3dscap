import { test } from 'node:test';
import assert from 'node:assert/strict';
import { stepOffSectors, GLENOID_DEFAULTS } from '../src/shoulder/glenoid.js';

// synthetic en-face face: a disc of radius 15 mm. A normal rim sinks steadily from r = 11 (0.8 mm/mm); in the
// anterior sector (-35..+35 deg) a malunited fragment sits on a flat shelf 2.6 mm below the concavity from r = 9.5.
function face(withFragment) {
  const P = [], s = [];
  for (let r = 0.25; r < 15; r += 0.25) for (let a = 0; a < 360; a += 1) {
    const th = (a * Math.PI) / 180;
    const ant = a <= 35 || a >= 325;
    let sink = r > 11 ? 0.8 * (r - 11) : 0;
    if (withFragment && ant && r > 9.5) sink = r < 10 ? 1.3 * (r - 9.5) / 0.5 + 0.2 : 2.6;
    P.push([r * Math.cos(th), r * Math.sin(th)]); s.push(sink);
  }
  return { P, s };
}

test('a flat stepped-off shelf at the anterior rim is cut at the step', () => {
  const { P, s } = face(true);
  const so = stepOffSectors(P, s, [0, 0], GLENOID_DEFAULTS);
  assert.ok(so.sectors.length >= 6, `sectors ${so.sectors.length}`);
  for (const f of so.sectors) {
    const d = f.deg > 180 ? f.deg - 360 : f.deg;
    assert.ok(Math.abs(d) <= 45, `cut at ${f.deg} deg`);
    assert.ok(f.r > 8.5 && f.r < 11, `cut radius ${f.r}`);
  }
});

test('a normal rim that falls away is not cut', () => {
  const { P, s } = face(false);
  const so = stepOffSectors(P, s, [0, 0], GLENOID_DEFAULTS);
  assert.equal(so.sectors.length, 0);
});
