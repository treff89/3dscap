import { test } from 'node:test';
import assert from 'node:assert/strict';
import { shoulderModel, PHANTOM_DEFAULTS, outlineTruth } from '../src/shoulder/phantom.js';
import { measureWithAxis, measureOutline } from '../src/shoulder/glenoid.js';
import { summary } from '../src/evidence/model.js';

test('best-fit circle on an intact circular outline', () => {
  const o = [];
  for (let b = 0; b < 720; b++) { const t = (b / 720) * 2 * Math.PI; o.push([13 * Math.cos(t), 13 * Math.sin(t) - 5]); }
  const m = measureOutline(o);
  assert.ok(Math.abs(m.D - 26) < 0.1, `D ${m.D}`);
  assert.ok(m.defectWidth < 0.2);
});

test('phantom outline: method gives the built-in defect', () => {
  const m = shoulderModel(PHANTOM_DEFAULTS);
  const t = outlineTruth(m.glenoid2);
  assert.ok(Math.abs(t.defectWidth - PHANTOM_DEFAULTS.defectMm) < 0.6, `d ${t.defectWidth}`);
  assert.ok(t.boneLossWidthPct > 20 && t.boneLossWidthPct < 26);
});

test('outcome model reproduces the reference patient', () => {
  const r = summary('ABR', { age: 25, gbl: 0, dtd: 15, episodes: 3 });
  assert.ok(r.point > 0.05 && r.point < 0.09);
  const off = summary('ABR', { age: 25, gbl: 15, dtd: -3, episodes: 4 });
  const offR = summary('ABR+R', { age: 25, gbl: 15, dtd: -3, episodes: 4 });
  assert.ok(offR.point < off.point);
});
