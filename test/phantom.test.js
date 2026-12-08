import { test } from 'node:test';
import assert from 'node:assert/strict';
import { shoulderModel, PHANTOM_DEFAULTS, outlineTruth } from '../src/shoulder/phantom.js';
import { measureWithAxis, measureOutline } from '../src/shoulder/glenoid.js';
import { summary } from '../src/evidence/model.js';

test('best-fit circle on a pear-shaped outline (inferior circle r 13)', () => {
  const o = [];
  for (let b = 0; b < 720; b++) {
    const t = (b / 720) * 2 * Math.PI, c = Math.cos(t), s = Math.sin(t);
    // inferior circle (y < 0) joined to a narrower superior ellipse
    o.push(s < 0 ? [13 * c, 13 * s] : [13 * c * (1 - 0.35 * s), 24 * s]);
  }
  const m = measureOutline(o);
  assert.ok(Math.abs(m.D - 26) < 0.3, `D ${m.D}`);
  assert.ok(m.defectWidth < 0.3, `d ${m.defectWidth}`);
});

test('phantom outline: method gives the built-in defect', () => {
  const m = shoulderModel(PHANTOM_DEFAULTS);
  const t = outlineTruth(m.glenoid2);
  assert.ok(Math.abs(t.defectWidth - PHANTOM_DEFAULTS.defectMm) < 1.0, `d ${t.defectWidth}`);
  assert.ok(t.boneLossWidthPct > 20 && t.boneLossWidthPct < 28);
  const intact = outlineTruth(m.outline2);
  assert.ok(intact.boneLossWidthPct < 2, `intact ${intact.boneLossWidthPct}`);
});

test('outcome model reproduces the reference patient', () => {
  const r = summary('ABR', { age: 25, gbl: 0, dtd: 15, episodes: 3 });
  assert.ok(r.point > 0.05 && r.point < 0.09);
  const off = summary('ABR', { age: 25, gbl: 15, dtd: -3, episodes: 4 });
  const offR = summary('ABR+R', { age: 25, gbl: 15, dtd: -3, episodes: 4 });
  assert.ok(offR.point < off.point);
});

test('phantom with no defect has an intact glenoid outline (defectMm 0)', () => {
  const m = shoulderModel({ ...PHANTOM_DEFAULTS, defectMm: 0 });
  const t = outlineTruth(m.glenoid2);
  assert.ok(t.height > 30, `height ${t.height}`);
  assert.ok(t.boneLossWidthPct < 2, `loss ${t.boneLossWidthPct}`);
});

test('a hand-set circle is honoured and flagged manual', () => {
  const o = [];
  for (let b = 0; b < 720; b++) { const t = (b / 720) * 2 * Math.PI, c = Math.cos(t), s = Math.sin(t); o.push(s < 0 ? [13 * c, 13 * s] : [13 * c * (1 - 0.35 * s), 24 * s]); }
  const m = measureOutline(o, { circle: { c: [0, 0], r: 14 } });
  assert.equal(m.circle.manual, true);
  assert.ok(Math.abs(m.D - 28) < 1e-6);
  assert.ok(m.defectWidth > 0.5, `a larger circle reads loss: d ${m.defectWidth}`);
});
