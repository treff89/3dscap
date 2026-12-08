import { test } from 'node:test';
import assert from 'node:assert/strict';
import { distendCapsule } from '../src/app/scope.js';

// synthetic joint: rim radius ~18-21 mm, head radius 24 mm, articular margin 65 deg from the axis
function joint() {
  const N = 48, m = [], R = 24, zc = 4 + R;
  for (let i = 0; i < N; i++) {
    const th = -Math.PI + ((i + 0.5) * 2 * Math.PI) / N, sn = Math.sin(th), cs = Math.cos(th), ph = (115 * Math.PI) / 180;
    m.push({ zG: -2, rG: 18 + 3 * Math.abs(sn), zH: zc + R * Math.cos(ph), rH: R * Math.sin(ph),
      w: 0.25 + Math.pow(Math.max(0, -sn), 1.5) + 0.35 * cs * cs + 0.25 * Math.max(0, cs) * Math.max(0, sn) });
  }
  return { m, zc, Rc: R + 1.3 };
}

test('capsule distension: holds the target volume, opens a few mm, more when lax (drive-through)', () => {
  const { m, zc, Rc } = joint();
  const a = distendCapsule(m, zc, Rc, { volumeMl: 23.2 }), b = distendCapsule(m, zc, Rc, { volumeMl: 29.9 });
  assert.ok(Math.abs(a.volumeMl - 23.2) < 0.5 && Math.abs(b.volumeMl - 29.9) < 0.5, `${a.volumeMl} ${b.volumeMl}`);
  assert.ok(a.d > 0.5 && a.d < 6, `normal ${a.d}`);
  assert.ok(b.d > a.d, `lax ${b.d} vs normal ${a.d}`);
  const p = a.arc(0, a.d);
  assert.equal(p.length, 15);
  assert.ok(Math.abs(p[0][0] - m[0].zG) < 1e-6 && Math.abs(p[14][0] - (m[0].zH + a.d)) < 1e-6);
});

test('capsule arcs bulge away from the axis and end on their attachments, even past a semicircle', () => {
  const m = [{ zG: -1, rG: 22, zH: 36, rH: 24, w: 1 }, { zG: -3, rG: 18, zH: 5, rH: 17, w: 2 }];
  const r = distendCapsule([...m, ...m, ...m, ...m], 28, 25.3, { volumeMl: 23.2 });
  for (let i = 0; i < 2; i++) {
    const p = r.arc(i, r.d);
    assert.ok(Math.min(...p.map((x) => x[1])) >= Math.min(m[i].rG, m[i].rH) - 0.5, `meridian ${i} dips towards the axis`);
    assert.ok(Math.hypot(p[14][0] - (m[i].zH + r.d), p[14][1] - m[i].rH) < 1e-6);
  }
});
