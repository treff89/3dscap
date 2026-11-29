// Recurrence model (literature-derived odds ratios; see research/recurrence-model.md) and outcome summaries.
// A transparent calculator, not a fitted or validated prediction model.
import EVIDENCE from './evidence.json' with { type: 'json' };

export const MODEL = EVIDENCE.model;
export const OUTCOMES = EVIDENCE.outcomes;
export const REFS = EVIDENCE.refs;

const logit = (p) => Math.log(p / (1 - p));
const expit = (x) => 1 / (1 + Math.exp(-x));

function bandOf(bands, v) {
  for (const b of bands) {
    let ok = true;
    if ('lt' in b && !(v < b.lt)) ok = false;
    if ('lte' in b && !(v <= b.lte)) ok = false;
    if ('gt' in b && !(v > b.gt)) ok = false;
    if ('gte' in b && !(v >= b.gte)) ok = false;
    if ('eq' in b && v !== b.eq) ok = false;
    if (ok) return b;
  }
  return { or: 1 };
}

function rngGauss(rnd) {
  const u = Math.max(1e-12, rnd()), v = rnd();
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
}
function draw(point, lo, hi, rnd) {
  if (!rnd || lo == null || hi == null || !(lo > 0) || !(hi > 0)) return point;
  const sd = (Math.log(hi) - Math.log(lo)) / 3.29;
  return Math.exp(Math.log(point) + sd * rngGauss(rnd));
}
function mulberry(a) {
  return () => { a = (a + 0x6D2B79F5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
}

/**
 * Patient p: { age, sex:'male'|'female', gbl (% loss), dtd (mm; null = track unknown), hsXray, hsLarge, episodes,
 *   months (since first dislocation), sport: none|nonContact|overhead|contact|collision, level: recreational|competitive,
 *   lax, revision, approach: open|arthroscopic }
 * Returns list of [name, OR, tier, sources] terms for ABR.
 */
export function termsABR(p, rnd = null) {
  const F = Object.fromEntries(MODEL.procedures.ABR.factors.map((f) => [f.id, f]));
  const t = [];
  const add = (name, spec) => { if (spec && (spec.or ?? 1) !== 1) t.push([name, draw(spec.or, spec.lo, spec.hi, rnd), spec.tier, spec.sources]); };
  add('Age', bandOf(F.age.bands, p.age));
  add('Sex', F.sex.levels[p.sex || 'male']);
  const g = F.glenoidBoneLoss;
  const known = p.dtd !== null && p.dtd !== undefined && Number.isFinite(p.dtd);
  let slope = known ? g.orPerUnit : g.orPerUnitIfTrackUnknown;
  if (rnd) slope = draw(slope, g.lo, g.hi, rnd);
  const gbl = Math.min(Math.max(0, p.gbl || 0), g.cap ?? 30);
  if (gbl > 0) t.push(['Glenoid bone loss', slope ** gbl, g.tier, g.sources]);
  const tr = F.track;
  if (known) {
    if (p.dtd < 0) add('Off-track lesion', tr.offTrack);
    else if (p.dtd < tr.nearTrack.dtdBelowMm) {
      const o = draw(tr.nearTrack.orAtZero, tr.nearTrack.lo, tr.nearTrack.hi, rnd);
      t.push(['Near-track (DTD < 10 mm)', Math.exp((Math.log(o) * (10 - p.dtd)) / 10), tr.nearTrack.tier, tr.nearTrack.sources]);
    }
  } else if (p.hsXray) add('Hill-Sachs on AP in ER', F.hillSachsRadiograph);
  if (p.hsLarge) add('Large Hill-Sachs', F.hillSachsLarge);
  add('Pre-operative episodes', bandOf(F.preopEpisodes.bands, p.episodes ?? 3));
  if ((p.episodes ?? 3) > 1 && (p.months ?? 0) > 6) add('Delay > 6 months', F.timeFromFirstDislocation);
  add('Sport type', F.sportType.levels[p.sport || 'none']);
  add('Sport level', F.sportLevel.levels[p.level || 'recreational']);
  if (p.lax) add('Hyperlaxity', F.hyperlaxity);
  if (p.revision) add('Revision surgery', F.revision);
  return t;
}

function baselineDraw(b, rnd) {
  return rnd ? expit(logit(b.risk) + ((logit(b.hi) - logit(b.lo)) / 3.29) * rngGauss(rnd)) : b.risk;
}

/** Recurrence risk for one procedure ('ABR' | 'ABR+R' | 'Latarjet'); returns {risk, terms}. */
export function risk(proc, p, horizon = 'midTerm', rnd = null) {
  let hz = 1;
  if (horizon === 'longTerm') {
    const h = MODEL.horizon.longTerm.byProcedure[proc];
    if (h) hz = draw(h.or, h.lo, h.hi, rnd);
  }
  let odds, terms = [];
  if (proc === 'ABR' || proc === 'ABR+R') {
    const base = baselineDraw(MODEL.procedures.ABR.baseline, rnd);
    odds = base / (1 - base);
    terms = termsABR(p, rnd);
    for (const tm of terms) odds *= tm[1];
    if (proc === 'ABR+R') {
      const te = MODEL.procedures['ABR+R'].treatmentEffect;
      const d = p.dtd;
      const key = Number.isFinite(d) && d < 0 ? 'offTrack' : Number.isFinite(d) && d < 10 ? 'nearTrack' : 'centralTrack';
      const s = te[key];
      const o = draw(s.or, s.lo, s.hi, rnd);
      odds *= o;
      terms.push([`Remplissage (${key === 'offTrack' ? 'off-track' : key === 'nearTrack' ? 'near-track' : 'central track'})`, o, s.tier, s.sources]);
      const a = MODEL.procedures['ABR+R'].additionalFactors[0];
      if ((p.gbl || 0) > a.threshold) {
        const sl = rnd ? draw(a.orPerUnit, 1.0001, a.hi, rnd) : a.orPerUnit;
        const o2 = sl ** (p.gbl - a.threshold);
        odds *= o2;
        terms.push([`Bone loss above ${a.threshold}% (remplissage does not restore the arc)`, o2, a.tier, a.sources]);
      }
    }
  } else {
    const L = MODEL.procedures.Latarjet;
    const base = baselineDraw(L.baseline, rnd);
    odds = base / (1 - base);
    const F = Object.fromEntries(L.factors.map((f) => [f.id, f]));
    const mul = (name, spec) => { if (spec && (spec.or ?? 1) !== 1) { const o = draw(spec.or, spec.lo, spec.hi, rnd); odds *= o; terms.push([name, o, spec.tier, spec.sources]); } };
    if (p.revision) mul('Revision surgery', F.revision);
    mul('Age', bandOf(F.age.bands, p.age));
    if (F.sportType.levels[p.sport]) mul('Sport type', F.sportType.levels[p.sport]);
    if (p.lax) mul('Hyperlaxity', F.hyperlaxity);
    const g = F.glenoidBoneLossAbove25;
    if ((p.gbl || 0) > 25) { const o = g.orPerUnit ** (p.gbl - 25); odds *= o; terms.push(['Bone loss above 25%', o, g.tier, g.sources]); }
    if (Number.isFinite(p.dtd) && p.dtd <= -7.45) mul('Persistently off-track (HSI − GT ≥ 7.45 mm)', F.persistentOffTrack);
    mul('Arthroscopic approach', F.approach.levels[p.approach || 'open']);
  }
  odds *= hz;
  return { risk: Math.min(Math.max(odds / (1 + odds), 0.01), 0.95), terms };
}

/** Point estimate + 80% interval (Monte Carlo, as specified in the model). */
export function summary(proc, p, horizon = 'midTerm', n = 3000, seed = 1) {
  const rnd = mulberry(seed);
  const xs = [];
  for (let i = 0; i < n; i++) xs.push(risk(proc, p, horizon, rnd).risk);
  xs.sort((a, b) => a - b);
  const pt = risk(proc, p, horizon);
  return { point: pt.risk, median: xs[n >> 1], lo: xs[Math.floor(n * 0.1)], hi: xs[Math.floor(n * 0.9)], terms: pt.terms };
}

/** Model flags (out-of-range warnings) that apply. */
export function flagsFor(p) {
  const out = [];
  for (const f of MODEL.flags || []) {
    const w = f.when || '';
    const m = /^(\w+)\s*(>=|<=|>|<|==)\s*(-?[\d.]+)$/.exec(w.trim());
    if (!m) continue;
    const key = { glenoidBoneLossPct: 'gbl', dtdMm: 'dtd', ageYears: 'age' }[m[1]] || m[1];
    const v = p[key];
    if (!Number.isFinite(v)) continue;
    const x = Number(m[3]);
    const ok = m[2] === '>' ? v > x : m[2] === '<' ? v < x : m[2] === '>=' ? v >= x : m[2] === '<=' ? v <= x : v === x;
    if (ok) out.push(f);
  }
  return out;
}

/** ISIS (Balg & Boileau 2007) from the inputs, for display as a cross-check. */
export function isis(p) {
  const pts = MODEL.scores?.ISIS?.points || { ageLE20: 2, competitive: 2, contactOrForcedOverhead: 1, hyperlaxity: 1, hillSachsVisibleAPinER: 2, glenoidLossOfContourAP: 2 };
  let s = 0;
  const parts = [];
  if (p.age <= 20) { s += pts.ageLE20; parts.push('age ≤ 20'); }
  if (p.level === 'competitive') { s += pts.competitive; parts.push('competitive'); }
  if (p.sport === 'contact' || p.sport === 'collision' || p.sport === 'overhead') { s += pts.contactOrForcedOverhead; parts.push('contact/overhead'); }
  if (p.lax) { s += pts.hyperlaxity; parts.push('hyperlaxity'); }
  if (p.hsPresent) { s += pts.hillSachsVisibleAPinER; parts.push('Hill-Sachs'); }
  if (p.gbl >= 10) { s += pts.glenoidLossOfContourAP; parts.push('glenoid contour loss'); }
  return { score: s, parts };
}

export function refLabel(id) {
  const r = REFS[id];
  if (!r) return id;
  return `${r.first || ''} ${r.year || ''}${r.journal ? `, ${r.journal}` : ''}`.trim();
}
