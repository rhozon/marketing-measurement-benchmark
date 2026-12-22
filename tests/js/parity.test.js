// The app's live numbers against R (spec section 7: "a test that checks the app's numbers match R's
// output"). app/data.json and tests/js/fixtures.json come from r/export_app.R; run with
//   node --test tests/js/
'use strict';
const test = require('node:test');
const assert = require('node:assert');
const fs = require('node:fs');
const path = require('node:path');

const ROOT = path.join(__dirname, '..', '..');
const MMB = require(path.join(ROOT, 'app', 'core.js')).MMB;
const D = JSON.parse(fs.readFileSync(path.join(ROOT, 'app', 'data.json'), 'utf8'));
const FX = JSON.parse(fs.readFileSync(path.join(__dirname, 'fixtures.json'), 'utf8'));

// relative error, absolute near zero
function close(a, b, tol) {
  return Math.abs(a - b) <= tol * Math.max(Math.abs(b), 1);
}
function assertClose(a, b, tol, what) {
  assert.ok(Number.isFinite(a), what + ': not finite (' + a + ')');
  assert.ok(close(a, b, tol), what + ': JS ' + a + ' vs R ' + b + ' (rel ' + Math.abs(a - b) / Math.abs(b) + ')');
}

test('response matches R within 1e-9', () => {
  assert.equal(FX.points.length, 300);
  const byModel = {};
  for (const p of FX.points) {
    byModel[p.model] = (byModel[p.model] || 0) + 1;
    const model = D.models[p.model];
    const r = MMB.response(model, p.mult);
    assert.equal(r.draws.length, model.n_draws);
    const tag = p.model + ' point ' + p.id;
    assertClose(MMB.mean(r.draws), p.mean, 1e-9, tag + ' mean');
    assertClose(MMB.quantile(r.draws, 0.2), p.p20, 1e-9, tag + ' p20');
    for (const [q, v] of [[0.025, p.q025], [0.1, p.q10], [0.9, p.q90], [0.975, p.q975]]) {
      assertClose(MMB.quantile(r.draws, q), v, 1e-9, tag + ' q' + q);
    }
    p.draw_index.forEach((d, i) => assertClose(r.draws[d], p.draw_value[i], 1e-9, tag + ' draw ' + d));
    p.region_mean.forEach((v, j) => assertClose(MMB.mean(r.regions[j]), v, 1e-9, tag + ' region ' + D.regions[j]));
  }
  assert.deepEqual(Object.keys(byModel).sort(), ['M1', 'M5', 'M6']);
});

test('regions add up to the national response draw by draw', () => {
  for (const p of FX.points.filter((x, i) => i % 25 === 0)) {
    const r = MMB.response(D.models[p.model], p.mult);
    for (let d = 0; d < r.draws.length; d++) {
      const s = r.regions.reduce((a, reg) => a + reg[d], 0);
      assertClose(s, r.draws[d], 1e-12, p.model + ' point ' + p.id + ' draw ' + d);
    }
  }
});

test('optimize within 0.5% of R objective', () => {
  assert.ok(FX.optimize.length >= 3);
  for (const o of FX.optimize) {
    const model = D.models[o.model];
    const tag = o.model + ' ' + o.objective + ' total ' + o.total;
    // R's own plan, evaluated by the JS response, gives R's objective
    const rPlan = MMB.objective(model, MMB.planMult(o.plan, o.current, model.k), o.objective);
    assertClose(rPlan, o.value, 1e-9, tag + ' R plan in JS');
    const js = MMB.optimize(model, { current: o.current, total: o.total, lower: o.lower, upper: o.upper,
      objective: o.objective });
    const sum = Object.values(js.plan).reduce((a, b) => a + b, 0);
    assertClose(sum, o.total, 1e-6, tag + ' total');
    for (const ch of Object.keys(o.current)) {
      assert.ok(js.plan[ch] >= o.lower[ch] * (1 - 1e-9) && js.plan[ch] <= o.upper[ch] * (1 + 1e-9), tag + ' bounds ' + ch);
    }
    assert.ok(Math.abs(js.value - o.value) <= 0.005 * Math.abs(o.value),
      tag + ': JS objective ' + js.value + ' vs R ' + o.value);
    assert.ok(js.value >= js.valueCurrent - 1e-6 * Math.abs(js.valueCurrent), tag + ' not below the scaled current plan');
  }
});

test('clampPlan respects ±30% and tv minimum', () => {
  const P = D.plan;
  const current = P.current;
  const cap = P.cap;
  for (const tvMin of [0, 0.9 * current.tv]) {
    const box = MMB.box(current, 0.3, tvMin, cap);
    const wild = {};
    Object.keys(current).forEach((ch, i) => { wild[ch] = current[ch] * (i % 2 ? 5 : 0.01); });
    wild.tv = 0;
    const c = MMB.clampPlan(wild, box);
    for (const ch of Object.keys(current)) {
      assert.ok(c[ch] >= 0.7 * current[ch] - 1e-6 && c[ch] <= 1.3 * current[ch] + 1e-6, ch + ' outside ±30%');
      if (cap[ch] !== undefined) assert.ok(c[ch] <= cap[ch] + 1e-6, ch + ' above its cap');
    }
    assert.ok(c.tv >= tvMin - 1e-6, 'tv below its minimum');
    assert.equal(c.tv, Math.max(0.7 * current.tv, tvMin));
    // a plan inside the box is left alone; anything not finite goes to the low edge
    assert.deepEqual(MMB.clampPlan(current, box), current);
    const bad = Object.assign({}, current, { video: NaN });
    assert.equal(MMB.clampPlan(bad, box).video, box.lower.video);
  }
  // the box of the app is the one R's optimizers used (ruling R43)
  const box = MMB.box(current, P.max_change, P.tv_min, cap);
  for (const ch of Object.keys(current)) {
    assertClose(box.lower[ch], P.lower[ch], 1e-9, 'lower ' + ch);
    assertClose(box.upper[ch], P.upper[ch], 1e-9, 'upper ' + ch);
  }
  // a fixed-total move keeps the total and the box
  const moved = MMB.project(Object.assign({}, current, { tv: 1e9 }), box, P.total, ['tv']);
  assertClose(Object.values(moved).reduce((a, b) => a + b, 0), P.total, 1e-9, 'projected total');
  assert.equal(moved.tv, box.upper.tv);
});

test('truth shown only for marked plans', () => {
  const names = D.marked.map((m) => m.name);
  for (const want of ['current', 'O1', 'O2', 'O3', 'O4', 'O5']) assert.ok(names.includes(want), want + ' not marked');
  for (const m of D.marked) {
    const t = MMB.truthFor(m.spend, D.marked);
    assert.ok(t !== null, m.name + ' has no truth');
    assert.equal(t.incr_true, m.incr_true);
    assert.ok(Number.isFinite(t.incr_true) && t.incr_true > 0);
  }
  // any other plan has no truth: a slider nudge, or the optimizer at another total
  const nudged = Object.assign({}, D.plan.current, { tv: D.plan.current.tv * 1.01 });
  assert.equal(MMB.truthFor(nudged, D.marked), null);
  const box = MMB.box(D.plan.current, D.plan.max_change, D.plan.tv_min, D.plan.cap);
  const js = MMB.optimize(D.models.M5, { current: D.plan.current, total: 0.95 * D.plan.total, lower: box.lower,
    upper: box.upper, objective: 'mean' });
  assert.equal(MMB.truthFor(js.plan, D.marked), null);
  assert.equal(MMB.truthFor({}, D.marked), null);
});

test('geo power and MDE match R', () => {
  assert.ok(FX.power.length > 0);
  for (const p of FX.power) {
    assertClose(MMB.power(p.lift, p.sd, p.alpha), p.power, 1e-9, 'power sd ' + p.sd + ' lift ' + p.lift);
    assertClose(MMB.mde(p.sd, p.target, p.alpha), p.mde, 1e-9, 'mde sd ' + p.sd);
  }
});

// Published text carries no internal process labels (ruling or task numbers, review names), in English
// or Portuguese: every string literal of the page scripts, and the page itself.
test('no internal labels in the published app text', () => {
  const RX = /ruling|\bR\d{2,3}\b|Task \d|Tasks \d|Review Focus|carries|ledger|controller|decis[aã]o R|decis[oõ]es R|Tarefas? \d|reajuste/i;
  for (const f of ['sim.js', 'core.js', 'index.html']) {
    const src = fs.readFileSync(path.join(ROOT, 'app', f), 'utf8');
    const strings = f === 'index.html' ? [src] : (src.match(/'(?:[^'\\\n]|\\.)*'|"(?:[^"\\\n]|\\.)*"/g) || []);
    const hits = strings.filter((x) => RX.test(x));
    assert.deepEqual(hits, [], f + ' carries internal labels');
  }
});
