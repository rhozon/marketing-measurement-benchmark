// The page script (app/sim.js) run on a minimal document: no browser, no jsdom and no Chart.js, as when
// the CDN does not answer. Run with
//   node --test tests/js/
'use strict';
const test = require('node:test');
const assert = require('node:assert');
const fs = require('node:fs');
const path = require('node:path');

const ROOT = path.join(__dirname, '..', '..');
const MMB = require(path.join(ROOT, 'app', 'core.js')).MMB;
const SIM = fs.readFileSync(path.join(ROOT, 'app', 'sim.js'), 'utf8');
const D = JSON.parse(fs.readFileSync(path.join(ROOT, 'app', 'data.json'), 'utf8'));

// enough of an element for sim.js
function fakeElement(tag) {
  const e = { tag, children: [], style: {}, attrs: {}, className: '', _html: '' };
  const names = () => e.className.split(' ').filter(Boolean);
  e.appendChild = (c) => { e.children.push(c); return c; };
  e.setAttribute = (k, v) => { e.attrs[k] = v; };
  e.getAttribute = (k) => (k in e.attrs ? e.attrs[k] : null);
  e.classList = {
    add: (c) => { if (!names().includes(c)) e.className = names().concat(c).join(' '); },
    remove: (c) => { e.className = names().filter((x) => x !== c).join(' '); },
    toggle: (c, on) => { if (on) e.classList.add(c); else e.classList.remove(c); }
  };
  for (const p of ['innerHTML', 'textContent']) {
    Object.defineProperty(e, p, { get: () => e._html, set: (v) => { e._html = String(v); e.children = []; } });
  }
  return e;
}
function all(e) { return [e].concat(...e.children.map(all)); }
function textOf(e) { return all(e).map((x) => x._html).join(' '); }

// Runs the page on `data` and opens every tab; an error in a tab reaches the test.
async function runPage(data, lang) {
  const root = fakeElement('div');
  root.setAttribute('data-src', 'data.json');
  const document = { documentElement: { lang }, getElementById: () => root, createElement: fakeElement };
  const window = { MMB, requestAnimationFrame: (f) => f() };   // no window.Chart
  const location = { search: '', href: 'https://example.test/app/index.html' };
  const fetch = () => Promise.resolve({ ok: true, json: () => data });
  new Function('window', 'document', 'location', 'fetch', SIM)(window, document, location, fetch);
  await new Promise((r) => setTimeout(r, 0));
  assert.ok(root.children.length > 1, 'the page did not build: ' + textOf(root));
  const tabs = root.children[0].children;
  tabs.forEach((b) => b.onclick());
  return { root, tabs, panes: root.children.slice(1) };
}

test('every tab builds without Chart.js, and the planner still shows truth and regions', async () => {
  for (const [lang, truth, region, tvNote] of [
    ['en', /true incremental sales in 2025 of/, 'Center-West', /TV cells are optimistic/g],
    ['pt-BR', /vendas incrementais verdadeiras em 2025 de/, 'Centro-Oeste', /As células de TV são otimistas/g]]) {
    const { tabs, panes } = await runPage(D, lang);
    assert.equal(tabs.length, 7);
    assert.ok(panes.every((p) => p.children.length > 0));
    const box = all(panes[0]).filter((x) => x.type === 'checkbox')[0];
    box.checked = true;
    box.onchange();
    assert.match(textOf(panes[0]), truth);
    assert.ok(all(panes[0]).some((x) => x.tag === 'td' && x._html === region), 'region table');
    assert.equal((textOf(panes[2]).match(tvNote) || []).length, 1, 'TV note shown once');
  }
});

test('the geo tab works for a channel without an M6 estimate', async () => {
  const ir = D.channel_view.iroas;
  const noValue = Object.assign({}, ir, { value: ir.value.map((v, i) => (ir.method[i] === 'M6' ? null : v)) });
  const noRow = Object.assign({}, ir, { method: ir.method.map((m) => (m === 'M6' ? 'M5' : m)) });
  for (const iroas of [noValue, noRow]) {
    const data = Object.assign({}, D, { channel_view: Object.assign({}, D.channel_view, { iroas }) });
    const geo = (await runPage(data, 'en')).panes[2];
    const card = (label) => all(geo).filter((x) => x.className === 'mmb-card' && x.children[0]._html === label)[0].children[1]._html;
    const input = all(geo).filter((x) => x.type === 'number' && x.step === 0.1)[0];
    assert.equal(input.value, '', 'expected iROAS left blank');
    assert.equal(card('Power at the expected iROAS'), 'n/a');
    assert.equal(card('Expected lift in sales'), 'n/a');
    input.value = '4';
    input.oninput();
    assert.match(card('Power at the expected iROAS'), /%$/);
  }
});

test('every class of the app carries its prefix, on the page and in the style sheet', async () => {
  const { root } = await runPage(D, 'en');
  const used = new Set(all(root).flatMap((e) => e.className.split(' ')).filter(Boolean));
  assert.deepEqual([...used].filter((c) => !c.startsWith('mmb-')), []);
  const css = fs.readFileSync(path.join(ROOT, 'app', 'sim.css'), 'utf8').replace(/\{[^{}]*\}/g, '{}');
  const styled = new Set((css.match(/\.[A-Za-z][\w-]*/g) || []).map((c) => c.slice(1)));
  assert.deepEqual([...styled].filter((c) => !c.startsWith('mmb-')), []);
  for (const c of ['mmb-on', 'mmb-main']) assert.ok(used.has(c) && styled.has(c), c + ' on the page and in the style sheet');
});

// The notes by scenario state facts of the committed Monte Carlo run (where Bayesian fits ran, how many
// replications there are): a new run that changes them fails here until the notes are rewritten.
test('the Monte Carlo notes by scenario match the committed run', () => {
  const blocks = [...SIM.matchAll(/mcScen: (\{[\s\S]*?\n {4}\})/g)].map((m) => new Function('return ' + m[1])());
  assert.equal(blocks.length, 2, 'mcScen in both languages');
  const rx = [
    { none: /^Sem MMM bayesiano|^Nenhuma réplica do MMM bayesiano/, limit: /^Nenhuma réplica do MMM bayesiano.*12 horas/,
      fast: /rodaram 100 réplicas nos cenários a a c/, geo: /^Sem linhas de teste geográfico/ },
    { none: /^No Bayesian MMM/, limit: /^No Bayesian MMM replication ran.*12-hour/,
      fast: /ran 100 replications on scenarios a to c/, geo: /^No geo test rows/ }];
  blocks.forEach((notes, i) => {
    assert.deepEqual(Object.keys(notes).sort(), Object.keys(D.mc).sort());
    for (const s of Object.keys(D.mc)) {
      const mc = D.mc[s];
      const run = JSON.parse(fs.readFileSync(path.join(ROOT, 'results', 'mc', s + '.json'), 'utf8')).notes;
      const says = (r) => notes[s].some((n) => r.test(n));
      const methods = [].concat(mc.perf.method);
      assert.equal(says(rx[i].none), mc.bayes_reps === 0, s + ': Bayesian replications');
      assert.equal(says(rx[i].limit), run.some((n) => n.includes('12 h clock ran out first')), s + ': time limit');
      assert.equal(says(rx[i].fast), mc.n < 100, s + ': fast replications');
      if ('abc'.includes(s)) assert.equal(mc.n, 100, s + ': 100 fast replications');
      assert.equal(says(rx[i].geo), !methods.some((m) => m.startsWith('G')), s + ': geo rows');
      if (says(rx[i].geo)) assert.ok(!methods.includes('M6'), s + ': no M6 without geo tests');
    }
  });
});
