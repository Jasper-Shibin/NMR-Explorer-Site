// NMR-Explorer: SMILES -> 1H spectrum explorer (prototype)
import OCL from '../vendor/openchemlib/openchemlib.js';
import { predict, predictX, XNUC, multiplicity, multName } from './predict.js';
import { simulate, spinPattern, lineshape, mergeLines } from './spin.js';
import { SOLVENTS, SOLVENT_ORDER, IMPURITIES, TMS } from '../data/solvents.js';

const $ = (id) => document.getElementById(id);
const NS = 'http://www.w3.org/2000/svg';
const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const IMP_COLORS = ['#d1495b', '#00838f', '#c98a00', '#6a4c93', '#2e7d32', '#ad1457', '#795548', '#ef6c00'];
const EXAMPLES = [
  ['ethyl cinnamate', 'CCOC(=O)/C=C/c1ccccc1'], ['ethyl acetate', 'CCOC(C)=O'], ['ibuprofen', 'CC(C)Cc1ccc(cc1)C(C)C(=O)O'],
  ['styrene', 'C=Cc1ccccc1'], ['2-butanone', 'CCC(C)=O'], ['anisaldehyde', 'COc1ccc(C=O)cc1'], ['propan-1-ol', 'CCCO'],
];

const state = {
  smiles: '', solvent: 'CDCl3', mhz: 400, lw: 0.8, view: null, full: [10, -0.5], yz: 0, noise: 0, integ: true,
  sel: null, hover: null, unit: 'mol', pick: true,
  refs: { tms: { on: true, amt: 0.6 }, solv: { on: true, amt: 0.5 }, water: { on: true, amt: 0.8 } },
  imps: [], customs: [], pred: null, sim: null, table: null, nuc: '1H', tables: {},
};
let colorCounter = 0;
// observe frequency (MHz) of the chosen nucleus on a spectrometer of state.mhz (1H) MHz; 1 ppm = F0() Hz
const F0 = () => state.mhz * (XNUC[state.nuc]?.gamma || 1);
const NUC_LABEL = { '1H': '¹H', '13C': '¹³C', '19F': '¹⁹F', '31P': '³¹P' };
const SYM = () => (XNUC[state.nuc]?.sym || 'H');
const REF = { '1H': 'TMS', '13C': 'TMS', '19F': 'CFCl₃', '31P': 'H₃PO₄' };
const predFor = (smi) => (state.nuc === '1H' ? predict(OCL, state.table, smi) : predictX(OCL, state.tables[state.nuc] || {}, smi, state.nuc));
const css = (name) => getComputedStyle(document.documentElement).getPropertyValue(name).trim() || '#000';
const C = () => ({ ink: css('--ink'), mute: css('--mute'), rule: css('--rule'), blue: css('--blue'), ref: css('--ref'), bg: css('--bg'), sel: css('--sel'), panel: css('--panel') });

// ---------------------------------------------------------------- simulation
function simulateCompound() {
  const p = state.pred;
  if (!p) { state.sim = null; return; }
  const groups = p.groups.map((g) => ({ nu: g.delta * F0(), n: g.n }));
  const t0 = performance.now();
  const r = simulate(groups, p.J, { mode: 'quantum', maxDim: 256 });
  state.sim = { ...r, ms: performance.now() - t0 };
}

const findImp = (id) => state.customs.find((x) => x.id === id) || IMPURITIES.find((x) => x.id === id);
const unitText = (amt) => (state.unit === 'eq' ? `${amt.toFixed(2)} equiv` : `${amt.toFixed(1)} ${state.unit === 'wt' ? 'wt' : 'mol'} %`);
function amountRatio(imp, amt) {         // moles of impurity per mole of compound
  if (state.unit === 'eq') return amt;
  if (state.unit === 'wt') {
    const w = Math.min(amt, 99.9) / 100;
    return (w / (1 - w)) * ((state.pred?.mw || 200) / imp.mw);
  }
  return amt / 100;
}

// user-added reagent: shifts and couplings from the same predictor as the product (solvent-independent)
function customLines(imp) {
  const key = imp.id + '|' + state.nuc + '|' + state.mhz;
  if (impCache.has(key)) return impCache.get(key);
  if (!imp.preds[state.nuc]) imp.preds[state.nuc] = predFor(imp.smiles);
  const p = imp.preds[state.nuc];
  const r = simulate(p.groups.map((g) => ({ nu: g.delta * F0(), n: g.n })), p.J, { mode: 'quantum', maxDim: 256 });
  const out = { freq: r.freq, inten: r.inten, owner: r.owner, width: r.owner.map((o) => (p.groups[o].exchangeable ? 8 : 0)),
    groups: p.groups.map((g) => ({ delta: g.delta, n: g.n, width: g.exchangeable ? 8 : 0, ex: !!g.exchangeable })) };
  impCache.set(key, out);
  return out;
}

const impCache = new Map();
function impurityLines(imp) {
  if (imp.custom) return customLines(imp);
  if (state.nuc !== '1H') imp = { ...imp, groups: state.nuc === '13C' ? imp.c13 || [] : [], J: [] };
  const key = imp.id + '|' + state.nuc + '|' + state.solvent + '|' + state.mhz;
  if (impCache.has(key)) return impCache.get(key);
  const idx = imp.groups.map((g, i) => (g.at[state.solvent] == null ? -1 : i)).filter((i) => i >= 0);
  const groups = idx.map((i) => ({ nu: imp.groups[i].at[state.solvent] * F0(), n: Math.max(1, Math.round(imp.groups[i].n)) }));
  const J = idx.map(() => idx.map(() => 0));
  for (const [a, b, v] of imp.J || []) {
    const ia = idx.indexOf(a), ib = idx.indexOf(b);
    if (ia >= 0 && ib >= 0) J[ia][ib] = J[ib][ia] = v;
  }
  let r = idx.length ? simulate(groups, J) : { freq: [], inten: [], owner: [] };
  // heteronuclear splitting by one 31P (HMPA): every line becomes a 1:1 doublet
  if (idx.some((i) => imp.groups[i].P)) {
    const f2 = [], a2 = [], o2 = [];
    r.freq.forEach((f, l) => {
      const P = imp.groups[idx[r.owner[l]]].P;
      if (!P) { f2.push(f); a2.push(r.inten[l]); o2.push(r.owner[l]); return; }
      for (const sgn of [-0.5, 0.5]) { f2.push(f + sgn * P); a2.push(r.inten[l] / 2); o2.push(r.owner[l]); }
    });
    r = { freq: f2, inten: a2, owner: o2 };
  }
  // rescale groups whose n is fractional (grease) and keep per-group widths
  const out = { freq: r.freq, inten: r.inten.map((w, l) => w * imp.groups[idx[r.owner[l]]].n / Math.max(1, Math.round(imp.groups[idx[r.owner[l]]].n))),
    width: r.owner.map((o) => imp.groups[idx[o]].width || 0), owner: r.owner, groups: idx.map((i) => ({ delta: imp.groups[i].at[state.solvent], n: imp.groups[i].n, width: imp.groups[i].width || 0, ex: !!imp.groups[i].exchangeable })) };
  impCache.set(key, out);
  return out;
}

// one label per cluster: peaks of the same impurity closer than 0.15 ppm share a label
function mergeLabels(labs) {
  const out = [];
  for (const lb of [...labs].sort((a, b) => b.ppm - a.ppm)) {
    const L = out.find((o) => o.text === lb.text && Math.abs(o.last - lb.ppm) < 0.15);
    if (L) { L.sum += lb.ppm; L.k++; L.ppm = L.sum / L.k; L.last = lb.ppm; } else out.push({ ...lb, sum: lb.ppm, k: 1, last: lb.ppm });
  }
  return out;
}

// all components to draw: {name, kind, color, freq, inten, widths, labels:[{ppm,text}]}
function components() {
  const out = [];
  const col = C();
  const sv = SOLVENTS[state.solvent];
  const lw = state.lw;
  if (state.sim && state.pred) {
    const p = state.pred;
    const narrow = { freq: [], inten: [], widths: [] };
    state.sim.freq.forEach((f, l) => {
      const g = p.groups[state.sim.owner[l]];
      narrow.freq.push(f); narrow.inten.push(state.sim.inten[l]); narrow.widths.push(g.exchangeable ? 8 : lw);
    });
    const sites = siteList();
    out.push({ name: 'sample', kind: 'cmp', color: col.ink, ...narrow,
      labels: sites.map((s) => ({ ppm: s.center, text: s.label + (s.ex ? '*' : ''), site: s.label, integ: s.nH, ex: s.ex })) });
  }
  const R = state.refs;
  const ref = REF[state.nuc];
  if (R.tms.on) {
    out.push({ name: ref, kind: 'ref', color: col.ref, freq: [TMS.delta * F0()], inten: [R.tms.amt], widths: [lw], labels: [{ ppm: 0, text: ref }] });
  }
  if (R.solv.on && state.nuc === '13C') {
    (sv.c13 || []).forEach((r, k) => {
      const pat = spinPattern(r.nD, 1);
      let freq = pat.m.map((m) => r.delta * F0() + m * r.JCD), inten = pat.w.map((w) => w * R.solv.amt * 3 * (k ? 0.6 : 1));
      if (r.JCF) {
        const q = spinPattern(3, 0.5), f2 = [], a2 = [];
        freq.forEach((f, i) => q.m.forEach((m, j) => { f2.push(f + m * r.JCF); a2.push(inten[i] * q.w[j]); }));
        freq = f2; inten = a2;
      }
      out.push({ name: sv.label, kind: 'ref', color: col.ref, freq, inten, widths: freq.map(() => Math.max(lw, 1.5)), labels: [{ ppm: r.delta, text: sv.label }] });
    });
  }
  if (R.solv.on && state.nuc === '1H') {
    sv.residual.forEach((r, k) => {
      const pat = spinPattern(r.nD, 1);
      let freq = pat.m.map((m) => r.delta * F0() + m * r.JHD), inten = pat.w.map((w) => w * R.solv.amt * (k ? 0.5 : 1));
      if (sv.HF && r.nD) {           // TFE-d2 CHD next to CF3: extra 1:3:3:1 quartet from 19F
        const q = spinPattern(3, 0.5), f2 = [], a2 = [];
        freq.forEach((f, i) => q.m.forEach((m, j) => { f2.push(f + m * sv.HF); a2.push(inten[i] * q.w[j]); }));
        freq = f2; inten = a2;
      }
      out.push({ name: r.name, kind: 'ref', color: col.ref, freq, inten, widths: freq.map(() => Math.max(lw, r.nD ? 1.2 : lw)), labels: [{ ppm: r.delta, text: r.name }] });
    });
  }
  if (R.water.on && sv.water != null && state.nuc === '1H') {
    out.push({ name: 'HOD', kind: 'ref', color: col.ref, freq: [sv.water * F0()], inten: [R.water.amt], widths: [4], labels: [{ ppm: sv.water, text: 'HOD*', ex: true }] });
  }
  state.imps.forEach((it) => {
    const imp = findImp(it.id);
    const L = impurityLines(imp);
    const k = amountRatio(imp, it.amt);
    out.push({ name: imp.name, kind: 'imp', color: it.color, freq: L.freq, inten: L.inten.map((w) => w * k),
      widths: L.width.map((w) => w || lw), labels: mergeLabels(L.groups.map((g) => ({ ppm: g.delta, text: imp.name + (g.ex ? '*' : ''), ex: g.ex }))),
      regions: L.groups.map((g, gi) => {
        let half = 0;
        L.freq.forEach((f, l) => { if (L.owner[l] === gi) half = Math.max(half, Math.abs(f - g.delta * F0())); });
        const pad = half + 3 * (g.width || lw) + 2;
        return { hi: g.delta + pad / F0(), lo: g.delta - pad / F0(), nH: g.n * k, name: imp.name };
      }) });
  });
  return out;
}

function siteList() {
  const p = state.pred;
  if (!p || !state.sim) return [];
  const map = new Map();
  p.groups.forEach((g, gi) => {
    if (!map.has(g.label)) map.set(g.label, { label: g.label, groups: [], nH: 0, delta: g.delta, sw: 0, sf: 0 });
    const s = map.get(g.label);
    s.groups.push(gi); s.nH += g.n; s.ex = s.ex || !!g.exchangeable;
  });
  state.sim.freq.forEach((f, l) => {
    const s = map.get(p.groups[state.sim.owner[l]].label);
    s.sw += state.sim.inten[l]; s.sf += f * state.sim.inten[l];
  });
  for (const s of map.values()) s.center = s.sw ? s.sf / s.sw / F0() : s.delta;
  return [...map.values()].sort((a, b) => b.center - a.center);
}

// ---------------------------------------------------------------- spectrum plot
const M = { l: 12, r: 12, t: 34, b: 56 };
function fullRange(comps) {
  const R = { '1H': [10, -0.5, 0.5, 16, -2], '13C': [220, -5, 5, 250, -20], '19F': [0, -100, 10, 100, -300], '31P': [60, -20, 10, 300, -300] }[state.nuc];
  let [hi, lo] = R;
  for (const c of comps) for (const f of c.freq) { const p = f / F0(); hi = Math.max(hi, p + R[2]); lo = Math.min(lo, p - R[2]); }
  return [Math.min(hi, R[3]), Math.max(lo, R[4])];
}

function sampleGrid(view, W, comps) {
  const [hi, lo] = view;
  const n = Math.max(200, Math.round(2 * W));
  const xs = [];
  for (let i = 0; i <= n; i++) xs.push(lo + ((hi - lo) * i) / n);
  for (const c of comps) for (const f of c.freq) { const p = f / F0(); if (p > lo && p < hi) xs.push(p); }
  xs.sort((a, b) => a - b);
  return xs;
}

function evalComp(c, xsHz) {
  // group lines by width so each lineshape call has one width
  const byW = new Map();
  c.freq.forEach((f, i) => { const w = c.widths[i]; if (!byW.has(w)) byW.set(w, { f: [], a: [] }); byW.get(w).f.push(f); byW.get(w).a.push(c.inten[i]); });
  const y = new Float64Array(xsHz.length);
  for (const [w, g] of byW) { const part = lineshape(xsHz, g.f, g.a, w); for (let i = 0; i < y.length; i++) y[i] += part[i]; }
  return y;
}

// Noise: white Gaussian noise on fixed digital points 0.25 Hz apart (independent of zoom), from an
// integer hash, so neighbouring points are uncorrelated. Raising the noise slider also lowers the
// signal, as for a more dilute sample or fewer scans: S/N falls from both sides.
const DIGITAL_HZ = 0.25;
function hash01(i, salt) {
  let h = Math.imul(i ^ 0x9e3779b9, 0x85ebca6b) ^ Math.imul(salt, 0xc2b2ae35);
  h ^= h >>> 16; h = Math.imul(h, 0x7feb352d); h ^= h >>> 15; h = Math.imul(h, 0x846ca68b); h ^= h >>> 16;
  return ((h >>> 0) + 0.5) / 4294967296;
}
function noiseAt(ppm) {
  const i = Math.round((ppm * F0()) / DIGITAL_HZ);
  return Math.sqrt(-2 * Math.log(hash01(i, 1))) * Math.cos(2 * Math.PI * hash01(i, 2));
}
const signalScale = () => 1 / (1 + 1.5 * state.noise);
const noiseSigma = (ref) => 0.03 * state.noise * ref;
// height of the tallest compound line over the whole spectrum (stable when zooming)
function refHeight(comps) {
  const c = comps.find((x) => x.kind === 'cmp') || comps[0];
  if (!c || !c.freq.length) return 1;
  return Math.max(...evalComp(c, c.freq), 1e-9);
}

function bucketPath(xs, y, X, Y) {
  let d = '', last = null, mn = 0, mx = 0;
  const flush = () => { if (last === null) return; d += (d ? 'L' : 'M') + last.toFixed(1) + ',' + Y(mx).toFixed(1); if (mn !== mx) d += 'L' + last.toFixed(1) + ',' + Y(mn).toFixed(1) + 'L' + last.toFixed(1) + ',' + Y(mx).toFixed(1); };
  for (let i = xs.length - 1; i >= 0; i--) {           // high ppm (left) first
    const px = Math.round(X(xs[i]) * 2) / 2;
    if (px !== last) { flush(); last = px; mn = mx = y[i]; } else { mn = Math.min(mn, y[i]); mx = Math.max(mx, y[i]); }
  }
  flush();
  return d;
}

// integration regions (compound sites and impurity groups), merged where they overlap; each has
// its area and a running-sum curve computed on its own fine grid, so values do not depend on the zoom
const PICK_TOP = 96;
function integrationRegions(comps) {
  const items = [];
  const p = state.pred;
  if (p && state.sim) for (const st of siteList()) {
    let lo = Infinity, hi = -Infinity, ex = false;
    state.sim.freq.forEach((f, l) => { const o = state.sim.owner[l]; if (st.groups.includes(o)) { lo = Math.min(lo, f); hi = Math.max(hi, f); ex = ex || p.groups[o].exchangeable; } });
    const pad = 3 * (ex ? 8 : state.lw) + 2;
    items.push({ hi: (hi + pad) / F0(), lo: (lo - pad) / F0(), nH: st.nH, sites: [st.label], imp: false });
  }
  for (const c of comps) if (c.kind === 'imp' && c.regions) for (const r of c.regions) items.push({ ...r, sites: [], imp: true });
  items.sort((a, b) => b.hi - a.hi);
  const regs = [];
  for (const it of items) {
    const L = regs[regs.length - 1];
    if (L && it.hi >= L.lo - 0.003) { L.lo = Math.min(L.lo, it.lo); L.nH += it.nH; L.sites.push(...it.sites); L.imp = L.imp || it.imp; } else regs.push({ ...it, sites: [...it.sites] });
  }
  for (const r of regs) {
    const n = 300, xs = [];
    for (let i = 0; i <= n; i++) xs.push(r.hi - ((r.hi - r.lo) * i) / n);
    const hz = xs.map((x) => x * F0());
    const y = new Float64Array(xs.length);
    for (const c of comps) { const yy = evalComp(c, hz); for (let i = 0; i < y.length; i++) y[i] += yy[i]; }
    const k = signalScale(), sg = noiseSigma(state.noiseRef || 1);
    for (let i = 0; i < y.length; i++) y[i] = y[i] * k + (sg ? noiseAt(xs[i]) * sg : 0);
    let cum = 0;
    r.pts = [[xs[0], 0]];
    for (let i = 1; i < xs.length; i++) { cum += ((y[i] + y[i - 1]) / 2) * (xs[i - 1] - xs[i]); r.pts.push([xs[i], cum]); }
    r.area = cum;
  }
  return regs;
}

let lastPlot = null;
function drawSpec() {
  const svg = $('spec');
  const W = svg.clientWidth, H = svg.clientHeight;
  if (!W || !H) return;
  const col = C();
  const comps = components();
  state.full = fullRange(comps);
  if (!state.view) state.view = [...state.full];
  const [hi, lo] = state.view;
  const X = (p) => M.l + ((hi - p) / (hi - lo)) * (W - M.l - M.r);
  const xs = sampleGrid(state.view, W, comps);
  const xsHz = xs.map((p) => p * F0());
  const ys = comps.map((c) => evalComp(c, xsHz));
  const tot = new Float64Array(xs.length);
  ys.forEach((y) => y.forEach((v, i) => { tot[i] += v; }));
  // the vertical scale follows the noise-free spectrum; noise then lowers the peaks and roughens the baseline
  let ymax = 0;
  for (const v of tot) ymax = Math.max(ymax, v);
  const ref = refHeight(comps);
  state.noiseRef = ref;
  const kS = signalScale(), sg = noiseSigma(ref);
  if (state.noise > 0) {
    ys.forEach((y) => { for (let i = 0; i < y.length; i++) y[i] *= kS; });
    for (let i = 0; i < xs.length; i++) tot[i] = tot[i] * kS + noiseAt(xs[i]) * sg;
  }
  ymax = Math.max(ymax, 1e-9) / 2 ** state.yz * 1.08;
  const top = state.pick ? PICK_TOP : M.t;
  const Y = (v) => H - M.b - (Math.min(v, ymax * 1.02) / ymax) * (H - top - M.b);
  let s = `<rect x="0" y="0" width="${W}" height="${H}" fill="${col.bg}"/>`;
  // axis
  const span = hi - lo, step = niceStep(span / Math.max(3, Math.floor((W - M.l - M.r) / 70)));
  s += `<line x1="${M.l}" x2="${W - M.r}" y1="${H - M.b}" y2="${H - M.b}" stroke="${col.ink}" stroke-width="1"/>`;
  const dec = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
  for (let t = Math.ceil(lo / step) * step; t <= hi + 1e-9; t += step) {
    const x = X(t);
    s += `<line x1="${x}" x2="${x}" y1="${H - M.b}" y2="${H - M.b + 5}" stroke="${col.ink}"/><text x="${x}" y="${H - M.b + 18}" text-anchor="middle" font-size="12" fill="${col.ink}">${t.toFixed(dec)}</text>`;
  }
  s += `<text x="${W - M.r}" y="${H - 4}" text-anchor="end" font-size="12" fill="${col.mute}">δ (ppm) · ${NUC_LABEL[state.nuc]} ${state.nuc === '1H' ? state.mhz : F0().toFixed(1)} MHz${state.nuc === '1H' ? '' : ' {¹H}'} · ${esc(SOLVENTS[state.solvent].label)}</text>`;
  // coloured traces for impurities and reference peaks
  comps.forEach((c, k) => {
    if (c.kind === 'cmp') return;
    const d = bucketPath(xs, ys[k], X, Y);
    if (d) s += `<path d="${d}" fill="none" stroke="${c.color}" stroke-width="1.6" opacity="0.9"/>`;
  });
  const sites = siteList();
  // highlighted site (hovered on the structure or table, else selected): its own lines, shaded
  const hl = sites.find((x) => x.label === (state.hover || state.sel));
  if (hl && state.sim) {
    const f = [], a = [], w = [];
    state.sim.freq.forEach((fr, l) => { const o = state.sim.owner[l]; if (hl.groups.includes(o)) { f.push(fr); a.push(state.sim.inten[l]); w.push(state.pred.groups[o].exchangeable ? 8 : state.lw); } });
    const y = evalComp({ freq: f, inten: a, widths: w }, xsHz).map((v) => v * kS);
    const d = bucketPath(xs, y, X, Y);
    if (d) s += `<path d="${d}L${X(xs[0])},${Y(0)}L${X(xs[xs.length - 1])},${Y(0)}Z" fill="${col.blue}" fill-opacity="0.28" stroke="${col.blue}" stroke-width="1.6"/>`;
  }
  // total trace
  s += `<path d="${bucketPath(xs, tot, X, Y)}" fill="none" stroke="${col.ink}" stroke-width="1"/>`;
  // peak picking: ppm of every line along the top, with leader lines, as printed by NMR software
  if (state.pick) {
    const thr = Math.max(ymax * 0.04 * kS, 4 * sg);
    const pk = [];
    for (let i = 1; i < xs.length - 1; i++) if (tot[i] > thr && tot[i] >= tot[i - 1] && tot[i] > tot[i + 1]) pk.push({ p: xs[i], v: tot[i], x: X(xs[i]) });
    pk.sort((a, b) => a.x - b.x);
    let m = [];
    for (const q of pk) { const L = m[m.length - 1]; if (L && q.x - L.x < 1.5) { if (q.v > L.v) m[m.length - 1] = q; } else m.push(q); }
    const gap = 11, maxN = Math.floor((W - M.l - M.r) / gap);
    if (m.length > maxN) m = [...m].sort((a, b) => b.v - a.v).slice(0, maxN).sort((a, b) => a.x - b.x);
    const sx = m.map((q) => q.x), n = sx.length;
    for (let i = 1; i < n; i++) sx[i] = Math.max(sx[i], sx[i - 1] + gap);
    if (n && sx[n - 1] > W - M.r - 4) { sx[n - 1] = W - M.r - 4; for (let i = n - 2; i >= 0; i--) sx[i] = Math.min(sx[i], sx[i + 1] - gap); }
    const dp = hi - lo < 1.5 ? 3 : 2;
    m.forEach((q, i) => {
      s += `<text transform="translate(${(sx[i] + 3.5).toFixed(1)},46) rotate(-90)" font-size="10.5" fill="${col.ink}">${q.p.toFixed(dp)}</text>`;
      s += `<path d="M${sx[i].toFixed(1)},49V54L${q.x.toFixed(1)},64V70" fill="none" stroke="${col.mute}" stroke-width="0.7"/>`;
    });
  }
  // labels
  const placed = [];
  const peakTop = (p) => {
    const x0 = X(p);
    let best = 0;
    for (let i = 0; i < xs.length; i++) if (Math.abs(X(xs[i]) - x0) < 6) best = Math.max(best, tot[i]);
    return Y(best);
  };
  const cands = [];
  comps.forEach((c) => c.labels.forEach((lb) => { if (lb.ppm < hi && lb.ppm > lo) cands.push({ ...lb, color: c.kind === 'cmp' ? col.blue : c.color, kind: c.kind }); }));
  cands.sort((a, b) => peakTop(a.ppm) - peakTop(b.ppm));
  for (const lb of cands) {
    const x = X(lb.ppm), top = peakTop(lb.ppm);
    const w = lb.text.length * 7 + 6, h = 14;
    let y = top - 6;
    const hit = (yy) => placed.some((b) => Math.abs(b.x - x) < (b.w + w) / 2 && Math.abs(b.y - yy) < h);
    let guard = 0;
    while (hit(y) && guard++ < 40) y -= h;
    y = Math.max(state.pick ? PICK_TOP - 8 : 12, y);
    placed.push({ x, y, w });
    if (top - y > 12) s += `<line x1="${x}" x2="${x}" y1="${y + 3}" y2="${top - 2}" stroke="${lb.color}" stroke-width="0.7" stroke-dasharray="2 2"/>`;
    const sel = lb.site && lb.site === state.sel;
    s += `<text x="${x}" y="${y}" text-anchor="middle" font-size="${lb.kind === 'cmp' ? 13 : 12}" font-weight="${lb.kind === 'cmp' ? 700 : 500}" fill="${lb.color}" paint-order="stroke" stroke="${col.bg}" stroke-width="3"${lb.site ? ` data-site="${esc(lb.site)}" style="cursor:pointer"` : ''}>${esc(lb.text)}${sel ? ' ◂' : ''}</text>`;
  }
  // integrals: red running-sum curve over each integration region, value under the axis.
  // Values are measured from the trace (so overlapping impurities count) and scaled so that the
  // reference region (the selected peak, else the highest-field compound peak) equals its H count.
  if (state.integ) {
    const regs = integrationRegions(comps);
    let refR = regs.find((r) => r.sites.includes(state.sel)) || [...regs].reverse().find((r) => r.sites.length && !r.imp) || [...regs].reverse().find((r) => r.sites.length);
    const unit = refR ? refR.area / refR.nH : null;
    const maxA = Math.max(...regs.map((r) => r.area), 1e-12);
    const k = 0.45 * (H - top - M.b) / maxA;
    const base = H - M.b - 4;
    const lastX = [-1e9, -1e9];
    for (const r of regs) {
      if (r.lo >= hi || r.hi <= lo) continue;
      const pts = r.pts.filter(([p]) => p <= hi && p >= lo);
      if (pts.length > 1) s += `<path d="${pts.map(([p, c], i) => (i ? 'L' : 'M') + X(p).toFixed(1) + ',' + (base - c * k).toFixed(1)).join('')}" fill="none" stroke="#d62828" stroke-width="1.4"/>`;
      const x0 = X(Math.min(r.hi, hi)), x1 = X(Math.max(r.lo, lo)), xc = (x0 + x1) / 2;
      s += `<path d="M${x0},${H - M.b + 22}v4H${x1}v-4" fill="none" stroke="#d62828" stroke-width="0.8"/>`;
      const row = xc - lastX[0] > 30 ? 0 : xc - lastX[1] > 30 ? 1 : -1;
      if (unit && row >= 0) { s += `<text x="${xc}" y="${H - M.b + 37 + row * 12}" text-anchor="middle" font-size="11" fill="#d62828">${(r.area / unit).toFixed(2)}</text>`; lastX[row] = xc; }
    }
  }
  s += `<line id="cross" x1="-10" x2="-10" y1="${top - 10}" y2="${H - M.b}" stroke="${col.blue}" stroke-width="0.7" opacity="0.6"/><rect id="zbox" x="0" y="${top - 10}" width="0" height="${H - top - M.b + 10}" fill="${col.blue}" opacity="0.12"/>`;
  svg.innerHTML = s;
  const exShown = cands.some((c) => c.ex);
  $('exNote').innerHTML = exShown ? '<b>*</b> OH, NH or water (HOD) peak. Its position varies with concentration, temperature and pH (and water content), it is often broad, and in CD₃OD or D₂O it can exchange with deuterium and disappear. Do not use it alone to identify a compound.' : '';
  lastPlot = { X, W, H, hi, lo, xs, tot, ymax, comps, ys };
  drawOverview(comps);
}

function niceStep(raw) {
  const p = 10 ** Math.floor(Math.log10(raw));
  const f = raw / p;
  return (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * p;
}

function drawOverview(comps) {
  const svg = $('ovw');
  const W = svg.clientWidth, H = svg.clientHeight;
  if (!W) return;
  const col = C();
  const [hi, lo] = state.full;
  const X = (p) => 4 + ((hi - p) / (hi - lo)) * (W - 8);
  const xs = sampleGrid(state.full, W / 2, comps);
  const xsHz = xs.map((p) => p * F0());
  const tot = new Float64Array(xs.length);
  comps.forEach((c) => { const y = evalComp(c, xsHz); y.forEach((v, i) => { tot[i] += v; }); });
  const ym = Math.max(...tot, 1e-9);
  const Y = (v) => H - 4 - (v / ym) * (H - 8);
  const [vh, vl] = state.view;
  svg.innerHTML = `<rect width="${W}" height="${H}" fill="${col.panel}"/><rect x="${X(vh)}" y="1" width="${Math.max(2, X(vl) - X(vh))}" height="${H - 2}" fill="${col.sel}" stroke="${col.blue}"/><path d="${bucketPath(xs, tot, X, Y)}" fill="none" stroke="${col.ink}" stroke-width="0.8"/>`;
}

// ---------------------------------------------------------------- structure
function drawStruct() {
  const svg = $('struct');
  const W = svg.clientWidth, H = svg.clientHeight;
  const p = state.pred;
  const col = C();
  if (!p || !W) { svg.innerHTML = ''; return; }
  const m = p.mol;
  const n = m.getAllAtoms();
  let minX = 1e9, maxX = -1e9, minY = 1e9, maxY = -1e9;
  for (let i = 0; i < n; i++) { const x = m.getAtomX(i), y = m.getAtomY(i); minX = Math.min(minX, x); maxX = Math.max(maxX, x); minY = Math.min(minY, y); maxY = Math.max(maxY, y); }
  let L = 0;
  for (let b = 0; b < m.getAllBonds(); b++) { const a = m.getBondAtom(0, b), c = m.getBondAtom(1, b); L += Math.hypot(m.getAtomX(a) - m.getAtomX(c), m.getAtomY(a) - m.getAtomY(c)); }
  L = m.getAllBonds() ? L / m.getAllBonds() : 1;
  const sc = Math.min(44 / L, (W - 50) / Math.max(maxX - minX, 1e-6), (H - 50) / Math.max(maxY - minY, 1e-6));
  const ox = W / 2 - ((minX + maxX) / 2) * sc, oy = H / 2 - ((minY + maxY) / 2) * sc;
  const P = (i) => [ox + m.getAtomX(i) * sc, oy + m.getAtomY(i) * sc];
  const BL = L * sc;
  let s = '';
  // selection halo
  const selAtoms = new Set();
  const hov = new Set();
  if (state.sel) p.groups.forEach((g) => { if (g.label === state.sel) g.parents.forEach((a) => selAtoms.add(a)); });
  if (state.hover) p.groups.forEach((g) => { if (g.label === state.hover) g.parents.forEach((a) => hov.add(a)); });
  for (const a of selAtoms) { const [x, y] = P(a); s += `<circle cx="${x}" cy="${y}" r="${BL * 0.42}" fill="${col.sel}" stroke="${col.blue}" stroke-width="1.5"/>`; }
  for (const a of hov) if (!selAtoms.has(a)) { const [x, y] = P(a); s += `<circle cx="${x}" cy="${y}" r="${BL * 0.42}" fill="${col.sel}" stroke="${col.blue}" stroke-width="1" stroke-dasharray="3 2"/>`; }
  const labelled = (i) => m.getAtomicNo(i) !== 6 || m.getAtomCharge(i) !== 0;
  for (let b = 0; b < m.getAllBonds(); b++) {
    const a = m.getBondAtom(0, b), c = m.getBondAtom(1, b);
    let [x1, y1] = P(a), [x2, y2] = P(c);
    const dx = x2 - x1, dy = y2 - y1, len = Math.hypot(dx, dy) || 1;
    const ux = dx / len, uy = dy / len;
    const sh1 = labelled(a) ? 9 : 0, sh2 = labelled(c) ? 9 : 0;
    x1 += ux * sh1; y1 += uy * sh1; x2 -= ux * sh2; y2 -= uy * sh2;
    const order = m.getBondOrder(b);
    s += `<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="${col.ink}" stroke-width="1.6" stroke-linecap="round"/>`;
    if (order >= 2) {
      // second line on the side where the neighbours are (inside rings)
      let sx = 0, sy = 0;
      for (const at of [a, c]) for (let k = 0; k < m.getConnAtoms(at); k++) { const o = m.getConnAtom(at, k); if (o === a || o === c) continue; const [px, py] = P(o); sx += px - (x1 + x2) / 2; sy += py - (y1 + y2) / 2; }
      let side = Math.sign(-uy * sx + ux * sy) || 1;
      const off = BL * 0.16, sh = BL * 0.14;
      const lines = order === 3 ? [1, -1] : [side];
      for (const sd of lines) {
        const nx = -uy * off * sd, ny = ux * off * sd;
        s += `<line x1="${x1 + nx + ux * sh}" y1="${y1 + ny + uy * sh}" x2="${x2 + nx - ux * sh}" y2="${y2 + ny - uy * sh}" stroke="${col.ink}" stroke-width="1.6" stroke-linecap="round"/>`;
      }
    }
  }
  for (let i = 0; i < n; i++) {
    if (!labelled(i)) continue;
    const [x, y] = P(i);
    const h = m.getAllHydrogens(i);
    const q = m.getAtomCharge(i);
    const t = m.getAtomLabel(i) + (h ? 'H' + (h > 1 ? h : '') : '') + (q ? (q > 0 ? '+' : '−') : '');
    s += `<text x="${x}" y="${y + 5}" text-anchor="middle" font-size="14" font-weight="600" fill="${col.ink}">${esc(t)}</text>`;
  }
  // proton site letters
  for (let i = 0; i < n; i++) {
    const labs = [...new Set(p.groups.filter((g) => g.parents.includes(i)).map((g) => g.label))];
    if (!labs.length) continue;
    const [x, y] = P(i);
    let vx = 0, vy = 0;
    for (let k = 0; k < m.getConnAtoms(i); k++) { const [px, py] = P(m.getConnAtom(i, k)); vx += px - x; vy += py - y; }
    let len = Math.hypot(vx, vy);
    if (len < 1e-6) { vx = 0; vy = -1; len = 1; }
    const d = labelled(i) ? BL * 0.62 : BL * 0.42;
    const lx = x - (vx / len) * d, ly = y - (vy / len) * d;
    const sel = labs.includes(state.sel);
    s += `<circle cx="${lx}" cy="${ly}" r="10" fill="transparent" data-site="${esc(labs[0])}" style="cursor:pointer"/><text x="${lx}" y="${ly + 4}" text-anchor="middle" font-size="13" font-weight="700" fill="${col.blue}" data-site="${esc(labs[0])}" style="cursor:pointer"${sel ? ' text-decoration="underline"' : ''}>${esc(labs.map((l) => l + (p.groups.some((g) => g.label === l && g.exchangeable) ? '*' : '')).join(','))}</text>`;
  }
  svg.innerHTML = s;
}

// ---------------------------------------------------------------- multiplet panel
function drawMult() {
  const svg = $('mult');
  const W = svg.clientWidth, H = svg.clientHeight;
  const col = C();
  const p = state.pred;
  const site = siteList().find((s) => s.label === state.sel);
  if (!p || !site || !W) { svg.innerHTML = ''; $('multTitle').textContent = 'Multiplet'; $('multInfo').textContent = 'Click a peak or a letter on the structure.'; $('jlist').innerHTML = ''; return; }
  const gi = site.groups[0];
  const mu = multiplicity(p.groups, p.J, gi, F0());
  const f = [], a = [];
  state.sim.freq.forEach((fr, l) => { if (site.groups.includes(state.sim.owner[l])) { f.push(fr); a.push(state.sim.inten[l]); } });
  const c = site.center * F0();
  const treeW = mu.parts.reduce((s2, q) => s2 + q.n * q.J, 0);
  let half = Math.max(...f.map((x) => Math.abs(x - c)), treeW / 2) + 4 * state.lw + 4;
  if (p.groups[gi].exchangeable) half = 40;
  const X = (hz) => 20 + ((hz + half) / (2 * half)) * (W - 40);   // Hz relative; drawn high->low left->right
  const Xp = (hz) => X(-hz);
  const n = Math.round(W * 2);
  const xs = [];
  for (let i = 0; i <= n; i++) xs.push(c - half + (2 * half * i) / n);
  f.forEach((x) => xs.push(x));
  xs.sort((x, y) => x - y);
  const y = lineshape(xs, f, a, p.groups[gi].exchangeable ? 8 : state.lw);
  const ym = Math.max(...y, 1e-9) * 1.05;
  const top = H * 0.42, base = H - 30;
  const Y = (v) => base - (v / ym) * (base - top);
  let s = '';
  // splitting tree (first order)
  if (mu.parts.length && mu.parts.length <= 4) {
    const levels = mu.parts.length;
    const lh = (top - 22) / (levels + 1);
    let nodes = [0];
    s += `<line x1="${Xp(0)}" x2="${Xp(0)}" y1="10" y2="${10 + lh * 0.6}" stroke="${col.blue}" stroke-width="1.4"/>`;
    mu.parts.forEach((q, k) => {
      const y0 = 10 + lh * 0.6 + lh * k, y1 = y0 + lh * 0.6;
      const next = [];
      for (const nd of nodes) for (let j = 0; j <= q.n; j++) {
        const pos = nd + (j - q.n / 2) * q.J;
        next.push(pos);
        s += `<line x1="${Xp(nd)}" y1="${y0}" x2="${Xp(pos)}" y2="${y1}" stroke="${col.blue}" stroke-width="1.1"/><line x1="${Xp(pos)}" y1="${y1}" x2="${Xp(pos)}" y2="${y1 + lh * 0.4}" stroke="${col.blue}" stroke-width="1.1"/>`;
      }
      s += `<text x="${W - 6}" y="${y1}" text-anchor="end" font-size="12" fill="${col.blue}" paint-order="stroke" stroke="${col.bg}" stroke-width="3">J = ${q.J.toFixed(1)} Hz × ${q.n}H</text>`;
      nodes = next;
    });
  }
  s += `<path d="${xs.map((x, i) => (i ? 'L' : 'M') + Xp(x - c).toFixed(1) + ',' + Y(y[i]).toFixed(1)).join('')}" fill="none" stroke="${col.ink}" stroke-width="1.3"/>`;
  s += `<line x1="20" x2="${W - 20}" y1="${base}" y2="${base}" stroke="${col.ink}"/>`;
  const st = niceStep((2 * half) / 6);
  for (let t = Math.ceil(-half / st) * st; t <= half; t += st) s += `<line x1="${Xp(t)}" x2="${Xp(t)}" y1="${base}" y2="${base + 4}" stroke="${col.ink}"/><text x="${Xp(t)}" y="${base + 17}" text-anchor="middle" font-size="11" fill="${col.mute}">${t > 0 ? '+' : ''}${t.toFixed(st < 1 ? 1 : 0)}</text>`;
  s += `<text x="${W - 20}" y="${H - 1}" text-anchor="end" font-size="11" fill="${col.mute}">Hz from ${site.center.toFixed(3)} ppm</text>`;
  svg.innerHTML = s;
  $('multTitle').textContent = `Peak ${site.label}: δ ${site.center.toFixed(2)} ppm, ${multName(mu.short)} (${mu.short.replace(' (2nd order)', '')}), ${site.nH}${SYM()}`;
  $('multInfo').textContent = mu.short.includes('2nd') ? 'The tree is the first-order picture; the trace is the full simulation, so second-order effects (roofing, extra lines) show up in the trace only.'
    : 'Each level of the tree splits every line by one coupling constant. Edit J below to see the pattern change.';
  // editable J list
  const partners = [];
  p.groups.forEach((g, k) => { if (!site.groups.includes(k) && p.J[gi][k]) partners.push(k); });
  const seen = new Set();
  $('jlist').innerHTML = partners.filter((k) => { const key = p.groups[k].label + p.J[gi][k]; if (seen.has(key)) return false; seen.add(key); return true; })
    .map((k) => `<label>J(${esc(site.label)},${esc(p.groups[k].label)}) ${esc(p.Jtype[gi][k] || '')} <input type="number" step="0.1" data-j="${k}" value="${p.J[gi][k]}"> Hz</label>`).join('') || '<span class="sub">no couplings</span>';
}

// ---------------------------------------------------------------- tables and panels
function drawTable() {
  const p = state.pred;
  const tb = $('tbody');
  if (!p) { tb.innerHTML = ''; return; }
  tb.innerHTML = siteList().map((s) => {
    const g = p.groups[s.groups[0]];
    const mu = multiplicity(p.groups, p.J, s.groups[0], F0());
    const js = mu.parts.map((q) => `${q.J.toFixed(1)}${q.n > 1 ? ` (${q.n}H)` : ''}`).join(', ') || '–';
    const src = g.spheres ? `${g.spheres - 1}-bond environment matched · ${g.count} value${g.count === 1 ? '' : 's'} · ±${g.sd.toFixed(2)}` : 'no match: generic value';
    return `<tr data-site="${esc(s.label)}"${s.label === state.sel ? ' class="selrow"' : ''}><td><b>${esc(s.label)}${s.ex ? '*' : ''}</b></td><td class="n"><input type="number" step="0.01" data-delta="${esc(s.label)}" value="${g.delta.toFixed(2)}" aria-label="shift of ${esc(s.label)}"></td><td class="n">${s.nH}</td><td>${esc(mu.short.replace(' (2nd order)', ''))} · ${esc(multName(mu.short))}${g.exchangeable ? ' (exchangeable)' : ''}</td><td class="n">${esc(js)}</td><td class="src">${esc(src)}</td></tr>`;
  }).join('');
}

const sortKey = (t) => t.replace(/^(n-|tert-|N,N-|[\d,]+-)/, '').toLowerCase();
function drawRefs() {
  const sv = SOLVENTS[state.solvent];
  const rows = [['tms', REF[state.nuc] + (state.nuc === '19F' || state.nuc === '31P' ? ' (reference)' : ''), '0.00']];
  if (state.nuc === '1H') rows.push(['solv', `residual ${sv.residual[0].name}`, sv.residual.map((r) => r.delta.toFixed(2)).join(', ')]);
  if (state.nuc === '13C' && sv.c13?.length) rows.push(['solv', `solvent ${sv.label}`, sv.c13.map((r) => r.delta.toFixed(2)).join(', ')]);
  if (sv.water != null && state.nuc === '1H') rows.push(['water', 'water (HOD)', `${sv.water.toFixed(2)}`]);
  $('refs').innerHTML = rows.map(([k, nm, d]) => {
    const r = state.refs[k];
    return `<div class="row"><label class="nm"><input type="checkbox" data-ref="${k}"${r.on ? ' checked' : ''}> ${esc(nm)}</label><span class="sub">${esc(d)} ppm</span><input type="range" min="0" max="3" step="0.05" value="${r.amt}" data-refamt="${k}" aria-label="${esc(nm)} amount"><span class="val sub">${r.amt.toFixed(2)} × one sample ${SYM()}</span></div>`;
  }).join('');
  const gs = (im) => (state.nuc === '1H' ? im.groups : state.nuc === '13C' ? im.c13 || [] : []);
  const avail = IMPURITIES.filter((im) => gs(im).some((g) => g.at[state.solvent] != null))
    .sort((a, b) => sortKey(a.full).localeCompare(sortKey(b.full)));
  $('impAdd').disabled = !avail.length;
  $('impNone').textContent = avail.length ? '' : `The impurity table (Fulmer et al.) has no ${NUC_LABEL[state.nuc]} data; add your own reagents below.`;
  $('impSel').innerHTML = avail.map((im) => `<option value="${im.id}">${esc(im.full)}${im.name !== im.full ? ` (${esc(im.name)})` : ''}</option>`).join('');
}

function drawImps() {
  $('imps').innerHTML = state.imps.map((it, k) => {
    const imp = findImp(it.id);
    const ig = state.nuc === '1H' ? imp.groups : state.nuc === '13C' ? imp.c13 || [] : [];
    const ok = imp.custom || ig.some((g) => g.at[state.solvent] != null);
    const rng = state.unit === 'eq' ? 'min="0" max="2" step="0.01"' : 'min="0" max="20" step="0.1"';
    const note = imp.custom ? `<span class="sub" title="${esc(imp.smiles)}">your reagent · predicted shifts (±0.2–0.3 ppm)</span>` : imp.note ? `<span class="sub">${esc(imp.note)}</span>` : '';
    return `<div class="row"><span class="nm"><span class="sw" style="background:${it.color}"></span>${esc(imp.name)}</span><input type="range" ${rng} value="${it.amt}" data-imp="${k}" aria-label="${esc(imp.name)} amount"><span class="val">${unitText(it.amt)}</span>${note}${ok ? '' : `<span class="warn">no ${NUC_LABEL[state.nuc]} data${state.nuc === '1H' || state.nuc === '13C' ? ' in this solvent' : ''}</span>`}<button data-rm="${k}" aria-label="remove ${esc(imp.name)}" style="min-height:30px;padding:2px 9px">×</button></div>`;
  }).join('');
  // overlap warnings
  const sites = siteList();
  const msgs = [];
  for (const it of state.imps) {
    const imp = findImp(it.id);
    const tol = state.nuc === '1H' ? 0.04 + 15 / F0() : state.nuc === '13C' ? 0.3 : 0.5;
    const ig = imp.custom ? (imp.preds[state.nuc] || { groups: [] }).groups : state.nuc === '1H' ? imp.groups : state.nuc === '13C' ? imp.c13 || [] : [];
    for (const g of ig) {
      const d = imp.custom ? g.delta : g.at[state.solvent];
      if (d == null || it.amt <= 0) continue;
      for (const s2 of sites) if (Math.abs(s2.center - d) < tol) msgs.push(`${imp.name} (${d.toFixed(2)}) overlaps peak ${s2.label} (${s2.center.toFixed(2)})`);
    }
  }
  const sv = SOLVENTS[state.solvent];
  for (const s2 of sites) {
    if (state.refs.solv.on && state.nuc === '1H') for (const r of sv.residual) if (Math.abs(s2.center - r.delta) < 0.04) msgs.push(`residual solvent (${r.delta.toFixed(2)}) overlaps peak ${s2.label}`);
    if (state.refs.water.on && state.nuc === '1H' && sv.water != null && Math.abs(s2.center - sv.water) < 0.08) msgs.push(`HOD (${sv.water.toFixed(2)}) overlaps peak ${s2.label}`);
  }
  $('overlap').innerHTML = [...new Set(msgs)].map((t) => `<div class="warn">⚠ ${esc(t)}</div>`).join('');
}

function redrawAll() { drawSpec(); drawStruct(); drawMult(); drawTable(); drawImps(); }

// ---------------------------------------------------------------- actions
function loadSmiles(smi) {
  state.smiles = smi;
  $('smiles').value = smi;
  try {
    state.pred = predFor(smi);
    $('status').textContent = '';
  } catch (e) {
    state.pred = null;
    $('status').textContent = `Could not read that SMILES (${e.message || e}).`;
  }
  state.sel = null;
  state.view = null;
  simulateCompound();
  if (state.pred) {
    const p = state.pred;
    const name = EXAMPLES.find((x) => x[1] === smi);
    $('molTitle').textContent = name ? name[0] : 'Structure';
    $('molInfo').textContent = `${p.formula} · M = ${p.mw.toFixed(2)} · ${p.nH} ${SYM()} · simulated in ${state.sim.ms.toFixed(0)} ms`;
    if (!p.groups.length) $('status').textContent = `This molecule has no ${SYM()} atoms, so its ${NUC_LABEL[state.nuc]} spectrum shows only the reference and any impurities.`;
  } else { $('molTitle').textContent = 'Structure'; $('molInfo').textContent = ''; }
  redrawAll();
}

function select(label) { state.sel = state.sel === label ? null : label; redrawAll(); }
function setHover(label) {
  if (state.hover === label) return;
  state.hover = label;
  drawSpec(); drawStruct();
  document.querySelectorAll('#tbody tr').forEach((tr) => tr.classList.toggle('hovrow', tr.dataset.site === label));
}

function peakList() {
  const p = state.pred;
  if (!p) return '';
  const parts = siteList().map((s) => {
    const mu = multiplicity(p.groups, p.J, s.groups[0], F0());
    const js = mu.parts.length ? `, J = ${mu.parts.map((q) => q.J.toFixed(1)).join(', ')} Hz` : '';
    if (state.nuc === '13C') return s.center.toFixed(1);
    return `${s.center.toFixed(2)} (${mu.short.replace(' (2nd order)', '')}${js}, ${s.nH}${SYM()})`;
  });
  const f = state.nuc === '1H' ? state.mhz : Math.round(F0());
  return `${state.nuc} NMR (${f} MHz, ${state.solvent}) δ ${parts.join(', ')}. [simulated: NMR-Explorer]`;
}

// ---------------------------------------------------------------- events
function bind() {
  $('examples').innerHTML = EXAMPLES.map(([n, s]) => `<button class="chip" data-smi="${esc(s)}">${esc(n)}</button>`).join('');
  $('examples').addEventListener('click', (e) => { const b = e.target.closest('[data-smi]'); if (b) loadSmiles(b.dataset.smi); });
  $('smilesForm').addEventListener('submit', (e) => { e.preventDefault(); loadSmiles($('smiles').value); });
  $('nuc').addEventListener('change', async (e) => {
    const nuc = e.target.value;
    $('status').textContent = '';
    if (nuc !== '1H' && !state.tables[nuc]) {
      $('status').textContent = `Loading the ${NUC_LABEL[nuc]} shift table…`;
      try { state.tables[nuc] = (await (await fetch(`data/hose_${nuc}.json`)).json()).table; $('status').textContent = ''; }
      catch { state.tables[nuc] = {}; $('status').textContent = `Could not load data/hose_${nuc}.json, so ${NUC_LABEL[nuc]} shifts are generic estimates.`; }
    }
    state.nuc = nuc;
    state.integ = nuc !== '13C';            // 13C{1H} peak areas are not quantitative
    $('integ').checked = state.integ;
    $('nucNote').textContent = { '1H': '', '13C': '¹H-decoupled. Peak heights and areas in ¹³C spectra are not proportional to the number of carbons (relaxation and NOE), so integrals are off by default.', '19F': '¹H-decoupled. Shifts relative to CFCl₃ (0 ppm). The ¹⁹F data set is small, so check the "Where δ comes from" column.', '31P': '¹H-decoupled. Shifts relative to 85% H₃PO₄ (0 ppm).' }[nuc];
    $('thN').textContent = SYM();
    drawRefs();
    loadSmiles(state.smiles);
  });
  $('solvent').innerHTML = SOLVENT_ORDER.map((k) => `<option value="${k}">${SOLVENTS[k].label}</option>`).join('');
  $('solvent').addEventListener('change', (e) => { state.solvent = e.target.value; drawRefs(); state.view = null; redrawAll(); });
  let raf = 0;
  $('mhz').addEventListener('input', (e) => {
    state.mhz = +e.target.value; $('mhzV').textContent = state.mhz + ' MHz';
    cancelAnimationFrame(raf); raf = requestAnimationFrame(() => { simulateCompound(); redrawAll(); });
  });
  $('lw').addEventListener('input', (e) => { state.lw = +e.target.value; $('lwV').textContent = state.lw.toFixed(1) + ' Hz'; cancelAnimationFrame(raf); raf = requestAnimationFrame(() => { drawSpec(); drawMult(); }); });
  $('yz').addEventListener('input', (e) => { state.yz = +e.target.value; $('yzV').textContent = (2 ** state.yz).toFixed(state.yz < 3.3 ? 1 : 0); drawSpec(); });
  $('noise').addEventListener('input', (e) => { state.noise = +e.target.value; drawSpec(); });
  $('integ').addEventListener('change', (e) => { state.integ = e.target.checked; drawSpec(); });
  $('pick').addEventListener('change', (e) => { state.pick = e.target.checked; drawSpec(); });
  const zoom = (f, center) => {
    const [hi, lo] = state.view;
    const c = center ?? (hi + lo) / 2;
    let nh = c + (hi - c) * f, nl = c - (c - lo) * f;
    const [fh, fl] = state.full;
    if (nh - nl > fh - fl) { nh = fh; nl = fl; }
    if (nh - nl < 0.004) return;
    state.view = [nh, nl]; drawSpec();
  };
  $('zin').addEventListener('click', () => zoom(0.5));
  $('zout').addEventListener('click', () => zoom(2));
  $('zreset').addEventListener('click', () => { state.view = [...state.full]; drawSpec(); });
  const spec = $('spec');
  const ppmAt = (ev) => {
    const r = spec.getBoundingClientRect();
    const x = ev.clientX - r.left;
    const { hi, lo, W } = lastPlot;
    return { x, ppm: hi - ((x - M.l) / (W - M.l - M.r)) * (hi - lo) };
  };
  let drag = null;
  spec.addEventListener('pointerdown', (ev) => { if (!lastPlot) return; drag = ppmAt(ev); spec.setPointerCapture(ev.pointerId); });
  spec.addEventListener('pointermove', (ev) => {
    if (!lastPlot) return;
    const { x, ppm } = ppmAt(ev);
    const cross = $('cross');
    if (cross) { cross.setAttribute('x1', x); cross.setAttribute('x2', x); }
    let yv = 0, best = 1e9;
    lastPlot.xs.forEach((p, i) => { const d = Math.abs(p - ppm); if (d < best) { best = d; yv = lastPlot.tot[i]; } });
    $('readout').textContent = `δ ${ppm.toFixed(3)} ppm · ${(ppm * F0()).toFixed(1)} Hz · intensity ${yv.toPrecision(3)}`;
    if (!drag) {
      let near = null, nd = 10;
      for (const s2 of siteList()) { const dd = Math.abs(lastPlot.X(s2.center) - x); if (dd < nd) { nd = dd; near = s2.label; } }
      if (near !== state.hover) { state.hover = near; drawStruct(); }
    }
    if (drag) { const zb = $('zbox'); const x0 = Math.min(drag.x, x); zb.setAttribute('x', x0); zb.setAttribute('width', Math.abs(x - drag.x)); }
  });
  spec.addEventListener('pointerup', (ev) => {
    if (!drag) return;
    const end = ppmAt(ev);
    const d = drag; drag = null;
    if (Math.abs(end.x - d.x) > 6) { state.view = [Math.max(d.ppm, end.ppm), Math.min(d.ppm, end.ppm)]; drawSpec(); return; }
    const t = ev.target.closest && ev.target.closest('[data-site]');
    if (t) { select(t.dataset.site); return; }
    // nearest sample site within 12 px
    const sites = siteList();
    let best = null, bd = 12;
    for (const s2 of sites) { const dd = Math.abs(lastPlot.X(s2.center) - end.x); if (dd < bd) { bd = dd; best = s2; } }
    if (best) select(best.label);
  });
  spec.addEventListener('dblclick', () => { state.view = [...state.full]; drawSpec(); });
  spec.addEventListener('wheel', (ev) => { ev.preventDefault(); zoom(ev.deltaY > 0 ? 1.25 : 0.8, ppmAt(ev).ppm); }, { passive: false });
  $('ovw').addEventListener('click', (ev) => {
    const r = $('ovw').getBoundingClientRect();
    const [fh, fl] = state.full;
    const p = fh - ((ev.clientX - r.left - 4) / (r.width - 8)) * (fh - fl);
    const [hi, lo] = state.view, w = hi - lo;
    state.view = [p + w / 2, p - w / 2]; drawSpec();
  });
  $('struct').addEventListener('click', (ev) => { const t = ev.target.closest('[data-site]'); if (t) select(t.dataset.site); });
  const hoverFrom = (ev) => { const t = ev.target.closest && ev.target.closest('[data-site]'); setHover(t ? t.dataset.site : null); };
  $('struct').addEventListener('pointerover', hoverFrom);
  $('struct').addEventListener('pointerleave', () => setHover(null));
  $('tbody').addEventListener('pointerover', hoverFrom);
  $('tbody').addEventListener('pointerleave', () => setHover(null));
  $('tbody').addEventListener('click', (ev) => { if (ev.target.tagName === 'INPUT') return; const tr = ev.target.closest('tr[data-site]'); if (tr) select(tr.dataset.site); });
  $('tbody').addEventListener('change', (ev) => {
    const lab = ev.target.dataset.delta;
    if (!lab) return;
    const v = parseFloat(ev.target.value);
    if (!Number.isFinite(v)) return;
    state.pred.groups.forEach((g) => { if (g.label === lab) { g.delta = v; g.spheres = 0; g.count = 0; g.sd = 0; } });
    simulateCompound(); redrawAll();
  });
  $('jlist').addEventListener('change', (ev) => {
    const k = ev.target.dataset.j;
    if (k == null) return;
    const v = parseFloat(ev.target.value);
    if (!Number.isFinite(v)) return;
    const p = state.pred;
    const site = siteList().find((s) => s.label === state.sel);
    const kl = p.groups[+k].label, old = p.J[site.groups[0]][+k];
    // change every equivalent pair (same two sites, same old value)
    site.groups.forEach((a) => p.groups.forEach((g, b) => { if (g.label === kl && p.J[a][b] === old) { p.J[a][b] = v; p.J[b][a] = v; } }));
    simulateCompound(); redrawAll();
  });
  $('refs').addEventListener('input', (ev) => {
    const k = ev.target.dataset.refamt;
    if (k) { state.refs[k].amt = +ev.target.value; ev.target.nextElementSibling.textContent = `${state.refs[k].amt.toFixed(2)} × one sample ${SYM()}`; drawSpec(); }
  });
  $('refs').addEventListener('change', (ev) => { const k = ev.target.dataset.ref; if (k) { state.refs[k].on = ev.target.checked; drawSpec(); drawImps(); } });
  $('impAdd').addEventListener('click', () => {
    const id = $('impSel').value;
    if (!id || state.imps.some((x) => x.id === id)) return;
    state.imps.push({ id, amt: 2, color: IMP_COLORS[colorCounter++ % IMP_COLORS.length] });
    drawImps(); drawSpec();
  });
  $('imps').addEventListener('input', (ev) => {
    const k = ev.target.dataset.imp;
    if (k == null) return;
    state.imps[+k].amt = +ev.target.value;
    ev.target.nextElementSibling.textContent = unitText(state.imps[+k].amt);
    drawSpec();
  });
  $('imps').addEventListener('change', () => drawImps());
  $('imps').addEventListener('click', (ev) => {
    const k = ev.target.dataset.rm;
    if (k == null) return;
    const [it] = state.imps.splice(+k, 1);
    state.customs = state.customs.filter((c) => c.id !== it.id);
    drawImps(); drawSpec();
  });
  document.querySelectorAll('input[name=unit]').forEach((r) => r.addEventListener('change', (ev) => {
    const from = state.unit, to = ev.target.value;
    const f = from === 'eq' && to !== 'eq' ? 100 : from !== 'eq' && to === 'eq' ? 0.01 : 1;
    state.imps.forEach((it) => { it.amt = Math.min(it.amt * f, to === 'eq' ? 2 : 20); });
    state.unit = to; drawImps(); drawSpec();
  }));
  // reagents you used: SMILES (or drawn) -> predicted spectrum, added like an impurity
  let custN = 0;
  const addReagent = (smi, name) => {
    smi = (smi || '').trim();
    if (!smi) { $('custMsg').textContent = 'Type a SMILES or draw the reagent first.'; return; }
    let pred;
    try { pred = predFor(smi); } catch (e) { $('custMsg').textContent = `Could not read that SMILES (${e.message || e}).`; return; }
    if (!pred.groups.length) $('custMsg').textContent = `Note: that molecule has no ${SYM()} atoms, so it gives no ${NUC_LABEL[state.nuc]} peaks here.`;
    const nm = (name || '').trim() || `reagent ${custN + 1}`;
    const id = `cust${++custN}`;
    state.customs.push({ id, name: nm, full: nm, smiles: smi, mw: pred.mw, custom: true, preds: { [state.nuc]: pred } });
    state.imps.push({ id, amt: state.unit === 'eq' ? 0.2 : state.unit === 'wt' ? 5 : 10, color: IMP_COLORS[colorCounter++ % IMP_COLORS.length] });
    if (pred.groups.length) $('custMsg').textContent = `Added ${nm} (${pred.formula}).`;
    $('custSmi').value = ''; $('custName').value = '';
    drawImps(); drawSpec();
  };
  $('custForm').addEventListener('submit', (e) => { e.preventDefault(); addReagent($('custSmi').value, $('custName').value); });
  $('copyList').addEventListener('click', async () => {
    const t = peakList();
    try { await navigator.clipboard.writeText(t); $('copyMsg').textContent = 'Copied.'; }
    catch { $('copyMsg').textContent = t; }
  });
  $('saveSvg').addEventListener('click', () => {
    const s = $('spec');
    const blob = new Blob([`<svg xmlns="${NS}" width="${s.clientWidth}" height="${s.clientHeight}" font-family="Arial, sans-serif">${s.innerHTML}</svg>`], { type: 'image/svg+xml' });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob); a.download = 'nmr-explorer-spectrum.svg'; a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 2000);
    $('copyMsg').textContent = 'If no file appeared, your viewer blocks downloads; it works on the GitHub Pages site.';
  });
  let editor = null, drawTarget = 'product';
  const openDraw = (ev, target = 'product') => {
    const panel = $('drawPanel');
    const open = panel.hidden || target !== drawTarget;
    drawTarget = target;
    panel.hidden = !open;
    $('drawBtn').setAttribute('aria-expanded', String(open && target === 'product'));
    $('drawUse').textContent = target === 'reagent' ? 'Add as reagent' : 'Use this structure';
    $('drawHint').innerHTML = target === 'reagent' ? 'Draw the <b>reagent</b> (hydrogens are added automatically), then press <b>Add as reagent</b>.' : 'Draw or edit the molecule (hydrogens are added automatically), then press <b>Use this structure</b>.';
    if (!open) return;
    if (target === 'reagent') panel.scrollIntoView({ behavior: 'smooth', block: 'center' });
    try {
      if (!editor) editor = new OCL.CanvasEditor($('editor'));
      const m = state.pred && target === 'product' ? state.pred.mol.getCompactCopy() : new OCL.Molecule(0, 0);
      editor.setMolecule(m);
      $('drawMsg').textContent = '';
    } catch (e) { $('drawMsg').textContent = 'The editor could not start in this browser: ' + (e.message || e); }
  };
  $('drawBtn').addEventListener('click', (e) => openDraw(e, 'product'));
  $('custDraw').addEventListener('click', (e) => openDraw(e, 'reagent'));
  $('drawCancel').addEventListener('click', () => { $('drawPanel').hidden = true; $('drawBtn').setAttribute('aria-expanded', 'false'); });
  $('drawUse').addEventListener('click', () => {
    if (!editor) return;
    const m = editor.getMolecule();
    if (!m.getAllAtoms()) { $('drawMsg').textContent = 'Draw a molecule first.'; return; }
    const smi = m.toIsomericSmiles();
    $('drawMsg').textContent = 'SMILES: ' + smi;
    if (drawTarget === 'reagent') { addReagent(smi, $('custName').value); $('drawPanel').hidden = true; $('custSmi').scrollIntoView({ block: 'center' }); return; }
    loadSmiles(smi);
  });
  const ro = new ResizeObserver(() => { drawSpec(); drawStruct(); drawMult(); });
  ro.observe($('spec')); ro.observe($('struct')); ro.observe($('mult'));
  matchMedia('(prefers-color-scheme: dark)').addEventListener('change', redrawAll);
  new MutationObserver(redrawAll).observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });
}

async function start() {
  $('status').textContent = 'Loading shift table…';
  bind();
  try {
    const res = await fetch('data/hose_1H.json');
    const j = await res.json();
    state.table = j.table;
    $('status').textContent = '';
  } catch (e) {
    state.table = {};
    $('status').textContent = 'Could not load data/hose_1H.json, so shifts are generic estimates. (Open the page from a web server, not as a local file.)';
  }
  drawRefs();
  state.imps.push({ id: 'etoac', amt: 3, color: IMP_COLORS[colorCounter++] });
  loadSmiles($('smiles').value);
}
start();
