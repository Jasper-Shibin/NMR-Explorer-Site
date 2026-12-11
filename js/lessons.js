// NMR-Explorer lessons: one live figure per lesson.
import { simulate, spinPattern, lineshape, binom } from './spin.js';
import { multiplet, multipletName, exchangeSpectrum, fmtSpin } from './firstorder.js';
import { IMPURITIES, SOLVENTS } from '../data/solvents.js';

{
const $ = (id) => document.getElementById(id);
const css = (n) => getComputedStyle(document.documentElement).getPropertyValue(n).trim() || '#000';
const C = () => ({ ink: css('--ink'), mute: css('--mute'), rule: css('--rule'), blue: css('--blue'), coral: css('--coral'), ref: css('--ref'), bg: css('--bg'), panel: css('--panel'), good: css('--good') });
const fx = (v, d = 1) => Number(v).toFixed(d);
const niceStep = (raw) => { const p = 10 ** Math.floor(Math.log10(raw)); const f = raw / p; return (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * p; };
const reduced = matchMedia('(prefers-reduced-motion: reduce)').matches;
let seed = 7;
const rnd = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
const gaussAt = (x) => { let s = Math.floor(Math.abs(x * 1e4 + 1)) % 2147483647 || 1; const r = () => (s = (s * 16807) % 2147483647) / 2147483647; r(); return Math.sqrt(-2 * Math.log(r() + 1e-12)) * Math.cos(2 * Math.PI * r()); };

// generic spectrum plot. a = left axis value, b = right axis value (a > b for ppm).
// series: [{f, w, fwhm} | {fn(xs) -> y}, color, width, dash, noise]
function plot(svg, { a, b, series, label, ymax, yscale = 1, mt = 22, mb = 34, ml = 14, mr = 14, extraPts = [] }) {
  const W = svg.clientWidth, H = svg.clientHeight;
  const col = C();
  const lo = Math.min(a, b), hi = Math.max(a, b);
  const n = Math.max(300, Math.round(W * 1.5));
  let xs = [];
  for (let i = 0; i <= n; i++) xs.push(lo + ((hi - lo) * i) / n);
  for (const s of series) if (s.f) for (const f of s.f) if (f > lo && f < hi) { xs.push(f); if (s.fwhm) for (const k of [-2, -1, -0.5, -0.25, 0.25, 0.5, 1, 2]) xs.push(f + k * s.fwhm); }
  for (const p of extraPts) if (p > lo && p < hi) xs.push(p);
  xs.sort((p, q) => p - q);
  const ys = series.map((s) => {
    const y = s.fn ? Float64Array.from(s.fn(xs)) : lineshape(xs, s.f, s.w, s.fwhm);
    if (s.noise) for (let i = 0; i < y.length; i++) y[i] += s.noise * gaussAt(xs[i]);
    return y;
  });
  let ym = ymax;
  if (!ym) { ym = 1e-12; ys.forEach((y, k) => { if (!series[k].noScale) for (const v of y) ym = Math.max(ym, v); }); ym *= 1.08 * yscale; }
  const X = (v) => ml + ((v - a) / (b - a)) * (W - ml - mr);
  const Y = (v) => H - mb - (Math.min(v, ym * 1.05) / ym) * (H - mt - mb);
  let s = `<rect width="${W}" height="${H}" fill="transparent"/>`;
  s += `<line x1="${ml}" x2="${W - mr}" y1="${H - mb}" y2="${H - mb}" stroke="${col.ink}"/>`;
  const st = niceStep((hi - lo) / Math.max(3, Math.floor((W - ml - mr) / 70)));
  const dec = Math.max(0, -Math.floor(Math.log10(st) + 1e-9));
  for (let t = Math.ceil(lo / st) * st; t <= hi + 1e-9; t += st) {
    const x = X(t);
    s += `<line x1="${x}" x2="${x}" y1="${H - mb}" y2="${H - mb + 4}" stroke="${col.ink}"/><text x="${x}" y="${H - mb + 17}" text-anchor="middle" font-size="12" fill="${col.ink}">${(Math.abs(t) < 1e-9 ? 0 : t).toFixed(dec)}</text>`;
  }
  if (label) s += `<text x="${W - mr}" y="${H - 3}" text-anchor="end" font-size="12" fill="${col.mute}">${label}</text>`;
  ys.forEach((y, k) => {
    const sr = series[k];
    const d = Array.from(xs, (x, i) => (i ? 'L' : 'M') + X(x).toFixed(1) + ',' + Y(y[i]).toFixed(1)).join('');
    s += `<path d="${d}" fill="none" stroke="${sr.color || col.ink}" stroke-width="${sr.width || 1.4}"${sr.dash ? ` stroke-dasharray="${sr.dash}"` : ''}/>`;
  });
  return { s, X, Y, W, H, xs, ys, ym, mt, mb, col };
}
const ro = new ResizeObserver((es) => es.forEach((e) => e.target._draw && e.target._draw()));
const bindFig = (id, fn) => { const svg = $(id); svg._draw = () => { if (svg.clientWidth) fn(svg); }; ro.observe(svg); return svg._draw; };
const onInput = (ids, fn) => ids.forEach((id) => { const el = typeof id === 'string' ? $(id) : id; el.addEventListener('input', fn); el.addEventListener('change', fn); });
const radio = (name) => document.querySelector(`input[name=${name}]:checked`).value;
const peakLabels = (r, items) => items.map((it) => `<text x="${r.X(it.x)}" y="${Math.max(14, it.y ?? 14)}" text-anchor="middle" font-size="${it.size || 12}" font-weight="${it.bold ? 700 : 500}" fill="${it.color}" paint-order="stroke" stroke="${r.col.bg}" stroke-width="3">${it.t}</text>`).join('');

// ------------------------------------------------------------------ 1 spin
{
  const ISO = { '¹H': [42.577, 0.5], '²H': [6.536, 1], '¹³C': [10.708, 0.5], '¹⁵N': [-4.316, 0.5], '¹⁹F': [40.078, 0.5], '³¹P': [17.235, 0.5], '¹¹B': [13.663, 1.5] };
  $('l1iso').innerHTML = Object.keys(ISO).map((k) => `<option>${k}</option>`).join('');
  let phase = 0, last = 0, nuNow = 400;
  const draw = bindFig('f1', (svg) => {
    const W = svg.clientWidth, H = svg.clientHeight, col = C();
    const [g, I] = ISO[$('l1iso').value];
    const B = +$('l1b').value;
    nuNow = Math.abs(g * B);
    $('l1bv').textContent = `${fx(B)} T`;
    $('l1nu').textContent = `${fx(nuNow, 1)} MHz`;
    const exc = (6.626e-34 * nuNow * 1e6) / (2 * 1.381e-23 * 298) * 1e6;
    $('l1pop').textContent = `· about ${exc < 10 ? fx(exc, 1) : Math.round(exc)} extra nuclei per million in the lower level (25 °C)`;
    const cx = W * 0.3, cy = H * 0.55, R = Math.min(W * 0.18, H * 0.3), h = R * 1.3;
    let s = `<defs><marker id="ah1" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" orient="auto"><path d="M0,0L10,5L0,10z" fill="${col.ink}"/></marker><marker id="ah2" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="8" markerHeight="8" orient="auto"><path d="M0,0L10,5L0,10z" fill="${col.blue}"/></marker></defs>`;
    s += `<line x1="${cx}" y1="${cy + h * 0.55}" x2="${cx}" y2="${cy - h * 1.15}" stroke="${col.ink}" stroke-width="1.5" marker-end="url(#ah1)"/><text x="${cx + 8}" y="${cy - h * 1.1}" font-size="14" fill="${col.ink}">B₀</text>`;
    s += `<ellipse cx="${cx}" cy="${cy - h}" rx="${R}" ry="${R * 0.28}" fill="none" stroke="${col.mute}" stroke-dasharray="4 4"/>`;
    s += `<line x1="${cx}" y1="${cy}" x2="${cx - R}" y2="${cy - h}" stroke="${col.rule}"/><line x1="${cx}" y1="${cy}" x2="${cx + R}" y2="${cy - h}" stroke="${col.rule}"/>`;
    s += `<line id="l1vec" x1="${cx}" y1="${cy}" x2="${cx + R}" y2="${cy - h}" stroke="${col.blue}" stroke-width="3" marker-end="url(#ah2)"/><circle cx="${cx}" cy="${cy}" r="9" fill="${col.blue}"/>`;
    s += `<text x="${cx}" y="${H - 8}" text-anchor="middle" font-size="12" fill="${col.mute}">precession at ${fx(nuNow, 1)} MHz (drawn ~10⁸× slower)</text>`;
    // energy levels
    const x0 = W * 0.58, x1 = W - 20, levels = Math.round(2 * I) + 1;
    const gap = Math.min((H - 70) / Math.max(levels - 1, 1), 18 + (nuNow / 1300) * 160 / Math.max(levels - 1, 1));
    const top = H / 2 - (gap * (levels - 1)) / 2;
    s += `<text x="${(x0 + x1) / 2}" y="18" text-anchor="middle" font-size="13" fill="${col.ink}">energy levels (2I + 1 = ${levels})</text>`;
    for (let k = 0; k < levels; k++) {
      const m = (g > 0 ? -I + k : I - k), y = top + k * gap;
      s += `<line x1="${x0}" x2="${x1 - 40}" y1="${y}" y2="${y}" stroke="${col.ink}" stroke-width="2.5"/><text x="${x1 - 34}" y="${y + 4}" font-size="12" fill="${col.mute}">m = ${m > 0 ? '+' : ''}${fmtSpin(Math.abs(m)) === '0' ? '0' : (m < 0 ? '−' : '') + fmtSpin(Math.abs(m))}</text>`;
    }
    if (levels > 1) s += `<line x1="${x0 + 18}" x2="${x0 + 18}" y1="${top + 3}" y2="${top + gap - 3}" stroke="${col.blue}" stroke-width="1.5" marker-end="url(#ah2)"/><text x="${x0 + 26}" y="${top + gap / 2 + 4}" font-size="12" fill="${col.blue}">ΔE = hν</text>`;
    svg.innerHTML = s;
    svg._geo = { cx, cy, R, h };
  });
  onInput(['l1iso', 'l1b'], draw);
  const tick = (t) => {
    const svg = $('f1'), v = $('l1vec');
    if (v && svg._geo && !reduced) {
      phase += ((t - last) / 1000) * (nuNow / 100) * 2.2;
      const { cx, cy, R, h } = svg._geo;
      v.setAttribute('x2', cx + R * Math.cos(phase));
      v.setAttribute('y2', cy - h + R * 0.28 * Math.sin(phase));
    }
    last = t;
    requestAnimationFrame(tick);
  };
  requestAnimationFrame(tick);
}

// ------------------------------------------------------------------ 2 shift
{
  const PEAKS = [[4.12, 2, 'OCH₂'], [2.05, 3, 'C(O)CH₃'], [1.26, 3, 'CH₃']];
  const REG = [[0.8, 1.8, 'alkyl'], [1.9, 2.8, 'by C=O, Ar'], [3.2, 4.5, 'next to O'], [4.5, 6.5, 'alkene'], [6.5, 8.5, 'aromatic'], [9.3, 10.3, 'aldehyde'], [10.5, 12, 'COOH']];
  const draw = bindFig('f2', (svg) => {
    const mhz = +$('l2mhz').value, d = +$('l2d').value, u = radio('l2u');
    $('l2mhzv').textContent = `${mhz} MHz`; $('l2dv').textContent = `${fx(d, 2)} ppm`;
    const hz = u === 'Hz';
    const k = hz ? mhz : 1;
    const f = [...PEAKS.map((p) => p[0] * k), 0];
    const w = [...PEAKS.map((p) => p[1]), 0.8];
    const fw = hz ? 3 : 3 / mhz;
    const series = [{ f, w, fwhm: fw }, { f: [d * k], w: [1.5], fwhm: fw, color: C().coral, width: 2 }];
    const r = plot(svg, { a: hz ? 5000 : 12.5, b: hz ? 0 : -0.5, series, label: hz ? 'frequency from TMS (Hz)' : 'δ (ppm)', mb: hz ? 34 : 58 });
    let s = r.s;
    if (!hz) {
      REG.forEach(([a, b, t], i) => {
        const x0 = r.X(b), x1 = r.X(a), y = r.H - 32 + (i % 2) * 13;
        s += `<rect x="${x0}" y="${y - 9}" width="${x1 - x0}" height="11" fill="${r.col.blue}" opacity="0.13"/><text x="${(x0 + x1) / 2}" y="${y}" text-anchor="middle" font-size="10.5" fill="${r.col.mute}">${t}</text>`;
      });
    }
    s += peakLabels(r, [...PEAKS.map((p) => ({ x: p[0] * k, t: p[2], color: r.col.mute })), { x: 0, t: 'TMS', color: r.col.mute, y: r.Y(0.8 / fw / Math.PI * 2) - 8 }, { x: d * k, t: 'your proton', color: r.col.coral, bold: true, y: 30 }].map((it) => ({ ...it, y: it.y ?? Math.max(30, r.Y(2 / fw / Math.PI * (it.t === 'OCH₂' ? 2 : 3) * 0.5) - 8) })));
    if (hz && d * mhz > 5000) s += `<text x="${r.X(5000) + 4}" y="40" font-size="12" fill="${r.col.coral}">← your proton is off the scale (${Math.round(d * mhz)} Hz)</text>`;
    svg.innerHTML = s;
    const reg = REG.find(([a, b]) => d >= a - 0.1 && d <= b + 0.1);
    $('l2read').innerHTML = `Your proton: <b>${fx(d, 2)} ppm</b> = <b>${Math.round(d * mhz)} Hz</b> from TMS at ${mhz} MHz${reg ? ` · typical of <b>${reg[2]}</b>` : ''}. The CH₃ peaks are ${fx(2.05 - 1.26, 2)} ppm = ${Math.round((2.05 - 1.26) * mhz)} Hz apart.`;
  });
  onInput(['l2mhz', 'l2d', ...document.querySelectorAll('input[name=l2u]')], draw);
}

// ------------------------------------------------------------------ 3 integration
{
  const MOLS = { 'ethyl acetate': [[4.12, 2, 'OCH₂'], [2.05, 3, 'CH₃CO'], [1.26, 3, 'CH₃']], 'tert-butyl methyl ether': [[3.22, 3, 'OCH₃'], [1.19, 9, 'C(CH₃)₃']], toluene: [[7.20, 5, 'ArH'], [2.36, 3, 'CH₃']], ethanol: [[3.69, 2, 'CH₂'], [2.61, 1, 'OH'], [1.22, 3, 'CH₃']], 'p-xylene': [[7.05, 4, 'ArH'], [2.30, 6, 'CH₃']] };
  $('l3mol').innerHTML = Object.keys(MOLS).map((k) => `<option>${k}</option>`).join('');
  const fillPk = () => { $('l3pk').innerHTML = MOLS[$('l3mol').value].map((p, i) => `<option value="${i}">${p[2]} (${p[0]})</option>`).join(''); };
  fillPk();
  const draw = bindFig('f3', (svg) => {
    const pk = MOLS[$('l3mol').value], sel = +$('l3pk').value || 0, wsel = +$('l3w').value;
    $('l3wv').textContent = `${wsel} Hz`;
    const mhz = 400, col = C();
    const hi = Math.max(...pk.map((p) => p[0])) + 0.7, lo = Math.min(...pk.map((p) => p[0])) - 0.7;
    const series = pk.map((p, i) => ({ f: [p[0]], w: [p[1]], fwhm: (i === sel ? wsel : 2) / mhz, noScale: false }));
    const sum = { fn: (xs) => { const y = new Float64Array(xs.length); series.forEach((s2) => lineshape(xs, s2.f, s2.w, s2.fwhm).forEach((v, i) => { y[i] += v; })); return y; } };
    const ymax = Math.max(...pk.map((p) => p[1])) / (Math.PI * (1 / mhz)) * 1.1;   // height of an unbroadened peak
    const r = plot(svg, { a: hi, b: lo, series: [{ ...sum, color: col.ink }], label: 'δ (ppm) · 400 MHz', ymax, mb: 46 });
    // one integral curve per peak, each over its own region (as integration software draws them)
    const srt = [...pk].sort((p, q) => q[0] - p[0]);
    const regs = srt.map((p, i) => {
      const half = 0.15 + (8 * (p === pk[sel] ? wsel : 2)) / mhz;
      let a = p[0] + half, b = p[0] - half;
      if (i > 0) a = Math.min(a, (p[0] + srt[i - 1][0]) / 2);
      if (i < srt.length - 1) b = Math.max(b, (p[0] + srt[i + 1][0]) / 2);
      const gx = []; for (let k = 0; k <= 800; k++) gx.push(a - ((a - b) * k) / 800);
      const gy = sum.fn(gx);
      const pts = [[gx[0], 0]]; let acc = 0;
      for (let k = 1; k < gx.length; k++) { acc += 0.5 * (gy[k] + gy[k - 1]) * (gx[k - 1] - gx[k]); pts.push([gx[k], acc]); }
      return { p, a, b, pts, area: acc };
    });
    const unit = regs.find((g) => g.p === srt[srt.length - 1]).area / srt[srt.length - 1][1];   // highest-field peak = its H count
    const maxA = Math.max(...regs.map((g) => g.area));
    const IY = (v) => r.H - r.mb - 6 - (v / maxA) * (r.H - r.mt - r.mb) * 0.55;
    const RED = '#d62828';
    let s = r.s;
    for (const g of regs) {
      s += `<path d="${g.pts.map(([x, v], i) => (i ? 'L' : 'M') + r.X(x).toFixed(1) + ',' + IY(v).toFixed(1)).join('')}" fill="none" stroke="${RED}" stroke-width="1.6"/>`;
      const x0 = r.X(g.a), x1 = r.X(g.b);
      s += `<path d="M${x0},${r.H - r.mb + 20}v4H${x1}v-4" fill="none" stroke="${RED}" stroke-width="0.9"/>`;
      s += `<text x="${(x0 + x1) / 2}" y="${IY(g.area) - 6}" text-anchor="middle" font-size="12" font-weight="700" fill="${RED}" paint-order="stroke" stroke="${col.bg}" stroke-width="3">∫ ${fx(g.area / unit, 2)}</text>`;
    }
    s += peakLabels(r, pk.map((p) => ({ x: p[0], t: `${p[2]} · ${p[1]}H`, color: col.mute, y: Math.max(16, r.Y(p[1] / (Math.PI * ((p === pk[sel] ? wsel : 2) / 400 / 2)) ) - 8) })));
    svg.innerHTML = s;
  });
  $('l3mol').addEventListener('change', () => { fillPk(); draw(); });
  onInput(['l3pk', 'l3w'], draw);
}

// ------------------------------------------------------------------ 4 n+1
{
  $('l4pas').innerHTML = Array.from({ length: 7 }, (_, n) => `<div data-row="${n}">${Array.from({ length: n + 1 }, (_, k) => binom(n, k)).join('&nbsp;&nbsp;&nbsp;')}</div>`).join('');
  const draw = bindFig('f4', (svg) => {
    const n = Math.max(0, Math.min(6, +$('l4n').value | 0)), J = +$('l4j').value, col = C();
    $('l4jv').textContent = `${fx(J)} Hz`;
    const pat = spinPattern(n);
    const f = pat.m.map((m) => m * J), w = pat.w;
    const half = (n * J) / 2 + 12;
    const r = plot(svg, { a: half, b: -half, series: [{ f, w, fwhm: 0.8 }], label: 'Hz from the centre', mt: 150 });
    let s = r.s;
    // arrangements above each line
    const spacing = Math.abs(r.X(J) - r.X(0));
    pat.m.forEach((m, i) => {
      const k = i, cnt = binom(n, k), x = r.X(f[i]);
      s += `<text x="${x}" y="${r.Y(w[i] / (Math.PI * 0.4)) - 6}" text-anchor="middle" font-size="12" font-weight="700" fill="${col.blue}">${cnt}</text>`;
      if (n <= 4 && spacing > 34) {
        const combos = [];
        for (let b = 0; b < 2 ** n; b++) { const ones = b.toString(2).split('').filter((c) => c === '1').length; if (ones === k) combos.push(Array.from({ length: n }, (_, q) => ((b >> (n - 1 - q)) & 1 ? '↓' : '↑')).join('')); }
        combos.forEach((c, j) => { s += `<text x="${x}" y="${16 + j * 15}" text-anchor="middle" font-size="13" fill="${col.coral}">${c}</text>`; });
      }
    });
    if (n > 4 || spacing <= 34) s += `<text x="${r.W / 2}" y="20" text-anchor="middle" font-size="12" fill="${col.mute}">${n > 4 ? 'too many arrangements to draw: the numbers count them' : 'spread the lines (raise J) to see the arrangements'}</text>`;
    if (n === 0) s += `<text x="${r.W / 2}" y="20" text-anchor="middle" font-size="12" fill="${col.mute}">no neighbours: a singlet</text>`;
    svg.innerHTML = s;
    const names = ['singlet', 'doublet', 'triplet', 'quartet', 'quintet', 'sextet', 'septet'];
    $('l4name').innerHTML = `<b>${names[n]}</b> · ${pat.counts ? pat.counts.join(' : ') : '1'}`;
    document.querySelectorAll('#l4pas div').forEach((d) => d.classList.toggle('on', +d.dataset.row === n));
  });
  onInput(['l4n', 'l4j'], draw);
}

// ------------------------------------------------------------------ 5 trees
{
  const draw = bindFig('f5', (svg) => {
    const n1 = +$('l5n1').value | 0, n2 = +$('l5n2').value | 0, J1 = +$('l5j1').value, J2 = +$('l5j2').value, col = C();
    $('l5j1v').textContent = `${fx(J1)} Hz`; $('l5j2v').textContent = `${fx(J2)} Hz`;
    const cs = [{ n: n1, J: J1, I: 0.5 }, { n: n2, J: J2, I: 0.5 }];
    const r0 = multiplet(0, cs);
    const half = (n1 * J1 + n2 * J2) / 2 + 10;
    const r = plot(svg, { a: half, b: -half, series: [{ f: r0.f, w: r0.w, fwhm: 0.6 }], label: 'Hz from the centre', mt: 150 });
    let s = r.s;
    const order = $('l5ord').checked ? [cs[1], cs[0]] : cs;
    const colors = $('l5ord').checked ? [col.coral, col.blue] : [col.blue, col.coral];
    let nodes = [0];
    const lh = 42;
    s += `<line x1="${r.X(0)}" x2="${r.X(0)}" y1="10" y2="30" stroke="${col.ink}" stroke-width="1.4"/>`;
    order.forEach((c, k) => {
      const y0 = 30 + lh * k, y1 = y0 + lh * 0.65;
      const next = [];
      for (const nd of nodes) for (let j = 0; j <= c.n; j++) {
        const p = nd + (j - c.n / 2) * c.J;
        next.push(p);
        s += `<line x1="${r.X(nd)}" y1="${y0}" x2="${r.X(p)}" y2="${y1}" stroke="${colors[k]}" stroke-width="1.3"/><line x1="${r.X(p)}" y1="${y1}" x2="${r.X(p)}" y2="${y0 + lh}" stroke="${colors[k]}" stroke-width="1.3"/>`;
      }
      s += `<text x="${r.W - 6}" y="${y1}" text-anchor="end" font-size="12" fill="${colors[k]}" paint-order="stroke" stroke="${col.bg}" stroke-width="3">J${order[k] === cs[0] ? '₁' : '₂'} = ${fx(c.J)} Hz (n = ${c.n})</text>`;
      nodes = next;
    });
    svg.innerHTML = s;
    const nm = multipletName(cs);
    $('l5name').innerHTML = `<b>${nm.name}</b> (${nm.short}) · ${r0.f.length} distinct line${r0.f.length === 1 ? '' : 's'}`;
  });
  onInput(['l5n1', 'l5n2', 'l5j1', 'l5j2', 'l5ord'], draw);
}

// ------------------------------------------------------------------ 6 spin > 1/2
{
  $('l6i').innerHTML = Array.from({ length: 14 }, (_, k) => (k + 1) / 2).map((I) => `<option value="${I}"${I === 1 ? ' selected' : ''}>${fmtSpin(I)}</option>`).join('');
  const PRE = [['¹³C of CDCl₃ (C–D)', 1, 1, 32], ['DMSO-d₅ residual (CHD₂)', 2, 1, 1.9], ['¹H of NH₄⁺ (¹⁴N)', 1, 1, 52], ['¹H of BH₄⁻ (¹¹B)', 1, 1.5, 81], ['¹H of HD', 1, 1, 43]];
  $('l6pre').innerHTML = PRE.map((p, i) => `<button class="chip" data-p="${i}">${p[0]}</button>`).join('');
  const draw = bindFig('f6', (svg) => {
    const n = +$('l6n').value | 0, I = +$('l6i').value, J = +$('l6j').value;
    $('l6jv').textContent = `${fx(J)} Hz`;
    const pat = spinPattern(n, I);
    const half = n * I * J + Math.max(6, J);
    const r = plot(svg, { a: half, b: -half, series: [{ f: pat.m.map((m) => m * J), w: pat.w, fwhm: Math.max(0.4, J / 25) }], label: 'Hz from the centre' });
    svg.innerHTML = r.s;
    const nm = multipletName([{ n, I, J }]);
    $('l6name').innerHTML = `2nI + 1 = <b>${Math.round(2 * n * I) + 1}</b> lines · ${nm.name} · intensities ${pat.counts ? pat.counts.join(' : ') : '1'}`;
  });
  $('l6pre').addEventListener('click', (e) => { const b = e.target.closest('[data-p]'); if (!b) return; const p = PRE[+b.dataset.p]; $('l6n').value = p[1]; $('l6i').value = p[2]; $('l6j').value = p[3]; draw(); });
  onInput(['l6n', 'l6i', 'l6j'], draw);
}

// ------------------------------------------------------------------ 7 satellites
{
  const ISO = { '¹⁹⁵Pt (33.8 %)': [[0.5, 33.832, 1]], '¹³C (1.07 %)': [[0.5, 1.07, 1]], '²⁹Si (4.68 %)': [[0.5, 4.6832, 1]], '¹⁸³W (14.3 %)': [[0.5, 14.31, 1]], '⁷⁷Se (7.63 %)': [[0.5, 7.63, 1]], 'Sn: ¹¹⁷Sn 7.68 % + ¹¹⁹Sn 8.59 %': [[0.5, 7.68, 1], [0.5, 8.59, 1.0465]], '¹⁰³Rh (100 %)': [[0.5, 100, 1]] };
  const DEFJ = { '¹⁹⁵Pt (33.8 %)': 60, '¹³C (1.07 %)': 125, '²⁹Si (4.68 %)': 7, '¹⁸³W (14.3 %)': 10, '⁷⁷Se (7.63 %)': 15, 'Sn: ¹¹⁷Sn 7.68 % + ¹¹⁹Sn 8.59 %': 50, '¹⁰³Rh (100 %)': 20 };
  $('l7iso').innerHTML = Object.keys(ISO).map((k) => `<option>${k}</option>`).join('');
  const setIso = () => { const k = $('l7iso').value; $('l7p').value = ISO[k].reduce((s2, x) => s2 + x[1], 0); $('l7j').value = DEFJ[k]; };
  const draw = bindFig('f7', (svg) => {
    const k = $('l7iso').value, ptot = +$('l7p').value / 100, J = +$('l7j').value, n = +$('l7n').value | 0, mJ = +$('l7m').value, col = C();
    $('l7pv').textContent = `${fx(ptot * 100, 1)} %`; $('l7jv').textContent = `${J} Hz`; $('l7mv').textContent = `${fx(mJ)} Hz`;
    const nat = ISO[k].reduce((s2, x) => s2 + x[1], 0) / 100;
    const isotopes = ISO[k].map(([I, p, r]) => ({ I, p: Math.min(1, (p / 100 / nat) * ptot), J: J * r }));
    const cs = [{ n: 1, J: mJ, I: 0.5, off: !mJ }, { n, isotopes }];
    const res = multiplet(0, cs);
    const main = multiplet(0, [cs[0]]);
    const half = (n * J * 1.05) / 2 + mJ + 25;
    const fw = Math.max(0.8, half / 400);
    const share = 1 - (1 - ptot) ** n;
    const r = plot(svg, { a: half, b: -half, series: [{ f: res.f, w: res.w, fwhm: fw }], label: 'Hz from the centre' });
    let s = r.s;
    res.f.forEach((f, i) => { if (!main.f.some((m) => Math.abs(m - f) < 1e-6) && res.w[i] > 1e-4) s += `<path d="M${r.X(f) - 5},${r.H - r.mb + 9}l5,-7l5,7z" fill="${col.coral}"/>`; });
    svg.innerHTML = s;
    $('l7read').innerHTML = `Satellites (marked ▲): <b>${fx(share * 100, 1)} %</b> of the signal; main peak: ${fx((1 - share) * 100, 1)} %.`;
  });
  $('l7iso').addEventListener('change', () => { setIso(); draw(); });
  onInput(['l7p', 'l7j', 'l7n', 'l7m'], draw);
}

// ------------------------------------------------------------------ 8 decoupling / quadrupolar
{
  const NUC = { '¹⁴N (I = 1)': 1, '²H (I = 1)': 1, '¹¹B (I = 3/2)': 1.5, '³⁵Cl (I = 3/2)': 1.5, '¹⁷O (I = 5/2)': 2.5 };
  $('l8i').innerHTML = Object.keys(NUC).map((k) => `<option>${k}</option>`).join('');
  const draw = bindFig('f8', (svg) => {
    const I = NUC[$('l8i').value], J = +$('l8j').value, k = 10 ** +$('l8k').value, dec = $('l8dec').checked;
    $('l8jv').textContent = `${J} Hz`; $('l8kv').textContent = `${k < 10 ? fx(k, 1) : Math.round(k).toLocaleString()} s⁻¹`;
    const half = I * J + 40;
    const series = dec ? [{ f: [0], w: [1], fwhm: 1.5 }] : [{ fn: (xs) => exchangeSpectrum(xs, 0, I, J, k, 1.5) }];
    const r = plot(svg, { a: half, b: -half, series, label: 'Hz from the centre' });
    svg.innerHTML = r.s;
    const ratio = k / (2 * Math.PI * J);
    $('l8read').innerHTML = dec ? 'Decoupled: the coupled nucleus flips so fast that only its average is seen, so one line.'
      : `k / 2πJ = <b>${ratio < 0.1 ? ratio.toExponential(1) : fx(ratio, 2)}</b> · ${ratio < 0.05 ? 'slow: a sharp multiplet' : ratio < 0.5 ? 'intermediate: the lines broaden' : ratio < 5 ? 'near coalescence: the lines merge' : 'fast: collapsed to one line (self-decoupled)'}`;
  });
  onInput(['l8i', 'l8j', 'l8k', 'l8dec'], draw);
}

// ------------------------------------------------------------------ 9 resolution
{
  const draw = bindFig('f9', (svg) => {
    const mode = radio('l9m'), mhz = +$('l9mhz').value, w = +$('l9w').value, nz = +$('l9n').value;
    $('l9mhzv').textContent = `${mhz} MHz`; $('l9wv').textContent = `${fx(w)} Hz`;
    const sep = mode === 'J' ? 1.5 : 0.01 * mhz;
    const f = [-sep / 2, sep / 2], wt = [1, 1];
    const half = sep / 2 + 5 * w + 4;
    const peak = 2 / (Math.PI * w);
    const r = plot(svg, { a: half, b: -half, series: [{ f, w: wt, fwhm: w, noise: (nz / 100) * peak }], label: 'Hz from the centre', ymax: peak * 1.25 * 1.08 + (nz / 100) * peak * 2 });
    svg.innerHTML = r.s;
    const yC = lineshape([0], f, wt, w)[0], yP = lineshape([sep / 2], f, wt, w)[0];
    const dip = yC / yP;
    const ok = dip < 0.92 && (nz / 100) * 2 < (1 - dip) * 1.5;
    $('l9read').innerHTML = `Separation <b>${fx(sep, 2)} Hz</b> vs line width ${fx(w)} Hz · centre dip ${fx(dip * 100, 0)} % of the peaks · <span class="${ok ? 'ok' : 'bad'}">${ok ? 'resolved' : 'not resolved'}</span>`;
  });
  onInput(['l9mhz', 'l9w', 'l9n', ...document.querySelectorAll('input[name=l9m]')], draw);
}

// ------------------------------------------------------------------ 10 second order
{
  const draw = bindFig('f10', (svg) => {
    const [nA, nB] = $('l10s').value.split(',').map(Number), dd = +$('l10d').value, J = +$('l10j').value, mhz = +$('l10mhz').value, col = C();
    $('l10dv').textContent = `${fx(dd, 3)} ppm`; $('l10jv').textContent = `${fx(J)} Hz`; $('l10mhzv').textContent = `${mhz} MHz`;
    const dnu = dd * mhz;
    const groups = [{ nu: dnu / 2, n: nA }, { nu: -dnu / 2, n: nB }];
    const Jm = [[0, J], [J, 0]];
    const q = simulate(groups, Jm), fo = simulate(groups, Jm, { mode: 'first' });
    const half = dnu / 2 + ((nA + nB) * J) / 2 + 10;
    const r = plot(svg, { a: half, b: -half, series: [{ f: fo.freq, w: fo.inten, fwhm: 0.7, color: col.mute, dash: '4 3', width: 1.1 }, { f: q.freq, w: q.inten, fwhm: 0.7, color: col.ink, width: 1.5 }], label: 'Hz from the centre' });
    const L = (n) => (n === 1 ? '' : String.fromCharCode(8320 + n));
    const ratio = J ? dnu / J : Infinity;
    const name = ratio > 10 ? `A${L(nA)}X${L(nB)}` : `A${L(nA)}B${L(nB)}`;
    svg.innerHTML = r.s + peakLabels(r, [{ x: dnu / 2, t: 'A', color: col.blue, bold: true, y: 16 }, { x: -dnu / 2, t: nB === nA && nA === 1 && ratio <= 10 ? 'B' : ratio > 10 ? 'X' : 'B', color: col.coral, bold: true, y: 16 }]);
    $('l10read').innerHTML = `Δν = ${fx(dnu, 1)} Hz · Δν/J = <b>${J ? fx(ratio, 1) : '∞'}</b> · <b>${name}</b> · ${ratio > 10 ? 'close to first order' : ratio > 3 ? 'roofing visible' : 'strongly second order'}. Solid: full simulation; dashed: n + 1 rule.`;
  });
  onInput(['l10s', 'l10d', 'l10j', 'l10mhz'], draw);
}

// ------------------------------------------------------------------ 11 purity quiz
{
  const MHZ = 400, SOLV = 'CDCl3';
  const CMP = { groups: [{ d: 8.03, n: 2 }, { d: 7.55, n: 1 }, { d: 7.43, n: 2 }, { d: 3.91, n: 3 }], J: [[0, 0, 1.3, 0], [0, 0, 7.5, 0], [1.3, 7.5, 0, 0], [0, 0, 0, 0]], mw: 136.15 };
  CMP.J[0][2] = CMP.J[2][0] = 7.8; CMP.J[0][1] = CMP.J[1][0] = 1.3;
  const POOL = ['etoac', 'acetone', 'dcm', 'ether', 'hexane', 'thf', 'et3n', 'acetonitrile', 'acetic'];
  const cmpSim = simulate(CMP.groups.map((g) => ({ nu: g.d * MHZ, n: g.n })), CMP.J);
  let cur = null;
  const newSample = () => {
    seed = (Date.now() % 100000) + 11;
    const pool = IMPURITIES.filter((x) => POOL.includes(x.id));
    const imp = pool[Math.floor(rnd() * pool.length) % pool.length];
    if (!imp) return;
    const molpct = Math.round((1 + rnd() * 14) * 10) / 10;
    const idx = imp.groups.map((g, i) => (g.at[SOLV] == null ? -1 : i)).filter((i) => i >= 0);
    const groups = idx.map((i) => ({ nu: imp.groups[i].at[SOLV] * MHZ, n: Math.max(1, Math.round(imp.groups[i].n)) }));
    const J = idx.map(() => idx.map(() => 0));
    for (const [a, b, v] of imp.J || []) { const ia = idx.indexOf(a), ib = idx.indexOf(b); if (ia >= 0 && ib >= 0) J[ia][ib] = J[ib][ia] = v; }
    cur = { imp, molpct, sim: simulate(groups, J), groups: idx.map((i) => imp.groups[i]) };
    $('l11ans').value = ''; $('l11read').textContent = '';
    draw();
  };
  const draw = bindFig('f11', (svg) => {
    if (!cur) return;
    const col = C(), k = cur.molpct / 100, sv = SOLVENTS[SOLV];
    const f = [...cmpSim.freq, ...cur.sim.freq, 0, sv.residual[0].delta * MHZ, sv.water * MHZ].map((x) => x / MHZ);
    const w = [...cmpSim.inten, ...cur.sim.inten.map((x) => x * k), 0.4, 0.3, 0.5];
    const r = plot(svg, { a: 8.6, b: -0.4, series: [{ f, w, fwhm: 1.2 / MHZ }], yscale: 0.3, label: 'δ (ppm) · 400 MHz · CDCl₃ · OCH₃ peak off scale', mb: 50 });
    let s = r.s;
    // integrals: OCH3 = 3.00
    const items = [...CMP.groups.map((g) => ({ d: g.d, v: g.n, lab: '' })), ...cur.groups.map((g) => ({ d: g.at[SOLV], v: g.n * k, lab: cur.imp.name }))].sort((a, b) => b.d - a.d);
    const reg = [];
    for (const it of items) { const L = reg[reg.length - 1]; if (L && Math.abs(r.X(L.d) - r.X(it.d)) < 30) { L.v += it.v; L.lab = L.lab || it.lab; } else reg.push({ ...it }); }
    for (const g of reg) {
      const x = r.X(g.d);
      s += `<text x="${x}" y="${r.H - r.mb + 32}" text-anchor="middle" font-size="11" fill="${col.blue}">${fx(g.v, 2)}</text>`;
    }
    if ($('l11lab').checked) {
      s += peakLabels(r, [...cur.groups.map((g) => ({ x: g.at[SOLV], t: cur.imp.name, color: col.coral, y: 30 })), { x: 0, t: 'TMS', color: col.mute, y: 50 }, { x: sv.residual[0].delta, t: 'CHCl₃', color: col.mute, y: 50 }, { x: sv.water, t: 'H₂O', color: col.mute, y: 50 }]);
    }
    s += `<text x="${r.X(8.55)}" y="${r.H - r.mb + 46}" font-size="11" fill="${col.mute}">integrals (blue), OCH₃ at 3.91 = 3.00</text>`;
    svg.innerHTML = s;
  });
  $('l11new').addEventListener('click', newSample);
  $('l11lab').addEventListener('change', draw);
  $('l11chk').addEventListener('click', () => {
    if (!cur) return;
    const a = parseFloat($('l11ans').value);
    const g = cur.groups.reduce((p, q) => (q.n >= p.n ? q : p));
    const I = g.n * cur.molpct / 100;
    const explain = `${cur.imp.name}: its ${g.at[SOLV].toFixed(2)} ppm peak (${g.n}H) integrates to ${fx(I, 2)}, so (${fx(I, 2)} / ${g.n}) ÷ (3.00 / 3) × 100 = <b>${fx(cur.molpct, 1)} mol %</b> (≈ ${fx(cur.molpct / 100 * cur.imp.mw / CMP.mw * 100 / (1 + cur.molpct / 100 * cur.imp.mw / CMP.mw), 1)} wt %).`;
    if (!Number.isFinite(a)) { $('l11read').innerHTML = 'Enter a number first.'; return; }
    const ok = Math.abs(a - cur.molpct) <= Math.max(0.5, 0.1 * cur.molpct);
    $('l11read').innerHTML = `<span class="${ok ? 'ok' : 'bad'}">${ok ? 'Correct!' : 'Not quite.'}</span> ${explain}`;
  });
  newSample();
}

// ------------------------------------------------------------------ 12 equivalence
{
  const MHZ = 400;
  // bonds: [x1,y1,x2,y2,type] type s|d|w (wedge)|h (hash). labels: {x,y,t,set,id}
  const EX = {
    butanol: {
      title: '2-butanol', a: 1.62, b: 0.82, fw: 0.9,
      bonds: [[40, 100, 90, 70, 's'], [90, 70, 140, 100, 's'], [140, 100, 190, 70, 's'], [90, 70, 90, 30, 'w'], [140, 100, 120, 138, 'w'], [140, 100, 160, 138, 'h'], [90, 70, 70, 40, 'h']],
      labels: [{ x: 28, y: 106, t: 'H₃C', set: 'e' }, { x: 204, y: 76, t: 'CH₃', set: 'a' }, { x: 90, y: 22, t: 'OH' }, { x: 64, y: 36, t: 'H', set: 'd' }, { x: 116, y: 152, t: 'Hₐ', set: 'b', id: 'Ha' }, { x: 166, y: 152, t: 'H_b', set: 'c', id: 'Hb' }],
      pair: ['Ha', 'Hb'],
      test: 'Replace Hₐ or H_b by Z: the two products have the same configuration at C2 but opposite configuration at C3. They are <b>diastereomers</b>, so Hₐ and H_b are <b>diastereotopic</b>: different environments, different shifts, and they couple to each other (²J ≈ −13.6 Hz).',
      verdict: { a: 'the CH₃ of the ethyl group (fast rotation makes its 3 H equivalent)', b: 'Hₐ only: diastereotopic with H_b', c: 'H_b only: diastereotopic with Hₐ', d: 'the CH next to OH (at 3.73 ppm, off this window)', e: 'the CH₃ on C1' },
      split: true,
      sim(dd, eqv) {
        const m = 1.465;
        if (eqv) return { groups: [{ nu: 0.93 * MHZ, n: 3 }, { nu: m * MHZ, n: 2 }, { nu: 3.73 * MHZ, n: 1 }, { nu: 1.19 * MHZ, n: 3 }], J: [[0, 7.4, 0, 0], [7.4, 0, 6.25, 0], [0, 6.25, 0, 6.2], [0, 0, 6.2, 0]], sets: { a: [0], b: [1], c: [1], d: [2], e: [3] } };
        return { groups: [{ nu: 0.93 * MHZ, n: 3 }, { nu: (m + dd / 2) * MHZ, n: 1 }, { nu: (m - dd / 2) * MHZ, n: 1 }, { nu: 3.73 * MHZ, n: 1 }, { nu: 1.19 * MHZ, n: 3 }],
          J: [[0, 7.4, 7.4, 0, 0], [7.4, 0, -13.6, 5.5, 0], [7.4, -13.6, 0, 7.0, 0], [0, 5.5, 7.0, 0, 6.2], [0, 0, 0, 6.2, 0]], sets: { a: [0], b: [1], c: [2], d: [3], e: [4] } };
      },
    },
    etoac: {
      title: 'ethyl acetate', a: 4.35, b: 0.95, fw: 0.9,
      bonds: [[30, 100, 70, 75, 's'], [70, 75, 70, 35, 'd'], [70, 75, 110, 100, 's'], [110, 100, 150, 75, 's'], [150, 75, 190, 100, 's'], [150, 75, 130, 38, 'w'], [150, 75, 170, 38, 'h']],
      labels: [{ x: 18, y: 106, t: 'H₃C', set: 'c' }, { x: 70, y: 27, t: 'O' }, { x: 110, y: 112, t: 'O' }, { x: 204, y: 106, t: 'CH₃', set: 'a' }, { x: 126, y: 30, t: 'Hₐ', set: 'b', id: 'Ha' }, { x: 176, y: 30, t: 'H_b', set: 'b', id: 'Hb' }],
      pair: ['Ha', 'Hb'],
      test: 'Replace Hₐ or H_b by Z: the two products are mirror images. They are <b>enantiomers</b>, so Hₐ and H_b are <b>enantiotopic</b>. In an ordinary (non-chiral) solvent they are equivalent and give one quartet.',
      verdict: { a: 'the CH₃ of the ethyl group', b: 'Hₐ and H_b together: enantiotopic, so equivalent', c: 'the acetyl CH₃' },
      sim() { return { groups: [{ nu: 1.26 * MHZ, n: 3 }, { nu: 4.12 * MHZ, n: 2 }, { nu: 2.05 * MHZ, n: 3 }], J: [[0, 7.1, 0], [7.1, 0, 0], [0, 0, 0]], sets: { a: [0], b: [1], c: [2] } }; },
    },
    para: {
      title: '4-chloroanisole', a: 7.38, b: 6.68, fw: 0.6,
      ring: true,
      pair: ['HA', "HA'"],
      test: 'Replace H_A or H_A′ by Z: rotating the molecule by 180° turns one product into the other. They are <b>identical</b>, so H_A and H_A′ are chemically equivalent (same shift). But they are <b>not magnetically equivalent</b>: H_A couples to its ortho neighbour H_B with 8.9 Hz and to H_B′ (para) with only 0.3 Hz. That is why the pattern (AA′BB′) has extra small lines and is not two clean doublets.',
      verdict: { A: 'H_A and H_A′: chemically equivalent', B: 'H_B and H_B′: chemically equivalent' },
      split: 'mag',
      sim(dd, eqv) {
        if (eqv) return { groups: [{ nu: 7.23 * MHZ, n: 2 }, { nu: 6.82 * MHZ, n: 2 }], J: [[0, 8.9], [8.9, 0]], sets: { A: [0], B: [1] } };
        const A = 7.23 * MHZ, B = 6.82 * MHZ;
        return { groups: [{ nu: A, n: 1 }, { nu: A, n: 1 }, { nu: B, n: 1 }, { nu: B, n: 1 }],
          J: [[0, 2.6, 8.9, 0.3], [2.6, 0, 0.3, 8.9], [8.9, 0.3, 0, 3.0], [0.3, 8.9, 3.0, 0]], sets: { A: [0, 1], B: [2, 3] } };
      },
    },
  };
  // benzene ring for 4-chloroanisole
  {
    const cx = 110, cy = 82, R = 34, P = [...Array(6)].map((_, i) => [cx + R * Math.sin((i * Math.PI) / 3), cy - R * Math.cos((i * Math.PI) / 3)]);
    const b = [];
    for (let i = 0; i < 6; i++) b.push([...P[i], ...P[(i + 1) % 6], i % 2 ? 's' : 'd']);
    const out = (i, L) => [cx + (R + L) * Math.sin((i * Math.PI) / 3), cy - (R + L) * Math.cos((i * Math.PI) / 3)];
    b.push([...P[0], ...out(0, 18), 's'], [...P[3], ...out(3, 18), 's']);
    EX.para.bonds = b;
    const lab = (i, t, set, id) => { const [x, y] = out(i, 30); return { x, y: y + 5, t, set, id }; };
    EX.para.labels = [{ x: cx, y: cy - R - 24, t: 'Cl' }, { x: cx, y: cy + R + 34, t: 'OCH₃' }, lab(1, "H_A′", 'A', "HA'"), lab(5, 'H_A', 'A', 'HA'), lab(2, "H_B′", 'B'), lab(4, 'H_B', 'B')];
  }
  const sub = (t) => t.replace(/_([A-Za-z])/g, '<tspan font-size="0.75em" dy="3">$1</tspan>');
  const hsub = (t) => t.replace(/_([A-Za-z])/g, '<sub>$1</sub>');
  let sel = null;
  const drawStruct = (ex, col, ox, pickZ) => {
    let s = '';
    for (const [x1, y1, x2, y2, t] of ex.bonds) {
      const X1 = x1 + ox, X2 = x2 + ox;
      if (t === 'w') { const dx = y2 - y1, dy = -(x2 - x1), L = Math.hypot(dx, dy) || 1, k = 4 / L; s += `<polygon points="${X1},${y1} ${X2 + dx * k},${y2 + dy * k} ${X2 - dx * k},${y2 - dy * k}" fill="${col.ink}"/>`; }
      else if (t === 'h') { for (let q = 1; q <= 5; q++) { const f = q / 6, x = X1 + (X2 - X1) * f, y = y1 + (y2 - y1) * f, dx = (y2 - y1), dy = -(x2 - x1), L = Math.hypot(dx, dy), k = (4 * f) / L; s += `<line x1="${x - dx * k}" y1="${y - dy * k}" x2="${x + dx * k}" y2="${y + dy * k}" stroke="${col.ink}" stroke-width="1.3"/>`; } }
      else {
        s += `<line x1="${X1}" y1="${y1}" x2="${X2}" y2="${y2}" stroke="${col.ink}" stroke-width="1.6"/>`;
        if (t === 'd') { const dx = -(y2 - y1), dy = x2 - x1, L = Math.hypot(dx, dy), k = 5 / L; s += `<line x1="${X1 + dx * k}" y1="${y1 + dy * k}" x2="${X2 + dx * k}" y2="${y2 + dy * k}" stroke="${col.ink}" stroke-width="1.6"/>`; }
      }
    }
    for (const l of ex.labels) {
      const z = pickZ && l.id === pickZ, on = !pickZ && sel && l.set === sel;
      const t = z ? 'Z' : l.t;
      s += `<text x="${l.x + ox}" y="${l.y}" text-anchor="middle" font-size="${pickZ ? 17 : 15}" font-weight="${on || z ? 700 : 500}" fill="${z ? col.coral : on ? col.blue : col.ink}" paint-order="stroke" stroke="${col.bg}" stroke-width="5"${l.set && !pickZ ? ` data-set="${l.set}" style="cursor:pointer"` : ''}>${sub(t)}</text>`;
    }
    return s;
  };
  const draw = bindFig('f12', (svg) => {
    const ex = EX[$('l12x').value], col = C(), eqv = $('l12eq').checked, dd = +$('l12d').value;
    $('l12dv').textContent = `${fx(dd, 3)} ppm`;
    $('l12dl').style.display = ex.split === true && !eqv ? '' : 'none';
    $('l12eql').style.display = ex.split ? '' : 'none';
    $('l12eqt').innerHTML = hsub(ex.split === 'mag' ? 'pretend they are magnetically equivalent' : 'pretend Hₐ and H_b are equivalent');
    const m = ex.sim(dd, eqv), q = simulate(m.groups, m.J);
    const series = [{ f: q.freq.map((x) => x / MHZ), w: q.inten, fwhm: ex.fw / MHZ, color: col.ink }];
    if (sel && m.sets[sel]) {
      const idx = q.owner.map((o, i) => (m.sets[sel].includes(o) ? i : -1)).filter((i) => i >= 0);
      series.push({ f: idx.map((i) => q.freq[i] / MHZ), w: idx.map((i) => q.inten[i]), fwhm: ex.fw / MHZ, color: col.blue, width: 2.2, noScale: true });
    }
    const r = plot(svg, { a: ex.a, b: ex.b, series, label: `δ (ppm) · ${MHZ} MHz`, mt: 175 });
    const W = r.W;
    let s = r.s + drawStruct(ex, col, 0, null);
    // replace-one-H test, drawn twice with Z
    const sc = W > 640 ? 0.7 : 0.55, ow = 240 * sc, ox1 = W - 2 * ow - 4, ox2 = ox1 + ow;
    if (ox1 > 235) {
      const zl = (i) => sub(ex.labels.find((l) => l.id === ex.pair[i]).t);
      s += `<g transform="translate(${ox1},8) scale(${sc})">${drawStruct(ex, col, 0, ex.pair[0])}</g><g transform="translate(${ox2},8) scale(${sc})">${drawStruct(ex, col, 0, ex.pair[1])}</g>`;
      s += `<line x1="${ox1 - 6}" x2="${ox1 - 6}" y1="10" y2="160" stroke="${col.rule}"/>`;
      s += `<text x="${ox1 + ow / 2}" y="${8 + 160 * sc + 14}" text-anchor="middle" font-size="12" fill="${col.mute}">${zl(0)} → Z</text><text x="${ox2 + ow / 2}" y="${8 + 160 * sc + 14}" text-anchor="middle" font-size="12" fill="${col.mute}">${zl(1)} → Z</text>`;
    }
    svg.innerHTML = s;
    svg.querySelectorAll('text[data-set]').forEach((t) => t.addEventListener('click', () => { sel = sel === t.dataset.set ? null : t.dataset.set; draw(); }));
    const v = sel ? `<b>Selected:</b> ${ex.verdict[sel]} (blue in the spectrum). ` : 'Click a proton label on the left structure to highlight its signal. ';
    $('l12read').innerHTML = hsub(v + '<br>' + ex.test);
  });
  $('l12x').addEventListener('change', () => { sel = null; $('l12eq').checked = false; draw(); });
  onInput(['l12eq', 'l12d'], draw);
}

// ------------------------------------------------------------------ 13 Karplus
{
  const karplus = (phi) => { const c = Math.cos((phi * Math.PI) / 180); return 7.76 * c * c - 1.1 * c + 1.4; };
  const draw = bindFig('f13', (svg) => {
    const phi = +$('l13p').value, J = karplus(phi), col = C(), W = svg.clientWidth, H = svg.clientHeight;
    $('l13pv').textContent = `${phi}°`;
    // doublet in Hz on the right part
    const r = plot(svg, { a: 12, b: -12, series: [{ f: [J / 2, -J / 2], w: [1, 1], fwhm: 0.8 }], label: 'Hz from the centre', ml: Math.round(W * 0.62), mt: 60, ymax: 1 / (Math.PI * 0.4) * 1.15 });
    let s = r.s;
    s += `<line x1="${r.X(J / 2)}" x2="${r.X(-J / 2)}" y1="48" y2="48" stroke="${col.blue}"/><text x="${r.X(0)}" y="40" text-anchor="middle" font-size="13" font-weight="700" fill="${col.blue}">J = ${fx(J)} Hz</text>`;
    // Newman projection
    const nx = 70, ny = H / 2 - 10, R = 34;
    s += `<circle cx="${nx}" cy="${ny}" r="${R}" fill="none" stroke="${col.ink}" stroke-width="1.6"/>`;
    const front = [0, 120, 240], back = [180 + phi, 300 + phi, 60 + phi].map((a) => a - 180);
    const pt = (a, L) => [nx + L * Math.sin((a * Math.PI) / 180), ny - L * Math.cos((a * Math.PI) / 180)];
    back.forEach((a, i) => { const [x1, y1] = pt(a, R), [x2, y2] = pt(a, R + 20), [tx, ty] = pt(a, R + 30); s += `<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="${col.ink}" stroke-width="1.6"/><text x="${tx}" y="${ty + 5}" text-anchor="middle" font-size="14" font-weight="${i ? 500 : 700}" fill="${i ? col.mute : col.coral}">${i ? 'R' : 'H'}</text>`; });
    front.forEach((a, i) => { const [x2, y2] = pt(a, R + 20), [tx, ty] = pt(a, R + 30); s += `<line x1="${nx}" y1="${ny}" x2="${x2}" y2="${y2}" stroke="${col.ink}" stroke-width="1.6"/><text x="${tx}" y="${ty + 5}" text-anchor="middle" font-size="14" font-weight="${i ? 500 : 700}" fill="${i ? col.mute : col.blue}">${i ? 'R' : 'H'}</text>`; });
    s += `<text x="${nx}" y="${H - 14}" text-anchor="middle" font-size="12" fill="${col.mute}">dihedral φ = ${phi}°</text>`;
    // Karplus curve
    const x0 = 160, x1 = W * 0.62 - 30, y0 = H - 40, y1 = 30, Jm = 11;
    const KX = (p) => x0 + (p / 180) * (x1 - x0), KY = (j) => y0 - (j / Jm) * (y0 - y1);
    let d = '';
    for (let p = 0; p <= 180; p += 2) d += (p ? 'L' : 'M') + KX(p).toFixed(1) + ',' + KY(karplus(p)).toFixed(1);
    s += `<line x1="${x0}" x2="${x1}" y1="${y0}" y2="${y0}" stroke="${col.ink}"/><line x1="${x0}" x2="${x0}" y1="${y0}" y2="${y1}" stroke="${col.ink}"/>`;
    for (const p of [0, 60, 90, 120, 180]) s += `<text x="${KX(p)}" y="${y0 + 15}" text-anchor="middle" font-size="11" fill="${col.ink}">${p}°</text>`;
    for (const j of [0, 5, 10]) s += `<text x="${x0 - 5}" y="${KY(j) + 4}" text-anchor="end" font-size="11" fill="${col.ink}">${j}</text>`;
    s += `<text x="${x0 + 4}" y="${y1 - 8}" font-size="11" fill="${col.mute}">³J (Hz)</text>`;
    s += `<path d="${d}" fill="none" stroke="${col.blue}" stroke-width="2"/><circle cx="${KX(phi)}" cy="${KY(J)}" r="5" fill="${col.coral}"/>`;
    svg.innerHTML = s;
    const note = phi >= 150 ? 'anti (≈180°): the largest coupling, e.g. <b>axial–axial</b> in a cyclohexane chair (8–12 Hz)' : phi >= 100 ? 'between gauche and anti' : phi >= 75 ? 'near 90°: the coupling almost vanishes' : phi >= 40 ? 'gauche (≈60°): small, e.g. <b>axial–equatorial</b> or <b>equatorial–equatorial</b> (2–5 Hz)' : 'eclipsed (≈0°): large again, but a bit smaller than anti';
    $('l13read').innerHTML = `³J = <b>${fx(J)} Hz</b> · ${note}.`;
  });
  onInput(['l13p'], draw);
  document.querySelectorAll('[data-phi]').forEach((b) => b.addEventListener('click', () => { $('l13p').value = b.dataset.phi; draw(); }));
}

matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => document.querySelectorAll('.fig svg').forEach((s) => s._draw && s._draw()));
new MutationObserver(() => document.querySelectorAll('.fig svg').forEach((s) => s._draw && s._draw())).observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });
}
