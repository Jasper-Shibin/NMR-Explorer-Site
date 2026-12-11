// NMR-Explorer: first-order multiplets (any spin I, partial isotopic abundance) and
// a chemical-exchange line shape used for quadrupolar self-decoupling.
import { spinPattern } from './spin.js';

function merge(f, w, tol = 1e-6) {
  const idx = f.map((_, i) => i).sort((a, b) => f[a] - f[b]);
  const F = [], W = [];
  for (const i of idx) {
    const L = F.length - 1;
    if (L >= 0 && f[i] - F[L] < tol) W[L] += w[i];
    else { F.push(f[i]); W.push(w[i]); }
  }
  return { f: F, w: W };
}

// couplings: [{n, J, I = 0.5, isotopes?: [{I, J, p}], off?: bool}]
// A row with `isotopes` describes n positions that each carry one of the listed
// NMR-active isotopes with probability p (or an inactive one otherwise): satellites.
export function multiplet(nu0, couplings) {
  let f = [nu0], w = [1];
  for (const c of couplings) {
    if (c.off || !c.n) continue;
    if (!c.isotopes) {
      if (!c.J || !(c.I > 0)) continue;
      const pat = spinPattern(c.n, c.I);
      const nf = [], nw = [];
      f.forEach((x, i) => pat.m.forEach((m, k) => { nf.push(x + m * c.J); nw.push(w[i] * pat.w[k]); }));
      ({ f, w } = merge(nf, nw));
      continue;
    }
    for (let pos = 0; pos < c.n; pos++) {
      const pin = 1 - c.isotopes.reduce((s, x) => s + x.p, 0);
      const nf = [], nw = [];
      f.forEach((x, i) => {
        if (pin > 1e-12) { nf.push(x); nw.push(w[i] * pin); }
        for (const iso of c.isotopes) {
          if (iso.p <= 0) continue;
          const pat = spinPattern(1, iso.I);
          pat.m.forEach((m, k) => { nf.push(x + m * iso.J); nw.push(w[i] * iso.p * pat.w[k]); });
        }
      });
      ({ f, w } = merge(nf, nw));
    }
  }
  return { f, w };
}

const NAMES = ['', 'singlet', 'doublet', 'triplet', 'quartet', 'quintet', 'sextet', 'septet', 'octet', 'nonet', 'decet', 'undecet', 'dodecet'];
const ABBR = ['', 's', 'd', 't', 'q', 'quint', 'sext', 'sept', 'oct', 'non'];
export const fmtSpin = (I) => (Math.round(2 * I) % 2 ? `${Math.round(2 * I)}/2` : String(Math.round(I)));

// name of the main pattern, largest J first; equal J (and equal I) merge
export function multipletName(couplings, tol = 0.05) {
  const groups = [];
  for (const c of couplings) {
    if (c.off || !c.n || !c.J || !(c.I > 0) || c.isotopes) continue;
    const g = groups.find((x) => Math.abs(x.J - Math.abs(c.J)) <= tol && x.I === c.I);
    if (g) g.n += c.n; else groups.push({ J: Math.abs(c.J), I: c.I, n: c.n });
  }
  groups.sort((a, b) => b.J - a.J);
  if (!groups.length) return { name: 'singlet', short: 's' };
  const word = (g) => {
    const lines = Math.round(2 * g.n * g.I) + 1;
    return (NAMES[lines] || `${lines}-line multiplet`) + (g.I !== 0.5 ? ` (I = ${fmtSpin(g.I)})` : '');
  };
  const plural = (s) => s.replace(/^(\S+)/, '$1s');
  const name = word(groups[0]) + groups.slice(1).map((g) => ' of ' + plural(word(g))).join('');
  const short = groups.length > 4 ? 'm' : groups.map((g) => (g.I === 0.5 ? ABBR[g.n + 1] || 'm' : `[${Math.round(2 * g.n * g.I) + 1}]`)).join('');
  return { name, short };
}

// small complex linear solve (Gauss-Jordan); A: [[re,im]] n x n, b: [[re,im]]
function csolve(A, b) {
  const n = b.length;
  const M = A.map((row, i) => [...row.map((z) => [...z]), [...b[i]]]);
  const div = (a, c) => { const d = c[0] * c[0] + c[1] * c[1]; return [(a[0] * c[0] + a[1] * c[1]) / d, (a[1] * c[0] - a[0] * c[1]) / d]; };
  const mul = (a, c) => [a[0] * c[0] - a[1] * c[1], a[0] * c[1] + a[1] * c[0]];
  for (let c = 0; c < n; c++) {
    let p = c;
    for (let r = c + 1; r < n; r++) if (Math.hypot(...M[r][c]) > Math.hypot(...M[p][c])) p = r;
    [M[c], M[p]] = [M[p], M[c]];
    const piv = M[c][c];
    for (let k = c; k <= n; k++) M[c][k] = div(M[c][k], piv);
    for (let r = 0; r < n; r++) {
      if (r === c) continue;
      const f = M[r][c];
      for (let k = c; k <= n; k++) { const t = mul(f, M[c][k]); M[r][k] = [M[r][k][0] - t[0], M[r][k][1] - t[1]]; }
    }
  }
  return M.map((row) => row[n]);
}

// Spectrum of a signal split by one nucleus of spin I (2I+1 equally populated states, lines
// at m*J) whose spin state flips at rate k (s^-1) between all states: the quadrupolar
// relaxation picture of "self-decoupling". lw = natural line width (Hz). xs in Hz.
export function exchangeSpectrum(xs, nu0, I, J, k, lw) {
  const ms = spinPattern(1, I).m;
  const n = ms.length;
  const p = 1 / n;
  return xs.map((nu) => {
    const A = ms.map((mj, j) => ms.map((ml, l) => {
      if (j === l) return [Math.PI * lw + k * (n - 1), 2 * Math.PI * (nu - (nu0 + mj * J))];
      return [-k, 0];
    }));
    const x = csolve(A, ms.map(() => [p, 0]));
    return 2 * x.reduce((s, z) => s + z[0], 0);   // unit area
  });
}
