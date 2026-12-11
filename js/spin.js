// NMR-Explorer: spin simulation engine (plain JavaScript, no dependencies).
// Frequencies are in Hz. A "group" is a set of magnetically equivalent spin-1/2 nuclei.
// mode "quantum": strongly coupled groups are solved exactly from the spin Hamiltonian
//   H = sum_i nu_i Iz_i + sum_{i<j} J_ij I_i.I_j  (equivalent groups as composite spins),
//   weak couplings to spins outside a cluster are added to first order (X approximation)
//   using J_eff = sum_g (d f / d nu_g) J_gh  (Hellmann-Feynman derivative of each line).
// mode "first": every coupling first order (n+1 rule).

export function binom(n, k) {
  if (k < 0 || k > n) return 0;
  let r = 1;
  for (let i = 1; i <= k; i++) r = (r * (n - k + i)) / i;
  return Math.round(r);
}

// first-order pattern of n equivalent nuclei of spin I: {m: [...], w: [...]} (w sums to 1)
export function spinPattern(n, I = 0.5) {
  const I2 = Math.round(2 * I);
  if (n <= 0 || I2 <= 0) return { m: [0], w: [1] };
  let w = [1];
  for (let k = 0; k < n; k++) {
    const nw = new Array(w.length + I2).fill(0);
    for (let a = 0; a < w.length; a++) for (let b = 0; b <= I2; b++) nw[a + b] += w[a];
    w = nw;
  }
  const s = w.reduce((x, y) => x + y, 0);
  return { m: w.map((_, i) => i - (w.length - 1) / 2), w: w.map((x) => x / s), counts: w };
}

// symmetric eigenproblem, cyclic Jacobi. A: Float64Array n*n (row-major), destroyed.
export function eigh(A, n) {
  const V = new Float64Array(n * n);
  for (let i = 0; i < n; i++) V[i * n + i] = 1;
  if (n === 1) return { E: [A[0]], V };
  let norm = 0;
  for (let i = 0; i < n * n; i++) norm += A[i] * A[i];
  const tol = 1e-22 * Math.max(norm, 1e-300);
  for (let sweep = 0; sweep < 60; sweep++) {
    let off = 0;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) off += A[p * n + q] ** 2;
    if (off < tol) break;
    for (let p = 0; p < n - 1; p++) {
      for (let q = p + 1; q < n; q++) {
        const apq = A[p * n + q];
        if (Math.abs(apq) < 1e-300) continue;
        const app = A[p * n + p], aqq = A[q * n + q];
        const theta = (aqq - app) / (2 * apq);
        const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
        const c = 1 / Math.sqrt(t * t + 1), s = t * c;
        for (let k = 0; k < n; k++) {
          const akp = A[k * n + p], akq = A[k * n + q];
          A[k * n + p] = c * akp - s * akq;
          A[k * n + q] = s * akp + c * akq;
        }
        for (let k = 0; k < n; k++) {
          const apk = A[p * n + k], aqk = A[q * n + k];
          A[p * n + k] = c * apk - s * aqk;
          A[q * n + k] = s * apk + c * aqk;
        }
        for (let k = 0; k < n; k++) {
          const vkp = V[k * n + p], vkq = V[k * n + q];
          V[k * n + p] = c * vkp - s * vkq;
          V[k * n + q] = s * vkp + c * vkq;
        }
      }
    }
  }
  const E = new Array(n);
  for (let i = 0; i < n; i++) E[i] = A[i * n + i];
  return { E, V };
}

// total-spin manifolds of n equivalent spin-1/2: [[2F, degeneracy], ...]
export function compositeSpins(n) {
  const out = [];
  for (let k = 0; k <= Math.floor(n / 2); k++) {
    const deg = binom(n, k) - (k >= 1 ? binom(n, k - 1) : 0);
    if (deg > 0) out.push([n - 2 * k, deg]);
  }
  return out;
}

// exact spectrum of spins with 2F = F2[i], offsets nu[i] (Hz), couplings J[i][j] (Hz)
function exact(F2, nu, J) {
  const k = F2.length;
  const F = F2.map((x) => x / 2);
  const sizes = F2.map((x) => x + 1);
  const strides = new Array(k).fill(1);
  for (let i = k - 2; i >= 0; i--) strides[i] = strides[i + 1] * sizes[i + 1];
  const D = strides[0] * sizes[0];
  const m = new Float64Array(D * k);
  const M2 = new Int32Array(D);
  for (let s = 0; s < D; s++) {
    let rem = s, tot = 0;
    for (let i = 0; i < k; i++) {
      const q = Math.floor(rem / strides[i]);
      rem -= q * strides[i];
      const m2 = F2[i] - 2 * q;
      m[s * k + i] = m2 / 2;
      tot += m2;
    }
    M2[s] = tot;
  }
  const blocks = new Map();
  const pos = new Int32Array(D);
  for (let s = 0; s < D; s++) {
    if (!blocks.has(M2[s])) blocks.set(M2[s], []);
    const b = blocks.get(M2[s]);
    pos[s] = b.length;
    b.push(s);
  }
  const cp = (Fi, mi) => Math.sqrt(Math.max(Fi * (Fi + 1) - mi * (mi + 1), 0));
  const cm = (Fi, mi) => Math.sqrt(Math.max(Fi * (Fi + 1) - mi * (mi - 1), 0));
  const eig = new Map();
  for (const [Mv, sel] of blocks) {
    const n = sel.length;
    const H = new Float64Array(n * n);
    for (let a = 0; a < n; a++) {
      const s = sel[a];
      let d = 0;
      for (let i = 0; i < k; i++) {
        d += nu[i] * m[s * k + i];
        for (let j = i + 1; j < k; j++) d += J[i][j] * m[s * k + i] * m[s * k + j];
      }
      H[a * n + a] = d;
      for (let i = 0; i < k; i++) {
        if (m[s * k + i] >= F[i] - 1e-9) continue;
        for (let j = 0; j < k; j++) {
          if (i === j || !J[i][j] || m[s * k + j] <= -F[j] + 1e-9) continue;
          const t = s - strides[i] + strides[j];
          H[pos[t] * n + a] += 0.5 * J[i][j] * cp(F[i], m[s * k + i]) * cm(F[j], m[s * k + j]);
        }
      }
    }
    const { E, V } = eigh(H, n);
    // Z[a][i] = <a|Iz_i|a>
    const Z = new Float64Array(n * k);
    for (let a = 0; a < n; a++)
      for (let r = 0; r < n; r++) {
        const v2 = V[r * n + a] ** 2;
        if (v2 < 1e-16) continue;
        for (let i = 0; i < k; i++) Z[a * k + i] += v2 * m[sel[r] * k + i];
      }
    eig.set(Mv, { E, V, Z, sel });
  }
  const freq = [], inten = [], Dm = [];
  for (const [Mv, up] of eig) {
    const lo = eig.get(Mv - 2);
    if (!lo) continue;
    const n1 = up.sel.length, n0 = lo.sel.length;
    // T (n0 x n1) = <lower basis| sum_i I-_i |upper basis>
    const T = new Float64Array(n0 * n1);
    for (let b = 0; b < n1; b++) {
      const s = up.sel[b];
      for (let i = 0; i < k; i++) {
        const mi = m[s * k + i];
        if (mi <= -F[i] + 1e-9) continue;
        T[pos[s + strides[i]] * n1 + b] += cm(F[i], mi);
      }
    }
    // A = V0^T T V1
    const TV = new Float64Array(n0 * n1);
    for (let r = 0; r < n0; r++)
      for (let b = 0; b < n1; b++) {
        const t = T[r * n1 + b];
        if (!t) continue;
        for (let c = 0; c < n1; c++) TV[r * n1 + c] += t * up.V[b * n1 + c];
      }
    for (let a = 0; a < n0; a++)
      for (let c = 0; c < n1; c++) {
        let s = 0;
        for (let r = 0; r < n0; r++) s += lo.V[r * n0 + a] * TV[r * n1 + c];
        const I = s * s;
        if (I < 1e-7) continue;
        freq.push(up.E[c] - lo.E[a]);
        inten.push(I);
        const d = new Array(k);
        for (let i = 0; i < k; i++) d[i] = up.Z[c * k + i] - lo.Z[a * k + i];
        Dm.push(d);
      }
  }
  return { freq, inten, D: Dm };
}

// groups: [{nu (Hz), n}], J: k x k matrix (Hz). Returns {freq, inten, owner, info}
export function simulate(groups, J, { mode = 'quantum', maxDim = 256 } = {}) {
  const k = groups.length;
  const nu = groups.map((g) => g.nu);
  const ns = groups.map((g) => Math.max(1, g.n | 0));
  const pairs = [];
  const ratio = new Map();
  for (let i = 0; i < k; i++)
    for (let j = i + 1; j < k; j++)
      if (Math.abs(J[i][j]) > 1e-9) {
        pairs.push([i, j]);
        const dnu = Math.abs(nu[i] - nu[j]);
        ratio.set(i * k + j, dnu < 1e-9 ? Infinity : Math.abs(J[i][j]) / dnu);
      }
  const clusters = (th) => {
    const parent = [...Array(k).keys()];
    const find = (a) => { while (parent[a] !== a) a = parent[a] = parent[parent[a]]; return a; };
    for (const [i, j] of pairs) if (ratio.get(i * k + j) > th) parent[find(i)] = find(j);
    const comp = new Map();
    for (let i = 0; i < k; i++) { const r = find(i); if (!comp.has(r)) comp.set(r, []); comp.get(r).push(i); }
    return [...comp.values()];
  };
  const dim = (c) => c.reduce((p, i) => p * (ns[i] + 1), 1);
  let comps, th;
  if (mode === 'first') { comps = groups.map((_, i) => [i]); th = Infinity; }
  else {
    th = -1;
    const cuts = [...new Set(ratio.values())].sort((a, b) => a - b);
    comps = clusters(th);
    let ci = 0;
    while (Math.max(...comps.map(dim)) > maxDim && ci < cuts.length) { th = cuts[ci++]; comps = clusters(th); }
  }
  const out = { freq: [], inten: [], owner: [], info: [] };
  for (const c of comps) {
    c.sort((a, b) => a - b);
    const cset = new Set(c);
    let f = [], w = [], Dm = [];
    if (c.length === 1) { f = [nu[c[0]]]; w = [ns[c[0]]]; Dm = [[1]]; }
    else {
      const options = c.map((i) => compositeSpins(ns[i]));
      const combos = options.reduce((acc, opt) => acc.flatMap((a) => opt.map((o) => [...a, o])), [[]]);
      for (const combo of combos) {
        const keep = [];
        combo.forEach((o, a) => { if (o[0] > 0) keep.push(a); });
        if (!keep.length) continue;
        const wgt = combo.reduce((p, o) => p * o[1], 1);
        const r = exact(keep.map((a) => combo[a][0]), keep.map((a) => nu[c[a]]),
          keep.map((a) => keep.map((b) => J[c[a]][c[b]])));
        for (let l = 0; l < r.freq.length; l++) {
          f.push(r.freq[l]);
          w.push(r.inten[l] * wgt);
          const d = new Array(c.length).fill(0);
          keep.forEach((a, x) => { d[a] = r.D[l][x]; });
          Dm.push(d);
        }
      }
      const tot = w.reduce((x, y) => x + y, 0);
      const nH = c.reduce((s, i) => s + ns[i], 0);
      if (tot > 0) w = w.map((x) => (x * nH) / tot);
    }
    let owner = Dm.map((d) => { let b = 0; d.forEach((v, a) => { if (Math.abs(v) > Math.abs(d[b])) b = a; }); return c[b]; });
    const outside = [];
    for (let h = 0; h < k; h++) if (!cset.has(h) && c.some((i) => Math.abs(J[i][h]) > 1e-9)) outside.push(h);
    for (const h of outside) {
      const pat = spinPattern(ns[h]);
      const nf = [], nw = [], no = [], nd = [];
      for (let l = 0; l < f.length; l++) {
        let Jeff = 0;
        c.forEach((i, a) => { Jeff += Dm[l][a] * J[i][h]; });
        for (let q = 0; q < pat.m.length; q++) {
          nf.push(f[l] + Jeff * pat.m[q]); nw.push(w[l] * pat.w[q]); no.push(owner[l]); nd.push(Dm[l]);
        }
      }
      f = nf; w = nw; owner = no; Dm = nd;
    }
    const wmax = Math.max(...w, 1e-30);
    for (let l = 0; l < f.length; l++) if (w[l] > 1e-6 * wmax) { out.freq.push(f[l]); out.inten.push(w[l]); out.owner.push(owner[l]); }
    if (c.length > 1) out.info.push({ groups: c, states: dim(c), weak: outside.length });
  }
  if (mode !== 'first' && th >= 0) out.info.push({ cutoff: th, maxDim });
  return out;
}

// merge lines closer than tol Hz (keeps the owner of the stronger line)
export function mergeLines(freq, inten, owner, tol = 0.01) {
  const idx = freq.map((_, i) => i).sort((a, b) => freq[a] - freq[b]);
  const F = [], W = [], O = [];
  for (const i of idx) {
    const L = F.length - 1;
    if (L >= 0 && freq[i] - F[L] < tol) {
      const t = W[L] + inten[i];
      F[L] = (F[L] * W[L] + freq[i] * inten[i]) / t;
      if (inten[i] > W[L]) O[L] = owner[i];
      W[L] = t;
    } else { F.push(freq[i]); W.push(inten[i]); O.push(owner[i]); }
  }
  return { freq: F, inten: W, owner: O };
}

// Lorentzian (area-normalised) sum at points x (Hz). lines sorted by freq for speed.
export function lineshape(x, freq, inten, fwhm, widths = null) {
  const y = new Float64Array(x.length);
  const n = freq.length;
  if (!n) return y;
  const order = freq.map((_, i) => i).sort((a, b) => freq[a] - freq[b]);
  const F = order.map((i) => freq[i]), W = order.map((i) => inten[i]);
  const G = order.map((i) => (widths ? widths[i] : fwhm) / 2);
  const gmax = Math.max(...G);
  const reach = gmax * 400;
  let lo = 0;
  for (let p = 0; p < x.length; p++) {
    const xp = x[p];
    while (lo < n && F[lo] < xp - reach) lo++;
    let s = 0;
    for (let q = lo; q < n && F[q] <= xp + reach; q++) {
      const d = xp - F[q], g = G[q];
      s += (W[q] * g) / (Math.PI * (d * d + g * g));
    }
    y[p] = s;
  }
  return y;
}
