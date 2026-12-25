(function(){var B='my2fqgjj';try{if(location.protocol==='file:')return;fetch('version.json?t='+Date.now(),{cache:'no-store'}).then(function(r){return r.ok?r.json():null}).then(function(j){if(!j||!j.v||j.v===B)return;var k='nmrx_reload_'+j.v;if(sessionStorage.getItem(k))return;sessionStorage.setItem(k,'1');var u=new URL(location.href);u.searchParams.set('v',j.v);location.replace(u.href);}).catch(function(){});}catch(e){}})();window.OCL_RESOURCES_URL=window.OCL_RESOURCES_URL||'vendor/openchemlib/resources.json';window.__NMRX_HOSE=window.__NMRX_HOSE||{};(function(){var f=window.fetch;window.fetch=function(u){var s=String(u);if(/resources\.json$/.test(s)&&typeof window.__NMRX_RES==='string'){var t=window.__NMRX_RES;return Promise.resolve({ok:true,status:200,text:function(){return Promise.resolve(t);},json:function(){return Promise.resolve(JSON.parse(t));}});}var m=/data\/hose_(\w+)\.json$/.exec(s);if(m&&window.__NMRX_HOSE[m[1]]){var d=window.__NMRX_HOSE[m[1]];return Promise.resolve({ok:true,json:function(){return Promise.resolve(d);}});}return f?f.apply(this,arguments):Promise.reject(new Error('offline'));};})();
(() => {
  // nmr/js/spin.js
  function binom(n, k) {
    if (k < 0 || k > n) return 0;
    let r = 1;
    for (let i = 1; i <= k; i++) r = r * (n - k + i) / i;
    return Math.round(r);
  }
  function spinPattern(n, I = 0.5) {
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
  function eigh(A, n) {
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
  function compositeSpins(n) {
    const out = [];
    for (let k = 0; k <= Math.floor(n / 2); k++) {
      const deg = binom(n, k) - (k >= 1 ? binom(n, k - 1) : 0);
      if (deg > 0) out.push([n - 2 * k, deg]);
    }
    return out;
  }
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
    const blocks = /* @__PURE__ */ new Map();
    const pos = new Int32Array(D);
    for (let s = 0; s < D; s++) {
      if (!blocks.has(M2[s])) blocks.set(M2[s], []);
      const b = blocks.get(M2[s]);
      pos[s] = b.length;
      b.push(s);
    }
    const cp = (Fi, mi) => Math.sqrt(Math.max(Fi * (Fi + 1) - mi * (mi + 1), 0));
    const cm = (Fi, mi) => Math.sqrt(Math.max(Fi * (Fi + 1) - mi * (mi - 1), 0));
    const eig = /* @__PURE__ */ new Map();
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
      const T = new Float64Array(n0 * n1);
      for (let b = 0; b < n1; b++) {
        const s = up.sel[b];
        for (let i = 0; i < k; i++) {
          const mi = m[s * k + i];
          if (mi <= -F[i] + 1e-9) continue;
          T[pos[s + strides[i]] * n1 + b] += cm(F[i], mi);
        }
      }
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
  function simulate(groups, J, { mode = "quantum", maxDim = 256 } = {}) {
    const k = groups.length;
    const nu = groups.map((g) => g.nu);
    const ns = groups.map((g) => Math.max(1, g.n | 0));
    const pairs = [];
    const ratio = /* @__PURE__ */ new Map();
    for (let i = 0; i < k; i++)
      for (let j = i + 1; j < k; j++)
        if (Math.abs(J[i][j]) > 1e-9) {
          pairs.push([i, j]);
          const dnu = Math.abs(nu[i] - nu[j]);
          ratio.set(i * k + j, dnu < 1e-9 ? Infinity : Math.abs(J[i][j]) / dnu);
        }
    const clusters = (th2) => {
      const parent = [...Array(k).keys()];
      const find = (a) => {
        while (parent[a] !== a) a = parent[a] = parent[parent[a]];
        return a;
      };
      for (const [i, j] of pairs) if (ratio.get(i * k + j) > th2) parent[find(i)] = find(j);
      const comp = /* @__PURE__ */ new Map();
      for (let i = 0; i < k; i++) {
        const r = find(i);
        if (!comp.has(r)) comp.set(r, []);
        comp.get(r).push(i);
      }
      return [...comp.values()];
    };
    const dim = (c) => c.reduce((p, i) => p * (ns[i] + 1), 1);
    let comps, th;
    if (mode === "first") {
      comps = groups.map((_, i) => [i]);
      th = Infinity;
    } else {
      th = -1;
      const cuts = [...new Set(ratio.values())].sort((a, b) => a - b);
      comps = clusters(th);
      let ci = 0;
      while (Math.max(...comps.map(dim)) > maxDim && ci < cuts.length) {
        th = cuts[ci++];
        comps = clusters(th);
      }
    }
    const out = { freq: [], inten: [], owner: [], info: [] };
    for (const c of comps) {
      c.sort((a, b) => a - b);
      const cset = new Set(c);
      let f = [], w = [], Dm = [];
      if (c.length === 1) {
        f = [nu[c[0]]];
        w = [ns[c[0]]];
        Dm = [[1]];
      } else {
        const options = c.map((i) => compositeSpins(ns[i]));
        const combos = options.reduce((acc, opt) => acc.flatMap((a) => opt.map((o) => [...a, o])), [[]]);
        for (const combo of combos) {
          const keep = [];
          combo.forEach((o, a) => {
            if (o[0] > 0) keep.push(a);
          });
          if (!keep.length) continue;
          const wgt = combo.reduce((p, o) => p * o[1], 1);
          const r = exact(
            keep.map((a) => combo[a][0]),
            keep.map((a) => nu[c[a]]),
            keep.map((a) => keep.map((b) => J[c[a]][c[b]]))
          );
          for (let l = 0; l < r.freq.length; l++) {
            f.push(r.freq[l]);
            w.push(r.inten[l] * wgt);
            const d = new Array(c.length).fill(0);
            keep.forEach((a, x) => {
              d[a] = r.D[l][x];
            });
            Dm.push(d);
          }
        }
        const tot = w.reduce((x, y) => x + y, 0);
        const nH = c.reduce((s, i) => s + ns[i], 0);
        if (tot > 0) w = w.map((x) => x * nH / tot);
      }
      let owner = Dm.map((d) => {
        let b = 0;
        d.forEach((v, a) => {
          if (Math.abs(v) > Math.abs(d[b])) b = a;
        });
        return c[b];
      });
      const outside = [];
      for (let h = 0; h < k; h++) if (!cset.has(h) && c.some((i) => Math.abs(J[i][h]) > 1e-9)) outside.push(h);
      for (const h of outside) {
        const pat = spinPattern(ns[h]);
        const nf = [], nw = [], no = [], nd = [];
        for (let l = 0; l < f.length; l++) {
          let Jeff = 0;
          c.forEach((i, a) => {
            Jeff += Dm[l][a] * J[i][h];
          });
          for (let q = 0; q < pat.m.length; q++) {
            nf.push(f[l] + Jeff * pat.m[q]);
            nw.push(w[l] * pat.w[q]);
            no.push(owner[l]);
            nd.push(Dm[l]);
          }
        }
        f = nf;
        w = nw;
        owner = no;
        Dm = nd;
      }
      const wmax = Math.max(...w, 1e-30);
      for (let l = 0; l < f.length; l++) if (w[l] > 1e-6 * wmax) {
        out.freq.push(f[l]);
        out.inten.push(w[l]);
        out.owner.push(owner[l]);
      }
      if (c.length > 1) out.info.push({ groups: c, states: dim(c), weak: outside.length });
    }
    if (mode !== "first" && th >= 0) out.info.push({ cutoff: th, maxDim });
    return out;
  }
  function lineshape(x, freq, inten, fwhm, widths = null) {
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
        s += W[q] * g / (Math.PI * (d * d + g * g));
      }
      y[p] = s;
    }
    return y;
  }

  // nmr/js/firstorder.js
  function merge(f, w, tol = 1e-6) {
    const idx = f.map((_, i) => i).sort((a, b) => f[a] - f[b]);
    const F = [], W = [];
    for (const i of idx) {
      const L = F.length - 1;
      if (L >= 0 && f[i] - F[L] < tol) W[L] += w[i];
      else {
        F.push(f[i]);
        W.push(w[i]);
      }
    }
    return { f: F, w: W };
  }
  function multiplet(nu0, couplings) {
    let f = [nu0], w = [1];
    for (const c of couplings) {
      if (c.off || !c.n) continue;
      if (!c.isotopes) {
        if (!c.J || !(c.I > 0)) continue;
        const pat = spinPattern(c.n, c.I);
        const nf = [], nw = [];
        f.forEach((x, i) => pat.m.forEach((m, k) => {
          nf.push(x + m * c.J);
          nw.push(w[i] * pat.w[k]);
        }));
        ({ f, w } = merge(nf, nw));
        continue;
      }
      for (let pos = 0; pos < c.n; pos++) {
        const pin = 1 - c.isotopes.reduce((s, x) => s + x.p, 0);
        const nf = [], nw = [];
        f.forEach((x, i) => {
          if (pin > 1e-12) {
            nf.push(x);
            nw.push(w[i] * pin);
          }
          for (const iso of c.isotopes) {
            if (iso.p <= 0) continue;
            const pat = spinPattern(1, iso.I);
            pat.m.forEach((m, k) => {
              nf.push(x + m * iso.J);
              nw.push(w[i] * iso.p * pat.w[k]);
            });
          }
        });
        ({ f, w } = merge(nf, nw));
      }
    }
    return { f, w };
  }
  var NAMES = ["", "singlet", "doublet", "triplet", "quartet", "quintet", "sextet", "septet", "octet", "nonet", "decet", "undecet", "dodecet"];
  var ABBR = ["", "s", "d", "t", "q", "quint", "sext", "sept", "oct", "non"];
  var fmtSpin = (I) => Math.round(2 * I) % 2 ? `${Math.round(2 * I)}/2` : String(Math.round(I));
  function multipletName(couplings, tol = 0.05) {
    const groups = [];
    for (const c of couplings) {
      if (c.off || !c.n || !c.J || !(c.I > 0) || c.isotopes) continue;
      const g = groups.find((x) => Math.abs(x.J - Math.abs(c.J)) <= tol && x.I === c.I);
      if (g) g.n += c.n;
      else groups.push({ J: Math.abs(c.J), I: c.I, n: c.n });
    }
    groups.sort((a, b) => b.J - a.J);
    if (!groups.length) return { name: "singlet", short: "s" };
    const word = (g) => {
      const lines = Math.round(2 * g.n * g.I) + 1;
      return (NAMES[lines] || `${lines}-line multiplet`) + (g.I !== 0.5 ? ` (I = ${fmtSpin(g.I)})` : "");
    };
    const plural = (s) => s.replace(/^(\S+)/, "$1s");
    const name = word(groups[0]) + groups.slice(1).map((g) => " of " + plural(word(g))).join("");
    const short = groups.length > 4 ? "m" : groups.map((g) => g.I === 0.5 ? ABBR[g.n + 1] || "m" : `[${Math.round(2 * g.n * g.I) + 1}]`).join("");
    return { name, short };
  }
  function csolve(A, b) {
    const n = b.length;
    const M = A.map((row2, i) => [...row2.map((z) => [...z]), [...b[i]]]);
    const div = (a, c) => {
      const d = c[0] * c[0] + c[1] * c[1];
      return [(a[0] * c[0] + a[1] * c[1]) / d, (a[1] * c[0] - a[0] * c[1]) / d];
    };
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
        for (let k = c; k <= n; k++) {
          const t = mul(f, M[c][k]);
          M[r][k] = [M[r][k][0] - t[0], M[r][k][1] - t[1]];
        }
      }
    }
    return M.map((row2) => row2[n]);
  }
  function exchangeSpectrum(xs, nu0, I, J, k, lw) {
    const ms = spinPattern(1, I).m;
    const n = ms.length;
    const p = 1 / n;
    return xs.map((nu) => {
      const A = ms.map((mj, j) => ms.map((ml, l) => {
        if (j === l) return [Math.PI * lw + k * (n - 1), 2 * Math.PI * (nu - (nu0 + mj * J))];
        return [-k, 0];
      }));
      const x = csolve(A, ms.map(() => [p, 0]));
      return 2 * x.reduce((s, z) => s + z[0], 0);
    });
  }

  // nmr/data/solvents.js
  var SOLVENTS = {
    "CDCl3": { label: "CDCl\u2083", residual: [{ name: "CHCl\u2083", delta: 7.26, nD: 0, JHD: 0 }], water: 1.56, c13: [{ delta: 77.16, nD: 1, JCD: 32 }] },
    "DMSO-d6": { label: "DMSO-d\u2086", residual: [{ name: "DMSO-d\u2085", delta: 2.5, nD: 2, JHD: 1.9 }], water: 3.33, c13: [{ delta: 39.52, nD: 3, JCD: 21 }] },
    "CD3OD": { label: "CD\u2083OD", residual: [{ name: "CD\u2082HOD", delta: 3.31, nD: 2, JHD: 1.7 }], water: 4.87, c13: [{ delta: 49, nD: 3, JCD: 21.4 }] },
    "D2O": { label: "D\u2082O", residual: [{ name: "HOD", delta: 4.79, nD: 0, JHD: 0 }], water: null, c13: [] },
    "acetone-d6": { label: "acetone-d\u2086", residual: [{ name: "acetone-d\u2085", delta: 2.05, nD: 2, JHD: 2.2 }], water: 2.84, c13: [{ delta: 29.84, nD: 3, JCD: 19.4 }, { delta: 206.26, nD: 0, JCD: 0 }] },
    "C6D6": { label: "C\u2086D\u2086", residual: [{ name: "C\u2086D\u2085H", delta: 7.16, nD: 0, JHD: 0 }], water: 0.4, c13: [{ delta: 128.06, nD: 1, JCD: 24.3 }] },
    "CD3CN": { label: "CD\u2083CN", residual: [{ name: "CD\u2082HCN", delta: 1.94, nD: 2, JHD: 2.5 }], water: 2.13, c13: [{ delta: 1.32, nD: 3, JCD: 21 }, { delta: 118.26, nD: 0, JCD: 0 }] },
    "CD2Cl2": { label: "CD\u2082Cl\u2082", residual: [{ name: "CHDCl\u2082", delta: 5.32, nD: 1, JHD: 1 }], water: 1.52, c13: [{ delta: 53.84, nD: 2, JCD: 27.2 }] },
    "THF-d8": { label: "THF-d\u2088", residual: [{ name: "THF-d\u2087", delta: 3.58, nD: 1, JHD: 2 }, { name: "THF-d\u2087", delta: 1.72, nD: 1, JHD: 2 }], water: 2.46, c13: [{ delta: 67.21, nD: 2, JCD: 22.2 }, { delta: 25.31, nD: 2, JCD: 20.5 }] },
    "toluene-d8": { label: "toluene-d\u2088", residual: [{ name: "toluene-d\u2087", delta: 2.08, nD: 2, JHD: 2.3 }, { name: "toluene-d\u2087", delta: 7.09, nD: 0, JHD: 0 }, { name: "toluene-d\u2087", delta: 7.01, nD: 0, JHD: 0 }, { name: "toluene-d\u2087", delta: 6.97, nD: 0, JHD: 0 }], water: 0.43, c13: [{ delta: 20.43, nD: 3, JCD: 19.4 }, { delta: 137.48, nD: 0, JCD: 0 }, { delta: 128.87, nD: 1, JCD: 24 }, { delta: 127.96, nD: 1, JCD: 24 }, { delta: 125.13, nD: 1, JCD: 24 }] },
    "C6D5Cl": { label: "C\u2086D\u2085Cl", residual: [{ name: "C\u2086D\u2084HCl", delta: 7.14, nD: 0, JHD: 0 }, { name: "C\u2086D\u2084HCl", delta: 6.99, nD: 0, JHD: 0 }, { name: "C\u2086D\u2084HCl", delta: 6.96, nD: 0, JHD: 0 }], water: 1.03, c13: [{ delta: 134.19, nD: 0, JCD: 0 }, { delta: 129.26, nD: 1, JCD: 25 }, { delta: 128.25, nD: 1, JCD: 25 }, { delta: 125.96, nD: 1, JCD: 25 }] },
    "TFE-d3": { label: "TFE-d\u2083", residual: [{ name: "TFE-d\u2082", delta: 5.02, nD: 0, JHD: 0 }, { name: "TFE-d\u2082", delta: 3.88, nD: 1, JHD: 1.4 }], water: 3.66, HF: 8.5, c13: [{ delta: 61.5, nD: 2, JCD: 22, JCF: 35.5 }, { delta: 126.28, nD: 0, JCD: 0, JCF: 277 }] }
  };
  var S = ["THF-d8", "CD2Cl2", "CDCl3", "toluene-d8", "C6D6", "C6D5Cl", "acetone-d6", "DMSO-d6", "CD3CN", "TFE-d3", "CD3OD", "D2O"];
  var row = (...v) => Object.fromEntries(S.map((s, i) => [s, v[i]]));
  var IMPURITIES = [
    { id: "acetic", name: "AcOH", full: "acetic acid", mw: 60.05, c13: [
      { n: 1, at: row(171.69, 175.85, 175.99, 175.3, 175.82, 175.67, 172.31, 171.93, 173.21, 177.96, 175.11, 177.21) },
      { n: 1, at: row(20.13, 20.91, 20.81, 20.27, 20.37, 20.4, 20.51, 20.95, 20.73, 20.91, 20.56, 21.03) }
    ], groups: [
      { n: 3, at: row(1.89, 2.06, 2.1, 1.57, 1.52, 1.76, 1.96, 1.91, 1.96, 2.06, 1.99, 2.08) }
    ] },
    { id: "acetone", name: "acetone", full: "acetone", mw: 58.08, c13: [
      { n: 1, at: row(204.19, 206.78, 207.07, 204, 204.43, 204.83, 205.87, 206.31, 207.43, 214.98, 209.67, 215.94) },
      { n: 2, at: row(30.17, 31, 30.92, 30.03, 30.14, 30.12, 30.6, 30.56, 30.91, 32.35, 30.67, 30.89) }
    ], groups: [
      { n: 6, at: row(2.05, 2.12, 2.17, 1.57, 1.55, 1.77, 2.09, 2.09, 2.08, 2.19, 2.15, 2.22) }
    ] },
    { id: "acetonitrile", name: "MeCN", full: "acetonitrile", mw: 41.05, c13: [
      { n: 1, at: row(116.79, 116.92, 116.43, 115.76, 116.02, 115.93, 117.6, 117.91, 118.26, 118.95, 118.06, 119.68) },
      { n: 1, at: row(0.45, 2.03, 1.89, 0.03, 0.2, 0.63, 1.12, 1.03, 1.79, 1, 0.85, 1.47) }
    ], groups: [
      { n: 3, at: row(1.95, 1.97, 2.1, 0.69, 0.58, 1.21, 2.05, 2.07, 1.96, 1.95, 2.03, 2.06) }
    ] },
    { id: "allylOAc", name: "allyl acetate", full: "allyl acetate", mw: 100.12, c13: [
      { n: 1, at: row(170.14, 170.83, 170.81, 169.44, 169.67, 169.59, 170.61, 169.97, 171.32, 175.98, 172.41, 174.78) },
      { n: 1, at: row(133.9, 132.94, 132.33, 132.98, 132.9, 132.69, 133.76, 132.71, 133.83, 133.33, 133.71, 132.48) },
      { n: 1, at: row(117.58, 118, 118.34, 117.49, 117.64, 117.63, 117.81, 117.64, 118.06, 119.39, 118.22, 119.03) },
      { n: 1, at: row(65.31, 65.36, 65.28, 64.87, 64.92, 64.86, 65.28, 64.32, 65.55, 67.61, 66.14, 66.52) },
      { n: 1, at: row(20.45, 21.06, 21.02, 20.21, 20.37, 20.4, 20.68, 20.54, 21.02, 21.1, 20.71, 21) }
    ], J: [[0, 1, 17.2], [0, 2, 10.4], [0, 3, 5.7], [1, 2, 1.5], [1, 3, 1.5], [2, 3, 1.3]], groups: [
      { n: 1, at: row(5.9, 5.92, 5.93, 5.67, 5.68, 5.77, 5.92, 5.91, 5.93, 5.93, 5.94, 5.99) },
      { n: 1, at: row(5.27, 5.31, 5.32, 5.05, 5.06, 5.15, 5.29, 5.29, 5.29, 5.32, 5.3, 5.37) },
      { n: 1, at: row(5.15, 5.22, 5.24, 4.94, 4.94, 5.04, 5.18, 5.2, 5.21, 5.25, 5.21, 5.3) },
      { n: 2, at: row(4.5, 4.55, 4.57, 4.34, 4.38, 4.44, 4.53, 4.52, 4.53, 4.58, 4.56, 4.62) },
      { n: 3, at: row(1.98, 2.05, 2.09, 1.63, 1.63, 1.8, 2.02, 2.03, 2.02, 2.07, 2.05, 2.13) }
    ] },
    { id: "benzaldehyde", name: "PhCHO", full: "benzaldehyde", mw: 106.12, c13: [
      { n: 1, at: row(191.95, 192.61, 192.67, 191.09, 191.43, 191.24, 192.95, 193.08, 193.64, 197.63, 194.11, 191.67) },
      { n: 1, at: row(137.78, 136.98, 136.58, 137.12, 137.05, 136.78, 137.66, 136.2, 137.62, 137.84, 137.96, 136.11) },
      { n: 2, at: row(129.98, 129.98, 129.91, 129.61, 129.65, 129.49, 130.23, 129.45, 130.42, 131.78, 130.64, 130.09) },
      { n: 2, at: row(129.56, 129.42, 129.16, 128.68, 128.95, 128.87, 129.9, 129.1, 130.07, 130.82, 130.12, 129.48) },
      { n: 1, at: row(134.67, 134.79, 134.64, 133.88, 133.95, 134.02, 135.14, 134.52, 135.4, 137.17, 135.6, 134.7) }
    ], J: [[1, 2, 7.7], [2, 3, 7.5], [1, 3, 1.3]], groups: [
      { n: 1, at: row(9.98, 10.01, 10.03, 9.57, 9.64, 9.77, 10.05, 10.02, 10.01, 9.88, 10, 9.96) },
      { n: 2, at: row(7.87, 7.88, 7.895, 7.46, 7.51, 7.6, 7.93, 7.92, 7.9, 7.91, 7.915, 7.98), range: row([7.86, 7.88], [7.87, 7.89], [7.88, 7.91], [7.45, 7.47], [7.49, 7.53], [7.59, 7.61], [7.92, 7.94], [7.91, 7.93], [7.89, 7.91], [7.9, 7.92], [7.9, 7.93], [7.97, 7.99]) },
      { n: 2, at: row(7.53, 7.55, 7.54, 6.97, 6.96, 7.17, 7.61, 7.64, 7.59, 7.575, 7.58, 7.615), range: row([7.51, 7.55], [7.53, 7.57], [7.51, 7.57], [6.95, 6.99], [6.93, 6.99], [7.15, 7.19], [7.59, 7.63], [7.61, 7.67], [7.57, 7.61], [7.56, 7.59], [7.56, 7.6], [7.57, 7.66]) },
      { n: 1, at: row(7.62, 7.65, 7.63, 7.05, 7.04, 7.26, 7.71, 7.72, 7.69, 7.7, 7.68, 7.78), range: row([7.6, 7.64], [7.63, 7.67], [7.61, 7.65], [7.03, 7.07], [7.01, 7.07], [7.24, 7.28], [7.69, 7.73], [7.69, 7.75], [7.67, 7.71], [7.68, 7.72], [7.66, 7.7], [7.76, 7.8]) }
    ] },
    { id: "benzene", name: "benzene", full: "benzene", mw: 78.11, c13: [
      { n: 6, at: row(128.84, 128.68, 128.37, 128.57, 128.62, 128.38, 129.15, 128.3, 129.32, 129.84, 129.34, null) }
    ], groups: [
      { n: 6, at: row(7.31, 7.35, 7.36, 7.12, 7.15, 7.2, 7.36, 7.37, 7.37, 7.36, 7.33, null) }
    ] },
    { id: "tBuOH", name: "tBuOH", full: "tert-butyl alcohol", mw: 74.12, c13: [
      { n: 1, at: row(67.5, 69.11, 69.15, 68.12, 68.19, 68.19, 68.13, 66.88, 68.74, 72.35, 69.4, 70.36) },
      { n: 3, at: row(30.57, 31.46, 31.25, 30.49, 30.47, 31.13, 30.72, 30.38, 30.68, 31.07, 30.91, 30.29) }
    ], groups: [
      { n: 9, at: row(1.15, 1.24, 1.28, 1.03, 1.05, 1.12, 1.18, 1.11, 1.16, 1.28, 1.4, 1.24) },
      { n: 1, at: row(3.16, null, null, 0.58, 0.63, 1.3, null, 4.19, 2.18, 2.2, null, null), width: 6, exchangeable: true }
    ] },
    { id: "bha", name: "BHA", full: "BHA (2,6-di-tert-butyl-4-methoxyphenol)", mw: 236.35, c13: [
      { n: 1, at: row(154.07, 153.05, 152.57, 153.5, 153.62, 153.19, 153.97, 152.53, 154.02, 153.74, 154.34, null) },
      { n: 2, at: row(148.62, 148.06, 147.85, 148.06, 148.13, 147.87, 148.48, 147.44, 148.39, 150.52, 149.04, null) },
      { n: 2, at: row(110.94, 110.93, 110.69, 110.99, 111.15, 110.84, 111, 109.8, 111.35, 112.9, 111.3, null) },
      { n: 1, at: row(140.07, 137.77, 137.36, 137.34, 137.5, 137.29, 140.32, 141.16, 140.2, 140.23, 141.36, null) },
      { n: 1, at: row(55.39, 55.88, 55.7, 55.04, 55.27, 55.08, 55.51, 54.89, 55.94, 57.55, 55.96, null) },
      { n: 6, at: row(30.65, 30.37, 30.32, 30.3, 30.35, 30.21, 30.64, 30.3, 30.55, 30.8, 30.82, null) },
      { n: 2, at: row(35.51, 34.91, 34.72, 34.69, 34.72, 34.56, 35.45, 34.76, 35.48, 36.07, 35.83, null) }
    ], groups: [
      { n: 2, at: row(6.68, 6.73, 6.76, 6.83, 6.93, 6.83, 6.72, 6.62, 6.73, 6.87, 6.71, null) },
      { n: 1, at: row(5.64, 4.76, 4.76, 4.45, 4.53, 4.62, 5.65, 6.52, 4.98, null, 4.85, null), width: 6, exchangeable: true },
      { n: 3, at: row(3.68, 3.73, 3.77, 3.48, 3.48, 3.61, 3.72, 3.66, 3.72, 3.79, 3.72, null) },
      { n: 18, at: row(1.4, 1.42, 1.44, 1.34, 1.41, 1.37, 1.41, 1.36, 1.4, 1.44, 1.41, null) }
    ] },
    { id: "bht", name: "BHT", full: "BHT (2,6-di-tert-butyl-4-methylphenol)", mw: 220.35, c13: [
      { n: 1, at: row(152.48, 151.92, 151.55, 152.06, 152.05, 151.69, 152.51, 151.47, 152.42, 153.46, 152.85, null) },
      { n: 2, at: row(137.93, 136.32, 135.87, 136.12, 136.08, 135.92, 138.19, 139.12, 138.13, 138.59, 139.09, null) },
      { n: 2, at: row(125.71, 125.84, 125.55, 125.79, 125.83, 125.58, 126.03, 124.85, 126.38, 127.11, 126.11, null) },
      { n: 1, at: row(128.64, 128.73, 128.27, 128.44, 128.52, 128.26, 129.05, 127.97, 129.61, 130.62, 129.49, null) },
      { n: 1, at: row(21.21, 21.27, 21.2, 21.42, 21.4, 21.1, 21.31, 20.97, 21.23, 21.34, 21.38, null) },
      { n: 6, at: row(31.55, 30.54, 30.33, 31.39, 31.34, 30.19, 31.61, 31.25, 31.5, 31.01, 31.15, null) },
      { n: 2, at: row(34.91, 34.56, 34.25, 34.39, 34.35, 34.11, 35, 34.33, 35.05, 35.69, 35.36, null) }
    ], groups: [
      { n: 2, at: row(6.92, 6.97, 6.98, 6.99, 7.05, 6.97, 6.96, 6.87, 6.97, 7.06, 6.92, null) },
      { n: 1, at: row(5.81, 5, 5.01, 4.72, 4.79, 5.5, null, 6.65, 5.2, null, null, null), width: 6, exchangeable: true },
      { n: 3, at: row(2.21, 2.25, 2.27, 2.23, 2.24, 2.2, 2.22, 2.18, 2.22, 2.24, 2.21, null) },
      { n: 18, at: row(1.4, 1.42, 1.43, 1.36, 1.38, 1.37, 1.41, 1.36, 1.39, 1.43, 1.4, null) }
    ] },
    { id: "co2", name: "CO\u2082", full: "carbon dioxide", mw: 44.01, c13: [
      { n: 1, at: row(125.69, 125.26, 124.99, 124.86, 124.76, 126.08, 125.81, 124.21, 125.89, 126.92, 126.31, null) }
    ], groups: [] },
    { id: "cs2", name: "CS\u2082", full: "carbon disulfide", mw: 76.14, c13: [
      { n: 1, at: row(193.37, 192.95, 192.83, 192.71, 192.69, 192.49, 193.58, 192.63, 193.6, 196.26, 193.82, 197.25) }
    ], groups: [] },
    { id: "ccl4", name: "CCl\u2084", full: "carbon tetrachloride", mw: 153.82, c13: [
      { n: 1, at: row(96.89, 96.52, 96.34, 96.57, 96.44, 96.38, 96.65, 95.44, 96.68, 97.74, 97.21, 96.73) }
    ], groups: [] },
    { id: "chloroform", name: "CHCl\u2083", full: "chloroform", mw: 119.38, c13: [
      { n: 1, at: row(79.24, 77.99, 77.36, 77.89, 77.79, 77.67, 79.19, 79.16, 79.17, 78.83, 79.44, null) }
    ], groups: [
      { n: 1, at: row(7.89, 7.32, 7.26, 6.1, 6.15, 6.74, 8.02, 8.32, 7.58, 7.33, 7.9, null) }
    ] },
    { id: "crown", name: "18-crown-6", full: "18-crown-6", mw: 264.32, c13: [
      { n: 12, at: row(71.34, 70.47, 70.55, 70.86, 70.59, 70.55, 71.25, 69.85, 71.22, 70.8, 71.47, 70.14) }
    ], groups: [
      { n: 24, at: row(3.57, 3.59, 3.67, 3.36, 3.39, 3.41, 3.59, 3.51, 3.51, 3.64, 3.64, 3.8) }
    ] },
    { id: "cyclohexane", name: "cyclohexane", full: "cyclohexane", mw: 84.16, c13: [
      { n: 6, at: row(27.58, 27.38, 26.94, 27.31, 27.23, 26.99, 27.51, 26.33, 27.63, 28.34, 27.96, null) }
    ], groups: [
      { n: 12, at: row(1.44, 1.44, 1.43, 1.4, 1.4, 1.37, 1.43, 1.4, 1.44, 1.47, 1.45, null) }
    ] },
    { id: "cyclohexanone", name: "cyclohexanone", full: "cyclohexanone", mw: 98.14, c13: [
      { n: 1, at: row(208.79, 211.82, 212.57, 208.6, 209.1, 209.3, 210.36, 210.63, 211.99, 221.3, 214.69, 221.22) },
      { n: 2, at: row(42.17, 42.31, 41.97, 41.78, 41.83, 41.79, 42.24, 41.32, 42.44, 43.16, 42.61, 42.02) },
      { n: 2, at: row(27.69, 27.47, 27, 27.05, 27, 27.02, 27.68, 26.46, 27.8, 28.56, 28.16, 27.5) },
      { n: 1, at: row(25.76, 25.42, 24.97, 25.15, 25.03, 25.07, 25.59, 24.32, 25.62, 26, 25.86, 24.77) }
    ], J: [[0, 1, 6.7], [1, 2, 6.2]], groups: [
      { n: 4, at: row(2.24, 2.29, 2.33, 1.95, 1.98, 2.08, 2.27, 2.25, 2.27, 2.38, 2.34, 2.4) },
      { n: 4, at: row(1.795, 1.84, 1.85, 1.36, 1.325, 1.505, 1.81, 1.76, 1.815, 1.895, 1.86, 1.875), range: row([1.77, 1.82], [1.81, 1.87], [1.84, 1.86], [1.33, 1.39], [1.28, 1.37], [1.48, 1.53], [1.79, 1.83], [1.74, 1.78], [1.79, 1.84], [1.87, 1.92], [1.85, 1.87], [1.85, 1.9]) },
      { n: 2, at: row(1.695, 1.705, 1.72, 1.18, 1.12, 1.35, 1.72, 1.65, 1.695, 1.765, 1.75, 1.725), range: row([1.68, 1.71], [1.69, 1.72], [1.71, 1.73], [1.16, 1.2], [1.08, 1.16], [1.33, 1.37], [1.7, 1.74], [1.64, 1.66], [1.67, 1.72], [1.75, 1.78], [1.74, 1.76], [1.7, 1.75]) }
    ] },
    { id: "diallylcarb", name: "diallyl carbonate", full: "diallyl carbonate", mw: 142.15, c13: [
      { n: 1, at: row(155.36, 155.15, 154.88, 155.15, 155.24, 154.87, 155.48, 154.16, 155.66, 157.39, 156.28, 157.78) },
      { n: 2, at: row(133.08, 132.24, 131.58, 132.3, 132.18, 131.93, 133.16, 132.18, 133.2, 132.72, 133.25, 132.76) },
      { n: 2, at: row(117.7, 118.75, 118.96, 118.04, 118.22, 118.22, 118.53, 118.32, 118.86, 120.15, 118.74, 118.75) },
      { n: 2, at: row(68.58, 68.76, 68.55, 68.2, 68.28, 68.19, 68.78, 67.86, 69.09, 70.69, 69.35, 68.81) }
    ], J: [[0, 1, 17.2], [0, 2, 10.4], [0, 3, 5.7], [1, 2, 1.5], [1, 3, 1.5], [2, 3, 1.3]], groups: [
      { n: 2, at: row(5.92, 5.95, 5.94, 5.63, 5.65, 5.75, 5.96, 5.93, 5.96, 5.92, 5.94, 5.99) },
      { n: 2, at: row(5.31, 5.35, 5.37, 5.09, 5.09, 5.17, 5.35, 5.33, 5.34, 5.35, 5.34, 5.4) },
      { n: 2, at: row(5.19, 5.26, 5.27, 4.92, 4.92, 5.03, 5.23, 5.25, 5.25, 5.28, 5.25, 5.32) },
      { n: 4, at: row(4.58, 4.61, 4.64, 4.34, 4.38, 4.46, 4.62, 4.61, 4.61, 4.62, 4.61, 4.69) }
    ] },
    { id: "dce", name: "DCE", full: "1,2-dichloroethane", mw: 98.96, c13: [
      { n: 2, at: row(44.64, 44.35, 43.5, 43.4, 43.59, 43.6, 45.25, 45.02, 45.54, 45.28, 45.11, null) }
    ], groups: [
      { n: 4, at: row(3.77, 3.76, 3.73, 2.91, 2.9, 3.26, 3.87, 3.9, 3.81, 3.71, 3.78, null) }
    ] },
    { id: "dcm", name: "CH\u2082Cl\u2082", full: "dichloromethane", mw: 84.93, c13: [
      { n: 1, at: row(54.67, 54.24, 53.52, 53.47, 53.46, 53.54, 54.95, 54.84, 55.32, 54.46, 54.78, null) }
    ], groups: [
      { n: 2, at: row(5.51, 5.33, 5.3, 4.32, 4.27, 4.77, 5.63, 5.76, 5.44, 5.24, 5.49, null) }
    ] },
    { id: "ether", name: "Et\u2082O", full: "diethyl ether", mw: 74.12, c13: [
      { n: 2, at: row(15.49, 15.44, 15.2, 15.47, 15.46, 15.35, 15.78, 15.12, 15.63, 15.33, 15.46, 14.77) },
      { n: 2, at: row(66.14, 66.11, 65.91, 65.94, 65.94, 65.79, 66.12, 62.05, 66.32, 67.55, 66.88, 66.42) }
    ], J: [[0, 1, 7]], groups: [
      { n: 6, at: row(1.12, 1.15, 1.21, 1.1, 1.11, 1.1, 1.11, 1.09, 1.12, 1.2, 1.18, 1.17) },
      { n: 4, at: row(3.38, 3.43, 3.48, 3.25, 3.26, 3.31, 3.41, 3.38, 3.42, 3.58, 3.49, 3.56) }
    ] },
    { id: "diglyme", name: "diglyme", full: "diglyme", mw: 134.17, c13: [
      { n: 2, at: row(58.72, 58.95, 59.01, 58.62, 58.66, 58.42, 58.77, 57.98, 58.9, 59.4, 59.06, 58.67) },
      { n: 2, at: row(71.17, 70.7, 70.51, 70.92, 70.87, 70.56, 71.03, 69.54, 70.99, 73.05, 71.33, 70.05) },
      { n: 2, at: row(72.72, 72.25, 71.9, 72.39, 72.35, 72.07, 72.63, 71.25, 72.63, 71.33, 72.92, 71.63) }
    ], J: [[0, 1, 4.8]], groups: [
      { n: 4, at: row(3.43, 3.57, 3.65, 3.43, 3.46, 3.49, 3.56, 3.51, 3.53, 3.67, 3.61, 3.67) },
      { n: 4, at: row(3.53, 3.5, 3.57, 3.31, 3.34, 3.37, 3.47, 3.38, 3.45, 3.62, 3.58, 3.61) },
      { n: 6, at: row(3.28, 3.33, 3.39, 3.12, 3.11, 3.16, 3.28, 3.24, 3.29, 3.41, 3.35, 3.37) }
    ] },
    { id: "dme", name: "DME", full: "1,2-dimethoxyethane", mw: 90.12, c13: [
      { n: 2, at: row(58.72, 59.02, 59.08, 58.63, 58.68, 58.31, 58.45, 58.03, 58.89, 59.52, 59.06, 58.67) },
      { n: 2, at: row(72.58, 72.24, 71.84, 72.25, 72.21, 71.81, 72.47, 71.17, 72.47, 72.87, 72.72, 71.49) }
    ], groups: [
      { n: 6, at: row(3.28, 3.34, 3.4, 3.12, 3.12, 3.17, 3.28, 3.24, 3.28, 3.4, 3.35, 3.37) },
      { n: 4, at: row(3.43, 3.49, 3.55, 3.31, 3.33, 3.37, 3.46, 3.43, 3.45, 3.61, 3.52, 3.6) }
    ] },
    { id: "dmac", name: "DMAc", full: "N,N-dimethylacetamide", mw: 87.12, c13: [
      { n: 1, at: row(21.15, 21.64, 21.53, 21.05, 21.16, 21.03, 21.51, 21.29, 21.76, 21.4, 21.32, 21.09) },
      { n: 1, at: row(169.77, 171.05, 171.07, 169.65, 169.95, 169.79, 170.61, 169.54, 171.31, 175.74, 173.32, 174.57) },
      { n: 1, at: row(34.6, 35.23, 35.28, 34.58, 34.67, 34.59, 34.89, 34.42, 35.17, 36.28, 35.5, 35.03) },
      { n: 1, at: row(37.56, 38.22, 38.13, 36.98, 37.03, 37.13, 37.92, 37.38, 38.26, 39.06, 38.43, 38.76) }
    ], groups: [
      { n: 3, at: row(1.94, 2.02, 2.09, 1.59, 1.6, 1.74, 1.97, 1.96, 1.97, 2.09, 2.07, 2.08) },
      { n: 3, at: row(2.95, 2.97, 3.02, 2.56, 2.57, 2.65, 3, 2.94, 2.96, 3.05, 3.31, 3.06) },
      { n: 3, at: row(2.82, 2.87, 2.94, 2.11, 2.05, 2.42, 2.83, 2.78, 2.83, 2.94, 2.92, 2.9) }
    ] },
    { id: "dmc", name: "DMC", full: "dimethyl carbonate", mw: 90.08, c13: [
      { n: 1, at: row(156.91, 156.73, 156.45, 156.61, 156.71, 156.36, 157.04, 155.76, 157.26, 159.04, 157.91, 163.96) },
      { n: 2, at: row(54.58, 55.09, 54.89, 54.13, 54.3, 54.23, 54.95, 54.63, 55.39, 56.17, 55.25, 55.81) }
    ], groups: [
      { n: 6, at: row(3.69, 3.75, 3.79, 3.31, 3.3, 3.48, 3.72, 3.69, 3.72, 3.77, 3.74, 3.69) }
    ] },
    { id: "dmm", name: "dimethyl malonate", full: "dimethyl malonate", mw: 132.11, c13: [
      { n: 2, at: row(167.14, 167.32, 167.18, 166.49, 166.66, 166.51, 167.58, 166.91, 168.07, 170.88, 168.7, 170.12) },
      { n: 2, at: row(52.07, 52.75, 52.57, 51.76, 51.86, 51.89, 52.47, 52.08, 52.95, 54, 52.83, 53.65) },
      { n: 1, at: row(41.15, 41.48, 41.11, 40.88, 41.04, 40.93, 41.43, 40.72, 41.77, 42.13, 41.6, 42.13) }
    ], groups: [
      { n: 6, at: row(3.65, 3.72, 3.75, 3.24, 3.23, 3.41, 3.68, 3.65, 3.68, 3.76, 3.72, 3.78) },
      { n: 2, at: row(3.35, 3.37, 3.4, 2.92, 2.97, 3.15, 3.42, 3.53, 3.38, 3.41, 3.44, 3.6) }
    ] },
    { id: "dmf", name: "DMF", full: "N,N-dimethylformamide", mw: 73.09, c13: [
      { n: 1, at: row(161.96, 162.57, 162.62, 161.93, 162.13, 162.01, 162.79, 162.29, 163.31, 166.01, 164.73, 165.53) },
      { n: 1, at: row(35.65, 36.56, 36.5, 35.22, 35.25, 35.45, 36.15, 35.73, 36.57, 37.76, 36.89, 37.54) },
      { n: 1, at: row(30.7, 31.39, 31.45, 30.64, 30.72, 30.71, 31.03, 30.73, 31.32, 30.96, 31.61, 32.03) }
    ], groups: [
      { n: 1, at: row(7.91, 7.96, 8.02, 7.57, 7.63, 7.73, 7.96, 7.95, 7.92, 7.86, 7.97, 7.92) },
      { n: 3, at: row(2.88, 2.91, 2.96, 2.37, 2.36, 2.51, 2.94, 2.89, 2.89, 2.98, 2.99, 3.01) },
      { n: 3, at: row(2.76, 2.82, 2.88, 1.96, 1.86, 2.3, 2.78, 2.73, 2.77, 2.88, 2.86, 2.85) }
    ] },
    { id: "dmso", name: "DMSO", full: "dimethyl sulfoxide", mw: 78.13, c13: [
      { n: 2, at: row(41.21, 41.33, 40.76, 40.41, 40.03, 40.27, 41.23, 40.45, 41.31, 40.06, 40.45, 39.39) }
    ], groups: [
      { n: 6, at: row(2.45, 2.55, 2.62, 1.64, 1.68, 2.03, 2.52, 2.54, 2.5, 2.63, 2.65, 2.71) }
    ] },
    { id: "dioxane", name: "dioxane", full: "1,4-dioxane", mw: 88.11, c13: [
      { n: 4, at: row(67.65, 67.47, 67.14, 67.17, 67.16, 66.95, 67.6, 66.36, 67.72, 68.52, 68.11, 67.19) }
    ], groups: [
      { n: 8, at: row(3.56, 3.65, 3.71, 3.33, 3.35, 3.45, 3.59, 3.57, 3.6, 3.76, 3.66, 3.75) }
    ] },
    { id: "ethane", name: "ethane", full: "ethane", mw: 30.07, c13: [
      { n: 2, at: row(6.79, 6.91, 6.89, 6.94, 6.96, 6.91, 6.88, 6.61, 6.99, 7.01, 6.98, null) }
    ], groups: [
      { n: 6, at: row(0.85, 0.85, 0.87, 0.81, 0.8, 0.79, 0.83, 0.82, 0.85, 0.85, 0.85, 0.82) }
    ] },
    { id: "ethanol", name: "EtOH", full: "ethanol", mw: 46.07, c13: [
      { n: 1, at: row(18.9, 18.69, 18.41, 18.78, 18.72, 18.55, 18.89, 18.51, 18.8, 18.11, 18.4, 17.47) },
      { n: 1, at: row(57.6, 58.57, 58.28, 57.81, 57.86, 57.63, 57.72, 56.07, 57.96, 59.68, 58.26, 58.05) }
    ], J: [[0, 1, 7]], groups: [
      { n: 3, at: row(1.1, 1.19, 1.25, 0.97, 0.96, 1.06, 1.12, 1.06, 1.12, 1.22, 1.19, 1.17) },
      { n: 2, at: row(3.51, 3.66, 3.72, 3.36, 3.34, 3.51, 3.57, 3.44, 3.54, 3.71, 3.6, 3.65) },
      { n: 1, at: row(3.3, 1.33, 1.32, 0.83, 0.5, 1.39, 3.39, 4.63, 2.47, null, null, null), width: 6, exchangeable: true }
    ] },
    { id: "etoac", name: "EtOAc", full: "ethyl acetate", mw: 88.11, c13: [
      { n: 1, at: row(20.45, 21.15, 21.04, 20.46, 20.56, 20.5, 20.83, 20.68, 21.16, 21.18, 20.88, 21.15) },
      { n: 1, at: row(170.32, 171.24, 171.36, 170.02, 170.44, 170.2, 170.96, 170.31, 171.68, 175.55, 172.89, 175.26) },
      { n: 1, at: row(60.3, 60.63, 60.49, 60.08, 60.21, 60.06, 60.56, 59.74, 60.98, 62.7, 61.5, 62.32) },
      { n: 1, at: row(14.37, 14.37, 14.19, 14.23, 14.19, 14.07, 14.5, 14.4, 14.54, 14.36, 14.49, 13.92) }
    ], J: [[1, 2, 7.1]], groups: [
      { n: 3, at: row(1.94, 2, 2.05, 1.69, 1.65, 1.78, 1.97, 1.99, 1.97, 2.03, 2.01, 2.07) },
      { n: 2, at: row(4.04, 4.08, 4.12, 3.87, 3.89, 3.96, 4.05, 4.03, 4.06, 4.14, 4.09, 4.14) },
      { n: 3, at: row(1.19, 1.23, 1.26, 0.94, 0.92, 1.04, 1.2, 1.17, 1.2, 1.26, 1.24, 1.24) }
    ] },
    { id: "mek", name: "MEK", full: "ethyl methyl ketone (2-butanone)", mw: 72.11, c13: [
      { n: 1, at: row(28.92, 29.55, 29.49, 28.74, 28.56, 28.82, 29.3, 29.26, 29.6, 29.64, 29.39, 29.49) },
      { n: 1, at: row(207.05, 209.57, 209.56, 206.31, 206.55, 206.87, 208.3, 208.72, 209.88, 218.31, 212.16, 218.43) },
      { n: 1, at: row(36.59, 37.01, 36.89, 36.32, 36.36, 36.39, 36.75, 35.83, 37.09, 38.23, 37.34, 37.27) },
      { n: 1, at: row(7.87, 7.94, 7.86, 7.89, 7.91, 7.79, 8.03, 7.61, 8.14, 8.29, 8.09, 7.87) }
    ], J: [[1, 2, 7.3]], groups: [
      { n: 3, at: row(2.03, 2.09, 2.14, 1.59, 1.58, 1.78, 2.07, 2.07, 2.06, 2.16, 2.12, 2.19) },
      { n: 2, at: row(2.39, 2.43, 2.46, 1.82, 1.81, 2.06, 2.45, 2.43, 2.43, 2.49, 2.5, 3.18) },
      { n: 3, at: row(0.96, 1, 1.06, 0.84, 0.85, 0.89, 0.96, 0.91, 0.96, 1.05, 1.01, 1.26) }
    ] },
    { id: "ethylene", name: "ethylene", full: "ethylene", mw: 28.05, c13: [
      { n: 2, at: row(123.09, 123.2, 123.13, 122.92, 122.96, 122.95, 123.47, 123.52, 123.69, 124.08, 123.46, null) }
    ], groups: [
      { n: 4, at: row(5.36, 5.4, 5.4, 5.25, 5.25, 5.29, 5.38, 5.41, 5.41, 5.4, 5.39, 5.44) }
    ] },
    { id: "glycol", name: "ethylene glycol", full: "ethylene glycol", mw: 62.07, c13: [
      { n: 2, at: row(64.35, 64.08, 63.79, 64.29, 64.34, 64.03, 64.26, 62.76, 64.22, 64.87, 64.3, 63.17) }
    ], groups: [
      { n: 4, at: row(3.48, 3.66, 3.76, 3.36, 3.41, 3.58, 3.28, 3.34, 3.51, 3.72, 3.59, 3.65) }
    ] },
    { id: "furan", name: "furan", full: "furan", mw: 68.07, c13: [
      { n: 2, at: row(143.26, 142.98, 142.71, 142.65, 142.73, 142.49, 143.49, 142.82, 143.74, 144.22, 143.68, 143.57) },
      { n: 2, at: row(109.88, 109.86, 109.57, 109.63, 109.67, 109.64, 110.24, 109.62, 110.49, 111.06, 110.33, 110.23) }
    ], J: [[0, 1, 1.8]], groups: [
      { n: 2, at: row(7.48, 7.46, 7.45, 7.1, 7.13, 7.24, 7.56, 7.67, 7.52, 7.44, 7.49, 7.57) },
      { n: 2, at: row(6.37, 6.41, 6.4, 6.07, 6.08, 6.19, 6.43, 6.47, 6.44, 6.42, 6.4, 6.51) }
    ] },
    { id: "grease", name: "grease", full: "Apiezon H grease", mw: 14.03, note: "amount per CH\u2082 unit", c13: [
      { n: 1, at: row(30.45, 30.14, 29.71, 30.31, 30.22, 30.11, null, null, null, null, null, null) }
    ], groups: [
      { n: 0.5, at: row(0.88, 0.87, 0.855, 0.925, 0.94, 0.89, 0.9, 0.85, null, 0.91, 0.895, null), width: 8, range: row([0.85, 0.91], [0.84, 0.9], [0.84, 0.87], [0.89, 0.96], [0.9, 0.98], [0.86, 0.92], null, [0.82, 0.88], null, [0.88, 0.94], [0.86, 0.93], null) },
      { n: 2, at: row(1.29, 1.27, 1.25, 1.33, 1.32, 1.3, 1.29, 1.24, null, 1.33, 1.29, null), width: 8 }
    ] },
    { id: "hmb", name: "C\u2086Me\u2086", full: "hexamethylbenzene", mw: 162.27, c13: [
      { n: 6, at: row(131.88, 132.09, 132.21, 131.72, 131.79, 131.54, 132.22, 131.1, 132.61, 134.04, 132.53, null) },
      { n: 6, at: row(16.71, 16.93, 16.98, 16.84, 16.95, 16.68, 16.86, 16.6, 16.94, 17.04, 16.9, null) }
    ], groups: [
      { n: 18, at: row(2.18, 2.2, 2.24, 2.1, 2.13, 2.1, 2.17, 2.14, 2.19, 2.24, 2.19, null) }
    ] },
    { id: "hmdso", name: "HMDSO", full: "hexamethyldisiloxane", mw: 162.38, c13: [
      { n: 6, at: row(1.83, 1.96, 1.97, 1.99, 2.05, 1.92, 2.01, 1.96, 2.07, 2.09, 1.99, 2.31) }
    ], groups: [
      { n: 18, at: row(0.07, 0.07, 0.07, 0.1, 0.12, 0.1, 0.07, 0.06, 0.07, 0.08, 0.07, 0.28) }
    ] },
    { id: "hexane", name: "hexane", full: "n-hexane", mw: 86.18, c13: [
      { n: 2, at: row(14.22, 14.28, 14.14, 14.34, 14.32, 14.18, 14.34, 13.88, 14.43, 14.63, 14.45, null) },
      { n: 2, at: row(23.33, 23.07, 22.7, 23.12, 23.04, 22.86, 23.28, 22.05, 23.4, 24.06, 23.68, null) },
      { n: 2, at: row(32.34, 32.01, 31.64, 32.06, 31.96, 31.77, 32.3, 30.95, 32.36, 33.17, 32.73, null) }
    ], J: [[0, 1, 7]], groups: [
      { n: 6, at: row(0.89, 0.89, 0.88, 0.88, 0.89, 0.85, 0.88, 0.86, 0.89, 0.91, 0.9, null) },
      { n: 8, at: row(1.29, 1.27, 1.26, 1.22, 1.24, 1.19, 1.28, 1.25, 1.28, 1.31, 1.29, null), width: 2 }
    ] },
    { id: "hmpa", name: "HMPA", full: "hexamethylphosphoramide", mw: 179.2, c13: [
      { n: 6, at: row(36.89, 36.99, 36.87, 36.8, 36.88, 36.64, 37.04, 36.42, 37.1, 37.21, 37, 36.46), P: 3 }
    ], groups: [
      { n: 18, at: row(2.58, 2.6, 2.65, 2.42, 2.4, 2.47, 2.59, 2.53, 2.57, 2.63, 2.64, 2.61), P: 9.5 }
    ] },
    { id: "imidazole", name: "imidazole", full: "imidazole", mw: 68.08, c13: [
      { n: 1, at: row(135.72, 135.76, 135.38, 135.57, 135.76, 135.5, 135.89, 135.15, 136.33, 136.58, 136.31, 136.65) },
      { n: 2, at: row(122.2, 122.16, 122, 122.13, 122.16, 121.96, 122.31, 121.55, 122.78, 122.93, 122.6, 122.43) }
    ], groups: [
      { n: 1, at: row(7.48, 7.63, 7.67, 7.3, 7.33, 7.53, 7.62, 7.63, 7.57, 7.61, 7.67, 7.78) },
      { n: 2, at: row(6.94, 7.07, 7.1, 6.86, 6.9, 7.01, 7.04, 7.01, 7.01, 7.03, 7.05, 7.14) }
    ] },
    { id: "methane", name: "CH\u2084", full: "methane", mw: 16.04, c13: [
      { n: 1, at: row(-4.9, -4.33, -4.63, -4.34, -4.29, -4.33, -5.33, -4.01, -4.61, -5.88, -4.9, null) }
    ], groups: [
      { n: 4, at: row(0.19, 0.21, 0.22, 0.17, 0.16, 0.15, 0.17, 0.2, 0.2, 0.18, 0.2, 0.18) }
    ] },
    { id: "methanol", name: "MeOH", full: "methanol", mw: 32.04, c13: [
      { n: 1, at: row(49.64, 50.45, 50.41, 49.9, 49.97, 49.66, 49.77, 48.59, 49.9, 50.67, 49.86, 49.5) }
    ], groups: [
      { n: 3, at: row(3.27, 3.42, 3.49, 3.03, 3.07, 3.25, 3.31, 3.16, 3.28, 3.44, 3.34, 3.34) },
      { n: 1, at: row(3.02, 1.09, 1.09, null, null, 1.3, 3.12, 4.01, 2.16, null, null, null), width: 6, exchangeable: true }
    ] },
    { id: "nitromethane", name: "MeNO\u2082", full: "nitromethane", mw: 61.04, c13: [
      { n: 1, at: row(62.49, 63.03, 62.5, 61.14, 61.16, 61.68, 63.21, 63.28, 63.66, 63.17, 63.08, 63.22) }
    ], groups: [
      { n: 3, at: row(4.31, 4.31, 4.33, 3.01, 2.94, 3.59, 4.43, 4.42, 4.31, 4.28, 4.34, 4.4) }
    ] },
    { id: "pentane", name: "pentane", full: "n-pentane", mw: 72.15, c13: [
      { n: 2, at: row(14.18, 14.24, 14.08, 14.27, 14.25, 14.1, 14.29, 13.28, 14.37, 14.54, 14.39, null) },
      { n: 2, at: row(23, 22.77, 22.38, 22.79, 22.72, 22.54, 22.98, 21.7, 23.08, 23.75, 23.38, null) },
      { n: 1, at: row(34.87, 34.57, 34.16, 34.54, 34.45, 34.26, 34.83, 33.48, 34.89, 35.76, 35.3, null) }
    ], J: [[0, 1, 7]], groups: [
      { n: 6, at: row(0.89, 0.89, 0.88, 0.87, 0.87, 0.84, 0.88, 0.86, 0.89, 0.9, 0.9, null) },
      { n: 6, at: row(1.31, 1.3, 1.27, 1.25, 1.23, 1.23, 1.27, 1.27, 1.29, 1.33, 1.29, null), width: 2 }
    ] },
    { id: "propane", name: "propane", full: "propane", mw: 44.1, c13: [
      { n: 2, at: row(16.6, 16.63, 16.63, 16.65, 16.66, 16.56, 16.68, 16.34, 16.73, 16.93, 16.8, null) },
      { n: 1, at: row(16.82, 16.63, 16.37, 16.63, 16.6, 16.48, 16.78, 15.67, 16.91, 17.46, 17.19, null) }
    ], J: [[0, 1, 7.3]], groups: [
      { n: 6, at: row(0.9, 0.9, 0.9, 0.89, 0.86, 0.84, 0.88, 0.87, 0.9, 0.9, 0.91, 0.88) },
      { n: 2, at: row(1.33, 1.32, 1.32, 1.32, 1.26, 1.26, 1.31, 1.29, 1.33, 1.33, 1.34, 1.3) }
    ] },
    { id: "ipa", name: "iPrOH", full: "2-propanol", mw: 60.1, c13: [
      { n: 2, at: row(25.7, 25.43, 25.14, 25.24, 25.18, 25.14, 25.67, 25.43, 25.55, 25.21, 25.27, 24.38) },
      { n: 1, at: row(66.14, 64.67, 64.5, 64.12, 64.23, 64.18, 63.85, 64.92, 64.3, 66.69, 64.71, 64.88) }
    ], J: [[0, 1, 6.1]], groups: [
      { n: 6, at: row(1.08, 1.17, 1.22, 0.95, 0.95, 1.04, 1.1, 1.04, 1.09, 1.2, 1.15, 1.17) },
      { n: 1, at: row(3.82, 3.97, 4.04, 3.65, 3.67, 3.82, 3.9, 3.78, 3.87, 4.05, 3.92, 4.02) }
    ] },
    { id: "propylene", name: "propylene", full: "propylene", mw: 42.08, c13: [
      { n: 1, at: row(19.27, 19.47, 19.5, 19.32, 19.38, 19.32, 19.42, 19.2, 19.48, 19.63, 19.5, null) },
      { n: 1, at: row(115.74, 115.7, 115.74, 115.89, 115.92, 115.86, 116.03, 116.07, 116.12, 116.38, 116.04, null) },
      { n: 1, at: row(134.02, 134.21, 133.91, 133.61, 133.69, 133.57, 134.34, 133.55, 134.78, 136, 134.61, null) }
    ], J: [[0, 3, 6.4], [0, 1, 1.5], [0, 2, 1.5], [1, 3, 10], [2, 3, 17], [1, 2, 1.5]], groups: [
      { n: 3, at: row(1.69, 1.71, 1.73, 1.55, 1.55, 1.58, 1.68, 1.68, 1.7, 1.7, 1.7, 1.7) },
      { n: 1, at: row(4.89, 4.93, 4.94, 4.92, 4.95, 4.91, 4.9, 4.94, 4.93, 4.93, 4.91, 4.95) },
      { n: 1, at: row(4.99, 5.03, 5.03, 4.98, 5.01, 4.98, 5, 5.03, 5.04, 5.03, 5.01, 5.06) },
      { n: 1, at: row(5.79, 5.84, 5.83, 5.7, 5.72, 5.72, 5.81, 5.8, 5.85, 5.87, 5.82, 5.9) }
    ] },
    { id: "pumpoil", name: "pump oil", full: "vacuum pump oil", mw: 14.03, note: "amount per CH\u2082 unit", c13: [
      { n: 1, at: row(30.63, 30.13, 29.84, 30.33, 30.24, 30.11, 30.36, 29.33, 30.86, 31.85, 31.35, null) }
    ], groups: [
      { n: 0.5, at: row(0.88, 0.865, 0.86, 0.92, 0.94, 0.895, 0.87, 0.74, 0.85, 0.99, 0.885, null), width: 8, range: row([0.86, 0.9], [0.84, 0.89], [0.83, 0.89], [0.88, 0.96], [0.91, 0.97], [0.88, 0.91], null, null, null, null, [0.86, 0.91], null) },
      { n: 2, at: row(1.29, 1.27, 1.26, 1.3, 1.37, 1.31, 1.29, 1.15, 1.27, 1.41, 1.29, null), width: 8 }
    ] },
    { id: "pyridine", name: "pyridine", full: "pyridine", mw: 79.1, c13: [
      { n: 2, at: row(150.57, 150.27, 149.9, 150.25, 150.27, 149.93, 150.67, 149.58, 150.76, 149.76, 150.07, 149.18) },
      { n: 2, at: row(124.08, 124.06, 123.75, 123.46, 123.58, 123.49, 124.57, 123.84, 127.76, 126.27, 125.53, 125.12) },
      { n: 1, at: row(135.99, 136.16, 135.96, 135.17, 135.28, 135.32, 136.56, 136.05, 136.89, 139.62, 138.35, 138.27) }
    ], J: [[0, 1, 4.9], [1, 2, 7.7], [0, 2, 1.8]], groups: [
      { n: 2, at: row(8.54, 8.59, 8.62, 8.47, 8.53, 8.51, 8.58, 8.58, 8.57, 8.45, 8.53, 8.52) },
      { n: 2, at: row(7.25, 7.28, 7.29, 6.67, 6.66, 6.9, 7.35, 7.39, 7.33, 7.4, 7.44, 7.45) },
      { n: 1, at: row(7.65, 7.68, 7.68, 6.99, 6.98, 7.25, 7.76, 7.79, 7.73, 7.82, 7.85, 7.87) }
    ] },
    { id: "pyrrole", name: "pyrrole", full: "pyrrole", mw: 67.09, c13: [
      { n: 2, at: row(118.03, 117.93, 117.77, 117.61, 117.78, 117.65, 117.98, 117.32, 118.47, 119.61, 118.28, 119.06) },
      { n: 2, at: row(107.74, 108.02, 107.98, 108.15, 108.21, 108.03, 108.04, 107.07, 108.31, 108.85, 108.11, 107.83) }
    ], J: [[1, 2, 2.7]], groups: [
      { n: 1, at: row(9.96, 8.69, 8.4, 7.71, 7.8, 8.61, 10.02, 10.75, 9.27, null, null, null), width: 12, exchangeable: true },
      { n: 2, at: row(6.66, 6.79, 6.83, 6.43, 6.48, 6.62, 6.77, 6.73, 6.75, 6.84, 6.72, 6.93) },
      { n: 2, at: row(6.02, 6.19, 6.26, 6.27, 6.37, 6.27, 6.07, 6.01, 6.1, 6.24, 6.08, 6.26) }
    ] },
    { id: "pyrrolidine", name: "pyrrolidine", full: "pyrrolidine", mw: 71.12, c13: [
      { n: 2, at: row(45.82, 47.02, 46.93, 47.12, 46.86, 46.75, null, 46.51, 47.57, 47.43, 47.23, 46.83) },
      { n: 2, at: row(26.17, 25.83, 25.56, 25.75, 25.65, 25.59, null, 25.26, 26.34, 25.73, 26.29, 25.86) }
    ], J: [[0, 1, 6.6]], groups: [
      { n: 4, at: row(2.75, 2.82, 2.87, 2.54, 2.54, 2.64, null, 2.67, 2.75, 3.11, 2.8, 3.07) },
      { n: 4, at: row(1.59, 1.67, 1.68, 1.36, 1.33, 1.43, null, 1.55, 1.61, 1.93, 1.72, 1.87) }
    ] },
    { id: "silicone", name: "silicone grease", full: "silicone grease (PDMS)", mw: 74.15, note: "amount per SiMe\u2082O unit", c13: [
      { n: 2, at: row(1.2, 1.22, 1.19, 1.37, 1.38, 1.09, 1.4, null, null, 2.87, 2.1, null) }
    ], groups: [
      { n: 6, at: row(0.11, 0.09, 0.07, 0.26, 0.29, 0.14, 0.13, -0.06, 0.08, 0.16, 0.1, null), width: 2 }
    ] },
    { id: "thf", name: "THF", full: "tetrahydrofuran", mw: 72.11, c13: [
      { n: 2, at: row(68.03, 68.16, 67.97, 67.75, 67.8, 67.64, 68.07, 67.03, 68.33, 69.53, 68.83, 68.68) },
      { n: 2, at: row(26.19, 25.98, 25.62, 25.79, 25.72, 25.68, 26.15, 25.14, 26.27, 26.69, 26.48, 25.67) }
    ], J: [[0, 1, 6.6]], groups: [
      { n: 4, at: row(3.62, 3.69, 3.76, 3.54, 3.57, 3.59, 3.63, 3.6, 3.64, 3.78, 3.71, 3.74) },
      { n: 4, at: row(1.79, 1.82, 1.85, 1.43, 1.4, 1.55, 1.79, 1.76, 1.8, 1.91, 1.87, 1.88) }
    ] },
    { id: "toluene", name: "toluene", full: "toluene", mw: 92.14, c13: [
      { n: 1, at: row(21.29, 21.53, 21.46, 21.37, 21.1, 21.23, 21.46, 20.99, 21.5, 21.62, 21.5, null) },
      { n: 1, at: row(138.24, 138.36, 137.89, 137.84, 137.91, 137.65, 138.48, 137.35, 138.9, 139.92, 138.85, null) },
      { n: 2, at: row(129.47, 129.35, 129.07, 129.33, 129.33, 129.12, 129.76, 128.88, 129.94, 130.58, 129.91, null) },
      { n: 2, at: row(128.71, 128.54, 128.26, 128.51, 128.56, 128.31, 129.03, 128.18, 129.23, 129.79, 129.2, null) },
      { n: 1, at: row(125.84, 125.62, 125.33, 125.66, 125.68, 125.43, 126.12, 125.29, 126.28, 126.82, 126.29, null) }
    ], J: [[1, 2, 7.6]], groups: [
      { n: 3, at: row(2.31, 2.34, 2.36, 2.11, 2.11, 2.16, 2.32, 2.3, 2.33, 2.33, 2.32, null) },
      { n: 3, at: row(7.1, 7.15, 7.17, 6.985, 7.02, 7.045, 7.15, 7.18, 7.2, 7.2, 7.16, null), range: row(null, null, null, [6.96, 7.01], null, [7.01, 7.08], [7.1, 7.2], null, [7.1, 7.3], [7.1, 7.3], null, null) },
      { n: 2, at: row(7.19, 7.24, 7.25, 7.09, 7.13, 7.135, 7.15, 7.25, 7.2, 7.2, 7.16, null), range: row(null, null, null, null, null, [7.1, 7.17], [7.1, 7.2], null, [7.1, 7.3], [7.1, 7.3], null, null) }
    ] },
    { id: "et3n", name: "Et\u2083N", full: "triethylamine", mw: 101.19, c13: [
      { n: 3, at: row(12.51, 12.12, 11.61, 12.39, 12.35, 11.87, 12.49, 11.74, 12.38, 9.51, 11.09, 9.07) },
      { n: 3, at: row(47.18, 46.75, 46.25, 46.82, 46.77, 46.36, 47.07, 45.74, 47.1, 48.45, 46.96, 47.19) }
    ], J: [[0, 1, 7.2]], groups: [
      { n: 9, at: row(0.97, 0.99, 1.03, 0.95, 0.96, 0.93, 0.96, 0.93, 0.96, 1.31, 1.05, 0.99) },
      { n: 6, at: row(2.46, 2.48, 2.53, 2.39, 2.4, 2.39, 2.45, 2.43, 2.45, 3.12, 2.58, 2.57) }
    ] },
    { id: "h2", name: "H\u2082", full: "hydrogen", mw: 2.02, groups: [
      { n: 2, at: row(4.55, 4.59, 4.62, 4.5, 4.47, 4.49, 4.54, 4.61, 4.57, 4.53, 4.56, null) }
    ] }
  ];

  // nmr/js/impspin.js
  function impuritySpinLines(simulate2, imp, sys, idx, solvent, hzPerPpm) {
    if (!sys || !idx.length) return null;
    const keep = sys.groups.map((_, k) => k).filter((k) => idx.includes(sys.groups[k].row));
    const ex = (k) => !!imp.groups[sys.groups[k].row].exchangeable;
    const groups = keep.map((k) => ({ nu: imp.groups[sys.groups[k].row].at[solvent] * hzPerPpm, n: sys.groups[k].n }));
    const J = keep.map((a) => keep.map((b) => ex(a) || ex(b) ? 0 : sys.J[a][b]));
    const r = simulate2(groups, J, { mode: "quantum", maxDim: 256 });
    return { freq: r.freq, inten: r.inten, owner: r.owner.map((o) => idx.indexOf(sys.groups[keep[o]].row)) };
  }

  // nmr/data/impurity_spins.js
  var IMP_SPINS = {
    allylOAc: { "smiles": "CC(=O)OCC=C", "groups": [{ "row": 4, "n": 3 }, { "row": 3, "n": 2 }, { "row": 0, "n": 1 }, { "row": 2, "n": 1 }, { "row": 1, "n": 1 }], "J": [[0, 0, 0, 0, 0], [0, 0, 7, -1.5, -1.5], [0, 7, 0, 10.5, 16], [0, -1.5, 10.5, 0, 1.5], [0, -1.5, 16, 1.5, 0]] },
    benzaldehyde: { "smiles": "O=Cc1ccccc1", "groups": [{ "row": 0, "n": 1 }, { "row": 1, "n": 1 }, { "row": 2, "n": 1 }, { "row": 3, "n": 1 }, { "row": 2, "n": 1 }, { "row": 1, "n": 1 }], "J": [[0, 0, 0, 0, 0, 0], [0, 0, 7.8, 1.6, 0, 1.6], [0, 7.8, 0, 7.8, 1.6, 0], [0, 1.6, 7.8, 0, 7.8, 1.6], [0, 0, 1.6, 7.8, 0, 7.8], [0, 1.6, 0, 1.6, 7.8, 0]] },
    cyclohexanone: { "smiles": "O=C1CCCCC1", "groups": [{ "row": 0, "n": 2 }, { "row": 1, "n": 2 }, { "row": 2, "n": 2 }, { "row": 1, "n": 2 }, { "row": 0, "n": 2 }], "J": [[0, 7, 0, 0, 0], [7, 0, 7, 0, 0], [0, 7, 0, 7, 0], [0, 0, 7, 0, 7], [0, 0, 0, 7, 0]] },
    diallylcarb: { "smiles": "C=CCOC(=O)OCC=C", "groups": [{ "row": 1, "n": 1 }, { "row": 2, "n": 1 }, { "row": 0, "n": 1 }, { "row": 3, "n": 2 }, { "row": 3, "n": 2 }, { "row": 0, "n": 1 }, { "row": 2, "n": 1 }, { "row": 1, "n": 1 }], "J": [[0, 1.5, 16, -1.5, 0, 0, 0, 0], [1.5, 0, 10.5, -1.5, 0, 0, 0, 0], [16, 10.5, 0, 7, 0, 0, 0, 0], [-1.5, -1.5, 7, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 7, -1.5, -1.5], [0, 0, 0, 0, 7, 0, 10.5, 16], [0, 0, 0, 0, -1.5, 10.5, 0, 1.5], [0, 0, 0, 0, -1.5, 16, 1.5, 0]] },
    ether: { "smiles": "CCOCC", "groups": [{ "row": 0, "n": 3 }, { "row": 1, "n": 2 }, { "row": 1, "n": 2 }, { "row": 0, "n": 3 }], "J": [[0, 7, 0, 0], [7, 0, 0, 0], [0, 0, 0, 7], [0, 0, 7, 0]] },
    diglyme: { "smiles": "COCCOCCOC", "groups": [{ "row": 2, "n": 3 }, { "row": 1, "n": 2 }, { "row": 0, "n": 2 }, { "row": 0, "n": 2 }, { "row": 1, "n": 2 }, { "row": 2, "n": 3 }], "J": [[0, 0, 0, 0, 0, 0], [0, 0, 7, 0, 0, 0], [0, 7, 0, 0, 0, 0], [0, 0, 0, 0, 7, 0], [0, 0, 0, 7, 0, 0], [0, 0, 0, 0, 0, 0]] },
    ethanol: { "smiles": "CCO", "groups": [{ "row": 0, "n": 3 }, { "row": 1, "n": 2 }, { "row": 2, "n": 1 }], "J": [[0, 7, 0], [7, 0, 0], [0, 0, 0]] },
    etoac: { "smiles": "CC(=O)OCC", "groups": [{ "row": 0, "n": 3 }, { "row": 1, "n": 2 }, { "row": 2, "n": 3 }], "J": [[0, 0, 0], [0, 0, 7], [0, 7, 0]] },
    mek: { "smiles": "CC(=O)CC", "groups": [{ "row": 0, "n": 3 }, { "row": 1, "n": 2 }, { "row": 2, "n": 3 }], "J": [[0, 0, 0], [0, 0, 7], [0, 7, 0]] },
    furan: { "smiles": "c1ccoc1", "groups": [{ "row": 1, "n": 1 }, { "row": 1, "n": 1 }, { "row": 0, "n": 1 }, { "row": 0, "n": 1 }], "J": [[0, 7.8, 1.6, 5.5], [7.8, 0, 5.5, 1.6], [1.6, 5.5, 0, 1.6], [5.5, 1.6, 1.6, 0]] },
    hexane: { "smiles": "CCCCCC", "groups": [{ "row": 0, "n": 3 }, { "row": 1, "n": 2 }, { "row": 1, "n": 2 }, { "row": 1, "n": 2 }, { "row": 1, "n": 2 }, { "row": 0, "n": 3 }], "J": [[0, 7, 0, 0, 0, 0], [7, 0, 7, 0, 0, 0], [0, 7, 0, 7, 0, 0], [0, 0, 7, 0, 7, 0], [0, 0, 0, 7, 0, 7], [0, 0, 0, 0, 7, 0]] },
    pentane: { "smiles": "CCCCC", "groups": [{ "row": 0, "n": 3 }, { "row": 1, "n": 2 }, { "row": 1, "n": 2 }, { "row": 1, "n": 2 }, { "row": 0, "n": 3 }], "J": [[0, 7, 0, 0, 0], [7, 0, 7, 0, 0], [0, 7, 0, 7, 0], [0, 0, 7, 0, 7], [0, 0, 0, 7, 0]] },
    propane: { "smiles": "CCC", "groups": [{ "row": 0, "n": 3 }, { "row": 1, "n": 2 }, { "row": 0, "n": 3 }], "J": [[0, 7, 0], [7, 0, 7], [0, 7, 0]] },
    ipa: { "smiles": "CC(C)O", "groups": [{ "row": 0, "n": 3 }, { "row": 1, "n": 1 }, { "row": 0, "n": 3 }], "J": [[0, 7, 0], [7, 0, 7], [0, 7, 0]] },
    propylene: { "smiles": "CC=C", "groups": [{ "row": 0, "n": 3 }, { "row": 3, "n": 1 }, { "row": 1, "n": 1 }, { "row": 2, "n": 1 }], "J": [[0, 7, -1.5, -1.5], [7, 0, 10.5, 16], [-1.5, 10.5, 0, 1.5], [-1.5, 16, 1.5, 0]] },
    pyridine: { "smiles": "c1ccncc1", "groups": [{ "row": 2, "n": 1 }, { "row": 1, "n": 1 }, { "row": 0, "n": 1 }, { "row": 0, "n": 1 }, { "row": 1, "n": 1 }], "J": [[0, 7.8, 1.6, 1.6, 7.8], [7.8, 0, 5.5, 0, 1.6], [1.6, 5.5, 0, 1.6, 0], [1.6, 0, 1.6, 0, 5.5], [7.8, 1.6, 0, 5.5, 0]] },
    pyrrole: { "smiles": "c1cc[nH]c1", "groups": [{ "row": 2, "n": 1 }, { "row": 2, "n": 1 }, { "row": 1, "n": 1 }, { "row": 0, "n": 1 }, { "row": 1, "n": 1 }], "J": [[0, 7.8, 1.6, 0, 5.5], [7.8, 0, 5.5, 0, 1.6], [1.6, 5.5, 0, 0, 1.6], [0, 0, 0, 0, 0], [5.5, 1.6, 1.6, 0, 0]] },
    pyrrolidine: { "smiles": "C1CCNC1", "groups": [{ "row": 1, "n": 2 }, { "row": 1, "n": 2 }, { "row": 0, "n": 2 }, { "row": 0, "n": 2 }], "J": [[0, 7, 0, 7], [7, 0, 7, 0], [0, 7, 0, 0], [7, 0, 0, 0]] },
    thf: { "smiles": "C1CCOC1", "groups": [{ "row": 1, "n": 2 }, { "row": 1, "n": 2 }, { "row": 0, "n": 2 }, { "row": 0, "n": 2 }], "J": [[0, 7, 0, 7], [7, 0, 7, 0], [0, 7, 0, 0], [7, 0, 0, 0]] },
    toluene: { "smiles": "Cc1ccccc1", "groups": [{ "row": 0, "n": 3 }, { "row": 1, "n": 1 }, { "row": 2, "n": 1 }, { "row": 1, "n": 1 }, { "row": 2, "n": 1 }, { "row": 1, "n": 1 }], "J": [[0, 0, 0, 0, 0, 0], [0, 0, 7.8, 1.6, 0, 1.6], [0, 7.8, 0, 7.8, 1.6, 0], [0, 1.6, 7.8, 0, 7.8, 1.6], [0, 0, 1.6, 7.8, 0, 7.8], [0, 1.6, 0, 1.6, 7.8, 0]] },
    et3n: { "smiles": "CCN(CC)CC", "groups": [{ "row": 0, "n": 3 }, { "row": 1, "n": 2 }, { "row": 1, "n": 2 }, { "row": 0, "n": 3 }, { "row": 1, "n": 2 }, { "row": 0, "n": 3 }], "J": [[0, 7, 0, 0, 0, 0], [7, 0, 0, 0, 0, 0], [0, 0, 0, 7, 0, 0], [0, 0, 7, 0, 0, 0], [0, 0, 0, 0, 0, 7], [0, 0, 0, 0, 7, 0]] }
  };

  // nmr/data/twod_lessons.js
  var TWOD = { "etoac": { "name": "ethyl acetate", "smiles": "CCOC(C)=O", "formula": "C4H8O2", "atoms": [{ "x": 3.46, "y": 0.5, "el": "C", "h": 3 }, { "x": 2.6, "y": 0, "el": "C", "h": 2 }, { "x": 1.73, "y": 0.5, "el": "O", "h": 0 }, { "x": 0.87, "y": 0, "el": "C", "h": 0 }, { "x": 0.87, "y": -1, "el": "C", "h": 3 }, { "x": 0, "y": 0.5, "el": "O", "h": 0 }], "bonds": [[0, 1, 1], [1, 2, 1], [2, 3, 1], [3, 4, 1], [3, 5, 2]], "H": [{ "label": "c", "delta": 1.29, "n": 3, "parents": [0], "ex": false, "mult": "t" }, { "label": "a", "delta": 4.1, "n": 2, "parents": [1], "ex": false, "mult": "q" }, { "label": "b", "delta": 2.06, "n": 3, "parents": [4], "ex": false, "mult": "s" }], "J": [[0, 7, 0], [7, 0, 0], [0, 0, 0]], "C": [{ "delta": 170.7, "members": [3], "nH": 0 }, { "delta": 60.4, "members": [1], "nH": 2 }, { "delta": 20.9, "members": [4], "nH": 3 }, { "delta": 14.2, "members": [0], "nH": 3 }], "peaks": { "cosy": [{ "x": 1.29, "y": 1.29, "I": 1, "sign": 1, "diag": true, "a": [0], "b": [0], "ga": "c", "gb": "c", "text": "diagonal: c (1.29 ppm)" }, { "x": 4.1, "y": 4.1, "I": 1, "sign": 1, "diag": true, "a": [1], "b": [1], "ga": "a", "gb": "a", "text": "diagonal: a (4.10 ppm)" }, { "x": 2.06, "y": 2.06, "I": 1, "sign": 1, "diag": true, "a": [4], "b": [4], "ga": "b", "gb": "b", "text": "diagonal: b (2.06 ppm)" }, { "x": 1.29, "y": 4.1, "I": 0.58, "sign": 1, "diag": false, "a": [0], "b": [1], "ga": "c", "gb": "a", "text": "c \u2194 a: coupled, J \u2248 7.0 Hz" }, { "x": 4.1, "y": 1.29, "I": 0.58, "sign": 1, "diag": false, "a": [1], "b": [0], "ga": "a", "gb": "c", "text": "c \u2194 a: coupled, J \u2248 7.0 Hz" }], "hsqc": [{ "x": 1.29, "y": 14.2, "I": 1, "sign": 1, "diag": false, "a": [0], "b": [0], "ga": "c", "gb": null, "text": "c (1.29) on a CH3 carbon at 14.2 ppm" }, { "x": 4.1, "y": 60.4, "I": 1, "sign": -1, "diag": false, "a": [1], "b": [1], "ga": "a", "gb": null, "text": "a (4.10) on a CH2 carbon at 60.4 ppm (CH\u2082: negative)" }, { "x": 2.06, "y": 20.9, "I": 1, "sign": 1, "diag": false, "a": [4], "b": [4], "ga": "b", "gb": null, "text": "b (2.06) on a CH3 carbon at 20.9 ppm" }], "hmbc": [{ "x": 1.29, "y": 60.4, "I": 0.5, "sign": 1, "diag": false, "a": [0], "b": [1], "ga": "c", "gb": null, "text": "c (1.29) \u2192 carbon at 60.4 ppm, 2 bonds (2J)" }, { "x": 4.1, "y": 170.7, "I": 1, "sign": 1, "diag": false, "a": [1], "b": [3], "ga": "a", "gb": null, "text": "a (4.10) \u2192 carbon at 170.7 ppm, 3 bonds (3J)" }, { "x": 4.1, "y": 14.2, "I": 0.5, "sign": 1, "diag": false, "a": [1], "b": [0], "ga": "a", "gb": null, "text": "a (4.10) \u2192 carbon at 14.2 ppm, 2 bonds (2J)" }, { "x": 2.06, "y": 170.7, "I": 0.5, "sign": 1, "diag": false, "a": [4], "b": [3], "ga": "b", "gb": null, "text": "b (2.06) \u2192 carbon at 170.7 ppm, 2 bonds (2J)" }] } }, "propanol": { "name": "1-propanol", "smiles": "CCCO", "formula": "C3H8O", "atoms": [{ "x": 2.6, "y": 0, "el": "C", "h": 3 }, { "x": 1.73, "y": 0.5, "el": "C", "h": 2 }, { "x": 0.87, "y": 0, "el": "C", "h": 2 }, { "x": 0, "y": 0.5, "el": "O", "h": 1 }], "bonds": [[0, 1, 1], [1, 2, 1], [2, 3, 1]], "H": [{ "label": "d", "delta": 0.94, "n": 3, "parents": [0], "ex": false, "mult": "t" }, { "label": "c", "delta": 1.49, "n": 2, "parents": [1], "ex": false, "mult": "sext" }, { "label": "a", "delta": 3.5, "n": 2, "parents": [2], "ex": false, "mult": "t" }, { "label": "b", "delta": 2, "n": 1, "parents": [3], "ex": true, "mult": "br s" }], "J": [[0, 7, 0, 0], [7, 0, 7, 0], [0, 7, 0, 0], [0, 0, 0, 0]], "C": [{ "delta": 63.6, "members": [2], "nH": 2 }, { "delta": 25.8, "members": [1], "nH": 2 }, { "delta": 10, "members": [0], "nH": 3 }], "peaks": { "cosy": [{ "x": 0.94, "y": 0.94, "I": 1, "sign": 1, "diag": true, "a": [0], "b": [0], "ga": "d", "gb": "d", "text": "diagonal: d (0.94 ppm)" }, { "x": 1.49, "y": 1.49, "I": 1, "sign": 1, "diag": true, "a": [1], "b": [1], "ga": "c", "gb": "c", "text": "diagonal: c (1.49 ppm)" }, { "x": 3.5, "y": 3.5, "I": 1, "sign": 1, "diag": true, "a": [2], "b": [2], "ga": "a", "gb": "a", "text": "diagonal: a (3.50 ppm)" }, { "x": 2, "y": 2, "I": 1, "sign": 1, "diag": true, "a": [3], "b": [3], "ga": "b", "gb": "b", "text": "diagonal: b* (2.00 ppm)" }, { "x": 0.94, "y": 1.49, "I": 0.58, "sign": 1, "diag": false, "a": [0], "b": [1], "ga": "d", "gb": "c", "text": "d \u2194 c: coupled, J \u2248 7.0 Hz" }, { "x": 1.49, "y": 0.94, "I": 0.58, "sign": 1, "diag": false, "a": [1], "b": [0], "ga": "c", "gb": "d", "text": "d \u2194 c: coupled, J \u2248 7.0 Hz" }, { "x": 1.49, "y": 3.5, "I": 0.58, "sign": 1, "diag": false, "a": [1], "b": [2], "ga": "c", "gb": "a", "text": "c \u2194 a: coupled, J \u2248 7.0 Hz" }, { "x": 3.5, "y": 1.49, "I": 0.58, "sign": 1, "diag": false, "a": [2], "b": [1], "ga": "a", "gb": "c", "text": "c \u2194 a: coupled, J \u2248 7.0 Hz" }], "hsqc": [{ "x": 0.94, "y": 10, "I": 1, "sign": 1, "diag": false, "a": [0], "b": [0], "ga": "d", "gb": null, "text": "d (0.94) on a CH3 carbon at 10.0 ppm" }, { "x": 1.49, "y": 25.8, "I": 1, "sign": -1, "diag": false, "a": [1], "b": [1], "ga": "c", "gb": null, "text": "c (1.49) on a CH2 carbon at 25.8 ppm (CH\u2082: negative)" }, { "x": 3.5, "y": 63.6, "I": 1, "sign": -1, "diag": false, "a": [2], "b": [2], "ga": "a", "gb": null, "text": "a (3.50) on a CH2 carbon at 63.6 ppm (CH\u2082: negative)" }], "hmbc": [{ "x": 0.94, "y": 63.6, "I": 1, "sign": 1, "diag": false, "a": [0], "b": [2], "ga": "d", "gb": null, "text": "d (0.94) \u2192 carbon at 63.6 ppm, 3 bonds (3J)" }, { "x": 0.94, "y": 25.8, "I": 0.5, "sign": 1, "diag": false, "a": [0], "b": [1], "ga": "d", "gb": null, "text": "d (0.94) \u2192 carbon at 25.8 ppm, 2 bonds (2J)" }, { "x": 1.49, "y": 63.6, "I": 0.5, "sign": 1, "diag": false, "a": [1], "b": [2], "ga": "c", "gb": null, "text": "c (1.49) \u2192 carbon at 63.6 ppm, 2 bonds (2J)" }, { "x": 1.49, "y": 10, "I": 0.5, "sign": 1, "diag": false, "a": [1], "b": [0], "ga": "c", "gb": null, "text": "c (1.49) \u2192 carbon at 10.0 ppm, 2 bonds (2J)" }, { "x": 3.5, "y": 25.8, "I": 0.5, "sign": 1, "diag": false, "a": [2], "b": [1], "ga": "a", "gb": null, "text": "a (3.50) \u2192 carbon at 25.8 ppm, 2 bonds (2J)" }, { "x": 3.5, "y": 10, "I": 1, "sign": 1, "diag": false, "a": [2], "b": [0], "ga": "a", "gb": null, "text": "a (3.50) \u2192 carbon at 10.0 ppm, 3 bonds (3J)" }] } }, "cinnamate": { "name": "ethyl cinnamate", "smiles": "CCOC(=O)/C=C/c1ccccc1", "formula": "C11H12O2", "atoms": [{ "x": 5.2, "y": 0.5, "el": "C", "h": 3 }, { "x": 4.33, "y": 0, "el": "C", "h": 2 }, { "x": 3.46, "y": 0.5, "el": "O", "h": 0 }, { "x": 2.6, "y": 0, "el": "C", "h": 0 }, { "x": 2.6, "y": -1, "el": "O", "h": 0 }, { "x": 1.73, "y": 0.5, "el": "C", "h": 1 }, { "x": 0.87, "y": 0, "el": "C", "h": 1 }, { "x": 0, "y": 0.5, "el": "C", "h": 0 }, { "x": -0.87, "y": 0, "el": "C", "h": 1 }, { "x": -1.73, "y": 0.5, "el": "C", "h": 1 }, { "x": -1.73, "y": 1.5, "el": "C", "h": 1 }, { "x": -0.87, "y": 2, "el": "C", "h": 1 }, { "x": 0, "y": 1.5, "el": "C", "h": 1 }], "bonds": [[0, 1, 1], [1, 2, 1], [2, 3, 1], [3, 4, 2], [3, 5, 1], [5, 6, 2], [6, 7, 1], [7, 8, 2], [8, 9, 1], [9, 10, 2], [10, 11, 1], [11, 12, 2], [7, 12, 1]], "H": [{ "label": "g", "delta": 1.29, "n": 3, "parents": [0], "ex": false, "mult": "t" }, { "label": "f", "delta": 4.25, "n": 2, "parents": [1], "ex": false, "mult": "q" }, { "label": "e", "delta": 6.43, "n": 1, "parents": [5], "ex": false, "mult": "d" }, { "label": "a", "delta": 7.62, "n": 1, "parents": [6], "ex": false, "mult": "d" }, { "label": "b", "delta": 7.53, "n": 1, "parents": [8], "ex": false, "mult": "dd" }, { "label": "c", "delta": 7.35, "n": 1, "parents": [9], "ex": false, "mult": "t (2nd order)" }, { "label": "d", "delta": 7.35, "n": 1, "parents": [10], "ex": false, "mult": "tt (2nd order)" }, { "label": "c", "delta": 7.35, "n": 1, "parents": [11], "ex": false, "mult": "t (2nd order)" }, { "label": "b", "delta": 7.53, "n": 1, "parents": [12], "ex": false, "mult": "dd" }], "J": [[0, 7, 0, 0, 0, 0, 0, 0, 0], [7, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 15.5, 0, 0, 0, 0, 0], [0, 0, 15.5, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 7.5, 1.5, 0, 1.5], [0, 0, 0, 0, 7.5, 0, 7.5, 1.5, 0], [0, 0, 0, 0, 1.5, 7.5, 0, 7.5, 1.5], [0, 0, 0, 0, 0, 1.5, 7.5, 0, 7.5], [0, 0, 0, 0, 1.5, 0, 1.5, 7.5, 0]], "C": [{ "delta": 167.1, "members": [3], "nH": 0 }, { "delta": 146.3, "members": [6], "nH": 1 }, { "delta": 134.6, "members": [7], "nH": 0 }, { "delta": 128.5, "members": [9, 11], "nH": 1 }, { "delta": 128.1, "members": [10], "nH": 1 }, { "delta": 127.5, "members": [8, 12], "nH": 1 }, { "delta": 115.2, "members": [5], "nH": 1 }, { "delta": 61.2, "members": [1], "nH": 2 }, { "delta": 14.2, "members": [0], "nH": 3 }], "peaks": { "cosy": [{ "x": 1.29, "y": 1.29, "I": 1, "sign": 1, "diag": true, "a": [0], "b": [0], "ga": "g", "gb": "g", "text": "diagonal: g (1.29 ppm)" }, { "x": 4.25, "y": 4.25, "I": 1, "sign": 1, "diag": true, "a": [1], "b": [1], "ga": "f", "gb": "f", "text": "diagonal: f (4.25 ppm)" }, { "x": 6.43, "y": 6.43, "I": 1, "sign": 1, "diag": true, "a": [5], "b": [5], "ga": "e", "gb": "e", "text": "diagonal: e (6.43 ppm)" }, { "x": 7.62, "y": 7.62, "I": 1, "sign": 1, "diag": true, "a": [6], "b": [6], "ga": "a", "gb": "a", "text": "diagonal: a (7.62 ppm)" }, { "x": 7.53, "y": 7.53, "I": 1, "sign": 1, "diag": true, "a": [8], "b": [8], "ga": "b", "gb": "b", "text": "diagonal: b (7.53 ppm)" }, { "x": 7.35, "y": 7.35, "I": 1, "sign": 1, "diag": true, "a": [9], "b": [9], "ga": "c", "gb": "c", "text": "diagonal: c (7.35 ppm)" }, { "x": 1.29, "y": 4.25, "I": 0.58, "sign": 1, "diag": false, "a": [0], "b": [1], "ga": "g", "gb": "f", "text": "g \u2194 f: coupled, J \u2248 7.0 Hz" }, { "x": 4.25, "y": 1.29, "I": 0.58, "sign": 1, "diag": false, "a": [1], "b": [0], "ga": "f", "gb": "g", "text": "g \u2194 f: coupled, J \u2248 7.0 Hz" }, { "x": 6.43, "y": 7.62, "I": 1, "sign": 1, "diag": false, "a": [5], "b": [6], "ga": "e", "gb": "a", "text": "e \u2194 a: coupled, J \u2248 15.5 Hz" }, { "x": 7.62, "y": 6.43, "I": 1, "sign": 1, "diag": false, "a": [6], "b": [5], "ga": "a", "gb": "e", "text": "e \u2194 a: coupled, J \u2248 15.5 Hz" }, { "x": 7.53, "y": 7.35, "I": 0.63, "sign": 1, "diag": false, "a": [8], "b": [9], "ga": "b", "gb": "c", "text": "b \u2194 c: coupled, J \u2248 7.5 Hz" }, { "x": 7.35, "y": 7.53, "I": 0.63, "sign": 1, "diag": false, "a": [9], "b": [8], "ga": "c", "gb": "b", "text": "b \u2194 c: coupled, J \u2248 7.5 Hz" }], "hsqc": [{ "x": 1.29, "y": 14.2, "I": 1, "sign": 1, "diag": false, "a": [0], "b": [0], "ga": "g", "gb": null, "text": "g (1.29) on a CH3 carbon at 14.2 ppm" }, { "x": 4.25, "y": 61.2, "I": 1, "sign": -1, "diag": false, "a": [1], "b": [1], "ga": "f", "gb": null, "text": "f (4.25) on a CH2 carbon at 61.2 ppm (CH\u2082: negative)" }, { "x": 6.43, "y": 115.2, "I": 1, "sign": 1, "diag": false, "a": [5], "b": [5], "ga": "e", "gb": null, "text": "e (6.43) on a CH carbon at 115.2 ppm" }, { "x": 7.62, "y": 146.3, "I": 1, "sign": 1, "diag": false, "a": [6], "b": [6], "ga": "a", "gb": null, "text": "a (7.62) on a CH carbon at 146.3 ppm" }, { "x": 7.53, "y": 127.5, "I": 1, "sign": 1, "diag": false, "a": [8], "b": [8, 12], "ga": "b", "gb": null, "text": "b (7.53) on a CH carbon at 127.5 ppm" }, { "x": 7.35, "y": 128.5, "I": 1, "sign": 1, "diag": false, "a": [9], "b": [9, 11], "ga": "c", "gb": null, "text": "c (7.35) on a CH carbon at 128.5 ppm" }, { "x": 7.35, "y": 128.1, "I": 1, "sign": 1, "diag": false, "a": [10], "b": [10], "ga": "d", "gb": null, "text": "d (7.35) on a CH carbon at 128.1 ppm" }], "hmbc": [{ "x": 1.29, "y": 61.2, "I": 0.5, "sign": 1, "diag": false, "a": [0], "b": [1], "ga": "g", "gb": null, "text": "g (1.29) \u2192 carbon at 61.2 ppm, 2 bonds (2J)" }, { "x": 4.25, "y": 167.1, "I": 1, "sign": 1, "diag": false, "a": [1], "b": [3], "ga": "f", "gb": null, "text": "f (4.25) \u2192 carbon at 167.1 ppm, 3 bonds (3J)" }, { "x": 4.25, "y": 14.2, "I": 0.5, "sign": 1, "diag": false, "a": [1], "b": [0], "ga": "f", "gb": null, "text": "f (4.25) \u2192 carbon at 14.2 ppm, 2 bonds (2J)" }, { "x": 6.43, "y": 167.1, "I": 0.5, "sign": 1, "diag": false, "a": [5], "b": [3], "ga": "e", "gb": null, "text": "e (6.43) \u2192 carbon at 167.1 ppm, 2 bonds (2J)" }, { "x": 6.43, "y": 146.3, "I": 0.5, "sign": 1, "diag": false, "a": [5], "b": [6], "ga": "e", "gb": null, "text": "e (6.43) \u2192 carbon at 146.3 ppm, 2 bonds (2J)" }, { "x": 6.43, "y": 134.6, "I": 1, "sign": 1, "diag": false, "a": [5], "b": [7], "ga": "e", "gb": null, "text": "e (6.43) \u2192 carbon at 134.6 ppm, 3 bonds (3J)" }, { "x": 7.62, "y": 167.1, "I": 1, "sign": 1, "diag": false, "a": [6], "b": [3], "ga": "a", "gb": null, "text": "a (7.62) \u2192 carbon at 167.1 ppm, 3 bonds (3J)" }, { "x": 7.62, "y": 134.6, "I": 0.5, "sign": 1, "diag": false, "a": [6], "b": [7], "ga": "a", "gb": null, "text": "a (7.62) \u2192 carbon at 134.6 ppm, 2 bonds (2J)" }, { "x": 7.62, "y": 127.5, "I": 1, "sign": 1, "diag": false, "a": [6], "b": [8, 12], "ga": "a", "gb": null, "text": "a (7.62) \u2192 carbon at 127.5 ppm, 3 bonds (3J)" }, { "x": 7.62, "y": 115.2, "I": 0.5, "sign": 1, "diag": false, "a": [6], "b": [5], "ga": "a", "gb": null, "text": "a (7.62) \u2192 carbon at 115.2 ppm, 2 bonds (2J)" }, { "x": 7.53, "y": 146.3, "I": 1, "sign": 1, "diag": false, "a": [8], "b": [6], "ga": "b", "gb": null, "text": "b (7.53) \u2192 carbon at 146.3 ppm, 3 bonds (3J)" }, { "x": 7.53, "y": 134.6, "I": 0.5, "sign": 1, "diag": false, "a": [8], "b": [7], "ga": "b", "gb": null, "text": "b (7.53) \u2192 carbon at 134.6 ppm, 2 bonds (2J)" }, { "x": 7.53, "y": 128.5, "I": 0.5, "sign": 1, "diag": false, "a": [8], "b": [9, 11], "ga": "b", "gb": null, "text": "b (7.53) \u2192 carbon at 128.5 ppm, 2 bonds (2J)" }, { "x": 7.53, "y": 128.1, "I": 1, "sign": 1, "diag": false, "a": [8], "b": [10], "ga": "b", "gb": null, "text": "b (7.53) \u2192 carbon at 128.1 ppm, 3 bonds (3J)" }, { "x": 7.53, "y": 127.5, "I": 1, "sign": 1, "diag": false, "a": [8], "b": [8, 12], "ga": "b", "gb": null, "text": "b (7.53) \u2192 carbon at 127.5 ppm, 3 bonds (3J)" }, { "x": 7.35, "y": 134.6, "I": 1, "sign": 1, "diag": false, "a": [9], "b": [7], "ga": "c", "gb": null, "text": "c (7.35) \u2192 carbon at 134.6 ppm, 3 bonds (3J)" }, { "x": 7.35, "y": 128.5, "I": 1, "sign": 1, "diag": false, "a": [9], "b": [9, 11], "ga": "c", "gb": null, "text": "c (7.35) \u2192 carbon at 128.5 ppm, 3 bonds (3J)" }, { "x": 7.35, "y": 128.1, "I": 0.5, "sign": 1, "diag": false, "a": [9], "b": [10], "ga": "c", "gb": null, "text": "c (7.35) \u2192 carbon at 128.1 ppm, 2 bonds (2J)" }, { "x": 7.35, "y": 127.5, "I": 1, "sign": 1, "diag": false, "a": [9], "b": [8, 12], "ga": "c", "gb": null, "text": "c (7.35) \u2192 carbon at 127.5 ppm, 2 bonds (2J)" }] } }, "unknown": { "name": "ethyl propanoate", "smiles": "CCOC(=O)CC", "formula": "C5H10O2", "atoms": [{ "x": 4.33, "y": 0, "el": "C", "h": 3 }, { "x": 3.46, "y": 0.5, "el": "C", "h": 2 }, { "x": 2.6, "y": 0, "el": "O", "h": 0 }, { "x": 1.73, "y": 0.5, "el": "C", "h": 0 }, { "x": 1.73, "y": 1.5, "el": "O", "h": 0 }, { "x": 0.87, "y": 0, "el": "C", "h": 2 }, { "x": 0, "y": 0.5, "el": "C", "h": 3 }], "bonds": [[0, 1, 1], [1, 2, 1], [2, 3, 1], [3, 4, 2], [3, 5, 1], [5, 6, 1]], "H": [{ "label": "c", "delta": 1.29, "n": 3, "parents": [0], "ex": false, "mult": "t" }, { "label": "a", "delta": 4.25, "n": 2, "parents": [1], "ex": false, "mult": "q" }, { "label": "b", "delta": 2.35, "n": 2, "parents": [5], "ex": false, "mult": "q" }, { "label": "d", "delta": 1.14, "n": 3, "parents": [6], "ex": false, "mult": "t" }], "J": [[0, 7, 0, 0], [7, 0, 0, 0], [0, 0, 0, 7], [0, 0, 7, 0]], "C": [{ "delta": 172.4, "members": [3], "nH": 0 }, { "delta": 61.2, "members": [1], "nH": 2 }, { "delta": 27.7, "members": [5], "nH": 2 }, { "delta": 14.2, "members": [0], "nH": 3 }, { "delta": 9.1, "members": [6], "nH": 3 }], "peaks": { "cosy": [{ "x": 1.29, "y": 1.29, "I": 1, "sign": 1, "diag": true, "a": [0], "b": [0], "ga": "c", "gb": "c", "text": "diagonal: c (1.29 ppm)" }, { "x": 4.25, "y": 4.25, "I": 1, "sign": 1, "diag": true, "a": [1], "b": [1], "ga": "a", "gb": "a", "text": "diagonal: a (4.25 ppm)" }, { "x": 2.35, "y": 2.35, "I": 1, "sign": 1, "diag": true, "a": [5], "b": [5], "ga": "b", "gb": "b", "text": "diagonal: b (2.35 ppm)" }, { "x": 1.14, "y": 1.14, "I": 1, "sign": 1, "diag": true, "a": [6], "b": [6], "ga": "d", "gb": "d", "text": "diagonal: d (1.14 ppm)" }, { "x": 1.29, "y": 4.25, "I": 0.58, "sign": 1, "diag": false, "a": [0], "b": [1], "ga": "c", "gb": "a", "text": "c \u2194 a: coupled, J \u2248 7.0 Hz" }, { "x": 4.25, "y": 1.29, "I": 0.58, "sign": 1, "diag": false, "a": [1], "b": [0], "ga": "a", "gb": "c", "text": "c \u2194 a: coupled, J \u2248 7.0 Hz" }, { "x": 2.35, "y": 1.14, "I": 0.58, "sign": 1, "diag": false, "a": [5], "b": [6], "ga": "b", "gb": "d", "text": "b \u2194 d: coupled, J \u2248 7.0 Hz" }, { "x": 1.14, "y": 2.35, "I": 0.58, "sign": 1, "diag": false, "a": [6], "b": [5], "ga": "d", "gb": "b", "text": "b \u2194 d: coupled, J \u2248 7.0 Hz" }], "hsqc": [{ "x": 1.29, "y": 14.2, "I": 1, "sign": 1, "diag": false, "a": [0], "b": [0], "ga": "c", "gb": null, "text": "c (1.29) on a CH3 carbon at 14.2 ppm" }, { "x": 4.25, "y": 61.2, "I": 1, "sign": -1, "diag": false, "a": [1], "b": [1], "ga": "a", "gb": null, "text": "a (4.25) on a CH2 carbon at 61.2 ppm (CH\u2082: negative)" }, { "x": 2.35, "y": 27.7, "I": 1, "sign": -1, "diag": false, "a": [5], "b": [5], "ga": "b", "gb": null, "text": "b (2.35) on a CH2 carbon at 27.7 ppm (CH\u2082: negative)" }, { "x": 1.14, "y": 9.1, "I": 1, "sign": 1, "diag": false, "a": [6], "b": [6], "ga": "d", "gb": null, "text": "d (1.14) on a CH3 carbon at 9.1 ppm" }], "hmbc": [{ "x": 1.29, "y": 61.2, "I": 0.5, "sign": 1, "diag": false, "a": [0], "b": [1], "ga": "c", "gb": null, "text": "c (1.29) \u2192 carbon at 61.2 ppm, 2 bonds (2J)" }, { "x": 4.25, "y": 172.4, "I": 1, "sign": 1, "diag": false, "a": [1], "b": [3], "ga": "a", "gb": null, "text": "a (4.25) \u2192 carbon at 172.4 ppm, 3 bonds (3J)" }, { "x": 4.25, "y": 14.2, "I": 0.5, "sign": 1, "diag": false, "a": [1], "b": [0], "ga": "a", "gb": null, "text": "a (4.25) \u2192 carbon at 14.2 ppm, 2 bonds (2J)" }, { "x": 2.35, "y": 172.4, "I": 0.5, "sign": 1, "diag": false, "a": [5], "b": [3], "ga": "b", "gb": null, "text": "b (2.35) \u2192 carbon at 172.4 ppm, 2 bonds (2J)" }, { "x": 2.35, "y": 9.1, "I": 0.5, "sign": 1, "diag": false, "a": [5], "b": [6], "ga": "b", "gb": null, "text": "b (2.35) \u2192 carbon at 9.1 ppm, 2 bonds (2J)" }, { "x": 1.14, "y": 172.4, "I": 1, "sign": 1, "diag": false, "a": [6], "b": [3], "ga": "d", "gb": null, "text": "d (1.14) \u2192 carbon at 172.4 ppm, 3 bonds (3J)" }, { "x": 1.14, "y": 27.7, "I": 0.5, "sign": 1, "diag": false, "a": [6], "b": [5], "ga": "d", "gb": null, "text": "d (1.14) \u2192 carbon at 27.7 ppm, 2 bonds (2J)" }] } } };

  // nmr/js/lessons.js
  {
    let plot = function(svg, { a, b, series, label, ymax, yscale = 1, mt = 22, mb = 34, ml = 14, mr = 14, extraPts = [] }) {
      const W = svg.clientWidth, H = svg.clientHeight;
      const col = C();
      const lo = Math.min(a, b), hi = Math.max(a, b);
      const n = Math.max(300, Math.round(W * 1.5));
      let xs = [];
      for (let i = 0; i <= n; i++) xs.push(lo + (hi - lo) * i / n);
      for (const s2 of series) if (s2.f) {
        for (const f of s2.f) if (f > lo && f < hi) {
          xs.push(f);
          if (s2.fwhm) for (const k of [-2, -1, -0.5, -0.25, 0.25, 0.5, 1, 2]) xs.push(f + k * s2.fwhm);
        }
      }
      for (const p of extraPts) if (p > lo && p < hi) xs.push(p);
      xs.sort((p, q) => p - q);
      const ys = series.map((s2) => {
        const y = s2.fn ? Float64Array.from(s2.fn(xs)) : lineshape(xs, s2.f, s2.w, s2.fwhm);
        if (s2.noise) for (let i = 0; i < y.length; i++) y[i] += s2.noise * gaussAt(xs[i]);
        return y;
      });
      let ym = ymax;
      if (!ym) {
        ym = 1e-12;
        ys.forEach((y, k) => {
          if (!series[k].noScale) for (const v of y) ym = Math.max(ym, v);
        });
        ym *= 1.08 * yscale;
      }
      const X = (v) => ml + (v - a) / (b - a) * (W - ml - mr);
      const Y = (v) => H - mb - Math.min(v, ym * 1.05) / ym * (H - mt - mb);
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
        const d = Array.from(xs, (x, i) => (i ? "L" : "M") + X(x).toFixed(1) + "," + Y(y[i]).toFixed(1)).join("");
        s += `<path d="${d}" fill="none" stroke="${sr.color || col.ink}" stroke-width="${sr.width || 1.4}"${sr.dash ? ` stroke-dasharray="${sr.dash}"` : ""}/>`;
      });
      return { s, X, Y, W, H, xs, ys, ym, mt, mb, col };
    };
    const $ = (id) => document.getElementById(id);
    const css = (n) => getComputedStyle(document.documentElement).getPropertyValue(n).trim() || "#000";
    const C = () => ({ ink: css("--ink"), mute: css("--mute"), rule: css("--rule"), blue: css("--blue"), coral: css("--coral"), ref: css("--ref"), bg: css("--bg"), panel: css("--panel"), good: css("--good") });
    const fx = (v, d = 1) => Number(v).toFixed(d);
    const niceStep = (raw) => {
      const p = 10 ** Math.floor(Math.log10(raw));
      const f = raw / p;
      return (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * p;
    };
    const reduced = matchMedia("(prefers-reduced-motion: reduce)").matches;
    let seed = 7;
    const rnd = () => (seed = seed * 16807 % 2147483647) / 2147483647;
    const gaussAt = (x) => {
      let s = Math.floor(Math.abs(x * 1e4 + 1)) % 2147483647 || 1;
      const r = () => (s = s * 16807 % 2147483647) / 2147483647;
      r();
      return Math.sqrt(-2 * Math.log(r() + 1e-12)) * Math.cos(2 * Math.PI * r());
    };
    const ro = new ResizeObserver((es) => es.forEach((e) => e.target._draw && e.target._draw()));
    const bindFig = (id, fn) => {
      const svg = $(id);
      svg._draw = () => {
        if (svg.clientWidth) fn(svg);
      };
      ro.observe(svg);
      return svg._draw;
    };
    const onInput = (ids, fn) => ids.forEach((id) => {
      const el = typeof id === "string" ? $(id) : id;
      el.addEventListener("input", fn);
      el.addEventListener("change", fn);
    });
    const radio = (name) => document.querySelector(`input[name=${name}]:checked`).value;
    const peakLabels = (r, items) => items.map((it) => `<text x="${r.X(it.x)}" y="${Math.max(14, it.y ?? 14)}" text-anchor="middle" font-size="${it.size || 12}" font-weight="${it.bold ? 700 : 500}" fill="${it.color}" paint-order="stroke" stroke="${r.col.bg}" stroke-width="3">${it.t}</text>`).join("");
    {
      const ISO = { "\xB9H": [42.577, 0.5], "\xB2H": [6.536, 1], "\xB9\xB3C": [10.708, 0.5], "\xB9\u2075N": [-4.316, 0.5], "\xB9\u2079F": [40.078, 0.5], "\xB3\xB9P": [17.235, 0.5], "\xB9\xB9B": [13.663, 1.5] };
      $("l1iso").innerHTML = Object.keys(ISO).map((k) => `<option>${k}</option>`).join("");
      let phase = 0, last = 0, nuNow = 400, dir = 1;
      const draw = bindFig("f1", (svg) => {
        const W = svg.clientWidth, H = svg.clientHeight, col = C();
        const [g, I] = ISO[$("l1iso").value];
        const B = +$("l1b").value;
        nuNow = Math.abs(g * B);
        dir = Math.sign(g);
        $("l1bv").textContent = `${fx(B)} T`;
        $("l1nu").textContent = `${fx(nuNow, 1)} MHz`;
        const exc = 6626e-37 * nuNow * 1e6 / ((2 * I + 1) * 1381e-26 * 298) * 1e6;
        $("l1pop").textContent = `\xB7 about ${exc < 10 ? fx(exc, 1) : Math.round(exc)} extra nuclei per million in the ${I > 0.5 ? "lowest level compared with the next one" : "lower level"} (25 \xB0C)`;
        const cx = W * 0.3, cy = H * 0.55, R = Math.min(W * 0.18, H * 0.3), h = R * 1.3;
        let s = `<defs><marker id="ah1" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" orient="auto"><path d="M0,0L10,5L0,10z" fill="${col.ink}"/></marker><marker id="ah2" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="8" markerHeight="8" orient="auto"><path d="M0,0L10,5L0,10z" fill="${col.blue}"/></marker></defs>`;
        s += `<line x1="${cx}" y1="${cy + h * 0.55}" x2="${cx}" y2="${cy - h * 1.15}" stroke="${col.ink}" stroke-width="1.5" marker-end="url(#ah1)"/><text x="${cx + 8}" y="${cy - h * 1.1}" font-size="14" fill="${col.ink}">B\u2080</text>`;
        s += `<ellipse cx="${cx}" cy="${cy - h}" rx="${R}" ry="${R * 0.28}" fill="none" stroke="${col.mute}" stroke-dasharray="4 4"/>`;
        s += `<line x1="${cx}" y1="${cy}" x2="${cx - R}" y2="${cy - h}" stroke="${col.rule}"/><line x1="${cx}" y1="${cy}" x2="${cx + R}" y2="${cy - h}" stroke="${col.rule}"/>`;
        s += `<line id="l1vec" x1="${cx}" y1="${cy}" x2="${cx + R}" y2="${cy - h}" stroke="${col.blue}" stroke-width="3" marker-end="url(#ah2)"/><circle cx="${cx}" cy="${cy}" r="9" fill="${col.blue}"/>`;
        s += `<text x="${cx}" y="${H - 8}" text-anchor="middle" font-size="12" fill="${col.mute}">precession at ${fx(nuNow, 1)} MHz (drawn ~10\u2078\xD7 slower)</text>`;
        const x0 = W * 0.58, x1 = W - 20, levels = Math.round(2 * I) + 1;
        const gap = Math.min((H - 70) / Math.max(levels - 1, 1), 18 + nuNow / 1300 * 160 / Math.max(levels - 1, 1));
        const top = H / 2 - gap * (levels - 1) / 2;
        s += `<text x="${(x0 + x1) / 2}" y="18" text-anchor="middle" font-size="13" fill="${col.ink}">energy levels (2I + 1 = ${levels})</text>`;
        for (let k = 0; k < levels; k++) {
          const m = g > 0 ? -I + k : I - k, y = top + k * gap;
          s += `<line x1="${x0}" x2="${x1 - 40}" y1="${y}" y2="${y}" stroke="${col.ink}" stroke-width="2.5"/><text x="${x1 - 34}" y="${y + 4}" font-size="12" fill="${col.mute}">m = ${m > 0 ? "+" : ""}${fmtSpin(Math.abs(m)) === "0" ? "0" : (m < 0 ? "\u2212" : "") + fmtSpin(Math.abs(m))}</text>`;
        }
        if (levels > 1) s += `<line x1="${x0 + 18}" x2="${x0 + 18}" y1="${top + 3}" y2="${top + gap - 3}" stroke="${col.blue}" stroke-width="1.5" marker-end="url(#ah2)"/><text x="${x0 + 26}" y="${top + gap / 2 + 4}" font-size="12" fill="${col.blue}">\u0394E = h\u03BD</text>`;
        svg.innerHTML = s;
        svg._geo = { cx, cy, R, h };
      });
      onInput(["l1iso", "l1b"], draw);
      const tick = (t) => {
        const svg = $("f1"), v = $("l1vec");
        if (v && svg._geo && !reduced) {
          phase += dir * ((t - last) / 1e3) * (nuNow / 100) * 2.2;
          const { cx, cy, R, h } = svg._geo;
          v.setAttribute("x2", cx + R * Math.cos(phase));
          v.setAttribute("y2", cy - h + R * 0.28 * Math.sin(phase));
        }
        last = t;
        requestAnimationFrame(tick);
      };
      requestAnimationFrame(tick);
    }
    {
      const PEAKS = [[4.12, 2, "OCH\u2082"], [2.05, 3, "C(O)CH\u2083"], [1.26, 3, "CH\u2083"]];
      const REG = [[0.8, 1.8, "alkyl"], [1.9, 2.8, "by C=O, Ar"], [3.2, 4.5, "next to O"], [5, 6, "alkene"], [7, 8, "aromatic"], [9.3, 10.3, "aldehyde"], [12, 14, "COOH"]];
      const draw = bindFig("f2", (svg) => {
        const mhz = +$("l2mhz").value, d = +$("l2d").value, u = radio("l2u");
        $("l2mhzv").textContent = `${mhz} MHz`;
        $("l2dv").textContent = `${fx(d, 2)} ppm`;
        const hz = u === "Hz";
        const k = hz ? mhz : 1;
        const f = [...PEAKS.map((p) => p[0] * k), 0];
        const w = [...PEAKS.map((p) => p[1]), 0.8];
        const fw = hz ? 3 : 3 / mhz;
        const series = [{ f, w, fwhm: fw }, { f: [d * k], w: [1.5], fwhm: fw, color: C().coral, width: 2 }];
        const r = plot(svg, { a: hz ? 5e3 : 14.5, b: hz ? 0 : -0.5, series, label: hz ? "frequency from TMS (Hz)" : "\u03B4 (ppm)", mb: hz ? 34 : 58 });
        let s = r.s;
        if (!hz) {
          REG.forEach(([a, b, t], i) => {
            const x0 = r.X(b), x1 = r.X(a), y = r.H - 32 + i % 2 * 13;
            s += `<rect x="${x0}" y="${y - 9}" width="${x1 - x0}" height="11" fill="${r.col.blue}" opacity="0.13"/><text x="${(x0 + x1) / 2}" y="${y}" text-anchor="middle" font-size="10.5" fill="${r.col.mute}">${t}</text>`;
          });
        }
        s += peakLabels(r, [...PEAKS.map((p) => ({ x: p[0] * k, t: p[2], color: r.col.mute })), { x: 0, t: "TMS", color: r.col.mute, y: r.Y(0.8 / fw / Math.PI * 2) - 8 }, { x: d * k, t: "your proton", color: r.col.coral, bold: true, y: 30 }].map((it) => ({ ...it, y: it.y ?? Math.max(30, r.Y(2 / fw / Math.PI * (it.t === "OCH\u2082" ? 2 : 3) * 0.5) - (it.t === "C(O)CH\u2083" ? 26 : 8)) })));
        if (hz && d * mhz > 5e3) s += `<text x="${r.X(5e3) + 4}" y="40" font-size="12" fill="${r.col.coral}">\u2190 your proton is off the scale (${Math.round(d * mhz)} Hz)</text>`;
        svg.innerHTML = s;
        const reg = REG.find(([a, b]) => d >= a - 0.1 && d <= b + 0.1);
        $("l2read").innerHTML = `Your proton: <b>${fx(d, 2)} ppm</b> = <b>${Math.round(d * mhz)} Hz</b> from TMS at ${mhz} MHz${reg ? ` \xB7 typical of <b>${reg[2]}</b>` : ""}. The CH\u2083 peaks are ${fx(2.05 - 1.26, 2)} ppm = ${Math.round((2.05 - 1.26) * mhz)} Hz apart.`;
      });
      onInput(["l2mhz", "l2d", ...document.querySelectorAll("input[name=l2u]")], draw);
    }
    {
      const MOLS = { "ethyl acetate": [[4.12, 2, "OCH\u2082"], [2.05, 3, "CH\u2083CO"], [1.26, 3, "CH\u2083"]], "tert-butyl methyl ether": [[3.22, 3, "OCH\u2083"], [1.19, 9, "C(CH\u2083)\u2083"]], toluene: [[7.2, 5, "ArH"], [2.36, 3, "CH\u2083"]], ethanol: [[3.69, 2, "CH\u2082"], [2.61, 1, "OH"], [1.22, 3, "CH\u2083"]], "p-xylene": [[7.05, 4, "ArH"], [2.3, 6, "CH\u2083"]] };
      $("l3mol").innerHTML = Object.keys(MOLS).map((k) => `<option>${k}</option>`).join("");
      const fillPk = () => {
        $("l3pk").innerHTML = MOLS[$("l3mol").value].map((p, i) => `<option value="${i}">${p[2]} (${p[0]})</option>`).join("");
      };
      fillPk();
      const draw = bindFig("f3", (svg) => {
        const pk = MOLS[$("l3mol").value], sel = +$("l3pk").value || 0, wsel = +$("l3w").value;
        $("l3wv").textContent = `${wsel} Hz`;
        const mhz = 400, col = C();
        const hi = Math.max(...pk.map((p) => p[0])) + 0.7, lo = Math.min(...pk.map((p) => p[0])) - 0.7;
        const series = pk.map((p, i) => ({ f: [p[0]], w: [p[1]], fwhm: (i === sel ? wsel : 2) / mhz, noScale: false }));
        const sum = { fn: (xs) => {
          const y = new Float64Array(xs.length);
          series.forEach((s2) => lineshape(xs, s2.f, s2.w, s2.fwhm).forEach((v, i) => {
            y[i] += v;
          }));
          return y;
        } };
        const ymax = Math.max(...pk.map((p) => p[1])) / (Math.PI * (1 / mhz)) * 1.1;
        const r = plot(svg, { a: hi, b: lo, series: [{ ...sum, color: col.ink }], label: "\u03B4 (ppm) \xB7 400 MHz", ymax, mb: 46 });
        const srt = [...pk].sort((p, q) => q[0] - p[0]);
        const regs = srt.map((p, i) => {
          const half = 0.15 + 8 * (p === pk[sel] ? wsel : 2) / mhz;
          let a = p[0] + half, b = p[0] - half;
          if (i > 0) a = Math.min(a, (p[0] + srt[i - 1][0]) / 2);
          if (i < srt.length - 1) b = Math.max(b, (p[0] + srt[i + 1][0]) / 2);
          const gx = [];
          for (let k = 0; k <= 800; k++) gx.push(a - (a - b) * k / 800);
          const gy = sum.fn(gx);
          const pts = [[gx[0], 0]];
          let acc = 0;
          for (let k = 1; k < gx.length; k++) {
            acc += 0.5 * (gy[k] + gy[k - 1]) * (gx[k - 1] - gx[k]);
            pts.push([gx[k], acc]);
          }
          return { p, a, b, pts, area: acc };
        });
        const unit = regs.find((g) => g.p === srt[srt.length - 1]).area / srt[srt.length - 1][1];
        const maxA = Math.max(...regs.map((g) => g.area));
        const IY = (v) => r.H - r.mb - 6 - v / maxA * (r.H - r.mt - r.mb) * 0.55;
        const RED = "#d62828";
        let s = r.s;
        for (const g of regs) {
          s += `<path d="${g.pts.map(([x, v], i) => (i ? "L" : "M") + r.X(x).toFixed(1) + "," + IY(v).toFixed(1)).join("")}" fill="none" stroke="${RED}" stroke-width="1.6"/>`;
          const x0 = r.X(g.a), x1 = r.X(g.b);
          s += `<path d="M${x0},${r.H - r.mb + 20}v4H${x1}v-4" fill="none" stroke="${RED}" stroke-width="0.9"/>`;
          s += `<text x="${(x0 + x1) / 2}" y="${IY(g.area) - 6}" text-anchor="middle" font-size="12" font-weight="700" fill="${RED}" paint-order="stroke" stroke="${col.bg}" stroke-width="3">\u222B ${fx(g.area / unit, 2)}</text>`;
        }
        s += peakLabels(r, pk.map((p) => ({ x: p[0], t: `${p[2]} \xB7 ${p[1]}H`, color: col.mute, y: Math.max(16, r.Y(p[1] / (Math.PI * ((p === pk[sel] ? wsel : 2) / 400 / 2))) - 8) })));
        svg.innerHTML = s;
      });
      $("l3mol").addEventListener("change", () => {
        fillPk();
        draw();
      });
      onInput(["l3pk", "l3w"], draw);
    }
    {
      $("l4pas").innerHTML = Array.from({ length: 7 }, (_, n) => `<div data-row="${n}">${Array.from({ length: n + 1 }, (_2, k) => binom(n, k)).join("&nbsp;&nbsp;&nbsp;")}</div>`).join("");
      const draw = bindFig("f4", (svg) => {
        const n = Math.max(0, Math.min(6, +$("l4n").value | 0)), J = +$("l4j").value, col = C();
        $("l4jv").textContent = `${fx(J)} Hz`;
        const pat = spinPattern(n);
        const f = pat.m.map((m) => m * J), w = pat.w;
        const half = n * J / 2 + 12;
        const r = plot(svg, { a: half, b: -half, series: [{ f, w, fwhm: 0.8 }], label: "Hz from the centre", mt: 150 });
        let s = r.s;
        const spacing = Math.abs(r.X(J) - r.X(0));
        pat.m.forEach((m, i) => {
          const k = i, cnt = binom(n, k), x = r.X(f[i]);
          s += `<text x="${x}" y="${r.Y(w[i] / (Math.PI * 0.4)) - 6}" text-anchor="middle" font-size="12" font-weight="700" fill="${col.blue}">${cnt}</text>`;
          if (n <= 4 && spacing > 34) {
            const combos = [];
            for (let b = 0; b < 2 ** n; b++) {
              const ones = b.toString(2).split("").filter((c) => c === "1").length;
              if (ones === k) combos.push(Array.from({ length: n }, (_, q) => b >> n - 1 - q & 1 ? "\u2193" : "\u2191").join(""));
            }
            combos.forEach((c, j) => {
              s += `<text x="${x}" y="${16 + j * 15}" text-anchor="middle" font-size="13" fill="${col.coral}">${c}</text>`;
            });
          }
        });
        if (n > 4 || spacing <= 34) s += `<text x="${r.W / 2}" y="20" text-anchor="middle" font-size="12" fill="${col.mute}">${n > 4 ? "too many arrangements to draw: the numbers count them" : "spread the lines (raise J) to see the arrangements"}</text>`;
        if (n === 0) s += `<text x="${r.W / 2}" y="20" text-anchor="middle" font-size="12" fill="${col.mute}">no neighbours: a singlet</text>`;
        svg.innerHTML = s;
        const names = ["singlet", "doublet", "triplet", "quartet", "quintet", "sextet", "septet"];
        $("l4name").innerHTML = `<b>${names[n]}</b> \xB7 ${pat.counts ? pat.counts.join(" : ") : "1"}`;
        document.querySelectorAll("#l4pas div").forEach((d) => d.classList.toggle("on", +d.dataset.row === n));
      });
      onInput(["l4n", "l4j"], draw);
    }
    {
      const draw = bindFig("f5", (svg) => {
        const n1 = +$("l5n1").value | 0, n2 = +$("l5n2").value | 0, J1 = +$("l5j1").value, J2 = +$("l5j2").value, col = C();
        $("l5j1v").textContent = `${fx(J1)} Hz`;
        $("l5j2v").textContent = `${fx(J2)} Hz`;
        const cs = [{ n: n1, J: J1, I: 0.5 }, { n: n2, J: J2, I: 0.5 }];
        const r0 = multiplet(0, cs);
        const half = (n1 * J1 + n2 * J2) / 2 + 10;
        const r = plot(svg, { a: half, b: -half, series: [{ f: r0.f, w: r0.w, fwhm: 0.6 }], label: "Hz from the centre", mt: 150 });
        let s = r.s;
        const order = $("l5ord").checked ? [cs[1], cs[0]] : cs;
        const colors = $("l5ord").checked ? [col.coral, col.blue] : [col.blue, col.coral];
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
          s += `<text x="${r.W - 6}" y="${y1}" text-anchor="end" font-size="12" fill="${colors[k]}" paint-order="stroke" stroke="${col.bg}" stroke-width="3">J${order[k] === cs[0] ? "\u2081" : "\u2082"} = ${fx(c.J)} Hz (n = ${c.n})</text>`;
          nodes = next;
        });
        svg.innerHTML = s;
        const nm = multipletName(cs);
        $("l5name").innerHTML = `<b>${nm.name}</b> (${nm.short}) \xB7 ${r0.f.length} distinct line${r0.f.length === 1 ? "" : "s"}`;
      });
      onInput(["l5n1", "l5n2", "l5j1", "l5j2", "l5ord"], draw);
    }
    {
      $("l6i").innerHTML = Array.from({ length: 14 }, (_, k) => (k + 1) / 2).map((I) => `<option value="${I}"${I === 1 ? " selected" : ""}>${fmtSpin(I)}</option>`).join("");
      const PRE = [["\xB9\xB3C of CDCl\u2083 (C\u2013D)", 1, 1, 32], ["DMSO-d\u2085 residual (CHD\u2082)", 2, 1, 1.9], ["\xB9H of NH\u2084\u207A (\xB9\u2074N)", 1, 1, 52], ["\xB9H of BH\u2084\u207B (\xB9\xB9B)", 1, 1.5, 81], ["\xB9H of HD", 1, 1, 43]];
      $("l6pre").innerHTML = PRE.map((p, i) => `<button class="chip" data-p="${i}">${p[0]}</button>`).join("");
      const draw = bindFig("f6", (svg) => {
        const n = +$("l6n").value | 0, I = +$("l6i").value, J = +$("l6j").value;
        $("l6jv").textContent = `${fx(J)} Hz`;
        const pat = spinPattern(n, I);
        const half = n * I * J + Math.max(6, J);
        const r = plot(svg, { a: half, b: -half, series: [{ f: pat.m.map((m) => m * J), w: pat.w, fwhm: Math.max(0.4, J / 25) }], label: "Hz from the centre" });
        svg.innerHTML = r.s;
        const nm = multipletName([{ n, I, J }]);
        $("l6name").innerHTML = `2nI + 1 = <b>${Math.round(2 * n * I) + 1}</b> lines \xB7 ${nm.name} \xB7 intensities ${pat.counts ? pat.counts.join(" : ") : "1"}`;
      });
      $("l6pre").addEventListener("click", (e) => {
        const b = e.target.closest("[data-p]");
        if (!b) return;
        const p = PRE[+b.dataset.p];
        $("l6n").value = p[1];
        $("l6i").value = p[2];
        $("l6j").value = p[3];
        draw();
      });
      onInput(["l6n", "l6i", "l6j"], draw);
    }
    {
      const ISO = { "\xB9\u2079\u2075Pt (33.8 %)": [[0.5, 33.832, 1]], "\xB9\xB3C (1.07 %)": [[0.5, 1.07, 1]], "\xB2\u2079Si (4.68 %)": [[0.5, 4.6832, 1]], "\xB9\u2078\xB3W (14.3 %)": [[0.5, 14.31, 1]], "\u2077\u2077Se (7.63 %)": [[0.5, 7.63, 1]], "Sn: \xB9\xB9\u2077Sn 7.68 % + \xB9\xB9\u2079Sn 8.59 %": [[0.5, 7.68, 1], [0.5, 8.59, 1.0465]], "\xB9\u2070\xB3Rh (100 %)": [[0.5, 100, 1]] };
      const DEFJ = { "\xB9\u2079\u2075Pt (33.8 %)": 60, "\xB9\xB3C (1.07 %)": 150, "\xB2\u2079Si (4.68 %)": 7, "\xB9\u2078\xB3W (14.3 %)": 10, "\u2077\u2077Se (7.63 %)": 15, "Sn: \xB9\xB9\u2077Sn 7.68 % + \xB9\xB9\u2079Sn 8.59 %": 50, "\xB9\u2070\xB3Rh (100 %)": 20 };
      $("l7iso").innerHTML = Object.keys(ISO).map((k) => `<option>${k}</option>`).join("");
      const setIso = () => {
        const k = $("l7iso").value;
        $("l7p").value = ISO[k].reduce((s2, x) => s2 + x[1], 0);
        $("l7j").value = DEFJ[k];
      };
      const draw = bindFig("f7", (svg) => {
        const k = $("l7iso").value, ptot = +$("l7p").value / 100, J = +$("l7j").value, n = +$("l7n").value | 0, mJ = +$("l7m").value, col = C();
        $("l7pv").textContent = `${fx(ptot * 100, 1)} %`;
        $("l7jv").textContent = `${J} Hz`;
        $("l7mv").textContent = `${fx(mJ)} Hz`;
        const nat = ISO[k].reduce((s2, x) => s2 + x[1], 0) / 100;
        const isotopes = ISO[k].map(([I, p, r2]) => ({ I, p: Math.min(1, p / 100 / nat * ptot), J: J * r2 }));
        const cs = [{ n: 1, J: mJ, I: 0.5, off: !mJ }, { n, isotopes }];
        const res = multiplet(0, cs);
        const main = multiplet(0, [cs[0]]);
        const half = n * J * 1.05 / 2 + mJ + 25;
        const fw = Math.max(0.8, half / 400);
        const share = 1 - (1 - ptot) ** n;
        const r = plot(svg, { a: half, b: -half, series: [{ f: res.f, w: res.w, fwhm: fw }], label: "Hz from the centre" });
        let s = r.s;
        res.f.forEach((f, i) => {
          if (!main.f.some((m) => Math.abs(m - f) < 1e-6) && res.w[i] > 1e-4) s += `<path d="M${r.X(f) - 5},${r.H - r.mb + 9}l5,-7l5,7z" fill="${col.coral}"/>`;
        });
        svg.innerHTML = s;
        $("l7read").innerHTML = `Satellites (marked \u25B2): <b>${fx(share * 100, 1)} %</b> of the signal; main peak: ${fx((1 - share) * 100, 1)} %.`;
      });
      $("l7iso").addEventListener("change", () => {
        setIso();
        draw();
      });
      onInput(["l7p", "l7j", "l7n", "l7m"], draw);
    }
    {
      const NUC = { "\xB9\u2074N (I = 1)": 1, "\xB9\xB9B (I = 3/2)": 1.5, "\xB3\u2075Cl (I = 3/2)": 1.5, "\xB9\u2077O (I = 5/2)": 2.5 };
      $("l8i").innerHTML = Object.keys(NUC).map((k) => `<option>${k}</option>`).join("");
      const draw = bindFig("f8", (svg) => {
        const I = NUC[$("l8i").value], J = +$("l8j").value, k = 10 ** +$("l8k").value, dec = $("l8dec").checked;
        $("l8jv").textContent = `${J} Hz`;
        $("l8kv").textContent = `${k < 10 ? fx(k, 1) : Math.round(k).toLocaleString()} s\u207B\xB9`;
        const half = I * J + 40;
        const series = dec ? [{ f: [0], w: [1], fwhm: 1.5 }] : [{ fn: (xs) => exchangeSpectrum(xs, 0, I, J, k, 1.5) }];
        const r = plot(svg, { a: half, b: -half, series, label: "Hz from the centre" });
        svg.innerHTML = r.s;
        const ratio = k / (2 * Math.PI * J);
        $("l8read").innerHTML = dec ? "Decoupled: the coupled nucleus flips so fast that only its average is seen, so one line." : `k / 2\u03C0J = <b>${ratio < 0.1 ? ratio.toExponential(1) : fx(ratio, 2)}</b> \xB7 ${ratio < 0.05 ? "slow: a sharp multiplet" : ratio < 0.2 ? "intermediate: the lines broaden" : ratio < 5 ? "near coalescence: the lines merge" : "fast: collapsed to one line (self-decoupled)"}`;
      });
      onInput(["l8i", "l8j", "l8k", "l8dec"], draw);
    }
    {
      const draw = bindFig("f9", (svg) => {
        const mode = radio("l9m"), mhz = +$("l9mhz").value, w = +$("l9w").value, nz = +$("l9n").value;
        $("l9mhzv").textContent = `${mhz} MHz`;
        $("l9wv").textContent = `${fx(w)} Hz`;
        const sep = mode === "J" ? 1.5 : 0.01 * mhz;
        const f = [-sep / 2, sep / 2], wt = [1, 1];
        const half = sep / 2 + 5 * w + 4;
        const peak = 2 / (Math.PI * w);
        const r = plot(svg, { a: half, b: -half, series: [{ f, w: wt, fwhm: w, noise: nz / 100 * peak }], label: "Hz from the centre", ymax: peak * 1.25 * 1.08 + nz / 100 * peak * 2 });
        svg.innerHTML = r.s;
        const yC = lineshape([0], f, wt, w)[0], yP = lineshape([sep / 2], f, wt, w)[0];
        const dip = yC / yP;
        const ok = dip < 0.92 && nz / 100 * 2 < (1 - dip) * 1.5;
        $("l9read").innerHTML = `Separation <b>${fx(sep, 2)} Hz</b> vs line width ${fx(w)} Hz \xB7 centre dip ${fx(dip * 100, 0)} % of the peaks \xB7 <span class="${ok ? "ok" : "bad"}">${ok ? "resolved" : "not resolved"}</span>`;
      });
      onInput(["l9mhz", "l9w", "l9n", ...document.querySelectorAll("input[name=l9m]")], draw);
    }
    {
      const draw = bindFig("f10", (svg) => {
        const [nA, nB] = $("l10s").value.split(",").map(Number), dd = +$("l10d").value, J = +$("l10j").value, mhz = +$("l10mhz").value, col = C();
        $("l10dv").textContent = `${fx(dd, 3)} ppm`;
        $("l10jv").textContent = `${fx(J)} Hz`;
        $("l10mhzv").textContent = `${mhz} MHz`;
        const dnu = dd * mhz;
        const groups = [{ nu: dnu / 2, n: nA }, { nu: -dnu / 2, n: nB }];
        const Jm = [[0, J], [J, 0]];
        const q = simulate(groups, Jm), fo = simulate(groups, Jm, { mode: "first" });
        const half = dnu / 2 + (nA + nB) * J / 2 + 10;
        const r = plot(svg, { a: half, b: -half, series: [{ f: fo.freq, w: fo.inten, fwhm: 0.7, color: col.mute, dash: "4 3", width: 1.1 }, { f: q.freq, w: q.inten, fwhm: 0.7, color: col.ink, width: 1.5 }], label: "Hz from the centre" });
        const L = (n) => n === 1 ? "" : String.fromCharCode(8320 + n);
        const ratio = J ? dnu / J : Infinity;
        const name = ratio > 5 ? `A${L(nA)}X${L(nB)}` : `A${L(nA)}B${L(nB)}`;
        svg.innerHTML = r.s + peakLabels(r, [{ x: dnu / 2, t: "A", color: col.blue, bold: true, y: 16 }, { x: -dnu / 2, t: ratio > 5 ? "X" : "B", color: col.coral, bold: true, y: 16 }]);
        $("l10read").innerHTML = `\u0394\u03BD = ${fx(dnu, 1)} Hz \xB7 \u0394\u03BD/J = <b>${J ? fx(ratio, 1) : "\u221E"}</b> \xB7 <b>${name}</b> \xB7 ${ratio > 5 ? "close to first order" : ratio > 2 ? "roofing visible" : "strongly second order"}. Solid: full simulation; dashed: n + 1 rule.`;
      });
      onInput(["l10s", "l10d", "l10j", "l10mhz"], draw);
    }
    {
      const MHZ = 400, SOLV = "CDCl3";
      const CMP = { groups: [{ d: 8.03, n: 2 }, { d: 7.55, n: 1 }, { d: 7.43, n: 2 }, { d: 3.91, n: 3 }], J: [[0, 0, 1.3, 0], [0, 0, 7.5, 0], [1.3, 7.5, 0, 0], [0, 0, 0, 0]], mw: 136.15 };
      CMP.J[0][2] = CMP.J[2][0] = 7.8;
      CMP.J[0][1] = CMP.J[1][0] = 1.3;
      const POOL = ["etoac", "acetone", "dcm", "ether", "hexane", "thf", "et3n", "acetonitrile", "acetic"];
      const cmpSim = simulate(CMP.groups.map((g) => ({ nu: g.d * MHZ, n: g.n })), CMP.J);
      let cur = null;
      const newSample = () => {
        seed = Date.now() % 1e5 + 11;
        const pool = IMPURITIES.filter((x) => POOL.includes(x.id));
        const imp = pool[Math.floor(rnd() * pool.length) % pool.length];
        if (!imp) return;
        const molpct = Math.round((1 + rnd() * 14) * 10) / 10;
        const idx = imp.groups.map((g, i) => g.at[SOLV] == null ? -1 : i).filter((i) => i >= 0);
        const groups = idx.map((i) => ({ nu: imp.groups[i].at[SOLV] * MHZ, n: Math.max(1, Math.round(imp.groups[i].n)) }));
        const J = idx.map(() => idx.map(() => 0));
        for (const [a, b, v] of imp.J || []) {
          const ia = idx.indexOf(a), ib = idx.indexOf(b);
          if (ia >= 0 && ib >= 0) J[ia][ib] = J[ib][ia] = v;
        }
        const sim = impuritySpinLines(simulate, imp, IMP_SPINS[imp.id], idx, SOLV, MHZ) || simulate(groups, J);
        cur = { imp, molpct, sim, groups: idx.map((i) => imp.groups[i]) };
        $("l11ans").value = "";
        $("l11read").textContent = "";
        draw();
      };
      const draw = bindFig("f11", (svg) => {
        if (!cur) return;
        const col = C(), k = cur.molpct / 100, sv = SOLVENTS[SOLV];
        const f = [...cmpSim.freq, ...cur.sim.freq, 0, sv.residual[0].delta * MHZ, sv.water * MHZ].map((x) => x / MHZ);
        const w = [...cmpSim.inten, ...cur.sim.inten.map((x) => x * k), 0.4, 0.3, 0.5];
        const r = plot(svg, { a: 8.6, b: -0.4, series: [{ f, w, fwhm: 1.2 / MHZ }], yscale: 0.3, label: "\u03B4 (ppm) \xB7 400 MHz \xB7 CDCl\u2083 \xB7 OCH\u2083 peak off scale", mb: 64, mt: $("l11lab").checked ? 84 : 56 });
        let s = r.s;
        const items = [...CMP.groups.map((g) => ({ d: g.d, v: g.n, lab: "" })), ...cur.groups.map((g) => ({ d: g.at[SOLV], v: g.n * k, lab: cur.imp.name }))].sort((a, b) => b.d - a.d);
        const reg = [];
        for (const it of items) {
          const L = reg[reg.length - 1];
          if (L && Math.abs(r.X(L.d) - r.X(it.d)) < 30) {
            L.v += it.v;
            L.lab = L.lab || it.lab;
          } else reg.push({ ...it });
        }
        for (const g of reg) {
          const x = r.X(g.d);
          s += `<text x="${x}" y="${r.H - r.mb + 32}" text-anchor="middle" font-size="11" fill="${col.blue}">${fx(g.v, 2)}</text>`;
        }
        s += peakLabels(r, [{ x: 8.03, t: "ortho H", color: col.blue, y: 14, size: 11 }, { x: 7.55, t: "para H", color: col.blue, y: 28, size: 11 }, { x: 7.43, t: "meta H", color: col.blue, y: 42, size: 11 }, { x: 3.91, t: "OCH\u2083", color: col.blue, y: 14, size: 11 }]);
        if ($("l11lab").checked) {
          s += peakLabels(r, [...cur.groups.reduce((acc, g) => {
            const L = acc[acc.length - 1];
            if (L && Math.abs(r.X(L.x) - r.X(g.at[SOLV])) < 60) L.x = (L.x + g.at[SOLV]) / 2;
            else acc.push({ x: g.at[SOLV], t: cur.imp.name, color: col.coral, y: 58 });
            return acc;
          }, []), { x: 0, t: "TMS", color: col.mute, y: 74 }, { x: sv.residual[0].delta, t: "CHCl\u2083", color: col.mute, y: 74 }, { x: sv.water, t: "H\u2082O", color: col.mute, y: 74 }]);
        }
        s += `<text x="${r.X(8.55)}" y="${r.H - r.mb + 46}" font-size="11" fill="${col.mute}">integrals (blue), OCH\u2083 at 3.91 = 3.00</text>`;
        svg.innerHTML = s;
      });
      $("l11new").addEventListener("click", newSample);
      $("l11lab").addEventListener("change", draw);
      $("l11chk").addEventListener("click", () => {
        if (!cur) return;
        const a = parseFloat($("l11ans").value);
        const g = cur.groups.reduce((p, q) => q.n >= p.n ? q : p);
        const I = g.n * cur.molpct / 100;
        const explain = `${cur.imp.name}: its ${g.at[SOLV].toFixed(2)} ppm peak (${g.n}H) integrates to ${fx(I, 2)}, so (${fx(I, 2)} / ${g.n}) \xF7 (3.00 / 3) \xD7 100 = <b>${fx(cur.molpct, 1)} mol %</b> (\u2248 ${fx(cur.molpct / 100 * cur.imp.mw / CMP.mw * 100 / (1 + cur.molpct / 100 * cur.imp.mw / CMP.mw), 1)} wt %).`;
        if (!Number.isFinite(a)) {
          $("l11read").innerHTML = "Enter a number first.";
          return;
        }
        const ok = Math.abs(a - cur.molpct) <= Math.max(0.5, 0.1 * cur.molpct);
        $("l11read").innerHTML = `<span class="${ok ? "ok" : "bad"}">${ok ? "Correct!" : "Not quite."}</span> ${explain}`;
      });
      newSample();
    }
    {
      const MHZ = 400;
      const EX = {
        butanol: {
          title: "2-butanol",
          a: 1.62,
          b: 0.82,
          fw: 0.9,
          bonds: [[40, 100, 90, 70, "s"], [90, 70, 140, 100, "s"], [140, 100, 190, 70, "s"], [90, 70, 90, 30, "w"], [140, 100, 120, 138, "w"], [140, 100, 160, 138, "h"], [90, 70, 70, 40, "h"]],
          labels: [{ x: 28, y: 106, t: "H\u2083C", set: "e" }, { x: 204, y: 76, t: "CH\u2083", set: "a" }, { x: 90, y: 22, t: "OH" }, { x: 64, y: 36, t: "H", set: "d" }, { x: 116, y: 152, t: "H\u2090", set: "b", id: "Ha" }, { x: 166, y: 152, t: "H_b", set: "c", id: "Hb" }],
          pair: ["Ha", "Hb"],
          test: "Replace H\u2090 or H_b by Z: the two products have the same configuration at C2 but opposite configuration at C3. They are <b>diastereomers</b>, so H\u2090 and H_b are <b>diastereotopic</b>: different environments, different shifts, and they couple to each other (\xB2J \u2248 \u221213.6 Hz).",
          verdict: { a: "the CH\u2083 of the ethyl group (fast rotation makes its 3 H equivalent)", b: "H\u2090 only: diastereotopic with H_b", c: "H_b only: diastereotopic with H\u2090", d: "the CH next to OH (at 3.73 ppm, off this window)", e: "the CH\u2083 on C1" },
          split: true,
          sim(dd, eqv) {
            const m = 1.465;
            if (eqv) return { groups: [{ nu: 0.93 * MHZ, n: 3 }, { nu: m * MHZ, n: 2 }, { nu: 3.73 * MHZ, n: 1 }, { nu: 1.19 * MHZ, n: 3 }], J: [[0, 7.4, 0, 0], [7.4, 0, 6.25, 0], [0, 6.25, 0, 6.2], [0, 0, 6.2, 0]], sets: { a: [0], b: [1], c: [1], d: [2], e: [3] } };
            return {
              groups: [{ nu: 0.93 * MHZ, n: 3 }, { nu: (m + dd / 2) * MHZ, n: 1 }, { nu: (m - dd / 2) * MHZ, n: 1 }, { nu: 3.73 * MHZ, n: 1 }, { nu: 1.19 * MHZ, n: 3 }],
              J: [[0, 7.4, 7.4, 0, 0], [7.4, 0, -13.6, 5.5, 0], [7.4, -13.6, 0, 7, 0], [0, 5.5, 7, 0, 6.2], [0, 0, 0, 6.2, 0]],
              sets: { a: [0], b: [1], c: [2], d: [3], e: [4] }
            };
          }
        },
        etoac: {
          title: "ethyl acetate",
          a: 4.35,
          b: 0.95,
          fw: 0.9,
          bonds: [[30, 100, 70, 75, "s"], [70, 75, 70, 35, "d"], [70, 75, 110, 100, "s"], [110, 100, 150, 75, "s"], [150, 75, 190, 100, "s"], [150, 75, 130, 38, "w"], [150, 75, 170, 38, "h"]],
          labels: [{ x: 18, y: 106, t: "H\u2083C", set: "c" }, { x: 70, y: 27, t: "O" }, { x: 110, y: 112, t: "O" }, { x: 204, y: 106, t: "CH\u2083", set: "a" }, { x: 126, y: 30, t: "H\u2090", set: "b", id: "Ha" }, { x: 176, y: 30, t: "H_b", set: "b", id: "Hb" }],
          pair: ["Ha", "Hb"],
          test: "Replace H\u2090 or H_b by Z: the two products are mirror images. They are <b>enantiomers</b>, so H\u2090 and H_b are <b>enantiotopic</b>. In an ordinary (non-chiral) solvent they are equivalent and give one quartet.",
          verdict: { a: "the CH\u2083 of the ethyl group", b: "H\u2090 and H_b together: enantiotopic, so equivalent", c: "the acetyl CH\u2083" },
          sim() {
            return { groups: [{ nu: 1.26 * MHZ, n: 3 }, { nu: 4.12 * MHZ, n: 2 }, { nu: 2.05 * MHZ, n: 3 }], J: [[0, 7.1, 0], [7.1, 0, 0], [0, 0, 0]], sets: { a: [0], b: [1], c: [2] } };
          }
        },
        para: {
          title: "4-chloroanisole",
          a: 7.38,
          b: 6.68,
          fw: 0.6,
          ring: true,
          pair: ["HA", "HA'"],
          test: "Replace H_A or H_A\u2032 by Z: rotating the molecule by 180\xB0 turns one product into the other. They are <b>identical</b>, so H_A and H_A\u2032 are chemically equivalent (same shift). But they are <b>not magnetically equivalent</b>: H_A couples to its ortho neighbour H_B with 8.9 Hz and to H_B\u2032 (para) with only 0.3 Hz. Each H_A sees one large (ortho) coupling, so each signal looks like a <b>doublet</b> (J \u2248 8.9 Hz). Look closely and you will see small extra lines: strictly it is an AA\u2032BB\u2032 pattern, not a true doublet.",
          verdict: { A: "H_A and H_A\u2032: chemically equivalent", B: "H_B and H_B\u2032: chemically equivalent" },
          sim() {
            const A = 7.23 * MHZ, B = 6.82 * MHZ;
            return {
              groups: [{ nu: A, n: 1 }, { nu: A, n: 1 }, { nu: B, n: 1 }, { nu: B, n: 1 }],
              J: [[0, 2.6, 8.9, 0.3], [2.6, 0, 0.3, 8.9], [8.9, 0.3, 0, 3], [0.3, 8.9, 3, 0]],
              sets: { A: [0, 1], B: [2, 3] }
            };
          }
        }
      };
      {
        const cx = 110, cy = 82, R = 34, P = [...Array(6)].map((_, i) => [cx + R * Math.sin(i * Math.PI / 3), cy - R * Math.cos(i * Math.PI / 3)]);
        const b = [];
        for (let i = 0; i < 6; i++) b.push([...P[i], ...P[(i + 1) % 6], i % 2 ? "s" : "d"]);
        const out = (i, L) => [cx + (R + L) * Math.sin(i * Math.PI / 3), cy - (R + L) * Math.cos(i * Math.PI / 3)];
        b.push([...P[0], ...out(0, 18), "s"], [...P[3], ...out(3, 18), "s"]);
        EX.para.bonds = b;
        const lab = (i, t, set, id) => {
          const [x, y] = out(i, 30);
          return { x, y: y + 5, t, set, id };
        };
        EX.para.labels = [{ x: cx, y: cy - R - 24, t: "Cl" }, { x: cx, y: cy + R + 34, t: "OCH\u2083" }, lab(1, "H_A\u2032", "A", "HA'"), lab(5, "H_A", "A", "HA"), lab(2, "H_B\u2032", "B"), lab(4, "H_B", "B")];
      }
      const sub = (t) => t.replace(/_([A-Za-z])/g, '<tspan font-size="0.75em" dy="3">$1</tspan>');
      const hsub = (t) => t.replace(/_([A-Za-z])/g, "<sub>$1</sub>");
      let sel = null;
      const drawStruct = (ex, col, ox, pickZ) => {
        let s = "";
        for (const [x1, y1, x2, y2, t] of ex.bonds) {
          const X1 = x1 + ox, X2 = x2 + ox;
          if (t === "w") {
            const dx = y2 - y1, dy = -(x2 - x1), L = Math.hypot(dx, dy) || 1, k = 4 / L;
            s += `<polygon points="${X1},${y1} ${X2 + dx * k},${y2 + dy * k} ${X2 - dx * k},${y2 - dy * k}" fill="${col.ink}"/>`;
          } else if (t === "h") {
            for (let q = 1; q <= 5; q++) {
              const f = q / 6, x = X1 + (X2 - X1) * f, y = y1 + (y2 - y1) * f, dx = y2 - y1, dy = -(x2 - x1), L = Math.hypot(dx, dy), k = 4 * f / L;
              s += `<line x1="${x - dx * k}" y1="${y - dy * k}" x2="${x + dx * k}" y2="${y + dy * k}" stroke="${col.ink}" stroke-width="1.3"/>`;
            }
          } else {
            s += `<line x1="${X1}" y1="${y1}" x2="${X2}" y2="${y2}" stroke="${col.ink}" stroke-width="1.6"/>`;
            if (t === "d") {
              const dx = -(y2 - y1), dy = x2 - x1, L = Math.hypot(dx, dy), k = 5 / L;
              s += `<line x1="${X1 + dx * k}" y1="${y1 + dy * k}" x2="${X2 + dx * k}" y2="${y2 + dy * k}" stroke="${col.ink}" stroke-width="1.6"/>`;
            }
          }
        }
        for (const l of ex.labels) {
          const z = pickZ && l.id === pickZ, on = !pickZ && sel && l.set === sel;
          const t = z ? "Z" : l.t;
          s += `<text x="${l.x + ox}" y="${l.y}" text-anchor="middle" font-size="${pickZ ? 17 : 15}" font-weight="${on || z ? 700 : 500}" fill="${z ? col.coral : on ? col.blue : col.ink}" paint-order="stroke" stroke="${col.bg}" stroke-width="5"${l.set && !pickZ ? ` data-set="${l.set}" style="cursor:pointer"` : ""}>${sub(t)}</text>`;
        }
        return s;
      };
      const draw = bindFig("f12", (svg) => {
        const ex = EX[$("l12x").value], col = C(), eqv = $("l12eq").checked, dd = +$("l12d").value;
        $("l12dv").textContent = `${fx(dd, 3)} ppm`;
        $("l12dl").style.display = ex.split === true && !eqv ? "" : "none";
        $("l12eql").style.display = ex.split ? "" : "none";
        $("l12eqt").innerHTML = hsub(ex.split === "mag" ? "pretend they are magnetically equivalent" : "pretend H\u2090 and H_b are equivalent");
        const m = ex.sim(dd, eqv), q = simulate(m.groups, m.J);
        const series = [{ f: q.freq.map((x) => x / MHZ), w: q.inten, fwhm: ex.fw / MHZ, color: col.ink }];
        if (sel && m.sets[sel]) {
          const idx = q.owner.map((o, i) => m.sets[sel].includes(o) ? i : -1).filter((i) => i >= 0);
          series.push({ f: idx.map((i) => q.freq[i] / MHZ), w: idx.map((i) => q.inten[i]), fwhm: ex.fw / MHZ, color: col.blue, width: 2.2, noScale: true });
        }
        const r = plot(svg, { a: ex.a, b: ex.b, series, label: `\u03B4 (ppm) \xB7 ${MHZ} MHz`, mt: 175 });
        const W = r.W;
        let s = r.s + drawStruct(ex, col, 0, null);
        const sc = W > 640 ? 0.7 : 0.55, ow = 240 * sc, ox1 = W - 2 * ow - 4, ox2 = ox1 + ow;
        if (ox1 > 235) {
          const zl = (i) => sub(ex.labels.find((l) => l.id === ex.pair[i]).t);
          s += `<g transform="translate(${ox1},8) scale(${sc})">${drawStruct(ex, col, 0, ex.pair[0])}</g><g transform="translate(${ox2},8) scale(${sc})">${drawStruct(ex, col, 0, ex.pair[1])}</g>`;
          s += `<line x1="${ox1 - 6}" x2="${ox1 - 6}" y1="10" y2="160" stroke="${col.rule}"/>`;
          s += `<text x="${ox1 + ow / 2}" y="${8 + 160 * sc + 14}" text-anchor="middle" font-size="12" fill="${col.mute}">${zl(0)} \u2192 Z</text><text x="${ox2 + ow / 2}" y="${8 + 160 * sc + 14}" text-anchor="middle" font-size="12" fill="${col.mute}">${zl(1)} \u2192 Z</text>`;
        }
        svg.innerHTML = s;
        svg.querySelectorAll("text[data-set]").forEach((t) => t.addEventListener("click", () => {
          sel = sel === t.dataset.set ? null : t.dataset.set;
          draw();
        }));
        const v = sel ? `<b>Selected:</b> ${ex.verdict[sel]} (blue in the spectrum). ` : "Click a proton label on the left structure to highlight its signal. ";
        $("l12read").innerHTML = hsub(v + "<br>" + ex.test);
      });
      $("l12x").addEventListener("change", () => {
        sel = null;
        $("l12eq").checked = false;
        draw();
      });
      onInput(["l12eq", "l12d"], draw);
    }
    {
      const rad = (deg) => deg * Math.PI / 180;
      const karplus = (phi) => 7 - Math.cos(rad(phi)) + 5 * Math.cos(2 * rad(phi));
      const JAVG = (2 * karplus(60) + karplus(180)) / 3;
      let free = false;
      const note = (phi) => phi >= 150 ? "anti (near 180\xB0): the largest coupling, e.g. <b>axial\u2013axial</b> in a cyclohexane chair (10\u201312 Hz)" : phi >= 105 ? "between 90\xB0 and anti: J grows quickly with the angle" : phi >= 75 ? "near 90\xB0: the coupling is at its smallest" : phi >= 40 ? "gauche (near 60\xB0): small, e.g. <b>axial\u2013equatorial</b> or <b>equatorial\u2013equatorial</b> in a cyclohexane chair (3\u20134 Hz)" : "eclipsed (near 0\xB0): large again, but smaller than anti. A <b>cis</b> alkene is held at 0\xB0";
      const draw = bindFig("f13", (svg) => {
        const W = svg.clientWidth, narrow = W < 520, col = C();
        const H = narrow ? 560 : 470;
        if (svg.clientHeight !== H) svg.style.height = `${H}px`;
        const phi = free ? 60 : +$("l13p").value, J = free ? JAVG : karplus(phi);
        $("l13pv").textContent = free ? "averaged" : `${phi}\xB0`;
        document.querySelectorAll("[data-phi]").forEach((b) => b.setAttribute("aria-pressed", String(free ? b.dataset.phi === "avg" : b.dataset.phi === String(phi))));
        const r = plot(svg, { a: 12, b: -12, series: [{ f: [J / 2, -J / 2], w: [1, 1], fwhm: 0.6 }], label: "Hz from the centre", mt: H - 122, ymax: 1 / (Math.PI * 0.3) * 1.15 });
        const yJ = H - 128;
        let s = r.s + `<path d="M${r.X(J / 2)},${yJ - 4}v8M${r.X(-J / 2)},${yJ - 4}v8M${r.X(J / 2)},${yJ}H${r.X(-J / 2)}" stroke="${col.blue}" fill="none"/><text x="${r.X(0)}" y="${yJ - 8}" text-anchor="middle" font-size="14" font-weight="700" fill="${col.blue}">J = ${fx(J)} Hz</text>`;
        const nx = narrow ? W / 2 : W * 0.2, ny = narrow ? 92 : 142, R = narrow ? 38 : 44;
        const pt = (a, L) => [nx + L * Math.sin(rad(a)), ny - L * Math.cos(rad(a))];
        const near = Math.round(phi / 120) * 120, off = phi - near;
        const shown = Math.abs(off) < 13 ? near + (off < 0 ? -13 : 13) : phi;
        const bond = (a, from, i, hue) => {
          const [x12, y12] = pt(a, from), [x2, y2] = pt(a, R + 18), [tx, ty] = pt(a, R + 30);
          return `<line x1="${x12}" y1="${y12}" x2="${x2}" y2="${y2}" stroke="${i ? col.ink : hue}" stroke-width="${i ? 1.6 : 2.6}"/><text x="${tx}" y="${ty + 5}" text-anchor="middle" font-size="${i ? 13 : 16}" font-weight="${i ? 500 : 700}" fill="${i ? col.mute : hue}">${i ? "R" : "H"}</text>`;
        };
        [0, 120, 240].forEach((a, i) => {
          s += bond(shown + a, R, i, col.coral);
        });
        s += `<circle cx="${nx}" cy="${ny}" r="${R}" fill="${col.bg}" stroke="${col.ink}" stroke-width="1.6"/>`;
        [0, 120, 240].forEach((a, i) => {
          s += bond(a, 0, i, col.blue);
        });
        if (free) {
          const [ax, ay] = pt(75, R + 44), [bx, by] = pt(165, R + 44);
          s += `<defs><marker id="ah13" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" orient="auto"><path d="M0,0L10,5L0,10z" fill="${col.coral}"/></marker></defs><path d="M${ax},${ay}A${R + 44},${R + 44} 0 0 1 ${bx},${by}" fill="none" stroke="${col.coral}" stroke-width="1.8" marker-end="url(#ah13)"/>`;
        } else {
          const [ax, ay] = pt(0, R * 0.6), [bx, by] = pt(shown, R * 0.6), [tx, ty] = pt(shown / 2, R * 0.6 + 9);
          s += `<path d="M${ax},${ay}A${R * 0.6},${R * 0.6} 0 0 1 ${bx},${by}" fill="none" stroke="${col.ink}" stroke-dasharray="3 2"/>`;
          if (shown > 35) s += `<text x="${tx}" y="${ty + 4}" text-anchor="middle" font-size="12" fill="${col.ink}">\u03C6</text>`;
        }
        s += `<text x="${nx}" y="${ny + R + 58}" text-anchor="middle" font-size="12.5" fill="${col.mute}">${free ? "back carbon spins" : `\u03C6 = ${phi}\xB0`}</text>`;
        const x0 = narrow ? 34 : W * 0.4 + 22, x1 = W - 22, y0 = narrow ? 386 : 288, y1 = narrow ? 216 : 34, Jm = 14;
        const KX = (p) => x0 + p / 180 * (x1 - x0), KY = (j) => y0 - j / Jm * (y0 - y1);
        for (const j of [0, 5, 10]) s += `<line x1="${x0}" x2="${x1}" y1="${KY(j)}" y2="${KY(j)}" stroke="${j ? col.rule : col.ink}"/><text x="${x0 - 6}" y="${KY(j) + 4}" text-anchor="end" font-size="12" fill="${col.ink}">${j}</text>`;
        for (const p of [0, 30, 60, 90, 120, 150, 180]) s += `<line x1="${KX(p)}" x2="${KX(p)}" y1="${y0}" y2="${y0 + 4}" stroke="${col.ink}"/><text x="${KX(p)}" y="${y0 + 17}" text-anchor="middle" font-size="12" fill="${col.ink}">${p}\xB0</text>`;
        s += `<text x="${x0}" y="${y1 - 10}" font-size="12" fill="${col.mute}">\xB3J (Hz) against dihedral angle \u03C6</text>`;
        let d = "";
        for (let p = 0; p <= 180; p += 2) d += (p ? "L" : "M") + KX(p).toFixed(1) + "," + KY(karplus(p)).toFixed(1);
        s += `<path d="${d}" fill="none" stroke="${col.blue}" stroke-width="2.4"/>`;
        const dot = (p, fill, rr) => `<circle cx="${KX(p)}" cy="${KY(karplus(p))}" r="${rr}" fill="${fill}" stroke="${fill === col.bg ? col.blue : col.bg}" stroke-width="1.6"/>`;
        const tag = (x, y, t, hue, anchor = "middle") => `<text x="${x}" y="${y}" text-anchor="${anchor}" font-size="12" fill="${hue}" paint-order="stroke" stroke="${col.bg}" stroke-width="3">${t}</text>`;
        if (free) {
          s += `<line x1="${x0}" x2="${x1}" y1="${KY(J)}" y2="${KY(J)}" stroke="${col.coral}" stroke-dasharray="5 4"/>` + tag(KX(88), KY(J) - 7, "average 7 Hz", col.coral);
          s += dot(60, col.coral, 6) + dot(180, col.coral, 6) + tag(KX(60) - 11, KY(karplus(60)) + 5, "4 Hz, twice", col.ink, "end") + tag(KX(180) + 6, KY(karplus(180)) - 11, "13 Hz", col.ink, "end");
        } else {
          s += `<path d="M${KX(phi)},${y0}V${KY(J)}H${x0}" fill="none" stroke="${col.coral}" stroke-dasharray="4 3"/>`;
          s += dot(60, col.bg, 4) + dot(90, col.bg, 4) + dot(180, col.bg, 4);
          s += tag(KX(60) + 8, KY(karplus(60)) - 8, "gauche", col.mute, "start") + tag(KX(180) + 6, KY(karplus(180)) - 11, "anti", col.mute, "end");
          s += dot(phi, col.coral, 6.5);
        }
        svg.innerHTML = s;
        $("l13read").innerHTML = free ? `\xB3J = <b>${fx(J)} Hz</b> \xB7 the bond turns so fast that you see the average of the three staggered shapes, (4 + 4 + 13) / 3. This is the 7 Hz of an ethyl group.` : `\xB3J = <b>${fx(J)} Hz</b> \xB7 ${note(phi)}.`;
      });
      onInput(["l13p"], () => {
        free = false;
        draw();
      });
      document.querySelectorAll("[data-phi]").forEach((b) => b.addEventListener("click", () => {
        free = b.dataset.phi === "avg";
        if (!free) $("l13p").value = b.dataset.phi;
        draw();
      }));
    }
    {
      let mapFig = function(svg, mol, kind, opt = {}) {
        const W = svg.clientWidth, H = svg.clientHeight, col = C();
        const narrow = W < 560;
        const mw = narrow || opt.hideMol && kind === "1h" ? 0 : Math.round(W * 0.3);
        let s = `<rect width="${W}" height="${H}" fill="transparent"/>`;
        const peaks = opt.peaks || [];
        const pk = opt.pick != null ? peaks[opt.pick] : null;
        const hl = pk ? { a: pk.a, b: pk.b } : opt.hl;
        if (mw && opt.hideMol) s += `<text x="${mw / 2}" y="${H / 2}" text-anchor="middle" font-size="22" font-weight="700" fill="${col.mute}">${opt.hideMol}</text><text x="${mw / 2}" y="${H / 2 + 22}" text-anchor="middle" font-size="12" fill="${col.mute}">structure hidden</text>`;
        else if (mw) s += drawMol(mol, [0, 0, mw, H], hl, col);
        else if (narrow && !opt.hideMol) s += drawMol(mol, [W - 150, 0, 150, 96], hl, col).replace(/font-size="14"/g, 'font-size="11"').replace(/font-size="12"/g, 'font-size="10"');
        const hs = mol.H.map((g) => g.delta);
        const xHi = Math.max(...hs) + 0.6, xLo = Math.max(-0.2, Math.min(...hs) - 0.6);
        const x0 = mw + 54, x1 = W - 64, topH = kind === "1h" ? H - 60 : 70;
        const y0 = narrow && !opt.hideMol && kind !== "1h" ? 104 : 8;
        const X = (p) => x0 + (xHi - p) / (xHi - xLo) * (x1 - x0);
        const n = 500, pp = Array.from({ length: n + 1 }, (_, i) => xHi - (xHi - xLo) * i / n);
        hTrace(mol).f.forEach((f) => {
          pp.push(f / 400);
          pp.push(f / 400 + 3e-3);
          pp.push(f / 400 - 3e-3);
        });
        pp.sort((a, b) => b - a);
        const tr = traceAt(mol, pp), tm = Math.max(...tr) * 1.05;
        const lblH = kind === "1h" ? 46 : 10;
        const TY = (v) => y0 + topH - v / tm * (topH - lblH);
        s += `<path d="${pp.map((p, i) => (i ? "L" : "M") + X(p).toFixed(1) + "," + TY(tr[i]).toFixed(1)).join("")}" fill="none" stroke="${col.ink}" stroke-width="1.2"/>`;
        const labs = /* @__PURE__ */ new Map();
        mol.H.forEach((g) => {
          if (!labs.has(g.label)) labs.set(g.label, g);
        });
        if (kind === "1h") {
          s += `<line x1="${x0}" x2="${x1}" y1="${TY(0)}" y2="${TY(0)}" stroke="${col.ink}"/>`;
          for (let t = Math.ceil(xLo); t <= xHi; t++) s += `<text x="${X(t)}" y="${TY(0) + 16}" text-anchor="middle" font-size="12" fill="${col.ink}">${t}</text>`;
          s += `<text x="${x1}" y="${H - 4}" text-anchor="end" font-size="12" fill="${col.mute}">\xB9H \u03B4 (ppm)</text>`;
          const gs = [...labs.values()].sort((p, q) => q.delta - p.delta), gx = gs.map((g) => X(g.delta)), lx = [...gx], GAP = 46;
          for (let it = 0; it < 6; it++) {
            for (let i = 1; i < lx.length; i++) lx[i] = Math.max(lx[i], lx[i - 1] + GAP);
            for (let i = 0; i < lx.length; ) {
              let j = i;
              while (j + 1 < lx.length && lx[j + 1] - lx[j] <= GAP + 0.01) j++;
              const sh2 = (gx.slice(i, j + 1).reduce((a, v) => a + v, 0) - lx.slice(i, j + 1).reduce((a, v) => a + v, 0)) / (j - i + 1);
              for (let k = i; k <= j; k++) lx[k] += sh2;
              i = j + 1;
            }
          }
          const lo = x0 + 16 - Math.min(...lx), hi = x1 - 16 - Math.max(...lx), sh = lo > 0 ? lo : hi < 0 ? hi : 0;
          gs.forEach((g, i) => {
            const x = lx[i] + sh;
            if (Math.abs(x - gx[i]) > 1) s += `<line x1="${x.toFixed(1)}" y1="${y0 + 33}" x2="${gx[i].toFixed(1)}" y2="${y0 + lblH - 2}" stroke="${col.mute}" stroke-width="0.8"/>`;
            s += `<text x="${x.toFixed(1)}" y="${y0 + 14}" text-anchor="middle" font-size="12" font-weight="700" fill="${col.blue}">${g.label}</text><text x="${x.toFixed(1)}" y="${y0 + 28}" text-anchor="middle" font-size="11" fill="${col.mute}">${g.mult.replace(" (2nd order)", "")}, ${mol.H.filter((h) => h.label === g.label).reduce((a, h) => a + h.n, 0)}H</text>`;
          });
          svg.innerHTML = s;
          return;
        }
        for (const g of labs.values()) s += `<text x="${X(g.delta)}" y="${y0 + 10}" text-anchor="middle" font-size="11" font-weight="700" fill="${col.blue}">${g.label}</text>`;
        const my0 = y0 + topH + 6, my1 = H - 38;
        const cs = mol.C.map((c) => c.delta);
        const [yLo, yHi] = kind === "cosy" ? [xLo, xHi] : [Math.max(-5, Math.min(...cs) - 10), Math.max(...cs) + 10];
        const Y = (p) => my0 + (p - yLo) / (yHi - yLo) * (my1 - my0);
        s += `<rect x="${x0}" y="${my0}" width="${x1 - x0}" height="${my1 - my0}" fill="none" stroke="${col.ink}"/>`;
        const xs = niceStep((xHi - xLo) / 6), ys = niceStep((yHi - yLo) / 6);
        for (let t = Math.ceil(xLo / xs) * xs; t <= xHi; t += xs) s += `<line x1="${X(t)}" x2="${X(t)}" y1="${my1}" y2="${my1 + 4}" stroke="${col.ink}"/><text x="${X(t)}" y="${my1 + 17}" text-anchor="middle" font-size="11" fill="${col.ink}">${+t.toFixed(1)}</text>`;
        for (let t = Math.ceil(yLo / ys) * ys; t <= yHi; t += ys) s += `<line x1="${x1}" x2="${x1 + 4}" y1="${Y(t)}" y2="${Y(t)}" stroke="${col.ink}"/><text x="${x1 + 7}" y="${Y(t) + 4}" font-size="11" fill="${col.ink}">${+t.toFixed(1)}</text>`;
        s += `<text x="${(x0 + x1) / 2}" y="${H - 2}" text-anchor="middle" font-size="12" font-weight="600" fill="${col.ink}">\xB9H \u03B4 (ppm)</text><text transform="translate(${W - 5},${(my0 + my1) / 2}) rotate(-90)" text-anchor="middle" font-size="12" font-weight="600" fill="${col.ink}">${kind === "cosy" ? "\xB9H" : "\xB9\xB3C"} \u03B4 (ppm)</text>`;
        const sx = x0 - 6, sw = 44;
        s += `<line x1="${sx}" x2="${sx}" y1="${my0}" y2="${my1}" stroke="${col.ink}"/><text x="${sx - 4}" y="${my1 + 14}" text-anchor="end" font-size="11" font-weight="600" fill="${col.mute}">${kind === "cosy" ? "\xB9H" : "\xB9\xB3C"}</text>`;
        s += `<line x1="${x0}" x2="${x1}" y1="${TY(0)}" y2="${TY(0)}" stroke="${col.ink}"/><text x="${x0 - 4}" y="${TY(0) + 4}" text-anchor="end" font-size="11" font-weight="600" fill="${col.mute}">\xB9H</text>`;
        if (kind === "cosy") {
          const yp = Array.from({ length: 301 }, (_, i) => yLo + (yHi - yLo) * i / 300);
          hTrace(mol).f.forEach((f) => {
            yp.push(f / 400);
            yp.push(f / 400 + 3e-3);
            yp.push(f / 400 - 3e-3);
          });
          yp.sort((a, b) => a - b);
          const ty = traceAt(mol, yp), m2 = Math.max(...ty) * 1.05;
          s += `<path d="${yp.map((p, i) => (i ? "L" : "M") + (sx - ty[i] / m2 * sw).toFixed(1) + "," + Y(p).toFixed(1)).join("")}" fill="none" stroke="${col.ink}" stroke-width="1.1"/>`;
        } else mol.C.forEach((c) => {
          s += `<line x1="${sx}" x2="${sx - sw * 0.8}" y1="${Y(c.delta)}" y2="${Y(c.delta)}" stroke="${col.ink}" stroke-width="1.4"/>`;
        });
        if (kind === "cosy") s += `<line x1="${X(Math.min(xHi, yHi))}" y1="${Y(Math.min(xHi, yHi))}" x2="${X(Math.max(xLo, yLo))}" y2="${Y(Math.max(xLo, yLo))}" stroke="${col.rule}" stroke-dasharray="2 4"/>`;
        if (pk) s += `<line x1="${X(pk.x)}" x2="${X(pk.x)}" y1="${y0 + 12}" y2="${Y(pk.y)}" stroke="${col.blue}" stroke-dasharray="4 3"/><line x1="${sx - sw}" x2="${X(pk.x)}" y1="${Y(pk.y)}" y2="${Y(pk.y)}" stroke="${col.coral}" stroke-dasharray="4 3"/>`;
        for (const g of opt.ghost || []) s += `<circle cx="${X(g.x)}" cy="${Y(g.y)}" r="5" fill="none" stroke="${col.ref}" stroke-width="1.5"/>`;
        peaks.forEach((q, i) => {
          const r = 3.5 + 5 * Math.sqrt(q.I);
          const c = q.diag ? col.ref : q.sign < 0 ? col.coral : col.blue;
          s += `<circle cx="${X(q.x)}" cy="${Y(q.y)}" r="${r}" fill="${c}" fill-opacity="${0.35 + 0.6 * q.I}" stroke="${i === opt.pick ? col.ink : "none"}" stroke-width="2"/>`;
          s += `<circle cx="${X(q.x)}" cy="${Y(q.y)}" r="${Math.max(r, 12)}" fill="transparent" data-pk="${i}" style="cursor:pointer"/>`;
        });
        svg.innerHTML = s;
      }, mapLesson = function(num, kind, def, { filter = () => true, ghost = () => [], read, defPick } = {}) {
        const st = { mol: def, pick: null };
        const peaksOf = () => TWOD[st.mol].peaks[kind === "hsqc" && !$("l16ed")?.checked ? "hsqc" : kind].map((q) => kind === "hsqc" && !$("l16ed").checked ? { ...q, sign: 1 } : q).filter(filter);
        const draw = bindFig("f" + num, (svg) => {
          const peaks = peaksOf();
          if (st.pick == null || st.pick >= peaks.length) st.pick = defPick ? defPick(peaks) : null;
          mapFig(svg, TWOD[st.mol], kind, { peaks, pick: st.pick, ghost: ghost(st.mol) });
          document.querySelectorAll(`[data-m${num}]`).forEach((b) => b.setAttribute("aria-pressed", String(b.dataset["m" + num] === st.mol)));
          const pk = st.pick != null ? peaks[st.pick] : null;
          $(`l${num}read`).innerHTML = read ? read(pk, TWOD[st.mol], peaks) : pk ? pk.text : "Click a spot on the map.";
        });
        $("f" + num).addEventListener("click", (ev) => {
          const t = ev.target.closest("[data-pk]");
          st.pick = t ? +t.dataset.pk : null;
          draw();
        });
        document.querySelectorAll(`[data-m${num}]`).forEach((b) => b.addEventListener("click", () => {
          st.mol = b.dataset["m" + num];
          st.pick = null;
          draw();
        }));
        return { draw, st };
      };
      const sel = () => css("--sel") || "#e8eeff";
      const drawMol = (mol, box, hl, col) => {
        const { atoms, bonds } = mol;
        const [bx, by, bw, bh] = box;
        let minX = 1e9, maxX = -1e9, minY = 1e9, maxY = -1e9;
        atoms.forEach((a) => {
          minX = Math.min(minX, a.x);
          maxX = Math.max(maxX, a.x);
          minY = Math.min(minY, a.y);
          maxY = Math.max(maxY, a.y);
        });
        let L = 0;
        bonds.forEach(([a, c]) => {
          L += Math.hypot(atoms[a].x - atoms[c].x, atoms[a].y - atoms[c].y);
        });
        L = bonds.length ? L / bonds.length : 1;
        const sc = Math.min(40 / L, (bw - 40) / Math.max(maxX - minX, 1e-6), (bh - 40) / Math.max(maxY - minY, 1e-6));
        const ox = bx + bw / 2 - (minX + maxX) / 2 * sc, oy = by + bh / 2 - (minY + maxY) / 2 * sc;
        const P = (i) => [ox + atoms[i].x * sc, oy + atoms[i].y * sc];
        const BL = L * sc;
        let s = "";
        const ha = new Set(hl?.a || []), hb = new Set(hl?.b || []);
        for (const i of hb) if (!ha.has(i)) {
          const [x, y] = P(i);
          s += `<circle cx="${x}" cy="${y}" r="${BL * 0.42}" fill="${sel()}" stroke="${col.coral}" stroke-width="2"/>`;
        }
        for (const i of ha) {
          const [x, y] = P(i);
          s += `<circle cx="${x}" cy="${y}" r="${BL * 0.42}" fill="${sel()}" stroke="${col.blue}" stroke-width="2"/>`;
        }
        const lab = (i) => atoms[i].el !== "C";
        for (const [a, c, order] of bonds) {
          let [x1, y1] = P(a), [x2, y2] = P(c);
          const dx = x2 - x1, dy = y2 - y1, len = Math.hypot(dx, dy) || 1, ux = dx / len, uy = dy / len;
          if (lab(a)) {
            x1 += ux * 9;
            y1 += uy * 9;
          }
          if (lab(c)) {
            x2 -= ux * 9;
            y2 -= uy * 9;
          }
          s += `<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="${col.ink}" stroke-width="1.6" stroke-linecap="round"/>`;
          if (order >= 2) {
            let sx = 0, sy = 0;
            for (const [p, q] of bonds) for (const [at, o] of [[p, q], [q, p]]) if ((at === a || at === c) && o !== a && o !== c) {
              const [px, py] = P(o);
              sx += px - (x1 + x2) / 2;
              sy += py - (y1 + y2) / 2;
            }
            const side = Math.sign(-uy * sx + ux * sy) || 1, off = BL * 0.16, sh = BL * 0.14;
            const nx = -uy * off * side, ny = ux * off * side;
            s += `<line x1="${x1 + nx + ux * sh}" y1="${y1 + ny + uy * sh}" x2="${x2 + nx - ux * sh}" y2="${y2 + ny - uy * sh}" stroke="${col.ink}" stroke-width="1.6" stroke-linecap="round"/>`;
          }
        }
        atoms.forEach((a, i) => {
          if (!lab(i)) return;
          const [x, y] = P(i);
          s += `<text x="${x}" y="${y + 5}" text-anchor="middle" font-size="14" font-weight="600" fill="${col.ink}">${a.el}${a.h ? "H" + (a.h > 1 ? a.h : "") : ""}</text>`;
        });
        atoms.forEach((a, i) => {
          const labs = [...new Set(mol.H.filter((g) => g.parents.includes(i)).map((g) => g.label))];
          if (!labs.length) return;
          const [x, y] = P(i);
          let vx = 0, vy = 0;
          for (const [p, q] of bonds) {
            const o = p === i ? q : q === i ? p : -1;
            if (o < 0) continue;
            const [px, py] = P(o);
            vx += px - x;
            vy += py - y;
          }
          let len = Math.hypot(vx, vy);
          if (len < 1e-6) {
            vx = 0;
            vy = -1;
            len = 1;
          }
          const d = lab(i) ? BL * 0.62 : BL * 0.42;
          s += `<text x="${x - vx / len * d}" y="${y - vy / len * d + 4}" text-anchor="middle" font-size="12" font-weight="700" fill="${col.blue}">${labs.join("")}</text>`;
        });
        return s;
      };
      const hTrace = (mol) => {
        if (mol._tr) return mol._tr;
        const r = simulate(mol.H.map((g) => ({ nu: g.delta * 400, n: g.n })), mol.J);
        mol._tr = { f: r.freq, w: r.inten, wd: r.owner.map((o) => mol.H[o].ex ? 8 : 2.5) };
        return mol._tr;
      };
      const traceAt = (mol, ppms) => {
        const t = hTrace(mol), xs = ppms.map((p) => p * 400);
        const nar = { f: [], w: [] }, br = { f: [], w: [] };
        t.f.forEach((f, i) => {
          const g = t.wd[i] > 2 ? br : nar;
          g.f.push(f);
          g.w.push(t.w[i]);
        });
        const a = lineshape(xs, nar.f, nar.w, 2.5), b = lineshape(xs, br.f, br.w, 8);
        return Array.from(a, (v, i) => v + b[i]);
      };
      const cosyJ = (pk) => {
        const m = /J ≈ ([\d.]+)/.exec(pk.text);
        return m ? +m[1] : 99;
      };
      const firstCross = (peaks) => {
        const i = peaks.findIndex((q) => !q.diag);
        return i < 0 ? null : i;
      };
      mapLesson(14, "cosy", "etoac", { defPick: firstCross, read: (pk, mol) => {
        if (!pk) return "Click a spot on the map.";
        const g = (l) => mol.H.find((h) => h.label === l);
        if (pk.diag) return `<b>Diagonal peak</b>: signal ${pk.ga} (${g(pk.ga).delta.toFixed(2)} ppm) connected to itself. It carries no new information.`;
        return `<b>Cross peak</b>: ${pk.ga} (${g(pk.ga).delta.toFixed(2)} ppm, top) and ${pk.gb} (${g(pk.gb).delta.toFixed(2)} ppm, side) are coupled. Its mirror image sits on the other side of the diagonal.`;
      } });
      const l15 = mapLesson(15, "cosy", "propanol", {
        defPick: firstCross,
        filter: (q) => q.diag || cosyJ(q) >= +$("l15j").value,
        read: (pk, mol, peaks) => `${pk ? pk.text : "Click a spot on the map."} \xB7 ${peaks.filter((q) => !q.diag).length / 2} coupled pair(s) shown with J \u2265 ${(+$("l15j").value).toFixed(1)} Hz.`
      });
      onInput(["l15j"], () => {
        $("l15jv").textContent = (+$("l15j").value).toFixed(1) + " Hz";
        l15.st.pick = null;
        l15.draw();
      });
      $("l15jv").textContent = "1.0 Hz";
      const l16 = mapLesson(16, "hsqc", "etoac", { defPick: () => 0, read: (pk, mol) => {
        const bare = mol.C.filter((c) => !c.nH).map((c) => c.delta.toFixed(1));
        return (pk ? pk.text : "Click a spot on the map.") + (bare.length ? ` \xB7 No spot for the carbon${bare.length > 1 ? "s" : ""} at ${bare.join(", ")} ppm (no H attached).` : "");
      } });
      onInput(["l16ed"], () => l16.draw());
      const l17 = mapLesson(17, "hmbc", "cinnamate", {
        defPick: (peaks) => {
          const i = peaks.findIndex((q) => q.y > 160);
          return i < 0 ? 0 : i;
        },
        ghost: (m) => $("l17hs").checked ? TWOD[m].peaks.hsqc : [],
        read: (pk) => pk ? pk.text + ". Blue ring: the proton's own carbon; red ring: the carbon it sees." : "Click a spot on the map."
      });
      onInput(["l17hs"], () => l17.draw());
      {
        const mol = TWOD.unknown;
        const g = (l) => mol.H.find((h) => h.label === l);
        const STEPS = [
          { kind: "1h", text: () => `Four signals, integrals 2 : 2 : 3 : 3. Two quartets (${g("a").delta.toFixed(2)} and ${g("b").delta.toFixed(2)} ppm) and two triplets (${g("c").delta.toFixed(2)} and ${g("d").delta.toFixed(2)}): two ethyl groups. There is no CH\u2083 singlet, so propyl acetate (CH\u2083C=O) and methyl butanoate (OCH\u2083) are already unlikely. The quartet at ${g("a").delta.toFixed(2)} ppm is far downfield: a CH\u2082 on oxygen.` },
          { kind: "cosy", text: () => "a couples only to c, and b only to d: two separate ethyl groups, not one chain." },
          { kind: "hsqc", text: () => {
            const on = (l) => mol.peaks.hsqc.find((q) => q.ga === l).y.toFixed(1);
            return `a sits on a CH\u2082 at ${on("a")} ppm (C\u2013O), b on a CH\u2082 at ${on("b")}, c and d on CH\u2083 carbons. The carbon at ${mol.C.find((c) => !c.nH).delta.toFixed(1)} ppm has no spot: no hydrogens, so it is the ester C=O.`;
          } },
          { kind: "hmbc", text: () => "Both quartets, a and b, show a peak to the C=O carbon. b is two bonds from it (CH\u2082\u2013C=O) and a is three bonds (CH\u2082\u2013O\u2013C=O). Both ethyl groups hang on the same ester group, one on each side." },
          { kind: "hmbc", reveal: true, text: () => "<b>Ethyl propanoate</b>, CH\u2083CH\u2082\u2013C(=O)\u2013O\u2013CH\u2082CH\u2083. The OCH\u2082 (a) is on the oxygen side, the CH\u2082 next to C=O (b) on the carbonyl side." }
        ];
        let step = 0, pick = null;
        const draw = bindFig("f18", (svg) => {
          const S2 = STEPS[step];
          const peaks = S2.kind === "1h" ? [] : mol.peaks[S2.kind];
          if (pick != null && pick >= peaks.length) pick = null;
          mapFig(svg, mol, S2.kind, { peaks, pick, hideMol: S2.reveal ? null : "C\u2085H\u2081\u2080O\u2082" });
          document.querySelectorAll("[data-s18]").forEach((b) => b.setAttribute("aria-pressed", String(+b.dataset.s18 === step)));
          const pk = pick != null ? peaks[pick] : null;
          $("l18read").innerHTML = `<b>Step ${step + 1}.</b> ${S2.text()}${pk ? `<br>${pk.text}` : ""}`;
        });
        $("f18").addEventListener("click", (ev) => {
          const t = ev.target.closest("[data-pk]");
          pick = t ? +t.dataset.pk : null;
          draw();
        });
        document.querySelectorAll("[data-s18]").forEach((b) => b.addEventListener("click", () => {
          step = +b.dataset.s18;
          pick = null;
          draw();
        }));
      }
    }
    {
      let show = function(id, scroll) {
        let i = secs.findIndex((s) => s.id === id);
        if (i < 0) i = 0;
        secs.forEach((s, k) => {
          s.hidden = k !== i;
        });
        links.forEach((a, k) => {
          if (k === i) a.setAttribute("aria-current", "page");
          else a.removeAttribute("aria-current");
        });
        $("tocCur").textContent = "\xB7 " + label(i);
        const pv = $("prev"), nx = $("next");
        pv.hidden = i === 0;
        nx.hidden = i === secs.length - 1;
        if (i > 0) {
          pv.href = "#" + secs[i - 1].id;
          pv.textContent = "\u2190 " + label(i - 1);
        }
        if (i < secs.length - 1) {
          nx.href = "#" + secs[i + 1].id;
          nx.textContent = label(i + 1) + " \u2192";
        }
        try {
          localStorage.setItem("nmrx-lesson", secs[i].id);
        } catch {
        }
        toc.classList.remove("open");
        btn.setAttribute("aria-expanded", "false");
        if (scroll) window.scrollTo(0, 0);
        secs[i].querySelectorAll(".fig svg").forEach((s) => s._draw && s._draw());
      };
      const links = [...document.querySelectorAll("#tocList a")];
      const secs = links.map((a) => document.getElementById(a.getAttribute("href").slice(1)));
      const partName = (a) => a.closest(".part").querySelector(".pt").textContent;
      secs.forEach((s, i) => {
        const k = document.createElement("div");
        k.className = "kicker";
        k.textContent = partName(links[i]);
        s.querySelector(".txt").prepend(k);
      });
      const toc = $("toc"), btn = $("tocBtn");
      const label = (i) => links[i].textContent.replace(/^(\d+)/, "$1 \xB7 ");
      btn.addEventListener("click", () => {
        const o = toc.classList.toggle("open");
        btn.setAttribute("aria-expanded", String(o));
      });
      window.addEventListener("hashchange", () => show(location.hash.slice(1), true));
      let start = location.hash.slice(1);
      if (!secs.some((s) => s.id === start)) {
        try {
          start = localStorage.getItem("nmrx-lesson") || "";
        } catch {
          start = "";
        }
      }
      show(start, false);
    }
    matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => document.querySelectorAll(".fig svg").forEach((s) => s._draw && s._draw()));
    new MutationObserver(() => document.querySelectorAll(".fig svg").forEach((s) => s._draw && s._draw())).observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });
  }
})();
