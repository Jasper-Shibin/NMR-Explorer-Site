// NMR-Explorer: 1H shift and J prediction from a SMILES.
// Shifts: HOSE-code lookup (spheres 4 -> 1) in data/hose_1H.json, built from nmrshiftdb2.
// J: rules by coupling type (version 1, see J_RULES), with cis/trans from 2D geometry.
// OCL (OpenChemLib) is passed in, so the same file runs in the browser and in Node tests.

import { hoseKey } from './hose.js';

export const J_RULES = {
  geminal_sp3: -12.5, geminal_sp2: 1.5,
  vicinal_sp3: 7.0, vicinal_aldehyde: 2.5, vicinal_sp2_sp3: 7.0, vicinal_sp2_sp2_single: 10.5,
  ortho: 7.8, ortho_heteroaromatic: 5.5, meta: 1.6, alkene_cis: 10.5, alkene_trans: 16.0,
  allylic: -1.5,
};

const FALLBACK = (ctx) => {
  const { el, aromatic, sp2, carbonyl } = ctx;
  if (el === 8) return 2.0;
  if (el === 7) return 2.0;
  if (el === 16) return 1.5;
  if (carbonyl) return 9.7;
  if (aromatic) return 7.2;
  if (sp2) return 5.5;
  return 1.3;
};

export function parseSmiles(OCL, smiles) {
  const m = OCL.Molecule.fromSmiles(smiles.trim());
  if (!m.getAllAtoms()) throw new Error('empty molecule');
  m.inventCoordinates();
  return m;
}

export function predict(OCL, table, smiles) {
  const m = parseSmiles(OCL, smiles);
  const nHeavy = m.getAllAtoms();
  const codes = m.getHoseCodes({ maxSphereSize: 4, type: 0 });
  const mH = m.getCompactCopy();
  mH.addImplicitHydrogens();
  mH.ensureHelperArrays(OCL.Molecule.cHelperRings);
  const ids = mH.getDiastereotopicAtomIDs();
  const N = mH.getAllAtoms();
  const isArom = (a) => mH.isAromaticAtom(a);
  const ctxOf = (a) => {
    let carbonyl = false;
    for (let i = 0; i < mH.getConnAtoms(a); i++) {
      const b = mH.getConnBond(a, i), o = mH.getConnAtom(a, i);
      if (mH.getBondOrder(b) === 2 && mH.getAtomicNo(o) === 8) carbonyl = true;
    }
    return { el: mH.getAtomicNo(a), aromatic: isArom(a), sp2: mH.getAtomPi(a) > 0, carbonyl };
  };
  // shift per heavy atom
  const shiftOf = new Map();
  for (let a = 0; a < nHeavy; a++) {
    if (!m.getAllHydrogens(a)) continue;
    let hit = null;
    for (let s = Math.min(4, codes[a].length); s >= 1; s--) {
      const v = table[hoseKey(codes[a], s)];
      if (v) { hit = { delta: v[0], sd: v[1], n: v[2], spheres: s }; break; }
    }
    if (!hit) hit = { delta: FALLBACK(ctxOf(a)), sd: 1, n: 0, spheres: 0 };
    hit.exchangeable = [7, 8, 16].includes(m.getAtomicNo(a));
    shiftOf.set(a, hit);
  }
  // hydrogens and their parents
  const H = [];
  for (let i = 0; i < N; i++) if (mH.getAtomicNo(i) === 1) H.push(i);
  const parent = new Map(H.map((h) => [h, mH.getConnAtom(h, 0)]));
  const side = (a, b, p) => {           // which side of line a->b point p lies on
    const ax = mH.getAtomX(a), ay = mH.getAtomY(a);
    return Math.sign((mH.getAtomX(b) - ax) * (mH.getAtomY(p) - ay) - (mH.getAtomY(b) - ay) * (mH.getAtomX(p) - ax));
  };
  const Jpair = (h1, h2) => {
    const a = parent.get(h1), b = parent.get(h2);
    if (shiftOf.get(a)?.exchangeable || shiftOf.get(b)?.exchangeable) return [0, ''];
    const d = mH.getPathLength(h1, h2);
    if (d === 2) return mH.getAtomPi(a) > 0 ? [J_RULES.geminal_sp2, 'geminal'] : [J_RULES.geminal_sp3, 'geminal'];
    if (d === 3) {
      const bond = mH.getBond(a, b);
      if (bond < 0) return [0, ''];
      if (mH.isAromaticBond(bond)) {
        const het = mH.isRingAtom(a) && [a, b].some((x) => { for (let i = 0; i < mH.getConnAtoms(x); i++) { const o = mH.getConnAtom(x, i); if (isArom(o) && mH.getAtomicNo(o) !== 6) return true; } return false; });
        return het ? [J_RULES.ortho_heteroaromatic, 'ortho'] : [J_RULES.ortho, 'ortho'];
      }
      if (mH.getBondOrder(bond) === 2) {
        const cis = side(a, b, h1) === side(a, b, h2);
        return cis ? [J_RULES.alkene_cis, 'cis'] : [J_RULES.alkene_trans, 'trans'];
      }
      const ca = ctxOf(a), cb = ctxOf(b);
      if (ca.carbonyl || cb.carbonyl) return [J_RULES.vicinal_aldehyde, 'vicinal (CHO)'];
      if (ca.sp2 && cb.sp2) return [J_RULES.vicinal_sp2_sp2_single, 'vicinal'];
      if (ca.sp2 || cb.sp2) return [J_RULES.vicinal_sp2_sp3, 'vicinal'];
      return [J_RULES.vicinal_sp3, 'vicinal'];
    }
    if (d === 4) {
      if (isArom(a) && isArom(b) && mH.getPathLength(a, b) === 2) return [J_RULES.meta, 'meta'];
      // allylic H-C=C-C-H
      for (let i = 0; i < mH.getConnAtoms(a); i++) {
        const x = mH.getConnAtom(a, i);
        if (mH.getBond(x, b) >= 0 && !isArom(x)) {
          const b1 = mH.getBond(a, x), b2 = mH.getBond(x, b);
          if ((mH.getBondOrder(b1) === 2) !== (mH.getBondOrder(b2) === 2)) return [J_RULES.allylic, 'allylic'];
        }
      }
    }
    return [0, ''];
  };
  const nh = H.length;
  const J = H.map(() => new Array(nh).fill(0));
  const Jtype = H.map(() => new Array(nh).fill(''));
  for (let i = 0; i < nh; i++)
    for (let j = i + 1; j < nh; j++) {
      const [v, t] = Jpair(H[i], H[j]);
      J[i][j] = J[j][i] = v;
      Jtype[i][j] = Jtype[j][i] = t;
    }
  // magnetic equivalence: same diastereotopic id AND identical J to every other proton
  const grp = new Array(nh).fill(-1);
  let ng = 0;
  for (let i = 0; i < nh; i++) {
    if (grp[i] >= 0) continue;
    grp[i] = ng;
    for (let j = i + 1; j < nh; j++) {
      if (grp[j] >= 0 || ids[H[i]] !== ids[H[j]]) continue;
      let same = true;
      for (let c = 0; c < nh && same; c++) if (c !== i && c !== j && Math.abs(J[i][c] - J[j][c]) > 1e-6) same = false;
      if (same) grp[j] = ng;
    }
    ng++;
  }
  const groups = [];
  for (let g = 0; g < ng; g++) {
    const members = H.map((h, i) => (grp[i] === g ? i : -1)).filter((x) => x >= 0);
    const parents = [...new Set(members.map((i) => parent.get(H[i])))];
    const s = shiftOf.get(parents[0]);
    groups.push({ members, parents, n: members.length, delta: s.delta, sd: s.sd, count: s.n,
      spheres: s.spheres, exchangeable: s.exchangeable, diaId: ids[H[members[0]]] });
  }
  // sites = groups sharing a diastereotopic id (shown as one label, e.g. aromatic AA'BB')
  const siteKey = new Map();
  for (const g of groups) { if (!siteKey.has(g.diaId)) siteKey.set(g.diaId, []); siteKey.get(g.diaId).push(g); }
  const sites = [...siteKey.values()].sort((a, b) => b[0].delta - a[0].delta);
  sites.forEach((list, k) => {
    const label = String.fromCharCode(97 + (k % 26)) + (k >= 26 ? String(Math.floor(k / 26)) : '');
    list.forEach((g) => { g.label = label; });
  });
  const Jg = groups.map((gi) => groups.map((gj) => (gi === gj ? 0 : J[gi.members[0]][gj.members[0]])));
  const JgType = groups.map((gi) => groups.map((gj) => (gi === gj ? '' : Jtype[gi.members[0]][gj.members[0]])));
  const mw = mH.getMolecularFormula().relativeWeight;
  return { mol: m, molH: mH, groups, J: Jg, Jtype: JgType, mw, nH: nh,
    formula: mH.getMolecularFormula().formula };
}

// short multiplet description from first-order couplings, e.g. "dt" or "q"
const ABBR = { 1: 's', 2: 'd', 3: 't', 4: 'q', 5: 'quint', 6: 'sext', 7: 'sept', 8: 'oct', 9: 'non' };
export function multiplicity(groups, J, gi, mhz) {
  const g = groups[gi];
  if (g.exchangeable) return { short: 'br s', parts: [] };
  const parts = [];
  let strong = false;
  groups.forEach((h, k) => {
    const v = Math.abs(J[gi][k]);
    if (k === gi || v < 0.7) return;
    if (h.label === g.label && Math.abs(h.delta - g.delta) < 1e-9) return;   // AA': invisible first order
    if (Math.abs(h.delta - g.delta) * mhz < 3 * v) strong = true;
    const p = parts.find((x) => Math.abs(x.J - v) < 0.6);
    if (p) { p.n += h.n; p.J = (p.J + v) / 2; } else parts.push({ J: v, n: h.n });
  });
  parts.sort((a, b) => b.J - a.J);
  let short = parts.length ? parts.map((p) => ABBR[p.n + 1] || 'm').join('') : 's';
  if (parts.length > 3 || parts.some((p) => !ABBR[p.n + 1])) short = 'm';
  return { short: strong ? short + ' (2nd order)' : short, parts };
}

// full name of a multiplicity code: 'dt' -> 'doublet of triplets' (first letter = largest J)
const NAMES = { s: 'singlet', d: 'doublet', t: 'triplet', q: 'quartet', quint: 'quintet', sext: 'sextet', sept: 'septet', oct: 'octet', non: 'nonet', m: 'multiplet' };
const PLURAL = { s: 'singlets', d: 'doublets', t: 'triplets', q: 'quartets', quint: 'quintets', sext: 'sextets', sept: 'septets', oct: 'octets', non: 'nonets' };
export function multName(short) {
  const second = / \(2nd order\)$/.test(short);
  const code = short.replace(/ \(2nd order\)$/, '');
  if (code === 'br s') return 'broad singlet';
  const toks = code.match(/quint|sext|sept|oct|non|[sdtqm]/g) || ['m'];
  if (toks.join('') !== code) return code;
  const words = toks.map((t, i) => (i === 0 ? NAMES[t] : PLURAL[t] || NAMES[t]));
  return words.join(' of ') + (second ? ' (second order)' : '');
}

// ---------------------------------------------------------------- 13C, 19F, 31P
// Shifts of the observed atoms themselves (HOSE lookup in data/hose_<nucleus>.json), one group per
// set of symmetry-equivalent atoms. Spectra are 1H-decoupled, so no couplings are returned.
export const XNUC = { '13C': { z: 6, sym: 'C', gamma: 0.251449 }, '19F': { z: 9, sym: 'F', gamma: 0.940867 }, '31P': { z: 15, sym: 'P', gamma: 0.404808 } };
function fallbackX(m, a, nuc) {
  const conn = (x) => Array.from({ length: m.getConnAtoms(x) }, (_, i) => [m.getConnAtom(x, i), m.getConnBond(x, i)]);
  if (nuc === '13C') {
    if (conn(a).some(([o, b]) => m.getAtomicNo(o) === 8 && m.getBondOrder(b) === 2)) return 170;
    if (m.isAromaticAtom(a)) return 128;
    if (m.getAtomPi(a) === 2) return 80;
    if (m.getAtomPi(a) === 1) return 125;
    return conn(a).some(([o]) => [7, 8].includes(m.getAtomicNo(o))) ? 55 : 25;
  }
  if (nuc === '19F') {
    const [c] = conn(a)[0] || [-1];
    if (c < 0) return -120;
    if (m.isAromaticAtom(c)) return -113;
    const nF = conn(c).filter(([o]) => m.getAtomicNo(o) === 9).length;
    return nF === 3 ? -63 : nF === 2 ? -110 : -200;
  }
  return 20;
}
export function predictX(OCL, table, smiles, nuc) {
  const X = XNUC[nuc];
  const m = parseSmiles(OCL, smiles);
  const codes = m.getHoseCodes({ maxSphereSize: 4, type: 0 });
  const mH = m.getCompactCopy();
  mH.addImplicitHydrogens();
  mH.ensureHelperArrays(OCL.Molecule.cHelperRings);
  const ids = mH.getDiastereotopicAtomIDs();
  const byId = new Map();
  for (let a = 0; a < m.getAllAtoms(); a++) {
    if (m.getAtomicNo(a) !== X.z) continue;
    if (!byId.has(ids[a])) byId.set(ids[a], []);
    byId.get(ids[a]).push(a);
  }
  const groups = [...byId.entries()].map(([id, atoms]) => {
    const a = atoms[0];
    let hit = null;
    for (let s = Math.min(4, codes[a].length); s >= 1; s--) {
      const v = table[hoseKey(codes[a], s)];
      if (v) { hit = { delta: v[0], sd: v[1], count: v[2], spheres: s }; break; }
    }
    if (!hit) hit = { delta: fallbackX(m, a, nuc), sd: nuc === '13C' ? 15 : 30, count: 0, spheres: 0 };
    return { members: atoms, parents: atoms, n: atoms.length, ...hit, exchangeable: false, diaId: id };
  }).sort((p, q) => q.delta - p.delta);
  groups.forEach((g, k) => { g.label = String.fromCharCode(97 + (k % 26)) + (k >= 26 ? String(Math.floor(k / 26)) : ''); });
  const zero = groups.map(() => groups.map(() => 0));
  const mf = mH.getMolecularFormula();
  return { mol: m, molH: mH, groups, J: zero, Jtype: groups.map(() => groups.map(() => '')), mw: mf.relativeWeight,
    nH: groups.reduce((s, g) => s + g.n, 0), formula: mf.formula, nucleus: nuc };
}
