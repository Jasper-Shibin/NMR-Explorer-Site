// HOSE key shared by the table builder and the browser.
// OpenChemLib returns one fragment code per sphere; a single fragment code does not say
// which atom is the centre, so the key combines all spheres 0..s-1 (nested shells fix the
// centre) and hashes them (cyrb53) to keep data/hose_1H.json small.
export function cyrb53(str, seed = 0) {
  let h1 = 0xdeadbeef ^ seed, h2 = 0x41c6ce57 ^ seed;
  for (let i = 0; i < str.length; i++) {
    const ch = str.charCodeAt(i);
    h1 = Math.imul(h1 ^ ch, 2654435761);
    h2 = Math.imul(h2 ^ ch, 1597334677);
  }
  h1 = Math.imul(h1 ^ (h1 >>> 16), 2246822507) ^ Math.imul(h2 ^ (h2 >>> 13), 3266489909);
  h2 = Math.imul(h2 ^ (h2 >>> 16), 2246822507) ^ Math.imul(h1 ^ (h1 >>> 13), 3266489909);
  return 4294967296 * (2097151 & h2) + (h1 >>> 0);
}
export function hoseKey(codes, s) {
  return s + ':' + cyrb53(codes.slice(0, s).join('|')).toString(36);
}
