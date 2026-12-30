// Run with: node test.js
const assert = require("node:assert");
const fs = require("node:fs");
const path = require("node:path");

// The algorithm lives in index.html; run that exact code here.
const page = fs.readFileSync(path.join(__dirname, "index.html"), "utf8");
const code = page.match(/<script id="algorithm">([\s\S]*?)<\/script>/)[1];
const { findMutations, DEFAULT_SCORING } = new Function(code + "; return { findMutations, DEFAULT_SCORING };")();

// 1. Lecture 5, page 29: ACG in TTACGTT
let r = findMutations("ACG", "TTACGTT");
assert.deepStrictEqual(r.S, [
  [0, 0, 0, 0, 0, 0, 0, 0],
  [-1, -1, -1, 1, 0, -1, -1, -1],
  [-2, -2, -2, 0, 2, 1, 0, -1],
  [-3, -3, -3, -1, 1, 3, 2, 1],
]);
assert.deepStrictEqual([r.score, r.regionStart, r.regionEnd, r.mutations.length], [3, 3, 5, 0]);

// 2. Known mutations in the start of the beta-globin gene
const HBB = "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCC";
const only = s => { const x = findMutations(s, HBB).mutations; assert.strictEqual(x.length, 1); return x[0]; };
assert.deepStrictEqual(only("CTGACTCCTGTGGAGAAG"), { type: "substitution", start: 20, end: 20, ref: "A", alt: "T" });
assert.deepStrictEqual(only("CTGACTCCTGGGAGAAG"), { type: "deletion", start: 20, end: 20, ref: "A", alt: "" });
assert.deepStrictEqual(only("CTGACTCCTGACGGAGAAG"), { type: "insertion", start: 20, end: 20, ref: "", alt: "C" });

// 3. Random inputs, checked against a slow, separate method:
//    global alignment (plain recursion) against every substring of the reference.
let seed = 7;
const rnd = k => (seed = (seed * 48271) % 2147483647) % k;
const dna = n => Array.from({ length: n }, () => "ACGT"[rnd(4)]).join("");
function global(a, b, sc) {
  const memo = new Map();
  const f = (i, j) => {
    if (i === a.length) return (b.length - j) * sc.gap;
    if (j === b.length) return (a.length - i) * sc.gap;
    const key = i * 100 + j;
    if (!memo.has(key)) memo.set(key, Math.max(
      f(i + 1, j + 1) + (a[i] === b[j] ? sc.match : sc.mismatch), f(i + 1, j) + sc.gap, f(i, j + 1) + sc.gap));
    return memo.get(key);
  };
  return f(0, 0);
}
// Apply the reported mutations to the reference region; this must rebuild the sample.
function rebuild(ref, r) {
  let out = "", p = r.regionStart;
  for (const m of r.mutations) {
    const keepTo = m.type === "insertion" ? m.start : m.start - 1;
    out += ref.slice(p - 1, keepTo) + m.alt;
    p = m.type === "insertion" ? keepTo + 1 : m.end + 1;
  }
  return out + ref.slice(p - 1, r.regionEnd);
}
const scorings = [DEFAULT_SCORING, { match: 2, mismatch: -3, gap: -2 }, { match: 1, mismatch: -4, gap: -1 }];
for (let t = 0; t < 1500; t++) {
  const a = dna(1 + rnd(8)), b = dna(1 + rnd(10)), sc = scorings[t % 3];
  const got = findMutations(a, b, sc);
  let best = -Infinity;
  for (let i = 0; i <= b.length; i++) for (let j = i; j <= b.length; j++) best = Math.max(best, global(a, b.slice(i, j), sc));
  assert.strictEqual(got.score, best, `${a} in ${b}`);
  const value = { match: sc.match, substitution: sc.mismatch, insertion: sc.gap, deletion: sc.gap };
  assert.strictEqual(got.columns.reduce((s, c) => s + value[c.type], 0), got.score);
  assert.strictEqual(rebuild(b, got), a, `${a} in ${b}`);
}
console.log("All tests passed: lecture example, 3 known mutations, 1500 random cases.");
