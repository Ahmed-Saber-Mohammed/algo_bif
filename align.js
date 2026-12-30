// Fitting (semilocal) alignment: place ALL of `sample` in the best spot of `reference`.
// Rows = sample letters, columns = reference letters.

const DEFAULT_SCORING = { match: 1, mismatch: -1, gap: -1 };

// Step 1: fill the table. S[i][j] = best score for the first i sample letters,
// ending at reference position j, with a free start anywhere in the reference.
function fillTable(sample, reference, sc = DEFAULT_SCORING) {
  const n = sample.length, m = reference.length;
  const S = Array.from({ length: n + 1 }, () => new Array(m + 1).fill(0)); // top row stays 0
  for (let i = 1; i <= n; i++) {
    S[i][0] = i * sc.gap; // sample letters may not be skipped for free
    for (let j = 1; j <= m; j++) {
      const c = candidates(S, sample, reference, i, j, sc);
      S[i][j] = Math.max(c.diagonal, c.up, c.left);
    }
  }
  return S;
}

// The three ways to reach cell (i, j), for i, j >= 1.
function candidates(S, sample, reference, i, j, sc) {
  const same = sample[i - 1] === reference[j - 1];
  return {
    same,
    diagonal: S[i - 1][j - 1] + (same ? sc.match : sc.mismatch),
    up: S[i - 1][j] + sc.gap,   // extra letter in the sample  = insertion
    left: S[i][j - 1] + sc.gap, // letter missing in the sample = deletion
  };
}

// Step 2: the answer is the largest value in the last row (leftmost if tied).
function bestEnd(S) {
  const last = S[S.length - 1];
  const score = last.reduce((a, b) => Math.max(a, b));
  return { score, column: last.indexOf(score), ties: last.filter(v => v === score).length };
}

// Step 3: walk back to the top row, preferring diagonal, then up, then left.
function traceBack(S, sample, reference, endColumn, sc) {
  let i = sample.length, j = endColumn;
  const path = [[i, j]], columns = [];
  while (i > 0) {
    const c = j > 0 ? candidates(S, sample, reference, i, j, sc) : null;
    if (c && S[i][j] === c.diagonal) {
      columns.push({ type: c.same ? "match" : "substitution", ref: reference[j - 1], alt: sample[i - 1], pos: j });
      i--; j--;
    } else if (!c || S[i][j] === c.up) {
      columns.push({ type: "insertion", ref: "-", alt: sample[i - 1], pos: j }); // sits after position j
      i--;
    } else {
      columns.push({ type: "deletion", ref: reference[j - 1], alt: "-", pos: j });
      j--;
    }
    path.push([i, j]);
  }
  return { path, columns: columns.reverse(), startColumn: j };
}

// Step 4: turn alignment columns into a list of mutations; neighbouring gaps become one event.
function listMutations(columns) {
  const out = [];
  let previous = null;
  for (const c of columns) {
    if (c.type !== "match") {
      if (previous && previous.type === c.type && c.type !== "substitution") {
        const e = out[out.length - 1];
        if (c.type === "insertion") e.alt += c.alt;
        else { e.ref += c.ref; e.end = c.pos; }
      } else {
        out.push({
          type: c.type, start: c.pos, end: c.pos,
          ref: c.type === "insertion" ? "" : c.ref,
          alt: c.type === "deletion" ? "" : c.alt,
        });
      }
    }
    previous = c;
  }
  return out;
}

function findMutations(sample, reference, sc = DEFAULT_SCORING) {
  const S = fillTable(sample, reference, sc);
  const end = bestEnd(S);
  const { path, columns, startColumn } = traceBack(S, sample, reference, end.column, sc);
  const matches = columns.filter(c => c.type === "match").length;
  return {
    S, path, columns, score: end.score, ties: end.ties,
    regionStart: startColumn + 1, regionEnd: end.column, // counted from 1, inclusive
    mutations: listMutations(columns),
    differences: columns.length - matches,
    identity: matches / columns.length,
  };
}

// Lets test.js load this file in Node; browsers skip it.
if (typeof module !== "undefined") module.exports = { findMutations, DEFAULT_SCORING };
