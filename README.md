# Mutation finder

Finds where a short DNA sample fits in a longer reference and lists its substitutions, insertions and deletions. It uses **fitting (semilocal) alignment** from BIF 413 Lecture 5.

**Live page:** https://ahmed-saber-mohammed.github.io/algo_bif/

**Full report:** [REPORT.md](REPORT.md) explains how it works and what every button does.

**Run it locally:** download the repo and open `index.html` in a browser, keeping `align.js` beside it. Nothing to install, and it works offline.

**Test it:** `node test.js`

| File | Contents |
|---|---|
| `align.js` | The algorithm: fill the table, pick the best end, trace back, list mutations |
| `index.html` | The page and the full explanation ("How it works") |
| `test.js` | Tests `align.js` on the lecture example, known mutations, and random cases checked against brute force |
| `algorithms.md` | Reference notes on every algorithm in the BIF 413 lectures |

Time and memory are O(nm) for a sample of n letters and a reference of m letters. The page accepts up to 2,000 letters each and draws the table up to 3,000 cells.
