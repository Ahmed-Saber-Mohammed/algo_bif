# Mutation finder

Finds where a short DNA sample fits in a longer reference and lists its substitutions, insertions and deletions. It uses **fitting (semilocal) alignment** from BIF 413 Lecture 5.

**Live page:** https://ahmed-saber-mohammed.github.io/algo_bif/

**Run it locally:** open `index.html` in a browser. Nothing to install, and it works offline.

**Test it:** `node test.js`

| File | Contents |
|---|---|
| `index.html` | The whole project: algorithm (`<script id="algorithm">`), page, and full explanation ("How it works") |
| `test.js` | Tests that algorithm on the lecture example, known mutations, and random cases checked against brute force |

Time and memory are O(nm) for a sample of n letters and a reference of m letters. The page accepts up to 2,000 letters each and draws the table up to 3,000 cells.
