# BIF 413: every algorithm in the lectures

Explanations and pseudocode are reworded, not copied. Slide or page numbers are in brackets.

**Source codes**

| Code | File |
|---|---|
| L1 | BIF413_Lecture_Foundations.pptx |
| L2 | Lecture2_Strings_and_Searching_DNA.pptx + Lecture2_Notes.docx |
| L3 | Lecture3_Finding_Hidden_Messages_in_DNA.pptx |
| L5 | Lecture5_Comparing_Sequences.pdf |
| L6a | Lecture6_Assembling_Genomes.pdf |
| L6b | Lecture 6-assembling-genomes.pdf |
| SM | string_matching_made_simple.pdf |
| ST | Suffix_Tries_and_Trees.pdf |
| CM | suffixtrees.pdf (CMSC 423) |
| G1, G2 | Googling Genomes, parts 1 and 2 |

**Symbols:** T = text of length n, P = pattern of length m, σ = alphabet size (4 for DNA), k = k-mer length or mismatch limit.
**Indexing differs between lectures:** L2 counts from 1; SM, G1 and G2 count from 0. Each section follows its own lecture.

## Contents

1. [Foundations](#1-foundations)
2. [Exact string matching](#2-exact-string-matching)
3. [Approximate matching](#3-approximate-matching)
4. [Motif finding](#4-motif-finding)
5. [Sequence alignment](#5-sequence-alignment)
6. [Genome assembly](#6-genome-assembly)
7. [Suffix tries and suffix trees](#7-suffix-tries-and-suffix-trees)
8. [Suffix arrays, LCP and RMQ](#8-suffix-arrays-lcp-and-rmq)
9. [Burrows–Wheeler transform](#9-burrowswheeler-transform)
10. [Named but not taught](#10-named-but-not-taught)
11. [Complexity cheat sheet](#11-complexity-cheat-sheet)
12. [Mistakes found in the slides](#12-mistakes-found-in-the-slides)

---

## 1. Foundations

### 1.1 Find the maximum [L1 s49, s61]
```
max ← A[1]
for i = 2..n: if A[i] > max: max ← A[i]
return max
```
O(n). Invariant: `max` is the largest value seen so far. Example: [4,7,2,9,5] gives 4, 7, 7, 9, 9.

### 1.2 Linear search [L1 s63–67]
Check items one by one. O(n); works on unsorted data.

### 1.3 Binary search [L1 s63–67]
Needs a **sorted** list. Compare with the middle item and discard half each time.
```
lo ← 1; hi ← n
while lo ≤ hi:
    mid ← ⌊(lo+hi)/2⌋
    if A[mid] = x: return mid
    if A[mid] < x: lo ← mid+1  else: hi ← mid−1
return not found
```
O(log n). Example: 13 in [1,3,5,7,9,11,13,15] checks 7, 11, 13.

### 1.4 Merge sort (divide and conquer) [L1 s65–66]
Split in half, sort each half, merge the two sorted halves by repeatedly taking the smaller front item.
T(n) = 2T(n/2) + n = O(n log n). Example: [38,27,43,3] → [27,38], [3,43] → [3,27,38,43].

### 1.5 Greedy coin change [L1 s69]
Repeatedly take the largest coin that fits. Fast, but **not always optimal**.
- Coins {25,10,5,1}, 30¢: 25+5, optimal.
- Coins {25,10,1}, 30¢: greedy gives 6 coins (25+1+1+1+1+1); the best is 3 (10+10+10).

### 1.6 Fibonacci with dynamic programming [L1 s71]
Plain recursion recomputes the same values and is exponential. Storing each value makes it O(n).
```
F[0] ← 0; F[1] ← 1
for i = 2..n: F[i] ← F[i−1] + F[i−2]
```

### 1.7 Basic DNA string operations [L1 s19, s29–34; L2]
| Operation | How | Example |
|---|---|---|
| Reverse complement | Complement each base (A↔T, C↔G), then reverse | GACT → AGTC |
| Transcription | Replace T with U | ATG → AUG |
| Translation | Read codons from AUG until UAA, UAG or UGA | ATG GTG CTG … → MVL… |
| k-mer enumeration | Slide a window of k; gives n−k+1 k-mers | GGCATTAC, k=3 → GGC, GCA, CAT, ATT, TTA, TAC |
| ORF finding | In each of 6 frames, scan from ATG to the next in-frame stop | |
| 2-bit encoding | Store A, C, G, T as 0, 1, 2, 3 | |
| Both-strand search | Search for P and for its reverse complement | |

**Design paradigms** [L1 s62–73]: brute force, divide and conquer, greedy, dynamic programming.

---

## 2. Exact string matching

Running example [L2]: P = ACACAG, T = CATATGTACACACAGA. The match starts at position 10 (counting from 1).

### 2.1 Naive / brute force [L1 s72; L2 Alg 2.1; SM p7–8]
```
for j = 0..n−m:
    i ← 1
    while i ≤ m and T[j+i] = P[i]: i++
    if i = m+1: report j+1
```
Worst case O(nm), for example P = aaa…c in T = aaa…a. Best case O(n). Space O(1).

### 2.2 Boyer–Moore–Horspool [L2 Alg 2.2–2.3]
Compare right to left. After each window, shift using the text letter under the window's **last** position.

Preprocess: λ(c) = rightmost position of c in P[1..m−1], or 0 if absent.
```
λ(c) ← 0 for every c
for i = 1..m−1: λ(P[i]) ← i

j ← 0
while j ≤ n−m:
    i ← m−1
    while i ≥ 0 and P[i+1] = T[j+i+1]: i--
    if i < 0: report j+1
    j ← j + m − λ(T[j+m])
```
Preprocessing O(m+σ). About O(n/m) in good cases, O(nm) worst.
Example: λ(A)=5, λ(C)=4, λ(G)=λ(T)=0. Windows j = 0 → 6 → 7 → 9, match at 10.

### 2.3 Matching with a DFA [SM p9–11]
State q = length of the longest prefix of P that ends at the current text position. Read each letter once and follow one transition; reaching state m means a match.

```
build:  δ[0][P[0]] ← 1; all other δ[0][c] ← 0; x ← 0
        for q = 1..m:
            for each letter c: δ[q][c] ← δ[x][c]
            if q < m: δ[q][P[q]] ← q+1;  x ← δ[x][P[q]]
search: q ← 0
        for i = 0..n−1: q ← δ[q][T[i]]; if q = m: report i−m+1
```
The slides show the table but not how to build it; the build step above is the standard one. Time O(n + mσ), space O(mσ).

Table for ABA: state 0: A→1, B→0. State 1: A→1, B→2. State 2: A→3, B→0. The slide keeps state 3 on 3, which finds only the first match. To find all matches, use A→1, B→2 there, as the build step does.

### 2.4 Knuth–Morris–Pratt (KMP) [L2 Alg 2.6; SM p12–15]
Never move backward in the text. On a mismatch, fall back to the longest **border** (a proper prefix that is also a suffix) of what already matched.

```
failure table (P counted from 1):
    fail[1] ← 0
    for q = 2..m:
        k ← fail[q−1]
        while k > 0 and P[k+1] ≠ P[q]: k ← fail[k]
        if P[k+1] = P[q]: fail[q] ← k+1  else: fail[q] ← 0

search:
    q ← 0
    for i = 1..n:
        while q > 0 and P[q+1] ≠ T[i]: q ← fail[q]
        if P[q+1] = T[i]: q ← q+1
        if q = m: report i−m+1;  q ← fail[q]
```
Time O(n+m), space O(m). L2 calls the table `prefixtab`.

| Pattern | Table |
|---|---|
| ACACAG | 0 0 1 2 3 0 |
| ABABABA | 0 0 1 2 3 4 5 |
| ABABACA | 0 0 1 2 3 0 1 |

### 2.5 Rabin–Karp [L2]
Compare hash values and check the letters only when hashes agree. The next window's hash comes from the previous one in O(1).
```
h ← 4^(m−1) mod q                 (A=0, C=1, G=2, T=3)
compute hash(P) and hash of the first window
for each shift s:
    if hashes are equal: compare the letters; report if equal
    hash ← ( 4·(hash − T[s+1]·h) + T[s+m+1] ) mod q
```
Expected O(n+m), worst O(nm), space O(1). Good for many patterns of the same length.
Example: q=11, P=CGT, T=ACGTA. hash(P)=5; windows hash to 6, 5, 0, so the match is at position 2.

### 2.6 Aho–Corasick: many patterns at once [L2 s74–75; SM p16–17]
1. Put all patterns in a **trie**.
2. In breadth-first order add **failure links**: each node points to the longest proper suffix of its string that is also in the trie.
3. Add **output links** so shorter patterns ending inside a longer one are reported.
4. Read T once. Follow the matching edge; if there is none, follow failure links.

```
u ← root
for i = 0..n−1:
    while u ≠ root and u has no edge T[i]: u ← fail[u]
    if u has edge T[i]: u ← that child
    report every pattern in output[u]
```
O(M + n + number of matches), where M = total pattern length.
Example: USHERS with {SHE, HE, HERS} gives SHE at 1, HE at 2, HERS at 2.

### 2.7 Z-algorithm [L2 s76]
Z[i] = length of the longest match between S and the suffix of S starting at i. Keep the rightmost matched box [l, r) and reuse it. Run on S = P$T; any Z[i] ≥ m marks a match.
```
l ← r ← 0
for i = 1..|S|−1:
    if i < r: Z[i] ← min(r−i, Z[i−l])
    while i+Z[i] < |S| and S[Z[i]] = S[i+Z[i]]: Z[i]++
    if i+Z[i] > r: l ← i; r ← i+Z[i]
```
O(n+m).

---

## 3. Approximate matching

### 3.1 Hamming distance [L2; L5 p6; SM p20]
Count the positions where two **equal-length** strings differ. O(m). Example: ACGTA vs ACATA = 1.

### 3.2 Naive k-mismatch search [L2; SM p20]
At each start position compute the Hamming distance and report it if ≤ k. O(nm).

### 3.3 Kangaroo jumps with LCE [SM p21]
LCE(i, j) = how many letters match starting from T[i] and P[j]. Jump over whole matching runs, one mismatch at a time.
```
for each start i:
    q ← 0; errors ← 0
    loop:
        q ← q + LCE(T from i+q, P from q)
        if q ≥ m: report i; stop
        errors++; q++
        if errors > k: stop
        if q ≥ m: report i; stop
```
O(n+m) preprocessing for O(1) LCE queries (section 8.6), then O(nk).

### 3.4 Seed and extend [SM p22–23]
Pigeonhole: with at most k mismatches, cutting P into k+1 pieces leaves at least one piece exact.
1. Split P into k+1 pieces (seeds).
2. Find exact occurrences of each seed.
3. Check the whole pattern at each candidate and keep those with ≤ k mismatches.

Finds everything for substitutions; worst case O(nm), usually much faster. Example: k=1, ACGTAC → ACG and TAC.

**FASTA and BLAST** [SM p23] build on this idea: find seeds, extend, score. They are heuristics, so they can miss the best alignment.

---

## 4. Motif finding

All from L3. Input: t DNA sequences of length n. Find one k-mer in each so that they resemble one another most.

### 4.1 Count → profile → consensus → score
1. **Count** each base in each column.
2. **Profile** = counts divided by t.
3. **Consensus** = the most common base in each column.
4. **Score** = letters that disagree with the consensus (lower is better).

Example: ACGT, ACGA, ACTT, AGGT, ACGT gives consensus ACGT, score 3.
Column **entropy** H = −Σ p·log₂p also measures conservation: 0 is fully conserved, 2 is random.

### 4.2 Brute-force motif search
Score every choice of one start position per sequence. (n−k+1)^t choices, O(tk) each. The problem is NP-hard.

### 4.3 Median string
Search over patterns instead of positions.
```
for each of the 4^k words w:
    d(w) ← Σ over sequences of the smallest Hamming distance from w to any k-mer in it
return the w with smallest d(w)
```
O(4^k · n · t · k), or O(4^k · n · t) for fixed k as on the slide. Gives the same best score as 4.2.

### 4.4 Profile-most-probable k-mer
The probability of a k-mer is the product of its column probabilities. Pick the k-mer with the highest one.
Example (profile from 4.1): P(ACGT) = 0.512, P(ACGA) = 0.128.

### 4.5 Laplace pseudocounts
Add 1 to every count before dividing, so one unseen base does not force the product to 0. With 5 motifs each column then sums to 9.

### 4.6 Greedy motif search
```
best ← first k-mer of every sequence
for each k-mer w in sequence 1:
    motifs ← [w]
    for i = 2..t:
        build a profile from motifs (with pseudocounts)
        add the profile-most-probable k-mer of sequence i
    if score(motifs) < score(best): best ← motifs
return best
```
Fast, but depends on sequence order and can stop at a local optimum.

### 4.7 Randomized motif search
```
motifs ← a random k-mer from each sequence;  best ← motifs
loop:
    profile ← profile(motifs)
    motifs ← profile-most-probable k-mer of every sequence
    if score(motifs) < score(best): best ← motifs
    else: return best
```
Repeat about 1000 times from new random starts and keep the best. If one run succeeds with probability 0.1, R runs all fail with probability 0.9^R.

### 4.8 Gibbs sampler
Changes **one** motif per step, and picks it at random rather than always taking the best.
```
motifs ← a random k-mer from each sequence;  best ← motifs
repeat R times:
    i ← random sequence
    profile ← profile of all motifs except motif i (with pseudocounts)
    motif i ← random k-mer of sequence i, weighted by its profile probability
    if score(motifs) < score(best): best ← motifs
return best
```
The random choice lets it escape local optima.

### 4.9 Null-model check
Shuffle the sequences, rerun the search and compare scores. A real motif should score clearly better than the shuffled data.

---

## 5. Sequence alignment

All from L5 unless marked. A and B have lengths n and m.

### 5.1 Dot plot [p9]
Put a dot wherever A[i] = B[j]. Diagonals show similar regions; parallel diagonals show repeats. O(nm).

### 5.2 Edit distance (Levenshtein) [p14–20]
```
D(i,0) = i;  D(0,j) = j
D(i,j) = min( D(i−1,j) + 1,                    deletion
              D(i,j−1) + 1,                    insertion
              D(i−1,j−1) + (0 if A[i]=B[j] else 1) )
answer = D(n,m);  trace back from (n,m) to (0,0) for the alignment
```
O(nm) time and space. Example: kitten → sitting = 3.

**LCS** [p10] is the version that allows only insertions and deletions.

### 5.3 The three alignment types

Same recurrence for all: S(i,j) = max( S(i−1,j−1) + score(A[i],B[j]), S(i−1,j) + gap, S(i,j−1) + gap ).

| | Global: Needleman–Wunsch [p24–25] | Local: Smith–Waterman [p26–27] | Fitting / semilocal [p28–29; SM p19] |
|---|---|---|---|
| Finds | Best end-to-end alignment | Best-matching pair of regions | All of A inside a part of B |
| Top row | j·gap | 0 | 0 |
| Left column | i·gap | 0 | i·gap |
| Extra rule | none | also take max with 0 | none |
| Answer | bottom-right cell | largest cell anywhere | largest cell in the last row |
| Traceback ends | (0,0) | first 0 | top row |
| Example (+1/−1/−1) | AGCT, AGT = 2 | GACGT, ACG = 3 | ACG in TTACGTT = 3 |

All are O(nm).

### 5.4 Substitution matrices [p32–33]
Replace match/mismatch with a table (BLOSUM62, PAM). Entries are log-odds scores: positive if the pair appears in related proteins more often than by chance.

### 5.5 Affine gaps: Gotoh [p34–36]
A gap of length L costs g0 + L·g, so one long gap is cheaper than many short ones. Keep three tables:
```
M(i,j) = score(A[i],B[j]) + max(M, X, Y)(i−1,j−1)      ends in a match/mismatch
X(i,j) = max( M(i−1,j) − g0 − g,  X(i−1,j) − g )       ends in a gap in B
Y(i,j) = max( M(i,j−1) − g0 − g,  Y(i,j−1) − g )       ends in a gap in A
```
Still O(nm). To let a gap in one string directly follow a gap in the other, also allow X↔Y moves at opening cost.
Example, g0=10, g=1, five gap letters: one gap costs 15; five separate gaps cost 55.

### 5.6 Score only, in linear space [p39]
Each row needs only the row above, so keep two rows. O(nm) time, O(min(n,m)) space, but no traceback.

### 5.7 Hirschberg: full alignment in linear space [p40–41]
```
split A in the middle
L ← last row of scores for (first half of A) against B
R ← last row of scores for (second half reversed) against (B reversed)
j* ← column with the largest L[j] + R[m−j]
recurse on (first half, B[1..j*]) and (second half, B[j*+1..m])
```
O(nm) time (about twice the work), linear space.

### 5.8 Faster than quadratic? [p42]
- **Four Russians:** precompute all small blocks of the table. O(n²/log² n).
- **Backurs–Indyk:** a clearly sub-quadratic algorithm, O(n^(2−ε)), is impossible if the SETH conjecture holds.

### 5.9 Multiple sequence alignment [p44–45]
- **Exact:** k-dimensional DP with sum-of-pairs scoring. About O(n^k); NP-hard in general.
- **Center-star approximation:**
  1. Compute all pairwise distances.
  2. Choose the sequence with the smallest total distance to the others as center.
  3. Align each other sequence to the center and merge. Once a gap is added, keep it.

  Cost is at most 2 − 2/k times the optimum.
- **Progressive tools** named: CLUSTAL, MUSCLE, MAFFT.

---

## 6. Genome assembly

### 6.1 k-mer composition [L6a p8; L6b p10–12]
List all k-mers of a string, keeping duplicates. Assembly is the reverse: find a string with a given composition.

### 6.2 Greedy extension [L6a p10; L6b p17–23]
Keep adding any read that overlaps the end. Fails at repeats: a wrong choice hits a dead end or leaves reads unused.

### 6.3 Overlap graph and Hamiltonian path [L6a p12–15; L6b p27–34]
- Node = read. Edge u→v if the last k−1 letters of u equal the first k−1 of v.
- Assembly = a path visiting every **node** once (Hamiltonian path).
- NP-complete, and the answer may not be unique.

Example: {TAA, AAT, ATG, TGT, GTT} → TAATGTT.

### 6.4 De Bruijn graph [L6a p18–20; L6b p42]
```
for each k-mer R:
    add an edge from R's first k−1 letters to R's last k−1 letters
merge nodes with equal labels; keep parallel edges
```
Assembly = a path using every **edge** once (Eulerian path), which is easy to find.

### 6.5 Euler's condition [L6a p21–22; L6b p46, p49]
For a directed graph whose edges are connected:
- **Cycle:** in-degree = out-degree at every node.
- **Path:** the same, except one start node with out − in = +1 and one end node with out − in = −1.

For an undirected graph: 0 or 2 nodes of odd degree.

### 6.6 Hierholzer's algorithm [L6a p23–24; L6b p48–49]
Walk unused edges until stuck, then splice in loops from nodes that still have unused edges. With a stack:
```
stack ← [start]          (the node with out−in = +1, if there is one)
path ← []
while stack is not empty:
    v ← top of stack
    if v has an unused outgoing edge v→w: mark it used; push w
    else: pop v and append it to path
return path reversed
```
O(V+E). Example [L6a]: A→B→C→A with B→D→B gives A→B→D→B→C→A.

### 6.7 Space-efficient Hierholzer [L6b p50–70]
The usual stack can hold one entry per edge. This version uses O(n log m) bits and the same linear time.
1. Walk **backward** over unused incoming edges.
2. The edge that first reaches a vertex is **red** (at most one per vertex, so it is stored directly).
3. An edge reaching an already seen vertex is **green**.
4. When stuck, go back along a used edge, choosing green before red, and output it.

Because the search ran backward, edges come out in forward order. Position in the adjacency list shows which edges were visited, so no per-edge marks are needed.

### 6.8 k-universal strings [L6a p17; L6b p38–43]
Shortest string containing every possible k-mer. Build the de Bruijn graph of all σ^k k-mers; every node is balanced, so take an Eulerian cycle.
Example: k=3, binary: circular 00011101, or 0001110100 written in a line.

### 6.9 Practical assembly steps [L6a p28–32; L6b p71–75]
- **Contigs:** output paths up to each branch instead of forcing one full genome.
- **Error cleaning:** remove dead-end tips and bubbles with low coverage.
- **Read breaking:** cut reads into shorter k-mers to get full coverage.
- **Choosing k:** small k tangles repeats; large k leaves gaps.
- **Read pairs:** known spacing helps cross repeats.
- **Both strands:** also use reverse complements.
- **Transitive reduction:** remove overlap edges already implied by others. Overlap graphs also handle inexact overlaps better.

---

## 7. Suffix tries and suffix trees

Key fact: **every substring is a prefix of some suffix.** Append a unique end marker `$` so that each suffix ends at its own leaf.

### 7.1 Naive suffix trie [ST p9, p36]
Insert every suffix letter by letter. O(n²) time and space.
Example: aⁿbⁿ gives (n+1)² nodes, so aaabbb gives 16.

### 7.2 Building the trie with suffix links [CM p20–33; ST p29–35]
A **suffix link** goes from the node for xα to the node for α (drop the first letter). To add letter c, visit the suffixes from longest to shortest.
```
for each next letter c:
    cur ← node of the longest suffix;  prev ← none
    while cur has no edge c:
        create new node r with edge cur –c→ r
        if prev exists: link[prev] ← r
        prev ← r
        if cur is root: break
        cur ← link[cur]
    if prev exists:
        if prev is root's child by c, created just now: link[prev] ← root
        else: link[prev] ← child of cur by c
    longest ← child of longest by c
```
Stopping early is safe: if αc exists, every shorter suffix of it does too. Time is proportional to the trie's size.
**The Python on CM p25 has a bug here; see section 12.** The pseudocode above is corrected.

### 7.3 Queries [CM p5–18; ST p13–21]

| Question | Method |
|---|---|
| Is q a substring? | Follow q from the root; yes if you never get stuck. O(\|q\|) |
| Is q a suffix? | Follow q, then check for an edge `$` |
| How often does q occur? | Follow q, count leaves below |
| Longest repeated substring | Deepest node with at least 2 leaves below (BANANA → ANA) |
| Alphabetically first suffix | Always take the smallest edge |
| Longest common substring with q | See 7.4 |

### 7.4 Longest common substring by walking [CM p17–18; ST p20–21]
Follow q through the trie. At a dead end, record the depth, follow the suffix link (drops one letter from the front) and continue. Return the longest match.
Example: T = abaaba$, q = bbaa → baa.

### 7.5 Suffix tree: compressing the trie [CM p35–37; ST p37–46]
1. Merge every chain of one-child nodes into one edge.
2. Label edges with an index range [i, j] into the text, not a copy.

n leaves, and every inner node branches, so O(n) space. Search still takes O(m).

### 7.6 Ukkonen's algorithm [CM p38; ST p36, p47]
Builds the suffix tree directly, left to right, in O(n). Same idea as 7.2, but trie nodes in the middle of an edge are represented as pairs (real node, remaining string). The lectures give the idea only, not the full steps.

### 7.7 Generalized suffix tree [CM p40–44; ST p51–52]
Holds several strings.
1. Join them with different markers: s1#1s2#2s3#3.
2. Build one suffix tree.
3. Cut each leaf label after its first marker, so it shows which string it belongs to.

Uses:
- **Longest common substring:** deepest node with leaves from every string.
- **Which strings contain q:** follow q, list the markers below.

### 7.8 Longest common extension (LCE) with a tree [CM p45–46; ST p55; G1 p9–11]
Build the generalized suffix tree and preprocess it for constant-time lowest common ancestor (LCA). LCE(i, j) = string depth of the LCA of leaves i and j. O(n) preprocessing, O(1) per query.

### 7.9 All maximal even palindromes [CM p47–48; ST p56]
```
Sr ← reverse of S;  prepare LCE queries on S and Sr
for each center i: half-length ← LCE(S from i, Sr from n−i)
```
O(n) total.

---

## 8. Suffix arrays, LCP and RMQ

Running example, from 0: banana$

| Rank r | L[r] | Suffix | LCP[r] | BWT B[r] |
|---|---|---|---|---|
| 0 | 6 | $ | 0 | a |
| 1 | 5 | a$ | 0 | n |
| 2 | 3 | ana$ | 1 | n |
| 3 | 1 | anana$ | 3 | b |
| 4 | 0 | banana$ | 0 | $ |
| 5 | 4 | na$ | 0 | a |
| 6 | 2 | nana$ | 2 | a |

### 8.1 Suffix array and its inverse [ST p57–58; G1 p6–7]
**L** = start positions of the suffixes in sorted order. **R** is the inverse: R[L[r]] = r; here R = [4,3,6,2,5,1,0].
The lectures state that L can be built in O(n) but give no construction algorithm.

### 8.2 LCP array [ST p59; G1 p14]
LCP[r] = number of shared starting letters between the suffixes at ranks r−1 and r. Its maximum gives the longest repeated substring.

### 8.3 Binary search on the suffix array [G2 p6–8]
Suffixes starting with P form one block of rows; binary search finds its start. O(m log n).

### 8.4 Enhanced suffix array (ESA) search [G2 p9–19]
Avoids re-reading letters of P. Keep the two fences a and b, and how many letters of P each matches (ℓa, ℓb).
```
m' ← middle of a and b
if ℓa = ℓb: compare P with the middle suffix starting at letter ℓa
if ℓa > ℓb: h ← LCP(suffix a, middle suffix)         (one RMQ)
    h > ℓa: P lies after the middle:  a ← m'          (0 letters read)
    h < ℓa: P lies before the middle: b ← m', ℓb ← h  (0 letters read)
    h = ℓa: compare starting at letter ℓa
if ℓb > ℓa: the mirror image, using LCP(middle suffix, suffix b)
```
O(m + log n). To list all matches, go down from the first matching row while LCP[r] ≥ m.
Slide example: searching for `anarchy` takes 8 letter comparisons instead of 15.

### 8.5 Range minimum query (RMQ) [G1 p12–42]
Given a fixed array A, return the **position** of the smallest value in A[i..j], leftmost on ties.

| Method | Preprocessing | Query |
|---|---|---|
| Scan each time [p18] | O(1) | O(n) |
| Store all pairs [p19] | O(n²) | O(1) |
| Sparse table [p20–27] | O(n log n) | O(1) |
| Blocks + Cartesian trees [p28–42] | O(n) | O(1) |

**Sparse table:** store answers only for lengths that are powers of two.
```
M[i,0] ← i
M[i,k] ← better( M[i,k−1], M[i+2^(k−1), k−1] )
query: k ← ⌊log₂(j−i+1)⌋;  return better( M[i,k], M[j−2^k+1, k] )
```
The two blocks may overlap; that does not change a minimum. Example: A = [6,3,2,2,5,1,7], RMQ(1,6) = 5.

**Cartesian tree:** the root is the leftmost minimum; build left and right parts recursively. RMQ(i,j) = LCA of nodes i and j. Arrays with the same tree shape have the same RMQ answers.

**Linear-time RMQ:**
1. Cut A into blocks of about ¼·log₂ n.
2. Build a sparse table over the block minima.
3. Build one lookup table per tree shape and share it between blocks (only O(√n) shapes).
4. Query = best of the left edge, the middle blocks and the right edge.

### 8.6 LCE from RMQ [G1 p15–16, p43]
For i ≠ j: LCE(i,j) = the minimum of LCP over ranks min(R[i],R[j])+1 to max(R[i],R[j]). O(n) preprocessing, O(1) per query.
Example: LCE(1,3) in banana$ = 3. If i = j, the answer is the remaining suffix length.

---

## 9. Burrows–Wheeler transform

All from G2.

### 9.1 BWT by sorting rotations [p26–28]
List all rotations of T$, sort them, read the last column. banana$ → **annb$aa**.

### 9.2 BWT from the suffix array [p29–37]
B[r] = T[L[r] − 1], or $ when L[r] = 0. O(n) once L is known.

### 9.3 Run-length encoding [p39–40]
Equal letters gather into runs in the BWT, so store (letter, length): lllaaa → (l,3)(a,3). Repetitive text gives few runs.

### 9.4 LF-mapping [p43–44, p54]
The i-th copy of a letter in the last column B is the same text letter as its i-th copy in the first column F.
LF(r) = C[c] + rank_c(B, r), where c = B[r], C[c] = number of smaller letters in B, and rank_c(B, r) = copies of c in B **before** row r.
Example: LF(5) = 1 + 1 = 2.

### 9.5 Inverting the BWT [p42–55]
```
r ← 0; text ← "$"
while B[r] ≠ $:
    put B[r] in front of text
    r ← LF(r)
return text
```
O(n). With stored bookmark rows you can decode just a piece.
Answer to the exercise on p56: `ard$rcaaaabb` → **abracadabra$**.

---

## 10. Named but not taught

| Name | Where | Status |
|---|---|---|
| FM-index backward search | G2 p3, p5 | Listed as a learning objective, but the file ends after BWT inversion |
| Wavelet tree / rank queries | G2 p3 | Same; rank appears only inside the LF formula |
| BLAST, FASTA | L2; SM p23 | Idea only: seed, extend, score |
| CLUSTAL, MUSCLE, MAFFT | L5 | Names only |
| Linear-time suffix array construction | G1 p43 | Stated as possible |
| Constant-time LCA | CM p45; G1 p11 | Assumed as known |

**Backward search, added because the slides promise it** (standard version, not from the lectures):
```
lo ← 0; hi ← n                      rows [lo, hi) of the sorted rotations
for each letter c of P, from last to first:
    lo ← C[c] + rank_c(B, lo)
    hi ← C[c] + rank_c(B, hi)
    if lo ≥ hi: return 0 matches
return hi − lo matches
```
Here n counts the `$`. The text positions are L[lo..hi).

---

## 11. Complexity cheat sheet

| Problem | Algorithm | Time | Extra space |
|---|---|---|---|
| One exact pattern | Naive | O(nm) | O(1) |
| | Horspool | about O(n/m) to O(nm) | O(σ) |
| | DFA | O(n + mσ) | O(mσ) |
| | KMP | O(n+m) | O(m) |
| | Rabin–Karp | O(n+m) expected, O(nm) worst | O(1) |
| | Z-algorithm | O(n+m) | O(n+m) |
| Many exact patterns | Aho–Corasick | O(M + n + matches) | O(M) |
| Many queries, one text | Suffix tree | O(m) per query | O(n) |
| | Suffix array | O(m log n) per query | O(n) |
| | Enhanced suffix array | O(m + log n) per query | O(n) |
| Up to k substitutions | Kangaroo | O(n + m + nk) | O(n+m) |
| | Seed and extend | O(nm) worst | varies |
| Alignment | NW, SW, fitting, Gotoh | O(nm) | O(nm) |
| | Hirschberg | O(nm) | O(n+m) |
| Motifs | Brute force | O((n−k+1)^t · tk) | small |
| | Median string | O(4^k · n · t · k) | small |
| Assembly | Hamiltonian path | NP-complete | |
| | Eulerian path (Hierholzer) | O(V+E) | O(E) |
| BWT | Build from L, or invert | O(n) | O(n) |

---

## 12. Mistakes found in the slides

Check these with the instructor before relying on the slide version.

| Where | Slide says | Should be |
|---|---|---|
| **CM p25**, suffix-trie Python | If the loop stops at the root, the last suffix link always goes to the root | Only if the root's c-edge was created in this step. Otherwise link to `Root.children[c]`. As printed, the trie for `banana$` is missing `a$`, `na$` and `ana$` |
| **L5 p13**, number of alignment paths | 5×5: 8,989; 10×10: ~1.3×10⁹; 20×20: ~2.6×10²⁰ | 5×5: 1,683 (8,989 is 6×6); 10×10: ~8.1×10⁶; 20×20: ~2.6×10¹⁴ |
| **L3 s33–34**, pseudocounts | Uses AACT and ACAT for the same k-mer | 0 and 0.023 are for ACAT. AACT with pseudocounts is about 0.0046 |
| **L3 s32**, "profile after 4 picks" | Shows .8/.2 values | Those come from all 5 motifs. Four picks give .75/.25 |
| **L2 s88 notes**, λ for TACGTAC | Unsure of the values | A=6, C=3, G=4, T=5. A window ending in G shifts 7−4 = 3 |
| **L6b p15–23** | Assembly starts with TTA | TAA, as in the read list |
| **L6b p48**, Hierholzer | `G.adj[w]` when setting up vertex v; marks edges in a vertex-pair table | `G.adj[v]`. A true/false table also cannot represent parallel edges, so mark each edge separately |
| **ST p57**, suffix array of abaaba$ | Table leaves out `aaba$` (position 2) | Full array [6,5,2,3,0,4,1], correct on p58 |
| **CM p40** | Strings att, tag, gat, but builds with aat | Same first string in both places |
