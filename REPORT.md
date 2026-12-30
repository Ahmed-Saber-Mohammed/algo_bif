# Mutation finder: project report

**Live page:** https://ahmed-saber-mohammed.github.io/algo_bif/

1. [What it does](#1-what-it-does)
2. [How it works](#2-how-it-works)
3. [Every button and control](#3-every-button-and-control)
4. [Reading the results](#4-reading-the-results)
5. [Messages you may see](#5-messages-you-may-see)
6. [The code](#6-the-code)
7. [Testing](#7-testing)
8. [Limits and next steps](#8-limits-and-next-steps)

## 1. What it does

You give it two DNA sequences: a long **reference** and a short **sample**. It finds where the sample fits in the reference and lists every difference:

| Mutation | Meaning |
|---|---|
| Substitution | One letter was replaced by another |
| Insertion | The sample has an extra letter |
| Deletion | The sample is missing a letter |

This is a small version of what read-mapping software does with real sequencing data.

![The page showing three mutations](images/result.png)

## 2. How it works

The algorithm is **fitting alignment**, also called semilocal alignment (BIF 413, Lecture 5). It is a dynamic programming method.

### Why not a normal search?
A normal search needs every letter to match, so one mutation makes it find nothing. One added or lost letter also shifts everything after it. This method can leave gaps, so it handles both.

### Step 1: score
Each aligned column adds to a score. By default a match is +1, and a mismatch or gap is −1. The best alignment has the highest score.

### Step 2: fill a table
Rows are sample letters and columns are reference letters. Cell `S[i][j]` is the best score for the first `i` sample letters, ending at reference position `j`. It is the largest of three values:

| Coming from | Calculation | Meaning |
|---|---|---|
| Diagonal | `S[i-1][j-1]` + match or mismatch | Pair the two letters |
| Above | `S[i-1][j]` + gap | Insertion |
| Left | `S[i][j-1]` + gap | Deletion |

The edges are set first:
- **Top row = 0**, so the sample can start anywhere for free.
- **Left column = i × gap**, because every sample letter must be used.

### Step 3: find the end
The answer is the largest value in the **last row**. If there is a tie, the leftmost is used.

### Step 4: walk back
From that cell, move to whichever neighbour produced the value, until the top row. If several fit, the order is diagonal, above, left. Each move is a match, substitution, insertion or deletion. Neighbouring gaps are joined into one mutation.

### Worked example: the sickle-cell change
The reference is the first 42 letters of the beta-globin coding sequence, and the sample is `CTGACTCCTGTGGAGAAG` (18 letters).

- The table has 18 × 42 = 756 cells.
- At sample letter 11 (T) and reference position 20 (A), the letters differ. Diagonal gives 10 − 1 = 9, above gives 9 − 1 = 8, and left gives 9 − 1 = 8. The best is 9, a substitution.
- The best value in the last row is 16, at position 27: 17 matches minus 1 mismatch.
- Result: the sample fits positions 10 to 27, with **A → T at position 20**.

### Cost
For a sample of n letters and a reference of m letters, time and memory are both O(nm).

## 3. Every button and control

### Example buttons
Each one fills in both sequences and shows the result at once. The active example is purple. They don't change the scoring numbers.

| Button | What it shows | Result with default scoring |
|---|---|---|
| **Sickle-cell change** | The real A→T change that causes sickle-cell disease | 1 substitution at 20 |
| **Letter added** | An extra letter in the sample | 1 insertion (C after 20) |
| **Letter lost** | A letter missing from the sample | 1 deletion (A at 20) |
| **Several mutations** | All three kinds together | Substitution at 13, deletion at 21, insertion after 29 |
| **No mutation** | A perfect match | Exact match, positions 19 to 30 |
| **Unrelated DNA** | A sample that doesn't belong | No convincing match (52%) |
| **Lecture 5 example** | `ACG` in `TTACGTT` | Exact match, positions 3 to 5 |

### Inputs
The result updates as you type, so there is no "Run" button.

| Control | What it does |
|---|---|
| **Reference** | The long, known sequence. Up to 2,000 letters |
| **Sample** | The short sequence to look for. Up to 2,000 letters |
| **Match** | Points for equal letters. Whole number from 1 to 20 |
| **Mismatch** | Points for different letters. Whole number from −20 to −1 |
| **Gap** | Points for each added or lost letter. Whole number from −20 to −1 |

Small letters, spaces and line breaks are accepted. Changing the scores can change the answer: for example, a mild gap score with a harsh mismatch score favours gaps over substitutions.

### Table controls

![The table partly filled](images/table.png)

| Control | What it does |
|---|---|
| **Play** | Fills the table, then walks back along the best path. If already finished, it starts again. Large tables fill several cells at a time |
| **Pause** | Play becomes Pause while running. It stops at the current step |
| **Back** | One step back |
| **Next** | One step forward |
| **Slider** | Drag to any step |
| **Show result** | Jumps to the finished table with the path in yellow |
| **Any filled cell** | Click it to see its three calculations. "← used" marks the one chosen |
| **Arrow keys** | Move between filled cells once the table is selected |
| **How it works** (link at the top) | Goes to the full explanation |

## 4. Reading the results

- **Headline:** the number of mutations, an exact match, or no convincing match.
- **Summary:** the position in the reference, the score, the percentage of aligned columns that match, and whether an exact search would also succeed.
- **Alignment:** reference above, sample below. A line joins equal letters, red marks a difference, and "-" is a gap. Faded letters are nearby reference letters outside the match.
- **Mutation list:** position, change, type and meaning. Positions count from 1.

In the table, darker violet means a higher score. The red outline is the current cell, grey outlines are the three cells it was calculated from, and yellow is the best path.

## 5. Messages you may see

| Message | What to do |
|---|---|
| Enter a reference / sample sequence | Fill in the empty box |
| The … contains "N". Use only A, C, G and T | Remove that letter |
| The … has 2500 letters. The limit is 2000 | Shorten the sequence |
| Set match / mismatch / gap to a whole number… | Enter a whole number from −20 to 20 |
| Match must be above 0. Mismatch and gap must be below 0 | Fix the sign |
| No convincing match | Under 80% of the alignment matches, so mutations are not listed |
| The table is hidden… | There are over 3,000 cells. The result is still exact |

## 6. The code

| File | Contents |
|---|---|
| `align.js` | The algorithm |
| `index.html` | The page, its style, its controls and the explanation |
| `test.js` | The tests |

| Function in `align.js` | Job |
|---|---|
| `fillTable` | Step 2: builds the score table |
| `candidates` | Works out the three values for one cell |
| `bestEnd` | Step 3: finds the best cell in the last row |
| `traceBack` | Step 4: walks back and records each column |
| `listMutations` | Turns the columns into a list of mutations |
| `findMutations` | Runs all the steps |

## 7. Testing

Run `node test.js`. It checks:
- the lecture example, comparing every cell of the table
- three known mutations: a substitution, an insertion and a deletion
- 1,500 random cases, where the score must equal a separate brute-force answer, and applying the listed mutations to the reference must give back the sample

## 8. Limits and next steps

- It always finds a "best" place, even for unrelated DNA. The 80% cut-off is a simple rule of thumb.
- In a run such as AAA, it is impossible to say which A was lost.
- Mutations at the very ends of a sample are less certain.
- It checks one strand and one sample at a time.
- It is a teaching tool and says nothing about medical effects.

Possible next steps: search both strands, accept several samples, charge less for one long gap than for many short ones, and compare speed and memory with other algorithms.
