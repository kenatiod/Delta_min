# pell_level_search: consecutive smooth pairs by exact capped Pell search

This folder holds the program and data behind the OEIS sequence A402105, and the
smooth-pair checks used in the
[PrimeCompleteLean](https://github.com/kenatiod/PrimeCompleteLean) project.

| File | Contents |
| --- | --- |
| [`pell_level_search.c`](pell_level_search.c) | The search program (C, GMP, OpenMP) |
| [`a402105_from_hits.py`](a402105_from_hits.py) | Derives A402105 terms from the program's output, certifying only what the run covers |
| `pell_hits_*.csv.zip` | Hit files from the production runs (see Runs) |
| [`a002072_from_hits.py`](a002072_from_hits.py) | Cross-checks A002072 and A002071 against the hit files: for each r, the largest and the count of pairs whose greatest prime is at most prime(r), below the run's cap. Agreement certifies only that no larger such pair lies below the cap. |

## What it computes

A *consecutive smooth pair* is m ≥ 1 such that every prime factor of m(m+1) is
small. Write x = 2m + 1. Then x² − 1 = 4m(m+1) = D·y², where D is the squarefree
part of 4m(m+1). So every pair is a solution (x, y) of the Pell equation
x² − D·y² = 1, and each pair corresponds to exactly one D and one solution index j.
This is the classical method of Størmer (1897) and Lehmer (1964).

The program groups D values by their *D-level*: the index of D's largest prime
(prime(1) = 2). Running D-levels 1 through L, up to a cap on x, finds **every**
pair whose greatest prime factor is at most prime(L) and whose x is at most the cap.
That holds because such a pair's D uses only primes up to prime(L). The program
also finds some pairs with larger primes (those sitting in y), and reports them
too.

For each D the program:

1. skips D at once if √D exceeds the cap, since then the fundamental solution does too;
2. expands the continued fraction of √D in exact 192-bit integer arithmetic,
   stopping as soon as a convergent exceeds the cap;
3. computes the fundamental solution from the period;
4. walks the solutions x_j while x_j stays under the cap and j ≤ max(3, (P+1)/2),
   which is Lehmer's bound for P-smooth y, and records each x_j that is odd and
   has P-smooth y.

The loop arithmetic is fixed-width 192-bit, which limits the cap to log CAP < 130.
A faster 128-bit path is used automatically when log CAP ≤ 87.3. Each hit's
x and y, and its smoothness test, are computed in exact GMP arithmetic.

## Building

Linux:

```
gcc -O3 -march=native -fopenmp -o pell_level_search pell_level_search.c -lgmp -lm
```

macOS (Homebrew `gmp` and `libomp`):

```
clang -O3 -mcpu=native -Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include \
  -I/opt/homebrew/include -o pell_level_search pell_level_search.c \
  -L/opt/homebrew/opt/libomp/lib -lomp -L/opt/homebrew/lib -lgmp -lm
```

## Running

```
pell_level_search --levels A B (--cap-n N | --logcap X) [--smooth S]
                  [--part i --of k] [--out hits.csv] [--ckpt file]
```

| Option | Meaning |
| --- | --- |
| `--levels A B` | Search D-levels A through B |
| `--cap-n N` | Cap x at 2U + 1, where U is the largest m with m(m+1) < A002110(N+1). This covers every pair whose product lies in primorial intervals 1..N |
| `--logcap X` | Cap x at e^X instead |
| `--smooth S` | Record pairs whose greatest prime is at most prime(S) (default 60) |
| `--part i --of k` | Run part i (0-based) of k equal parts of every level, for example one part per machine |
| `--out` | Output CSV; hits are appended |
| `--ckpt` | Progress file. Rerunning with the same arguments resumes after the last finished batch |

The program uses one OpenMP thread per logical CPU by default. To set the
number, use OpenMP's environment variable, for example
`OMP_NUM_THREADS=8 ./pell_level_search ...`. Do this whenever two jobs share a
machine. Branches are scheduled dynamically, so slower cores simply take fewer.

Each level costs about twice the one before (measured ratio 1.97 per level).

## Output

One CSV row per pair found:

| Column | Meaning |
| --- | --- |
| `level_done_at` | D-level of the branch that found the pair |
| `n` | Primorial interval of m(m+1): A002110(n) ≤ m(m+1) < A002110(n+1) |
| `level` | Index k of the greatest prime factor of m(m+1), so that factor is prime(k) |
| `m` | The pair is (m, m+1) |
| `D` | Squarefree Pell parameter |
| `k` | Solution index j in D's Pell sequence |
| `omega` | Number of distinct prime factors of m(m+1) |
| `pc` | 1 if m(m+1) is prime-complete (`omega` = `level`), that is, m is in A141399 |
| `found_utc` | Time the row was written |

## A402105 from the hits

a(n) is the least k such that prime(k) is the greatest prime factor of m(m+1)
for some m with A002110(n) ≤ m(m+1) < A002110(n+1). It is the smallest `level`
among the rows with interval `n`.

A term is certified only when the run covers it. Suppose D-levels 1..L were all
run at `--cap-n N` or higher. For n ≤ N:

- if the smallest `level` found in interval n is at most L, that value is a(n);
- otherwise a(n) ≥ L + 1.

`a402105_from_hits.py` applies this rule:

```
python3 a402105_from_hits.py hits.csv --levels 40 --cap-n 40          # table
python3 a402105_from_hits.py hits.csv --levels 40 --cap-n 40 --bfile  # b-file lines
```

## Validation

- **Against A002072 and a brute-force search.** Levels 1–25 at log CAP = 46
  found 13,374 pairs. These reproduce A002072(1)–A002072(25) and agree with a
  brute-force search below 10⁶. They also contain all 28 known terms of A141399,
  each flagged `pc = 1`.
- **The two arithmetic paths agree.** The 128-bit and 192-bit paths give
  identical output at `--cap-n 42`, and a 1/4096 slice of level 40 matched an
  independent earlier run.
- **The A402105 rule.** Applied to an independent run of levels 1–30,
  `a402105_from_hits.py` reproduces a(1)–a(27) exactly, and correctly reports
  a(28) only as ≥ 31.

## Runs

| D-levels | Cap | Used for | Data file |
| --- | --- | --- | --- |
| 1–40 | `--cap-n 40` | a(1)–a(33); a(n) ≥ 41 for 34 ≤ n ≤ 40 | *(to add)* |
| 41 | `--cap-n 42` | With the run above: a(34) ≥ 42 | *(to add)* |
| 1–41 | `--cap-n 44` | Rerun at a common higher cap (in progress) | *(to add)* |
| 42 | `--cap-n 44` | a(34) and beyond (in progress, four parts) | `pell_hits_42.csv.zip` *(pending)* |

Each data file should be listed with its SHA-256 hash.

## Credits

`pell_level_search.c` and `a402105_from_hits.py` were written by Claude
(Anthropic) for Ken Clements in December 2026. The production runs were made
by Ken Clements.
