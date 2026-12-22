# A402105 and consecutive smooth pairs through Pell D-level 43

For each n ≥ 1, a(n) is the least prime index k for which some m ≥ 1 has
greatest prime factor of m(m+1) equal to prime(k) and
A002110(n) ≤ m(m+1) < A002110(n+1). Here prime(1) = 2 and
[A002110](https://oeis.org/A002110)(n) is the product of the first n primes.

**Results from the reported capped search**

* [Exact terms a(1) through a(33)](b402105.txt). The last four are 37, 37, 37 and 40.
* **a(n) ≥ 44 for 34 ≤ n ≤ 44**. This gives a(n) > n through n = 43 in this range.
  Equality at 44 remains possible. Lower bounds are excluded from the b-file.
* [Consolidated archive](pell_hits_1_43_cap44.csv.zip) with 272,702 distinct starts
  in one CSV. [File checksums](SHA256SUMS) cover the published files.

These are computer-assisted results. Lower bounds rely on execution of all
reported parts and the [large-quotient audit](Pell_43_shortcut_audit.md).
The checks below validate recorded rows and test a specific possible omission.
They cannot establish that all jobs ran to completion. No Lean verification
of the numerical search is claimed.

| n | Result | Witness m for the upper bound |
|---|---|---:|
| 30 | 37 | 259566383429239733051633 |
| 31 | 37 | 6318268857746831540296874 |
| 32 | 37 | 27129807647978258459761875 |
| 33 | 40 | 683232593267939977798585217 |
| 34 | 44 ≤ a(34) ≤ 63 | 20049014598843472138594133865 |
| 35 | 44 ≤ a(35) ≤ 77 | 354046192428372353190993359375 |

## Reproduce the checks

From this directory on macOS or Linux, use Python 3.9+ without optimization
flags. No third-party Python packages are required. Use a fresh temporary
directory to keep generated outputs separate.

~~~sh
set -e
shasum -a 256 -c SHA256SUMS
tmp=$(mktemp -d)
archive=pell_hits_1_43_cap44.csv.zip
python3 verify_pell_43.py "$archive"
python3 tight_pell_43.py
unzip -p "$archive" pell_hits_1_43_cap44.csv > "$tmp/hits.csv"
python3 a402105_from_hits.py "$tmp/hits.csv" --levels 43 --cap-n 44
python3 a402105_from_hits.py "$tmp/hits.csv" --levels 43 --cap-n 44 --bfile > "$tmp/terms"
cmp "$tmp/terms" b402105.txt
curl -fLsS https://raw.githubusercontent.com/michaelmross/grimm-minimal-repair/38d25956721e325531911ffccbaffc0cc9fa12ae/shortblock/extension/data/smooth151_pairs.txt -o "$tmp/ross.txt"
python3 compare_ross.py "$tmp/ross.txt" "$archive"
~~~

[verify_pell_43.py](verify_pell_43.py) checks the archive and CSV digests,
distinct starts, exact factorizations, intervals, D-levels, Pell indices
and flags. [tight_pell_43.py](tight_pell_43.py) implements the tighter
shortcut test. The original test through interval 44 checks 7,759,877
squares and the tighter one checks 139,484. Both find zero exact squares.

## Independent comparison with Michael M. Ross

Ross reports an exhaustive enumeration of 151-smooth consecutive pairs in
[Minimal Repair of Largest Prime Factors in Short Blocks](https://doi.org/10.5281/zenodo.24807959).
See the [computational supplement](https://doi.org/10.5281/zenodo.24808820)
and [pinned checksums](https://github.com/michaelmross/grimm-minimal-repair/blob/38d25956721e325531911ffccbaffc0cc9fa12ae/shortblock/extension/data/SHA256SUMS).

[compare_ross.py](compare_ross.py) verifies the reference file digest, then
tests smoothness directly on each archived m(m+1) by repeated gcd with
151#. It compares actual sets of m, independently of the recorded prime indices.

| Check | Result |
|---|---:|
| Ross starts | 86,125 |
| Archived 151-smooth starts | 86,125 |
| Only in Ross | 0 |
| Only in the archive's 151-smooth subset | 0 |
| Largest common start | 124225935845233319439173 |

The comparison reproduces a(1) through a(29). The largest product in the list
is below 113#, so Ross's completeness result implies **a(n) ≥ 37 for all n ≥ 30**.
The witnesses above then settle n = 30, 31, 32. The comparison does not
repeat Ross's exhaustive sweep or establish completeness above prime 151.

## Production archive and scope

| D-levels | Rows | Recorded history |
|---|---:|---|
| 1–41 | 202,653 | Common-cap rerun completed December 18, 2026 |
| 42 | 33,054 | Distributed jobs, combined with 1–41 to give 235,707 rows |
| 43 | 36,995 | Distributed jobs with hits dated December 16, 2026 |
| 1–43 | 272,702 | All 43 D-levels represented at `--cap-n 44` |

The cap covers m(m+1) < 197#, up to m = 6260637998571960507948431754364513186445.
The CSV SHA-256 is `45a4c55fbfd2f4d64e48b152b5f22340d7d4bdb4df18cb708f028e7aa30b3182`.

The earlier run notes list `--smooth 100` for 1–41. The archived rows for
those levels reach prime index 60 only. A fresh run of 1–12 with the corrected
source and `--smooth 60` reproduces all 1,246 rows ignoring timestamps and
order. At 100 it adds 202 rows, all above index 60. The exact historical
setting or filtering for 1–41 is therefore uncertain. Levels 42 and 43
each contain rows reaching index 100. The result uses only coverage through
index 43 (prime 191), below both cutoffs. Rows above that index supply
witnesses only.

The bound for 34–44 excludes 191-smooth products in [139#, 197#).
If such a pair existed, its squarefree D would be supported on the first
43 primes, so the capped search would have to record it. No such row occurs.
Intervals 34 and 35 have recorded minimum indices 63 and 77. Intervals
36–44 have no rows.

## Merging disjoint parts

[merge_pell_hits.py](merge_pell_hits.py) is a replacement utility for this
release. It shares the verifier's integer checks, accepts disjoint CSV files
in the format below, rejects repeated starts and missing levels, and writes
a new file ordered by D-level and m. It requires the 1–43 search domain,
intervals through 44 and prime indices at most 100. For example, with the
three local inputs named below, run

~~~sh
python3 merge_pell_hits.py --levels 1-43 --out merged.csv levels1_41.csv level42.csv level43.csv
~~~

Sorting the published data back into this format reproduces the CSV digest.
A new search will have different timestamps. Compare the first eight fields
after sorting and restrict comparisons to the common smoothness cutoff.
No historical job logs or raw part files are bundled.

## Mathematical context

For a prime-complete product in interval n, its prime index r satisfies
a(n) ≤ r ≤ n, since the product is divisible by the r-th primorial.
See the [Lean definition and conditional application to A141399](https://github.com/kenatiod/PrimeCompleteLean/blob/2f7002ad71b11f57199ee01024c79cab74d943da/PrimeComplete/OEIS/A402105.lean)
and the [Lean smooth-neighbor theorem](https://github.com/kenatiod/PellPrimeCoverage/blob/1d46eb918f37dd7848b914f0c4daf5c43084b782/PrimeComplete/Track2/General.lean#L20-L29).
The latter uses a normalized coefficient 2δ. The program uses the ordinary
squarefree D and checks odd x directly. For the target range even the
smallest possible positive fundamental unit, 2 + √3, raised to power 97
has x-coordinate above the cap. Thus 96 ordinary indices suffice here
regardless of normalization.

## What it computes

A *consecutive smooth pair* is m ≥ 1 such that every prime factor of m(m+1) is
small. Write x = 2m + 1. Then x² − 1 = 4m(m+1) = D·y², where D is the squarefree
part of 4m(m+1). So every pair is a solution (x, y) of the Pell equation
x² − D·y² = 1, and each pair corresponds to exactly one D and one solution index j.
This is the classical method of Størmer (1897) and Lehmer (1964).

The program groups D values by their *D-level*: the index of D's largest prime
(prime(1) = 2). Running D-levels 1 through L with S ≥ L, up to a cap on x, finds **every**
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

The loop arithmetic is fixed-width 192-bit, which limits the cap to CAP < 2^188.
A faster 128-bit path is used automatically when CAP has at most 126 bits. Each hit's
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

## Known issue in the December 13 source (found 18 Dec 2026)

In the 192-bit kernel, a partial quotient a ≥ 2^63 ended the
branch with the comment "h_n > CAP anyway". Since a ≤ a0 ≤ h, the next
convergent is only guaranteed to be ≥ 2^126, so the shortcut is safe only when
CAP < 2^126. The 128-bit kernel (used when CAP has at most 126 bits) never had
the shortcut. At `--cap-n 44` the cap has 134 bits, so the 192-bit kernel ran.

- **What could be lost.** A fundamental solution with x ≥ 2^126 + 1, so
  m(m+1) > 2^250 > A002110(43). Only intervals 43 and 44 can be affected, and only
  from branches with 2^126 ≤ D < (⌊CAP/2^63⌋ + 1)², which first occur at D-level 26.
- **The fix (source dated 18 Dec 2026).** Such a branch now finishes in GMP
  (`branch_gmp`, which computes Q_{n+1} = (D − P_{n+1}²)/Q_n directly). Each
  level's log line now also reports how many branches hit a big quotient.
- **The recovery pass.** `--recover` reruns only the branches the old shortcut
  could have dropped: those with 2^63 ≤ a0 ≤ ⌊CAP/2^63⌋, and only while the
  convergent is ≤ ⌊CAP/2^63⌋. Use the original smoothness cutoff when comparing recovery output.
  This reduces the number of branches to revisit.
- **Tests.** The thresholds were lowered (2^6 instead of 2^63) to make the
  shortcut fire often, with the 192-bit kernel forced on levels 1–22. Then:
  the patched program matched the 128-bit reference exactly (10,835 hits); the
  old behaviour lost 1,979 hits; and the recovery pass returned exactly those
  1,979. At normal thresholds the patched 192-bit kernel also matches the
  reference.
- **Status.** Levels 26–34 at `--cap-n 44`: no big-quotient branch, so nothing
  was lost.
- **Shortcut audit (GPT-6, 19 Dec 2026; checked independently by Claude).** The
  recovery pass is no longer needed for intervals 43 and 44. Suppose the shortcut
  fires on a quotient a ≥ H = 2^63 after the convergent p/q, and let
  K = |p² − Dq²|. The loop stops at Q = 1, so K ≥ 2; interior quotients are ≤ a0,
  so D ≥ H²; and a ≤ 2a0/K gives K ≤ 2√D/H. A lost unit x + y√D with x ≤ X has
  x ≥ H·p. Then B = (p + q√D)²(x − y√D) has real embeddings below 9X/H² and
  2X/(H²q²), both far below H, while a nonzero √D coefficient would make them
  differ by at least 2√D ≥ 2H. Hence B is the integer K, which gives x = 2Dq²/K ± 1,
  K | D when x is odd, Kq² ≤ 2(X+1)/H², and p² = Dq² ± K. So every odd prime ℓ of
  D/K has (±K/ℓ) = +1. Enumerating squarefree 191-smooth D = K·E under these
  conditions (Kq² ≤ 20 through interval 43, ≤ 294 through interval 44) and testing
  whether Dq² ± K is a square finds no squares. Counts depend on the window used:
  GPT-6 ran 13 and 7,759,877 square tests; Claude, with the window x ≥ 2^126,
  ran 2 and 4,213,010, and with the looser D ≥ 2^126 ran 18 and 14,924,250.
  Adding D ≥ H²K²/4 (from K ≤ 2√D/H) leaves no candidates at all through
  interval 43, and 139,484 (GPT-6) or 233,767 (Claude) through interval 44. All
  found zero squares. So, for D supported on primes up to 191, the old shortcut
  lost no odd Pell solution with m(m+1) < A002110(45): within that scope the
  December 13 exception is resolved.
## Credits

`pell_level_search.c` and `a402105_from_hits.py` were written by Claude
(Anthropic) for Ken Clements in December 2026. The production runs were made
by Ken Clements.
The December 19 shortcut argument and verification scripts were developed with ChatGPT, with an independent check by Claude. ChatGPT prepared the replacement merger and Ross comparison.
