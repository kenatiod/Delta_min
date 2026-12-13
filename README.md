# Delta_min

A number theory research program by Ken Clements. Started February 10, 2026; this README was revised December 13, 2026.

The program studies the **prime-complete** property of products of consecutive integers. Its main object is N₂ = n(n+1). Companion programs cover N₃ = n(n+1)(n+2), N₄ and N₅.

For each n, the programs compute:

- **omega**, the number of distinct prime divisors of the product;
- **iota**, the prime index of the product's greatest prime divisor (iota = r when that prime is p_r);
- **delta = iota − omega**, the number of primes between 2 and the greatest prime divisor that do *not* divide the product.

When delta = 0, every prime from 2 up to the greatest prime divisor divides the product, so the product is **prime-complete**. For N₂ these are the terms of OEIS [A141399](https://oeis.org/A141399). The last known term is n = 633,555.

The search runs over doubling intervals of n. For each interval it records the minimum delta, the maximum omega and the minimum iota.

### December 2026: exact minimum delta extended to n ≈ 3·10²⁰

The value sweep in this repository is exhaustive up to about 3.5·10¹³. It was cross-checked against an independent Pell-equation search, the hits file of [Primorial_Iota_Solver](https://github.com/kenatiod/Primorial_Iota_Solver). The two agree everywhere they overlap.

The Pell data then extend the **exact** minimum delta for every doubling interval up to 2⁶⁸ ≈ 2.95·10²⁰, with upper and lower bounds beyond that. See [Delta_min_extension_via_iota_hits.md](Delta_min_extension_via_iota_hits.md) for the method, the proof of exactness and the full table, and [Delta_min_extension_via_iota_hits.csv](Delta_min_extension_via_iota_hits.csv) for the data.

## Contents

| File | Purpose |
|---|---|
| `Delta_min_N2.c` | Main program for N₂ = n(n+1). C with OpenMP, doubling or single intervals, checkpoint/restart. |
| `Delta_min_output.txt` | Example N₂ output: exhaustive doubling intervals to 2⁴⁵, then sampled blocks to about 10¹⁵. |
| `verify_delta_min.py` | Re-checks every row of `Delta_min_output.txt` by independent factorization with sympy. |
| `compare_delta_min.py` | Cross-checks `Delta_min_output.txt` against the iota_min Pell hits and computes the extended table. |
| `Delta_min_extension_via_iota_hits.md` / `.csv` | The December 2026 extension: write-up and data. |
| `Delta_min_N3/` | N₃ = n(n+1)(n+2): C program, output, and Python primorial-interval programs with output. |
| `Delta_min_N4/` | N₄ = n(n+1)(n+2)(n+3): same layout as N₃. |
| `Delta_min_N5/` | N₅: a Python program and its output, showing min iota outrunning max omega almost at once. |

## Algorithm (N₂)

Because n and n+1 are coprime:

- omega(n(n+1)) = omega(n) + omega(n+1)
- iota(n(n+1)) = max(iota(n), iota(n+1))

The loop reuses omega(n+1) and iota(n+1) as the next step's omega(n) and iota(n), so each integer is factored only once. Dynamic pruning stops a factorization early once it can no longer improve the current best delta. The search runs on multiple threads with OpenMP and dynamic scheduling; results from each thread are merged at the end of each interval.

## Build

Linux:
```bash
gcc-15 -O3 -march=native -fopenmp -o Delta_min_N2 Delta_min_N2.c -lm
```
macOS:
```bash
brew install libomp
clang -O3 -std=c11 -Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include -o Delta_min_N2 Delta_min_N2.c -L/opt/homebrew/opt/libomp/lib -lomp -lm
```

## Usage

```bash
./Delta_min_N2 [interval_start] [interval_initial_size] [number_of_intervals] [max_Pidx]
```

The defaults are start = 1, initial size = 1, 40 intervals and max Pidx = 100:
```bash
./Delta_min_N2 1 1 40 100
```
To sample a single interval one trillion wide, starting at 100 trillion:
```bash
./Delta_min_N2 100000000000000 1000000000000 1 100
```
A Mac Mini processes about a trillion products in four hours, depending on the max_Pidx setting. Setting the internal `verbose` flag before building adds factoring statistics and the wall-clock time per interval.

## Output

For each interval the program prints:
- the interval start;
- the minimum delta, with the n, iota and omega at that minimum;
- the maximum omega and its n;
- the minimum iota and its n.

It also writes `delta_min_data.csv` with the full results, and a checkpoint file so that an interrupted run restarts at the beginning of the unfinished interval.

To check an output file:
```bash
python3 verify_delta_min.py Delta_min_output.txt
```

## Background: why minimum iota matters

The primorial P_r is the product of the first r primes. A number below P_{r+1} has at most r distinct prime factors. For n(n+1) ≈ n², this means omega(n(n+1)) ≤ r whenever n(n+1) < P_{r+1}, that is, roughly whenever n < √P_{r+1}.

So, on the interval of n where P_r ≤ n(n+1) < P_{r+1}, a product can be prime-complete only if its iota is at most r. If the minimum iota on that interval exceeds r, no prime-complete product lies there. If this happens for every later interval, there are no more prime-complete products at all.

With max_Pidx = 30, for example, the program correctly covers n(n+1) up to

P₃₀ = 31,610,054,640,417,607,788,145,206,291,543,662,493,274,686,990.

The same quantity, the least iota over pairs in a primorial interval, is the iota_min sequence. It has been submitted to OEIS as A403173 and is computed by [Primorial_Iota_Solver](https://github.com/kenatiod/Primorial_Iota_Solver).

## Last occurrences of small minimum delta

The default run shows:
- the last delta = 0 at n = 633,555;
- the last delta = 1 at n = 80,061,344;
- the last delta = 2 at n = 1,109,496,723,125.

No delta = 3 appears after the last delta = 2. That is because the last delta = 3 lies between the delta = 2 location and the end of the same interval, where the per-interval minimum hides it. Re-running from just after the delta = 2 location to the end of that interval finds the true last delta = 3, at n = 1,284,729,638,049:
```bash
./Delta_min_N2 1109496723126 200000000000 1
```
The last delta = 4 within the exhaustive range is at n = 20,628,591,204,480.

The extended table adds more. Within the extended range there is
- no n in [2⁴⁵, 2⁶⁸) with delta ≤ 5, and
- no n in [2⁴⁷, 2⁶⁸) with delta ≤ 6.

The minimum on [2⁴⁶, 2⁴⁷) is delta = 6, at n = 119,089,041,053,696.

The sharp dips in minimum delta are exactly the record consecutive smooth pairs of OEIS [A002072](https://oeis.org/A002072). Examples are n = 9,591,468,737,351,909,375 (delta = 7) and n = 19,316,158,377,073,923,834,000 (delta = 10). Dips in Delta_min, dips in iota_min and jumps in A002072 are the same events seen three ways.

## Primorial intervals for N₃, N₄ and N₅

Examining iota is most revealing when the intervals are bounded by primorials, because of the limit on omega described above.
- For N₂, iota grows slowly and has large early dips, so high primorial intervals are hard to reach.
- For N₃ and N₄, iota grows much faster. Even simple Python programs on a laptop reach ranges where the minimum iota is consistently greater than r. Those programs and their output are in the `Delta_min_N3/` and `Delta_min_N4/` subdirectories.
- For N₅, the minimum iota outruns the maximum omega almost immediately (`Delta_min_N5/`).

## Status of the results

All results here are computational.
- The value sweep is exhaustive over the intervals it covers, subject to the correctness of the program, and `verify_delta_min.py` re-checks every reported row.
- The extended table rests on two independent programs agreeing on their overlap, plus the elementary inequality given in the extension document. The Pell search is complete below its cap (2n+1 ≤ e^81.83) and says nothing about n above it.

## Related work

- [A141399](https://oeis.org/A141399) lists the prime-complete products n(n+1). The conjecture that 633,555 is its last term is the subject of this research.
- [A002072](https://oeis.org/A002072) gives the largest consecutive smooth pairs, and [A118478](https://oeis.org/A118478) the least n with P_r dividing n(n+1). Extended values of A118478 to r = 66 are in [Ar_Solver](https://github.com/kenatiod/Ar_Solver).
- [Primorial_Iota_Solver](https://github.com/kenatiod/Primorial_Iota_Solver) is the Pell-equation search behind the iota_min data and the extension in this repository.
- [LC_Solver](https://github.com/kenatiod/LC_Solver) and [PrimeCompleteLean](https://github.com/kenatiod/PrimeCompleteLean) hold the Pell certificates and the Lean 4 formalization of the classification through order 13.

## License

MIT License. See [LICENSE](LICENSE).
