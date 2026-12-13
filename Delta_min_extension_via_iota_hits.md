# Delta_min extended to m ≈ 3·10²⁰ using the iota_min Pell hits

December 13, 2026. Ken Clements, with Claude (Anthropic).

## Summary

`Delta_min_N2` scans every n by value and records, for each doubling interval of n, the minimum of

    delta(n) = iota(n(n+1)) - omega(n(n+1))

where iota is the prime index of the largest prime factor and omega is the number of distinct prime factors.
The value sweep is exhaustive for the doubling intervals up to 2^45, about 3.5·10^13. Beyond that it samples blocks out to about 10^15.

A second, independent dataset covers a much larger range. It is the hits file from `Primorial_iota_Solver`,
a Pell-equation search that finds every consecutive smooth pair (m, m+1) whose largest prime is at most p_40 = 173,
for all m with 2m+1 ≤ e^81.83 (m up to about 1.7·10^35). It contains 154,330 pairs.

This file reports two things:
1. **The two datasets agree.** They were computed by unrelated methods, and they agree everywhere they overlap.
2. **Exact minimum delta out to about 3·10^20.** The hits extend the exact minimum of delta per doubling interval of m
   to k = 67 with no gaps (m < 2^68 ≈ 2.95·10^20), and also to k = 69–71 and 74.
   Beyond that the values are upper bounds, given here with proven lower bounds.

## 1. Cross-check

- All 96 minimizers reported in `Delta_min_output.txt` appear in the hits with the same delta. There are 0 mismatches.
- For the 45 full doubling intervals [2^k, 2^(k+1)), the minimum delta among the hits equals the Delta_min value.
- From 2^45 on, Delta_min rows are sampled blocks about 2^43 wide, not full doubling intervals. For k = 45, 46 and 47
  the hits find a smaller delta elsewhere in the full doubling interval. Each of those values is exactly the minimum of a later
  Delta_min row:
  - n = 57,722,809,710,698 (delta = 7)
  - n = 119,089,041,053,696 (delta = 6)
  - n = 165,095,373,336,399 (delta = 8)

## 2. Why the extension is exact

The hits contain only pairs of level iota ≤ 40, so a pair of higher level could in principle have a smaller delta.
The following inequality rules that out in most intervals.

**Lemma.** A product of omega distinct primes is at least the primorial P_omega.
So m(m+1) ≥ P_omega, that is, theta(p_omega) ≤ log(m(m+1)) = H.

Let k(H) be the largest k with theta(p_k) ≤ H. Then omega ≤ k(H), and a pair of level iota ≥ 41 has

    delta = iota - omega ≥ 41 - k(H).

For m in [2^k, 2^(k+1)) we have H < 2(k+1) log 2. If 41 - k(H) is at least the minimum delta among the hits in that
interval, no pair of level above 40 can do better. The hits are complete for level ≤ 40 throughout this range,
so the hits' minimum is then the true minimum.

## 3. Table: minimum delta per doubling interval of m

`status = exact` means the true minimum, by the argument above. Otherwise the true minimum lies in the range shown.
Every row was re-verified by factoring n and n+1.

| k | min delta | status | n at minimum | iota | omega | note |
|---:|---:|---|---:|---:|---:|---|
| 30 | 2 | exact | 1,611,308,699 | 11 | 9 | A002072(11) |
| 31 | 3 | exact | 3,199,900,599 | 16 | 13 |  |
| 32 | 4 | exact | 5,163,068,910 | 19 | 15 |  |
| 33 | 5 | exact | 9,515,377,949 | 16 | 11 |  |
| 34 | 3 | exact | 18,184,252,800 | 14 | 11 |  |
| 35 | 2 | exact | 45,105,689,160 | 13 | 11 |  |
| 36 | 6 | exact | 93,876,912,128 | 16 | 10 |  |
| 37 | 5 | exact | 184,611,089,299 | 18 | 13 |  |
| 38 | 3 | exact | 284,582,707,199 | 15 | 12 |  |
| 39 | 4 | exact | 629,221,188,700 | 16 | 12 |  |
| 40 | 2 | exact | 1,109,496,723,125 | 15 | 13 | A002072(15) |
| 41 | 5 | exact | 3,616,637,626,497 | 18 | 13 |  |
| 42 | 5 | exact | 4,582,291,337,624 | 18 | 13 |  |
| 43 | 5 | exact | 11,259,346,386,959 | 17 | 12 |  |
| 44 | 4 | exact | 20,628,591,204,480 | 17 | 13 | A002072(17) |
| 45 | 7 | exact | 57,722,809,710,698 | 20 | 13 |  |
| 46 | 6 | exact | 119,089,041,053,696 | 20 | 14 | A002072(20) |
| 47 | 8 | exact | 165,095,373,336,399 | 24 | 16 |  |
| 48 | 10 | exact | 507,922,386,650,679 | 28 | 18 |  |
| 49 | 7 | exact | 898,372,607,865,550 | 21 | 14 |  |
| 50 | 7 | exact | 1,383,713,998,733,898 | 22 | 15 |  |
| 51 | 7 | exact | 2,286,831,727,304,144 | 21 | 14 | A002072(21) |
| 52 | 7 | exact | 4,873,988,795,877,200 | 24 | 17 |  |
| 53 | 8 | exact | 17,451,620,110,781,856 | 23 | 15 |  |
| 54 | 9 | exact | 25,353,333,218,058,495 | 26 | 17 |  |
| 55 | 10 | exact | 46,683,835,548,592,319 | 30 | 20 |  |
| 56 | 10 | exact | 74,144,556,013,702,250 | 28 | 18 |  |
| 57 | 10 | exact | 218,552,130,761,462,784 | 28 | 18 |  |
| 58 | 12 | exact | 361,633,453,496,336,384 | 30 | 18 |  |
| 59 | 10 | exact | 999,585,836,428,775,595 | 29 | 19 |  |
| 60 | 14 | exact | 1,276,382,399,463,902,499 | 30 | 16 |  |
| 61 | 11 | exact | 4,108,258,965,739,505,499 | 26 | 15 |  |
| 62 | 13 | exact | 5,561,872,916,527,426,499 | 32 | 19 |  |
| 63 | 7 | exact | 9,591,468,737,351,909,375 | 22 | 15 | A002072(22..26) |
| 64 | 11 | exact | 35,372,413,953,010,779,840 | 29 | 18 |  |
| 65 | 13 | exact | 71,844,735,682,734,154,140 | 33 | 20 |  |
| 66 | 9 | exact | 75,954,150,056,060,186,624 | 29 | 20 |  |
| 67 | 12 | exact | 152,295,745,769,656,587,384 | 34 | 22 |  |
| 68 | 16 | upper bound (true value in [14, 16]) | 556,021,376,394,730,321,166 | 36 | 20 |  |
| 69 | 11 | exact | 1,043,073,004,436,787,852,800 | 32 | 21 |  |
| 70 | 12 | exact | 1,811,103,583,756,769,555,714 | 33 | 21 |  |
| 71 | 13 | exact | 2,888,494,687,736,348,753,790 | 33 | 20 |  |
| 72 | 14 | upper bound (true value in [13, 14]) | 6,025,407,960,052,311,234,299 | 35 | 21 |  |
| 73 | 18 | upper bound (true value in [12, 18]) | 9,908,594,762,985,905,278,095 | 39 | 21 |  |
| 74 | 10 | exact | 19,316,158,377,073,923,834,000 | 27 | 17 | A002072(27..32) |
| 75 | 20 | upper bound (true value in [12, 20]) | 41,472,663,135,463,074,099,199 | 38 | 18 |  |
| 76 | 13 | upper bound (true value in [12, 13]) | 124,225,935,845,233,319,439,173 | 33 | 20 | A002072(33..36) |
| 77 | 19 | upper bound (true value in [11, 19]) | 259,566,383,429,239,733,051,633 | 37 | 18 |  |
| 78 | 18 | upper bound (true value in [11, 18]) | 387,853,828,759,614,912,984,575 | 38 | 20 |  |
| 79 | 16 | upper bound (true value in [11, 16]) | 733,951,841,070,353,289,556,744 | 40 | 24 |  |
| 80 | 18 | upper bound (true value in [10, 18]) | 2,360,921,292,131,204,442,428,216 | 38 | 20 |  |
| 81 | 20 | upper bound (true value in [10, 20]) | 2,730,144,006,466,475,742,187,499 | 39 | 19 |  |
| 82 | 19 | upper bound (true value in [10, 19]) | 6,318,268,857,746,831,540,296,874 | 37 | 18 |  |
| 84 | 12 | upper bound (true value in [9, 12]) | 27,129,807,647,978,258,459,761,875 | 37 | 25 | A002072(37) record |
| 89 | 18 | upper bound (true value in [8, 18]) | 683,232,593,267,939,977,798,585,217 | 40 | 22 | largest level-40 pair below the iota cap |

There are no pairs of level ≤ 40 in [2^k, 2^(k+1)) for k = 83, 85–88 or k ≥ 90 below the iota cap.
The largest pair of level ≤ 40 below the cap is 683,232,593,267,939,977,798,585,217.

## 4. Observations

- **The dips are the A002072 records.** The sharp drops in minimum delta occur exactly at the record consecutive
  smooth pairs, for example A002072(22) at k = 63 (delta = 7), A002072(27) at k = 74 (delta = 10) and
  A002072(37) at k = 84 (delta = 12). Dips in Delta_min, dips in iota_min (A403173) and leaps of A002072 are the same events.
- **Away from the dips, minimum delta rises steadily:** about 2–5 for n around 10^9–10^13, about 10 by 10^17,
  and 11–14 around 10^19–10^21.
- **delta = 0 means prime-complete** (A141399). Its 28 terms all lie at n ≤ 633,555.

## 5. Status and reproduction

- These are computational results. Their reliability rests on two independent implementations agreeing:
  the `Delta_min_N2` value sweep and the `Primorial_iota_Solver` Pell search.
  The Pell search is complete below its cap of 2m+1 ≤ e^81.83. It does not exclude pairs above the cap.
- Machine-readable data: `Delta_min_extension_via_iota_hits.csv`, with columns
  k, min_delta, status, proven_lower_bound, n_at_min, iota, omega.
- Reproduce with `compare_delta_min.py` (in this repository) and the iota hits file:

      python3 compare_delta_min.py Delta_min_output.txt iota_min_hits_40.csv

  The script's "DISAGREE" lines for k = 45–47 come from the sampled-block layout of `Delta_min_output.txt`
  explained in Section 1. They are not real disagreements.
