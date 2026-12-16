#!/usr/bin/env python3
"""
a002072_from_hits.py -- cross-check A002072 (and A002071) against iota_min hit data.

The iota_min Pell search is complete for every smoothness level s <= S_done
(all squarefree D on the first s primes) for Pell solutions x = 2m+1 <= CAP.
So, within that cap, its hits contain every consecutive pair (m, m+1) whose
largest prime factor is at most p_s.  From them this program computes, for each r:

  Lcap(r) = largest m with P+(m(m+1)) <= p_r among the hits    (capped A002072)
  Ncap(r) = number of such m                                     (capped A002071)

and compares them with the OEIS/b-file values.

IMPORTANT: agreement certifies only "no larger p_r-smooth pair with x <= CAP".
Neither this search nor A002072_Solver excludes pairs above its cap.

Usage:
  python3 a002072_from_hits.py hits1.csv [hits2.csv ...] [--levels-done 40] [--log-cap 81.83]

Each CSV needs the columns m and level (other columns are ignored).
Duplicates across files are merged.  The level of every pair is recomputed by
trial division, and the program stops on any disagreement with the file.
"""
import csv, sys, math, argparse

A002072 = [1, 8, 80, 4374, 9800, 123200, 336140, 11859210, 11859210, 177182720,
           1611308699, 3463199999, 63927525375, 421138799639, 1109496723125,
           1453579866024, 20628591204480, 31887350832896, 31887350832896,
           119089041053696, 2286831727304144, 9591468737351909375,
           9591468737351909375, 9591468737351909375, 9591468737351909375,
           9591468737351909375, 19316158377073923834000,
           # r = 28..37: Ken's b-file (capped search, x <= ~2*10^30)
           19316158377073923834000, 19316158377073923834000,
           19316158377073923834000, 19316158377073923834000,
           19316158377073923834000, 124225935845233319439173,
           124225935845233319439173, 124225935845233319439173,
           124225935845233319439173, 27129807647978258459761875]
A002071 = [1, 4, 10, 23, 40, 68, 108, 167, 241, 345, 482, 653, 869, 1153, 1502,
           1930, 2454, 3106, 3896, 4839, 6040]           # r = 1..21 (OEIS)

def primes(n):
    out, k = [], 2
    while len(out) < n:
        if all(k % p for p in out if p * p <= k): out.append(k)
        k += 1
    return out

PR = primes(400)

def level(m):
    """least r with m(m+1) p_r-smooth, or None if not 400-prime smooth"""
    a, b, top = m, m + 1, 0
    for i, p in enumerate(PR):
        hit = False
        while a % p == 0: a //= p; hit = True
        while b % p == 0: b //= p; hit = True
        if hit: top = i + 1
        if a == 1 and b == 1: return top
    return None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('files', nargs='+')
    ap.add_argument('--levels-done', type=int, default=40)
    ap.add_argument('--log-cap', type=float, default=81.83, help='natural log of the x-cap')
    a = ap.parse_args()
    seen = {}
    done = set()
    for fn in a.files:
        with open(fn) as f:
            for row in csv.DictReader(f):
                m = int(row['m']); lv = int(row['level'])
                if row.get('level_done_at'): done.add(int(row['level_done_at']))
                if m in seen and seen[m] != lv:
                    sys.exit(f'conflicting level for m={m}: {seen[m]} vs {lv}')
                seen[m] = lv
    bad = [(m, lv) for m, lv in seen.items() if level(m) != lv]
    if bad:
        sys.exit(f'{len(bad)} rows have a wrong level, e.g. {bad[:3]}')
    S = a.levels_done
    mcap = (math.exp(a.log_cap) - 1) / 2
    print(f'# {len(seen)} distinct pairs from {len(a.files)} file(s); levels verified by trial division')
    print(f'# complete for levels <= {S} and m <= ~{mcap:.3e} (log x-cap {a.log_cap})')
    missing = [s for s in range(1, S + 1) if s not in done]
    if done and missing:
        print(f'# WARNING: no rows with level_done_at in {missing[:12]}{"..." if len(missing) > 12 else ""}'
              ' -- hit files for those Pell levels are missing, so the table below is INCOMPLETE')
    print(f'{"r":>3} {"p_r":>4} {"Lcap(r) from hits":>30} {"A002072(r)":>30} {"cmp":>6} {"Ncap":>7} {"A002071":>8} {"cmp":>6}')
    srt = sorted(seen.items())
    for r in range(1, S + 1):
        ms = [m for m, lv in srt if lv <= r]
        L = max(ms) if ms else 0
        ref = A002072[r - 1] if r <= len(A002072) else None
        c1 = '-' if ref is None else ('ok' if L == ref else ('HIGHER' if L > ref else 'lower'))
        ref2 = A002071[r - 1] if r <= len(A002071) else None
        c2 = '-' if ref2 is None else ('ok' if len(ms) == ref2 else 'DIFF')
        print(f'{r:>3} {PR[r-1]:>4} {L:>30} {str(ref) if ref else "-":>30} {c1:>6} {len(ms):>7} {str(ref2) if ref2 else "-":>8} {c2:>6}')
    print('# "lower" = the hits are missing the OEIS pair (incomplete files, or an error);')
    print('# "HIGHER" = the hits contain a larger pair than OEIS/b-file (the b-file value is wrong).')

if __name__ == '__main__':
    main()
