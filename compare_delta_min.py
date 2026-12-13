#!/usr/bin/env python3
"""
compare_delta_min.py -- cross-check Delta_min (value sweep over n) against the iota hits (Pell search
by level), and extend min delta per doubling interval of m with the hits.

delta(m) = iota - omega, where iota = prime index of the largest prime of m(m+1) and omega = number of
distinct primes; the same quantity as d = s - omega in deficit_frontier.py.

  Part 1  For every row of Delta_min_output.txt, check that the reported minimizer n@minDelta is in the
          hits (when its iota <= 40) with the same delta.
  Part 2  For the doubling rows [2^k, 2^(k+1)), compare Delta_min's minDelta with the minimum delta of
          hits pairs in the same interval. They must agree whenever the minimizer has iota <= 40.
  Part 3  Extend: min delta of hits pairs per doubling interval of m up to the iota cap (~1.7e35).
          The hits contain only pairs of level <= 40, so beyond the Delta_min range these values are
          UPPER bounds for the true minimum (a pair of level > 40 could have smaller delta).

Usage: python3 compare_delta_min.py Delta_min_output.txt iota_min_hits_40.csv
"""
import sys, csv, re, math

def primes(k):
    out, x = [], 2
    while len(out) < k:
        if all(x % p for p in out if p * p <= x): out.append(x)
        x += 1
    return out
PR = primes(120)

def iota_omega(m):
    S = set()
    a, b = m, m + 1
    for i, p in enumerate(PR):
        if a == 1 and b == 1: break
        hit = False
        while a % p == 0: a //= p; hit = True
        while b % p == 0: b //= p; hit = True
        if hit: S.add(i + 1)
    if a != 1 or b != 1: return None
    return (max(S), len(S)) if S else (0, 0)

def main():
    dm_file, hit_files = sys.argv[1], sys.argv[2:]
    rows = []
    for line in open(dm_file):
        t = line.split()
        if len(t) >= 9 and re.fullmatch(r'[\d,]+', t[0]) and all(re.fullmatch(r'[\d,]+', x) for x in t[:9]):
            v = [int(x.replace(',', '')) for x in t[:9]]
            rows.append(dict(start=v[0], mind=v[1], iota=v[2], omega=v[3], n=v[4]))
    hits = {}
    for fn in hit_files:
        for r in csv.DictReader(open(fn)):
            if int(r['level']) <= 40:
                m = int(r['m'])
                if m not in hits:
                    io = iota_omega(m)
                    hits[m] = io[0] - io[1]
    print(f'{len(rows)} Delta_min rows, {len(hits)} hits pairs (level <= 40)\n')

    print('Part 1: minimizers')
    bad = 0; checked = 0
    for r in rows:
        if r['iota'] <= 40:
            checked += 1
            d = hits.get(r['n'])
            if d is None or d != r['mind']:
                bad += 1
                if bad <= 10: print(f'   MISMATCH start {r["start"]}: n={r["n"]} delta_min={r["mind"]} hits={d}')
    print(f'   {checked} minimizers with iota <= 40 checked, {bad} mismatches')

    print('\nPart 2: doubling intervals [2^k, 2^(k+1))')
    srt = sorted(hits.items())
    def min_in(lo, hi):
        best = None
        for m, d in srt:
            if m >= hi: break
            if m >= lo and (best is None or d < best[0]): best = (d, m)
        return best
    agree = disagree = 0
    for r in rows:
        s = r['start']
        if s & (s - 1) == 0 and r['iota'] <= 40:
            b = min_in(s, 2 * s)
            ok = b is not None and b[0] == r['mind']
            agree += ok; disagree += (not ok)
            if not ok: print(f'   DISAGREE [{s}, {2*s}): Delta_min {r["mind"]}, hits {b}')
    print(f'   {agree} agree, {disagree} disagree')

    print('\nPart 3: min delta per doubling interval of m from the hits (upper bound beyond the Delta_min range)')
    print('   k   [2^k, 2^(k+1))     min delta   at m')
    by = {}
    for m, d in srt:
        if m < 1: continue
        k = m.bit_length() - 1
        if k not in by or d < by[k][0]: by[k] = (d, m)
    for k in sorted(by):
        if k >= 30:
            print(f'  {k:3d}   ~{2.0**k:9.3e}       {by[k][0]:3d}     {by[k][1]}')

if __name__ == '__main__':
    main()
