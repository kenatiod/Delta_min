#!/usr/bin/env python3
"""Derive A402105 terms from pell_level_search hit files.

a(n) = least k such that prime(k) is the greatest prime factor of m(m+1) for
some m with A002110(n) <= m(m+1) < A002110(n+1).

Usage:
  python3 a402105_from_hits.py hits1.csv [hits2.csv ...] --levels L --cap-n N [--bfile]

  --levels L  D-levels 1..L were all run (to completion, every part).
  --cap-n N   every one of those runs used --cap-n N or larger.

Certification rule. A pair whose greatest prime is prime(s) has D-level <= s,
so running D-levels 1..L finds every pair with s <= L whose product lies
below the cap. --cap-n N covers every product below A002110(N+1), which is
intervals 1..N. So for n <= N:
  * if the smallest s found in interval n is <= L, then a(n) = s (certified);
  * otherwise a(n) >= L + 1 (a lower bound only).
Intervals above N are not reported.
"""
import argparse, csv, math, sys


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\0\0"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


PR = primes_upto(5000)
INDEX = {p: i + 1 for i, p in enumerate(PR)}


def gpf_index(n):
    """Index k of the greatest prime factor of n (prime(1) = 2), or None if n
    has a prime factor above 5000."""
    big = 2
    for p in PR:
        if n % p == 0:
            big = p
            while n % p == 0:
                n //= p
            if n == 1:
                break
    return INDEX[big] if n == 1 else None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="+")
    ap.add_argument("--levels", type=int, required=True)
    ap.add_argument("--cap-n", type=int, required=True)
    ap.add_argument("--bfile", action="store_true",
                    help="print certified terms as 'n a(n)' lines only")
    a = ap.parse_args()

    # Exact primorials A002110(0..N+1).
    prim = [1]
    for p in PR[:a.cap_n + 1]:
        prim.append(prim[-1] * p)

    best = {}      # n -> (s, m)
    seen = set()
    for fn in a.files:
        with open(fn, newline="") as f:
            for row in csv.DictReader(f):
                m = int(row["m"])
                if m in seen:
                    continue
                seen.add(m)
                x = m * (m + 1)
                if x >= prim[a.cap_n + 1]:
                    continue
                n = max(i for i in range(len(prim)) if prim[i] <= x)
                s = gpf_index(x)
                if s is None:
                    print(f"warning: m={m} is not 5000-smooth; skipped", file=sys.stderr)
                    continue
                if n not in best or s < best[n][0]:
                    best[n] = (s, m)

    if not a.bfile:
        print(f"# {len(seen):,} distinct pairs read; D-levels 1..{a.levels}; "
              f"intervals 1..{a.cap_n} covered")
        print("# n  a(n)   witness m (smallest such m is not guaranteed)")
    for n in range(1, a.cap_n + 1):
        if n in best and best[n][0] <= a.levels:
            s, m = best[n]
            print(f"{n} {s}" if a.bfile else f"{n:3d} {s:5d}   {m}")
        else:
            if a.bfile:
                break  # a b-file must be a contiguous run of certified terms
            print(f"{n:3d}  >= {a.levels + 1}")


if __name__ == "__main__":
    main()
