"""Compare a level 1-43 archive with Ross's pinned smooth151_pairs.txt."""
import argparse
import hashlib
import math
from bisect import bisect_right
from pathlib import Path
from zipfile import ZipFile

ROSS = 'd0d7204f1968c3aa7bfd470b9247cbfe74d5ee20be964a7f572d534ca4f499fa'
CSV = '45a4c55fbfd2f4d64e48b152b5f22340d7d4bdb4df18cb708f028e7aa30b3182'


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('ross', type=Path)
    p.add_argument('archive', nargs='?', default='pell_hits_1_43_cap44.csv.zip')
    args = p.parse_args()
    raw = args.ross.read_bytes()
    with ZipFile(args.archive) as z:
        data = z.read('pell_hits_1_43_cap44.csv')
    if hashlib.sha256(raw).hexdigest() != ROSS or hashlib.sha256(data).hexdigest() != CSV:
        raise ValueError('unexpected Ross file or archive CSV digest')
    primes = [q for q in range(2,152) if all(q % i for i in range(2,q))]
    prim = [1]
    for q in primes:
        prim.append(prim[-1]*q)
    radical = prim[-1]
    # Recompute smoothness without trusting the archived level or D.
    def smooth(m):
        v = m*(m+1)
        while v > 1:
            g = math.gcd(v, radical)
            if g == 1:
                return False
            v //= g
        return m > 0
    ross = set(map(int, raw.splitlines()))
    hits = {int(row.split(b',',4)[3]) for row in data.splitlines()[1:]}
    ours = {m for m in hits if smooth(m)}
    print('Ross', len(ross), 'archive subset', len(ours))
    print('Ross only', len(ross-ours), 'archive subset only', len(ours-ross))
    if ours != ross or len(ross) != 86125 or len(hits) != 272702:
        raise ValueError('list comparison failed')
    top = max(ross)
    print('Largest start', top)
    if top*(top+1) >= prim[30]:
        raise ValueError('largest product reaches interval 30')
    best = {}
    for m in ross:
        v = m*(m+1)
        n = bisect_right(prim,v)-1
        k = max(i for i,q in enumerate(primes,1) if v%q == 0)
        best[n] = min(best.get(n,37), k)
    table = Path(__file__).with_name('b402105.txt').read_text().splitlines()
    if table[:29] != [f'{n} {best[n]}' for n in range(1,30)]:
        raise ValueError('Ross minima differ from b-file')
    print('Intervals 1-29 agree. No Ross product reaches 113#.')


if __name__ == '__main__':
    main()
