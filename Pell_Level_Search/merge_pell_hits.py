"""Reconstruct a cap-44 CSV from disjoint search outputs. Requires Python 3.9+."""
import argparse
import csv
from verify_pell_43 import tables, validate

HEADER = 'level_done_at,n,level,m,D,k,omega,pc,found_utc'.split(',')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--levels', required=True, help='inclusive D-level range, e.g. 1-43')
    parser.add_argument('--out', required=True)
    parser.add_argument('parts', nargs='+')
    args = parser.parse_args()
    first, last = map(int, args.levels.split('-'))
    if not 1 <= first <= last <= 43:
        parser.error('expected a range within 1-43')
    ps, prim = tables()
    seen, levels, rows = set(), set(), []
    for name in args.parts:
        with open(name, newline='') as src:
            reader = csv.reader(src)
            if next(reader, None) != HEADER:
                raise ValueError(f'{name}: wrong header')
            for row in reader:
                if len(row) != len(HEADER):
                    raise ValueError(f'{name}:{reader.line_num}: wrong field count')
                level, n, r, m, *_ = validate(row, ps, prim)
                if not first <= level <= last or m in seen:
                    raise ValueError(f'{name}:{reader.line_num}: unexpected level or duplicate m={m}')
                levels.add(level)
                seen.add(m)
                rows.append((level, m, row))
    if levels != set(range(first, last+1)):
        raise ValueError('missing D-levels (presence alone cannot certify completeness)')
    with open(args.out, 'x', newline='') as dst:
        writer = csv.writer(dst, lineterminator='\n')
        writer.writerow(HEADER)
        writer.writerows(row for _, _, row in sorted(rows))
    print(len(rows), 'distinct starts across', len(levels), 'D-levels')


if __name__ == '__main__':
    main()
