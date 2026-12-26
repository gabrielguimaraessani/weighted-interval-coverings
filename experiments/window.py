"""Count all five rules jointly, without using the peak or conjectured formula.

One worker per m. The common subset is obtained by requiring zero shifts
for every row. The exact phase routine is used on all unresolved windows.
"""
import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from math import ceil, floor
if __package__:
    from .quadratico import Quad as Q, unir
    from .celulas import padroes, etapas, fases, projetar
    from .counts import RULES, encode
else:
    from quadratico import Quad as Q, unir
    from celulas import padroes, etapas, fases, projetar
    from counts import RULES, encode


def zero_shift(target, j, required, lo, hi):
    """A sufficient condition common to the five rules, for tau >= (j+1)C.

    Take a state maximizing the target step. For a competitor either its
    phase is inactive or its upper bound is tau/C - k, smaller than its
    step. Imposing this upper bound even on inactive competitors is safe.
    The change of coordinates is a shear. No integer shifts are needed.
    """
    constraints = [(target.p, target.q, target.passo, Q()),
                   (-target.p, -target.q, j + 1, -target.inversa)]
    for row, k in required:
        constraints.append((row.p, row.q, -k, row.inversa))
        if row is not target:
            constraints.append((-row.p, -row.q, 0, Q()))
    mid = sorted(row.q // row.p for row, _ in required)[len(required)//2]
    return projetar([(a, b-mid*a, c, d) for a,b,c,d in constraints], lo, hi)


def count_five(m):
    """The five rules have common per-row maxima but different joint states."""
    Q.corpo(4*m*(m+2))
    lam = Q(2*m, 1, 2*m)
    maps = [padroes(m, 2, rule, (1, 3), False) for rule in RULES]
    assert len({tuple(map(max, zip(*states))) for states in maps}) == 1
    common, pending = [], []
    for i, a, b, rows in etapas(m, 2, maps[0], lam):
        lead = rows[0]
        cap = ceil(b*lead.inversa)-1
        weight = lead.h*cap
        for target in rows:
            start = max(1, floor(a*target.inversa)-target.passo)
            end = min(ceil(b*target.inversa)-1, floor(weight/target.h))
            indices = range(start, end+1)
            if target.q == 0 and i > 0:
                indices = (j for k in range(1, cap+1)
                           for j in range(max(start, floor(k*lead.h-9)+1),
                                          min(end, floor(k*lead.h))+1))
            others = [(r, target.h/r.h) for r in rows if r is not target]
            for j in indices:
                cube = (j*target.h)**3
                lo = max(a, j*target.C)
                hi = min(b, (j+1+target.passo)*target.C, 64*cube)
                if lo >= hi:
                    continue
                required = [(target, j)]
                for row, ratio in others:
                    k = ceil(j*ratio)
                    lo = max(lo, k*row.C)
                    if lo >= hi:
                        break
                    if lo < (k+row.passo)*row.C:
                        required.append((row,k))
                if lo >= hi:
                    continue
                cut = hi if len(required)<=2 else min(hi, (j+1)*target.C)
                if lo < cut:
                    common.append((cube/cut, cube/lo))
                    lo = cut
                if lo < hi:
                    pending.append((cube/hi, cube/lo, cube, target, j, required, lo, hi))
    for _, _, cube, target, j, req, lo, hi in pending:
        interval = zero_shift(target, j, req, lo, hi)
        if interval:
            common.append((cube/interval[1], cube/interval[0]))
    base = unir(common)
    pending = [p for p in pending if not any(x<=p[0] and p[1]<=y for x,y in base)]
    pending.sort(key=lambda p:(len(p[5]),p[0]))
    records = []
    for states in maps:
        union = base.copy()
        for left, right, cube, target, j, req, lo, hi in pending:
            if any(a<=left and right<=b for a,b in union):
                continue
            pieces = fases(target, j, req, states, lo, hi)
            if pieces:
                union = unir(union+[(cube/y, cube/x) for x,y in pieces])
        records.append(dict(m=m, rule=RULES[len(records)], D=Q.D, count=len(union),
                            bands=[[encode(x),encode(y)] for x,y in union]))
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--start',type=int,default=84)
    parser.add_argument('--stop',type=int,default=401,help='inclusive')
    parser.add_argument('--workers',type=int,default=1)
    parser.add_argument('--endpoints',help='optional file for every band endpoint, in JSON format')
    args = parser.parse_args()
    if not 84 <= args.start <= args.stop or args.workers < 1:
        parser.error('Require 84 <= start <= stop and positive workers')
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(['m', *RULES])
    all_cases = []
    with ProcessPoolExecutor(args.workers) as pool:
        for row in pool.map(count_five, range(args.start, args.stop+1)):
            if args.endpoints:
                all_cases.extend(row)
            out.writerow([row[0]['m'], *[r['count'] for r in row]])
            sys.stdout.flush()
    if args.endpoints:
        with open(args.endpoints, 'w', encoding='utf-8') as f:
            json.dump({'n':2, 'cases':all_cases}, f, separators=(',',':'))
            f.write('\n')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    main()
