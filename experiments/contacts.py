"""Connect components of leading rows and find one-cell bridges for rule 244."""
import argparse
import json
from math import ceil, floor
if __package__:
    from . import celulas as cel
    from .quadratico import Quad as Q, unir
    from .counts import encode
else:
    import celulas as cel
    from quadratico import Quad as Q, unir
    from counts import encode


def stages(m, rule, indices):
    Q.corpo(4*m*(m+2))
    lam = Q(2*m, 1, 2*m)
    states = cel.padroes(m, 2, rule, (1, 3), False)
    data = {i: [] for i in indices}
    end = max(data)
    for i, a, b, rows in cel.etapas(m, 2, states, lam):
        if i > end:
            break
        if i in data:
            data[i].append((a,b,rows))
    return lam, states, data


def select(cells, lo, hi):
    return unir([(a,b) for j,a,b,_ in cells if lo <= j <= hi])


def principal(data, states, i):
    (stage,) = data[i]
    a, b, rows = stage
    lead = rows[0]
    assert a == lead.h**3 and lead.p == 1 and lead.q == i
    j0, j1 = ceil(a/lead.C), floor(b/lead.C)-3
    cells = cel.get_stage_cells(data, states, i, i)
    total = unir([(l,r) for _,l,r,_ in cells])
    ((x,y),) = select(cells, j0, j1)
    (component,) = [(l,r) for l,r in total if l<=x and y<=r]
    return component, total, cells


def scan(m):
    peak = m//2
    _, states, data = stages(m, '244', range(24, peak+1))
    following, B, _ = principal(data, states, peak)
    bridges = []
    direct = 0
    for q in reversed(range(24,peak)):
        current, A, _ = principal(data, states, q)
        if max(current[0],following[0]) <= min(current[1],following[1]):
            direct += 1
        else:
            assert current[1] < following[0]
            union = unir(A+B)
            gaps = [[encode(p[1]),encode(s[0])] for p,s in zip(union,union[1:])
                    if current[1]<=p[1]<s[0]<=following[0]]
            assert gaps, 'The two leader unions already contain a path'
            cells = cel.get_stage_cells(data, states, q+1, q)
            indices = [j for j in sorted({j for j,*_ in cells})
                       if any(l<=current[1]<following[0]<=h for l,h in select(cells,j,j))]
            assert indices
            bridges.append(dict(q=q, separation=encode(following[0]-current[1]),
                                gaps=gaps, single_cell_bridges=indices))
        following,B = current,A
    return dict(m=m, D=4*m*(m+2), pairs=peak-24, direct=direct, exceptions=bridges[::-1])


def witness():
    m = 1000
    lam, states, data = stages(m,'244',[27,28])
    A, _, left = principal(data, states, 27)
    B, _, right = principal(data, states, 28)
    bridge = cel.get_stage_cells(data, states, 28, 27)
    h26,h27,h28 = [1+i*lam for i in (26,27,28)]
    row27,row26 = data[27][0][2][:2]
    assert (row27.q,row26.q)==(27,26) and ceil(196*h27/h26)==204
    r = (196*h27)**3/(204*row26.C)
    l = (197*h27/h28)**3
    assert 195**2*h27**3/row27.C < r < 6863068 < 6868497 < l
    assert 190**3 < r and l < 191**3*h28**3/(194*data[28][0][2][0].C)
    values = {}
    for i,q,j,cells in [(27,27,196,left),(27,27,197,left),(28,28,191,right),
                        (28,28,192,right),(28,27,198,bridge)]:
        (values[f'{i}/{q}/{j}'],) = select(cells,j,j)
    a,b,c,d,e = values.values()
    assert a[1]==r==A[1] and b[0]==l and B[0]==c[0]
    assert e[0] < a[1] < d[0] < e[1] and c[0]<b[1]
    return dict(m=m,D=Q.D,intervals={name:[encode(a),encode(b)] for name,(a,b) in values.items()})


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--witness',action='store_true',help='only m=1000, q=27')
    args = parser.parse_args()
    out = {'rule':'244','witness':witness()}
    if not args.witness:
        out['scans'] = [scan(338),scan(1000)]
    print(json.dumps(out,indent=2))
