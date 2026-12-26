"""Endpoint comparison at 337 and 338, in the exact quadratic field."""
import json
from math import isqrt
if __package__:
    from .contacts import stages,select,cel,encode
    from .quadratico import Quad as Q
else:
    from contacts import stages,select,cel,encode
    from quadratico import Quad as Q


def record(m):
    lam, states, data = stages(m,'244',[2,3])
    H1,H2,H3 = [1+i*lam for i in (1,2,3)]
    C3 = 16*m*(m+2)*H3**3/(7*m-18)**2
    L3 = 27*H2**3/max(H3**3,3*C3)
    U2 = 125*H1**3/H3**3
    ((left,hi),) = select(cel.get_stage_cells(data,states,3,2),3,3)
    ((lo,right),) = select(cel.get_stage_cells(data,states,2,1),5,5)
    assert hi==L3 and lo==U2 and left<lo and hi<right
    h=isqrt((m+2)*10**16//m)
    assert h*h*m < (m+2)*10**16 < (h+1)**2*m
    return dict(m=m,D=Q.D,floor_scaled_root=h,L3=encode(L3),U2=encode(U2),
                difference=encode(L3-U2),overlap=bool(L3>U2))


def run():
    results=[record(m) for m in (337,338)]
    assert [x['overlap'] for x in results]==[False,True]
    return results


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    print(json.dumps(run(),indent=2))
