"""Exact reachability and small arc for the twelve-cone example."""
from fractions import Fraction as F
from fan_twelve import sector


def reach_counts(n, j, routines, cones=sector, split=8):
    unit,angle_unit,ray,mapped_codes,covering=routines
    assert n%split==0 and unit%j==0
    prec=n*angle_unit
    values=[unit*(j-2*i)//j for i in range(j+1)]
    mesh=[(s,s) for s in values]
    transitions=[]
    for k in range(4*n):
        a,b,d,den=cones(k,n)
        left=mapped_codes(ray(k,n),a,d,mesh,prec,b,den)
        right=mapped_codes(ray(k+1,n),a,d,mesh,prec,b,den)
        spans=set()
        for i in range(j):
            lo,hi=covering((left[i][0],right[i][0],left[i+1][0],right[i+1][0]),4*prec)
            spans.add((lo//angle_unit,hi//angle_unit+1))
        transitions.append(spans)
    good=[k<n//split or k>=4*n-n//split for k in range(4*n)]
    counts=[sum(good)]
    for _ in range(30):
        missing=[0]
        for flag in good*2+[good[0]]:
            missing.append(missing[-1]+(not flag))
        good=[any(missing[l]==missing[h] for l,h in row) for row in transitions]
        counts.append(sum(good))
        if all(good) or not any(good):break
    return counts


def verify_density(cones=sector, parts=3, split=8, det_lower=F(1,4)):
    v=F(1,split-1)
    for i in (0,4*parts-1):
        x,y,z,e=cones(i,parts)
        a,b,d=F(x,e),F(y,e),F(z,e)
        assert b>0 and b-(1+abs(d))*v>0
        assert min(1-a,1+a)-b*v>(b+(1+abs(d))*v)/4
        assert b*(1-v*v)-abs(d-a)*v>det_lower*(1+v*v)
