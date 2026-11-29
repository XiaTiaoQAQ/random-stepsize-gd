"""Twelve movable diamond rays with rational, rank-one Hessian jumps."""
from bisect import bisect_right
from fractions import Fraction as F
from math import gcd, lcm

EDGES = (0, 21, 42, 63, 91, 107, 126, 150, 173, 203, 205, 232)
BASE = (5811629, 5673436, 2272237)
WEIGHTS = (F(-135395760656, 1323), 2657, F(64466131, 882), F(-206081, 2646),
           -42060, 61418, 15923, -21713, -236, 49, 133, 533)


def boundary(i):
    quadrant, j = divmod(i, 64)
    x, y = 64-j, j
    for _ in range(quadrant):
        x, y = -y, x
    g = gcd(x, y)
    return x//g, y//g


def matrices():
    out = []
    start = tuple(F(t, 10**7) for t in BASE)
    cur = start
    for index, weight in zip(EDGES, WEIGHTS):
        x, y = boundary(index)
        cur = tuple(t + F(weight*k, 10**8) for t,k in zip(cur, (y*y, -x*y, x*x)))
        den = lcm(*(v.denominator for v in cur))
        out.append(tuple(int(v*den) for v in cur)+(den,))
    assert cur == start
    return tuple(out)


MATRICES = matrices()


def sector(k, n):
    assert n%64==0 and 0<=k<4*n
    return MATRICES[bisect_right(EDGES, k//(n//64))-1]


def verify_moving():
    assert len(EDGES)==len(WEIGHTS)==12 and EDGES[0]==0
    assert all(i<j for i,j in zip(EDGES, EDGES[1:])) and EDGES[-1]<256
    for i,(a,b,d,h) in enumerate(MATRICES):
        for s in (-1,1):
            assert min(h+s*a,h+s*d)>0 and (h+s*a)*(h+s*d)>b*b
        x,y=boundary(EDGES[i])
        p,q,r,n=MATRICES[i-1]
        assert (a*x+b*y)*n==(p*x+q*y)*h and (b*x+d*y)*n==(q*x+r*y)*h
    a,b,d,_=MATRICES[0]
    p,q,r,_=MATRICES[1]
    assert (a-d)*q!=(p-r)*b
