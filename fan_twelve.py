"""Rational piecewise-quadratic fan with twelve rays and a closed gradient."""
from fractions import Fraction as F
from math import lcm,isqrt
from functools import lru_cache

# Rational rays come from the equally divided l1 diamond, three per quadrant.
def rays():
    vectors=[]
    for quadrant in range(4):
        for i in range(3):
            x,y=3-i,i
            for _ in range(quadrant):
                x,y=-y,x
            vectors.append((x,y))
    return vectors


def solve(rows, rhs):
    """Tiny rational system for orthogonal projection onto the three closure equations."""
    aug=[list(r)+[v] for r,v in zip(rows,rhs)]
    for i in range(3):
        scale=aug[i][i]
        assert scale
        aug[i]=[v/scale for v in aug[i]]
        for j in range(3):
            if j!=i:
                scale=aug[j][i]
                aug[j]=[x-scale*y for x,y in zip(aug[j],aug[i])]
    return [r[-1] for r in aug]


def make_fan(parameters,precision=4096):
    a,b,*raw=map(F,parameters)
    assert len(raw)==12
    normals=[]
    for x,y in rays():
        n=x*x+y*y
        normals.append((F(y*y,n),F(-x*y,n),F(x*x,n)))
    system=[[sum(p[i]*p[j] for p in normals) for j in range(3)] for i in range(3)]
    rhs=[sum(p[i]*v for p,v in zip(normals,raw)) for i in range(3)]
    correction=solve(system,rhs)
    adjusted=[v-sum(c*x for c,x in zip(correction,p)) for v,p in zip(raw,normals)]
    start=(a,b,-a);cur=start;mat=[]
    for v,p in zip(adjusted,normals):
        cur=tuple(h+v*x for h,x in zip(cur,p));mat.append(cur)
    assert mat[-1]==start
    def endpoints(row):
        a,b,d=row
        rad=((a-d)**2+4*b*b)*precision**2
        lower=isqrt(rad.numerator//rad.denominator)
        up=F(lower+int(lower**2<rad),precision)
        return (a+d-up)/2,(a+d+up)/2
    endpoints0=list(map(endpoints,mat))
    lo=min(x for x,_ in endpoints0);hi=max(y for _,y in endpoints0)
    # Round BOTH endpoints out to the given rational grid.
    lo=F((lo*precision).__floor__(),precision);hi=F((hi*precision).__ceil__(),precision)
    center=(lo+hi)/2;width=(hi-lo)/2
    matrices=[]
    for a,b,d in mat:
        row=((a-center)/width,b/width,(d-center)/width)
        den=lcm(*(x.denominator for x in row))
        matrices.append(tuple(int(x*den) for x in row)+(den,))
    return matrices

# Coefficients in the natural chart; common positive scale is immaterial.
PARAMETERS=(5,14,-19,5,10,-3,-23,34,8,5,-1,-4,-4,0)
MATRICES=make_fan(PARAMETERS)

def sector(k,n):
    assert n%3==0
    return MATRICES[k//(n//3)]


def verify_twelve():
    directions=rays()
    for i,(a,b,d,den) in enumerate(MATRICES):
        for sign in (-1,1):
            assert min(den+sign*a,den+sign*d)>=0 and (den+sign*a)*(den+sign*d)>=b*b
        x,y=directions[i]
        p,q,r,s=MATRICES[i-1]
        assert (a*x+b*y)*s==(p*x+q*y)*den
        assert (b*x+d*y)*s==(q*x+r*y)*den
    a,b,d,_=MATRICES[0];p,q,r,_=MATRICES[1]
    assert (a-d)*q!=(p-r)*b
