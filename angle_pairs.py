"""Integer/rational witness for a dimension-independent two-step angular restriction."""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parent
B_FIRST=F(47,50)
B_NEXT=F(4,5)

def gram_forms(a,s):
    """Upper-triangular coefficients of the necessary local scalar/PSD inequalities."""
    t=a+s
    e=(1,0,0);w=(0,1,0);v=(0,0,1);y=(s,-1,0)
    def sub(x,y,c=1): return tuple(i-c*j for i,j in zip(x,y))
    def pair(x,y):
        return tuple(F(x[i]*y[j]+x[j]*y[i],2) for i in range(3) for j in range(i,3))
    def sq(x): return pair(x,x)
    def mix(*terms): return tuple(sum(a*v for a,v in zip((c for c,_ in terms),items))
                                   for items in zip(*(row for _,row in terms)))
    dx=sub(sq(e),sq(w))
    dy=sub(sq(y),sq(v))
    dc=sub(sq(sub(y,e,t)),sq(sub(v,w,t)))
    circulation=mix((2*t,pair(e,v)),(-2*t,pair(y,w)))
    slack=mix((t*t,dx),(1,dy),(1,dc))
    constraints=[dx,dy,dc,mix((1,slack),(1,circulation)),sub(slack,circulation)]
    for u,z,b in ((e,w,B_FIRST),(y,v,B_NEXT)):
        constraints.extend((sub(sq(z),sq(u),b*b),mix((2,pair(u,z)),),mix((1+b*b,sq(u)),)))
    return constraints

def mix(matrix,weights):
    return tuple(sum(w*row[i] for w,row in zip(weights,matrix)) for i in range(6))

def negative_definite(row):
    a,b,c,d,e,f=row
    return a<0 and a*d>b*b and a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b<0

def bernstein_axis(values):
    lo,mid,hi=values
    return lo,tuple(2*y-(x+z)/2 for x,y,z in zip(lo,mid,hi)),hi

def certifies(box,weights):
    if len(weights)!=11 or min(weights[:5])<0:
        return False
    for p,q,r in (weights[5:8],weights[8:]):
        if min(p,r)<0 or p*r<q*q: return False
    (al,ah),(sl,sh)=box
    samples=[[mix(gram_forms(a,s),weights) for s in (sl,(sl+sh)/2,sh)]
             for a in (al,(al+ah)/2,ah)]
    cols=zip(*(bernstein_axis(row) for row in samples))
    return all(negative_definite(v) for col in cols for v in bernstein_axis(col))

def verify_angle_pair():
    record=json.loads((ROOT/'certificates'/'angle-pair.json').read_text())
    n=record['divisions']
    ax=(F(351,251),F(3,2));sx=(F(4,5),F(1))
    assert 1<=n<=64 and len(record['weights'])==n*n
    def interval(pair,i):
        l,h=pair
        return (l+(h-l)*i/n,l+(h-l)*(i+1)/n)
    for (i,j),w in zip(product(range(n),repeat=2),record['weights']):
        assert all(type(v) is int for v in w)
        assert certifies((interval(ax,i),interval(sx,j)),w)
    return n*n
