"""Exact arithmetic for the two-step randomized last-iterate certificate."""
import json
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DIM = 6

def unit(i):
    return [Q(k == i) for k in range(DIM)]

def diff(a, b):
    return [x-y for x,y in zip(a,b)]

def move(x, h, g):
    return [a-h*b for a,b in zip(x,g)]

def instance():
    zero=[Q(0)]*DIM
    grad=[zero]+[unit(i) for i in range(1,DIM)]
    x=[zero,unit(0)]
    x.append(move(x[1],Q(8,7),grad[1]))
    x.append(move(x[2],Q(9,4),grad[2]))
    x.append(move(x[1],Q(13,7),grad[1]))
    x.append(move(x[4],Q(3,2),grad[4]))
    edges=[(i,j) for i in range(DIM) for j in range(1,DIM) if i!=j]
    mats=[]
    for i,j in edges:
        dx,dg=diff(x[i],x[j]),diff(grad[i],grad[j])
        mats.append([[(grad[j][k]*dx[l]+dx[k]*grad[j][l]+dg[k]*dg[l])/2
                       for l in range(DIM)] for k in range(DIM)])
    cost=[Q(0),Q(0),Q(0),Q(4,11),Q(0),Q(7,11)]
    return edges,mats,cost

def ldlt_pivots(matrix):
    a=[row[:] for row in matrix]
    pivots=[]
    for i in range(len(a)):
        p=a[i][i]
        assert p>0
        pivots.append(p)
        for j in range(i+1,len(a)):
            for k in range(i+1,len(a)):
                a[j][k]-=a[j][i]*a[i][k]/p
    return pivots

def check_mixture():
    edges,mats,cost=instance()
    data=json.loads((ROOT/'certificates/pep-two-step.json').read_text())
    mult=[Q(x) for x in data['multipliers']]
    assert len(mult)==len(edges) and min(mult)>=0
    balance=[Q(0)]*DIM
    H=[[Q(0) for _ in range(DIM)] for _ in range(DIM)]
    bound=Q(77,1192)
    H[0][0]=bound
    for (i,j),W,w in zip(edges,mats,mult):
        balance[i]+=w
        balance[j]-=w
        for k in range(DIM):
            for l in range(DIM):
                H[k][l]+=w*W[k][l]
    assert balance[0]==1 and balance[1:]==[-v for v in cost[1:]]
    delta=2*bound
    active=[Q(1)]+[delta]*(DIM-1)
    assert all(sum(a*b for a,b in zip(row,active))==0 for row in H)
    ldlt_pivots([row[1:] for row in H[1:]])
    # One common Huber function and both random branches attain the upper bound.
    mass=[Q(4,11),Q(7,11)]
    totals=[Q(8,7)+Q(9,4),Q(13,7)+Q(3,2)]
    last=[1-s*delta for s in totals]
    assert min(last)>=delta
    assert sum(p*(delta*t-delta**2/2) for p,t in zip(mass,last))==bound
    return bound

def det_lower():
    target=Q(659,10000)
    assert min(Q(9,5),Q(1))>=2*target # outside the square [0,4]^2
    def sq_gap(l,h):
        return max(l-1,1-h,0)**2
    def cover(a,b,c,d,depth):
        lower=max(1/(1+2*(b+d)),sq_gap(a,b)*sq_gap(c,d),
                  max(0,c-1)**2/(1+b)**2,max(0,a-1)**2/(1+2*d))
        if lower>=2*target:
            return 1,depth
        assert depth<32
        if b-a>=d-c:
            mid=(a+b)/2
            left=cover(a,mid,c,d,depth+1)
            right=cover(mid,b,c,d,depth+1)
        else:
            mid=(c+d)/2
            left=cover(a,b,c,mid,depth+1)
            right=cover(a,b,mid,d,depth+1)
        return left[0]+right[0],max(left[1],right[1])
    count,depth=cover(Q(0),Q(4),Q(0),Q(4),0)
    return target,count,depth
