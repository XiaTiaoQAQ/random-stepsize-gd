"""Rational Gram certificate for composing four random gradient-descent blocks."""
from fractions import Fraction as Q
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent

def basis(n):
    return [[Q(i==j) for j in range(n)] for i in range(n)]

def add(a,b,weight=1):
    return [x+weight*y for x,y in zip(a,b)]

def times(a,factor):
    return [factor*x for x in a]

def gram(a,b):
    return [[(x*v+y*u)/2 for u,v in zip(a,b)] for x,y in zip(a,b)]

def matrix_add(a,b,weight=1):
    return [add(x,y,weight) for x,y in zip(a,b)]

def lift_data(first_high,first_low,last,total,p):
    paths=[(p,(first_high,total-first_high-last,last)),
           (1-p,(first_low,total-first_low-last,last))]
    labels=sorted({h[:j] for _,h in paths for j in range(len(h)+1)},key=lambda h:(len(h),h))
    idx={h:i for i,h in enumerate(labels)}
    n=len(labels)
    unit=basis(2*n)
    P=unit[:n]
    g=unit[n:]
    zz=[Q(0)]*n
    zv=[Q(0)]*(2*n)
    X=[zv]*n
    for i,h in enumerate(labels[1:],1):
        j=idx[h[:-1]]
        X[i]=add(add(X[j],P[j],-1),g[j],-h[-1])
    z=[add(x,v,-1) for x,v in zip(X,P)]
    # A form is (coefficients of F, coefficients of D, symmetric Gram matrix).
    E=basis(n)
    constraints=[]
    names=[]
    for i in range(n):
        local=matrix_add(gram(P[i],X[i]),matrix_add(gram(P[i],P[i]),gram(g[i],g[i])),-Q(1,2))
        constraints.append((times(E[i],-1),E[i],local))
        names.append(f'local/{i}')
        for j in range(n):
            if i!=j:
                constraints.append((add(E[i],E[j],-1),zz,gram(g[j],add(z[j],z[i],-1))))
                names.append(f'end/{i}/{j}')
            constraints.append((E[i],times(E[j],-1),gram(times(P[j],-1),z[i])))
            names.append(f'average/{i}/{j}')
    f=zz[:];d=zz[:];M=gram(zv,zv)
    gain=4+total
    for w,h in paths:
        end=idx[h]
        for j in range(len(h)+1):
            d[idx[h[:j]]]+=w
        for j,b in enumerate(h):
            i=idx[h[:j]]
            f[i]+=w*b
            M=matrix_add(M,gram(g[i],z[i]),-w*b)
        f[end]-=w*gain
        M=matrix_add(M,gram(z[end],z[end]),-w/2)
        M=matrix_add(M,gram(g[end],g[end]),-w*gain*gain/2)
    return names,constraints,(f,d,M),labels

def residual_certificate():
    """Rebuild the coefficient balances and the residual Gram form from the certificate."""
    from random_schedule import GAIN, FIRST_HIGH, FIRST_LOW, LAST, BRIDGE_SUM
    from pep_exact import ldlt_pivots
    record=json.loads((ROOT/'certificates/recursive-four-block.json').read_text())
    params=[Q(record[key]) for key in ('first_high','first_low','last','total','probability_high')]
    assert params==[FIRST_HIGH,FIRST_LOW,LAST,BRIDGE_SUM,Q(1,2)]
    assert GAIN==4+params[3] and GAIN>3 and (GAIN-3)**2>8
    assert min(params[3]-params[0]-params[2],params[3]-params[1]-params[2],*params[:3])>0
    names,forms,goal,labels=lift_data(*params)
    weights={name:Q(w) for name,w in record['multipliers'].items()}
    assert set(weights)<=set(names) and all(w>0 for w in weights.values())
    f,d,H=goal
    for name,(fi,di,Hi) in zip(names,forms):
        w=weights.get(name,0)
        if w:
            f=add(f,fi,-w)
            d=add(d,di,-w)
            H=matrix_add(H,Hi,-w)
    assert not any(f+d)
    n=len(labels)
    leaves=[i for i,h in enumerate(labels) if len(h)==3]
    axes={0}|{n+i for i in leaves}
    assert all(sum(row)==0 for row in H)
    assert all(H[i][j]==0 for i in axes for j in range(2*n))
    keep=[i for i in range(2*n) if i not in axes|{1}]
    assert keep==list(range(2,12))
    pivots=ldlt_pivots([[H[i][j] for j in keep] for i in keep])
    return params,labels,weights,H,pivots

def check_schedule():
    import random
    from itertools import islice
    from random_schedule import GAIN, FIRST_HIGH, FIRST_LOW, LAST, BRIDGE_SUM, level_steps, convex_steps, strong_level, strong_steps
    types={FIRST_HIGH,FIRST_LOW,LAST,BRIDGE_SUM-FIRST_HIGH-LAST,BRIDGE_SUM-FIRST_LOW-LAST}
    assert len(types)==5 and GAIN*min(types)>max(types)
    for k in range(5):
        steps=list(level_steps(k,random.Random(912+k)))
        assert len(steps)==4**k-1 and sum(steps)==GAIN**k-1
        assert all(h>0 for h in steps)
        if k:
            child_len=4**(k-1)-1
            bs=[(steps[(child_len+1)*j-1]-1)/(GAIN**(k-1)) for j in (1,2,3)]
            assert bs[0] in (FIRST_HIGH,FIRST_LOW) and bs[2]==LAST and sum(bs)==BRIDGE_SUM
    assert len(list(convex_steps(32,3,random.Random(17))))==32
    k=strong_level(1,100)
    assert GAIN**(k-1)<201<=GAIN**k
    assert sum(islice(strong_steps(1,100,random.Random(61)),4**k-1))==(GAIN**k-1)/100
