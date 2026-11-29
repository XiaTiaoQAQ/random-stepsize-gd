"""Exact algebraic checks for the normalized block invariant, and direct checks on rational trajectories."""
from fractions import Fraction as Q
from itertools import product
from random_schedule import GAIN, FIRST_HIGH, FIRST_LOW, BRIDGE_SUM, LAST

def symbolic_identities():
    # All cleared identities below have degree at most 2 in each scalar argument.
    # Interpolation on {0,1,2} (or {1,2,3} for the mass) suffices.
    # Squared norms in arbitrary dimension are sums of scalar squares.
    for R,x,y,g,fy,total_B in product((1,2,3),*(range(3) for _ in range(5))):
        R,x,y,g,fy,total_B=map(Q,(R,x,y,g,fy,total_B))
        v=x-y
        K=fy-g*g/2
        B=K-g*(y-g)
        p=(v+g)/R
        D=(total_B+B)/R**2
        J=D-K/R+p*x/R-p*p/2-g*g/2
        expanded=2*total_B-2*(R-1)*fy+2*v*x-v*v-R*(R-1)*g*g
        assert 2*R**2*J==expanded
    # Translation by s sends F to F, D to D-p*s/R and X to X+s/R.
    for R,p,x,s in product((1,2,3),range(3),range(3),range(3)):
        assert -Q(p*s,R)+Q(p*(x+s),R)==Q(p*x,R)
    # Form obtained by changing a child's terminal weight 1 to (1+R*b).
    for R,b,k,g,z in product((1,2,3),*(range(3) for _ in range(4))):
        endpoint_B=R*k-g*(R*z)
        assert R*b*endpoint_B==R**2*b*(k-g*z)
    for v,x,s in product(range(3),repeat=3):
        assert 2*v*(x-s)-v*v==(x-s)**2-(x-v-s)**2

def dot(u,v):
    return sum(a*b for a,b in zip(u,v))

def add(u,v,t=1):
    return tuple(a+t*b for a,b in zip(u,v))

def scale(u,t):
    return tuple(a*t for a in u)

def objective(x,center):
    # The sharp quadrant example with m=1/10 and M=1, translated to center.
    a,b,d=Q(13,25),Q(3,5),Q(1,4)
    u,v=add(x,center,-1)
    c,h=Q(11,20),Q(9,20)
    f=(c*(u*u+v*v)+h*(a*u*abs(u)+2*b*u*v+d*v*abs(v)))/2
    g=(c*u+h*(a*abs(u)+b*v),c*v+h*(b*u+d*abs(v)))
    K=f-dot(g,g)/2
    return f,g,K,K-dot(g,add(x,g,-1))

def trajectory(start,steps,center):
    x=start
    sum_B=0
    for h in steps:
        _,g,_,B=objective(x,center)
        sum_B+=h*B
        x=add(x,g,-h)
    f,g,K,B=objective(x,center)
    R=1+sum(steps,Q(0))
    X=scale(start,1/R)
    z=scale(add(x,g,-1),1/R)
    p=add(X,z,-1)
    F=K/R
    D=(sum_B+B)/R**2
    J=D-F+dot(p,X)-dot(p,p)/2-dot(g,g)/2
    return x,g,F,D,z,J,f

def bridges(high):
    first=FIRST_HIGH if high else FIRST_LOW
    return (first,BRIDGE_SUM-first-LAST,LAST)

def direct_audit():
    # Exhaust the 2^5 possible schedules of level two. Endpoints, gradients,
    # objective values, block summaries and terminal bounds are exact fractions.
    center=(Q(3,7),Q(-2,5))
    origin=(Q(0),Q(0))
    average_J=0
    average_energy=0
    for coins in product((False,True),repeat=5):
        connectors=bridges(coins[0])
        x=origin
        steps=[]
        C=0
        for i,high in enumerate(coins[1:]):
            child=[1+b for b in bridges(high)]
            steps.extend(child)
            x,g,F,D,z,_,_=trajectory(x,child,center)
            C+=D
            if i<3:
                b=connectors[i]
                h=1+GAIN*b
                steps.append(h)
                C+=b*(F-dot(g,z))
                x=add(x,g,-h)
        C-=GAIN*F+dot(z,z)/2+GAIN**2*dot(g,g)/2
        y,gg,_,_,_,J,f=trajectory(origin,steps,center)
        assert y==x and gg==g and sum(steps)==GAIN**2-1
        assert C==GAIN**2*J
        R=GAIN**2
        distance=add(y,center,-1)
        energy=dot(distance,distance)+2*(R-1)*f+R*(R-1)*dot(g,g)
        assert energy+2*R**2*J<=dot(center,center)
        average_J+=J/32
        average_energy+=energy/32
    assert average_J>=0 and average_energy<=dot(center,center)
