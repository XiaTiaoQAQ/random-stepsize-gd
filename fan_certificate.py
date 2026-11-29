"""Second two-dimensional example. Each cone has a rational constant Hessian."""
from fractions import Fraction as F
from math import lcm

# End matrices are I - K and -I + J, with K and J positive rank one.
u=(F(1),-F(1,15))
v=(F(1),F(11,4))
j=(2-u[1]*(1+u[1]))/(v[1]*(1+v[1]))
K=(u[0]**2,u[0]*u[1],u[1]**2)
J=(j*v[0]**2,j*v[0]*v[1],j*v[1]**2)
identity=(F(1),F(0),F(1))
center=tuple((y-x)/2 for x,y in zip(K,J))
half=tuple(z-(y+x)/2 for z,x,y in zip(identity,K,J))
axis_hinge=half[0]-half[2]
diagonal_hinge=2*half[2]


def matrix(sx,sd):
    a,b,d=center
    w=sd*diagonal_hinge/2
    raw=(a-sx*axis_hinge-w,b+w,d-w)
    den=lcm(*(t.denominator for t in raw))
    return tuple(int(t*den) for t in raw)+(den,)


def cone_matrix(k,n):
    # Input is the diamond cell [k/n,(k+1)/n], with both hinge lines as cell boundaries.
    assert n%2==0
    x_positive=(k<n or k>=3*n)
    above_diagonal=(n//2<=k<5*n//2)
    return matrix(1 if x_positive else -1,1 if above_diagonal else -1)


def verify_fan():
    assert half[1]==-half[2] and min(axis_hinge,diagonal_hinge)>0 and j>0
    all_matrices=[matrix(x,y) for x in (-1,1) for y in (-1,1)]
    for a,b,d,den in all_matrices:
        for sign in (-1,1):
            assert min(den+sign*a,den+sign*d)>=0 and (den+sign*a)*(den+sign*d)>=b*b
    for (a,b,d,den),sign in [(all_matrices[0],-1),(all_matrices[-1],1)]:
        assert (den+sign*a)*(den+sign*d)==b*b
    m,n=all_matrices[0],all_matrices[2]
    assert (m[0]-m[2])*n[1]!=(n[0]-n[2])*m[1]
