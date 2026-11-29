"""Exact finite checks and rational bracketing of the i.i.d. optimal constant step."""
from fractions import Fraction as Q

def optimum(T,bits=40):
    if T<1 or bits<1:
        raise ValueError('T and precision must be positive')
    # Sign of (x-1)^(2T)*(1+2Tx)-1, evaluated entirely in integers.
    def sign(x):
        u,d=x.numerator,x.denominator
        return (u-d)**(2*T)*(d+2*T*u)-d**(2*T+1)
    lo,hi=Q(1),Q(2)
    for _ in range(bits):
        mid=(lo+hi)/2
        if sign(mid)==0:
            return mid,mid
        if sign(mid)<0: lo=mid
        else: hi=mid
    assert sign(lo)<0<sign(hi)
    return lo,hi

def verify_iid():
    for t in (1,2,3,4,8,32,100):
        lo,hi=optimum(t)
        assert 1<lo<=hi<2 and hi-lo<=Q(1,2**40)
        assert Q(1,2*(1+4*t))<Q(1)/(2*(1+2*t*hi))<=Q(1)/(2*(1+2*t*lo))<Q(1,2*(1+2*t))
    assert optimum(1)==(Q(3,2),Q(3,2))
    # Polynomial identities have degree at most two in each variable.
    for a in (-1,0,1):
        for b in (-1,0,1):
            for h in (-1,0,1):
                for p in (0,Q(1,2),1):
                    mass=p*a+(1-p)*b
                    assert p*(1-h*a)**2+(1-p)*(1-h*b)**2 == (1-h*mass)**2+h*h*p*(1-p)*(a-b)**2
    for t in range(3):
        for a in range(3):
            delta=Q(1,1+2*t*a)
            assert delta-(t*a+Q(1,2))*delta**2==delta/2
    for k in (Q(1),Q(3,2),Q(5),Q(50),Q(1000)):
        h=2*k/(k+1)
        assert 1-h/k==h-1==(k-1)/(k+1)
