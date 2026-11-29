"""Exact scalar bounds in the stable-scale obstruction. The limit arguments are in scales.tex."""
from fractions import Fraction as Q


def verify_stable(log_bound, unit):
    a,b,d=Q(13,25),Q(3,5),Q(1,4)
    threshold=Q(1,128)
    gap=(a-d)**2/2
    assert gap==Q(729,20000) and 2*b*b>=gap
    assert gap-threshold**2>Q(3,16)**2
    assert Q(3,16)-8*threshold==Q(1,8)
    assert 44**2<18**2*6
    # pi > 3, so pi/sqrt(3) > 3/2 by squaring.
    assert 3**2>3*Q(3,2)**2
    assert Q(3,4)*Q(3,2)-Q(18,36)==Q(5,8)
    assert Q(5,8)*threshold>Q(1,2304)
    assert 64*36==2304
    assert log_bound(Q(12),True)<3*unit
    assert unit+log_bound(Q(8),True)<Q(16,5)*unit
    assert 2*(4+4*2)==24
    # Quadrant tangent and its antipodal value give the indicated polynomial in x,y.
    # Both sides are polynomials of degree at most four in each coordinate.
    for sx in (-1,1):
        for sy in (-1,1):
            c=d*sy-a*sx
            assert c*c>=(a-d)**2
            for x in range(-2,3):
                for y in range(-2,3):
                    q=b*(x*x-y*y)
                    k=c*x*y
                    assert (q+k)**2+(q-k)**2==2*b*b*(x*x-y*y)**2+2*c*c*x*x*y*y
                    assert (x*x-y*y)**2+(2*x*y)**2==(x*x+y*y)**2
