"""Finite arithmetic for the two-length renewal bound, with exterior logarithm bounds."""
from fractions import Fraction as Q
from itertools import product


def rare_checks(log_fraction, unit):
    h = Q(3,2)
    top = Q(1,2**20)
    dmin = 1-h*top
    amin = 3*(1-3*top)/4
    assert amin > Q(1,2) and 4*dmin >= 3 and 7*dmin/4 >= h
    assert 2*h*h*((h-1)+1)/amin < 14
    assert h**3/dmin < 4 and 1+4*top < 2
    lower_log = Q(log_fraction(Q(2),False),unit)
    upper_log = Q(log_fraction(Q(2),True),unit)
    assert 20*upper_log < 14 and 2*(1+2*upper_log) < 5
    assert 2*h/dmin < 4 and 5*(h/2+(h/2)**2*top) < 4
    assert 5*top**2*(3*14+2) < 1 and 2/(1-top) < Q(54,25)
    coefficient = Q(3,8)*(3+4*lower_log-(32+20*14)*top)
    assert coefficient > Q(54,25)
    # Exact identities in x,u,v. Each form is homogeneous quadratic in these
    # coordinates; its coefficients after multiplying by d are polynomials
    # of degree <= 4 in mu. Five values identify them.
    polar = [(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1)]
    forms = 0
    for mu in (Q(0),Q(1,17),Q(1,29),Q(1,31),Q(1,47)):
        d, L = 1-h*mu, 1-mu
        A = 2*h*d-h*h*L
        assert A == 3*(1-3*mu)/4
        assert (1+d/2)/L-h == 3*mu/(4*L)
        for x,u,v in polar:
            y,w = d*x-h*u,u-v
            assert d*d*x*x-y*y == 2*h*d*x*u-h*h*u*u
            assert (v*u == v*v+w*u-w*w and 4*u*v+w*w == (u+v)**2)
            assert (d*(-h*mu*w*x+h*mu*x*u)-h*mu*y*v
                    == h*h*mu*u*v)
            assert (u*(y-x)+L*(y-x)**2/2 ==
                    -h*(1-L*h/2)*u*u+h*mu*(L*h-1)*x*u+L*h*h*mu**2*x*x/2)
            forms += 4
    # Independently reconstruct the finite triangular weights and the two
    # geometric sums used for the logarithmic singularity and the tail.
    weights = 0
    for d,n in product((Q(1,4),Q(4,7),Q(19,20)),range(2,21)):
        p,b = (1-d)/2,(1+d)/2
        for j in range(2,n+1):
            assert ((1-d)*sum(d**(-i-j) for i in range(1,j))
                    == d**(1-2*j)-d**(-j))
            weights += 1
        assert sum(p*b**j*j for j in range(2,n+1)) == b/p-p*b-b**(n+1)*(n+1+b/p)
        for k in range(1,7):
            ratio = b*d**k
            finite = sum(p*b**j*d**(k*(j-1)) for j in range(2,n+1))
            total = p*b*b/(d**(-k)-b)
            assert finite == total*(1-ratio**(n-1))
            assert total <= b*b/(1+2*k)
    return forms, weights, coefficient

def near_two_checks(log_fraction, unit):
    t, h = Q(3,5), Q(19999,10000)
    series = sum((t/(k*(k+t)) for k in range(1,65)),Q(0))
    series += Q(log_fraction(1+t/64,True),unit)
    c = h*(1+t*(1-Q(log_fraction(t/2,True),unit)-series)/2)
    assert c > Q(29002,10000)
    count = 0
    for h, mu in product((Q(1,2),Q(5,4),Q(17,9),Q(19999,10000)),
                         (Q(1,27),Q(1,111),Q(1,10**6))):
        d, L = 1-h*mu, 1-mu
        for x,u,v in product((Q(-3,2),Q(0),Q(7,5)),repeat=3):
            w, y = u-v,d*x-h*u
            # Difference between the two sides of the shifted cocoercivity
            # estimate is exactly twice the original nonnegative slack / h.
            left = d*u*u-v*v+2*mu*(d*x*u-y*v)/d
            right = (2/(L*h)-1)*w*w+2*h*mu*u*v/d-h*mu*u*u
            assert left-right == 2*(h*w*(u+mu*x)-w*w/L)/h
            count += 1
        for m in range(4):
            for j in range(m+2,m+9):
                assert (1-d)*sum(d**(-j-i) for i in range(m+1,j)) == d**(1-2*j)-d**(-j-m)
                count += 1
    return count


def finite_root_checks():
    from math import prod
    # Exact lower lengths in the two-eigenvalue test, and exact interval
    # measures for the exclusion of a near zero in any of the other factors.
    count = 0
    for T in range(1,12):
        a = Q(1,16*T)
        assert (T-1)*4*a/(1-a)<Q(1,2)
        for den in (3,7,19):
            for numer in range(0,den*4):
                h = Q(numer,den)
                bad = 0 if h==0 else 2*max(Q(0),min(Q(1),(1+a)/h)-max(Q(1,2),(1-a)/h))
                assert bad <= 4*a/(1-a)
                count += 1
        for values in product((Q(0),Q(1,3),Q(1)),repeat=3):
            assert 1-prod(values) <= sum(1-z for z in values)
    return count


def moderate_root_checks():
    from math import prod
    checks = 0
    for T in range(2, 11):
        # Dyadic parameterization makes both the fractional powers and the
        # young-moment normalization in the capped two-mode test exact.
        K = Q(2**(T + 1))
        mu = 1 / K**(8*T)
        r_squared = 1 / K**(4*T)
        assert r_squared * K**(2*T) == 1 / K**(2*T)
        assert (r_squared * K**(2*T))**4 == mu
        p, D = Q(1,T), Q(96*T)
        fast = Q(1,24*T)
        assert mu <= fast <= 1 and fast * D == 4
        assert fast * 12*T == Q(1,2)
        for h in (0, 1, 2, K/2, K, 2*K, 1/mu):
            assert abs(1-min(h,K)) <= abs(1-h)
            assert h * int(h>K) <= 2*max(Q(0),h-K/2)
            if h >= D:
                assert fast*h-1 >= h/(48*T)
            checks += 1
        for a in (Q(1,4), Q(1,2), Q(3,4)):
            # The clipped squared fast product is a product of independent
            # two-point observations. Verify the factorization by expansion.
            weights = (a,1-a)
            values = (Q(4,3),K)
            if T <= 7:
                total = sum(prod(weights[i]*(1-values[i])**2 for i in ids)
                            for ids in product(range(2), repeat=T))
                assert total == sum(v*(1-h)**2 for v,h in zip(weights,values))**T
                checks += 1
        for v in product((Q(0),Q(1,7),Q(1,6)),repeat=3):
            assert prod(1-z for z in v) >= 1-sum(v) >= Q(1,2)
            checks += 1
    return checks
