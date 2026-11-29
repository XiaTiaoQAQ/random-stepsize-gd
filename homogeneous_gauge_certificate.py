"""Exact upper drift for complementary gauges of positively homogeneous objectives."""
import json
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def certify_gauge():
    from fractions import Fraction
    from verify import UNIT, acosh_fixed, ceildiv, cos_mesh, cot_cost, sqrt_up

    cert = json.loads((ROOT / "certificates" / "homogeneous-gauge.json").read_text())
    vals, unit = cert["values"], cert["scale"]
    den, lookup = 1 << 17, 1 << 16
    bins = cert["angle_bins"]
    target = cert["offset_upper"]
    condition = Fraction(*cert["condition"])
    assert target * UNIT < cot_cost(condition)[0] * unit
    assert unit > 0 and len(vals) >= 2 and vals == sorted(vals) and vals[-1] == 0
    width, rem = divmod(lookup, len(vals)-1)
    assert rem == 0 and den % lookup == 0
    bottom, top = [], []
    for i in range(lookup+1):
        j, r = divmod(i, width)
        num = vals[j]*width if not r else (width-r)*vals[j]+r*vals[j+1]
        bottom.append(num//width)
        top.append(ceildiv(num,width))
    # Left bound of each decreasing v=(1+cos U)/2 bin.
    angles = [(UNIT+l)*den//(2*UNIT) for l,_ in cos_mesh(bins)[1:]]
    assert angles == sorted(angles, reverse=True)

    @lru_cache(maxsize=65536)
    def root(z, w):
        num = z*z*den + w*z*(den-z)
        return sqrt_up(ceildiv(num*UNIT*UNIT, den**3))

    def bound(box):
        z0,z1,w0,w1 = box
        focal = root(z1,w1) + root(den-z0,w1)
        green = ceildiv(acosh_fixed(focal,True)*unit,UNIT)
        coarse = green - bottom[z0*lookup//den]
        if coarse <= target:
            return coarse
        zc = max(z0,min(den//2,z1))
        dmax = w1*zc*(den-zc)
        subtotal = 0
        for v in angles:
            h = v*den-(den-w0)*z1
            if h <= 0:
                break
            sq = den*max((v-z0)**2,(v-z1)**2)+dmax
            if sq:
                removed = min(lookup,(den-z1)*h*h*lookup//(den**2*sq))
                subtotal += top[lookup-removed]
        return coarse + ceildiv(subtotal,bins)

    stack = [(0,den,0,den)]
    leaves, maximum = 0, -10**10
    while stack:
        b=stack.pop()
        val=bound(b)
        if val <= target:
            maximum=max(maximum,val)
            leaves+=1
            continue
        z0,z1,w0,w1=b
        if 4*(z1-z0) >= w1-w0:
            assert z1-z0 > 1, (b,val)
            mid=(z0+z1)//2
            stack.extend(((z0,mid,w0,w1),(mid,z1,w0,w1)))
        else:
            assert w1-w0 > 1, (b,val)
            mid=(w0+w1)//2
            stack.extend(((z0,z1,w0,mid),(z0,z1,mid,w1)))
    return condition,maximum,unit,leaves


if __name__ == "__main__":
    print(certify_gauge())
