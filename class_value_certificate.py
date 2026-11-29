"""Fenchel interpolation and a bounded scalar potential for all-dimensional Arcsine stability."""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent

def root_bounds(x):
    unit = 1 << 56
    w = x * unit**2
    n = isqrt(w.numerator // w.denominator)
    return F(n,unit), F(n+(n*n<w),unit)

def scalar_factor(k,theta,upper):
    end = int(upper)
    a = root_bounds((k-1)*theta)[end]
    b = root_bounds(k*(1-theta))[end]
    c = root_bounds(1-theta+2*a*b)[end]
    return root_bounds(k-1)[end]*(a+b+c)/(1+root_bounds(k)[1-end])**2

def analytic_test():
    k=F(166,25)
    theta=4*k/(k-1)**2
    assert F(1,2)<theta<1
    assert F(77,10)>4 and 2*(F(77,10)-1)>12 and F(1,100000*12)<F(1,1000000)
    assert scalar_factor(k,theta,True)<1<scalar_factor(k,F(1,2),False)
    return k

def split_box(box):
    denominator = 1 << 18
    widths = [box[1]-box[0], box[3]-box[2], box[5]-box[4]]
    sensitivities = (6*denominator, 2*denominator, box[3])
    available = [i for i in range(3) if widths[i] > 1]
    if not available:
        raise ValueError(f"Failed to certify the terminal rational box {box}")
    axis = max(available, key=lambda i: widths[i]*sensitivities[i])
    j = 2*axis
    middle = (box[j]+box[j+1])//2
    left, right = list(box), list(box)
    left[j+1] = right[j] = middle
    return tuple(left), tuple(right)


def verify_regions(regions, verbose=False, name="class-value.json"):
    from verify import UNIT, cos_mesh, cot_cost, acosh_fixed, ceildiv
    cert=json.loads((ROOT/'certificates'/name).read_text())
    lower,upper=(F(*cert[key]) for key in ('lower_kappa','upper_kappa'))
    beta=F(*cert.get('beta',(0,1)))
    bn,bd=beta.numerator,beta.denominator
    if name == "class-value.json":
        assert beta == 0 and 1<lower<=analytic_test()<upper
    else:
        assert name == "shifted-value.json" and 0 < beta < 1
        assert 1<lower<=F(77,10)<upper
    raw=cert['values']
    unit=cert['potential_denominator']
    assert raw==sorted(raw) and raw[-1]==0 and unit>0
    knots=len(raw)-1
    scale=1<<16
    assert scale%knots==0
    subdiv=scale//knots
    def vbound(pos,top):
        if pos==scale:return 0
        cell,r=divmod(pos,subdiv)
        val=raw[cell]*(subdiv-r)+raw[cell+1]*r
        return ceildiv(val,subdiv) if top else val//subdiv
    vlo=[vbound(i,False) for i in range(scale+1)]
    vhi=[vbound(i,True) for i in range(scale+1)]
    curvature_cost=cot_cost(upper)[0]*unit//UNIT
    denominator=1<<18
    angle_den=1<<22
    angle_count=cert.get("angle_count",256)
    alpha=(lower+1)/(lower-1)
    an,ad=alpha.numerator,alpha.denominator
    angles=[lo*angle_den//UNIT for lo,_ in cos_mesh(angle_count)[1:]]
    @lru_cache(maxsize=8192)
    def green(idx):
        # arcosh(1/sqrt(1-idx/scale)), outward rounded.
        n=isqrt((scale-idx)*UNIT**2//scale)
        return ceildiv(acosh_fixed(ceildiv(UNIT*UNIT,n),True)*unit,UNIT)
    @lru_cache(maxsize=65536)
    def average(u,c0,c1,v):
        # z'_upper increases with input u, initial B fraction v and tan^2(angle/2).
        # For c in its interval we enclose numerator and denominator separately.
        total=0
        den3=denominator**3*ad**2
        for s in angles:
            m=(angle_den+s)*(denominator-u)
            n=(angle_den-s)*u
            h=(m*denominator-n*c1)*denominator*ad-(an*angle_den+ad*s)*u*c1*v
            if h<=0:
                break   # All later upper potentials also equal vhi[scale]=0.
            sq=denominator*(m*m+n*n)-2*m*n*c0
            if sq>0:
                zi=scale-min(scale,h*h*scale//(den3*sq))
                total+=vhi[zi]
        return ceildiv(total,angle_count)
    @lru_cache(maxsize=65536)
    def shifted_average(u,c0,c1,v):
        total=0
        unit_sq=denominator**3*ad**2
        for s in angles:
            m=(angle_den+s)*(denominator-u)
            n=(angle_den-s)*u
            base=(m*denominator-n*c1)*denominator*ad
            correction=(an*angle_den+ad*s)*u*c1*v
            h=base-correction
            h_beta=bd*base-(bd-bn)*correction
            if h_beta<=0:
                break
            sq=denominator*(m*m+n*n)-2*m*n*c0
            if not sq:
                continue
            full=unit_sq*sq
            old=scale-max(0,h)**2*scale//full
            shifted=ceildiv((bd**2*full-h_beta**2)*scale,(bd**2-bn**2)*full)
            idx=max(0,min(scale,old,shifted))
            if vhi[idx]==0:
                # Subsequent terms are at most zero, with no order assumption.
                break
            total+=vhi[idx]
        return ceildiv(total,angle_count)
    def score(box):
        u0,u1,c0,c1,v0,v1=box
        near=max(u0,min(u1,denominator//2))
        idx=ceildiv(2*near*(denominator-near)*(denominator-c0)*scale,denominator**3)
        p=u0*u0
        q=(denominator-u0)**2
        def input_z(c):
            d=u0*(denominator-u0)*c
            num=p*denominator**2*(bd+bn)+2*v0*d*bd
            den=((p+q)*denominator**2+2*d*denominator)*(bd+bn)
            return num*scale//den
        lower_z=min(input_z(c0),input_z(c1))
        coarse=green(idx)-curvature_cost-vlo[lower_z]
        if coarse < -1:
            return coarse
        integral=shifted_average if bn else average
        return coarse+integral(u1,c0,c1,v1)
    stack=list(regions)
    leaves=0; worst=-10**9; depth_index=0
    while stack:
        box=stack.pop()
        bound=score(box)
        if bound<0:
            leaves+=1;worst=max(worst,bound)
            continue
        stack.extend(split_box(box))
        depth_index+=1
        if verbose and depth_index%50000==0:
            print('subdivisions',depth_index,'leaves',leaves,'current box',box,'upper',bound,flush=True)
    return upper,leaves,worst,unit

def verify_value(verbose=False, workers=1, name="class-value.json"):
    den = 1 << 18
    boxes = [(0, den, 0, den, 0, den)]
    # A fixed partition keeps the leaf count independent of the machine.
    for _ in range(8):
        boxes = [child for box in boxes for child in split_box(box)]
    if workers <= 1:
        return verify_regions(boxes, verbose, name)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        parts = list(pool.map(verify_regions, [boxes[i::workers] for i in range(workers)],
                              [False]*workers,[name]*workers))
    upper, _, _, unit = parts[0]
    assert all(k == upper and scale == unit for k, _, _, scale in parts)
    return upper, sum(n for _, n, _, _ in parts), max(b for _, _, b, _ in parts), unit


if __name__=='__main__':
    print(verify_value(True))
