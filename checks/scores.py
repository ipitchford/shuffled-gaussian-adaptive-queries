"""Check coarsened sum tests for the 1000-batch Gaussian benchmark, sigma 2.
Only the acceptance region uses machine logs. Its chosen integer scores define
a test, whether or not each is the nearest log ratio. All probability bounds
use MPFR plus integers. Run from this folder with python3 scores.py.
"""
import math
import ctypes as ct
from ctypes.util import find_library
from finite import Interval as I, exp, Phi, log, require, DOWN, UP, D

# Base 2^192 carries no cross-coefficient overflow because the entire mass of
# each input is at most ONE. Use GMP via a packed nonnegative integer.
bits = 88
ONE = 1 << bits
width = 24
limit = 1 << (width * 8)
gmp = ct.CDLL(find_library('gmp') or 'libgmp.so.10')


for _name in ('__gmpz_init','__gmpz_import','__gmpz_clear','__gmpz_mul'):
    getattr(gmp,_name).restype = None
gmp.__gmpz_export.restype = ct.c_void_p

class Big(ct.Structure):
    _fields_ = [('alloc', ct.c_int), ('size', ct.c_int),
                ('limbs', ct.POINTER(ct.c_ulong))]


def packed_multiply(a, b):
    def new(buf):
        x = Big()
        gmp.__gmpz_init(ct.byref(x))
        gmp.__gmpz_import(ct.byref(x), ct.c_size_t(len(buf)), -1, ct.c_size_t(1),
                          0, ct.c_size_t(0), ct.c_char_p(buf))
        return x
    x, y, z = new(a), new(b), new(b'')
    out = ct.create_string_buffer(len(a)+len(b))
    try:
        gmp.__gmpz_mul(ct.byref(z), ct.byref(x), ct.byref(y))
        n = ct.c_size_t()
        gmp.__gmpz_export(out, ct.byref(n), -1, ct.c_size_t(1), 0, ct.c_size_t(0), ct.byref(z))
        return out.raw
    finally:
        for obj in (x,y,z):
            gmp.__gmpz_clear(ct.byref(obj))


def times(a, b, size):
    require(ONE**2 < limit and sum(a)<=ONE and sum(b)<=ONE and min(a+b)>=0, "carry")
    def pack(values):
        return b''.join(v.to_bytes(width,'little') for v in values)
    raw = packed_multiply(pack(a),pack(b))
    out = [int.from_bytes(raw[i:i+width],'little') >> bits
           for i in range(0,min(size,len(a)+len(b)-1)*width,width)]
    while len(out)>1 and out[-1]==0:
        out.pop()
    return out


def power(a, n, size):
    b = [ONE]
    while n:
        if n%2:
            b = times(b,a,size)
        n //= 2
        if n:
            a = times(a,a,size)
    return b


def mass_bins(h, size):
    # D = L_1 - L_{1/2} = (L_{1/2}-2w)^2/(4w)-w.
    # The bins are floor((D+w)/h). The cutoff creates an overflow event.
    w = exp('.25')/4
    shifts = [I(0), I(1), I('.5')]
    probs = [[],[],[]]
    prev = [I(0)]*3
    for j in range(1,size+1):
        d = (4*w*h*j).func('sqrt')
        hi = 2*log(2*w+d)+I('.25')
        lo = 2*log(2*w-d)+I('.25') if (2*w-d).lo>0 else None
        require(lo is not None or (2*w-d).hi<0, "lower root ambiguous")
        for i,v in enumerate(shifts):
            f = Phi(hi-v) - (Phi(lo-v) if lo is not None else 0)
            raw = (f-prev[i])*ONE
            retained=max(0,int(raw.lo))
            require(raw.hi <= D(retained+2),'input bin wider than 2 units')
            probs[i].append(retained)
            prev[i] = f
    return probs,prev


def row(h, size, T):
    (ordinary,p,q),cdfs = mass_bins(I(h),size)
    base = power(ordinary,T-1,size)
    # For tail mass use upper sums over disjoint bins via deterministic
    # error bound. Each input (bin,cdf) difference loses <= 2 units when
    # quantised, each convolution loses <= size units in retained mass.
    # A direct lower bound for tail instead uses 1 - retained lower sum
    # minus a universal 3*T*size units. The bound is verified for every input bin above.
    out = []
    for special in (p,q):
        r = times(base,special,size)
        r += [0]*(size-len(r))
        r.append(max(0, ONE-sum(r)-3*T*size))
        out.append(r)
    return out


def choose_statistic(a,b,unit=4000):
    # Likelihood-score coarsening. The rounding rule has no role in the bound.
    zmax = 2*unit
    idx = [min(zmax,max(-zmax,round(unit*(math.log(max(p,1))-math.log(max(q,1))))))
           for p,q in zip(a,b)]
    low = min(idx)
    pa,qa = [0]*(max(idx)-low+1),[0]*(max(idx)-low+1)
    for t,p,q in zip(idx,a,b):
        pa[t-low]+=p
        qa[t-low]+=q
    return pa,qa,low


def evaluate(a,b,k):
    p = power(a,k,1+k*(len(a)-1))
    q = power(b,k,1+k*(len(b)-1))
    # Any set of score sums is allowed. For this lower bound collect the
    # positive coefficients and charge ALL unassigned Q mass to rejection.
    def test(eps):
        u = exp(eps)
        numerator,denominator = u.hi.as_integer_ratio()
        sp,sq = 0,ONE-sum(q)
        for j,x in enumerate(p):
            y = q[j] if j<len(q) else 0
            if x*denominator > y*numerator:
                sp+=x
                sq+=y
        return (I(sp)-u*sq)/ONE
    low,high=0,20000
    while high-low>1:
        mid=(low+high)//2
        if test(I(mid)/10000).lo>D('1e-8'):
            low=mid
        else:
            high=mid
    bound=test(I(low)/10000)
    require(bound.lo>D('1e-8'),"lower bound")
    print(f"K={k:2}, epsilon={low/10000:.4f}, rejection difference at least {bound.display(17)}")
    return low


if __name__=='__main__':
    print('Zero-out, T=1000, sigma=2, target delta=1e-8, fresh epochs.')
    require(times([ONE//4,ONE//2],[ONE//8,ONE//8],3)==
            [ONE//32,3*ONE//32,ONE//16],'packing check')
    a,b=row('.08',16000,1000)
    pa,qa,zmin=choose_statistic(a,b)
    print('Grid .08, 16000 bins plus overflow. Score scale 4000.')
    print('Unassigned units per epoch out of',ONE,'under P and Q:',ONE-sum(pa),ONE-sum(qa))
    # Maximum-statistic endpoints from binned_max.py, in ten-thousandths.
    for k,prev in zip((1,2,3,5,10,20),(2579,2905,3113,3402,3856,4430)):
        ans=evaluate(pa,qa,k)
        require(ans>prev, 'not above the maximum-statistic lower endpoint')
        print('Gain in ten-thousandths over the maximum-statistic endpoint:',ans-prev)

