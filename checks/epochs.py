"""Deterministic multi-epoch upper check. Run: python3 -B epochs.py
The grid rounds a likelihood to its two adjacent values preserving its mean.
Possible losses from all discarded or rounded-down masses are charged in full.
"""
from decimal import ROUND_CEILING
from finite import Interval as I, exp, log, call, require, D, DOWN, UP
from scores import power, ONE
from functools import lru_cache

m = 999
h = I('.125')
N = 36000
B = 2000
R = 2*B
# split thresholds a, b in log units at scale B. Total = (a+b)/B.
# The forward threshold and the reverse threshold are kept equal.
rows = [(1, 780, 176, 391), (2,970,248,570), (3,1120,304,700), (5,1390,386,918)]


def means(v):
    # E(L-ih)+ is a call price. Its second difference divided by h
    # is the probability at ih after mean-preserving grid randomisation.
    x = I(1)
    y = call(v,h)
    masses = [max(0, int(((1-(1-y)/h)*ONE).lo))]
    for i in range(1,18000 if v.lo==1 else 1000):
        z = call(v,(i+1)*h)
        mass = ((x-2*y+z)/h)*ONE
        masses.append(max(0,int(mass.lo)))
        x,y = y,z
    return power(masses,m,N)


@lru_cache(None)
def location(i,sign):
    if i==0:
        return R+1
    ratio = i*h/m
    if ratio.lo==ratio.hi==1:
        return 0
    return int((log(ratio)*B*sign).hi.to_integral_value(rounding=ROUND_CEILING))


def scores(mean, sign):
    # sign +1 uses the size biased law of the mean. sign -1 uses its
    # original law. Assign each score to a group no smaller than itself.
    p = [0]*(2*R+1)
    for i,z in enumerate(mean):
        if not z:
            continue
        j=location(i,sign)
        if j>R:
            continue
        if sign==1:
            z = int((i*h*z/m).lo)
        p[max(j,-R)+R] += z
    require(0<sum(p)<=ONE,'total retained mass')
    return p


decay=exp(-1/I(B)).lo


def loss(p,K,a):
    # Upper bound on missing mass plus integral of [1-exp(a/B-S)]_+
    # over retained scores S. The exponential is rounded DOWN.
    q=power(p,K,1+2*R*K)
    tail=q[K*R+a+1:]
    z=D(1)
    rebate=D(0)
    for x in tail:
        z=DOWN.multiply(z,decay)
        rebate=DOWN.add(rebate,DOWN.multiply(z,D(x)))
    return UP.divide(UP.subtract(D(ONE-sum(q)+sum(tail)),rebate),D(ONE))


def bound(p,q,K,total,b):
    pos = loss(p,K,total-b)
    neg = loss(q,K,b)
    return (exp(I(b)/B)*pos+neg).hi


if __name__=='__main__':
    print('T=1000, sigma=2, delta=1e-8, zero-out, independent secret reshuffles.')
    print('Mean grid step .125, size 36000, log scale 2000, precision 88 bits.')
    one,half=means(I(1)),means(I('.5'))
    plus,minus=scores(one,1),scores(one,-1)
    halfplus,halfminus=scores(half,1),scores(half,-1)
    for K,total,b1,b2 in rows:
        f=bound(plus,halfminus,K,total,b1)
        r=bound(halfplus,minus,K,total,b2)
        print('K',K,'epsilon',total/B,'splits',b1/B,b2/B,'forward <=',UP.quantize(f,D('1e-15')),'reverse <=',UP.quantize(r,D('1e-15')))
        require(max(f,r)<D('1e-8'),'bound above requested delta')
