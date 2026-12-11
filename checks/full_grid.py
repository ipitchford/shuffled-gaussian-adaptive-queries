"""Both directional exchange bounds on the full T=1000 benchmark.

MPFR, decimal arithmetic and exact nonnegative integer convolutions.
The multiscale grid accommodates the much longer right tail at sigma=1.
All probabilities are submasses. At evaluation every deficit costs one.
"""
from decimal import ROUND_CEILING
from finite import Interval as I, call, log, exp, require, D, DOWN, UP
from scores import times, power, ONE
from epochs import means, m

A, levels, radix = 4096, 11, 4
B = 2000
Ks = (1, 2, 3, 5, 10, 20)


def spread(a):
    """Mean-preserving spread to the adjacent points of the coarser grid."""
    b = [0] * ((len(a)+radix-1)//radix + 1)
    for i,z in enumerate(a):
        j,k = divmod(i,radix)
        b[j] += z*(radix-k)
        if k:
            b[j+1] += z*k
    return [z//radix for z in b]


def add(a,b):
    out = a[:]
    if len(out)<len(b):
        out.extend([0]*(len(b)-len(out)))
    for i,z in enumerate(b):
        out[i] += z
    return out


def combine(a,b):
    """Classify independent operands by the larger of their grid levels."""
    out = [[0] for _ in range(levels)]
    x,y = [0],[0]
    for i,(u,v) in enumerate(zip(a,b)):
        # x, y are the coarsened masses from all earlier levels.
        xx,yy = add(x,u),add(y,v)
        p = times(u,yy,2*A)
        if i:
            p = add(p,times(x,v,2*A))
        out[i] = add(out[i],p[:A])
        if i+1<levels and len(p)>A:
            out[i+1] = [0]*(A//radix)+spread(p[A:])
        x,y = spread(xx),spread(yy)
    require(sum(map(sum,out))<=ONE,'row mass')
    return out


def heavy(den=2):
    require(den in (2,4), "supported initial spacing")
    # Initial spread on a nonuniform grid. Slopes of the stop loss determine
    # the rounded masses. The extra knot supplies the last right slope.
    points = [j*radix**i for i in range(levels)
              for j in range(A//radix if i else 0,A)]+[A*radix**(levels-1)]
    v = I(2)
    last,old,prev = I(1),I(1),0
    a = []
    for j in points[1:]:
        new = call(v,I(j)/den)
        slope = (old-new)*den/(j-prev)
        a.append(max(0,int(((last-slope)*ONE).lo)))
        last,old,prev = slope,new,j
    u = [a[:A]]
    for i in range(1,levels):
        start = A+(i-1)*(A-A//radix)
        u.append([0]*(A//radix)+a[start:start+A-A//radix])
    require(sum(map(sum,u))<=ONE and all(len(row)==A for row in u),'grid')
    # Binary powering. Each square is the sum of two independent copies.
    v = u
    for bit in bin(m)[3:]:
        v = combine(v,v)
        if bit=='1':
            v = combine(v,u)
    return [(j*radix**i*(8//den),z) for i,row in enumerate(v)
            for j,z in enumerate(row) if z]


def row(v,den=2):
    data = heavy(den) if v==2 else list(enumerate(means(I(v))))
    # Grid value is i/8 for the sum. For + use the size-biased measure.
    results = []
    lo = -2*B
    for sign in (1,-1):
        hi = (14 if v==2 and sign==1 else 2)*B
        p = [0]*(hi-lo+1)
        for i,z in data:
            if i==0 or z==0:
                continue
            t = 0 if i==8*m else int((sign*B*log(I(i)/(8*m))).hi.to_integral_value(rounding=ROUND_CEILING))
            if t>hi:
                continue
            p[max(t,lo)-lo] += i*z//(8*m) if sign==1 else z
        require(0<sum(p)<=ONE,'log score mass')
        results.append(p)
    return results


decay = exp(-1/I(B)).lo


def loss(q,K,a):
    """Scores on a grid beginning at -2K. Charge all missing mass."""
    tail = q[2*B*K+a+1:]
    z, rebate = D(1),D(0)
    for x in tail:
        z = DOWN.multiply(z,decay)
        rebate = DOWN.add(rebate,DOWN.multiply(z,D(x)))
    return UP.divide(UP.subtract(D(ONE-sum(q)+sum(tail)),rebate),D(ONE))


def bound(p,q,K,total,b):
    pos = loss(p,K,total-b)
    neg = loss(q,K,b)
    return (exp(I(b)/B)*pos+neg).hi


def convolve(p,K):
    return power(p,K,1+(len(p)-1)*K)


# (K, epsilon in 0.001 units, forward b and reverse b in 1/B units).
cases = {
    1:[(1,6146,429,1381), (2,6732,614,2099), (3,7187,756,2682),
       (5,7923,985,3649), (10,9307,1414,5530), (20,11354,2027,8404)],
    2:[(1,387,169,381), (2,480,240,554), (3,556,294,687),
       (5,690,379,903), (10,967,541,1306), (20,1383,777,1892)]
}


def check(p,q,r,s,K,eps,b,c,delta,sigma):
    require(eps*B%1000==0,'exact log threshold')
    idx = eps*B//1000
    require(0<min(b,c)<=max(b,c)<idx,'admissible split')
    f=bound(p,s,K,idx,b)
    rev=bound(r,q,K,idx,c)
    scale=D('1e-15')
    fu,ru = UP.quantize(f,scale),UP.quantize(rev,scale)
    print(f'1000,{K},{sigma},{delta},{D(eps)/1000:.3f},{D(b)/B:.4f},{D(c)/B:.4f},{fu},{ru}',flush=True)
    require(max(fu,ru)<D(delta),'upper certificate')


if __name__=='__main__':
    print('T,K,sigma,delta,epsilon,b_forward,b_reverse,upper_forward,upper_reverse')
    scores = {k:row(k) for k in (2,1,'.5')}
    for sigma in (1,2):
        positive = scores[2//sigma]
        negative = scores[1 if sigma==1 else '.5']
        require(tuple(x[0] for x in cases[sigma])==Ks,'benchmark rows')
        for K,eps,b,c in cases[sigma]:
            seq = [convolve(u,K) for u in positive+negative]
            check(*seq,K,eps,b,c,'1e-8',sigma)
            if K==sigma==1:
                check(*seq,K,4374,359,1152,'1e-6',sigma)
            if K==1 and sigma==2:
                # One-pass comparison with the archived Figure 2 value at sigma 2.
                check(*seq,K,243,132,341,'1e-6',sigma)

