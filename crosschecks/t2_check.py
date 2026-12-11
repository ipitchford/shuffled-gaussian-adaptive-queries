"""Independent T=2 checks (one pass, batch size 1, zero-out, forward direction).

Written from the model definitions only (not from the certified code in checks/).
Units: positions are in multiples of the noise standard deviation; r = 1/sigma is
the clipping radius in those units, s = 2r.  Ghost response is 0.

  pair   : Chua et al. scalar pair  P=1/2[N(s,0)+N(0,s)],  Q=1/2[N(s/2,0)+N(0,s/2)]
  switch : the same queries, but at step 2 the target's response may change from +r to -r
           (same as the ordinary record) whenever that raises the conditional integral
           (Mausberg App. B type last-step switch; pointwise best of the two options)
  rule23 : adaptive rule of the form in [adapt, Thm 23]: step-1 responses at angle theta
           in R^2, step-2 target coincident with or antipodal to the ordinary record
  bound  : Corollary 3.4 at T=2 (m=1), both forms, closed form

Inner integrals over the step-2 output are exact (closed form via the roots of a
quadratic); outer integrals use adaptive quadrature (1-D, mpmath) or a fine tensor
trapezoid rule (2-D, numpy); the error control is stated in the output.
"""
import sys
import mpmath as mp
import numpy as np
from scipy.special import ndtr
from scipy.optimize import minimize_scalar

mp.mp.dps = 30

def H(v, x):
    """E(L_v - x)_+ for L_v = exp(vZ - v^2/2), x>0."""
    h = mp.log(x)/v - v/2
    return mp.ncdf(-h) - x*mp.ncdf(-h - v)

def cor22(s, lam):
    """Corollary 3.4 at m=1: min over t of [H_s(lam(1-t)) + E(1-t-L_{s/2})_+]/(1-t), and H_s(lam)+H_{s/2}(1)."""
    def f(t):
        t = mp.mpf(t)
        return (H(s, lam*(1-t)) + (H(s/2, 1-t) - t))/(1-t)
    res = minimize_scalar(lambda t: float(f(t)), bounds=(1e-9, 1-1e-9), method='bounded', options={'xatol':1e-12})
    return min(f(res.x), H(s, lam) + H(s/2, 1)), res.x

def inner1d(ws, mus):
    """Exact integral over y of (sum_i w_i phi(y-mu_i))_+ when every mu_i is 0, k or 2k (k>0).
    g(y)=sum_i w_i exp(mu_i y - mu_i^2/2) is the quadratic c0 + c1 u + c2 u^2 in u=exp(k y);
    its positive roots split the line, and each piece integrates to sums of normal cdfs."""
    ws = [mp.mpf(w) for w in ws]; mus = [mp.mpf(u) for u in mus]
    k = max(mus)/2 if len(set(mus)) == 3 else max(mus)
    c = [mp.mpf(0)]*3
    for w, u in zip(ws, mus):
        j = int(mp.nint(u/k)); assert abs(u - j*k) < mp.mpf(10)**-20
        c[j] += w*mp.exp(-u*u/2)
    if c[2] != 0:
        disc = c[1]**2 - 4*c[2]*c[0]
        us = [] if disc < 0 else [(-c[1] - mp.sqrt(disc))/(2*c[2]), (-c[1] + mp.sqrt(disc))/(2*c[2])]
    elif c[1] != 0:
        us = [-c[0]/c[1]]
    else:
        us = []
    roots = sorted(mp.log(u)/k for u in us if u > 0)
    g = lambda y: c[0] + c[1]*mp.exp(k*y) + c[2]*mp.exp(2*k*y)
    pts = [mp.ninf] + roots + [mp.inf]
    total = mp.mpf(0)
    for a, b in zip(pts[:-1], pts[1:]):
        if a == mp.ninf and b == mp.inf: mid = mp.mpf(0)
        elif a == mp.ninf: mid = b - 1
        elif b == mp.inf: mid = a + 1
        else: mid = (a + b)/2
        if g(mid) > 0:
            total += sum(w*(mp.ncdf(b - u) - mp.ncdf(a - u)) for w, u in zip(ws, mus))
    return total

def outer(fun):
    """1-D outer integral with two quadrature rules; returns value and the discrepancy."""
    a = mp.quad(fun, [-mp.inf, -4, 0, 2, 4, 8, mp.inf], method='tanh-sinh')
    b = mp.quad(fun, [-mp.inf, -4, 0, 2, 4, 8, mp.inf], method='gauss-legendre')
    return a, abs(a - b)

def pair(s, lam):
    phi = mp.npdf
    def f(y1):
        # step-2 Gaussians at 0 (ordinary), s (real target), s/2 (ghost)
        A = (phi(y1 - s) - lam*phi(y1 - s/2))/2   # target was in slot 1: slot 2 ordinary (mean 0) under both
        B = phi(y1)/2                              # target in slot 2, real: mean s
        C = -lam*phi(y1)/2                         # target in slot 2, ghost: mean s/2
        return inner1d([A, B, C], [0, s, s/2])
    return outer(f)

def switch(s, lam):
    phi = mp.npdf
    def f(y1):
        A = (phi(y1 - s) - lam*phi(y1 - s/2))/2
        B = phi(y1)/2
        C = -lam*phi(y1)/2
        base = inner1d([A, B, C], [0, s, s/2])
        sw = inner1d([A + B, C], [0, s/2])       # target moved onto the ordinary value
        return max(base, sw)
    return outer(f)

def rule23(r, lam, theta, n=1601, half=9.0):
    """Forward value of the adaptive rule: step 1 ordinary at r e1, target at r(cos t, sin t), ghost 0;
    step 2 ordinary at +r e, target at +r e (coincident) or -r e (antipodal), ghost 0, choosing the
    better option pointwise.  Exact inner integral (closed form, vectorised); 2-D trapezoid outer."""
    xs = np.linspace(-half, half + 2*r, n); ys = np.linspace(-half - r, half + r, n)
    X, Y = np.meshgrid(xs, ys, indexing='ij')
    ph = lambda x, y: np.exp(-(x*x + y*y)/2)/(2*np.pi)
    a1 = (r*np.cos(theta), r*np.sin(theta)); o1 = (r, 0.0)
    wA = 0.5*(ph(X - a1[0], Y - a1[1]) - lam*ph(X, Y))   # coefficient of phi(y2 - o2)
    wB = 0.5*ph(X - o1[0], Y - o1[1])                     # target at step 2 (real): +, ghost at step 2: -lam*wB
    # coincident: ((wA+wB) phi_r - lam wB phi_0)_+ in 1-D ;  antipodal: (wB phi_{-r} - lam wB phi_0 + wA phi_r)_+
    def two(p, q, d):
        """int (p phi(y-d) - q phi(y))_+ dy for p>0,q>0, d>0: region y > y0."""
        with np.errstate(divide='ignore', invalid='ignore'):
            y0 = np.log(q/p)/d + d/2
        return np.where(p > 0, np.where(q > 0, p*ndtr(d - y0) - q*ndtr(-y0), p), 0.0)
    coinc = two(np.maximum(wA + wB, 0), lam*wB, r)
    # antipodal with wA<0: g(y)= wB e^{-r y - r^2/2} - lam wB + wA e^{r y - r^2/2}: positive on y < y*, root of
    # wB u^{-1} e^{-r^2/2} + wA u e^{-r^2/2} = lam wB (u=e^{ry}); with wA<=0 the left side is decreasing in u.
    with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
        a = -wA*np.exp(-r*r/2); b = lam*wB; c = wB*np.exp(-r*r/2)   # positive iff c/u - a u - b > 0 -> a u^2 + b u - c < 0
        u = np.where(a > 0, (-b + np.sqrt(b*b + 4*a*c))/(2*np.where(a > 0, a, 1)), c/b)
        ys0 = np.log(u)/r
        anti = wB*ndtr(ys0 + r) - lam*wB*ndtr(ys0) + wA*ndtr(ys0 - r)
    anti = np.where(wA < 0, np.maximum(anti, 0), 0.0)
    J = np.maximum(coinc, anti)
    hx, hy = xs[1] - xs[0], ys[1] - ys[0]
    w = np.ones(n); w[0] = w[-1] = 0.5
    return float(np.einsum('i,j,ij->', w, w, J)*hx*hy)

if __name__ == '__main__':
    print('T=2, one pass, b=1, zero-out, forward direction. delta values.')
    for sigma in ('1', '2', '0.5'):
        for eps in ('0.5', '1'):
            r = 1/mp.mpf(sigma); s = 2*r; lam = mp.e**mp.mpf(eps)
            dp, ep = pair(s, lam)
            dsw, esw = switch(s, lam)
            th = np.linspace(0, np.pi, 13)
            vals = [rule23(float(r), float(lam), t) for t in th]
            k = int(np.argmax(vals))
            res = minimize_scalar(lambda t: -rule23(float(r), float(lam), t), bounds=(th[max(k-1,0)], th[min(k+1,12)]), method='bounded', options={'xatol':1e-4})
            d23 = -res.fun
            cb, tbest = cor22(s, lam)
            print(f'sigma={sigma} eps={eps}: pair={mp.nstr(dp,10)} (+-{mp.nstr(ep,2)})  switch={mp.nstr(dsw,10)} (+-{mp.nstr(esw,2)})'
                  f'  rule23={d23:.8g} (theta={res.x:.4f})  Cor3.4={mp.nstr(cb,10)}  switch/pair-1={mp.nstr(dsw/dp-1,4)}')
            assert dsw > dp*(1 + 1e-6), 'switch should beat the pair (P1)'
            assert d23 <= float(cb)*(1 + 1e-9) and float(dsw) <= float(cb), 'Corollary 3.4 violated'
            sys.stdout.flush()
