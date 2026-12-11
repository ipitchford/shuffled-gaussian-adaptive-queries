"""Cross-check the one-pass numerical calculations with mpmath (tested 1.3.0).

Run from the checks directory with python3 -B precision.py. The mpmath
calculation uses 100 decimal places, so it can detect poor enclosures
or implementation errors. It uses the same analytic inequality and the
same split parameters. It is a consistency check, not an interval proof.
"""
import mpmath as mp
from calibrate import ROWS, upper, I, exp, gaussian_cap, require

mp.mp.dps = 100


def F(x):
    return mp.erfc(-x / mp.sqrt(2)) / 2


def tail(v, y):
    return F(-mp.log(y) / v - v / 2)


def moment(v, y, k):
    """Raw moment of order k of min(lognormal, y), including k=0 and 1."""
    factor = mp.exp(k * (k - 1) * v**2 / 2)
    return factor * F(mp.log(y) / v - (k - mp.mpf('.5')) * v) + y**k * tail(v, y)


def alternative(T, value, reverse, params):
    eps, ps = params
    t, H, alpha, r, G = map(mp.mpf, ps)
    v, w = 2 / mp.mpf(value), 1 / mp.mpf(value)
    if reverse:
        v, w = w, v
    m = T - 1
    a = alpha / H
    x = m * (mp.exp(mp.mpf(eps)) * (1 - t) - 1) + 1
    z = m * r
    p = tail(v, H)
    d = 1 - moment(v, H, 1)
    var = moment(v, H, 2) - (1 - d)**2
    mgf = mp.fsum([moment(v, H, k) * (a**k / mp.factorial(k))
                   / (1 - (alpha / 55 if k == 54 else 0))
                   for k in range(55)])

    def C(n, y):
        return (mgf / mp.exp(a))**n * mp.exp(-a * y) / (mp.e * a)

    y = x - z
    f = mp.mpf('.399') * mp.exp(-(mp.log(y) / v + v / 2)**2 / 2) / (v * y)
    pos = (C(m, x - 1) / m + 1 - moment(v, x, 1)
           + f * ((m - 1) * var + ((m - 1) * d)**2) / 2
           + p * C(m - 1, z) + (m - 1) * p * d)
    M = moment(w, G, 1)
    v2 = moment(w, G, 2) - M**2
    r = (t + M - 1) * M / v2
    L = mp.log1p(r)
    neg = mp.exp(m * v2 * (r - L * (1 + r)) / M**2) * M / (mp.e * m * L)
    return (pos + neg) / (1 - t)


def gaussian(sigma, epsilon):
    u = 1 / mp.mpf(sigma)
    return F(u / 2 - epsilon / u) - mp.exp(epsilon) * F(-u / 2 - epsilon / u)


def run():
    print('mpmath, 100 decimal places. Cross-check of calibrate.py with original enclosures.')
    print('T sigma forward reverse smallest_G_on_mesh')
    for T, value, fwd, rev in ROWS:
        checks = []
        for direction, params in enumerate((fwd, rev)):
            a = alternative(T, value, direction, params)
            t, H, alpha, ratio, G = map(I, params[1])
            b = upper(T, 2 / I(value), t, H, alpha, ratio * (T - 1), G, direction,
                      lam=exp(params[0]))
            require(mp.mpf(str(b.lo)) <= a <= mp.mpf(str(b.hi)), 'inconsistent bound')
            checks.append(mp.nstr(a, 14))
        cap = gaussian_cap(I(value))
        c = mp.mpf(str(cap))
        require(gaussian(value, c) <= mp.mpf('1e-6') < gaussian(value, c - mp.mpf('.0001')),
                'inconsistent Gaussian cap')
        print(T, value, *checks, cap)
    print('PASS. All directional evaluations lie in their unrounded intervals and all caps agree.')


if __name__ == '__main__':
    run()

