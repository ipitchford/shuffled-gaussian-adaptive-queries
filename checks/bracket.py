"""Finite relative brackets for Theorem 2.1 at one pass (Section 5 of the manuscript).

For zero-out, one fresh pass, batch count T, noise multiplier sigma and epsilon,
the forward worst divergence Delta_+ lies in [lower, upper] where
  lower = maximum test applied to the reference example, with the threshold chosen
          by a floating-point search and then evaluated with directed rounding;
  upper = the Appendix B refinement of Corollary 3.4 (refine.upper), with its split
          parameters chosen by a floating-point search and then verified with
          directed rounding.
The leading term H_s(Tc) of Theorem 2.1 is enclosed in the same arithmetic.
Each printed ratio is an outward-rounded enclosure, so upper/lower bounds the
factor by which the reference example's maximum test can understate Delta_+.

Run: python3 bracket.py             (verifies the stored rows)
     python3 bracket.py --search    (floating-point parameter search, about 15 minutes)
The floating-point search uses mpmath; only the directed evaluations certify.
"""
from decimal import Context, ROUND_CEILING, ROUND_FLOOR
import mpmath as mp
from finite import Interval as I, Phi, exp, log, call, require, D
from refine import upper as refined_upper

mp.mp.dps = 40


def lower_test(T, s, lam, z):
    """Lower bound for the max test at threshold z: P(reject) - lam Q(reject), directed.

    With n = T - 1, p = P(N > z), a = P(N > z - s), b = P(N > z - s/2) and
    C = (1 - p)^n, the exact value is C (a - lam b) - (lam - 1)(1 - C).
    1 - C is the probability of a union of n independent events of probability p,
    so the Bonferroni inequality 1 - C <= S1 - S2 + S3 (S_k = binom(n, k) p^k)
    gives a lower bound without the cancellation in 1 - (1 - p)^n, which defeats
    fixed precision once p T is small compared with the working precision.
    The value is increasing in C because a - lam b > 0, so C >= 1 - union suffices.
    """
    n = I(T - 1)
    p, a, b = Phi(-z), Phi(s - z), Phi(s / 2 - z)
    union = n * p - n * (n - 1) / 2 * p ** 2 + n * (n - 1) * (n - 2) / 6 * p ** 3
    gap = a - lam * b
    require(gap.lo > 0 and union.hi < 1, 'lower test guards')
    return (1 - union) * gap - (lam - 1) * union


# ---------- floating-point twins used only to choose parameters ----------

def fPhi(x):
    return mp.ncdf(x)


def fcall(v, x):
    h = mp.log(x) / v - v / 2
    return mp.ncdf(-h) - x * mp.ncdf(-h - v)


def flower(T, s, lam, z):
    # Floating twin used only by the search. For sigma 2 and T >= 10^8 it cancels to
    # zero at 40 digits, so the search keeps the default threshold z0 there.
    common = fPhi(z) ** (T - 1)
    return (1 - fPhi(z - s) * common) - lam * (1 - fPhi(z - s / 2) * common)


def fclip(v, H):
    r = mp.log(H) / v
    prob = mp.ncdf(-r - v / 2)
    excess = fcall(v, H)
    second = mp.e ** (v * v) * mp.ncdf(r - 3 * v / 2) + H * H * prob
    return prob, excess, second - (1 - excess) ** 2


def fbennett(m, v, z, M):
    r = M * z / v
    y = mp.log(1 + r)
    h = (1 + r) * y - r
    return mp.e ** (-m * v * h / (M * M)) / (mp.e * (m / M) * y)


def fupper(T, s, t, H, alpha, z, G, lam):
    m = T - 1
    v, w = s, s / 2
    a = alpha / H
    x = m * (lam * (1 - t) - 1) + 1
    if not (x - z - H > 0 and H > 1 and a > 0 and z > 0 and 0 < t < 1 and alpha < 55):
        return mp.inf
    p, d, var = fclip(v, H)
    U = 1 + a * (1 - d)
    r = mp.log(H) / v
    for j in range(2, 55):
        mom = mp.e ** (j * (j - 1) / 2 * v * v) * mp.ncdf(r - (j - mp.mpf(1) / 2) * v) + p * H ** j
        term = mom * a ** j / mp.factorial(j)
        U += term if j < 54 else term / (1 - alpha / 55)
    u = mp.log(U) - a

    def cost(b, y):
        return mp.e ** (b * u - a * y) / (mp.e * a)
    y = x - z
    dens = mp.mpf('0.399') * mp.e ** (-(mp.log(y) / v + v / 2) ** 2 / 2) / (v * y)
    curv = dens * ((m - 1) * var + ((m - 1) * d) ** 2) / 2
    pos = cost(m, x - 1) / m + fcall(v, x) + curv + p * cost(m - 1, z) + (m - 1) * p * d
    _, d2, v2 = fclip(w, G)
    if not t - d2 > 0:
        return mp.inf
    return (pos + fbennett(m, v2, t - d2, 1 - d2)) / (1 - t)


def search_upper(T, s, lam):
    """Nelder-Mead over transformed split parameters (floating point, not certifying)."""
    c = lam - 1
    m = T - 1
    xT = m * c + 1

    def unpack(q):
        t = 1 / (1 + mp.e ** (-q[0]))
        H = 1 + mp.e ** q[1]
        alpha = 55 / (1 + mp.e ** (-q[2]))
        ratio = 1 / (1 + mp.e ** (-q[3]))
        G = 1 + mp.e ** q[4]
        x = m * (lam * (1 - t) - 1) + 1
        z = ratio * (x - H)
        return t, H, alpha, z, G

    def f(*q):
        try:
            val = fupper(T, s, *unpack(q), lam)
        except (ValueError, ZeroDivisionError, OverflowError):
            return mp.mpf(1e300)
        if not mp.isfinite(val) or val <= 0:
            return mp.mpf(1e300)
        return mp.log(val)
    best = None
    for t0 in (mp.mpf('0.02'), mp.mpf('0.1'), mp.mpf('0.3')):
        for h0 in (xT / 2, xT / 8):
            q0 = [mp.log(t0 / (1 - t0)), mp.log(h0), mp.mpf(0), mp.mpf(0), mp.log(m ** 0.5 + 10)]
            q = nelder_mead(f, q0)
            val = f(*q)
            if best is None or val < best[0]:
                best = (val, q)
    return unpack(best[1])


def nelder_mead(f, x0, step=0.7, iters=900):
    n = len(x0)
    pts = [list(x0)] + [[x0[j] + (step if j == i else 0) for j in range(n)] for i in range(n)]
    vals = [f(*p) for p in pts]
    for _ in range(iters):
        order = sorted(range(n + 1), key=lambda k: vals[k])
        pts = [pts[k] for k in order]
        vals = [vals[k] for k in order]
        cen = [sum(p[j] for p in pts[:-1]) / n for j in range(n)]
        xr = [cen[j] + (cen[j] - pts[-1][j]) for j in range(n)]
        fr = f(*xr)
        if fr < vals[0]:
            xe = [cen[j] + 2 * (cen[j] - pts[-1][j]) for j in range(n)]
            fe = f(*xe)
            pts[-1], vals[-1] = (xe, fe) if fe < fr else (xr, fr)
        elif fr < vals[-2]:
            pts[-1], vals[-1] = xr, fr
        else:
            xc = [cen[j] + (pts[-1][j] - cen[j]) / 2 for j in range(n)]
            fc = f(*xc)
            if fc < vals[-1]:
                pts[-1], vals[-1] = xc, fc
            else:
                for k in range(1, n + 1):
                    pts[k] = [pts[0][j] + (pts[k][j] - pts[0][j]) / 2 for j in range(n)]
                    vals[k] = f(*pts[k])
    return pts[min(range(n + 1), key=lambda k: vals[k])]


def search_lower(T, s, lam):
    z0 = mp.log(T * (lam - 1)) / s + s / 2
    zz = mp.findroot(lambda z: mp.diff(lambda u: flower(T, s, lam, u), z), z0)
    return zz if flower(T, s, lam, zz) > flower(T, s, lam, z0) else z0


def dec(x, places=6):
    """Short decimal string for a parameter (exactness is irrelevant: the bound is re-verified)."""
    return mp.nstr(x, places, strip_zeros=False).replace('e', 'E')


GRID = [(sig, T) for sig in ('1', '2') for T in
        (100, 1000, 10**4, 10**5, 10**6, 10**7, 10**8, 10**10, 10**12)]

# (sigma, T, lower threshold z, t, H, alpha, z_split, G), produced by `python3 bracket.py --search`.
ROWS = [
    ('1', 100, '3.74694070790', '0.159389', '68.1761', '2.29129', '41.7129', '7.52262'),
    ('1', 1000, '4.77879103105', '0.111799', '646.735', '3.99554', '514.936', '13.9610'),
    ('1', 10000, '5.89289123311', '0.0533859', '6632.96', '7.28986', '4870.83', '31.2542'),
    ('1', 100000, '7.03252608657', '0.0217872', '44126.8', '10.9915', '38989.3', '77.2915'),
    ('1', 1000000, '8.18012668839', '0.00839042', '300284.', '15.4997', '277963.', '201.174'),
    ('1', 10000000, '9.33025078846', '0.00312538', '1.94792E+6', '20.6463', '1.84565E+6', '541.598'),
    ('1', 100000000, '10.4811737425', '0.00113761', '1.20764E+7', '26.4199', '1.16046E+7', '1492.05'),
    ('1', 10000000000, '12.7835878923', '0.000143662', '4.20861E+8', '39.8622', '4.10758E+8', '1.76884E+11'),
    ('1', 1000000000000, '15.0861729853', '1.73622E-5', '1.34058E+10', '54.0046', '1.35476E+10', '118101.'),
    ('2', 100, '5.87206504355', '0.231364', '73.6054', '8.28847', '25.4062', '1.99292'),
    ('2', 1000, '7.94908013360', '0.123339', '1070.94', '22.6919', '184.784', '3.30648'),
    ('2', 10000, '10.2516652266', '0.0512336', '1824.53', '25.4001', '1835.72', '302.814'),
    ('2', 100000, '12.5542503196', '0.0199231', '10412.2', '38.9028', '10413.6', '278.778'),
    ('2', 1000000, '14.8568354126', '0.00749193', '56813.4', '53.5026', '57692.3', '77.6525'),
    ('2', 10000000, '17.1594205056', '0.00275059', '299274.', '54.9998', '391441.', '1151.14'),
    ('2', 100000000, '19.4620055986', '0.000991309', '1.57389E+6', '54.9900', '2.66125E+6', '3.16719E+14'),
    ('2', 10000000000, '24.0671757846', '0.000123545', '4.28967E+7', '54.9900', '1.11730E+8', '9.48325E+14'),
    ('2', 1000000000000, '28.6723459705', '1.48016E-5', '1.15445E+9', '54.9900', '4.28437E+9', '181169.'),
]


def search_rows():
    for sig, T in GRID:
        sF = 2 / mp.mpf(sig)
        z = search_lower(T, sF, mp.e)
        t, H, alpha, zz, G = search_upper(T, sF, mp.e)
        # The capped series needs alpha < 55; a printed 55.0000 is moved just inside.
        alpha = min(alpha, mp.mpf('54.99'))
        print(repr((sig, T, dec(z, 12)) + tuple(dec(q) for q in (t, H, alpha, zz, G))) + ',', flush=True)


DN, UPR = ROUND_FLOOR, ROUND_CEILING


def sci(x, rounding):
    """Seven significant digits, rounded outwards in the given direction."""
    return f'{Context(prec=7, rounding=rounding).plus(D(x)):.6E}'


def fix(x, rounding):
    """Four decimal places, rounded outwards in the given direction."""
    return str(D(x).quantize(D('0.0001'), rounding=rounding))


def verify_rows():
    print('One fresh pass. Zero-out, forward direction. epsilon 1. Directed rounding; printed values rounded outwards.')
    print('sigma,T,lead_lo,lead_hi,lower_lo,upper_hi,upper_over_lower_hi,lower_over_lead_lo,upper_over_lead_hi')
    lamI = exp(1)
    for sig, T, z, *params in ROWS:
        sI = 2 / I(sig)
        low = lower_test(T, sI, lamI, I(z))
        t, H, alpha, zz, G = map(I, params)
        up = refined_upper(T, sI, t, H, alpha, zz, G, False, lamI)
        lead = call(sI, T * (lamI - 1))
        require(low.lo > 0 and up.hi > low.lo, 'bracket')
        print(f'{sig},{T},{sci(lead.lo, DN)},{sci(lead.hi, UPR)},{sci(low.lo, DN)},{sci(up.hi, UPR)},'
              f'{fix((up / low).hi, UPR)},{fix((low / lead).lo, DN)},{fix((up / lead).hi, UPR)}', flush=True)


if __name__ == '__main__':
    import sys
    if sys.argv[1:] == ['--search']:
        search_rows()
    else:
        verify_rows()
