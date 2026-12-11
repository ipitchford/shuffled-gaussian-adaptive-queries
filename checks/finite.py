#!/usr/bin/env python3
"""Outward-rounded finite certificates for a single Gaussian shuffle.

Run: python3 finite.py
One custom row: python3 finite.py T sigma_lo sigma_hi t eta H G
For example: python3 finite.py 1000000 .803 .823 .075 .389 124500 2100

No Python packages required. Requires the MPFR 4 shared library (libmpfr.so.6
with the usual 64-bit Unix ABI). Model defaults: radius 1, epsilon 1, target
delta 1e-6. The guard parameters were selected numerically. Their optimality
plays no role. Each row is verified anew by interval arithmetic, without
relying on the floating-point search or a normal approximation.

Algebra uses decimal arithmetic rounded towards minus/plus infinity. MPFR
encloses each call to exp, log, sqrt and erfc. In particular erfc decreases,
so its input is rounded in the opposite direction to its output. MPFR
returns decimal strings with directed rounding. No binary64 numbers enter
the certificates. The output endpoints are rounded outwards once again.
"""
import ctypes as ct
from ctypes.util import find_library
from decimal import Decimal as D, Context, ROUND_FLOOR, ROUND_CEILING
import sys

DOWN = Context(prec=75, rounding=ROUND_FLOOR)
UP = Context(prec=75, rounding=ROUND_CEILING)
BITS = 320
DIGITS = 84
RNDU, RNDD = 2, 3


class MP(ct.Structure):
    _fields_ = [('prec', ct.c_long), ('sign', ct.c_int), ('exp', ct.c_long),
                ('limbs', ct.POINTER(ct.c_ulong))]


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


require(ct.sizeof(ct.c_long) == ct.sizeof(ct.c_void_p) == 8, "Use 64-bit Unix")
lib = ct.CDLL(find_library('mpfr') or 'libmpfr.so.6')
P, I, S, L = ct.POINTER(MP), ct.c_int, ct.c_char_p, ct.c_long


def bind(name, result, *args):
    f = getattr(lib, 'mpfr_' + name)
    f.argtypes, f.restype = args, result
    return f


init2 = bind('init2', None, P, L)
clear = bind('clear', None, P)
set_str = bind('set_str', I, P, S, I, I)
get_str = bind('get_str', ct.c_void_p, S, ct.POINTER(L), I, ct.c_size_t, P, I)
is_num = bind('number_p', I, P)
is_zero = bind('zero_p', I, P)
FUN = {name: bind(name, I, P, P, I) for name in ('log', 'sqrt', 'exp', 'erfc')}


def unary(name, x, direction):
    """One directed endpoint of an elementary function of an exact decimal."""
    mode_in = (RNDU + RNDD - direction) if name == 'erfc' else direction
    u, v = MP(), MP()
    init2(u, BITS)
    init2(v, BITS)
    try:
        require(set_str(u, str(x).encode('ascii'), 10, mode_in) == 0, 'MPFR input')
        require(is_num(u) and (not is_zero(u) or x == 0), 'MPFR input range')
        FUN[name](v, u, direction)
        require(is_num(v), 'MPFR non-finite output')
        if is_zero(v):
            require((name == 'log' and x == 1) or (name == 'sqrt' and x == 0),
                    'MPFR underflow or insufficient precision')
            return D(0)
        exponent = L()
        buf = ct.create_string_buffer(DIGITS + 4)
        require(get_str(buf, ct.byref(exponent), 10, DIGITS, v, direction),
                'MPFR output')
        digits = buf.value.decode('ascii')
        require(len(digits.lstrip('-')) == DIGITS, 'decimal conversion')
        return D(digits + 'e' + str(exponent.value - DIGITS))
    finally:
        clear(v)
        clear(u)


class Interval:
    def __init__(self, lo, hi=None):
        if isinstance(lo, Interval):
            self.lo, self.hi = lo.lo, lo.hi
        else:
            require(not isinstance(lo, float) and not isinstance(hi, float),
                    'Use decimal strings, not floats')
            self.lo, self.hi = D(lo), D(lo if hi is None else hi)
        require(self.lo.is_finite() and self.hi.is_finite() and self.lo <= self.hi,
                'invalid interval')

    def __add__(self, y):
        y = Interval(y)
        return Interval(DOWN.add(self.lo, y.lo), UP.add(self.hi, y.hi))

    __radd__ = __add__

    def __neg__(self):
        return Interval(self.hi.copy_negate(), self.lo.copy_negate())

    def __sub__(self, y):
        return self + (-Interval(y))

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        y = Interval(y)
        pairs = [(a, b) for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return Interval(min(DOWN.multiply(*p) for p in pairs),
                        max(UP.multiply(*p) for p in pairs))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = Interval(y)
        require(y.lo > 0, 'division by non-positive interval')
        return self * Interval(DOWN.divide(D(1), y.hi), UP.divide(D(1), y.lo))

    def __rtruediv__(self, y):
        return Interval(y) / self

    def __pow__(self, k):
        require(isinstance(k, int) and k >= 0, 'use non-negative integer powers')
        a, r = self, Interval(1)
        while k:
            if k % 2:
                r = r * a
            k //= 2
            if k:
                a = a * a
        return r

    def func(self, name):
        l, h = (self.hi, self.lo) if name == 'erfc' else (self.lo, self.hi)
        return Interval(unary(name, l, RNDD), unary(name, h, RNDU))

    def display(self, places=12):
        unit = D('1e-' + str(places))
        return f'[{DOWN.quantize(self.lo, unit)}, {UP.quantize(self.hi, unit)}]'


def exp(x):
    return Interval(x).func('exp')


def log(x):
    require(Interval(x).lo > 0, 'log domain')
    return Interval(x).func('log')


ROOT2 = Interval(2).func('sqrt')
E = exp(1)


def Phi(x):
    return (-Interval(x) / ROOT2).func('erfc') / 2


def call(s, H):
    """E[(L_s-H)_+], L_s=exp(s Z-s^2/2) for a standard normal Z."""
    r = log(H) / s
    return Phi(s / 2 - r) - H * Phi(-s / 2 - r)


def clip(s, H):
    """Tail probability, mean excess and variance of min(L_s,H)."""
    r = log(H) / s
    prob = Phi(-r - s / 2)
    excess = call(s, H)
    second = exp(s ** 2) * Phi(r - 3 * s / 2) + H ** 2 * prob
    var = second - (1 - excess) ** 2
    require(prob.lo > 0 and excess.lo > 0 and excess.hi < 1 and var.lo > 0,
            'clipping moments unresolved')
    return prob, excess, var


def bennett(m, v, z, M):
    """Upper bound for the expected excess of an average over z."""
    require(z.lo > 0 and M.lo > 0 and v.lo > 0, 'Bennett arguments')
    r = M * z / v
    y = log(1 + r)
    h = (1 + r) * y - r
    require(h.lo > 0, 'Bennett exponent')
    return exp(-m * v * h / (M ** 2)) / (E * (m / M) * y)


def upper(T, s, t, eta, H, G, lam):
    """Both directions and adjacency conventions, via the diameter bound.

    H clips the upper-side sum. G independently clips the lower-side sum.
    For either sign, convex order permits replacing an actual distance by s.
    """
    m = T - 1
    u = lam * (1 - t) - 1
    require(T >= 2 and t.lo > 0 and t.hi < 1 and eta.lo > 0 and (u - eta).lo > 0,
            'split parameters')
    p, d, v = clip(s, H)
    _, dg, vg = clip(s, G)
    require((t - dg).lo > 0, 'lower clipping threshold')
    terms = (bennett(m, v, eta, H), call(s, H + m * (u - eta)),
             (m - 1) * p * d, bennett(m, vg, t - dg, 1 - dg))
    return sum(terms) / (1 - t)


def lower(T, s, lam):
    """Max-test lower bounds for zero-out and replacement respectively."""
    r = log(T * (lam - 1)) / s
    c = Phi(r + s / 2)
    common = c ** (T - 1)
    present = 1 - Phi(r - s / 2) * common
    absent = 1 - Phi(r) * common
    ordinary = 1 - c ** T
    return present - lam * absent, present - lam * ordinary


ROWS = [
    (1000,    '1.369', '1.653', '.245', '.653', 138,    10),
    (10000,   '1.101', '1.194', '.162', '.569', 1450,   62),
    (100000,  '.926',  '.965',  '.105', '.473', 13800,  390),
    (1000000, '.803',  '.823',  '.075', '.389', 124500, 2100),
]


def check(T, sigma_lo, sigma_hi, t, eta, H, G, eps='1', delta='1e-6', radius='1'):
    T = int(T)
    a, b, t, eta, H, G, R = map(Interval, (sigma_lo, sigma_hi, t, eta, H, G, radius))
    lam = exp(eps)
    require(0 < a.lo < b.lo and R.lo > 0 and lam.lo > 1, 'model parameters')
    zero, repl = lower(T, 2 * R / a, lam)
    cap = upper(T, 2 * R / b, t, eta, H, G, lam)
    print(f'T={T}   sigma_lo={a.lo}   sigma_hi={b.lo}   '
          f't={t.lo}   eta={eta.lo}   H={H.lo}   G={G.lo}')
    print(f'  Max test at sigma_lo, zero-out     {zero.display()}')
    print(f'  Max test at sigma_lo, replacement  {repl.display()}')
    print(f'  Upper bound at sigma_hi, both      {cap.display()}')
    require(min(zero.lo, repl.lo) > D(delta) > cap.hi, 'bracket not certified')
    print('  PASS')


if __name__ == '__main__':
    if len(sys.argv) not in (1, 8):
        raise SystemExit('Usage: python3 finite.py [T sigma_lo sigma_hi t eta H G]')
    print('Radius 1, epsilon 1, delta 0.000001. One pass. Intervals round outwards.')
    print('Each interval encloses the stated bound, not the unknown privacy profile.')
    for row in ROWS if len(sys.argv) == 1 else [sys.argv[1:]]:
        check(*row)
