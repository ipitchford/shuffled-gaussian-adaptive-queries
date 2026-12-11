"""Finite diagnostic only. Design formulas (Section 8, Table 4) against the certified brackets.

For one pass, epsilon 1 and delta 1e-6, compare three noise multipliers with
the certified zero-out brackets of finite.py and refine.py:
  (i)  the leading-order formula sigma ~ 2/sqrt(q_beta log T), delta = T^-beta;
  (ii) the root of H_s(T(e-1)) = delta, the leading term of Theorem 2.1.
Ordinary binary64 arithmetic. Nothing here certifies privacy.
Run: python3 design.py
"""
from math import erfc, expm1, log, sqrt


def tail(z):
    return 0.5 * erfc(z / sqrt(2.0))


def hinge(s, y):
    h = log(y) / s - s / 2.0
    return tail(h) - y * tail(h + s)


def root(f, lo, hi):
    for _ in range(80):
        mid = (lo + hi) / 2.0
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return (lo + hi) / 2.0


# T, certified zero-out bracket (fails at, suffices at) from finite.py and refine.py
BRACKETS = [(1000, 1.369, 1.438), (10000, 1.101, 1.117),
            (100000, 0.926, 0.931), (1000000, 0.803, 0.806)]

if __name__ == '__main__':
    print('T,beta,formula_sigma,leading_root_sigma,bracket_lo,bracket_hi,formula_excess_over_bracket_hi,root_inside')
    for T, lo, hi in BRACKETS:
        delta = 1e-6
        beta = -log(delta) / log(T)
        qb = 2.0 * (sqrt(beta + 1.0) - sqrt(beta)) ** 2
        formula = 2.0 / sqrt(qb * log(T))
        lead = root(lambda sg: hinge(2.0 / sg, T * expm1(1.0)) - delta, 0.3, 5.0)
        inside = lo < lead <= hi
        assert inside, 'leading root outside the certified bracket'
        print(f'{T},{beta:.4f},{formula:.5f},{lead:.6f},{lo},{hi},{formula/hi-1:.4f},{inside}')
