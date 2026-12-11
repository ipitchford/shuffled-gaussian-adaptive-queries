#!/usr/bin/env python3
"""Like-for-like lower endpoints from the per-epoch maximum statistic.

Run python3 binned_max.py in this directory. Requires finite.py, scores.py,
top_two.py, MPFR and GMP.

Mausberg (Section VI.B) bins the largest translated observation of each epoch
at the standardised thresholds j/100, j = 0, ..., 1200, with both unbounded end
bins, and uses the resulting product experiment. Here the same binned statistic
is scored and convolved with the machinery of top_two.py (integer scores, masses
rounded down under P and up under Q, exact packed convolution). For each epoch
count the script reports the largest epsilon on a 1e-4 mesh at which the
resulting test still exceeds delta = 1e-8, and checks that value with directed
arithmetic. This places the maximum statistic and the two new statistics on the
same footing. Zero-out, T = 1000, fresh epochs.
"""
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR
from bisect import bisect_right
import math

from finite import Interval, Phi, exp, require
from top_two import differences, tail, T, SCALE

DELTA = D('1e-8')
GRID = [Interval(j) / 100 for j in range(0, 1201)]
EPOCHS = (1, 2, 3, 5, 10, 20)
# sigma -> (score rate, strict lower endpoint printed in Mausberg Table I,
#           lower endpoint of this work's statistic in Table 5)
SETTINGS = {
    1: (200, ('5.106', '5.538', '5.885', '6.423', '7.354', '8.646'),
        ('5.1066', '5.5444', '5.8963', '6.4434', '7.3986', '8.7380')),
    2: (4000, ('0.257', '0.289', '0.310', '0.338', '0.383', '0.438'),
        ('0.2622', '0.3014', '0.3289', '0.3715', '0.4609', '0.6214')),
}


def max_masses(v):
    F = [Phi(x) for x in GRID] + [Interval(1)]
    G = [Phi(x - v) for x in GRID] + [Interval(1)]
    probs = differences([y * x ** (T - 1) for x, y in zip(F, G)])
    mass = sum(probs)
    require(mass.lo <= 1 <= mass.hi, 'bin masses do not enclose one')
    return probs


def score_table(sigma, rate):
    p, q = max_masses(Interval(2) / sigma), max_masses(Interval(1) / sigma)
    cuts = [int((exp(Interval(2 * k - 1) / (2 * rate)) * SCALE).lo)
            for k in range(-rate + 1, 9 * rate + 1)]
    require(cuts == sorted(cuts), 'score cut points')
    bins = {}
    for x, y in zip(p, q):
        require(x.hi >= 0 and y.hi >= 0, 'negative probability')
        lo = max(0, int((x * SCALE).lo.to_integral_value(rounding=ROUND_FLOOR)))
        hi = int((y * SCALE).hi.to_integral_value(rounding=ROUND_CEILING))
        score = bisect_right(cuts, (lo * SCALE) // max(hi, 1)) - rate
        left, right = bins.get(score, (0, 0))
        bins[score] = left + lo, right + hi
    offset, last = min(bins), max(bins)
    coeff = [bins.get(i, (0, 0)) for i in range(offset, last + 1)]
    left, right = zip(*coeff)
    require(sum(left) <= SCALE <= sum(right), 'one-epoch mass bounds')
    return left, right, offset, len(p)


def all_tails(coeff, offset, k):
    """Integer numerators of Pr(sum of k scores >= c) for every attainable c."""
    width = (92 * k + 7) // 8
    from scores import packed_multiply
    require(min(coeff) >= 0 and sum(coeff) < 2 * SCALE, 'mass for packing')
    require((2 * SCALE) ** k < 2 ** (8 * width), 'insufficient packing width')
    packed = b''.join(x.to_bytes(width, 'little') for x in coeff)
    out, n = b'\x01', k
    while n:
        if n % 2:
            out = packed_multiply(out, packed)
        n //= 2
        if n:
            packed = packed_multiply(packed, packed)
    values = [int.from_bytes(out[i:i + width], 'little') for i in range(0, len(out), width)]
    require(sum(values) == sum(coeff) ** k, 'convolution total')
    suffix, acc = [0] * len(values), 0
    for i in range(len(values) - 1, -1, -1):
        acc += values[i]
        suffix[i] = acc
    return suffix, k * offset


def endpoint(left, right, offset, k):
    """Largest 1e-4 mesh point at which some score cutoff gives a lower bound above DELTA."""
    P, base = all_tails(left, offset, k)
    Q, _ = all_tails(right, offset, k)
    best = None
    for i in range(len(P)):
        p, q = P[i], Q[i]
        if q == 0 or p <= DELTA * SCALE ** k:
            continue
        # Floating point only proposes epsilon; the check below is directed.
        e = math.log((p / SCALE ** k - 1e-8) / (q / SCALE ** k))
        if best is None or e > best[0]:
            best = (e, i)
    e, i = best
    eps = D(e).quantize(D('1e-4'), rounding=ROUND_FLOOR)
    lower = (Interval(P[i]) - exp(eps) * Q[i]) / SCALE ** k
    require(lower.lo > DELTA, 'mesh point not certified')
    return eps, i + base, lower


def check():
    print('Per-epoch maximum, binned at j/100 (j = 0..1200), T=1000, delta=1e-8, zero-out.')
    print('sigma,K,maximum_statistic_lower,published_L_M,this_work_L,cutoff,certified_difference_lo')
    for sigma, (rate, published, ours) in SETTINGS.items():
        left, right, offset, cells = score_table(sigma, rate)
        for k, pub, new in zip(EPOCHS, published, ours):
            eps, cut, lower = endpoint(left, right, offset, k)
            print(f'{sigma},{k},{eps},{pub},{new},{cut},{lower.lo:.6E}')
            require(eps >= D(pub) - D('0.001'), 'maximum statistic far below published value')
    print('PASS. Each maximum-statistic value is a certified strict lower bound.')


if __name__ == '__main__':
    check()
