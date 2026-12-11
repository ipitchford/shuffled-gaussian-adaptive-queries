#!/usr/bin/env python3
"""Lower bound using the two largest observations in every epoch.

Run python3 top_two.py in this directory. Requires finite.py, scores.py, MPFR and GMP.
Zero-out adjacency, 1,000 batches per fresh epoch, noise multiplier 1.
The translated scalar example has 999 ordinary N(0,1) observations and
one N(v,1) observation in each epoch. v is 2 under P and 1 under Q.

A score selects a rejection region. Its accuracy as a log likelihood
approximation does not affect validity. For that region we bound P below
and Q above by directed arithmetic. All convolutions are exact integers.
"""
from bisect import bisect_right
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR

from finite import Interval, Phi, exp, require
from scores import packed_multiply

T = 1000
SCALE = 2**90
RATE = 200
# Epoch count, new test value, maximum-statistic endpoint from binned_max.py.
ROWS = [(1, '5.1066', '5.1066'), (2, '5.5444', '5.5390'),
        (3, '5.8963', '5.8865'), (5, '6.4434', '6.4246'),
        (10, '7.3986', '7.3564'), (20, '8.7380', '8.6513')]
GRID = [Interval(i) / 50 for i in range(105, 451)]  # 2.10, 2.12, ..., 9.00


def differences(values):
    """Successive differences of a cumulative probability starting at zero."""
    return [values[0]] + [a - b for a, b in zip(values[1:], values)]


def cell_masses(v):
    """Probabilities by largest and second-largest bin, ties included."""
    F = [Phi(x) for x in GRID] + [Interval(1)]
    G = [Phi(x - v) for x in GRID] + [Interval(1)]
    a, b = differences(G), differences(F)
    highest = differences([y * x**(T - 1) for x, y in zip(F, G)])
    # Distribution of the maximum of the remaining T-1 observations.
    ordinary = differences([x**(T - 1) for x in F])
    special = differences([y * x**(T - 2) for x, y in zip(F, G)])
    probs = []
    for i in range(len(F)):
        # In a strict pair i > j, the unique highest bin holds the special
        # observation, or one of T-1 possible ordinary observations.
        row = [a[i] * ordinary[j] + (T - 1) * b[i] * special[j]
               for j in range(i)]
        probs.extend(row)
        probs.append(highest[i] - sum(row))  # both largest in bin i
    mass = sum(probs)
    require(mass.lo <= 1 <= mass.hi, 'cell masses do not enclose one')
    require(len(probs) == len(F) * (len(F) + 1) // 2, 'cell count')
    return probs


def score_masses():
    """One deterministic integer score per cell, identical under P and Q."""
    p, q = cell_masses(2), cell_masses(1)
    # Approximate nearest RATE * log(ratio), clipped to [-RATE, 9*RATE].
    # Comparisons use an integer table of rounded exponential cut points.
    cuts = [int((exp(Interval(2*k - 1) / (2*RATE)) * SCALE).lo)
            for k in range(-RATE + 1, 9*RATE + 1)]
    require(cuts == sorted(cuts), 'score cut points')
    bins = {}
    for x, y in zip(p, q):
        require(x.hi >= 0 and y.hi >= 0, 'negative probability')
        lo = max(0, int((x * SCALE).lo.to_integral_value(rounding=ROUND_FLOOR)))
        hi = int((y * SCALE).hi.to_integral_value(rounding=ROUND_CEILING))
        score = bisect_right(cuts, (lo * SCALE) // max(hi, 1)) - RATE
        left, right = bins.get(score, (0, 0))
        bins[score] = left + lo, right + hi
    offset, last = min(bins), max(bins)
    print('Cells', len(p), 'occupied scores', len(bins), 'range', offset, last)
    coeff = [bins.get(i, (0, 0)) for i in range(offset, last + 1)]
    left, right = zip(*coeff)
    require(sum(left) <= SCALE <= sum(right), 'one-epoch mass bounds')
    return left, right, offset


def tail(coeff, offset, k, cutoff):
    """Integer numerator of a bound on Pr(sum of k scores >= cutoff)."""
    # Each coefficient of each power r <= k is below (2*SCALE)**r.
    # GMP integer multiplication thus gives convolution without carries.
    width = (92*k + 7) // 8
    require(min(coeff) >= 0 and sum(coeff) < 2*SCALE, 'mass for packing')
    require((2*SCALE)**k < 2**(8*width), 'insufficient packing width')
    packed = b''.join(x.to_bytes(width, 'little') for x in coeff)
    out = b'\x01'
    n = k
    while n:
        if n % 2:
            out = packed_multiply(out, packed)
        n //= 2
        if n:
            packed = packed_multiply(packed, packed)
    values = [int.from_bytes(out[i:i + width], 'little')
              for i in range(0, len(out), width)]
    require(sum(values) == sum(coeff)**k, 'convolution total')
    require(not any(values[1 + k*(len(coeff) - 1):]), 'degree')
    return sum(values[max(0, cutoff - k*offset):])


def check():
    print('Two largest observations per epoch, T=1000, sigma=1, fresh, zero-out.')
    print('Reject when the score sum reaches ceil(200 epsilon).')
    left, right, offset = score_masses()
    for k, eps, previous in ROWS:
        cutoff = int((D(eps) * RATE).to_integral_value(rounding=ROUND_CEILING))
        pk, qk = (tail(row, offset, k, cutoff) for row in (left, right))
        lower = (Interval(pk) - exp(eps) * qk) / SCALE**k
        print(f'K={k:2}, epsilon={eps}, cutoff={cutoff}, '
              f'interval enclosing forward lower bound {lower.display(18)}')
        require(lower.lo > D('1e-8'), 'lower bound too small')
        require(D(eps) >= D(previous), 'below the maximum-statistic endpoint')
    print('PASS. Each epsilon is a strict lower bound at delta=1e-8.')


if __name__ == '__main__':
    check()
