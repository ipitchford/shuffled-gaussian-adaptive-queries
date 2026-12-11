#!/usr/bin/env python3
"""Exhaustive finite algebra checks for the two change-of-measure identities.

Python 3.10+, standard library only. Run with python3 exchange.py.
The binary conditional probability tables are test fixtures for algebra over
rational numbers. They do not represent a Gaussian experiment or measure the
accuracy of any asymptotic approximation. No random sampling is used.

Each permutation assigns record labels to slots. Record 0 is replaced by
record -1 under P, and is 0 under Q. The query at each slot can depend on
the entire released prefix, even across epoch boundaries. All probabilities
have denominator BASE. Path weights below omit their COMMON denominator
BASE**(slots) and the common uniform permutation probability.
"""
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, prod

BASE = 97


def table(bits, T, seed):
    """One numerator table per path. Columns are labels -1,0,...,T-1."""
    prefix = 1
    rows = []
    for j, bit in enumerate(bits):
        def numerator(label):
            z = label + 3
            one = 1 + (seed + (3 * j + 5) * z**2 + (7 * z + 1) * prefix
                       + 11 * j + seed * z * (1 + prefix % 5)) % (BASE - 1)
            return one if bit else BASE - one
        rows.append({lab: numerator(lab) for lab in range(-1, T)})
        prefix = 2 * prefix + bit
    return rows


def values(rows, pi):
    """Return P and Q path numerators, W_a and W_b, and the root position."""
    n = len(pi)
    t = pi.index(0)
    weight = prod(row[lab] for row, lab in zip(rows, pi) if lab != 0)
    def w(x):
        return sum(F(row[x], row[lab])
                   for row, lab in zip(rows, pi) if lab != 0) / (n - 1)
    return weight * rows[t][-1], weight * rows[t][0], w(-1), w(0), t


def one_epoch(T, seed):
    m = T - 1
    perms = list(permutations(range(T)))
    total_p = total_q = 0
    residual_nonzero = 0
    for bits in product(range(2), repeat=T):
        rows = table(bits, T, seed)
        p_sum = q_sum = p_wb = q_wa = q_score = 0
        direct = [F(0) for _ in range(T)]
        earlier = [F(0) for _ in range(T)]
        for pi in perms:
            p, q, wa, wb, r = values(rows, pi)
            p_sum += p
            q_sum += q
            p_wb += p * wb
            q_wa += q * wa
            q_score += q * (wa - wb)
            # First grouping uses the original target time r.
            direct[r] += (p - q) * (wb - 1)

            # Independent reconstruction in Q coordinates. For original
            # time t>0 (zero based), r runs over the t earlier positions.
            h = [F(row[0], row[lab]) - 1 for row, lab in zip(rows, pi)]
            assert h[r] == 0
            H = sum(h)
            if r == 0:
                d0 = F(rows[0][-1] - rows[0][0], rows[0][0])
                earlier[0] += F(q, m) * d0 * H
            for t in range(r + 1, T):
                d = F(rows[t][-1] - rows[t][0], rows[t][pi[t]])
                g = F(rows[r][pi[t]], rows[r][0])
                earlier[t] += F(q, m * t) * d * (g * (H - h[t]) + 1 - g)

        assert p_wb == q_wa, (T, bits, "swap")
        assert direct == earlier, (T, bits, "earlier-slot contributions")
        assert p_sum - q_sum == q_score - sum(earlier), (T, bits, "score")
        residual_nonzero += bool(sum(direct))
        total_p += p_sum
        total_q += q_sum
    assert total_p == total_q == BASE**T * factorial(T)
    assert residual_nonzero > 0, "degenerate fixture"
    print(f"T={T}, seed={seed}, paths={2**T}, path-permutation pairs="
          f"{2**T * factorial(T)}, nonzero remainders={residual_nonzero}. "
          "Mass, swap, earlier-slot contributions and score identity pass.")
    return 2**T * factorial(T)


def two_epochs(T, seed):
    """Fresh permutations versus one permutation used twice.

    Reuse allows one joint exchange of the same labels at both epochs.
    It need not allow the product of two independent within-epoch exchanges.
    """
    perms = list(permutations(range(T)))
    paths = 2**(2*T)
    failures = 0
    first = None
    fresh_p = fresh_q = reused_p = reused_q = 0
    for bits in product(range(2), repeat=2*T):
        rows = table(bits, T, seed)
        first_rows, second_rows = rows[:T], rows[T:]
        left = [values(first_rows, pi) for pi in perms]
        right = [values(second_rows, pi) for pi in perms]
        p_weight = q_weight = 0
        for (p1, q1, a1, b1, _), (p2, q2, a2, b2, _) in product(left, right):
            fresh_p += p1*p2
            fresh_q += q1*q2
            p_weight += p1*p2*b1*b2
            q_weight += q1*q2*a1*a2
        assert p_weight == q_weight, (T, bits, "fresh product swap")
        joint_p = joint_q = invalid_p = invalid_q = 0
        for pi, (p1, q1, a1, b1, _), (p2, q2, a2, b2, _) in zip(perms, left, right):
            reused_p += p1*p2
            reused_q += q1*q2
            invalid_p += p1*p2*b1*b2
            invalid_q += q1*q2*a1*a2
            def joint(x):
                return sum(F(first_rows[i][x] * second_rows[i][x],
                             first_rows[i][lab] * second_rows[i][lab])
                           for i, lab in enumerate(pi) if lab != 0) / (T - 1)
            joint_p += p1*p2*joint(0)
            joint_q += q1*q2*joint(-1)
        assert joint_p == joint_q, (T, bits, "reuse joint swap")
        if invalid_p != invalid_q:
            failures += 1
            if first is None:
                first = ("".join(map(str, bits)), (invalid_p - invalid_q)
                         / (BASE**(2*T) * factorial(T)))
    assert fresh_p == fresh_q == BASE**(2*T) * factorial(T)**2
    assert reused_p == reused_q == BASE**(2*T) * factorial(T)
    assert failures > 0
    print(f"Two epochs, T={T}, seed={seed}, paths={paths}. Fresh product "
          f"swap passes on {paths * factorial(T)**2} path-permutation pairs "
          f"after summing by path. Reused joint swap passes on "
          f"{paths * factorial(T)} pairs after summing by path.")
    print(f"Negative control. Applying the fresh product rule to a reused "
          f"permutation fails on {failures}/{paths} paths. First path "
          f"{first[0]}, exact normalised signed difference {first[1]}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable Python assertions.")
    print("Rational identity checks. Positions in the implementation start at zero.")
    count = sum(one_epoch(n, s) for s in (11, 29) for n in (2, 3, 4, 5))
    print(f"One-epoch path-permutation pairs checked: {count}.")
    two_epochs(3, 11)
    two_epochs(4, 29)
    print("All positive checks and negative controls passed.")
