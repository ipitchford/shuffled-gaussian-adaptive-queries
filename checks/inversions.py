"""Finite diagnostic only. Invert the two leading terms for zero-out adjacency.

Use ordinary binary64 arithmetic. No number calculated here certifies privacy.
Call from the release directory with python3 checks/inversions.py, optionally
giving the benchmark CSV path. The input brackets come from separate checks.
'Inside' means consistent with a bracket, not a measure of prediction accuracy.
The last column, (upper - lower)/upper, bounds the fraction by which the
reference example can understate the least sufficient epsilon in each setting.
It is computed in decimal arithmetic from the two endpoints and rounded up to
three decimals, so each printed value is itself an upper bound.
"""
from pathlib import Path
from math import erfc, exp, expm1, isclose, log, pi, sqrt
from decimal import Context, Decimal, ROUND_CEILING
import csv
import sys

UP = Context(prec=28, rounding=ROUND_CEILING)


def normal_tail(z):
    return 0.5 * erfc(z / sqrt(2.0))


def lognormal_hinge(s, y):
    if y == 0.0:
        return 1.0
    h = log(y) / s - s / 2.0
    return normal_tail(h) - y * normal_tail(h + s)


def normal_hinge(x):
    return exp(-0.5 * x * x) / sqrt(2.0 * pi) - x * normal_tail(x)


def invert(f, delta):
    # Both leading terms decrease continuously in epsilon. The 12 selected
    # settings have strictly positive roots in (0, 12).
    lo, hi = 0.0, 12.0
    if not f(lo) > delta > f(hi):
        raise ArithmeticError("No bracket for this setting")
    for _ in range(60):
        mid = (lo + hi) / 2.0
        if f(mid) > delta:
            lo = mid
        else:
            hi = mid
    ans = (lo + hi) / 2.0
    if not isclose(f(ans), delta, rel_tol=1e-10, abs_tol=0):
        raise ArithmeticError("Substitution into the leading term failed")
    return ans


def evaluate(T, K, sigma, delta):
    s = 2.0 / sigma
    V = exp(s*s) + exp(s*s/4.0) - 2.0 * exp(s*s/2.0)
    scale = sqrt(K*V/T)
    rare = invert(lambda e: K*lognormal_hinge(s, T*expm1(e)), delta)
    moderate = invert(lambda e: scale*normal_hinge(expm1(e)/scale), delta)
    return rare, moderate


def regime(T, K, sigma, delta, upper):
    """Where the setting sits relative to the hypotheses of Theorems 1.1 and 1.3."""
    s = 2.0 / sigma
    ell = log(T)
    q = s * s / ell
    r = 1.0 - q if q <= 2.0 / 3.0 else (1.0 - q / 2.0) ** 2 / (2.0 * q)
    lead_ratio = K * lognormal_hinge(s, T * expm1(upper)) / delta
    V = exp(s*s) + exp(s*s/4.0) - 2.0 * exp(s*s/2.0)
    return q, log(K) / ell, r, lead_ratio, V


def position(e, lower, upper):
    if e <= lower:
        return "below"
    if e > upper:
        return "above"
    return "inside"


def report(path):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["T", "K", "sigma", "delta", "lower_open", "upper_closed",
                  "rare_epsilon", "rare_position", "moderate_epsilon",
                  "moderate_position", "q", "logK_over_logT", "r_of_q",
                  "lead_over_delta_at_upper", "moderate_x_over_sqrt_logT",
                  "max_relative_understatement"])
    seen = set()
    with path.open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            T, K, sigma = (int(row[k]) for k in ("T", "K", "sigma"))
            delta = float(row["delta"])
            if (T, delta) != (1000, 1e-8) or (K, sigma) in seen:
                raise ValueError("Unexpected or repeated benchmark")
            seen.add((K, sigma))
            lo, hi = row["new_lower"], row["combined_upper"]
            rare, moderate = evaluate(T, K, sigma, delta)
            q, kappa, r, lead, V = regime(T, K, sigma, delta, float(hi))
            x = expm1(moderate) * sqrt(T / (K * V)) / sqrt(log(T))
            out.writerow([T, K, sigma, row["delta"], lo, hi,
                          f"{rare:.8f}", position(rare, float(lo), float(hi)),
                          f"{moderate:.8f}", position(moderate, float(lo), float(hi)),
                          f"{q:.4f}", f"{kappa:.4f}", f"{r:.4f}", f"{lead:.4g}", f"{x:.4f}",
                          str(UP.divide(Decimal(hi) - Decimal(lo), Decimal(hi))
                              .quantize(Decimal('0.001'), rounding=ROUND_CEILING))])
    if seen != {(k,s) for k in (1,2,3,5,10,20) for s in (1,2)}:
        raise ValueError("Missing or unexpected benchmark")


if __name__ == "__main__":
    report(Path(sys.argv[1]) if len(sys.argv) > 1 else
           Path(__file__).resolve().parents[1] / "benchmarks.csv")
