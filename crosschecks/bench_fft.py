"""Independent floating-point evaluation of the Corollary 3.4 benchmark bound (Table 5, sigma=2).

Written from the manuscript's statement of Corollary 3.4 only; it does not import the certified code in checks/.
Bound (forward):  e^{b0} E(U - e^{eps-b0})_+  +  E(1 - e^{b0} V')_+ ,
  U = prod_{e<=K} M^{(e)}_{m,v_a},  V' = prod_e M^{(e)}_{m,v_b},  m = T-1 = 999,
  forward (v_a, v_b) = (2/sigma, 1/sigma); reverse swaps them.
Method (float64, NOT a certificate): each entry L_v is replaced by its mean-preserving rounding to
the grid h*Z (an upper bound for both convex payoffs; with h=1/64 the inflation is negligible), the
999-fold sum is formed by FFT, E(U-x)_+ is written as E~[(1 - x/U)_+] under the row-wise size-biased
law, log row means are binned to spacing g and the K-fold sums are formed by FFT.
The output estimates the exact value of the inequality, so it can be compared with the certified
(rounded) endpoints and with the published reference values.
"""
import sys, time
import numpy as np
from scipy.special import ndtr

def call(v, x):
    """E(L_v - x)_+, vectorised, x>0; returns 1 at x=0."""
    x = np.asarray(x, float)
    out = np.ones_like(x)
    pos = x > 0
    h = np.log(x[pos])/v - v/2
    out[pos] = ndtr(-h) - x[pos]*ndtr(-h - v)
    return out

def entry_pmf(v, h, n):
    """Mean-preserving rounding of L_v onto {0,h,...,(n-1)h}; mass beyond is reported."""
    x = np.arange(n + 1)*h
    C = call(v, x)                       # C(0)=1
    p = np.empty(n)
    p[0] = 1 - (C[0] - C[1])/h
    p[1:] = (C[:-2] - 2*C[1:-1] + C[2:])/h
    return np.clip(p, 0, None)

def conv(a, b, n):
    N = 1 << int(np.ceil(np.log2(len(a) + len(b))))
    r = np.fft.irfft(np.fft.rfft(a, N)*np.fft.rfft(b, N), N)[:n]
    return np.clip(r, 0, None)

def power(p, m, n):
    out = np.zeros(n); out[0] = 1.0
    base = p[:n].copy()
    while m:
        if m & 1:
            out = conv(out, base, n)
        m >>= 1
        if m:
            base = conv(base, base, n)
    return out

def row_laws(v, m, h, n_entry, n_sum):
    p = entry_pmf(v, h, n_entry)
    S = power(np.pad(p, (0, max(0, n_sum - len(p)))), m, n_sum)
    vals = np.arange(n_sum)*h/m           # values of the row mean
    return vals, S

def log_binned(vals, probs, g, lo, hi):
    """Bin log(vals) to the grid lo + g*k (nearest).  Returns (pmf, mass at 0, mass above hi)."""
    keep = (vals > 0) & (probs > 0)
    idx = np.rint((np.log(vals[keep]) - lo)/g).astype(np.int64)
    n = int((hi - lo)/g) + 1
    high = probs[keep][idx >= n].sum()
    low = probs[keep][idx < 0].sum()          # float noise far below the mean: charged at 1 in the second term
    ok = (idx < n) & (idx >= 0)
    out = np.bincount(idx[ok], weights=probs[keep][ok], minlength=n)
    zero = probs[(vals <= 0) & (probs > 0)].sum() + low
    return out, zero, high

def kfold(q, K):
    n = K*(len(q) - 1) + 1
    out = np.array([1.0])
    base = q
    k = K
    while k:
        if k & 1:
            out = conv(out, base, len(out) + len(base) - 1)
        k >>= 1
        if k:
            base = conv(base, base, 2*len(base) - 1)
    return out

class Bench:
    def __init__(self, sigma, K, m=999, h=1/64, g=2e-5, lo=-1.0, hi=1.6):
        self.K, self.g, self.lo = K, g, lo
        self.dist = {}
        for v in (2/sigma, 1/sigma):
            n_entry = int(np.ceil(8000/h)) if v <= 1 else int(np.ceil(60000/h))
            n_sum = n_entry + int(np.ceil(4*m/h))
            vals, S = row_laws(v, m, h, n_entry, n_sum)
            lost = max(0.0, 1 - S.sum())
            mean = (vals*S).sum()
            plain, zero, high_p = log_binned(vals, S, g, lo, hi)
            sized, _, high_s = log_binned(vals, S*vals, g, lo, hi)
            Pp, Ps = kfold(plain, K), kfold(sized, K)
            y = K*lo + g*np.arange(len(Pp))
            # suffix sums for E~(1-e^{a-Y})_+ and prefix sums for E(1-e^{b+Y})_+
            sufP = np.cumsum(Ps[::-1])[::-1]; sufE = np.cumsum((Ps*np.exp(-y))[::-1])[::-1]
            preP = np.cumsum(Pp); preE = np.cumsum(Pp*np.exp(y))
            # charge: first term charges every missing unit of size-biased mass at 1 (K rows, union)
            self.dist[v] = dict(y=y, sufP=sufP, sufE=sufE, preP=preP, preE=preE, mean=mean, lost=lost,
                                miss_first=K*high_s, miss_second=K*(zero + lost))
        self.va_f, self.vb_f = 2/sigma, 1/sigma
    def bound(self, eps, b0, reverse=False):
        va, vb = (self.vb_f, self.va_f) if reverse else (self.va_f, self.vb_f)
        A, B = self.dist[va], self.dist[vb]
        a0 = eps - b0
        i = np.searchsorted(A['y'], a0, side='right')
        first = (A['sufP'][i] - np.exp(a0)*A['sufE'][i]) if i < len(A['y']) else 0.0
        j = np.searchsorted(B['y'], -b0, side='left')   # y < -b0
        second = (B['preP'][j-1] - np.exp(b0)*B['preE'][j-1]) if j > 0 else 0.0
        return np.exp(b0)*(first + A['miss_first']) + second + B['miss_second']
    def best(self, eps, reverse=False):
        bs = np.linspace(0.001, eps - 0.001, 400)
        vals = np.array([self.bound(eps, b, reverse) for b in bs])
        k = int(np.argmin(vals))
        fine = np.linspace(bs[max(k-1, 0)], bs[min(k+1, len(bs)-1)], 200)
        vals2 = np.array([self.bound(eps, b, reverse) for b in fine])
        j = int(np.argmin(vals2))
        return vals2[j], fine[j]
    def threshold(self, delta=1e-8, lo=0.1, hi=3.0):
        for _ in range(30):
            mid = (lo + hi)/2
            ok = max(self.best(mid)[0], self.best(mid, True)[0]) <= delta
            hi, lo = (mid, lo) if ok else (hi, mid)
        return hi

if __name__ == '__main__':
    sigma = float(sys.argv[1]) if len(sys.argv) > 1 else 2.0
    Ks = [int(k) for k in sys.argv[2:]] or [1, 5, 10, 20]
    for K in Ks:
        t0 = time.time()
        B = Bench(sigma, K)
        for v, d in B.dist.items():
            print(f'  sigma={sigma} K={K} v={v}: row-mean mean={d["mean"]:.12f} lost mass={d["lost"]:.2e}')
        eps_star = B.threshold()
        print(f'sigma={sigma} K={K}: float estimate of the exact Corollary 3.4 endpoint = {eps_star:.4f}  ({time.time()-t0:.0f}s)', flush=True)
        for eps in {1: (0.387, 0.47), 5: (0.690, 0.71), 10: (0.967, 0.93), 20: (1.383, 1.29)}.get(K, ()):
            f, bf = B.best(eps); r, br = B.best(eps, True)
            print(f'   at eps={eps}: forward {f:.6e} (b0={bf:.4f})  reverse {r:.6e} (b0={br:.4f})', flush=True)
