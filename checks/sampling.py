"""One epoch at epsilon=1, sigma=1. See Section 8 of the manuscript."""
from math import comb
from finite import Interval, E, exp, lower, require

for T, k in [(1000,13),(10000,18)]:
    p = Interval(1)/T
    forward = sum(comb(k,j) * p**j * (1-p)**(k-j) * exp(j*(j-1)//2)
                  for j in range(k+1))
    reverse = 1 + (k*(k-1)//2)*p**2*(E-1)/(1-p)**(k+1)
    factor = exp(1-k)*(k-1)**(k-1)/k**k
    f, r = (factor * h**T for h in (forward,reverse))
    shuffled, _ = lower(T,Interval(2),E)
    print(f"T={T}, moment order={k}")
    print("  Poisson forward upper",f.display(16))
    print("  Poisson reverse upper",r.display(16))
    print("  Shuffled zero-out lower",shuffled.display(16))
    ratio = shuffled / Interval(max(f.hi,r.hi))
    print("  Ratio to larger Poisson upper, at least",ratio.display(1))
    require(ratio.lo>(4600 if T==1000 else 16800) and max(f.hi,r.hi)<Interval('.000001').lo<shuffled.lo,
            "Comparison not established")
