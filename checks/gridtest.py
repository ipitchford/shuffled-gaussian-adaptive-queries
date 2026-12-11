"""Deterministic arithmetic tests of the multiscale addition in full_grid.py.

Run beside full_grid.py. Coordinates are integers in units of the finest grid.
The fixtures test the code for promoting and adding discrete distributions.
They do not approximate the Gaussian law or verify the asymptotic proofs.

For complete cases every coefficient is dyadic with enough spare bits that
no probability rounding occurs in combine(). Inputs leave a full upper level
free. Truncated cases populate the highest level, forcing missing mass.
Their nonuniform integer weights can also trigger downward rounding.
"""
from collections import defaultdict
from full_grid import ONE, require
import full_grid as grid


def make_operand(width, nlevels, tag, cut):
    rows = [[0]*width for _ in range(nlevels)]
    # Use adjacent, equal and distant levels. Include endpoints to test ties
    # and both sides of changes in the grid spacing. No random sampling.
    active = nlevels if cut else nlevels - 1
    for n in range(64):
        level = (n + tag) % active
        low = width//4 if level else 0
        j = low + ((7*tag + 11*n + n*n + tag*n) % (width-low))
        if n == 0:
            level, j = active-1, width-1
        elif n == 1:
            level, j = 0, 0
        elif n % 5 == 0:
            j = low
        elif n % 7 == 0:
            j = width-1
        weight = ONE//64
        if cut:
            weight += (1 if n%2 else -1)*(1+tag+n//2)
        rows[level][j] += weight
    require(sum(map(sum, rows)) == ONE, 'input mass')
    return rows


def flatten(a):
    out = defaultdict(int)
    for level, row in enumerate(a):
        for i, z in enumerate(row):
            if z:
                require(z > 0, 'negative coefficient')
                out[i*4**level] += z
    return out


def moment(a):
    return sum(t*w for t,w in a.items())


def check(a,b,cut):
    # Independent direct convolution on the finest lattice. Both laws are
    # represented in units of ONE^(-2), so even very small differences count.
    x, y = flatten(a), flatten(b)
    exact = defaultdict(int)
    for i,z in x.items():
        for j,w in y.items():
            exact[i+j] += z*w
    kept = {i:z*ONE for i,z in flatten(grid.combine(a,b)).items()}
    missing = sum(exact.values()) - sum(kept.values())
    lost_mean = moment(exact) - moment(kept)
    if cut:
        require(missing > 0 and lost_mean > 0, 'expected upper truncation')
    else:
        require(missing == lost_mean == 0, 'mass or mean mismatch')
    # The positive and negative hinges are piecewise linear in the strike.
    # The largest gap must occur at a knot, including zero. For omitted
    # outcomes y>=0 the positive hinge costs at most y, the negative at most t.
    knots = {0} | set(exact) | set(kept)
    for t in knots:
        for sign,charge in ((1,lost_mean),(-1,t*missing)):
            def hinge(law):
                return sum(w*max(0,sign*(i-t)) for i,w in law.items())
            require(hinge(exact) <= hinge(kept)+charge, 'hinge bound')
    return len(knots)


def main():
    require(grid.radix == 4 and ONE == 2**88, 'grid conventions changed')
    saved = grid.A, grid.levels
    try:
        for cut in (False,True):
            count = knots = 0
            for width,levels in ((16,4),(32,6)):
                grid.A, grid.levels = width, levels
                for tag in range(20):
                    a = make_operand(width,levels,tag,cut)
                    b = make_operand(width,levels,tag*7+3,cut)
                    knots += check(a,b,cut)
                    count += 1
            print('truncated' if cut else 'complete', 'pairs', count,
                  'strikes', knots, 'hinge tests', 2*knots, 'PASS')
    finally:
        grid.A, grid.levels = saved


if __name__ == '__main__':
    main()
