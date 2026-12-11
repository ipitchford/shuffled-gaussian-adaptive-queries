"""Recheck the three long-pass sigma=1 improvements at twice the entry resolution.

Use the same split parameters, log grid, support cut and precision.
"""
import full_grid as g


def main():
    initial = g.A
    try:
        g.A *= 2
        scores = g.row(2,den=4) + g.row(1)
        print('T,K,sigma,delta,epsilon,b_forward,b_reverse,upper_forward,upper_reverse')
        for k,eps,bs,br in g.cases[1]:
            if k in (5,10,20):
                sums = [g.convolve(p,k) for p in scores]
                g.check(*sums,k,eps,bs,br,'1e-8',1)
    finally:
        g.A = initial


if __name__=='__main__':
    main()
