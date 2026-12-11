"""Matched one-pass checks against saved Feldman--Shenfeld outputs.

Run python3 -B calibrate.py. Only finite.py, refine.py, fsdata.json and MPFR
are needed beyond the standard library. No remote files are fetched.

Feldman and Shenfeld (2026), arXiv:2611.37850, Section 6.1 and Appendix E.1.
The displayed comparison uses their archived numerical results, not a replay
of their accountant. fsdata.json is a byte-preserving copy of
https://github.com/moshenfeld/shuffling_amplification_via_random_allocation/blob/156c6cf31d8173d7d1b43bce6e1054a1065a6ac8/results/gaussian_single_pass.json
Their one-pass upper values use floating point. They are not interval bounds.
"""
from pathlib import Path
from hashlib import sha1, sha256
from json import loads
from finite import Interval as I, exp, call, require, D
from refine import upper

# One fresh epoch, unit clipping, zero-out, delta=10^(-6). Rows cover the
# sigma=1 point discussed for Figure 2 and all the rows of Figure 1.
# Each direction specifies epsilon and (t,H,alpha,z/m,G) as in refine.py.
# The forward estimate sets the common epsilon. By monotonicity of the hinge,
# it suffices to check the reverse estimate at any smaller epsilon.
# A floating-point search proposed the parameters. No optimality is needed.
ROWS = [
    (1000, '1',
     ('4.4260', ('0.1956182', '18820.61', '13.06159', '17.10945', '8.17541')),
     ('0.9591', ('0.5136887', '188.6681', '10.66022', '0.06313041', '14.34396'))),
    (10000, '0.3',
     ('47.0120', ('0.7251293', '1.802248e+23', '24.43391', '1.496682e+19', '78.85767')),
     ('27.3149', ('0.9999476', '6.413456e+10', '39.02831', '1.496547e+07', '0.04902751'))),
    (10000, '0.4',
     ('27.4785', ('0.4190913', '7.426467e+14', '27.99555', '1.818229e+11', '93.3215')),
     ('11.7185', ('0.9868515', '9177775', '21.48591', '558.9947', '8.032842'))),
    (10000, '0.5',
     ('17.6893', ('0.2512884', '5.237773e+10', '25.04554', '1.284708e+07', '75.67701')),
     ('5.0028', ('0.8909388', '39269.04', '13.03277', '3.55859', '45.82622'))),
    (10000, '0.6',
     ('11.8878', ('0.1661373', '1.515161e+08', '15.39518', '57031.02', '58.28889')),
     ('2.0124', ('0.7142415', '3879.118', '9.465799', '0.2936662', '87.57688'))),
    (10000, '0.7',
     ('8.0772', ('0.1199798', '8098575', '12.45758', '1037.013', '45.78952')),
     ('0.9845', ('0.531554', '1639.801', '9.676008', '0.05692065', '110.8379'))),
    (10000, '0.8',
     ('5.3989', ('0.09270564', '586276.1', '14.9602', '54.20735', '37.17043')),
     ('0.6019', ('0.3887676', '769.311', '9.571445', '0.02949576', '113.7564'))),
    (10000, '0.9',
     ('3.4439', ('0.07522212', '81802.68', '12.5026', '7.397098', '31.14926')),
     ('0.4145', ('0.2893194', '480.7652', '9.940517', '0.02404315', '105.1913'))),
    (10000, '1',
     ('2.0348', ('0.06311046', '18509.64', '10.59197', '1.623382', '26.86181')),
     ('0.3073', ('0.221428', '355.166', '10.3214', '0.02150273', '93.27787'))),
    (10000, '1.1',
     ('1.1114', ('0.05403694', '6138.214', '9.13957', '0.5040341', '23.79518')),
     ('0.2399', ('0.174641', '297.6114', '10.60606', '0.01842606', '81.59491'))),
    (10000, '1.2',
     ('0.5946', ('0.04679269', '3979.744', '9.313712', '0.1867859', '21.60157')),
     ('0.1944', ('0.141622', '265.6643', '10.8529', '0.01545376', '71.39831'))),
    (10000, '1.3',
     ('0.3397', ('0.04082766', '2109.974', '8.859813', '0.08391743', '20.0058')),
     ('0.1621', ('0.1177088', '340.2346', '15.51652', '0.003593671', '62.8712'))),
]


def saved():
    data = Path(__file__).with_name('fsdata.json').read_bytes()
    require(sha256(data).hexdigest() ==
            '6f30d96a8fc0b1898ba6fb22823f1b0766dbfddf5ab275c07120c837e8832ac8', 'file digest')
    require(sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest() ==
            '0fd45435c232baaebc031dde95196c65a274b39e', 'Git blob digest')
    d = loads(data, parse_float=D)
    require(d['settings']['delta'] == D('1e-6'), 'delta mismatch')
    require(d['fig1']['n'] == 10000 and d['fig2']['n'] == 1000, 'batch count')
    chosen = {(d[f]['n'],r['sigma']): r['shuffle_upper']
              for f in ('fig1','fig2') for r in d[f]['rows']
              if f == 'fig1' or r['sigma'] == 1}
    require(len(d['fig1']['rows']) == 11 and len(chosen) == len(ROWS) == 12, 'row counts')
    return chosen


def gaussian_cap(sigma):
    """Unshuffled one-radius Gaussian guarantee rounded up to 0.0001."""
    lo, hi = 0, 1000000
    target = D('1e-6')
    while hi - lo > 1:
        k = (hi + lo)//2
        val = call(1/sigma, exp(I(k)/10000))
        if val.hi <= target:
            hi = k
        else:
            require(val.lo > target, 'unresolved bisection')
            lo = k
    require(call(1/sigma, exp(I(hi)/10000)).hi <= target, 'cap')
    return D(hi)/10000


def run():
    table = saved()
    print('One fresh pass, zero-out, delta=1e-6. FS is the saved floating-point value.')
    print('U is the exchange bound at the displayed parameters. G is the Gaussian cap.')
    print('T sigma FS U G min(U,G) reverse_epsilon forward_interval reverse_interval')
    for T, st, fwd, rev in ROWS:
        sigma = I(st)
        reference = table.pop((T,D(st)))
        bounds = []
        require(D(rev[0]) <= D(fwd[0]), 'monotonicity')
        for direction,(eps,params) in enumerate((fwd,rev)):
            t,H,alpha,ratio,G = map(I,params)
            b = upper(T,2/sigma,t,H,alpha,ratio*(T-1),G,direction,lam=exp(eps))
            require(b.hi <= D('1e-6'), 'exchange check failed')
            bounds.append(b.display(16))
        cap = gaussian_cap(sigma)
        print(T,st,reference,fwd[0],cap,min(cap,D(fwd[0])),rev[0],*bounds)
    require(not table, 'unmatched reference')
    # Cap for the sigma 2 point of Figure 2, compared in full_grid.txt (delta 1e-6, T 1000).
    print('Gaussian cap at sigma 2:', gaussian_cap(I('2')))


if __name__ == '__main__':
    run()

