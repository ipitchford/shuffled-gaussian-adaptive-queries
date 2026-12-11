"""Draw the two figures of the preprint from the logged check outputs.

Run from this directory: python3 make_figures.py   (needs matplotlib)
Reads checks/bracket.txt and checks/inversions.txt; writes fig-brackets.pdf and
fig-regimes.pdf. The figures display logged numbers only; they certify nothing.
"""
import csv, io, math, pathlib
import matplotlib
matplotlib.use('pdf')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FormatStrFormatter, NullLocator

base = pathlib.Path(__file__).resolve().parent
matplotlib.rcParams.update({
    'pdf.fonttype': 42, 'font.family': 'DejaVu Sans', 'font.size': 9,
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.edgecolor': '#193345', 'axes.labelcolor': '#193345',
    'xtick.color': '#193345', 'ytick.color': '#193345',
    'svg.hashsalt': 'fixed', 'pdf.compression': 9})
INK, DEEP, RUST, GREY = '#193345', '#00685F', '#9B4232', '#8A9AA5'


def rows(name, skip):
    text = (base / 'checks' / name).read_text().splitlines()[skip:]
    return list(csv.DictReader(io.StringIO('\n'.join(text))))


def brackets():
    data = rows('bracket.txt', 1)
    fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.7), sharey=False)
    for ax, sig in zip(axes, ('1', '2')):
        sel = [r for r in data if r['sigma'] == sig]
        T = [int(r['T']) for r in sel]
        lo = [float(r['lower_over_lead_lo']) for r in sel]
        hi = [float(r['upper_over_lead_hi']) for r in sel]
        ax.fill_between(T, lo, hi, color=DEEP, alpha=0.12, linewidth=0)
        ax.plot(T, hi, 'v-', color=RUST, ms=4, lw=1.2, label='certified upper')
        ax.plot(T, lo, '^-', color=DEEP, ms=4, lw=1.2, label='certified lower')
        ax.axhline(1, color=GREY, lw=0.8, ls='--')
        ax.set_xscale('log')
        ax.set_yscale('log')
        ticks = [0.6, 0.8, 1, 1.5, 2, 3] if sig == '1' else [0.3, 0.5, 1, 2, 5, 10, 20, 40]
        ax.yaxis.set_major_locator(FixedLocator(ticks))
        ax.yaxis.set_major_formatter(FormatStrFormatter('%g'))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.set_xlabel('batches per pass, $T$')
        ax.set_title(f'noise multiplier $\\sigma={sig}$', color=INK, fontsize=9)
        ratio = [r['upper_over_lower_hi'] for r in sel]
        for t, h, q in zip(T, hi, ratio):
            if t in (1000, 10**6):
                ax.annotate(f'upper/lower {math.ceil(float(q) * 100) / 100:.2f}', (t, h), textcoords='offset points',
                            xytext=(4, 6), fontsize=7.5, color=INK)
    axes[0].set_ylabel('$\\Delta_+$ bound $/\\ H_s(Tc)$')
    axes[0].legend(frameon=False, fontsize=7.5, loc='upper right')
    fig.tight_layout()
    fig.savefig(base / 'fig-brackets.pdf', metadata={'CreationDate': None, 'Creator': None})


def regimes():
    q = [i / 400 for i in range(1, 800)]
    r = [1 - x if x <= 2 / 3 else (1 - x / 2) ** 2 / (2 * x) for x in q]
    fig, ax = plt.subplots(figsize=(5.0, 3.0))
    ax.fill_between(q, 0, r, color=DEEP, alpha=0.10, linewidth=0)
    ax.plot(q, r, color=DEEP, lw=1.4)
    ax.axvline(2 / 3, color=GREY, lw=0.8, ls='--')
    ax.text(2 / 3 + 0.03, 0.60, 'breakpoint $q=2/3$', fontsize=7.5, color=INK)
    ax.annotate('$\\sigma=1$, $K=20$: just above', (0.5791, 0.4337), textcoords='offset points',
                xytext=(22, 2), fontsize=7, color=RUST,
                arrowprops=dict(arrowstyle='-', color=RUST, lw=0.6))
    ax.text(0.92, 0.14, 'pass exponent below $r(q)$', fontsize=7.5, color=DEEP)
    data = rows('inversions.txt', 0)
    for sig, colour, marker in (('1', RUST, 'o'), ('2', INK, 's')):
        sel = [d for d in data if d['sigma'] == sig]
        xs = [float(d['q']) for d in sel]
        ys = [float(d['logK_over_logT']) for d in sel]
        ax.plot(xs, ys, marker, color=colour, ms=4, ls='none',
                label=f'benchmarks, $\\sigma={sig}$ ($K=1,\\ldots,20$)')
    ax.set_xlim(0, 2)
    ax.set_ylim(0, 1)
    ax.set_xlabel('$q=s^2/\\log T$')
    ax.set_ylabel('$\\log K/\\log T$')
    ax.legend(frameon=False, fontsize=7.5, loc='upper right')
    fig.tight_layout()
    fig.savefig(base / 'fig-regimes.pdf', metadata={'CreationDate': None, 'Creator': None})


if __name__ == '__main__':
    brackets()
    regimes()
