# -*- coding: utf-8 -*-
"""
sigma_B_inset.py -- sigma_xx vs B for both signs of B, in the restricted range B_MIN <= |B~| <= B_MAX of Codes.py,
with an inset that magnifies the inner edge of the range, B_MIN <= B~ <= INS_MAX (placed in the empty region |B~| < B_MIN).
Uses the model and plotting helpers of Codes.py (keep both files in the same folder).
The range is restricted to the regime in which the cyclotron diameter at the largest mu~ fits into W = 100 nm and
B~ << a0/(2W) (see Codes.py).  Below B_MIN, sigma_xx grows as 1/|B~| because the number of levels is not limited by W.
Usage:  python sigma_B_inset.py [outdir]      (writes sigma_B_with_inset.png, or sigma_B_both_signs.png if SHOW_INSET = False)
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import Codes as C

SHOW_INSET = True
INS_MAX = 2.6e-4         # upper end of the magnified range of B~ in the inset


def fig_sigma_B_inset(out):
    mus4 = [0.02, 0.03, 0.04, 0.05]
    Bp = np.linspace(C.B_MIN, C.B_MAX, 500)
    Bn = -Bp[::-1]                                   # negative-B branch (sigma is even in B)
    name = 'sigma_B_with_inset' if SHOW_INSET else 'sigma_B_both_signs'

    fig, axs = plt.subplots(1, 2, figsize=(14, 6), facecolor='white')
    for ax, beta in zip(axs, (200, 1000)):
        # sigma_xx(|B|) from Codes.py; the spectrum depends on B only through |zeta|,
        # so the value at -B equals the value at +B (checked: identical to machine precision)
        Sp = np.array([C.curves(C.ETA, B, C.WIN_A, beta, mus4, 0.07)[0][0] for B in Bp])
        Sn = Sp[::-1]

        panels = [(ax, 2)]
        if SHOW_INSET:
            ins = ax.inset_axes([0.30, 0.42, 0.40, 0.50])      # [x0, y0, width, height] in axes units, inside the gap
            panels.append((ins, 1.6))
        for a, lw in panels:
            for m in range(4):
                kw = dict(label=r'$\tilde{\mu}=%g$' % mus4[m]) if a is ax else {}
                if a is ax: a.plot(Bn, Sn[:, m], color=C.COLS[m], linewidth=lw, **kw)
                a.plot(Bp, Sp[:, m], color=C.COLS[m], linewidth=lw, **({} if a is ax else kw))

        C.style(ax, r'$\tilde{\mathcal{B}}$', r'$\tilde{\sigma}_{xx}$')
        ax.set_xlim(-C.B_MAX, C.B_MAX); ax.set_ylim(-0.02*Sp.max(), 1.04*Sp.max())
        ax.set_title(r'$\tilde{\beta}=%s,\ \eta_x=%g$' % (C.sci(beta), C.ETA), fontsize=20)
        ax.ticklabel_format(axis='x', style='sci', scilimits=(0, 0))
        ax.xaxis.get_offset_text().set_fontsize(18)

        if SHOW_INSET:
            sel = Bp <= INS_MAX
            ins.set_xlim(C.B_MIN, INS_MAX)
            lo, hi = Sp[sel].min(), Sp[sel].max(); pad = 0.06*(hi - lo)
            ins.set_ylim(max(lo - pad, 0), hi + pad)
            ins.tick_params(direction='in', labelsize=11, top=True, right=True)
            ins.ticklabel_format(axis='x', style='sci', scilimits=(0, 0))
            ins.xaxis.get_offset_text().set_fontsize(12)
            ins.grid(True, linestyle='--', linewidth=0.7, color='#444444', alpha=0.7)
            ins.set_facecolor('white')
            for s in ins.spines.values(): s.set_linewidth(1.2)

    plt.tight_layout(); plt.subplots_adjust(bottom=0.24)
    C.legend_below_fig(fig, axs[0], 4)
    plt.savefig(f'{out}/{name}.png', dpi=170, bbox_inches='tight'); plt.close()


if __name__ == '__main__':
    out = sys.argv[1] if len(sys.argv) > 1 else 'figs'
    os.makedirs(out, exist_ok=True)
    fig_sigma_B_inset(out)
