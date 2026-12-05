# Numerical code for "Linear response from tilted Dirac cones under strain-induced pseudomagnetic fields"

All calculations refer to the valley xi = + and use natural units, hbar = k_B = 1. Energies are expressed in units of v_x/a0, with a0 = 0.142 nm. The spectrum consists of the PLLs of the manuscript, given by the full expression with the finite upper bound on n, together with the zero-energy level E = eta k of the untilted system, which has phi_B = 0 and carries the constant group velocity v_x eta.

## Files

| File | Purpose |
|---|---|
| `Codes.py` | Generates the transport figures: sigma, alpha and ell versus mu, sigma versus B, sigma and delta sigma versus eta_x, and the comparison with the Mott relation and the Wiedemann-Franz law. |
| `sigma_B_inset.py` | Plots sigma versus B for both signs of B in the restricted range of `Codes.py`, with an inset that magnifies the inner edge of the range, and writes `sigma_B_with_inset.png`. With `SHOW_INSET = False` it writes `sigma_B_both_signs.png` without the inset. It imports `Codes.py`. |
| `mott_tot.py` | Plots the Mott and Wiedemann-Franz comparisons side by side. It imports `Codes.py`. |
| `plot_pll.py` | Plots the PLL dispersions, `figPLL.pdf` and `figPLL2.pdf`. The zero-energy level is drawn in `figPLL2.pdf`. |
| `table.py` | Computes the table of delta_M and delta_WF. It is self-contained, needs only numpy and does not import `Codes.py`. |
| `arxiv_ss.tex`, `arxiv_ss_marked.tex` | The manuscript, and a copy in which the latest changes are shown in red. |

`Codes.py` and the scripts that import it need numpy, scipy and matplotlib.

## Usage

Figures (default output directory `figs`):

    python Codes.py [outdir] [fig_transport fig_sigma_B fig_sigma_eta fig_sigma_eta_delta fig_mott]
    python sigma_B_inset.py [outdir]
    python mott_tot.py [outdir]
    python plot_pll.py

Table (T in millikelvin, B = a0^2 e B/hbar):

    python table.py                                   # full table, N = 60000, about 20 minutes on two cores
    python table.py --N 6000                          # quick, noisier check
    python table.py --T 5 --B 2e-5                    # a single entry
    python table.py --eta 0.45 --K 0.3 --T 5 --B 2e-5 # other tilt or cutoff

Options: `--N` (sample points), `--eta`, `--K` (cutoff on |a0 k_x|), `--T`, `--B`, `--procs`.

## Parameters

The figures use v_x = 1.5e-3 in natural units (4.5e5 m/s), so that the unit of energy is hbar v_x/a0 = 2.08 eV. The remaining parameters are B~ = 2e-4 (6.5 T), eta_x = 0.7 and v_y/v_x = 0.8. The integration over k_x runs over 0 <= a0 k_x <= 1e-3 for sigma, alpha and ell versus mu, for sigma versus B and for the Mott and Wiedemann-Franz comparison, and over |a0 k_x| <= 0.023 for sigma and delta sigma versus eta_x. The plots of sigma versus B cover 2e-4 <= abs(B~) <= 4e-4 (`B_MIN`, `B_MAX` in `Codes.py`). The lower bound ensures that the extent of the cyclotron orbit along y at the largest mu~ = 0.05 fits into W = 100 nm, and the upper bound keeps B~ below a0/(2W) = 7e-4. The PLL states in the plotted range of mu~ are centred close to y = 0 and reach a few hundred a0, where |gamma~| < 0.15.

The table uses xi = +, eta_x = 0.3, v_y/v_x = 0.8, |a0 k_x| <= 0.3 and the window 1e-3 <= mu <= 3e-3. For graphene, v_x = 1e6 m/s gives hbar v_x/a0 = 4.64 eV. A temperature of 1 mK then corresponds to 1.86e-8 in units of v_x/a0, and hbar/(e a0^2) = 3.26e4 T converts a0^2 e B to tesla.

## Method

In `Codes.py`, the quantity sum_{n,si} int dk/(2 pi) v^2 delta(E - E_nk) is accumulated on a fine energy grid, with the zero-energy level included. The coefficients sigma, alpha and ell then follow from a convolution with the Fermi kernel. This procedure agrees with direct quadrature to about 1e-4.

In `table.py`, each PLL band and the zero-energy level are monotonic within the window, and sigma, alpha and ell are summed band by band. Each band contributes |v(k_F)|/(2 pi) times a Fermi-function integral between its energies at the two ends of the window.

The quantities delta_M and delta_WF are relative L2 norms, sqrt(sum (x - y)^2 / sum y^2), between the direct integral and the right-hand side of the Mott relation and of the Wiedemann-Franz law. They are evaluated at N points spread uniformly over the window. The Mott derivative is a central difference with step h = T/10.

The Mott deviation is concentrated near the steps of g(epsilon), whose width is about T. The derivative step must therefore be well below T, and N must be large enough for points to fall inside the thermal width around the steps. A small N gives a noisy delta_M, which scatters between about 0.107 and 0.137 at 1 to 10 mK for N = 6000.

## Results (N = 60000)

| a0^2 e B | delta_M at 1, 2, 5, 10 mK | delta_WF at 1, 2, 5, 10 mK (x 1e-5) |
|---|---|---|
| 1e-5 | 0.133, 0.133, 0.135, 0.136 | 1.2, 1.6, 2.6, 3.7 |
| 2e-5 | 0.133 for all | 1.6, 2.3, 3.7, 5.2 |
| 4e-5 | 0.133 for all | 2.4, 3.3, 5.3, 7.4 |

## Variation with tilt and cutoff (full window, N = 60000, T = 5 mK, a0^2 e B = 2e-5)

| Case | delta_M | delta_WF | mean sigma~ |
|---|---|---|---|
| eta_x = 0.2, K = 0.3 | 0.133 | 6.8e-5 | 10.9 |
| eta_x = 0.3, K = 0.3 | 0.133 | 3.7e-5 | 36.5 |
| eta_x = 0.45, K = 0.3 | 0.135 | 2.0e-5 | 124 |
| eta_x = 0.3, K = 0.1 | 0.133 | 2.0e-4 | 2.89 |

Reducing the cutoff from 0.3 to 0.1 lowers the window-averaged sigma~ by a factor of 12.7.

## Caveats

The sampling noise in delta_WF is about 2 to 5 per cent at the lowest temperatures, and at most two significant figures should be quoted. Temperatures of 1 K and above lie outside the regime in which g is probed on a single step, and they are not part of the table. For eta_x = 0, there are no Fermi points in the window. For eta_x = 0.1, some levels are not monotonic over the retained range of k_x. The deviations are therefore not evaluated in these two cases.
