"""Plot the thermodynamics of almost-TFD states from almost_tfd_thermo.py output.

Reads DATA_DIR/raw_<model>_N<N>.json for model in {chaotic, tfim} and N in {6, 8, 10}
and draws a 3 x 2 figure (columns: chaotic MFIM, integrable h_z = 0):
  (a, b) E/N against beta: exact Gibbs curve and the almost-TFD reconstruction,
  (c, d) S/N against beta: the same, plus the entanglement entropy S(rho_L),
  (e, f) |S_est - S_th|/N at fixed energy, for every N.

Reconstruction, from one copy's energy statistics along the c sweep (largest c first).
For an exact TFD, Var_beta(H) = -dE/dbeta, so
    d beta = -dE / Var,          dS = beta dE.
Anchor at the largest c with the high-temperature expansion (Tr H_0 = 0):
    beta_0 = -E_0 / Var_0,       S_0 = N ln 2 - beta_0^2 Var_0 / 2,
then integrate with the trapezoid rule. "from Cov" uses Cov(H_L, H_R) in place of
Var(H_L); the two agree for an exact TFD.

In (e, f), S_th(E) is the Gibbs entropy at the measured energy E, and the x-axis
is the Gibbs inverse temperature at that energy. Panels (a)-(d) show the largest N.

Usage:
    python plot_almost_tfd_thermo.py DATA_DIR [--out almost_tfd_thermo]

Writes OUT.pdf and OUT.png. Requires NumPy and Matplotlib.
"""
import argparse
import json
import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

MODELS = [('chaotic', r'chaotic MFI, $(1, 1, 0.5)$'), ('tfim', r'integrable, $h_z = 0$')]
NS = (6, 8, 10)
STYLES = {6: ':', 8: '--', 10: '-'}
C_VAR, C_COV, C_ENT = '#2b7bde', '#f2702e', '#18a88c'


def gibbs(spectrum, betas):
    """Exact Gibbs energy and entropy of H_0 at each beta."""
    ev = np.asarray(spectrum)
    E, S = [], []
    for b in betas:
        w = np.exp(-b * (ev - ev[0]))
        Z = w.sum()
        p = w / Z
        e = np.dot(p, ev)
        E.append(e)
        S.append(b * (e - ev[0]) + np.log(Z))   # S = beta (E - E_0) + ln(Z e^{beta E_0})
    return np.array(E), np.array(S)


def reconstruct(E, X, N):
    """beta(c) and S(c) from E(c) and X(c) = Var or Cov, ordered from largest c."""
    beta = np.empty_like(E)
    S = np.empty_like(E)
    beta[0] = -E[0] / X[0]
    S[0] = N * np.log(2) - beta[0] ** 2 * X[0] / 2
    for k in range(1, len(E)):
        dE = E[k] - E[k - 1]
        beta[k] = beta[k - 1] - dE * 0.5 * (1 / X[k] + 1 / X[k - 1])
        S[k] = S[k - 1] + 0.5 * (beta[k] + beta[k - 1]) * dE
    return beta, S


def load(data_dir, model, N):
    with open(os.path.join(data_dir, f'raw_{model}_N{N}.json')) as f:
        r = json.load(f)
    order = np.argsort(r['c'])[::-1]          # largest c (highest T) first
    d = {k: np.asarray(r[k])[order] for k in ('c', 'E', 'Var', 'Cov', 'S_ent', 'beta_star')}
    d['spectrum'] = r['spectrum']
    d['N'] = N
    return d


def analyse(d):
    N = d['N']
    bgrid = np.linspace(0, 12, 6001)
    Eg, Sg = gibbs(d['spectrum'], bgrid)
    # Gibbs E(beta) decreases monotonically: invert to beta_th(E) and S_th(E)
    beta_th = np.interp(d['E'], Eg[::-1], bgrid[::-1])
    S_th = np.interp(d['E'], Eg[::-1], Sg[::-1])
    out = dict(bgrid=bgrid, Eg=Eg, Sg=Sg, beta_th=beta_th, S_th=S_th)
    for key in ('Var', 'Cov'):
        b, S = reconstruct(d['E'], d[key], N)
        out['beta_' + key], out['S_' + key] = b, S
        out['err_' + key] = np.abs(S - S_th) / N
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('data_dir', help='folder with raw_<model>_N<N>.json')
    ap.add_argument('--out', default='almost_tfd_thermo', help='output path without extension')
    args = ap.parse_args()

    fig, axes = plt.subplots(3, 2, figsize=(7, 9.6), sharex=True,
                             gridspec_kw=dict(height_ratios=[1, 1.15, 1]))
    for j, (model, title) in enumerate(MODELS):
        runs = {N: load(args.data_dir, model, N) for N in NS
                if os.path.exists(os.path.join(args.data_dir, f'raw_{model}_N{N}.json'))}
        Nmax = max(runs)
        d, a = runs[Nmax], analyse(runs[Nmax])
        N = Nmax
        keep = a['bgrid'] <= 6

        ax = axes[0, j]
        ax.plot(a['bgrid'][keep], a['Eg'][keep] / N, 'k-', lw=2, label='exact Gibbs')
        ax.plot(a['beta_Var'], d['E'] / N, 'o', mfc='none', mec=C_VAR, ms=6, mew=1.5, label='from Var')
        ax.plot(a['beta_Cov'], d['E'] / N, 's', mfc='none', mec=C_COV, ms=6, mew=1.5, label='from Cov')
        ax.set_title(title)

        ax = axes[1, j]
        ax.plot(a['bgrid'][keep], a['Sg'][keep] / N, 'k-', lw=2)
        ax.plot(a['beta_Var'], a['S_Var'] / N, 'o', mfc='none', mec=C_VAR, ms=6, mew=1.5)
        ax.plot(a['beta_Cov'], a['S_Cov'] / N, 's', mfc='none', mec=C_COV, ms=6, mew=1.5)
        ax.plot(a['beta_th'], d['S_ent'] / N, '^', mfc='none', mec=C_ENT, ms=6, mew=1.5,
                label=r'$S(\rho_L)$')

        ax = axes[2, j]
        for n, dn in runs.items():
            an = analyse(dn)
            for key, col in (('Var', C_VAR), ('Cov', C_COV)):
                ax.plot(an['beta_th'], an['err_' + key], STYLES[n], color=col, lw=2)
        ax.set_yscale('log')
        ax.set_ylim(1e-4, 2e-1)

    labels = iter('abcdef')
    for i in range(3):
        for j in range(2):
            ax = axes[i, j]
            y, va = (0.93, 'top') if i == 2 else (0.05, 'bottom')
            ax.text(0.04, y, f'({next(labels)})', transform=ax.transAxes, va=va)
            ax.grid(alpha=0.3)
            ax.set_xlim(0, 6)
    axes[0, 0].set_ylabel(r'$E/N$')
    axes[1, 0].set_ylabel(r'$S/N$')
    axes[2, 0].set_ylabel(r'$|S_{\rm est} - S_{\rm th}|/N$ at fixed $E$')
    for j in range(2):
        axes[2, j].set_xlabel(r'$\beta$')
    axes[0, 0].legend(frameon=False, loc='upper right')
    axes[1, 0].legend(frameon=False, loc='upper right')
    from matplotlib.lines import Line2D
    axes[2, 0].legend([Line2D([], [], color=C_VAR, lw=2), Line2D([], [], color=C_COV, lw=2)],
                      ['from Var', 'from Cov'], frameon=False, loc='lower right')
    axes[2, 1].legend([Line2D([], [], color='gray', ls=STYLES[n], lw=2) for n in NS],
                      [f'$N = {n}$' for n in NS], frameon=False, loc='lower right')
    fig.tight_layout()
    for ext in ('pdf', 'png'):
        fig.savefig(f'{args.out}.{ext}', dpi=200, bbox_inches='tight')
    print(f'wrote {args.out}.pdf and {args.out}.png')


if __name__ == '__main__':
    main()
