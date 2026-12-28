# Spin SYK: TFD fidelity by exact diagonalization

Code and data for the spin SYK results (Sec. III B, Fig. 4) of
*Preparing High-Fidelity Thermofield Double States*, B. J. J. Khor, N. LiTenn,
M. Sasieta, B. Swingle, [arXiv:2605.03017](https://arxiv.org/abs/2605.03017).

## Model

Each copy is a spin SYK model of N qubits built from X and Y only:

    H = (1/𝒩) Σ_{i1<…<iq} Σ_{α1…αq ∈ {x,y}, #y even} J^{α1…αq}_{i1…iq} σ^{α1}_{i1} ⋯ σ^{αq}_{iq}

- The couplings J are independent standard normal numbers, and 𝒩 = sqrt(C(N,q)·2^(q−1)/N).
  Each term's coefficient therefore has mean 0 and **variance N / (C(N,q)·2^(q−1))**,
  and Tr(H²)/2^N = N on average.
- There are C(N,q)·2^(q−1) terms. Keeping an even number of σ^y factors makes H real,
  so the antiunitary map is complex conjugation, Θ = K.
- The two copies are identical in each disorder realization, H_L = H_R = H.

Coupled (parent) Hamiltonian on 2N qubits:

    H_tot = H_L + H_R + c Σ_i [(X_iL − X_iR)² + (Y_iL + Y_iR)²]

For each coupling c we find the ground state |GS⟩ and compare it with

    |TFD_β⟩ = Z^{−1/2} Σ_n e^{−βE_n/2} |n⟩_L |n⟩_R

(the eigenvectors of the real H are real). The fidelity is F = max_β |⟨TFD_β|GS⟩|²,
and β⋆ is the β that attains it. β is scanned on 500 points from 0 to 50 (step ≈ 0.1).

## Settings used in Fig. 4

| | |
|---|---|
| Qubits per copy | N = 8 (16 total) |
| Interaction order | q = 2, 4, 6 |
| Couplings c | 20 log-spaced values in [0.01, 10]; Fig. 4 shows the 12 values from 0.0207 to 1.129 |
| Disorder realizations | 10 per q (seeds 1–10) |
| Error bars | standard error over realizations, std/√10; where none is visible it is smaller than the symbol |

## Files

| Path | Contents |
|---|---|
| `src/SpinSYKTFD.jl` | Model, coupled Hamiltonian, ground state, TFD fidelity |
| `scripts/run_fig4.jl` | Computes β⋆ and F for every (q, seed, c) |
| `scripts/summarize_fig4.jl` | Averages over realizations; writes the summary table |
| `scripts/plot_fig4.py` | Draws Fig. 4 in the paper's style, with error bars |
| `scripts/plot_crossing.py` | F against c and against β⋆ (why the q curves in Fig. 4(b) cross) |
| `data/per_realization.csv` | The 600 single-realization results behind Fig. 4: `N, q, seed, c, beta_star, fidelity, E_gs` |
| `data/fig4_summary.csv` | Mean, standard error and standard deviation of F and β⋆ for each (q, c); `in_fig4 = 1` marks the plotted points |
| `figures/fig4.pdf`, `fig4.png` | Fig. 4 with error bars |
| `figures/F_vs_c_and_beta.pdf`, `.png` | Same fidelities against c and against β⋆; for the reply to Referee 2, point 2 |

## Running it

Computation uses Julia 1.12; `Project.toml` and `Manifest.toml` pin the package versions.
The figure uses Python 3 with numpy, scipy and matplotlib (and LaTeX, if installed, for the fonts).

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. scripts/run_fig4.jl                                     # all of Fig. 4, about 20 min on a laptop
julia --project=. scripts/summarize_fig4.jl results/per_realization.csv  # -> data/fig4_summary.csv
python3 scripts/plot_fig4.py                                              # -> figures/fig4.pdf
python3 scripts/plot_crossing.py                                          # -> figures/F_vs_c_and_beta.pdf
```

To redraw the figure from the shipped data, run only the last two commands, giving
`summarize_fig4.jl` no argument.
For a quick check, `scripts/run_fig4.jl --N 8 --q 4 --seeds 2 --out results_test` runs one
realization (about 40 s).

## Notes

- A seed fixes the realization: `Random.seed!(seed)` is called before the couplings are drawn,
  in a fixed order. Rerunning this code reproduces the stored fidelities and β⋆ exactly.
- β⋆ is resolved only to the grid step of 0.1. At large c, every realization lands on the same
  grid value (0.2 or 0.3), so the standard error there shows as 0.
- For q = 6 at the smallest couplings, β⋆ sometimes reaches the top of the grid (β = 50) and is
  then a lower bound. This affects 6 of the 120 single-realization values behind the plotted
  q = 6 points.
- The ground state of the 4^N-dimensional coupled Hamiltonian is found with Arpack (Lanczos);
  the single-copy spectrum by dense diagonalization.
- The markers are the computed points. As in the submitted figure, smooth curves join them:
  monotone cubic interpolation (PCHIP) in log c through all computed couplings.
