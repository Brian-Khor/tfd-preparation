# Preparing High-Fidelity Thermofield Double States: code

Numerical code for the paper *Preparing High-Fidelity Thermofield Double States*
([arXiv:2605.03017](https://arxiv.org/abs/2605.03017)).
The spin SYK code in [`spin_syk_tfd/`](spin_syk_tfd/) was written by Nadie LiTenn.

The notebooks study how well the ground state of two coupled copies of the mixed-field Ising
model (MFIM),

$$
H = H_L + H_R + c \sum_i \left[ (Z_{L,i} - Z_{R,i})^2 + (X_{L,i} - X_{R,i})^2 \right] + \frac{\mathcal{J}}{2N} (H_L - H_R)^2 ,
$$

approximates the thermofield double (TFD) state of a single chain, with and without the
penalty term $\mathcal{J}$, and how the state can be reached by an adiabatic protocol.
Each chain has $H_{L/R} = J \sum_i Z_i Z_{i+1} + h_x \sum_i X_i + h_z \sum_i Z_i$.

## Notebooks

| Notebook | Language | What it does |
| --- | --- | --- |
| `MPS_TFD.ipynb` | Julia | Builds the TFD state as an MPS by imaginary-time TEBD from Bell pairs, finds the ground state of the coupled Hamiltonian (with the penalty term) by DMRG, and computes the fidelity with the TFD at the best $\beta$. Records and plots $-\log F$ against $N$ for several regimes and penalty strengths. |
| `MPS_TFD_scaling.ipynb` | Julia | Scans the coupling $c$ and finds the effective inverse temperature $\beta_{\text{eff}}(c)$ that maximises the fidelity. |
| `MPS_TFD_adiabatic.ipynb` | Julia | Real-time adiabatic protocol (second-order TEBD) from the Bell-pair state to the ground state of the coupled Hamiltonian without the penalty term, compared with DMRG and with the TFD. |
| `2D_MFIM.ipynb` | Python | Exact diagonalization of coupled 2D MFIM lattices: fidelity of the ground state with the TFD against $\beta$ for several $c$, and the optimal $\beta(c)$. |

In the MPS notebooks the left and right chains are interleaved: odd sites belong to the
left chain and even sites to the right chain.

## Thermodynamics of almost-TFD states

`almost_tfd_thermodynamics/almost_tfd_thermo.py` (Python) computes, by exact diagonalization,
the ground state of the coupled Hamiltonian without the penalty term for a sweep of $c$, for the
chaotic MFIM $(J, h_x, h_z) = (1, 1, 0.5)$ and the integrable chain $h_z = 0$. For each $c$ it
records $\langle H_L \rangle$, $\mathrm{Var}(H_L)$, $\mathrm{Cov}(H_L, H_R)$, the entanglement
entropy, the best-fit $\beta_\star$, the fidelity with the TFD and the trace distance to the Gibbs
state, plus the spectrum of $H_0$. These are the data behind the paper's thermodynamics figure,
which compares the energy and entropy reconstructed from the almost-TFD state with the exact
Gibbs state ($N = 6, 8, 10$).

`almost_tfd_thermodynamics/plot_almost_tfd_thermo.py` turns these files into the figure: it
reconstructs $\beta(c)$ and $S(c)$ from $\mathrm{Var}(H_L)$ (or $\mathrm{Cov}(H_L, H_R)$) along the
$c$ sweep, using $d\beta = -dE/\mathrm{Var}$ and $dS = \beta\, dE$ anchored by the
high-temperature expansion, and compares with the exact Gibbs energy and entropy.

```bash
for m in chaotic tfim; do for N in 6 8 10; do
  python almost_tfd_thermodynamics/almost_tfd_thermo.py $N $m --outdir data
done; done
python almost_tfd_thermodynamics/plot_almost_tfd_thermo.py data --out almost_tfd_thermo
```

The first script writes `raw_<model>_N<N>.json` and needs NumPy and SciPy; $N = 10$
(a $2^{20}$-dimensional state) takes much longer than $N = 6$ or $8$. The plotting script
writes `almost_tfd_thermo.pdf` and `.png` and needs NumPy and Matplotlib.

## Spin SYK (Fig. 4)

Nadie LiTenn wrote this part of the code. `spin_syk_tfd/` has the exact-diagonalization code
(Julia) and data for the spin SYK results of Sec. III B: the best-fit $\beta_\star(c)$ and the fidelity with the
TFD for $N = 8$, $q = 2, 4, 6$, averaged over 10 disorder realizations, with the scripts that
draw Fig. 4 (with error bars) and the fidelity against $\beta_\star$. It has its own
`Project.toml`, so run its commands from inside that folder; see
[`spin_syk_tfd/README.md`](spin_syk_tfd/README.md).

## Requirements

Julia notebooks (run with Julia 1.11):

- [ITensors.jl](https://github.com/ITensor/ITensors.jl) 0.6
- [ITensorMPS.jl](https://github.com/ITensor/ITensorMPS.jl) 0.2
- [Plots.jl](https://github.com/JuliaPlots/Plots.jl)
- [IJulia](https://github.com/JuliaLang/IJulia.jl) to run them in Jupyter

```julia
using Pkg
Pkg.add(["ITensors", "ITensorMPS", "Plots", "IJulia"])
```

The Python notebook needs NumPy, SciPy and Matplotlib; the thermodynamics scripts need NumPy, SciPy and Matplotlib.

## Running

Run each notebook from top to bottom. The parameters (system size `N`, couplings `J`, `hx`,
`hz`, coupling `c_k_sqrt` $= \sqrt{c}$, penalty `BigJ` $= \mathcal{J}$, and bond dimension
`maxdim`) are set in the first code cell. Large `N` with large `maxdim` takes a long time.

## Citation

If you use this code, please cite:

```bibtex
@misc{khor2026preparing,
  title         = {Preparing High-Fidelity Thermofield Double States},
  author        = {Brian J. J. Khor and Nadie LiTenn and Martin Sasieta and Brian Swingle},
  year          = {2026},
  eprint        = {2605.03017},
  archivePrefix = {arXiv},
  primaryClass  = {quant-ph},
  url           = {https://arxiv.org/abs/2605.03017}
}
```

## License

MIT, see [LICENSE](LICENSE).
