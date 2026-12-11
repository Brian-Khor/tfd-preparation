# Preparing High-Fidelity Thermofield Double States: code

Numerical code for the paper *Preparing High-Fidelity Thermofield Double States*
([arXiv:2605.03017](https://arxiv.org/abs/2605.03017)).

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

The Python notebook needs NumPy, SciPy and Matplotlib.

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
