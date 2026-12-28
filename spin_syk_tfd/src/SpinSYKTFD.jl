"""
    SpinSYKTFD

Exact-diagonalization code for the spin SYK results (Sec. III B, Fig. 4) of
"Preparing High-Fidelity Thermofield Double States" (arXiv:2605.03017).

Model (per copy, N qubits):
    H = (1/𝒩) Σ_{i1<…<iq} Σ_{α ∈ {x,y}^q, #y even} J^{α}_{i} σ^{α1}_{i1} ⋯ σ^{αq}_{iq}
with J i.i.d. standard normal and 𝒩 = sqrt(C(N,q)·2^(q-1)/N), so that each
coupling has variance N / (C(N,q)·2^(q-1)) and Tr(H²)/2^N = N on average.
The even number of σ^y factors makes H real, so Θ = K (complex conjugation).

Coupled (parent) Hamiltonian on the doubled space:
    H_tot = H_L + H_R + c Σ_i [(X_iL - X_iR)² + (Y_iL + Y_iR)²]
          = H_L + H_R + 4cN - 2c Σ_i (X_iL X_iR - Y_iL Y_iR)

Fidelity: F = max_β |⟨TFD_β|GS⟩|², β⋆ = argmax, with
    |TFD_β⟩ = Z^{-1/2} Σ_n e^{-βE_n/2} |n⟩_L |n⟩_R   (eigenvectors real since H is real).
"""
module SpinSYKTFD

using LinearAlgebra, SparseArrays, Random
using Combinatorics: combinations
using Arpack: eigs

export build_spinxy_syk, coupling_unit, coupled_hamiltonian, ground_state,
       best_tfd_fidelity, BETA_GRID

const σI = sparse(Float64[1 0; 0 1])
const σx = sparse(Float64[0 1; 1 0])
const σy = sparse(ComplexF64[0 -im; im 0])
const PAULI = Dict(:x => σx, :y => σy, :I => σI)

"""β grid used for the paper: 500 points from 0 to 50 (step ≈ 0.1)."""
const BETA_GRID = collect(range(0.0, 50.0, length=500))

"Single-qubit Pauli `alpha` on `site` of an N-qubit register."
function single_site_op(alpha::Symbol, site::Int, N::Int)
    op = site == 1 ? PAULI[alpha] : σI
    for j in 2:N
        op = kron(op, j == site ? PAULI[alpha] : σI)
    end
    return op
end

"Pauli string with `labels` on `sites` (ascending), identity elsewhere."
function pauli_string(labels::Vector{Symbol}, sites::Vector{Int}, N::Int)
    ops = fill(:I, N)
    for (l, s) in zip(labels, sites)
        ops[s] = l
    end
    out = PAULI[ops[1]]
    for j in 2:N
        out = kron(out, PAULI[ops[j]])
    end
    return out
end

"All {x,y}^q label strings with an even number of y's (2^(q-1) of them)."
function even_y_configs(q::Int)
    configs = Vector{Vector{Symbol}}()
    for n_y in 0:2:q, y_pos in combinations(1:q, n_y)
        config = fill(:x, q)
        config[y_pos] .= :y
        push!(configs, config)
    end
    return configs
end

"""
    build_spinxy_syk(N, q; seed) -> (H, couplings)

One disorder realization. `Random.seed!(seed)` is called first and couplings
are drawn in a fixed order (site tuples, then label strings), so a seed always
gives the same Hamiltonian. Returns a real symmetric sparse matrix.
"""
function build_spinxy_syk(N::Int, q::Int; seed::Integer)
    Random.seed!(seed)
    norm_factor = sqrt(binomial(N, q) * 2^(q - 1) / N)
    configs = even_y_configs(q)
    H = spzeros(ComplexF64, 2^N, 2^N)
    couplings = Dict{Tuple{Vector{Int},Vector{Symbol}},Float64}()
    for site_tuple in combinations(1:N, q)
        sites = collect(site_tuple)
        for config in configs
            J = randn()
            couplings[(sites, copy(config))] = J
            H += (J / norm_factor) * pauli_string(config, sites, N)
        end
    end
    norm(imag(H), Inf) < 1e-12 || @warn "H has a non-negligible imaginary part"
    Hr = real(H)
    return (Hr + Hr') / 2, couplings
end

"""
    coupling_unit(N)

The inter-copy coupling at c = 1:
    Σ_i [(X_iL - X_iR)² + (Y_iL + Y_iR)²] = 4N·I - 2 Σ_i (X_iL X_iR - Y_iL Y_iR).
Ordering is |L⟩ ⊗ |R⟩.
"""
function coupling_unit(N::Int)
    D = 4^N
    V = 4.0 * N * sparse(1.0I, D, D)
    for i in 1:N
        X = single_site_op(:x, i, N)
        Y = single_site_op(:y, i, N)
        V += -2.0 * kron(X, X) + 2.0 * real(kron(Y, Y))
    end
    return V
end

"H_L + H_R + c·V for a single-copy H and V = coupling_unit(N)."
function coupled_hamiltonian(H, V, c::Real)
    Id = sparse(1.0I, size(H)...)
    return kron(H, Id) + kron(Id, H) + c * V
end

"Ground state of a real symmetric matrix (dense below 1025 states, Arpack above)."
function ground_state(H; dense_max::Int=1024)
    if size(H, 1) <= dense_max
        vals, vecs = eigen(Symmetric(Matrix(H)))
        E, v = vals[1], vecs[:, 1]
    else
        vals, vecs = eigs(H; nev=1, which=:SR, maxiter=3000)
        E, v = real(vals[1]), real(vec(vecs))
    end
    return E, v ./ norm(v)
end

"""
    best_tfd_fidelity(gs, evals, evecs; betas=BETA_GRID) -> (beta_star, F)

Maximize |⟨TFD_β|gs⟩|² over the β grid. Uses ⟨TFD_β|gs⟩ = Σ_n w_n(β) Q_nn with
Q = Vᵀ·reshape(gs)·V and w_n ∝ e^{-βE_n/2}, so each β costs one dot product.
"""
function best_tfd_fidelity(gs::AbstractVector, evals::AbstractVector,
                           evecs::AbstractMatrix; betas=BETA_GRID)
    d = length(evals)
    Q = evecs' * reshape(gs, d, d) * evecs
    q = diag(Q)
    bestF, bestβ = 0.0, betas[1]
    for β in betas
        lw = -β .* evals ./ 2
        w = exp.(lw .- maximum(lw))
        F = dot(w ./ norm(w), q)^2
        if F > bestF
            bestF, bestβ = F, β
        end
    end
    return bestβ, bestF
end

end # module
