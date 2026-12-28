# Compute the Fig. 4 data: β⋆(c) and F(c) for each disorder realization.
#
# Usage (from the repository root):
#   julia --project=. scripts/run_fig4.jl                      # paper settings: N=8, q=2,4,6, seeds 1-10
#   julia --project=. scripts/run_fig4.jl --N 6 --q 4 --seeds 1:3 --out results_test
#
# Writes one row per (q, seed, c) to <out>/per_realization.csv
# (columns: N, q, seed, c, beta_star, fidelity, E_gs).
# Paper settings take roughly an hour on a laptop (600 ground states of a 65,536-dim matrix).

include(joinpath(@__DIR__, "..", "src", "SpinSYKTFD.jl"))
using .SpinSYKTFD
using LinearAlgebra, Printf

function parse_args(args)
    opts = Dict("N" => "8", "q" => "2,4,6", "seeds" => "1:10", "out" => "results")
    i = 1
    while i <= length(args)
        key = lstrip(args[i], '-')
        haskey(opts, key) || error("unknown option $(args[i])")
        opts[key] = args[i+1]
        i += 2
    end
    function rng(s)
        if occursin(':', s)
            a, b = parse.(Int, split(s, ':'))
            return collect(a:b)
        end
        return parse.(Int, split(s, ','))
    end
    return parse(Int, opts["N"]), rng(opts["q"]), rng(opts["seeds"]), opts["out"]
end

# Paper grid: 20 log-spaced couplings in [0.01, 10]. Fig. 4 shows c[3:14] = 0.0207 … 1.129.
const C_VALUES = 10 .^ range(-2, 1, length=20)

function main(args)
    N, qs, seeds, out = parse_args(args)
    mkpath(out)
    path = joinpath(out, "per_realization.csv")
    open(path, "w") do io
        println(io, "N,q,seed,c,beta_star,fidelity,E_gs")
        V = coupling_unit(N)
        for q in qs, seed in seeds
            q <= N || continue
            t = @elapsed begin
                H, _ = build_spinxy_syk(N, q; seed=seed)
                evals, evecs = eigen(Symmetric(Matrix(H)))
                for c in C_VALUES
                    E, gs = ground_state(coupled_hamiltonian(H, V, c))
                    β, F = best_tfd_fidelity(gs, evals, evecs)
                    @printf(io, "%d,%d,%d,%.10g,%.10g,%.10g,%.10g\n", N, q, seed, c, β, F, E)
                end
                flush(io)
            end
            @printf("N=%d q=%d seed=%d done (%.1f s)\n", N, q, seed, t)
        end
    end
    println("Wrote ", path)
end

main(ARGS)
