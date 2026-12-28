# Average the per-realization results over disorder realizations.
#
# Usage (from the repository root):
#   julia --project=. scripts/summarize_fig4.jl                          # uses data/per_realization.csv
#   julia --project=. scripts/summarize_fig4.jl results/per_realization.csv
#
# Writes data/fig4_summary.csv: mean, standard error (std / sqrt(n)) and standard
# deviation of F and β⋆ over realizations, for every q and c. `in_fig4 = 1` marks
# the 12 couplings plotted in the paper (c = 0.0207 … 1.129).
# Draw the figure afterwards with: python3 scripts/plot_fig4.py

using DelimitedFiles, Statistics, Printf

root = joinpath(@__DIR__, "..")
infile = isempty(ARGS) ? joinpath(root, "data", "per_realization.csv") : ARGS[1]
raw, header = readdlm(infile, ',', header=true)
col(name) = raw[:, findfirst(==(name), vec(header))]
qcol, ccol = Int.(col("q")), Float64.(col("c"))
bcol, fcol = Float64.(col("beta_star")), Float64.(col("fidelity"))
N = Int(col("N")[1])

qs = sort(unique(qcol))
cs = sort(unique(round.(ccol, sigdigits=8)))
in_fig4(c) = 0.02 < c < 1.2

stats(x) = (mean(x), std(x) / sqrt(length(x)), std(x), length(x))
out = joinpath(root, "data", "fig4_summary.csv")
open(out, "w") do io
    println(io, "N,q,c,in_fig4,n_realizations,F_mean,F_se,F_std,beta_star_mean,beta_star_se,beta_star_std")
    for q in qs, c in cs
        m = (qcol .== q) .& isapprox.(ccol, c; rtol=1e-6)
        sF, sB = stats(fcol[m]), stats(bcol[m])
        @printf(io, "%d,%d,%.6g,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n", N, q, c, in_fig4(c), sF[4],
                sF[1], sF[2], sF[3], sB[1], sB[2], sB[3])
    end
end
println("Wrote ", out)
