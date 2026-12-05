# Lineage-specific rate diffusion (the FBDD model of Quintero et al. 2025, Nature Ecology & Evolution 9: 2346-2357) on trees dated
# by ffbd. Uses the authors' program, Tapestree (Julia): function insane_gbmfbd. ffbd is not involved in this step; the dated trees
# are held fixed, as in the paper.
#
#   julia fbdd_tapestree.jl PREFIX.trees RHO OUT [--trees 10] [--skip 0.5] [--niter 100000] [--nburn 20000] [--bin 10]
#
# PREFIX.trees  the tree file written by ffbd (fossils are tips; a sampled ancestor is a fossil tip on a branch of length 0,
#               which Tapestree reads as a sampled ancestor)
# RHO           share of the living species that is in the tree (the rho of the ffbd input)
# --trees N     number of posterior trees to analyse, evenly spaced after skipping the first --skip share of the file
# --niter, --nburn   Tapestree iterations per tree (the paper used 5.5 million, with 500,000 of burn-in)
# Output: OUT.params.tsv (per tree and sample: root speciation and extinction, drifts alpha, diffusions sigma) and OUT.rates.tsv
# (mean speciation and extinction rate over the lineages alive in each time bin of --bin Myr, averaged over samples and trees).
#
# Install once:  julia -e 'using Pkg; Pkg.add("Tapestree")'   (Tapestree 0.4.5 needs Julia 1.10 or later; on Julia 1.9 use version 0.4.2)
using Tapestree, Statistics, Random
length(ARGS) < 3 && (println("usage: julia fbdd_tapestree.jl PREFIX.trees RHO OUT [--trees 10] [--skip 0.5] [--niter 100000] [--nburn 20000] [--bin 10]"); exit(2))
opt(k, d) = (i = findfirst(==(k), ARGS); isnothing(i) ? d : parse(typeof(d), ARGS[i + 1]))
trees_f, rho, pre = ARGS[1], parse(Float64, ARGS[2]), ARGS[3]
ntree, skip, niter, nburn, bin = opt("--trees", 10), opt("--skip", 0.5), opt("--niter", 100_000), opt("--nburn", 20_000), opt("--bin", 10.0)
Random.seed!(1)
nw = [split(l, '\t')[end] for l in readlines(trees_f)[2:end] if !isempty(l)]      # last column of the ffbd tree file
nw = nw[(floor(Int, skip * length(nw)) + 1):end]
pick = unique(round.(Int, range(1, length(nw), length = min(ntree, length(nw)))))
tmp = pre * ".input.nwk"; open(tmp, "w") do f; for i in pick; println(f, nw[i]); end; end
tv = read_newick(tmp, true); tv = tv isa Vector ? tv : [tv]
println("trees ", length(tv), ", tips ", ntips(tv[1]), ", fossils ", nfossils(tv[1]), ", height ", round(treeheight(tv[1]), digits = 2))
P = open(pre * ".params.tsv", "w"); println(P, "tree\tsample\tlambda_root\tmu_root\talpha_lambda\talpha_mu\tsigma_lambda\tsigma_mu")
sl = Float64[]; sm = Float64[]; cnt = Int[]; t0 = time()
for (k, tr) in enumerate(tv)
    r, out = insane_gbmfbd(tr; niter = niter, nthin = max(1, niter ÷ 100), nburn = nburn, ofile = pre * "_tree$k", tρ = Dict("" => rho), prints = 1_000_000)
    for i in axes(r, 1); println(P, k, "\t", i, "\t", join(r[i, 4:9], "\t")); end   # columns 4-9: lambda_root mu_root alpha_lambda alpha_mu sigma_lambda sigma_mu
    for t in out
        ts, rl = time_rate(t, lλ, 1.0); _, rm = time_rate(t, lμ, 1.0)
        for (j, a) in enumerate(ts)
            b = Int(fld(a, bin)) + 1
            while length(sl) < b; push!(sl, 0.0); push!(sm, 0.0); push!(cnt, 0); end
            isempty(rl[j]) && continue
            sl[b] += mean(exp.(rl[j])); sm[b] += mean(exp.(rm[j])); cnt[b] += 1
        end
    end
    println("tree ", k, " of ", length(tv), " done, ", round(time() - t0, digits = 1), " s"); flush(stdout)
end
close(P)
open(pre * ".rates.tsv", "w") do R
    println(R, "age_from\tage_to\tmean_speciation\tmean_extinction")
    for b in eachindex(sl); cnt[b] > 0 && println(R, (b - 1) * bin, "\t", b * bin, "\t", sl[b] / cnt[b], "\t", sm[b] / cnt[b]); end
end
println("done in ", round(time() - t0, digits = 1), " s")
