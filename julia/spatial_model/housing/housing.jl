# =============================================================================
# Housing diagnostics for solutions of ../spatial_continuous.jl with the housing sector on (§7b there:
# `Params.aH`, `hmin`, `rent`, `hsupply`, `rentfund`). Include after the model file.
#
#   housing_sample(sol; n)     the adults as a weighted pseudo-sample: residence, pre-tax income, supernumerary
#                              consumption, housing spending and outlay of each point
#   housing_stats(sol; nq, n)  the housing moments: the aggregate housing share ΣRH/ΣY′ and the same ratio within
#                              quantile groups of pre-tax income (terciles by default), the suburb − city log gap in
#                              mean and median housing spending per adult, and the sector's rents, stocks and dividend
#   wquantile(x, w, q)         weighted quantile
#
# The aggregates (rents, stocks, demand, the clearing residual, the dividend D, the aggregate share) are those of the
# model's `housing_block`, by quadrature on the solver's grids; the sample adds the distribution. Definitions follow
# data/spatial/estimates/settings/housing_transport.md, "Model definitions": spending R_r H = R_r hmin C̄ + aH S and
# outlay Y′ = S + R_r hmin C̄ + csub C̄ with S the supernumerary consumption (`housing_spending`, `housing_outlay`), and
# every share is a ratio of aggregates, not a mean of ratios.
# =============================================================================

isdefined(@__MODULE__, :solve_ge) || include(joinpath(@__DIR__, "..", "spatial_continuous.jl"))

"""
    housing_sample(sol; n = 400) -> (; r, w, y, C, spend, outlay, teach)

The adult cross-section of `sol` as weighted points. Each cell (gender, birth location, ability node, education branch)
is cut into `n` slices of the log shock between the ends of the solver's grids, for teachers (log ϵ_T) and
non-teachers (log X_O*), and each slice gives one point per destination: `r` the residence, `w` the mass (cell mass ×
shock mass of the slice × the occupation weight × the location probability, linearly interpolated), `y` the pre-tax
income (a teacher's pay (1 − τω) κ_w h_T^γ with her pay factor, a non-teacher's income capacity, home production
included: the base of the local tax), `C` the supernumerary consumption (`consumption`, a cubic spline in the log
shock), `spend` = `housing_spending(C, r, p)` and `outlay` = `housing_outlay(C, r, p)`, and `teach` whether the point is
a teacher. Under the split there is one point per (residence, workplace) pair, with the pay of the workplace and the
consumption of the pair. Under constant class size the occupation weights and shock masses are the mixture over the
teacher draws of the cell's rule (`over_draws`); values at the effective shock are the same for every draw. With the
fertility shock the points are all adults, parents and childless. The weights sum to ΣΦ up to the shock mass outside
the grids.
"""
function housing_sample(sol; n::Int = 400)
    (; hh, Φ, gr, p) = sol
    πT, πO = sol_probs(sol)
    (; Nz, L, lϵT, nϵT, nXO) = gr
    joint = p.split
    nd_   = joint ? L^2 : L                        # destinations: residences, or the pairs d = (r − 1)L + w
    res(d)  = joint ? (d - 1) ÷ L + 1 : d
    work(d) = joint ? (d - 1) % L + 1 : d
    out = (; r = Int[], w = Float64[], y = Float64[], C = Float64[], teach = Bool[])
    uT  = collect(range(lϵT[1], lϵT[end]; length = n + 1))
    umT = (uT[1:end-1] .+ uT[2:end]) ./ 2
    ϵm  = exp.(umT)
    du  = uT[2] - uT[1]
    CT = zeros(nϵT, nd_); CO = zeros(nXO, nd_)
    for g in 1:2
        lx = gr.lXO[:, g]
        v  = collect(range(lx[1], lx[end]; length = n + 1))
        vm = (v[1:end-1] .+ v[2:end]) ./ 2
        xm = exp.(vm)
        dv = v[2] - v[1]
        for l in 1:L, zi in 1:Nz, br in cell_branches(hh, πT, πO, p, g, l, zi)
            mass = Φ[zi, l] / 2 * br.w
            iszero(mass) && continue
            hb = br.h
            cm = choice_maps(hb, g, l, zi, gr)
            wT = mass .* over_draws(cm, gr) do cmk, law, _
                [pdf(law.dT, ϵ) * ϵ * du * teach_wt(cmk, ϵ) for ϵ in ϵm]
            end
            wO = mass .* over_draws(cm, gr) do cmk, law, _
                [fxo(law, g, x) * x * dv * nonteach_wt(cmk, x) for x in xm]
            end
            lyT = p.γ .* Spline1D(lϵT, log.(hb.hT[g, l, zi, :]))(umT) .+ teacher_logpay_shift(hb, g, l, zi, lϵT, umT, p, br.d)
            lyO = Spline1D(lx, log.(hb.capO[g, l, zi, :]))(vm)
            for k in 1:nϵT
                node = teach_node(gr.ϵTgrid[k], zi, l, g, hb.Λ, p, gr; d = br.d)
                CT[k, :] .= consumption(node, hb.sT[g, l, zi, k], hb.eT[g, l, zi, k], p)
            end
            for k in 1:nXO
                node = nonteach_node(gr.XOgrid[k, g], zi, l, g, hb.Λ, p, gr; d = br.d)
                CO[k, :] .= consumption(node, hb.sO[g, l, zi, k], hb.eO[g, l, zi, k], p)
            end
            for d in 1:nd_
                r, wk = res(d), work(d)
                πTd = joint ? br.πT[g, l, zi, :, r, wk] : br.πT[g, l, zi, :, d]
                πOd = joint ? br.πO[g, l, zi, :, r, wk] : br.πO[g, l, zi, :, d]
                pT  = clamp.(Spline1D(lϵT, πTd; k = 1)(umT), 0.0, 1.0)
                pO  = clamp.(Spline1D(lx, πOd; k = 1)(vm), 0.0, 1.0)
                append!(out.r, fill(r, 2n))
                append!(out.w, wT .* pT);  append!(out.w, wO .* pO)
                append!(out.y, exp.(log((1 - p.τω[p.T, g]) * p.κ[wk]) .+ lyT)); append!(out.y, exp.(lyO))
                append!(out.C, Spline1D(lϵT, CT[:, d])(umT)); append!(out.C, Spline1D(lx, CO[:, d])(vm))
                append!(out.teach, fill(true, n)); append!(out.teach, fill(false, n))
            end
        end
    end
    spend  = [housing_spending(out.C[i], out.r[i], p) for i in eachindex(out.C)]
    outlay = [housing_outlay(out.C[i], out.r[i], p) for i in eachindex(out.C)]
    return (; out.r, out.w, out.y, out.C, spend, outlay, out.teach)
end

"""
    wquantile(x, w, q)

The `q`-quantile of the values `x` with weights `w`: the points are sorted and the distribution function is
interpolated linearly between the midpoints of their weight steps (constant beyond the first and the last).
"""
function wquantile(x, w, q)
    keep = w .> 0.0
    xs, ws = x[keep], w[keep]
    ord = sortperm(xs)
    xs, ws = xs[ord], ws[ord]
    c = (cumsum(ws) .- ws ./ 2) ./ sum(ws)
    q ≤ c[1] && return xs[1]
    q ≥ c[end] && return xs[end]
    j = searchsortedlast(c, q)
    return xs[j] + (q - c[j]) / (c[j + 1] - c[j]) * (xs[j + 1] - xs[j])
end

"""
    housing_stats(sol; nq = 3, n = 400) -> NamedTuple

The housing moments of a solution with the housing sector on:
- `share`: the aggregate housing share Σ R H / Σ Y′ over the adults (a ratio of aggregates; `housing_block`), and
  `share_sample`, the same from the pseudo-sample (a check of the sample: they agree to its quadrature error);
- `share_by_income`: the same ratio within the `nq` quantile groups of pre-tax income (terciles by default; all adults,
  home producers included, by the income the local tax applies to), with the group cut-offs `income_cuts`; a point on
  a cut-off is split between the two groups in proportion;
- `spend_mean`, `spend_median`: mean and median housing spending R H per adult by residence, and `gap_mean`,
  `gap_median`: their suburb − city log gaps (location 2 minus 1; NaN unless there are two locations). `spend_mean`
  and `gap_mean` are the exact aggregates of `housing_block`; `gap_mean_sample` is the sample's;
- `rent`, `stock`, `H` (demand), `resid` (log demand − log stock), `D` (the dividend per unit of taxable income) and
  `D_implied` (rents over the tax base), `adults` by residence, `share_r` by residence: as in `housing_block`.
"""
function housing_stats(sol; nq::Int = 3, n::Int = 400)
    p = sol.p
    housing_on(p) || throw(ArgumentError("housing_stats needs a solution with the housing sector on (aH > 0 or hmin > 0)"))
    hb = hasproperty(sol, :housing) ? sol.housing : housing_block(sol)
    ms = housing_sample(sol; n)
    L  = sol.gr.L
    # quantile groups of pre-tax income: sort, then give each point to the groups its weight step overlaps
    ord = sortperm(ms.y)
    hi  = cumsum(ms.w[ord]) ./ sum(ms.w)
    lo  = vcat(0.0, hi[1:end-1])
    spend, outlay = ms.spend[ord], ms.outlay[ord]
    share_by_income = map(1:nq) do q
        a, b = (q - 1) / nq, q / nq
        m = max.(min.(hi, b) .- max.(lo, a), 0.0)         # the part of each point's weight step inside the group
        sum(m .* spend) / sum(m .* outlay)
    end
    income_cuts = [wquantile(ms.y, ms.w, q / nq) for q in 1:nq-1]
    inr(r) = ms.r .== r
    spend_mean_sample = [sum(ms.w[inr(r)] .* ms.spend[inr(r)]) / sum(ms.w[inr(r)]) for r in 1:L]
    spend_median      = [wquantile(ms.spend[inr(r)], ms.w[inr(r)], 0.5) for r in 1:L]
    gap(v) = L == 2 ? log(v[2] / v[1]) : NaN
    return (; share = hb.share, share_sample = sum(ms.w .* ms.spend) / sum(ms.w .* ms.outlay), share_by_income, income_cuts,
              spend_mean = hb.spend_pc, spend_median, gap_mean = hb.gap_mean, gap_mean_sample = gap(spend_mean_sample),
              gap_median = gap(spend_median), rent = hb.rent, stock = hb.stock, H = hb.H, resid = hb.resid,
              D = hb.D, D_implied = hb.D_implied, adults = hb.adults, share_r = hb.share_r)
end
