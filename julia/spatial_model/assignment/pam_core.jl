# The solver core of the assortative assignment of teachers to students within a location (PAM; Gaussian copula ϱ
# between a student's rank in ability among the students schooled in l and her teacher's rank in ln h_eff among the
# teachers working in l): the grid wrapper `PamGrid` and its `choice_maps` method, the teachers' histogram by workplace,
# the cell laws and rules, and the outer fixed point `solve_ge_pam`. The model and the derivations are in the header of
# pam_full.jl, which is the experiment script and the tests of this core.
#
# This file is `include`d into the module that holds the model (../spatial_continuous.jl): `module Model` in
# pam_full.jl, and `Main` (or wherever the calibration is loaded) through calibration/spatial_moments.jl, which includes
# it after the model. It refers to the model's functions unqualified and adds one method to the model's
# `choice_maps`; every other name it defines is new (`PamGrid`, `CellLaw`, `PAM_NORM` and functions named `pam_*`,
# `shift_central`, `mix_law`, `solve_ge_pam`), so that loading it leaves every model and calibration result unchanged
# unless a `PamGrid` is built. Moved here from pam_full.jl on 2026-11-18 (calibration round runs/pam-20261118) without
# change but for the names `gauss_legendre` → `pam_gauss_legendre`, `NORM` → `PAM_NORM`, the dropped `Model.`
# qualifiers and `Dierckx.evaluate` written out (the calibration defines its own `evaluate` in the same module); `Base.merge` for a `PamGrid`, `pam_pooled_grid` and `pam_cell_moments` (section 4) are new.

const PAM_NORM = Normal()

# -----------------------------------------------------------------------------
# 1. The grid wrapper and the cell rules
# -----------------------------------------------------------------------------
"""
    PamGrid(nt)

A model grid (`nt`, the named tuple of `build_grids` under CCS) whose `ccs` field also carries the assignment rules of
the cells, `ccs.cell[l][i] = (; x, w, laws)` (nodes and weights of x = ln r for the students of ability node i schooled
in l, and the `ccs_law` of each node) and `ccs.ϱ`. Every property is forwarded, so the model's functions take it as a
grid; `choice_maps(hh, g, l, zi, gr::PamGrid)` is the one method that reads the cell rules.
"""
struct PamGrid{G<:NamedTuple}
    nt::G
end
@inline Base.getproperty(g::PamGrid, s::Symbol) = getproperty(getfield(g, :nt), s)
Base.propertynames(g::PamGrid, private::Bool = false) = propertynames(getfield(g, :nt))
Base.hasproperty(g::PamGrid, s::Symbol) = hasproperty(getfield(g, :nt), s)
"`merge(gr, nt)` of a `PamGrid`: the wrapped grid with the fields of `nt` replaced, still a `PamGrid` (so its cells keep their rules; e.g. the CFR experiment's grid at Q̄ e^δ)."
Base.merge(g::PamGrid, nt::NamedTuple) = PamGrid(merge(getfield(g, :nt), nt))

"""
    choice_maps(hh, g, l, zi, gr::PamGrid) -> MixedMaps

The model's cell form of `choice_maps` (the capped values of `cap_infeasible`, then a `MixedMaps`) with the rule of
cell (l, zi), `gr.ccs.cell[l][zi]`, in place of the location's rule `gr.ccs.laws[l]`. l is the birth location, which is
the school location (under the split: the parent's residence).
"""
function choice_maps(hh, g, l, zi, gr::PamGrid)
    WTv, WOv = hh.WT[g, l, zi, :], hh.WO[g, l, zi, :]
    if haskey(hh, :infeasT)
        infT, infO = hh.infeasT[g, l, zi, :], hh.infeasO[g, l, zi, :]
        (any(infT) || any(infO)) && ((WTv, WOv) = cap_infeasible(WTv, WOv, infT, infO))
    end
    cell = gr.ccs.cell[l][zi]
    laws = cell.laws
    cm1  = choice_maps(WTv, WOv, g, laws[1])
    maps = [k == 1 ? cm1 : ChoiceMaps(cm1.splWT, cm1.splWO, cm1.splWTinv, cm1.splWOinv, cm1.WTv, cm1.WOv, g, laws[k])
            for k in eachindex(laws)]
    return MixedMaps(maps, cell.w, cell.x, g, cm1.WTv, cm1.WOv)
end

"""
A cell law of x (the state): its mean `m` and central moments `c` of orders 0..2n_q (`c[1]` = 1, `c[2]` = 0). Central
moments keep a narrow law (a thin ability band under PAM) well conditioned; raw moments would cancel.
"""
const CellLaw = NamedTuple{(:m, :c), Tuple{Float64, Vector{Float64}}}

"The degenerate cell law at x = 0 (the cold start)."
pam_degenerate(J) = CellLaw((0.0, vcat(1.0, zeros(J))))

"The n_q-point Gauss rule of a cell law: `gauss_from_moments` of its central moments, shifted by its mean."
function pam_rule(cl, nq)
    x, w = gauss_from_moments(cl.c, nq)
    return (; x = cl.m .+ x, w)
end

"Central moments, about m, of a law with mean mx and central moments c (exact binomial shift)."
shift_central(c, mx, m) = (δ = mx - m; [sum(binomial(j, k) * c[k + 1] * δ^(j - k) for k in 0:j) for j in 0:length(c)-1])

"""
    mix_law(a, b, d) -> CellLaw

The law (1 − d) a + d b (a mixture of two laws, so its moment sequence stays a moment sequence: damping keeps the
Hankel matrices positive semidefinite, as `ccs_damp` does for the location moments).
"""
function mix_law(a, b, d)
    m = (1 - d) * a.m + d * b.m
    c = (1 - d) .* shift_central(a.c, a.m, m) .+ d .* shift_central(b.c, b.m, m)
    c[1] = 1.0; c[2] = 0.0
    return CellLaw((m, c))
end

pam_damp(cells, celln, d) = [[mix_law(cells[l][i], celln[l][i], d) for i in eachindex(cells[l])] for l in eachindex(cells)]

"""
    pam_rule_change(cellrules, cells, nq) -> Float64

As `ccs_rule_change`, over every cell: max |Δx|, |Δw| between the rules `cellrules[l][i]` (a grid's `ccs.cell`) and
those of the laws `cells`, and 1.0 when a cell's rule changes order.
"""
function pam_rule_change(cellrules, cells, nq)
    Δ = 0.0
    for l in eachindex(cells), i in eachindex(cells[l])
        r, o = pam_rule(cells[l][i], nq), cellrules[l][i]
        Δ = length(r.x) == length(o.x) ? max(Δ, maximum(abs, r.x .- o.x), maximum(abs, r.w .- o.w)) : max(Δ, 1.0)
    end
    return Δ
end

"max |x| over the rules of the cell laws."
pam_max_x(cells, nq) = maximum(maximum(abs, pam_rule(c, nq).x) for cl in cells for c in cl)

"""
    pam_grids(p; H̃T, M, t, la, Nz, nϵT, nXO, q_lo, q_hi, lQT, cmom, cells, pad, ϱ) -> PamGrid

The CCS grid of `build_grids` at (ln Q̄, location moments) = (`lQT`, `cmom`) and the pad, wrapped with the cell rules of
the cell laws `cells[l][i]` (`pam_rule`) and their laws on the same effective-shock grids (`ccs_law`).
"""
function pam_grids(p::Params; H̃T, M, t, la, Nz, nϵT, nXO, q_lo, q_hi, lQT, cmom, cells, pad, ϱ)
    nt = build_grids(p; H̃T, M, t, la, Nz, nϵT, nXO, q_lo, q_hi, ccs = (; lQT, c = cmom), pad)
    cell = map(1:nt.L) do l
        map(cells[l]) do cl
            r = pam_rule(cl, p.ccs_nq)
            (; x = r.x, w = r.w, laws = [ccs_law(nt, x, p) for x in r.x])
        end
    end
    return PamGrid(merge(nt, (; ccs = merge(nt.ccs, (; cell, ϱ = Float64(ϱ))))))
end

# -----------------------------------------------------------------------------
# 2. The teachers' law by workplace and the cell laws it implies
# -----------------------------------------------------------------------------
"n-point Gauss–Legendre rule on [−1, 1] (Golub–Welsch)."
function pam_gauss_legendre(n::Int)
    n == 1 && return [0.0], [2.0]
    E = eigen(SymTridiagonal(zeros(n), [k / sqrt(4k^2 - 1) for k in 1:n-1]))
    return E.values, 2 .* E.vectors[1, :] .^ 2
end

"""
    pam_histogram(val, wgt; nx) -> NamedTuple

The histogram of the values `val` with masses `wgt` on nx points spanning mean ± 9 SD, each mass split linearly between
its two neighbouring points (continuous in the values, as `qfun!` in pam_spatial.jl), normalised to mass one. Atom b
stands for a uniform law on [y_b − dx/2, y_b + dx/2], so the quantile function is linear within each atom's rank
interval [C_{b−1}, C_b]. Returns the points `y`, masses `m`, CDF `C`, step `dx`, the mean `ybar` and variance `var` of
that piecewise-uniform law (= the atoms' + dx²/12), and the pairs' own mass, mean and variance.
"""
function pam_histogram(val, wgt; nx = 1601)
    tot = s1 = s2 = 0.0
    @inbounds for k in eachindex(val)
        tot += wgt[k]; s1 += wgt[k] * val[k]
    end
    mp = s1 / tot
    @inbounds for k in eachindex(val)
        s2 += wgt[k] * (val[k] - mp)^2
    end
    vp = s2 / tot
    sd = sqrt(max(vp, 0.0))
    if !(sd > 1e-12)                                   # (numerically) identical teachers: one atom
        return (; y = [mp], m = [1.0], C = [1.0], dx = 0.0, ybar = mp, var = 0.0, mass = tot, mean_pairs = mp, var_pairs = vp)
    end
    x0 = mp - 9sd; dx = 18sd / (nx - 1); h = zeros(nx)
    @inbounds for k in eachindex(val)
        τ = clamp((val[k] - x0) / dx, 0.0, nx - 1 - 1e-9); b0 = floor(Int, τ); f = τ - b0
        h[b0 + 1] += wgt[k] * (1 - f); h[b0 + 2] += wgt[k] * f
    end
    h ./= tot
    y = collect(x0 .+ dx .* (0:nx-1))
    ybar = dot(h, y)
    C = cumsum(h); C ./= C[end]
    return (; y, m = h, C, dx, ybar, var = dot(h, (y .- ybar) .^ 2) + dx^2 / 12, mass = tot, mean_pairs = mp, var_pairs = vp)
end

"""
    pam_teacher_hist(Φ, πT, πO, hh, p, gr; nx, ngl) -> Vector (by workplace)

The law of y = ln h_eff (`effective_h`) among the teachers working in each workplace w, as a histogram (`pam_histogram`).
The measure is the one `ccs_teacher_moments` integrates, cell by cell and draw by draw (each cell under its own rule,
through `choice_maps`): density pdf(dT_k, eᵘ) eᵘ · P(teach | u) · π_w(u) in the log effective shock u, with π_w the
linear spline of the location probabilities and y the cubic spline of ln h_eff, plus the two end-point masses, here on
an `ngl`-point Gauss–Legendre rule within each interval of the shock grid (so that the (value, mass) pairs can be binned).
`πT`, `πO` are the adults' location probabilities (the joint ones under the split: teachers by workplace).
"""
function pam_teacher_hist(Φ, πT, πO, hh, p::Params, gr; nx = 1601, ngl = 6)
    πT isa AbstractArray{<:Real, 6} && return pam_teacher_hist(Φ, workplace_probs(πT), workplace_probs(πO), hh, p, gr; nx, ngl)
    (; Nz, L, lϵT, ϵTgrid) = gr
    ξ, ω = pam_gauss_legendre(ngl)
    U = Float64[]; GW = Float64[]
    for j in 1:length(lϵT)-1
        a, b = lϵT[j], lϵT[j + 1]
        append!(U, (a + b) / 2 .+ (b - a) / 2 .* ξ); append!(GW, (b - a) / 2 .* ω)
    end
    vals = [Float64[] for _ in 1:L]; wgts = [Float64[] for _ in 1:L]
    lo, hi = ϵTgrid[1], ϵTgrid[end]
    for l in 1:L, zi in 1:Nz, g in 1:2, br in cell_branches(hh, πT, πO, p, g, l, zi)
        mass = Φ[zi, l] / 2 * br.w
        iszero(mass) && continue
        cm = choice_maps(br.h, g, l, zi, gr)
        lh = log.(effective_h(br.h.hT[g, l, zi, :], zi, p, gr))
        yv = Dierckx.evaluate(Spline1D(lϵT, lh), U)
        πw = [max.(Dierckx.evaluate(Spline1D(lϵT, br.πT[g, l, zi, :, w]; k = 1), U), 0.0) for w in 1:L]
        maps, ws = cm isa MixedMaps ? (cm.maps, cm.w) : ([cm], [1.0])
        for k in eachindex(ws)
            cmk = maps[k]; law = cmk.gr; a0 = mass * ws[k]
            for n in eachindex(U)
                wt = teach_wt_log(cmk, U[n])
                wt <= 0.0 && continue
                ϵ = exp(U[n]); a = a0 * GW[n] * pdf(law.dT, ϵ) * ϵ * wt
                for w in 1:L
                    πw[w][n] > 0.0 && (push!(vals[w], yv[n]); push!(wgts[w], a * πw[w][n]))
                end
            end
            e1 = a0 * cdf(law.dT, lo) * teach_wt(cmk, lo); e2 = a0 * ccdf(law.dT, hi) * teach_wt(cmk, hi)
            for w in 1:L
                πv = br.πT[g, l, zi, :, w]
                e1 * πv[1] > 0.0 && (push!(vals[w], lh[1]); push!(wgts[w], e1 * πv[1]))
                e2 * πv[end] > 0.0 && (push!(vals[w], lh[end]); push!(wgts[w], e2 * πv[end]))
            end
        end
    end
    return [isempty(vals[w]) ? nothing : pam_histogram(vals[w], wgts[w]; nx) for w in 1:L]
end

"""
    pam_quantile(H, v) -> y

The teachers' quantile function at rank v ∈ [0, 1]: linear within each atom's rank interval, from y_b − dx/2 to
y_b + dx/2 (the atom's uniform law).
"""
function pam_quantile(H, v)
    b = clamp(searchsortedfirst(H.C, v), 1, length(H.C))
    while b < length(H.C) && H.m[b] <= 0.0
        b += 1
    end
    c0 = b == 1 ? 0.0 : H.C[b - 1]
    f  = H.m[b] > 0.0 ? clamp((v - c0) / H.m[b], 0.0, 1.0) : 0.5
    return H.y[b] - H.dx / 2 + H.dx * f
end

"""
    pam_cell_laws(H, Φl, ϱ, β, J; rank_tol = 1e-6, ngr = 6, wmin = 1e-8) -> Vector (by ability node)

The laws of x = β (y − ȳ) for the students of each ability node schooled in a location, from the teachers' histogram
`H` of that location (y = ln h_eff, ȳ its mean) and the students' masses `Φl` by node. Node i holds the student ranks
[U_{i−1}, U_i], U_i = Σ_{j ≤ i} Φl[j]/Σ Φl, with the band edges winsorised to [rank_tol, 1 − rank_tol] (a numerical
safeguard, like the shock grids' q_lo and q_hi: the teachers ranked in the outer 1e-6 of a location, possibly the
end-point masses of the shock grid, would otherwise make the rule of an almost empty tail node, and the grid pad,
arbitrarily wide). Given a teacher at rank v (normal score ζ), the probability that her student is in the band is
    ϱ = 1:  1{v ∈ [U_{i−1}, U_i]}                                                (exact PAM with random tie-breaking)
    ϱ < 1:  Φ((a_hi − ϱζ)/s) − Φ((a_lo − ϱζ)/s),  s = √(1−ϱ²), a = Φ⁻¹(U)        (the Gaussian copula)
so the cell's law of v has that density (up to its mass) on [0, 1], and y = Q(v) (`pam_quantile`). The integral over v
is a sum over the atoms' rank intervals with an `ngr`-point Gauss–Legendre rule on each (exact for ϱ = 1, where Q is
linear and the integrand polynomial). A band narrower than `wmin` (a node with numerically no students) gets the limit:
the teachers in a band of width `wmin` at its rank (ϱ = 1; essentially the teacher at that rank, but a law with the same
number of Gauss nodes as its neighbours, so a rule does not change order when a node's mass crosses `wmin`) or the
conditional law given the student's score there (ϱ < 1). Each entry is
(; m, c, md, sdd, P): the mean and central moments (orders 0..J) of x, the mean and SD of y − ȳ, and the band's mass P
under the kernel (the brackets telescope over i, so Σ_i P_i is the winsorised rank range).
"""
function pam_cell_laws(H, Φl, ϱ, β, J; rank_tol = 1e-6, ngr = 6, wmin = 1e-8)
    Nz = length(Φl)
    S  = sum(Φl)
    U  = cumsum(Φl) ./ S; U[end] = 1.0
    Ulo = vcat(0.0, U[1:end-1])
    ξ, ω = pam_gauss_legendre(ngr)
    atoms = [b for b in eachindex(H.m) if H.m[b] > 0.0]
    clo(b) = b == 1 ? 0.0 : H.C[b - 1]
    dev(b, v) = H.y[b] - H.dx / 2 + H.dx * clamp((v - clo(b)) / H.m[b], 0.0, 1.0) - H.ybar
    # the rank quadrature over all atoms (ϱ < 1): nodes v, weights, deviations y − ȳ, normal scores
    if ϱ < 1
        V = Float64[]; W = Float64[]; D = Float64[]
        for b in atoms
            a, c = clo(b), H.C[b]
            c > a || continue
            for j in eachindex(ξ)
                v = (a + c) / 2 + (c - a) / 2 * ξ[j]
                push!(V, v); push!(W, (c - a) / 2 * ω[j]); push!(D, dev(b, v))
            end
        end
        Z = quantile.(PAM_NORM, clamp.(V, 1e-300, 1 - 1e-16))
        s = sqrt(1 - ϱ^2)
    end
    out = Vector{NamedTuple{(:m, :c, :md, :sdd, :P), Tuple{Float64, Vector{Float64}, Float64, Float64, Float64}}}(undef, Nz)
    for i in 1:Nz
        lo = clamp(Ulo[i], rank_tol, 1 - rank_tol); hi = clamp(U[i], rank_tol, 1 - rank_tol)
        empty = hi - lo < wmin
        if ϱ ≥ 1
            # no students: the teachers in a band of width wmin centred at the band's rank (→ the teacher at that rank;
            # a band, not a point, so that a cell's rule keeps its order when its mass crosses wmin)
            empty && ((lo, hi) = (lo + hi) / 2 .+ (-wmin / 2, wmin / 2))
            wv = Float64[]; dv = Float64[]
            for b in atoms
                a, c = max(clo(b), lo), min(H.C[b], hi)
                c > a || continue
                for j in eachindex(ξ)
                    v = (a + c) / 2 + (c - a) / 2 * ξ[j]
                    push!(wv, (c - a) / 2 * ω[j]); push!(dv, dev(b, v))
                end
            end
        else
            if empty                                  # no students: the conditional law at the student's score
                a = quantile(PAM_NORM, (lo + hi) / 2)
                k = pdf.(PAM_NORM, (a .- ϱ .* Z) ./ s)
            else
                alo, ahi = quantile(PAM_NORM, lo), quantile(PAM_NORM, hi)
                k = cdf.(PAM_NORM, (ahi .- ϱ .* Z) ./ s) .- cdf.(PAM_NORM, (alo .- ϱ .* Z) ./ s)
            end
            wv = W .* k; dv = D
        end
        P  = sum(wv)
        md = dot(wv, dv) / P
        cd = [j == 0 ? 1.0 : j == 1 ? 0.0 : dot(wv, (dv .- md) .^ j) / P for j in 0:J]
        out[i] = (; m = β * md, c = [cd[j + 1] * β^j for j in 0:J], md, sdd = sqrt(max(cd[3], 0.0)), P = empty ? 0.0 : P)
    end
    return out
end

"""
    pam_cells_implied(hists, Φ, ok, cells, ϱ, p; kw...) -> (cells′, laws)

The cell laws implied by the teachers' histograms by workplace `hists` and the students Φ (`pam_cell_laws`, location by
location: the teachers working in l, the students schooled in l). A location that is not `ok` (empty, or without
teachers: as `ccs_implied`) holds its laws `cells[l]`. Returns the state laws (`CellLaw`s) and the full entries.
"""
function pam_cells_implied(hists, Φ, ok, cells, ϱ, p::Params; rank_tol = 1e-6, ngr = 6)
    J = 2 * p.ccs_nq
    L = size(Φ, 2)
    laws = [ok[l] && hists[l] !== nothing && sum(view(Φ, :, l)) > 0 ?
            pam_cell_laws(hists[l], Φ[:, l], ϱ, p.β, J; rank_tol, ngr) : nothing for l in 1:L]
    new = [laws[l] === nothing ? [CellLaw((c.m, copy(c.c))) for c in cells[l]] :
           [CellLaw((e.m, e.c)) for e in laws[l]] for l in 1:L]
    return new, laws
end

"""
    pam_balance(laws, Φl, H, β) -> (; mean, var_rel, mean_P, var_rel_P)

Balance of a location's assignment: the student-weighted mixture of its cell laws (weights Φl/S) against the teachers'
law, x = β(y − ȳ): the mixture's mean of x (0 under balance) and the relative gap of its second moment to β² Var(y);
`_P` uses the kernel masses P_i in place of the student shares (the telescoping identity, exact up to rounding).
"""
function pam_balance(laws, Φl, H, β)
    s = Φl ./ sum(Φl)
    P = [e.P for e in laws]; P = P ./ sum(P)
    v = β^2 * H.var
    mom(wt) = (sum(wt[i] * laws[i].m for i in eachindex(laws)),
               sum(wt[i] * (laws[i].c[3] + laws[i].m^2) for i in eachindex(laws)))
    m1, m2 = mom(s); p1, p2 = mom(P)
    return (; mean = m1, var_rel = v > 0 ? m2 / v - 1 : m2, mean_P = p1, var_rel_P = v > 0 ? p2 / v - 1 : p2)
end

# -----------------------------------------------------------------------------
# 3. General equilibrium
# -----------------------------------------------------------------------------
"Throw unless `p` is the model of the assignment: constant class size, one teacher per student, no CFR noise, no college."
function pam_check(p::Params, ϱ)
    p.ccs || throw(ArgumentError("assortative assignment extends constant class size: needs ccs = true"))
    p.ccs_draws == 1 || throw(ArgumentError("assortative assignment needs one teacher per student (ccs_draws = 1), got $(p.ccs_draws)"))
    p.ccs_rho == 1.0 || throw(ArgumentError("assortative assignment needs ccs_rho = 1 (no CFR noise), got $(p.ccs_rho)"))
    p.college && throw(ArgumentError("assortative assignment is not implemented with college"))
    housing_ge(p) && throw(ArgumentError("assortative assignment does not solve the housing sector's aggregates (hsupply = :stock, rentfund): use given rents and absentee owners"))
    0.0 ≤ ϱ ≤ 1.0 || throw(ArgumentError("the copula correlation ϱ must lie in [0, 1], got $ϱ"))
    return nothing
end

"""
    pam_start(p, ϱ, init, Nz, L; kw...) -> cells

The cell laws at the start of `solve_ge_pam`: those of `init` when it is a PAM solution at the same ϱ and Nz (`init.pam
.cells`); those implied by `init`'s teachers and students at ϱ when it is another solution (CCS, or PAM at another ϱ) on
the same Nz and L; otherwise degenerate (x = 0).
"""
function pam_start(p::Params, ϱ, init, Nz, L; nx = 1601, ngl = 6, ngr = 6, rank_tol = 1e-6)
    J = 2 * p.ccs_nq
    cold = [[pam_degenerate(J) for _ in 1:Nz] for _ in 1:L]
    (init === nothing || length(init.HT) != L || init.gr.Nz != Nz) && return cold
    if hasproperty(init, :pam) && init.pam.ϱ == ϱ && length(init.pam.cells[1][1].c) == J + 1
        return [[CellLaw((c.m, copy(c.c))) for c in cl] for cl in init.pam.cells]
    end
    hists = pam_teacher_hist(init.Φ, sol_probs(init)..., init.hh, p, init.gr; nx, ngl)
    ok = [h !== nothing for h in hists]
    return first(pam_cells_implied(hists, init.Φ, ok, cold, ϱ, p; rank_tol, ngr))
end

"""
    solve_ge_pam(p; ϱ, Nz, nϵT, nXO, damping, tol, maxit, hh_tol, hh_maxit, verbose, init, q_lo, q_hi, la_start,
                 ccs_pad, pad_start, nx, ngl, ngr, rank_tol) -> sol

Stationary equilibrium with the assignment of copula correlation ϱ: the CCS branch of `solve_ge`, step by step (grids,
household block, location probabilities, Φ from the parents' kernel, aggregates, empty locations held, peers, ln Q̄ and
the location moments, the fte closure, damping), with the cell laws as a further state. Each iteration builds the grids
at the state (`pam_grids`), measures the teachers by workplace (`ccs_teacher_moments` for n_T, μ and the location
moments, exactly as CCS; `pam_teacher_hist` for their law) and the students by school location, and takes the damped
step to the implied ln Q̄, location moments and cell laws (a mixture, `mix_law`). The error is that of CCS (M, t, ln Q̄,
the location rules, log P) plus the change of the cell rules (`pam_rule_change`), all before the closure's gate.
`ccs_pad` is the grid pad as in `solve_ge` (`:auto`: 1.25 × max |x| over the location and cell rules, rounded up to 0.05,
only widened, from `pad_start`). `init`: a CCS or PAM solution (warm start); otherwise a cold start with degenerate rules.
`nx`, `ngl` are the histogram's points and the Gauss–Legendre nodes per shock interval, `ngr` the rank nodes per atom,
`rank_tol` the winsorisation of the students' bands (`pam_cell_laws`).

The solution is `ccs_solution`'s (so `verify_solution`, `report_ge`, `student_ability_moments` apply; under PAM their
cell integrals use the cell rules, their location-level rule printouts are the random-assignment law of each location)
plus `pam`: ϱ, the state laws `cells` and their rules `x`, `w` by (l, i), the students' bands `U`, the teachers'
histograms by workplace `hist` (with `ybar`, the mean the cell rules are centred at), the cells' mean and SD of y − ȳ
(`md`, `sdd`) and of x (`mx`, `sx`) as the grid has them, the balance residuals, and the gaps at the returned solution:
`rule_gap` (the cell rules implied now against those of the grid), `lQT_gap`, and the histogram's mass, mean and variance
against `ccs_teacher_moments` (`hist_check`).
"""
function solve_ge_pam(p::Params; ϱ::Real, Nz = 5, nϵT = 64, nXO = 64, damping = 0.3, tol = 1e-5, maxit = 1000,
                      hh_tol = 1e-6, hh_maxit = 1000, verbose = true, init = nothing, q_lo = 1e-5, q_hi = 1 - 1e-6,
                      la_start = 0.0, ccs_pad = :auto, pad_start = 0.0, nx = 1601, ngl = 6, ngr = 6, rank_tol = 1e-6)
    pam_check(p, ϱ)
    check_params(p)
    I, L = length(p.A), length(p.B)
    (ccs_pad === :auto || (ccs_pad isa Real && ccs_pad ≥ 0)) ||
        throw(ArgumentError("ccs_pad must be :auto or a nonnegative number (log units of r), got $ccs_pad"))
    (iszero(p.ψa) || iszero(la_start)) || @assert L == 2 "la_start starts the peer input at la_start·(−1, +1): it needs two locations (city, suburb)"
    grid_kw = (; Nz, nϵT, nXO, q_lo, q_hi)
    hk = (; nx, ngl)
    nq = p.ccs_nq
    verbose && (@printf("  assortative assignment: ϱ = %.3f, I=%d, L=%d, Nz=%d, nϵT=%d, nXO=%d, n_q=%d; histogram nx=%d, ngl=%d\n",
                        ϱ, I, L, Nz, nϵT, nXO, nq, nx, ngl); flush(stdout))

    # the prelude of `solve_ge`
    HT = fill(1.0, L); M = fill(p.Mtot / L, L); t = fill(0.10, L)
    la = zeros(L)
    peer = !iszero(p.ψa)
    la_warm = false
    closure = p.split && !isnan(p.fte_rule)
    b = closure ? p.BT[2] : NaN
    hh0 = nothing
    if init !== nothing
        if length(init.HT) == L
            HT .= init.HT; M .= init.M; t .= init.t
            peer && hasproperty(init, :la) && (la .= init.la; la_warm = true)
            closure && hasproperty(init, :p) && (b = init.p.BT[2])
            hh0 = init.hh
        elseif verbose
            @printf("  ⚠ warm start ignored: init has L=%d ≠ %d\n", length(init.HT), L)
        end
    end
    peer && !la_warm && !iszero(la_start) && (la .= la_start .* [-1.0, 1.0])
    closure && (p = with_params(p; BT = [p.BT[1], b]))
    slope, b_prev, f_prev, e_prev, r_prev = FTE_SLOPE0, NaN, NaN, NaN, NaN
    cs = ccs_start(p, HT, M, init)
    lQT, cmom, cμ = cs.lQT, cs.c, cs.μ
    cells = pam_start(p, ϱ, init, Nz, L; hk..., ngr, rank_tol)
    pad = ccs_pad === :auto ? Float64(pad_start) : Float64(ccs_pad)
    gr_prev = init !== nothing && length(init.HT) == L ? init.gr : nothing
    pad_warned = false
    auto_pad() = max(0.0, 0.05 * ceil(1.25 * max(ccs_max_x(cmom, p), pam_max_x(cells, nq)) / 0.05 - 1e-9))

    converged = false
    s_relaxed = 0
    nflip = 0                                     # iterations at which some cell rule changed order
    err = Inf
    it_done = 0
    for it in 1:maxit
        it_done = it
        if ccs_pad === :auto
            pad = max(pad, auto_pad())
        elseif verbose && !pad_warned
            xmax = max(ccs_max_x(cmom, p), pam_max_x(cells, nq))
            xmax > pad && (@printf("  ⚠ max |x| = %.4f exceeds the fixed pad %.4f\n", xmax, pad); pad_warned = true)
        end
        gr = pam_grids(p; H̃T = HT, M, t, la, grid_kw..., lQT, cmom, cells, pad, ϱ)
        hh0 = ccs_regrid_warm(hh0, gr_prev, gr); gr_prev = gr
        t_hh = @elapsed (hh0 = solve_household(p, gr; tol = hh_tol, maxit = hh_maxit, verbose = verbose && it == 1, hh0))
        s_relaxed = max(s_relaxed, hh0.s_relaxed)
        (πT, πO) = location_probs(hh0, p, gr)
        (Φ, _) = stationary_phi(parent_probs(hh0, p, gr, πT, πO)..., hh0, p, gr)
        (HTn, Mn, tn) = aggregates(Φ, πT, πO, hh0, p, gr)

        live = Mn .≥ M_FLOOR
        tn[.!live] .= t[.!live]
        t_err = any(live) ? maximum(abs, tn[live] .- t[live]) : 0.0
        err = max(reldiff(Mn, M), t_err)
        if peer
            lan = peer_log_input(Φ, πT, πO, hh0, p, gr)
            lan[.!live] .= la[.!live]
            err = max(err, maximum(abs, lan .- la))
            @. la = (1 - damping) * la + damping * lan
        end
        # CCS: ln Q̄ and the location moments; PAM: the cell laws (all before the closure's gate)
        tm   = ccs_teacher_moments(Φ, πT, πO, hh0, p, gr; c0 = cμ)
        imp  = ccs_implied(tm, Φ, live, lQT, cmom, cμ, p)
        hists = pam_teacher_hist(Φ, πT, πO, hh0, p, gr; hk...)
        celln, _ = pam_cells_implied(hists, Φ, imp.ok, cells, ϱ, p; rank_tol, ngr)
        Δcell = pam_rule_change(gr.ccs.cell, celln, nq)
        Δcell ≥ 1.0 && (nflip += 1)
        err  = max(err, maximum(abs, imp.lQT .- lQT), ccs_rule_change(gr.ccs, imp.c, p), Δcell)
        @. lQT = (1 - damping) * lQT + damping * imp.lQT
        cmom = ccs_damp(cmom, imp.c, damping)
        cμ   = imp.μ
        cells = pam_damp(cells, celln, damping)

        fte = NaN
        if closure                                # the teacher-demand closure of `solve_ge`, unchanged
            fte = fte_gap(Φ, πT, πO, hh0, p, gr)
            res = p.fte_rule - fte
            if err < FTE_SETTLE
                if max(err, e_prev) < FTE_SECANT_ERR && abs(b - b_prev) > FTE_SECANT_DB
                    sec = (fte - f_prev) / (b - b_prev)
                    isfinite(sec) && sec > 0 && (slope = clamp(sec, FTE_SLOPE_MIN, FTE_SLOPE_MAX))
                end
                isfinite(r_prev) && res * r_prev < 0 && abs(res) > abs(r_prev) &&
                    (slope = min(2 * slope, FTE_SLOPE_MAX))
                b_prev, f_prev, e_prev, r_prev = b, fte, err, res
                b  += clamp(damping * res / slope, -FTE_STEP_MAX, FTE_STEP_MAX)
                p   = with_params(p; BT = [p.BT[1], b])
            end
            err = max(err, abs(res))
        end

        @. HT = (1 - damping) * HT + damping * HTn
        @. M  = (1 - damping) * M  + damping * Mn
        @. t  = (1 - damping) * t  + damping * tn

        if verbose
            @printf("PAM %3d  err=%.3e  M=%s  t=%s  ln Q̄=%s  Δcell=%.1e%s%s  pad=%.2f  [hh=%.1fs]\n", it, err, fmtvec(M),
                    fmtvec(t), fmtvec(lQT), Δcell, peer ? "  log P=" * fmtvec(la) : "",
                    closure ? @sprintf("  FTE gap=%.5f b=%.5f", fte, b) : "", pad, t_hh)
            flush(stdout)
        end
        if err < tol
            converged = true
            verbose && println("PAM aggregates converged.")
            break
        end
    end
    verbose && !converged && println("  ⚠ PAM did not converge in $maxit iterations.")

    ccs_pad === :auto && (pad = max(pad, auto_pad()))
    gr = pam_grids(p; H̃T = HT, M, t, la, grid_kw..., lQT, cmom, cells, pad, ϱ)
    hh0 = ccs_regrid_warm(hh0, gr_prev, gr)
    hh = solve_household(p, gr; tol = hh_tol, maxit = hh_maxit, hh0)
    sol = ccs_solution(hh, p, gr, HT, M, t, la, converged, max(s_relaxed, hh.s_relaxed), lQT, cmom, cμ, pad)
    return merge(sol, (; pam = pam_summary(sol, ϱ, cells; hk..., ngr, rank_tol, it = it_done, err, nflip)))
end

"""
    pam_summary(sol, ϱ, cells; ...) -> NamedTuple

The `pam` field of a solution: the state, the measured histograms at the returned solution, the balance residuals and
the fixed-point gaps (see `solve_ge_pam`).
"""
function pam_summary(sol, ϱ, cells; nx = 1601, ngl = 6, ngr = 6, rank_tol = 1e-6, it = 0, err = NaN, nflip = 0)
    (; Φ, gr, p, hh) = sol
    (; L, Nz) = gr
    nq = p.ccs_nq
    hists = pam_teacher_hist(Φ, sol_probs(sol)..., hh, p, gr; nx, ngl)
    ok = [h !== nothing && sol.ccs.nT[l] > M_FLOOR for (l, h) in enumerate(hists)]
    now, laws = pam_cells_implied(hists, Φ, ok, cells, ϱ, p; rank_tol, ngr)
    rules = gr.ccs.cell
    mx = [[dot(r.w, r.x) for r in rules[l]] for l in 1:L]
    sx = [[rule_sd(r.x, r.w) for r in rules[l]] for l in 1:L]
    bal = [laws[l] === nothing ? nothing : pam_balance(laws[l], Φ[:, l], hists[l], p.β) for l in 1:L]
    S = vec(sum(Φ; dims = 1))
    U = [cumsum(Φ[:, l]) ./ S[l] for l in 1:L]
    hist_check = [hists[l] === nothing ? nothing :
                  (; mass = hists[l].mass / sol.ccs.nT[l] - 1, mean = hists[l].mean_pairs - sol.ccs.μ[l],
                     var_pairs = hists[l].var_pairs / sol.ccs.c_now[l][3] - 1, var_hist = hists[l].var / sol.ccs.c_now[l][3] - 1)
                  for l in 1:L]
    return (; ϱ = Float64(ϱ), cells, x = [[r.x for r in rules[l]] for l in 1:L], w = [[r.w for r in rules[l]] for l in 1:L],
              U, hist = hists, ybar = [h === nothing ? NaN : h.ybar for h in hists], mx, sx,
              md = [[p.β > 0 ? v / p.β : NaN for v in mx[l]] for l in 1:L], sdd = [[p.β > 0 ? v / p.β : NaN for v in sx[l]] for l in 1:L],
              laws_now = laws, balance = bal, rule_gap = pam_rule_change(rules, now, nq),
              lQT_gap = maximum(abs, sol.ccs.lQT_now .- sol.ccs.lQT), hist_check,
              max_x = pam_max_x(cells, nq), pad = gr.ccs.pad, nodes = [[length(r.x) for r in rules[l]] for l in 1:L],
              it, err, nflip, nx, ngl)
end

# -----------------------------------------------------------------------------
# 4. Helpers of the calibration's moments (calibration/spatial_moments.jl)
# -----------------------------------------------------------------------------
"""
    pam_cell_moments(gr::PamGrid) -> (; mx, vx)

The mean `mx[i, l]` and variance `vx[i, l]` of x = ln r under the rule of cell (l, i), `gr.ccs.cell[l][i]` (ability node
i, school location l), as Nz × L matrices: what the score moments of `ability_moments` need, since an n_q-point Gauss
rule matches the first 2n_q − 1 moments of its cell law.
"""
function pam_cell_moments(gr::PamGrid)
    (; Nz, L) = gr
    cell = gr.ccs.cell
    mx = [dot(cell[l][i].w, cell[l][i].x) for i in 1:Nz, l in 1:L]
    vx = [rule_sd(cell[l][i].x, cell[l][i].w)^2 for i in 1:Nz, l in 1:L]
    return (; mx, vx)
end

"""
    pam_pooled_grid(gr::PamGrid, wl, p) -> PamGrid

The grid `gr` with the location differences in the assignment removed, for `quality_value`: every cell (l, i) gets the
pooled rule of ability node i, the n_q-point Gauss rule (`gauss_from_moments` of the moments of orders 0..2n_q − 1) of the
mixture over the locations of the node's cell rules with the weights `wl` (the pupils by location, as `ccs_pooled_rule`
under random assignment), and its laws (`ccs_law` from the true-shock law `gr.ccs.base`). So a child of node i faces the
same law of x wherever she is schooled, and keeps the dependence of her teacher on her own ability. At ϱ = 0 every cell of
l carries the location's law, and the pooled rule is the random-assignment pooled rule of `ccs_pooled_rule` (up to the
histogram's discretisation). The nodes lie in the hull of the cells' nodes, so the pad covers them.
"""
function pam_pooled_grid(gr::PamGrid, wl, p::Params)
    (; Nz, L) = gr
    cell = gr.ccs.cell
    nq = gr.ccs.nq
    J  = 2 * nq - 1
    W  = sum(wl)
    pooled = map(1:Nz) do i
        m = zeros(J + 1)
        for l in 1:L, k in eachindex(cell[l][i].x)
            m .+= (wl[l] / W * cell[l][i].w[k]) .* cell[l][i].x[k] .^ (0:J)
        end
        x, w = gauss_from_moments(m, nq)
        (; x, w, laws = [ccs_law(gr.ccs.base, xk, p) for xk in x])
    end
    newcell = [[pooled[i] for i in 1:Nz] for _ in 1:L]
    return PamGrid(merge(getfield(gr, :nt), (; ccs = merge(gr.ccs, (; cell = newcell)))))
end
