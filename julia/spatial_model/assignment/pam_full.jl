# Full spatial model with assortative assignment of teachers to students within a location.
# ../spatial_continuous.jl under constant class size (`Params.ccs`, §3e) with one teacher per student and no CFR noise
# (`ccs_draws = 1`, `ccs_rho = 1`; the main model of notes/spatial_teachers_model_ccs.md and of the toys pam_toy.jl and
# pam_spatial.jl), with the random assignment of §3e replaced by a rank assignment within each location:
#   Classes are equal-sized within a location, N_l = S_l/n_T,l (S_l the students schooled in l, n_T,l the teachers who
#     work in l). ln q = ln Q̄_l + x with ln Q̄_l = β μ_l − σ ln N_l, μ_l = E[ln h_eff | teacher works in l], and
#     x = β (ln h_eff − μ_l) the deviation of the student's own teacher, exactly as under CCS.
#   A student's rank u_s in ability z among the students schooled in l (both genders pooled) and her teacher's rank u_t
#     in ln h_eff among the teachers working in l are linked by a Gaussian copula: with normal scores ζ = Φ⁻¹(u),
#     ζ_t = ϱ ζ_s + √(1−ϱ²) ξ, ξ ~ N(0, 1) independent of gender and of the student's shocks. ϱ = 0 is the random
#     assignment of §3e, ϱ = 1 positive assortative matching (PAM). Every teacher has N_l students for any ϱ.
#   Ties: ability lives on Nz Rouwenhorst nodes, so within node i the student's rank is uniform on the node's band
#     [U_{i−1,l}, U_{i,l}], U_{i,l} = Σ_{j ≤ i} Φ[j, l]/S_l (random tie-breaking). The law of x then depends on the cell
#     (l, z_i): R_{l,i}. Proposition 5 holds cell by cell (the draw is independent of (g, ϵ) given (z, l)), so the
#     nodes are solved once at Q̄_l and each cell integrates over its own rule. Parents take the assignment as given;
#     Λ(z, l′) picks up the rule of the child's cell through `child_Ef`.
#   Everything else (split, fertility shock, peers, taxes, the fte closure) is the CCS branch of `solve_ge`.
# Implementation: the model file is included unchanged (module `Model`). Grids are wrapped in `PamGrid`, which forwards
# every field to the ordinary CCS grid (built at the location-level teacher moments, so `gr.ccs.x/w/laws` are the
# location's random-assignment law) and carries the cell rules in `gr.ccs.cell[l][i]`; one new method of
# `choice_maps(hh, g, l, zi, gr::PamGrid)` hands every cell integral of the model its own rule. The teachers' law by
# workplace is a histogram of ln h_eff (`pam_teacher_hist`) whose quantile function is linear within each atom's rank
# interval (as in pam_spatial.jl's `qfun!`); the cell rules are the n_q-point Gauss rules of the cell laws it implies
# (`pam_cell_laws`). The outer fixed point (`solve_ge_pam`) adds the cell laws to the CCS state. Since 2026-11-18 these
# pieces (formerly sections 1–3 of this file) are the solver core pam_core.jl, included into `Model` after the model
# file, so that the calibration loads the same code (calibration/spatial_moments.jl includes it); this file keeps the
# moments, tests and experiments.
#
# Run from the repository root; the experiments are SLURM array tasks (pam_full.sh), each case writes its tables to
# pam_full_runs/, and `assemble` collects them in pam_full_output.txt:
#   sbatch --array=1-N julia/spatial_model/assignment/pam_full.sh        (N = length(CASES))
#   julia --project=julia julia/spatial_model/assignment/pam_full.jl <case | index | list | assemble>
# `include` it to use `solve_ge_pam`, `pam_moments` and `pam_tests` without running `main`.
#
# Functions: in pam_core.jl `PamGrid`, `pam_grids`, `pam_teacher_hist`, `pam_cell_laws`, `pam_cells_implied`,
# `solve_ge_pam`; here `pam_moments`, `pam_verify` (with `floor_share`), `pam_tests` (unit and identity checks); the cases are listed in
# `CASES`, and `assemble` adds the toy-nesting summary (`toy_summary`).
# Numerical bounds: student ranks are winsorised to [1e-6, 1 − 1e-6] (`rank_tol`), so an ability node with less than 1e-6
# of a location's students (the tail nodes from Nz = 21 on) is assigned the teacher at that bound; and for ϱ < 1 the rank
# quadrature (`ngr` nodes per histogram atom) has no breakpoints at the band edges, which is accurate at the default
# 1,601 atoms (ϱ = 0.99999 is within 1e-6 of ϱ = 1) but not on a coarse histogram as ϱ → 1: raise `ngr` there.
# The calibration (2026-11-18, calibration/runs/pam-20261118/LOG.md): `spatial_diagnose.jl --external ccs=1 --external
# pam=1` solves every point with `solve_ge_pam` at ϑ's ϱ (`--fix varrho=…` / `--free varrho`), and the moment code is
# PAM-aware (`pam_on`: `micro_sample` and `micro_sample_split` take each cell's draw laws, `ability_moments_pam` the cells'
# draws in the scores and in ρ_pc, `quality_value` pools the rules by ability node, the PAM keys `pam_*`); the per-key audit
# is in that log. Not supported under PAM: the location-level rule printouts of `report_ge` and `ccs_solution` (`x`, `w`,
# `sd`) are the random-assignment law of each location, not the cells' rules (those are in `sol.pam`); the calibration's
# other drivers (spatial_estimate.jl, spatial_screen.jl, spatial_uncertainty.jl) refuse `--external pam=1`, and
# spatial_counterfactual.jl and spatial_supply_audit.jl refuse constant class size and so PAM.

using Distributions, Printf, Statistics, LinearAlgebra, Random, Dierckx, TOML, Serialization

module Model
include(joinpath(@__DIR__, "..", "spatial_continuous.jl"))
include(joinpath(@__DIR__, "pam_core.jl"))     # the solver core (sections 1–3 until 2026-11-18): PamGrid, the cell laws, solve_ge_pam
end
using .Model: Params, with_params, check_params, build_grids, solve_household, location_probs, parent_probs,
              stationary_phi, aggregates, peer_log_input, fte_gap, ccs_teacher_moments, ccs_implied, ccs_rule_change,
              ccs_max_x, ccs_damp, ccs_start, ccs_regrid_warm, ccs_solution, ccs_law, gauss_from_moments,
              cap_infeasible, MixedMaps, ChoiceMaps, teach_wt_log, teach_wt, integrate_teach, integrate_nonteach,
              integrate_choice, over_draws, cell_branches, effective_h, sol_probs, workplace_probs, residence_probs,
              M_FLOOR, reldiff, fmtvec, fertile, verify_solution, argmax_mean, credential, rule_sd, solve_ge, stationary, report_ge, student_ability_moments,
              offdiag, compute_lambda, migration_probs,
              PamGrid, CellLaw, pam_rule, pam_histogram, pam_teacher_hist, pam_quantile, pam_cell_laws, pam_cells_implied,
              pam_balance, pam_max_x, pam_rule_change, solve_ge_pam

module Spatial
include(joinpath(@__DIR__, "pam_spatial.jl"))
end

const NORM = Normal()
const HERE = @__DIR__
const RUNS = joinpath(HERE, "pam_full_runs")


"""
    floor_share(sol; δ = C_FLOOR) -> Float64

The population share that chooses a location where its consumption is at the floor δ of `smooth_log` (the probability
mass of (node, location) pairs with C ≤ δ, integrated over the cells as every aggregate is): `verify_solution` fails
whenever such a pair exists at all, even when nobody chooses it. Location probabilities by residence = workplace; NaN
under the split.
"""
function floor_share(sol; δ = Model.C_FLOOR)
    (; hh, Φ, gr, p) = sol
    p.split && return NaN
    πT, πO = sol_probs(sol)
    (; Nz, L, nϵT, nXO) = gr
    num = den = 0.0
    for l in 1:L, zi in 1:Nz, g in 1:2
        mass = Φ[zi, l] / 2
        iszero(mass) && continue
        cm = Model.choice_maps(hh, g, l, zi, gr)
        fT = map(1:nϵT) do k
            C = Model.consumption(Model.teach_node(gr.ϵTgrid[k], zi, l, g, hh.Λ, p, gr), hh.sT[g, l, zi, k], hh.eT[g, l, zi, k], p)
            sum(πT[g, l, zi, k, lp] * (C[lp] <= δ) for lp in 1:L)
        end
        fO = map(1:nXO) do k
            C = Model.consumption(Model.nonteach_node(gr.XOgrid[k, g], zi, l, g, hh.Λ, p, gr), hh.sO[g, l, zi, k], hh.eO[g, l, zi, k], p)
            sum(πO[g, l, zi, k, lp] * (C[lp] <= δ) for lp in 1:L)
        end
        num += mass * sum(integrate_choice(fT, fO, cm, gr; k = 1))
        den += mass * sum(integrate_choice(ones(nϵT), ones(nXO), cm, gr))
    end
    return num / den
end

"""
    pam_verify(sol) -> Bool

`verify_solution` (consumption floor, taxes, the (e, s) fixed point, the location rules within the pad; its warnings are
kept) plus the cell rules within the pad, and the population share at the consumption floor (`floor_share`). Works on a
CCS solution too (location rules).
"""
function pam_verify(sol; io::IO = stdout)
    path, f = mktemp()
    ok = redirect_stdout(() -> verify_solution(sol), f)
    close(f)
    msgs = [strip(l) for l in readlines(path) if occursin("⚠", l)]
    rm(path; force = true)
    haspam = hasproperty(sol, :pam)
    xmax = haspam ? sol.pam.max_x : maximum(maximum(abs, x) for x in sol.gr.ccs.x)
    okc = xmax ≤ sol.gr.ccs.pad + 1e-12
    @printf(io, "  verify_solution %s; %s rules max |x| = %.4f ≤ pad %.2f: %s; population share choosing a location at the consumption floor %.1e\n",
            ok ? "passed" : "FAILED", haspam ? "cell" : "location", xmax, sol.gr.ccs.pad, okc ? "yes" : "NO", floor_share(sol))
    foreach(m -> println(io, "    ", m), msgs)
    return ok && okc
end

# -----------------------------------------------------------------------------
# 4. Moments
# -----------------------------------------------------------------------------
"Linear interpolation of v on the increasing nodes xg at x (flat beyond the ends)."
interp(xg, v, x) = x <= xg[1] ? v[1] : x >= xg[end] ? v[end] :
    (j = searchsortedlast(xg, x); v[j] + (v[j + 1] - v[j]) * (x - xg[j]) / (xg[j + 1] - xg[j]))

"""
    pam_moments(sol) -> NamedTuple

Moments of a PAM (or CCS) solution. By location l (vectors):
    S        share of the students schooled in l;  N  class size S_l/n_T,l;  t  tax rate
    shT      teachers working in l per adult living in l
    mT, sdT  mean and SD of ln h_eff among the teachers working in l;  zT  their mean ln z (ergodic-SD units, about the
             ergodic mean)
    zS, sdzS students' mean and SD of ln z by school location (same units)
    b        slope, across the ability nodes of l (weights Φ), of E[ln h_eff of one's teacher | z, l] in ln z
    mq, sdq  mean and SD of ln q = ln Q_l + x among the students of l
    stay     share of the young born in l who live in l as adults
By ability node (vectors over i): `dΛ` = Λ_L − Λ_1, `shL` the share of adults with that z living in L, `Ey` the
teacher's E[ln h_eff | z_i, l] (matrix Nz × L). Economy-wide: `nT` teacher share (teachers per student), `sort` = zS[L] −
zS[1], `corr_qz` the students' correlation of ln q with ln z, `sdh` the SD of ln h among adults and `rho_pc` the
parent–child correlation of ln h (through z and the parent's location; NaN with the fertility shock), and
`dΛ3`, `sh3` = `dΛ`, `shL` interpolated at ln z = −1, 0, +1 ergodic SD.
"""
function pam_moments(sol)
    (; hh, Φ, gr, p) = sol
    (; z, Nz, L) = gr
    πT, πO = sol_probs(sol)
    πTw = p.split ? workplace_probs(πT) : πT
    πTr, πOr = p.split ? (residence_probs(πT), residence_probs(πO)) : (πT, πO)
    lz = log.(z); erg = stationary(gr.Πz); mz = dot(erg, lz); sz = sqrt(dot(erg, (lz .- mz) .^ 2))
    ζ = (lz .- mz) ./ sz
    S = vec(sum(Φ; dims = 1))
    adults = [sum(Φ[zi, l] * sol.πbar[l, zi, r] for l in 1:L, zi in 1:Nz) for r in 1:L]
    nT = sol.ccs.nT
    # teachers' ability by workplace
    zT = zeros(L)
    for l in 1:L, zi in 1:Nz, g in 1:2
        mass = Φ[zi, l] / 2
        iszero(mass) && continue
        cm = Model.choice_maps(hh, g, l, zi, gr)
        for w in 1:L
            zT[w] += mass * integrate_teach(πTw[g, l, zi, :, w], cm, gr) * ζ[zi]
        end
    end
    zT ./= nT
    zS   = [dot(Φ[:, l], ζ) / S[l] for l in 1:L]
    sdzS = [sqrt(dot(Φ[:, l], (ζ .- zS[l]) .^ 2) / S[l]) for l in 1:L]
    # the cells' rules: E[x], Var(x) by (i, l), from the grid (ccs.cell under PAM, the location rule under CCS)
    cellrule(l, i) = hasproperty(gr.ccs, :cell) ? gr.ccs.cell[l][i] : (; x = gr.ccs.x[l], w = gr.ccs.w[l])
    mx = [dot(cellrule(l, i).w, cellrule(l, i).x) for i in 1:Nz, l in 1:L]
    vx = [rule_sd(cellrule(l, i).x, cellrule(l, i).w)^2 for i in 1:Nz, l in 1:L]
    μ  = sol.ccs.μ
    Ey = [μ[l] + (p.β > 0 ? mx[i, l] / p.β : 0.0) for i in 1:Nz, l in 1:L]
    b  = [(m = dot(Φ[:, l], Ey[:, l]) / S[l]; zl = dot(Φ[:, l], lz) / S[l];
           dot(Φ[:, l], (Ey[:, l] .- m) .* (lz .- zl)) / dot(Φ[:, l], (lz .- zl) .^ 2)) for l in 1:L]
    lQ = log.(gr.Q)
    mq  = [dot(Φ[:, l], lQ[l] .+ mx[:, l]) / S[l] for l in 1:L]
    sdq = [sqrt(max(dot(Φ[:, l], vx[:, l] .+ (lQ[l] .+ mx[:, l]) .^ 2) / S[l] - mq[l]^2, 0.0)) for l in 1:L]
    Eq  = dot(S, mq) / sum(S); Ez = sum(Φ' * lz) / sum(S)
    covqz = sum(Φ[i, l] * (lQ[l] + mx[i, l]) * lz[i] for i in 1:Nz, l in 1:L) / sum(S) - Eq * Ez
    varq  = sum(Φ[i, l] * (vx[i, l] + (lQ[l] + mx[i, l])^2) for i in 1:Nz, l in 1:L) / sum(S) - Eq^2
    varz  = sum(Φ[i, l] * lz[i]^2 for i in 1:Nz, l in 1:L) / sum(S) - Ez^2
    dΛ  = hh.Λ[:, L] .- hh.Λ[:, 1]
    shL = [sum(Φ[i, l] * sol.πbar[l, i, L] for l in 1:L) / sum(Φ[i, :]) for i in 1:Nz]
    stay = [dot(Φ[:, l], sol.πbar[l, :, l]) / S[l] for l in 1:L]
    lh = pam_lnh(sol, πTr, πOr)
    return (; S = S ./ sum(S), N = sol.ccs.N, t = sol.t, shT = nT ./ adults, mT = μ,
              sdT = [sqrt(max(c[3], 0.0)) for c in sol.ccs.c_now], zT, zS, sdzS, b, mq, sdq, stay,
              nT = sum(nT) / sum(S), sort = zS[L] - zS[1], corr_qz = covqz / sqrt(max(varq * varz, 1e-300)),
              sdh = lh.sdh, rho_pc = lh.rho_pc, dΛ, shL, Ey, mx, vx,
              dΛ3 = ntuple(k -> interp(ζ, dΛ, k - 2.0), 3), sh3 = ntuple(k -> interp(ζ, shL, k - 2.0), 3), ζ, sz)
end

"""
    pam_lnh(sol, πT, πO) -> (; sdh, rho_pc)

SD of ln h among adults (teachers h_T, non-teachers h_O = capO/(e^{ρc d} Θ_{i*}), E over Θ_{i*} given X̃_O* under each
draw's law) and the parent–child correlation of ln h: the child is schooled where the parent lives, draws z′ from Πz
and her own teacher from the rule of (l′, z′), independently of the parent's h given (z, l′). `πT`, `πO` are the
residence probabilities. NaN for ρ_pc with the fertility shock (children follow the parents' probabilities).
"""
function pam_lnh(sol, πT, πO)
    (; hh, Φ, gr, p) = sol
    (; Nz, L, nXO) = gr
    E1 = zeros(Nz, L); E2 = zeros(Nz, L); W = zeros(Nz, L)        # by birth cell: mass-weighted ∫ ln h, (ln h)², mass
    D1 = zeros(L, Nz, L)                                           # ∫ ln h by (birth l, z, residence r)
    for l in 1:L, zi in 1:Nz, g in 1:2
        mass = Φ[zi, l] / 2
        iszero(mass) && continue
        cm  = Model.choice_maps(hh, g, l, zi, gr)
        lhT = log.(hh.hT[g, l, zi, :]); lc = log.(hh.capO[g, l, zi, :])
        maps, ws = cm isa MixedMaps ? (cm.maps, cm.w) : ([cm], [1.0])
        # E[ln Θ_{i*} | X̃_O*] and E[(ln Θ_{i*})² | X̃_O*] under each draw's law (h_O = capO/Θ_{i*}; no credential: no college)
        e1 = [[argmax_mean(identity, m.gr, g, m.gr.XOgrid[k, g]) for k in 1:nXO] for m in maps]
        e2 = [[argmax_mean(v -> v^2, m.gr, g, m.gr.XOgrid[k, g]) for k in 1:nXO] for m in maps]
        for r in 1:L
            πTv, πOv = πT[g, l, zi, :, r], πO[g, l, zi, :, r]
            mT, mO = integrate_choice(πTv, πOv, cm, gr)
            s1T, s2T = integrate_teach(πTv .* lhT, cm, gr), integrate_teach(πTv .* lhT .^ 2, cm, gr)
            s1O = sum(ws[k] * integrate_nonteach(πOv .* (lc .- e1[k]), maps[k], maps[k].gr) for k in eachindex(ws))
            s2O = sum(ws[k] * integrate_nonteach(πOv .* (lc .^ 2 .- 2 .* lc .* e1[k] .+ e2[k]), maps[k], maps[k].gr) for k in eachindex(ws))
            W[zi, l] += mass * (mT + mO); E1[zi, l] += mass * (s1T + s1O); E2[zi, l] += mass * (s2T + s2O)
            D1[l, zi, r] += mass * (s1T + s1O)
        end
    end
    Eh = sum(E1) / sum(W); sdh = sqrt(max(sum(E2) / sum(W) - Eh^2, 0.0))
    fertile(p) && return (; sdh, rho_pc = NaN)
    g_ = E1 ./ W                                                    # E[ln h | z, schooled in l]
    Ec = gr.Πz * g_                                                 # Ec[zi, r]: the child's, parent z_i, child in r
    cov = sum(D1[l, zi, r] * Ec[zi, r] for l in 1:L, zi in 1:Nz, r in 1:L) / sum(W) - Eh^2
    return (; sdh, rho_pc = cov / sdh^2)
end

# -----------------------------------------------------------------------------
# 5. Output helpers
# -----------------------------------------------------------------------------
const HEADER = "loc | share     N     tax   T/adult  E lnhT  sd lnhT  z̄_T(sd) | z̄_S(sd) sd z_S  slope b  E ln q  sd ln q |  stay |" *
               "  T share  sort(sd) corr(q,z)  sd ln h   ρ_pc | Λ_L-Λ_1 at z = -1, 0, +1 sd | share in L at same"

"Rows of `pam_moments` by location, labelled `lab` (economy-wide columns on the first row), as pam_spatial.jl's `report`."
function report_rows(io::IO, lab, m)
    for l in eachindex(m.S)
        @printf(io, "%s  %d | %.4f %5.2f  %.4f  %.4f  %+.4f  %.4f  %+.3f | %+.4f  %.3f  %6.3f  %+.4f  %.4f | %.3f |",
                l == 1 ? lab : " "^length(lab), l, m.S[l], m.N[l], m.t[l], m.shT[l], m.mT[l], m.sdT[l], m.zT[l],
                m.zS[l], m.sdzS[l], m.b[l], m.mq[l], m.sdq[l], m.stay[l])
        l == 1 && @printf(io, "  %.4f  %+.4f  %+.4f  %.4f  %.4f | %+.5f %+.5f %+.5f | %.4f %.4f %.4f",
                          m.nT, m.sort, m.corr_qz, m.sdh, m.rho_pc, m.dΛ3..., m.sh3...)
        println(io)
    end
end

"By-node table: Λ_L − Λ_1, the share living in L, the teacher's E[ln h_eff | z, l] and SD of x, by ability node."
function node_rows(io::IO, lab, sol, m)
    L = length(m.S)
    for i in eachindex(m.ζ)
        @printf(io, "%s  z %+.2f sd | Λ_L-Λ_1 %+.5f  share in L %.4f | E[ln h_eff of teacher | z, l] %s | SD(x | z, l) %s\n",
                lab, m.ζ[i], m.dΛ[i], m.shL[i], fmtvec(m.Ey[i, :]), fmtvec(sqrt.(max.(m.vx[i, :], 0.0))))
    end
end

"One-line convergence and verification summary of a PAM solution."
function conv_line(io::IO, sol; ccs_only = false)
    if ccs_only || !hasproperty(sol, :pam)
        @printf(io, "    converged %s; ln Q̄ − implied %.1e\n", sol.converged, maximum(abs, sol.ccs.lQT_now .- sol.ccs.lQT))
        return
    end
    P = sol.pam
    bal = [b === nothing ? "-" : @sprintf("mean %+.1e var %+.1e (P-weights %+.1e/%+.1e)", b.mean, b.var_rel, b.mean_P, b.var_rel_P)
           for b in P.balance]
    hc = [h === nothing ? "-" : @sprintf("mass %+.1e mean %+.1e var(pairs) %+.1e var(hist) %+.1e", h.mass, h.mean, h.var_pairs, h.var_hist)
          for h in P.hist_check]
    @printf(io, "    converged %s in %d its (err %.1e, order flips %d); gaps at the solution: cell rules %.1e, ln Q̄ %.1e; pad %.2f, max|x| %.3f; nodes/cell %s\n",
            sol.converged, P.it, P.err, P.nflip, P.rule_gap, P.lQT_gap, P.pad, P.max_x, join(unique(vcat(P.nodes...)), ","))
    for l in eachindex(bal)
        @printf(io, "    loc %d balance: %s;  histogram vs ccs_teacher_moments: %s\n", l, bal[l], hc[l])
    end
end

"Write the text `s` to the case file `name` in pam_full_runs/ and to stdout."
function save_case(name, s)
    mkpath(RUNS)
    open(joinpath(RUNS, name * ".txt"), "w") do f
        write(f, s)
    end
    print(s); flush(stdout)
end

"Max relative deviation over the aggregates of two solutions: M, t, ln Q̄ (abs), N, SD(ln r) (location), Φ, Λ (abs)."
function sol_dev(a, b)
    d = (; M = reldiff(a.M, b.M), t = maximum(abs, a.t .- b.t), lQT = maximum(abs, a.ccs.lQT .- b.ccs.lQT),
           N = reldiff(a.ccs.N, b.ccs.N), sd = maximum(abs, a.ccs.sd .- b.ccs.sd), Φ = maximum(abs, a.Φ .- b.Φ),
           Λ = maximum(abs, a.hh.Λ .- b.hh.Λ))
    return d
end

fmtdev(d) = @sprintf("M %.1e  t %.1e  ln Q̄ %.1e  N %.1e  SD(ln r) %.1e  Φ %.1e  Λ %.1e", d.M, d.t, d.lQT, d.N, d.sd, d.Φ, d.Λ)

# -----------------------------------------------------------------------------
# 6. Tests
# -----------------------------------------------------------------------------
"""
    test_rules_mc(io; n = 4_000_000, seed = 20261118) -> Bool

The cell laws of `pam_cell_laws` against a brute-force Monte Carlo of the assignment, for a made-up discrete student
distribution (6 nodes, uneven masses) and a made-up teacher histogram (a skewed two-component mixture binned by
`pam_histogram`): students draw a node, a rank uniform in its band, a teacher rank from the copula, and the teacher's
y = Q(rank). Compares each cell's mean and SD of x, and the Gauss rule's, at ϱ ∈ {0, 0.5, 0.9, 1}.
"""
function test_rules_mc(io::IO; n = 4_000_000, seed = 20261118, β = 0.3)
    rng = MersenneTwister(seed)
    Φl = [0.04, 0.16, 0.30, 0.26, 0.17, 0.07]
    vals = vcat(randn(rng, 200_000) .* 0.25, 0.6 .+ randn(rng, 60_000) .* 0.15)
    H = pam_histogram(vals, ones(length(vals)); nx = 401)
    U = cumsum(Φl); U[end] = 1.0; Ulo = vcat(0.0, U[1:end-1])
    ok = true
    println(io, "  (3) cell laws vs Monte Carlo ($(n) students, 6 nodes, β = $β): max |Δ mean|, max |Δ SD| of x over cells (MC SE in brackets)")
    for ϱ in (0.0, 0.5, 0.9, 1.0)
        laws = pam_cell_laws(H, Φl, ϱ, β, 6)
        s1 = zeros(6); s2 = zeros(6); cnt = zeros(6)
        s = sqrt(max(1 - ϱ^2, 0.0))
        for _ in 1:n
            i = searchsortedfirst(U, rand(rng)); i = min(i, 6)
            us = Ulo[i] + (U[i] - Ulo[i]) * rand(rng)
            ζt = ϱ * quantile(NORM, clamp(us, 1e-300, 1 - 1e-16)) + s * randn(rng)
            x  = β * (pam_quantile(H, cdf(NORM, ζt)) - H.ybar)
            s1[i] += x; s2[i] += x^2; cnt[i] += 1
        end
        mmc = s1 ./ cnt; sdmc = sqrt.(s2 ./ cnt .- mmc .^ 2)
        dm = maximum(abs, [laws[i].m for i in 1:6] .- mmc); ds = maximum(abs, [sqrt(laws[i].c[3]) for i in 1:6] .- sdmc)
        se = maximum(sdmc ./ sqrt.(cnt))
        rules = [pam_rule(CellLaw((e.m, e.c)), 3) for e in laws]
        dr = maximum(abs, [dot(r.w, r.x) - e.m for (r, e) in zip(rules, laws)])
        dsr = maximum(abs, [rule_sd(r.x, r.w) - sqrt(e.c[3]) for (r, e) in zip(rules, laws)])
        pass = dm < 5se && ds < 5se
        ok &= pass
        @printf(io, "      ϱ %.1f  Δmean %.1e  ΔSD %.1e  [SE %.1e]  %s;  3-node rule vs law: mean %.1e, SD %.1e;  cell means %s\n",
                ϱ, dm, ds, se, pass ? "PASS" : "FAIL", dr, dsr, fmtvec([e.m for e in laws]))
    end
    # balance of the same construction: the student-weighted mixture returns the teachers' law
    for ϱ in (0.0, 0.5, 1.0)
        bl = pam_balance(pam_cell_laws(H, Φl, ϱ, β, 6), Φl, H, β)
        @printf(io, "      balance ϱ %.1f: mixture mean of x %+.1e, second moment / β²Var(y) − 1 %+.1e (kernel-mass weights: %+.1e, %+.1e)\n",
                ϱ, bl.mean, bl.var_rel, bl.mean_P, bl.var_rel_P)
    end
    # a node with no students, and an (almost) empty tail node
    laws = pam_cell_laws(H, [0.3, 0.0, 0.4, 0.3 - 1e-12, 1e-12], 1.0, β, 6)
    @printf(io, "      empty node (ϱ = 1): x = %+.4f (the teacher at rank 0.3: %+.4f); tail node of mass 1e-12: mean x %+.4f (rank winsorised at 1 − 1e-6: %+.4f)\n",
            laws[2].m, β * (pam_quantile(H, 0.3) - H.ybar), laws[5].m, β * (pam_quantile(H, 1 - 1e-6) - H.ybar))
    return ok
end

"""
    test_identity(io; Nz, n) -> Bool

The wrapper is inert: a `PamGrid` whose every cell carries its location's rule reproduces the CCS grid bit for bit
in the household block, Φ, the aggregates, the teacher moments and Λ. And `pam_cell_laws` at ϱ = 0 gives every cell
the same law.
"""
function test_identity(io::IO; Nz = 3, n = 20)
    p = Params(; ccs = true)
    c = [[1.0, 0.0, v, 0.0, 3v^2, 0.0, 15v^3] for v in (0.04, 0.03)]      # normal teachers, SD 0.2 and 0.17
    kw = (; H̃T = [0.2, 0.25], M = [0.8, 1.2], t = [0.05, 0.06], la = zeros(2), Nz, nϵT = n, nXO = n, q_lo = 1e-5, q_hi = 1 - 1e-6)
    g0 = build_grids(p; kw..., ccs = (; lQT = [-1.0, -0.95], c), pad = 0.3)
    cell = [[(; x = g0.ccs.x[l], w = g0.ccs.w[l], laws = g0.ccs.laws[l]) for _ in 1:Nz] for l in 1:2]
    pg = PamGrid(merge(g0, (; ccs = merge(g0.ccs, (; cell, ϱ = 0.0)))))
    h0 = solve_household(p, g0; tol = 1e-8); h1 = solve_household(p, pg; tol = 1e-8)
    same(a, b) = all(k -> getfield(a, k) == getfield(b, k), (:eT, :sT, :WT, :hT, :eO, :sO, :WO, :capO, :Λ))
    a0 = location_probs(h0, p, g0); a1 = location_probs(h1, p, pg)
    Φ0, _ = stationary_phi(a0..., h0, p, g0); Φ1, _ = stationary_phi(a1..., h1, p, pg)
    A0 = aggregates(Φ0, a0..., h0, p, g0); A1 = aggregates(Φ1, a1..., h1, p, pg)
    T0 = ccs_teacher_moments(Φ0, a0..., h0, p, g0); T1 = ccs_teacher_moments(Φ1, a1..., h1, p, pg)
    ok = same(h0, h1) && a0 == a1 && Φ0 == Φ1 && A0 == A1 && T0.n == T1.n && T0.c == T1.c && compute_lambda(h0, p, g0) == compute_lambda(h1, p, pg)
    # the histogram of a CCS grid's teachers against its moments (the measure ccs_teacher_moments integrates)
    devs = map((3, 6, 12)) do ngl
        H = pam_teacher_hist(Φ0, a0..., h0, p, g0; nx = 3201, ngl)
        maximum(abs, [H[l].mass / T0.n[l] - 1 for l in 1:2]), maximum(abs, [H[l].mean_pairs - T0.μ[l] for l in 1:2]),
        maximum(abs, [H[l].var_pairs / T0.c[l][3] - 1 for l in 1:2])
    end
    # the same measure by the model's own quadgk pass (`teacher_moment_pass`, linear π as here): raw moments 0..2 about 0
    raw = [zeros(3) for _ in 1:2]
    for l in 1:2, zi in 1:Nz, g in 1:2
        cm = Model.choice_maps(h0, g, l, zi, g0)
        lh = log.(h0.hT[g, l, zi, :]); slh = Spline1D(g0.lϵT, lh)
        for w in 1:2
            πv = a0[1][g, l, zi, :, w]
            sπ = Spline1D(g0.lϵT, πv; k = 1)
            raw[w] .+= Φ0[zi, l] / 2 .* over_draws((cmk, law, _) -> Model.teacher_moment_pass(cmk, law, slh, sπ, lh, πv, 0.0, 2), cm, g0)
        end
    end
    devp = map((3, 6, 12)) do ngl
        H = pam_teacher_hist(Φ0, a0..., h0, p, g0; nx = 3201, ngl)
        maximum(abs, [H[l].mass / raw[l][1] - 1 for l in 1:2]), maximum(abs, [H[l].mean_pairs - raw[l][2] / raw[l][1] for l in 1:2]),
        maximum(abs, [H[l].var_pairs / (raw[l][3] / raw[l][1] - (raw[l][2] / raw[l][1])^2) - 1 for l in 1:2])
    end
    H = pam_teacher_hist(Φ0, a0..., h0, p, g0; nx = 1601)
    laws = pam_cell_laws(H[1], Φ0[:, 1], 0.0, p.β, 6)
    same0 = maximum(abs, [laws[i].m - laws[1].m for i in 2:Nz]) + maximum(abs, [maximum(abs, laws[i].c .- laws[1].c) for i in 2:Nz])
    @printf(io, "  (1a) PamGrid with the location rule in every cell = CCS grid, bit for bit (household, π, Φ, aggregates, teacher moments, Λ): %s\n",
            ok ? "PASS" : "FAIL")
    for (k, ngl) in enumerate((3, 6, 12))
        @printf(io, "  (1b) teacher histogram pairs (ngl = %2d) vs ccs_teacher_moments (n, μ: cubic π) %.1e, %.1e, %.1e; vs its quadgk pass (linear π, same measure) %.1e, %.1e, %.1e (mass rel, mean abs, variance rel)\n",
                ngl, devs[k]..., devp[k]...)
    end
    @printf(io, "  (1c) ϱ = 0: every cell gets the same law (max dev %.1e)\n", same0)
    return ok && same0 < 1e-12
end

"`pam_tests()`: the unit and identity checks (seconds to a minute; no GE solve)."
function pam_tests(io::IO = stdout)
    println(io, "Unit and identity checks")
    a = test_identity(io)
    b = test_rules_mc(io)
    @printf(io, "  => %s\n", a && b ? "all PASS" : "FAIL")
    return a && b
end

# -----------------------------------------------------------------------------
# 7. Experiments (the cases of pam_full.sh)
# -----------------------------------------------------------------------------
"The toy's economy (pam_spatial.jl) in the full model: two occupations, no wedges, utility moving cost, log warm glow."
toy_params(κ, β; nq = 5) = Params(2, 2; κ_base = κ[1], κ_other = κ[2], B_base = 0.0, B_other = 0.1, τmove_off = 0.20,
                                  mcost_off = 0.0, τω_other = 0.0, ψ = 1.0, href = 1.0, Cbar = 1.0, λ = 0.70, μ = 1.0,
                                  β, ccs = true, ccs_nq = nq)

"The toy's κ (`calib_κ`: a 7% teacher share at ϱ = 0) at β, and the toy's moments at ϱ ∈ ϱs."
function toy_reference(β; ϱs = (0.0, 1.0))
    base = Spatial.with(Spatial.SP(); β)
    c = Spatial.calib_κ(base)
    κ = c .* base.κ
    return κ, Dict(ϱ => Spatial.moments(Spatial.solve(Spatial.with(base; κ, ϱ))) for ϱ in ϱs)
end

"The toy's moments in the layout of `report_rows` (columns the toy does not have: NaN)."
toy_as_rows(m) = (; S = m.S, N = m.N, t = m.t, shT = m.shT, mT = m.mT, sdT = m.sdT, zT = m.zT, zS = m.zS, sdzS = m.sdzS,
                    b = m.b, mq = m.mq, sdq = m.sdq, stay = m.stay, nT = m.nT, sort = m.zS[end] - m.zS[1],
                    corr_qz = NaN, sdh = m.sdh, rho_pc = m.rho_pc, dΛ3 = m.dΛ, sh3 = m.sh)

"Case `toy:<β>:<Nz>`: the full model at the toy's economy and κ, ϱ = 0 and 1 (the toy itself at Nz = 0)."
function case_toy(β, Nz)
    io = IOBuffer()
    κ, ref = toy_reference(β)
    @printf(io, "\n[toy nesting] β = %.2f, κ = (%.5f, %.5f) (pam_spatial.jl's calib_κ: 7%% teachers at ϱ = 0)\n", β, κ...)
    if Nz == 0
        for ϱ in (0.0, 1.0)
            report_rows(io, @sprintf("  toy  β %.2f ϱ %.0f   ", β, ϱ), toy_as_rows(ref[ϱ]))
        end
        save_key(β, 0, Dict(ϱ => toy_key(toy_as_rows(ref[ϱ])) for ϱ in (0.0, 1.0)))
        return String(take!(io))
    end
    p = toy_params(κ, β)
    kw = (; Nz, nϵT = 64, nXO = 64, damping = 0.5, tol = 1e-7, maxit = 400, hh_tol = 1e-9, verbose = true)
    s0 = solve_ge_pam(p; ϱ = 0.0, kw...)
    s1 = solve_ge_pam(p; ϱ = 1.0, kw..., init = s0)
    keep = Dict{Float64, Any}()
    for (ϱ, s) in ((0.0, s0), (1.0, s1))
        m = pam_moments(s)
        report_rows(io, @sprintf("  full β %.2f ϱ %.0f Nz%2d", β, ϱ, Nz), m)
        conv_line(io, s); pam_verify(s; io)
        keep[ϱ] = toy_key(m)
    end
    save_key(β, Nz, keep)
    return String(take!(io))
end

"The numbers of the toy-nesting summary (`assemble`) from moments in the layout of `report_rows`."
toy_key(m) = (; S1 = m.S[1], N = m.N, nT = m.nT, mT = m.mT, sdT = m.sdT, zT = m.zT, zS = m.zS, b = m.b, dΛ = m.dΛ3,
                sh = m.sh3, sdh = m.sdh, rho_pc = m.rho_pc)

save_key(β, Nz, keep) = (mkpath(RUNS); serialize(joinpath(RUNS, @sprintf("toykey_%.2f_%d.jls", β, Nz)), keep))

"The toy-nesting summary: the toy (Nz = 0) and the full model at each Nz, by β and ϱ, from the saved keys."
function toy_summary(io::IO)
    println(io, "\nToy nesting summary (rows: pam_spatial.jl's toy, 121-point ln z grid; the full model at Nz Rouwenhorst nodes)")
    println(io, "   β    ϱ   model  | share 1    N_1    N_2   T share | E lnhT_1 E lnhT_2 sd lnhT_1 sd lnhT_2 | z̄_S(1)  z̄_S(2)  slope b_1 b_2 |" *
                " Λ_2-Λ_1 at z = -1, 0, +1 sd    | share in 2 at same     |  sd ln h   ρ_pc")
    for β in (0.15, 0.30), ϱ in (0.0, 1.0), Nz in (0, 5, 9, 21, 41)
        path = joinpath(RUNS, @sprintf("toykey_%.2f_%d.jls", β, Nz))
        isfile(path) || continue
        k = deserialize(path)[ϱ]
        @printf(io, "  %.2f  %.0f  %-6s | %.4f  %6.2f %6.2f  %.4f | %+.4f %+.4f  %.4f   %.4f  | %+.4f %+.4f  %.3f %.3f | %+.5f %+.5f %+.5f | %.4f %.4f %.4f | %.4f  %.4f\n",
                β, ϱ, Nz == 0 ? "toy" : "Nz $Nz", k.S1, k.N..., k.nT, k.mT..., k.sdT..., k.zS..., k.b..., k.dΛ..., k.sh..., k.sdh, k.rho_pc)
    end
end

"Case `inert`: CCS (`solve_ge`) against PAM at ϱ = 0 at Params(; ccs = true), with the histogram and quadrature refined."
function case_inert()
    io = IOBuffer()
    p = Params(; ccs = true)
    kw = (; Nz = 5, nϵT = 48, nXO = 48, damping = 0.5, tol = 1e-10, maxit = 600, hh_tol = 1e-10, verbose = true)
    sc = solve_ge(p; kw..., ccs_pad = 0.4)
    println(io, "\n[inertness] Params(; ccs = true), Nz = 5, nϵT = nXO = 48, pad 0.40, tol 1e-10: solve_ge (CCS) vs solve_ge_pam at ϱ = 0")
    @printf(io, "  CCS: converged %s, N = %s, ln Q̄ = %s, SD(ln r) = %s, t = %s\n", sc.converged, fmtvec(sc.ccs.N),
            fmtvec(sc.ccs.lQT), fmtvec(sc.ccs.sd), fmtvec(sc.t))
    pam_verify(sc; io)
    for (nx, ngl) in ((201, 3), (801, 6), (3201, 12))
        sp = solve_ge_pam(p; ϱ = 0.0, kw..., ccs_pad = 0.4, init = sc, nx, ngl)
        @printf(io, "  PAM ϱ = 0, histogram nx = %4d, ngl = %2d: %s\n", nx, ngl, fmtdev(sol_dev(sp, sc)))
        @printf(io, "      cell SD(x) − location SD(ln r): (%s);  ", join((@sprintf("%+.1e", sp.pam.sx[l][1] - sc.ccs.sd[l]) for l in 1:2), ", "))
        conv_line(io, sp)
    end
    # a cold start reaches the same point
    sp = solve_ge_pam(p; ϱ = 0.0, kw..., ccs_pad = 0.4)
    @printf(io, "  PAM ϱ = 0 from a cold start (defaults nx = 1601, ngl = 6): %s\n", fmtdev(sol_dev(sp, sc)))
    conv_line(io, sp)
    return String(take!(io))
end

"Case `base:<Nz>`: Params(; ccs = true) at ϱ = 0, 0.5, 1 (each warm-started from the previous)."
function case_base(Nz)
    io = IOBuffer()
    p = Params(; ccs = true)
    kw = (; Nz, nϵT = 64, nXO = 64, damping = 0.5, tol = 1e-7, maxit = 600, hh_tol = 1e-8, verbose = true)
    @printf(io, "\n[bundled baseline with constant class size] Params(; ccs = true), Nz = %d, nϵT = nXO = 64, n_q = %d\n", Nz, p.ccs_nq)
    prev = nothing; sols = Dict{Float64, Any}()
    for ϱ in (0.0, 0.5, 1.0)
        prev = solve_ge_pam(p; ϱ, kw..., init = prev)
        sols[ϱ] = prev
    end
    for ϱ in (0.0, 0.5, 1.0)
        report_rows(io, @sprintf("  ϱ %.1f Nz%2d", ϱ, Nz), pam_moments(sols[ϱ]))
    end
    for ϱ in (0.0, 0.5, 1.0)
        @printf(io, "  ϱ %.1f:", ϱ); conv_line(io, sols[ϱ]); pam_verify(sols[ϱ]; io)
    end
    for ϱ in (0.0, 1.0)
        node_rows(io, @sprintf("    ϱ %.1f", ϱ), sols[ϱ], pam_moments(sols[ϱ]))
    end
    return String(take!(io))
end

"""
The calibrated simple-CCS point (calibration/runs/exp-ccs/refit/ccs1_psi0: `--external ccs=1 --external ccs_draws=1` at
its ϑ, the frozen reference levels), as `Params`, with the calibration's solver settings. Loads the calibration code into
`Model` on first use.
"""
function calibrated_point()
    cdir = joinpath(HERE, "..", "calibration")
    isdefined(Model, :theta_to_params) || Base.include(Model, joinpath(cdir, "spatial_calibrate.jl"))
    return Base.invokelatest(load_calibrated, cdir)        # compiled after the calibration code is loaded
end

function load_calibrated(cdir)
    d = TOML.parsefile(joinpath(cdir, "runs", "exp-ccs", "refit", "ccs1_psi0", "theta.toml"))
    θ = Float64.(d["theta"])
    # a leading part of THETA_NAMES (the file predates ϑ's 29th entry ϱ, 2026-11-18), padded with the extensions off
    names = Symbol.(d["theta_names"])
    names == collect(Model.THETA_NAMES[1:length(names)]) || error("theta.toml names differ from THETA_NAMES")
    θ = Model.pad_theta(θ)
    ref  = Model.load_reference()
    base = Model.calibration_base(ref; ccs = 1, ccs_draws = 1)
    return Model.theta_to_params(θ, base), Model.SOLVER, θ
end

"Case `calib:<Nz>`: the calibrated CCS point, not refitted: `solve_ge` (CCS) and PAM at ϱ = 0 and 1."
function case_calib(Nz)
    io = IOBuffer()
    p, solver, θ = calibrated_point()
    kw = (; Nz, nϵT = solver.nϵT, nXO = solver.nXO, damping = solver.damping, tol = solver.tol, maxit = 400,
            hh_tol = solver.hh_tol, hh_maxit = solver.hh_maxit, verbose = true)
    @printf(io, "\n[calibrated point] runs/exp-ccs/refit/ccs1_psi0 (ccs = 1, K_d = 1), not refitted; Nz = %d, nϵT = nXO = %d, damping %.2f, tol %.0e; β = %.4f, γ = %.4f, λ = %.4f, I = %d\n",
            Nz, solver.nϵT, solver.damping, solver.tol, p.β, p.γ, p.λ, length(p.A))
    sc = solve_ge(p; kw..., ccs_pad = 0.6)
    @printf(io, "  solve_ge (CCS, pad 0.6): converged %s, N = %s, SD(ln q | l) = %s, t = %s, M = %s\n", sc.converged,
            fmtvec(sc.ccs.N), fmtvec(sc.ccs.sd), fmtvec(sc.t), fmtvec(sc.M))
    s0 = solve_ge_pam(p; ϱ = 0.0, kw..., init = sc, ccs_pad = 0.6)
    pam_verify(sc; io)
    @printf(io, "  PAM ϱ = 0 vs CCS: %s\n", fmtdev(sol_dev(s0, sc)))
    s1 = solve_ge_pam(p; ϱ = 1.0, kw..., init = s0, ccs_pad = :auto, pad_start = 0.6)
    report_rows(io, @sprintf("  CCS     Nz%2d", Nz), pam_moments(sc))
    for (ϱ, s) in ((0.0, s0), (1.0, s1))
        report_rows(io, @sprintf("  ϱ %.1f   Nz%2d", ϱ, Nz), pam_moments(s))
    end
    for (ϱ, s) in ((0.0, s0), (1.0, s1))
        @printf(io, "  ϱ %.1f:", ϱ); conv_line(io, s); pam_verify(s; io)
    end
    for (ϱ, s) in ((0.0, s0), (1.0, s1))
        node_rows(io, @sprintf("    ϱ %.1f", ϱ), s, pam_moments(s))
    end
    return String(take!(io))
end

"Case `smoke`: the extensions the solver copies from `solve_ge` (split with the fte closure, fertility shock, peers) on small grids."
function case_smoke()
    io = IOBuffer()
    println(io, "\n[smoke] extensions on small grids (Nz = 3, nϵT = nXO = 24): split + fte closure, fertility shock, peers; ϱ = 1")
    kw = (; Nz = 3, nϵT = 24, nXO = 24, damping = 0.5, tol = 1e-6, maxit = 400, hh_tol = 1e-8, verbose = true)
    cases = (("split + τk + fte_rule = 0", Params(2, 2; split = true, τk = 0.03, σw = 0.15, fte_rule = 0.0, ccs = true)),
             ("fertility pkid = 0.8", Params(; pkid = 0.8, ccs = true)),
             ("peers ψa = 0.3", Params(; ψa = 0.3, ccs = true)))
    for (lab, p) in cases
        s = solve_ge_pam(p; ϱ = 1.0, kw...)
        m = pam_moments(s)
        @printf(io, "  %-26s converged %s, N = %s, sort %+.4f, slope b %s%s\n", lab, s.converged, fmtvec(s.ccs.N), m.sort,
                fmtvec(m.b), p.split ? @sprintf(", FTE gap %.2e (rule %.2f), b_T %.4f", fte_gap(s.Φ, sol_probs(s)..., s.hh, s.p, s.gr), p.fte_rule, s.p.BT[2]) : "")
        conv_line(io, s); pam_verify(s; io)
        # the model's reporting functions on a PAM solution (their cell integrals go through the cell rules)
        sa = student_ability_moments(s)
        rep = try
            redirect_stdout(() -> report_ge(s), devnull); "runs"
        catch e
            "FAILS: " * sprint(showerror, e)
        end
        @printf(io, "    student_ability_moments: mean z by birth location %s, teach share %s; report_ge %s\n",
                fmtvec(sa.mean_z), fmtvec(sa.teach_share), rep)
    end
    return String(take!(io))
end

"The cases of pam_full.sh, in the order of the array index and of pam_full_output.txt."
const CASES = ["tests", "inert", "smoke",
               "toy:0.15:0", "toy:0.15:5", "toy:0.15:9", "toy:0.15:21", "toy:0.15:41",
               "toy:0.30:0", "toy:0.30:5", "toy:0.30:9", "toy:0.30:21", "toy:0.30:41",
               "base:5", "base:9", "base:21", "calib:5", "calib:9"]

case_file(c) = replace(c, ":" => "_")

function run_case(c)
    parts = split(c, ':')
    s = parts[1] == "tests" ? (io = IOBuffer(); pam_tests(io); String(take!(io))) :
        parts[1] == "inert" ? case_inert() :
        parts[1] == "smoke" ? case_smoke() :
        parts[1] == "toy"   ? case_toy(parse(Float64, parts[2]), parse(Int, parts[3])) :
        parts[1] == "base"  ? case_base(parse(Int, parts[2])) :
        parts[1] == "calib" ? case_calib(parse(Int, parts[2])) : error("unknown case $c; cases: $(join(CASES, ", "))")
    save_case(case_file(c), s)
end

"Collect the case files of pam_full_runs/ into pam_full_output.txt, in the order of `CASES`."
function assemble()
    open(joinpath(HERE, "pam_full_output.txt"), "w") do f
        println(f, "Full spatial model with assortative teacher assignment (pam_full.jl). Rows: locations; economy-wide columns on the first row.")
        println(f, "Columns: ", HEADER)
        println(f, "z̄ in ergodic SD of ln z about the ergodic mean; sort = z̄_S(2) − z̄_S(1), in the same units.")
        println(f, "slope b = d E[ln h_eff of one's teacher | z, l] / d ln z within l, per unit of ln z (not per SD: multiply by the ergodic SD of ln z).")
        println(f, "ρ_pc is the parent-child correlation of ln h through z and the parent's location (as in pam_spatial.jl), not the calibration's score moment.")
        println(f, "`verify_solution FAILED` lines: the model's consumption-floor check binds at (node, destination) pairs that almost nobody chooses")
        println(f, "(the population share is printed on the same line); the model's own random-assignment solve fails it in the same way.")
        println(f, "Node tables at Nz ≥ 21: the two tail nodes hold less than the rank bound 1e-6 of the students, so their teacher is the one at that bound.")
        for c in CASES
            path = joinpath(RUNS, case_file(c) * ".txt")
            println(f, "\n==== ", c, isfile(path) ? "" : "  (missing)", " ====")
            isfile(path) && write(f, read(path, String))
        end
        toy_summary(f)
    end
end

function main(args = ARGS)
    isempty(args) && (println("cases: ", join(("$k $c" for (k, c) in enumerate(CASES)), ", ")); return)
    a = args[1]
    a == "list" && (foreach(((k, c),) -> println(k, " ", c), enumerate(CASES)); return)
    a == "assemble" && return assemble()
    c = all(isdigit, a) ? CASES[parse(Int, a)] : a
    println("case ", c); flush(stdout)
    @time run_case(c)
end

abspath(PROGRAM_FILE) == (@__FILE__) && main()
