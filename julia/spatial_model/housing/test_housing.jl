# =============================================================================
# Tests of the housing sector (§7b of ../spatial_continuous.jl; diagnostics in housing.jl).
#
#   julia --project=julia/spatial_model/calibration/estimation julia/spatial_model/housing/test_housing.jl [group …]
#
# from the repository root; `sbatch julia/spatial_model/housing/test_housing.sh` runs every group on SLURM.
# Groups (default: all):
#   toy     the two-occupation `Params()` on small grids, plain and with each other switch of the model
#           (pres + csub, schedT, split, split + teacher-demand closure, pkid, pkid_z, college, ccs, peers)
#   base    the baseline calibration (21 occupations; calibration/runs/exact-polish-base/theta.toml) under the solver
#           of the calibration (tol = 1e-6: the clearing checks pass at 1e-4), with the project's housing inputs
# Checks, with the letters used in README.md:
#   a  inertness: with the sector off the solution equals, bit for bit, that of the code before the sector
#      (commit FROZEN, read with `git show` into a temporary directory)
#   b  nesting: aH > 0, hmin = 0, given rents, absentee owners  ≡  no housing at B_r − μ aH log R_r
#   c  Stone–Geary: aH, hmin > 0 at given rents  ≡  no housing at pres_r + hmin R_r C̄ and the same amenity shift
#   d  market clearing: stocks inverted at given rents; `hsupply = :stock` re-solved from a cold start and from
#      perturbed rents returns to the benchmark; comparative statics of a higher suburban amenity under given rents,
#      fixed stocks and elastic stocks
#   e  rent fund: Σ R H = D Σ (tax base); t·(tax base) = wage bill; every node's budget holds with the dividend paid on
#      the income the tax base is made of; `verify_solution` flags a dividend held fixed that does not equal the rents
#   f  the same at the baseline calibration, the diagnostics of housing.jl, timings and iteration counts
# Every line of the summary is a number and a pass/fail against the tolerance stated in the line. Exit code 1 if any
# check fails. The summary is also written next to this file: test_housing_output.txt (both groups in one run) or
# test_housing_output_<group>.txt.
# =============================================================================

using Printf, LinearAlgebra, TOML

const HERE   = @__DIR__
const ROOT   = normpath(joinpath(HERE, "..", "..", ".."))
const FROZEN = "7eeb859"       # the last commit before the housing sector

const GROUPS = isempty(ARGS) ? ["toy", "base"] : ARGS
all(in(("toy", "base")), GROUPS) || error("groups are toy and base, got $(ARGS)")

include(joinpath(HERE, "..", "spatial_continuous.jl"))
include(joinpath(HERE, "housing.jl"))
# the calibration (for the baseline parameters; it loads the assignment core) or the assignment core alone, read-only
if "base" in GROUPS
    include(joinpath(HERE, "..", "calibration", "spatial_calibrate.jl"))
else
    include(joinpath(HERE, "..", "assignment", "pam_core.jl"))
end

# ----------------------------------------------------------------------------- helpers
const RESULTS = NamedTuple[]

"Record one check: group, letter, case, description, value(s) and whether it passes."
function record(group, letter, case, what, value, pass::Bool)
    push!(RESULTS, (; group, letter, case, what, value, pass))
    @printf("  [%s] %-4s %-13s %-62s %s  %s\n", pass ? "ok" : "FAIL", letter, case, what, value, pass ? "" : "<<<<<")
    flush(stdout)
    return pass
end

sci(x) = @sprintf("%.2e", x)
vec4(v) = "(" * join((@sprintf("%.6f", x) for x in v), ", ") * ")"

"The model before the housing sector, in a module of its own (the file of commit FROZEN)."
function frozen_model()
    dir  = mktempdir()                       # removed when Julia exits
    path = joinpath(dir, "spatial_continuous.jl")
    write(path, read(`git -C $ROOT show $FROZEN:julia/spatial_model/spatial_continuous.jl`))
    m = Module(:PreHousing)
    Base.include(m, path)
    return m
end
const OLD = frozen_model()

"`p` as the `Params` of the frozen module `m` (its fields only)."
frozen_params(p::Params, m) = Base.invokelatest(m.Params; (k => getfield(p, k) for k in fieldnames(m.Params))...)

const RUN_FIELDS = (:p, :gr, :housing)      # compared separately or not comparable across modules

"Bit-for-bit equality of two solutions' numbers (NaN equals NaN), field by field; `p` and the grid's laws apart."
function same(a, b)
    a isa NamedTuple && return b isa NamedTuple && keys(a) == keys(b) &&
                               all(k in RUN_FIELDS || same(getfield(a, k), getfield(b, k)) for k in keys(a))
    a isa Tuple && return b isa Tuple && length(a) == length(b) && all(same(x, y) for (x, y) in zip(a, b))
    a isa AbstractArray && !(eltype(a) <: Number) &&
        return b isa AbstractArray && size(a) == size(b) && all(same(x, y) for (x, y) in zip(a, b))
    return isequal(a, b)
end
same_grid(a, b) = all(isequal(getproperty(a, k), getproperty(b, k)) for k in (:z, :Πz, :Q, :QT, :la, :t, :ϵTgrid, :XOgrid, :PT, :pk))

"Largest absolute difference between two solutions' numbers (aggregates, Φ, probabilities, policies, values)."
function maxdiff(a, b)
    a === nothing && return b === nothing ? 0.0 : Inf
    if a isa NamedTuple
        return maximum((maxdiff(getfield(a, k), getfield(b, k)) for k in keys(a)
                        if !(k in RUN_FIELDS) && !(k in (:converged, :s_resid, :s_passes, :s_relaxed)) && haskey(b, k)); init = 0.0)
    end
    a isa Number && return (d = abs(float(a) - float(b)); isnan(d) ? (isequal(a, b) ? 0.0 : Inf) : d)
    (a isa Tuple || a isa AbstractArray) || return 0.0
    length(a) == length(b) || return Inf
    return maximum((maxdiff(x, y) for (x, y) in zip(a, b)); init = 0.0)
end
soldiff(a, b) = max(maxdiff(a, b), maxdiff(a.gr.Q, b.gr.Q))

"Solve with the progress lines captured: the solution, the seconds and the outer iterations taken."
function timed_solve(p; kw...)
    path, io = mktemp()
    sol = nothing
    sec = @elapsed redirect_stdout(io) do
        sol = solve_ge(p; kw..., verbose = true)
    end
    close(io)
    iters = count(l -> startswith(l, "GE ") && occursin("err=", l), eachline(path))
    rm(path; force = true)
    return sol, sec, iters
end

"Whether `verify_solution` flags the housing sector of `sol` (a clearing or fund residual above its tolerance)."
function housing_flagged(sol)
    path, io = mktemp()
    redirect_stdout(() -> verify_solution(sol), io)
    close(io)
    out = read(path, String)
    rm(path; force = true)
    return occursin("⚠ housing", out)
end

"""
Largest violation, over every node, education branch and destination, of the budget
    C = [(1 − t_r)(1 − τk 1{r ≠ w}) + D] y − (1 + τe) e − (moving cost + pres_r + csub C̄ + hmin R_r C̄ + tuition),
with y the pre-tax income the tax base is made of (a teacher's (1 − τω) κ_w h_T^γ × pay factor, a non-teacher's income
capacity), recomputed here from the policies: the dividend D is paid on exactly that income, and the floor costs
R_r hmin C̄.
"""
function budget_gap(sol)
    (; hh, gr, p, t) = sol
    L = gr.L
    gap = 0.0
    dests = p.split ? [(r, w) for r in 1:L for w in 1:L] : [(r, r) for r in 1:L]
    for g in 1:2, l in 1:L, zi in 1:gr.Nz, d in branch_ids(p)
        hb = branch_of(hh, p, d)
        fixed(r) = p.mcost[l, r] + p.pres[r] + p.csub * p.Cbar + p.hmin * p.Cbar * p.rent[r] + (p.college && d == 1 ? p.Fc * p.Cbar : 0.0)
        net(r, w) = (1 - t[r]) * (r == w ? 1.0 : 1 - p.τk) + p.hdiv
        for k in 1:gr.nϵT
            nd = teach_node(gr.ϵTgrid[k], zi, l, g, hb.Λ, p, gr; d)
            s, e = hb.sT[g, l, zi, k], hb.eT[g, l, zi, k]
            C = consumption(nd, s, e, p)
            for (j, (r, w)) in enumerate(dests)
                y = (1 - p.τω[p.T, g]) * p.κ[w] * hb.hT[g, l, zi, k]^p.γ * pay_factor(s, p, d)
                gap = max(gap, abs(C[j] - (net(r, w) * y - (1 + nd.τe) * e - fixed(r))))
            end
        end
        for k in 1:gr.nXO
            nd = nonteach_node(gr.XOgrid[k, g], zi, l, g, hb.Λ, p, gr; d)
            s, e = hb.sO[g, l, zi, k], hb.eO[g, l, zi, k]
            C = consumption(nd, s, e, p)
            for (j, (r, w)) in enumerate(dests)
                gap = max(gap, abs(C[j] - (net(r, w) * hb.capO[g, l, zi, k] - (1 + nd.τe) * e - fixed(r))))
            end
        end
    end
    return gap
end

"The no-housing parameters equivalent to the housing parameters `pH` at its rents (the nesting of §7b)."
nested_params(pH::Params) = with_params(pH; aH = 0.0, hmin = 0.0, rent = ones(length(pH.B)),
                                        B = pH.B .- pH.μ .* pH.aH .* log.(pH.rent),
                                        pres = pH.pres .+ pH.hmin .* pH.Cbar .* pH.rent)

# ----------------------------------------------------------------------------- checks shared by the groups
"""
Checks a–e for the parameters `p` (sector off) with the housing inputs `aH`, `hmin`, rents R = R1·(1, e^g), under the
solver settings `kw`; `kwt` are the tighter settings of the clearing tests. Returns the benchmark solutions.
"""
function housing_checks(group, case, p::Params, old; aH, hmin, g, R1 = 1.0, kw, kwt = kw, ξ = [1.93, 2.69], dB = 0.05,
                        tol_nest = 1e-9, tol_clear = 1e-6, statics = true)
    rent = R1 .* [1.0, exp(g)]
    # a: inertness
    s0, sec0, it0 = timed_solve(p; kw...)
    so = Base.invokelatest(old.solve_ge, frozen_params(p, old); kw..., verbose = false)
    record(group, "a", case, "sector off = pre-housing code, bit for bit (converged $(s0.converged), $it0 iterations)",
           string(same(s0, so) && same_grid(s0.gr, so.gr)), s0.converged && same(s0, so) && same_grid(s0.gr, so.gr))
    # b: Cobb–Douglas nesting
    pb = with_params(p; aH, rent)
    sb, secb, itb = timed_solve(pb; kw...)
    sn = solve_ge(nested_params(pb); kw..., verbose = false)
    d  = soldiff(sb, sn)
    record(group, "b", case, "aH = $aH, R = $(vec4(rent)): max |Δ| vs B − μ aH log R", sci(d), sb.converged && d < tol_nest)
    record(group, "b", case, "  stocks residual: clearing residual; iterations $itb vs $it0 without", sci(maximum(abs, sb.housing.resid)),
           maximum(abs, sb.housing.resid) == 0.0)
    record(group, "b", case, "  aggregate housing share ΣRH/ΣY′ − aH$(iszero(p.csub) ? "" : " (csub > 0: below aH)")", sci(sb.housing.share - aH),
           iszero(p.csub) ? abs(sb.housing.share - aH) < 1e-12 : sb.housing.share < aH)
    # c: Stone–Geary equivalence
    pc = with_params(p; aH, hmin, rent)
    sc = solve_ge(pc; kw..., verbose = false)
    sn = solve_ge(nested_params(pc); kw..., verbose = false)
    d  = soldiff(sc, sn)
    record(group, "c", case, "aH = $aH, hmin = $hmin: max |Δ| vs pres + hmin R C̄ and the amenity shift", sci(d), sc.converged && d < tol_nest)
    record(group, "c", case, "  node budgets with the floor: max gap", sci(budget_gap(sc)), budget_gap(sc) < 1e-12)
    # d: market clearing from the Stone–Geary benchmark (the harder case: relative rents move residents more)
    bench = solve_ge(pc; kwt..., verbose = false)
    pk = housing_stock_params(bench)
    s1, sec1, it1 = timed_solve(pk; kwt...)                                   # cold aggregates, benchmark rents
    s2, sec2, it2 = timed_solve(with_params(pk; rent = pk.rent .* [1.25, 0.8]); kwt...)   # cold aggregates, perturbed rents
    for (s, it, lab) in ((s1, it1, "cold start"), (s2, it2, "rents × (1.25, 0.8)"))
        dr = maximum(abs, log.(s.p.rent ./ bench.p.rent))
        record(group, "d", case, "fixed stocks, $lab: max |Δ log R| vs benchmark ($it iterations; benchmark $(bench.housing.iters))",
               sci(dr), s.converged && dr < tol_clear)
        record(group, "d", case, "  clearing residual max |log(H/stock)|; max |Δ| of the solution", sci(maximum(abs, s.housing.resid)) * "; " * sci(soldiff(s, bench)),
               maximum(abs, s.housing.resid) < tol_clear && soldiff(s, bench) < 100 * tol_clear)
    end
    if statics    # a higher suburban amenity: given rents, fixed stocks, elastic stocks (warm starts from the benchmark)
        up(q) = with_params(q; B = q.B .+ [0.0, dB])
        sr = solve_ge(up(bench.p); kwt..., verbose = false, init = bench)
        sf = solve_ge(up(pk); kwt..., verbose = false, init = bench)
        se = solve_ge(up(housing_stock_params(bench; ξH = ξ)); kwt..., verbose = false, init = bench)
        gap(s) = log(s.p.rent[2] / s.p.rent[1]) - log(bench.p.rent[2] / bench.p.rent[1])
        pop(s) = s.housing.adults[2] / sum(s.housing.adults) - bench.housing.adults[2] / sum(bench.housing.adults)
        record(group, "d", case, "B₂ + $dB: Δ log(R₂/R₁) given rents / fixed stocks / elastic $(ξ)",
               @sprintf("%.5f / %.5f / %.5f", gap(sr), gap(sf), gap(se)),
               sr.converged && sf.converged && se.converged && abs(gap(sr)) < 1e-12 && gap(sf) > gap(se) > 0.0)
        record(group, "d", case, "  Δ suburban share of adult residents, same order", @sprintf("%.5f / %.5f / %.5f", pop(sr), pop(sf), pop(se)),
               pop(sr) > pop(se) > pop(sf) > -1e-9)
        record(group, "d", case, "  Δ log R by location, fixed stocks; elastic", vec4(log.(sf.p.rent ./ bench.p.rent)) * "; " * vec4(log.(se.p.rent ./ bench.p.rent)),
               maximum(abs, sf.housing.resid) < tol_clear && maximum(abs, se.housing.resid) < tol_clear)
    end
    # e: the rent fund, at given rents and with fixed stocks through its own benchmark
    pf = with_params(pc; rentfund = true)
    sfu, secf, itf = timed_solve(pf; kwt...)
    hb = sfu.housing
    record(group, "e", case, "fund, given rents: D; (ΣRH − D Σ base)/ΣRH ($itf iterations)", @sprintf("%.6f; %s", hb.D, sci(hb.fund_resid)),
           sfu.converged && abs(hb.fund_resid) < tol_clear)
    record(group, "e", case, "  school budget max |t·base − wage bill|/wage bill; node budgets max gap",
           sci(maximum(abs, hb.budget_resid ./ hb.wagebill)) * "; " * sci(budget_gap(sfu)),
           maximum(abs, hb.budget_resid ./ hb.wagebill) < 100 * tol_clear && budget_gap(sfu) < 1e-12)
    pfk = housing_stock_params(sfu)
    sfk, _, itk = timed_solve(with_params(pfk; rent = pfk.rent .* [0.8, 1.25], hdiv = 0.0); kwt...)
    dr = max(maximum(abs, log.(sfk.p.rent ./ sfu.p.rent)), abs(sfk.p.hdiv - sfu.p.hdiv))
    record(group, "e", case, "fund + fixed stocks from rents × (0.8, 1.25), D = 0: max |Δ log R|, |ΔD| ($itk iterations)", sci(dr),
           sfk.converged && dr < tol_clear)
    # a re-solve at the solution's p with the fund switched off holds D fixed and reproduces it
    sh = solve_ge(with_params(sfu.p; rentfund = false); kwt..., verbose = false)
    record(group, "e", case, "  D held fixed in a re-solve (rentfund = false at the solution's p): max |Δ|", sci(soldiff(sh, sfu)), soldiff(sh, sfu) < 100 * tol_clear)
    # a held dividend that does not equal the rents is flagged by verify_solution; the balanced ones are not
    su = solve_ge(with_params(sfu.p; rentfund = false, hdiv = 0.9 * sfu.p.hdiv); kwt..., verbose = false, init = sfu)
    record(group, "e", case, "  verify_solution flags D held at 0.9 D (fund residual), not the balanced solutions", sci(su.housing.fund_resid),
           housing_flagged(su) && !housing_flagged(sfu) && !housing_flagged(sh))
    return (; s0, sb, sc, bench, s1, sfu, times = (; off = (sec0, it0), rents = (secb, itb), stock = (sec1, it1), stock_pert = (sec2, it2), fund = (secf, itf)))
end

# ----------------------------------------------------------------------------- toy group
function toy_group(old)
    println("\n== toy: Params() on small grids, plain and with each other switch =="); flush(stdout)
    kw  = (; Nz = 3, nϵT = 24, nXO = 24, damping = 0.5, tol = 1e-9, hh_tol = 1e-10, maxit = 600)
    P   = Params()
    P2  = Params(2, 2; split = true, τk = 0.03, σw = 0.15)
    cases = ["plain"      => P,
             "pres+csub"  => with_params(P; pres = [0.0, 0.005], csub = 0.05),
             "schedT"     => with_params(P; schedT = 0.4),
             "split"      => P2,
             "split+fte"  => with_params(P2; fte_rule = 0.0),
             "pkid"       => with_params(P; pkid = 0.8),
             "pkid_z"     => with_params(P; pkid = 0.8, pkid_z = 0.3),
             "college"    => with_params(P; college = true, sBA = 0.4, ρc = 0.3, Fc = 0.05, cC = 0.1),
             "ccs"        => with_params(P; ccs = true),
             "peers"      => with_params(P; ψa = 0.3)]
    for (case, p) in cases
        t0 = time()
        r = housing_checks("toy", case, p, old; aH = 0.25, hmin = 0.05, g = 0.1, R1 = 1.1, kw, statics = case in ("plain", "split"))
        # the diagnostics run and agree with the aggregates
        hs = housing_stats(r.bench)
        record("toy", "f", case, "housing_stats: aggregate share, sample − quadrature; by income tercile", sci(hs.share_sample - hs.share) * "; " * vec4(hs.share_by_income),
               abs(hs.share_sample - hs.share) < 2e-3 && issorted(hs.share_by_income; rev = true))
        @printf("  (%s: %.0f s)\n", case, time() - t0); flush(stdout)
    end
    # refusals
    refuses(f) = try f(); false catch e; e isa AssertionError || e isa ArgumentError end
    record("toy", "g", "refusals", "hsupply = :stock without stocks is refused", "", refuses(() -> check_params(with_params(P; aH = 0.2, hsupply = :stock))))
    record("toy", "g", "refusals", "hsupply = :stock with aH = 0 is refused", "", refuses(() -> check_params(with_params(P; hmin = 0.1, hsupply = :stock, hstock = [1.0, 1.0]))))
    record("toy", "g", "refusals", "rentfund without the sector is refused", "", refuses(() -> check_params(with_params(P; rentfund = true))))
    record("toy", "g", "refusals", "a dividend (hdiv > 0) without the sector is refused", "", refuses(() -> check_params(with_params(P; hdiv = 0.2))))
    record("toy", "g", "refusals", "a nonpositive rent is refused", "", refuses(() -> check_params(with_params(P; aH = 0.2, rent = [1.0, 0.0]))))
    pp = with_params(P; ccs = true, aH = 0.2)
    record("toy", "g", "refusals", "assignment solver refuses the fund and stock clearing, accepts given rents", "",
           refuses(() -> pam_check(with_params(pp; rentfund = true), 0.5)) &&
           refuses(() -> pam_check(with_params(pp; hsupply = :stock, hstock = [1.0, 1.0]), 0.5)) && pam_check(pp, 0.5) === nothing)
end

# ----------------------------------------------------------------------------- baseline group
function base_group(old)
    println("\n== base: the baseline calibration (exact-polish-base), 21 occupations =="); flush(stdout)
    cal = joinpath(HERE, "..", "calibration")
    θ    = Float64.(TOML.parsefile(joinpath(cal, "runs", "exact-polish-base", "theta.toml"))["theta"])
    p    = theta_to_params(θ, calibration_base(load_reference()))
    kw   = merge(SOLVER, (; maxit = 300))                                      # the calibration's solver
    inp  = TOML.parsefile(joinpath(ROOT, "data", "spatial", "estimates", "settings", "housing_ek_targets.toml"))
    g    = inp["rent_gap"]["value"]                                            # quality-adjusted log rent gap, suburb − city
    @printf("  ϑ̂ = %s;  rent gap g = %.4f;  solver %s\n", fmtvec(θ), g, kw); flush(stdout)
    # Stone–Geary inputs of the project (housing_transport.md): aH = 0.178, hmin = 0.0971; EK's Cobb–Douglas: the CE share 0.258
    r = housing_checks("base", "SG", p, old; aH = 0.178, hmin = 0.0971, g, kw, tol_nest = 1e-9, tol_clear = 1e-4)
    tm = r.times
    record("base", "f", "timing", "seconds (iterations): off / given rents / fixed stocks cold / fund",
           @sprintf("%.0f (%d) / %.0f (%d) / %.0f (%d) / %.0f (%d)", tm.off..., tm.rents..., tm.stock..., tm.fund...), true)
    # EK's case: Cobb–Douglas at the CE share, the benchmark of the plan. The baseline ϑ̂ with ΔB raised by μ aH g
    # reproduces the baseline solution r.s0 exactly, whatever aH.
    aH = 0.258
    pe = with_params(p; aH, rent = [1.0, exp(g)], B = p.B .+ [0.0, p.μ * aH * g])
    se, sece, ite = timed_solve(pe; kw...)
    record("base", "b", "EK", "aH = 0.258, ΔB + μ aH g: max |Δ| vs the baseline solution ($ite iterations, $(round(Int, sece)) s)", sci(soldiff(se, r.s0)),
           se.converged && soldiff(se, r.s0) < 1e-9)
    bench = solve_ge(pe; kw..., verbose = false)
    pk = housing_stock_params(bench)
    s1, sec1, it1 = timed_solve(pk; kw...)
    s2, sec2, it2 = timed_solve(with_params(pk; rent = pk.rent .* [1.25, 0.8]); kw...)
    for (s, it, sec, lab) in ((s1, it1, sec1, "cold start"), (s2, it2, sec2, "rents × (1.25, 0.8)"))
        dr = maximum(abs, log.(s.p.rent ./ bench.p.rent))
        record("base", "d", "EK", "fixed stocks, $lab: max |Δ log R|; clearing residual ($it iterations, $(round(Int, sec)) s; benchmark $(bench.housing.iters))",
               sci(dr) * "; " * sci(maximum(abs, s.housing.resid)), s.converged && dr < 1e-4)
    end
    up(q) = with_params(q; B = q.B .+ [0.0, 0.05])
    sr = solve_ge(up(bench.p); kw..., verbose = false, init = bench)
    sf = solve_ge(up(pk); kw..., verbose = false, init = bench)
    sx = solve_ge(up(housing_stock_params(bench; ξH = [1.93, 2.69])); kw..., verbose = false, init = bench)
    gap(s) = log(s.p.rent[2] / s.p.rent[1]) - g
    pop(s) = s.housing.adults[2] / sum(s.housing.adults) - bench.housing.adults[2] / sum(bench.housing.adults)
    record("base", "d", "EK", "B₂ + 0.05: Δ log(R₂/R₁) given rents / fixed stocks / elastic (1.93, 2.69)",
           @sprintf("%.5f / %.5f / %.5f", gap(sr), gap(sf), gap(sx)), sf.converged && sx.converged && abs(gap(sr)) < 1e-12 && gap(sf) > gap(sx) > 0.0)
    record("base", "d", "EK", "  Δ suburban share of adult residents, same order; iterations (warm)",
           @sprintf("%.5f / %.5f / %.5f; %d / %d / %d", pop(sr), pop(sf), pop(sx), sr.housing.iters, sf.housing.iters, sx.housing.iters),
           pop(sr) > pop(sx) > pop(sf) > -1e-9)
    record("base", "d", "EK", "  Δ log R by location, fixed stocks; elastic", vec4(log.(sf.p.rent ./ bench.p.rent)) * "; " * vec4(log.(sx.p.rent ./ bench.p.rent)), true)
    pf = with_params(pe; rentfund = true)
    sfu, secf, itf = timed_solve(pf; kw...)
    hb = sfu.housing
    record("base", "e", "EK", "fund, given rents: D; (ΣRH − D Σ base)/ΣRH ($itf iterations, $(round(Int, secf)) s)", @sprintf("%.6f; %s", hb.D, sci(hb.fund_resid)),
           sfu.converged && abs(hb.fund_resid) < 1e-4)
    record("base", "e", "EK", "  school budget max |t·base − wage bill|/wage bill; node budgets max gap",
           sci(maximum(abs, hb.budget_resid ./ hb.wagebill)) * "; " * sci(budget_gap(sfu)), budget_gap(sfu) < 1e-12)
    record("base", "e", "EK", "  with the fund: rents/tax base without it; mean consumption with/without; suburban share with/without",
           @sprintf("%.4f; %.4f; %.4f / %.4f", bench.housing.D_implied, mean_consumption(sfu) / mean_consumption(bench),
                    sfu.housing.adults[2] / sum(sfu.housing.adults), bench.housing.adults[2] / sum(bench.housing.adults)), true)
    # f: the diagnostics at the two benchmarks
    for (lab, s) in (("EK", bench), ("SG", r.bench), ("EK+fund", sfu))
        hs = housing_stats(s)
        record("base", "f", lab, "housing share: aggregate (sample − quadrature); by pre-tax income tercile",
               @sprintf("%.4f (%s); %s", hs.share, sci(hs.share_sample - hs.share), vec4(hs.share_by_income)), abs(hs.share_sample - hs.share) < 2e-3 && all(isfinite, hs.share_by_income))
        record("base", "f", lab, "  suburb − city log gap in housing spending per adult: mean (sample); median",
               @sprintf("%.4f (%.4f); %.4f", hs.gap_mean, hs.gap_mean_sample, hs.gap_median), abs(hs.gap_mean - hs.gap_mean_sample) < 5e-3)
        record("base", "f", lab, "  rents; stocks; D (rents/tax base)", vec4(hs.rent) * "; " * vec4(hs.stock) * @sprintf("; %.4f (%.4f)", hs.D, hs.D_implied), true)
    end
    println(); report_ge(sfu); verify_solution(sfu)
    println("\n  verify_solution: fixed stocks (EK), then the baseline without the sector"); verify_solution(s1); verify_solution(r.s0)
end

# ----------------------------------------------------------------------------- run
function main(groups = GROUPS)
    @printf("test_housing.jl: groups %s; %s; julia %s\n", join(groups, ", "), gethostname(), VERSION)
    old = OLD
    "toy" in groups && toy_group(old)
    "base" in groups && base_group(old)
    nfail = count(r -> !r.pass, RESULTS)
    lines = [@sprintf("[%s] %-5s %-4s %-13s %-62s %s", r.pass ? "ok" : "FAIL", r.group, r.letter, r.case, r.what, r.value) for r in RESULTS]
    @printf("\n%d checks, %d failed\n", length(RESULTS), nfail)
    out = joinpath(HERE, length(unique(groups)) == 2 ? "test_housing_output.txt" : "test_housing_output_$(groups[1]).txt")
    open(out, "w") do io
        println(io, "test_housing.jl, groups ", join(groups, ", "), "; ", length(RESULTS), " checks, ", nfail, " failed")
        foreach(l -> println(io, l), lines)
    end
    return nfail
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main() == 0 ? 0 : 1)
end
