# =============================================================================
# Policy counterfactual with the housing sector (julia/spatial_model/calibration/spatial_housing_plan.md, step 4; results in
# calibration/runs/housing-ek-20261210/COUNTERFACTUAL.md).
#
# At a fitted housing case (calibration/runs/exp-housing-ek/<case>: theta.toml, moments.toml, report.txt), the benchmark
# is re-solved as the fit solved it (the calibration's `solve_theta`, a cold start, the case's options) and checked
# against the saved moments.toml; only if every saved moment is reproduced to BENCH_TOL does the scenario run. A
# scenario is one shock solved from the benchmark solution (`init`) under one housing-supply assumption:
#   A  given rents: R_r held at the benchmark (perfectly elastic supply; the stocks are the residual)
#   B  fixed stocks: hsupply = :stock, H_r = H⁰_r (ξ = 0; Eckert–Kleineberg's baseline), rents clear
#   C  elastic stocks: H_r = H⁰_r (R_r/R⁰_r)^ξ_r with ξ = XI_LR = (1.93 city, 2.69 suburb) (EK App. C.2)
# B and C pass through the benchmark (`housing_stock_params`: H⁰ = the benchmark's demand, R⁰ = its rents). Under the
# rent fund the dividend D is an aggregate in all three (solve_ge solves it from the benchmark's D); with absentee owners
# D = 0. Shocks: `pay` multiplies the suburb's teacher salary intercept κ₂ by e^size (= ϑ's δκ + size; the city's κ₁ is
# unchanged; school finance stays the local labour-income tax, so the suburban tax rate responds); `amenity` adds size
# to B₂. Scenarios (SCENARIOS): bench (the check only), A, B, C (κ₂ × 1.10), B5 (κ₂ × 1.05, fixed stocks), aA, aB, aC
# (B₂ + 0.05).
#
# The moments are the calibration's (`model_moments`), plus a few levels read from the solution (rents, stocks, D, t,
# mean teacher pay and mean log h_T by workplace from `location_stats`) and one diagnostic of this script,
# `value_gap`: the mean over adults, at the benchmark's weights, of the suburb − city difference in the deterministic
# value of residence, v_r = μ log C_r + Λ_r(z) + B_r − μ aH log R_r − τmove (a parent's destination value net of the
# taste shock, C_r the node's supernumerary consumption at its own policies, so taxes, pay, D, moving costs and the
# Stone–Geary floor R_r hmin C̄ are in C_r), split into the child-value part ΔΛ, the consumption part, the rent term,
# the floor's part of the consumption term (μ[log C_r − log(C_r + (R_r − R⁰_r) hmin C̄)]: the floor cost at the
# scenario's rents against the benchmark's, at the scenario's policies), the amenity and the moving cost.
#
# From the repository root (one case and scenario per call; `housing_counterfactual.sh` runs them as an array):
#   julia --project=julia/spatial_model/calibration/estimation julia/spatial_model/housing/housing_counterfactual.jl \
#       --case ek --scen B --grid Nz=9 --floor-tol 1e-5 --external aH=0.258 --external rent_gap=0.037444 --external rentfund=1
#   julia --project=... housing_counterfactual.jl --summary --cases ek,ek_abs        (tables from the written results)
# Options of this script: --case, --scen, --fits DIR [calibration/runs/exp-housing-ek], --out DIR
# [calibration/runs/exp-housing-ek-cf], --maxit N (outer iterations of the scenario solve) [400], --summary, --cases
# a,b,…; every other option is the case's, parsed as spatial_diagnose.jl parses it (--grid, --floor-tol, --external,
# --fix, --measure, …), and must equal the options the fit was run with (its report.txt; checked); --from-report takes
# them from that report instead (`report_options`).
# Outputs: <out>/<case>/<scen>/ moments.toml (every finite scalar and short vector of `model_moments`), cf.toml (the
# outcomes, the value diagnostic and the convergence record), bench_check.toml (the benchmark reproduction), solve.log
# (the scenario's solver trace); --summary writes <out>/<case>/table.md and <out>/summary.md.
# Code: the frozen tree CODE (default calibration/runs/_code/housing-r1, the tree the fits were run with).
# =============================================================================
using Printf, TOML, LinearAlgebra

const HERE  = @__DIR__
const SPM   = normpath(joinpath(HERE, ".."))                                   # julia/spatial_model
const CODE  = abspath(get(ENV, "CODE", joinpath(SPM, "calibration", "runs", "_code", "housing-r1")))
const FITS0 = joinpath(SPM, "calibration", "runs", "exp-housing-ek")
const OUT0  = joinpath(SPM, "calibration", "runs", "exp-housing-ek-cf")
const XI_LR = [1.93, 2.69]          # long-run supply elasticities, city and suburb (housing_transport.md; EK App. C.2)
const BENCH_TOL = 1e-6              # largest |re-solved − saved| over the benchmark's moments.toml

const SCENARIOS = Dict(
    "bench" => nothing,
    "A"  => (; shock = :pay, size = log(1.10), supply = :rents,   label = "κ₂ × 1.10, given rents"),
    "B"  => (; shock = :pay, size = log(1.10), supply = :fixed,   label = "κ₂ × 1.10, fixed stocks"),
    "C"  => (; shock = :pay, size = log(1.10), supply = :elastic, label = "κ₂ × 1.10, elastic stocks"),
    "B5" => (; shock = :pay, size = log(1.05), supply = :fixed,   label = "κ₂ × 1.05, fixed stocks"),
    "aA" => (; shock = :amenity, size = 0.05, supply = :rents,   label = "B₂ + 0.05, given rents"),
    "aB" => (; shock = :amenity, size = 0.05, supply = :fixed,   label = "B₂ + 0.05, fixed stocks"),
    "aC" => (; shock = :amenity, size = 0.05, supply = :elastic, label = "B₂ + 0.05, elastic stocks"))
const SCEN_ORDER = ["bench", "A", "B", "C", "B5", "aA", "aB", "aC"]

"This script's options and the rest (the case's options, for `parse_cli`)."
function split_args(args)
    own  = Dict{String,Any}("case" => "", "scen" => "bench", "fits" => FITS0, "out" => OUT0, "maxit" => 400,
                            "summary" => false, "cases" => "", "from-report" => false)
    rest = String[]
    i = 1
    while i ≤ length(args)
        k = lstrip(args[i], '-')
        if k in ("summary", "from-report")
            own[k] = true
            i += 1
        elseif haskey(own, k) && startswith(args[i], "--")
            i < length(args) || error("option --$k needs a value")
            own[k] = k == "maxit" ? parse(Int, args[i+1]) : String(args[i+1])
            i += 2
        else
            push!(rest, args[i])
            i += 1
        end
    end
    return own, rest
end

const OWN, REST = split_args(ARGS)

# ----------------------------------------------------------------------------- solve mode (loads the frozen code)
OWN["summary"] || include(joinpath(CODE, "julia", "spatial_model", "calibration", "spatial_cli.jl"))
OWN["summary"] || include(joinpath(CODE, "julia", "spatial_model", "calibration", "spatial_calibrate.jl"))

"The case's options, parsed as spatial_diagnose.jl parses them."
case_opts(args) = parse_cli(args, Dict{String,Any}(
        "workers" => 0, "theta" => "theta0", "polish" => false, "max-iter" => 25,
        "jacobian" => false, "consistency" => false, "out" => nothing, "wtp-consumption" => nothing,
        "reference" => nothing, "district" => nothing, "weight" => "diag", "floor-tol" => nothing,
        "active-set" => false);
    flags   = ("polish", "jacobian", "consistency", "active-set"),
    ints    = ("workers", "max-iter"),
    floats  = ("wtp-consumption", "floor-tol"),
    strings = ("theta", "out", "reference", "district", "weight"),
    lists   = ("fix", "external", "measure", "target", "target-se", "grid"),
    multi   = ("activate", "deactivate", "free"),
    script  = "housing_counterfactual.jl")

"The options line of the fit's report.txt must hold the same --external, --fix, --grid, --measure and --floor-tol."
function check_case_options(fit, opts)
    line = only(filter(l -> startswith(strip(l), "options:"), readlines(joinpath(fit, "report.txt"))[1:5]))
    for k in ("external", "fix", "grid", "measure")
        v = opts[k]
        want = isempty(v) ? nothing : "$k = $v"
        ok = want === nothing ? !occursin(" $k = ", line) : occursin(want, line)
        ok || error("$fit/report.txt: its $k differs from the options given here ($(something(want, "none"))): $line")
    end
    ft = opts["floor-tol"]
    (ft === nothing ? !occursin("floor-tol = ", line) : occursin("floor-tol = $ft", line)) ||
        error("$fit/report.txt: floor-tol differs from $ft: $line")
    return line
end

"""
    report_options(fit) -> Vector{String}

The command-line options --external, --fix, --grid, --measure and --floor-tol of the fit, read from the options line of
its report.txt (`spatial_diagnose.jl` prints each list as `Pair{Symbol, Any}[:name => value, …]`), in their order.
"""
function report_options(fit)
    line = only(filter(l -> startswith(strip(l), "options:"), readlines(joinpath(fit, "report.txt"))[1:5]))
    args = String[]
    for k in ("external", "fix", "grid", "measure")
        m = match(Regex(" " * k * " = Pair\\{Symbol, Any\\}\\[(.*?)\\]"), line)
        m === nothing && continue
        for pm in eachmatch(r":(\S+?) => ([^,]+)", m[1])
            v = strip(pm[2])
            push!(args, "--" * k, string(pm[1], "=", startswith(v, ":") ? v[2:end] : v))
        end
    end
    m = match(r"floor-tol = ([0-9.eE+\-]+)", line)
    m === nothing || push!(args, "--floor-tol", m[1])
    return args
end

function read_theta_dir(dir)
    d = TOML.parsefile(joinpath(dir, "theta.toml"))
    names = d["theta_names"]
    names == collect(string.(THETA_NAMES[1:length(names)])) || error("$dir: theta_names differ from THETA_NAMES")
    return pad_theta(Float64.(d["theta"]))
end

"Largest difference between the moments `m` and those saved in `path` (every key of the file but `active`, `targets`)."
function moment_check(m, path)
    d = TOML.parsefile(path)
    maxabs, maxrel, worst, n, missing_keys = 0.0, 0.0, "", 0, String[]
    for (k, v) in d
        k in ("active", "targets") && continue
        if !haskey(m, Symbol(k))
            push!(missing_keys, k)
            continue
        end
        a = v isa AbstractVector ? Float64.(v) : [Float64(v)]
        mv = m[Symbol(k)]
        b = mv isa AbstractVector ? Float64.(collect(mv)) : [Float64(mv)]
        length(a) == length(b) || (push!(missing_keys, k * " (length)"); continue)
        n += 1
        for (x, y) in zip(a, b)
            da = abs(x - y)
            da > maxabs && (maxabs = da; worst = k)
            maxrel = max(maxrel, da / max(abs(x), 1e-8))
        end
    end
    return (; maxabs, maxrel, worst, nkeys = n, missing_keys)
end

"Every finite scalar and short real vector of `m` to a TOML file (as spatial_diagnose.jl's `save_moments`)."
function write_moments(path, m)
    d = Dict{String,Any}()
    for (k, v) in pairs(m)
        if v isa Real && isfinite(v)
            d[string(k)] = Float64(v)
        elseif v isa AbstractVector{<:Real} && length(v) ≤ 25 && all(isfinite, v)
            d[string(k)] = Float64.(collect(v))
        end
    end
    open(io -> TOML.print(io, d; sorted = true), path, "w")
end

"The scenario's `Params`: the benchmark's (its rents and D), the supply assumption, then the shock."
function scenario_params(bench, sc)
    p = sc.supply === :rents ? bench.p :
        housing_stock_params(bench; ξH = sc.supply === :fixed ? zeros(2) : copy(XI_LR))
    sc.shock === :pay     && (p = with_params(p; κ = [p.κ[1], p.κ[2] * exp(sc.size)]))
    sc.shock === :amenity && (p = with_params(p; B = [p.B[1], p.B[2] + sc.size]))
    return p
end

"`solve_ge` with its trace written to `path`: the solution, seconds, outer iterations and the last iteration's error."
function logged_solve(p, solver, init, path)
    sol = nothing
    secs = @elapsed open(path, "w") do io
        redirect_stdout(io) do
            sol = solve_ge(p; solver..., verbose = true, init)
        end
    end
    ge = filter(l -> startswith(l, "GE ") && occursin("err=", l), readlines(path))
    lasterr = isempty(ge) ? NaN : parse(Float64, match(r"err=([0-9.eE+\-]+)", ge[end])[1])
    return sol, secs, length(ge), lasterr
end

"""
    value_gap(sol, w) -> Dict

The change from the benchmark `w` to `sol` in the suburb − city difference of the deterministic value of residence,
averaged over the benchmark's adults with the weight π₁π₂ of each node: Σ ω Δ(v₂ − v₁) / Σ ω, with ω = mass × π₁π₂ at the
benchmark (Φ, both genders, every birth location, the benchmark's occupational choice maps and location probabilities;
the nodes are the same in both solutions, the shock grids do not depend on the shock). v_r = μ log C_r + Λ_r(z) + B_r −
μ aH log R_r − τmove(l, r), the destination value net of the taste shock that `logsum_probs` uses (`location_values`
plus `amenity`), C_r the node's supernumerary consumption at destination r at the solution's own policies
(`consumption`), so taxes, pay, D, moving costs and the Stone–Geary floor's cost R_r hmin C̄ are in C_r. Every adult is a
parent here (no fertility shock). π₁π₂/σν is the logit's dπ₂/d(v₂ − v₁): the weight is the density of adults at the
margin, and `v_pred_share` = Σ ω Δ(v₂ − v₁)/(σν Σ mass) is the first-order change in the suburban share of adults at the
benchmark's Φ and occupations (a check of the diagnostic against the solved share). An unweighted mean is dominated by
nodes at the consumption floor in one destination (π ≈ 0 there), so it is not used.
Parts of Δ(v₂ − v₁): `lam` (ΔΛ: the child's schooling and future), `cons` (μ Δlog C), `floor` (inside `cons`: μ[log C_r −
log(C_r + (R_r − R⁰_r) hmin C̄)], the floor's cost at these rents against the benchmark's, at these policies), `rent`
(−μ aH Δlog(R₂/R₁)), `amen` (ΔB), `move` (−Δτmove); `total` = lam + cons + rent + amen + move. Each also within
teachers and non-teachers (`_T`, `_O`). `v_marginal_mass` = Σ ω / Σ mass (the mean of π₁π₂).
"""
function value_gap(sol, w)
    for p in (sol.p, w.p)
        (p.split || p.college || p.ccs || fertile(p)) &&
            error("value_gap: written for the bundled model without college, CCS or the fertility shock")
    end
    gr, R0 = w.gr, w.p.rent
    np = 6                                    # lam, cons, floor, rent, amen, move
    # the parts of v₂ − v₁ at every node of cell (g, l, zi) of solution `s` (rows: nodes; columns: parts)
    function node_parts(s, g, l, zi)
        (; hh, p) = s
        h̲  = p.hmin * p.Cbar
        fl(C, r) = smooth_log(C) - smooth_log(C + (p.rent[r] - R0[r]) * h̲)
        parts(nd, C) = [nd.Λ[2] - nd.Λ[1], p.μ * (smooth_log(C[2]) - smooth_log(C[1])), p.μ * (fl(C[2], 2) - fl(C[1], 1)),
                        -p.μ * p.aH * (log(p.rent[2]) - log(p.rent[1])), p.B[2] - p.B[1], -(p.τmove[l, 2] - p.τmove[l, 1])]
        vT, vO = zeros(gr.nϵT, np), zeros(gr.nXO, np)
        for k in 1:gr.nϵT
            nd = teach_node(gr.ϵTgrid[k], zi, l, g, hh.Λ, p, s.gr)
            vT[k, :] .= parts(nd, consumption(nd, hh.sT[g, l, zi, k], hh.eT[g, l, zi, k], p))
        end
        for k in 1:gr.nXO
            nd = nonteach_node(gr.XOgrid[k, g], zi, l, g, hh.Λ, p, s.gr)
            vO[k, :] .= parts(nd, consumption(nd, hh.sO[g, l, zi, k], hh.eO[g, l, zi, k], p))
        end
        return vT, vO
    end
    numT, numO = zeros(np), zeros(np)
    wT_, wO_, mass_ = 0.0, 0.0, 0.0
    for l in 1:gr.L, zi in 1:gr.Nz, g in 1:2
        mass = w.Φ[zi, l] / 2
        iszero(mass) && continue
        sT, sO = node_parts(sol, g, l, zi)
        bT, bO = node_parts(w, g, l, zi)
        ωT = w.Pi_T[g, l, zi, :, 1] .* w.Pi_T[g, l, zi, :, 2]
        ωO = w.Pi_O[g, l, zi, :, 1] .* w.Pi_O[g, l, zi, :, 2]
        cm = choice_maps(w.hh, g, l, zi, gr)
        for j in 1:np
            iT, iO = integrate_choice(ωT .* (sT[:, j] .- bT[:, j]), ωO .* (sO[:, j] .- bO[:, j]), cm, gr)
            numT[j] += mass * iT
            numO[j] += mass * iO
        end
        iT, iO = integrate_choice(ωT, ωO, cm, gr)
        wT_ += mass * iT
        wO_ += mass * iO
        mass_ += mass * sum(integrate_choice(ones(gr.nϵT), ones(gr.nXO), cm, gr))
    end
    tot(v) = v[1] + v[2] + v[4] + v[5] + v[6]
    a, t, o = (numT .+ numO) ./ (wT_ + wO_), numT ./ wT_, numO ./ wO_
    d = Dict{String,Float64}()
    for (j, n) in enumerate(("lam", "cons", "floor", "rent", "amen", "move"))
        d["v_" * n] = a[j]; d["v_" * n * "_T"] = t[j]; d["v_" * n * "_O"] = o[j]
    end
    d["v_total"] = tot(a); d["v_total_T"] = tot(t); d["v_total_O"] = tot(o)
    d["v_pred_share"] = tot(numT .+ numO) / (sol.p.σν * mass_)
    d["v_marginal_mass"] = (wT_ + wO_) / mass_
    d["v_teacher_weight"] = wT_ / (wT_ + wO_)
    return d
end

"The outcomes of a solution (with its moments `m`) and its convergence record, as a flat Dict for cf.toml."
function outcomes(sol, m, bench; secs = NaN, iters_logged = 0, lasterr = NaN, floor_tol = FLOOR_MASS_TOL)
    p, gr = sol.p, sol.gr
    hb  = sol.housing
    st  = location_stats(sol)
    nTl = vec(sum(st.nT; dims = 1))
    d = Dict{String,Any}(
        "rent" => copy(p.rent), "dlogR" => log(p.rent[2] / p.rent[1]), "stock" => copy(hb.stock), "H" => copy(hb.H),
        "D" => p.hdiv, "D_implied" => hb.D_implied, "rentfund" => p.rentfund, "hsupply" => string(p.hsupply),
        "xiH" => copy(p.ξH), "t" => copy(sol.t), "kappa" => copy(p.κ), "B" => copy(p.B),
        "pay_mean" => st.pay ./ nTl, "log_pay_mean" => log.(st.pay ./ nTl), "gap_salary" => m.gap_salary,
        "adult_share" => collect(m.adult_share), "pupil_share" => collect(m.pop_share),
        "gap_pupils" => m.gap_pupils, "gap_adults" => m.gap_adults,
        "logQ" => log.(gr.Q), "gap_logQ" => m.gap_logQ, "gap_logQ_teach" => m.gap_logQ_teach,
        "n_teach" => nTl, "teachers_pp" => nTl ./ st.S, "gap_teachers_pp" => m.gap_teachers_pp,
        "logh_teacher" => st.logh ./ nTl, "gap_logh_teacher" => m.gap_logh_teacher, "teach_share" => m.teach_share,
        "score_gap" => m.score_gap, "gap_income" => m.gap_income,
        "city_share_by_parent_income" => collect(m.city_share_by_parent_income),
        "city_share_gradient" => m.city_share_gradient, "city_share_by_own_z" => collect(m.city_share_by_own_z),
        "city_share_gradient_z" => m.city_share_gradient_z, "poverty_gap" => m.poverty_gap,
        "move_rate" => m.move_rate, "mean_C" => m.mean_C, "wtp_share" => m.wtp_share,
        "floor_mass" => m.floor_mass, "infeasible_mass" => m.infeasible_mass,
        "housing_share" => m.housing_share, "housing_floor_share" => m.housing_floor_share,
        "mu" => p.μ, "aH" => p.aH, "hmin" => p.hmin, "sigma_nu" => p.σν,
        # convergence
        "converged" => sol.converged, "iters" => hasproperty(hb, :iters) ? hb.iters : iters_logged,
        "iters_logged" => iters_logged, "last_err" => lasterr, "seconds" => secs,
        "clear_resid" => maximum(abs, hb.resid), "rent_clear_gap" => maximum(abs, log.(hb.rent_clear ./ hb.rent)),
        "fund_resid" => p.rentfund ? hb.fund_resid : 0.0,
        "budget_resid" => maximum(abs, hb.budget_resid ./ hb.wagebill), "s_resid" => sol.s_resid,
        "tax_ok" => all(0 .< sol.t .< TAX_CAP - 1e-9),
        "floor_ok" => m.floor_mass + m.infeasible_mass ≤ floor_tol)
    try
        merge!(d, value_gap(sol, bench))
    catch e
        d["value_gap_error"] = sprint(showerror, e)
        println("  ⚠ value_gap failed: ", d["value_gap_error"])
    end
    return d
end

function write_toml(path, d)
    open(io -> TOML.print(io, d; sorted = true), path, "w")
end

function run_scenario(own, rest)
    case, scen = own["case"], own["scen"]
    isempty(case) && error("--case is required")
    haskey(SCENARIOS, scen) || error("--scen $scen: scenarios are $(SCEN_ORDER)")
    fit  = joinpath(own["fits"], case)
    out  = joinpath(own["out"], case, scen)
    mkpath(out)
    own["from-report"] && (isempty(rest) || error("--from-report: the options come from the report; got $(rest)");
                           rest = report_options(fit))
    opts = case_opts(rest)
    line = check_case_options(fit, opts)
    @printf("housing_counterfactual.jl  %s\n  case %s (%s), scenario %s%s\n  code %s\n  fit options: %s\n",
            Libc.strftime("%Y-%m-%d %H:%M:%S", time()), case, fit, scen,
            SCENARIOS[scen] === nothing ? "" : " = " * SCENARIOS[scen].label, CODE, strip(line))
    flush(stdout)
    ref = frozen_reference(something(opts["reference"], REFERENCE_FILE), SOLVER)
    (; base, meas, bounds, floor_tol) = problem_setup(opts, ref)
    grid   = NamedTuple(k => (k in (:Nz, :nϵT, :nXO, :maxit, :hh_maxit) ? Int(v) : v) for (k, v) in opts["grid"])
    solver = merge(SOLVER, grid)
    model  = SpatialModel(base, Symbol[]; meas, solver, floor_tol)
    θ = read_theta_dir(fit)
    for (name, v) in opts["fix"]
        θ[theta_index(name)] = v
    end
    external_start!(θ, bounds, base)
    # the benchmark, as the fit solved it, and its reproduction check
    tb = @elapsed (bench, m0) = solve_theta(model, θ)
    chk = moment_check(m0, joinpath(fit, "moments.toml"))
    write_toml(joinpath(out, "bench_check.toml"),
               Dict{String,Any}("max_abs" => chk.maxabs, "max_rel" => chk.maxrel, "worst_key" => chk.worst,
                                "n_keys" => chk.nkeys, "missing_keys" => chk.missing_keys, "tol" => BENCH_TOL,
                                "seconds" => tb, "iters" => bench.housing.iters, "fit" => fit,
                                "created" => Libc.strftime("%Y-%m-%d %H:%M:%S", time())))
    @printf("benchmark re-solved in %.1f s (%d iterations): %d saved keys, max |Δ| %.3e (%s), max rel %.3e; missing %s\n",
            tb, bench.housing.iters, chk.nkeys, chk.maxabs, chk.worst, chk.maxrel, isempty(chk.missing_keys) ? "none" : join(chk.missing_keys, ", "))
    flush(stdout)
    chk.maxabs ≤ BENCH_TOL || error("the benchmark does not reproduce $(fit)/moments.toml (max |Δ| $(chk.maxabs) at $(chk.worst)); no counterfactual run")
    vg0 = value_gap(bench, bench)               # the diagnostic at the benchmark itself: zero by construction
    @printf("value_gap at the benchmark: max |part| %.1e, mean π₁π₂ %.4f\n", maximum(abs, (v for (k, v) in vg0 if k ∉ ("v_marginal_mass", "v_teacher_weight"))), vg0["v_marginal_mass"])
    if scen == "bench"
        write_moments(joinpath(out, "moments.toml"), m0)
        d = outcomes(bench, m0, bench; secs = tb, iters_logged = bench.housing.iters, floor_tol)
        d["scenario"] = "bench"; d["label"] = "benchmark"
        write_toml(joinpath(out, "cf.toml"), d)
        println("benchmark written to ", out)
        return
    end
    sc = SCENARIOS[scen]
    p  = scenario_params(bench, sc)
    sv = merge(solver, (; maxit = own["maxit"]))
    sol, secs, nit, lasterr = logged_solve(p, sv, bench, joinpath(out, "solve.log"))
    m  = model_moments(sol, meas; hh_tol = solver.hh_tol, hh_maxit = solver.hh_maxit)
    ok = open(joinpath(out, "solve.log"), "a") do io      # its report appended to the solver trace
        redirect_stdout(io) do
            verify_solution(sol)
        end
    end
    d = outcomes(sol, m, bench; secs, iters_logged = nit, lasterr, floor_tol)
    d["scenario"] = scen; d["label"] = sc.label; d["verify_solution"] = ok
    d["shock"] = string(sc.shock); d["size"] = sc.size; d["supply"] = string(sc.supply)
    write_moments(joinpath(out, "moments.toml"), m)
    write_toml(joinpath(out, "cf.toml"), d)
    @printf("%s: converged %s in %d iterations (%.1f s), last err %.2e; R = %s (Δ log R₂/R₁ %+.5f), D = %.6f, t = %s\n",
            scen, sol.converged, d["iters"], secs, lasterr, fmtvec(sol.p.rent), d["dlogR"] - log(bench.p.rent[2] / bench.p.rent[1]),
            sol.p.hdiv, fmtvec(sol.t))
    @printf("  clearing max |log H/stock| %.2e, rent_clear gap %.2e, fund residual %.2e, school budget %.2e, (e, s) %.1e, verify %s\n",
            d["clear_resid"], d["rent_clear_gap"], d["fund_resid"], d["budget_resid"], sol.s_resid, ok)
    @printf("  suburban adult share %.5f → %.5f, pupils %.5f → %.5f; gap_logQ %.5f → %.5f\n",
            m0.adult_share[2], m.adult_share[2], m0.pop_share[2], m.pop_share[2], m0.gap_logQ, m.gap_logQ)
    sol.converged || println("  ⚠ the scenario did not converge in $(sv.maxit) iterations")
    println("written to ", out)
end

# ----------------------------------------------------------------------------- summary mode (no model code)
"Rows of the tables: label, key, index (nothing for a scalar), and how the change is shown (:diff or :dlog)."
const ROWS = [
    ("**Housing**", nothing, nothing, :head),
    ("R₁ (city rent)", "rent", 1, :dlog), ("R₂ (suburban rent)", "rent", 2, :dlog),
    ("log(R₂/R₁)", "dlogR", nothing, :diff),
    ("H₁ (city stock)", "stock", 1, :dlog), ("H₂ (suburban stock)", "stock", 2, :dlog),
    ("D (dividend per unit of tax base)", "D", nothing, :diff),
    ("**Schools' budget and pay**", nothing, nothing, :head),
    ("t₁ (city tax rate)", "t", 1, :diff), ("t₂ (suburban tax rate)", "t", 2, :diff),
    ("log mean teacher pay, suburb", "log_pay_mean", 2, :diff), ("log mean teacher pay, city", "log_pay_mean", 1, :diff),
    ("salary gap (gap_salary)", "gap_salary", nothing, :diff),
    ("**Population**", nothing, nothing, :head),
    ("suburban share of adults", "adult_share", 2, :diff), ("suburban share of pupils", "pupil_share", 2, :diff),
    ("enrollment gap (gap_pupils)", "gap_pupils", nothing, :diff),
    ("**School quality**", nothing, nothing, :head),
    ("log Q₁", "logQ", 1, :diff), ("log Q₂", "logQ", 2, :diff), ("Δ log Q (gap_logQ)", "gap_logQ", nothing, :diff),
    ("teachers per pupil gap (gap_teachers_pp)", "gap_teachers_pp", nothing, :diff),
    ("teachers' mean log h, city", "logh_teacher", 1, :diff), ("teachers' mean log h, suburb", "logh_teacher", 2, :diff),
    ("teachers' mean log h gap", "gap_logh_teacher", nothing, :diff),
    ("SEDA score-level gap (score_gap)", "score_gap", nothing, :diff),
    ("**Sorting**", nothing, nothing, :head),
    ("median earnings gap (gap_income)", "gap_income", nothing, :diff),
    ("city share, parental income T1", "city_share_by_parent_income", 1, :diff),
    ("city share, parental income T3", "city_share_by_parent_income", 3, :diff),
    ("city-share gradient T3 − T1 (income)", "city_share_gradient", nothing, :diff),
    ("city-share gradient T3 − T1 (own z)", "city_share_gradient_z", nothing, :diff),
    ("child-poverty gap", "poverty_gap", nothing, :diff),
    ("**Change in v₂ − v₁ (utils; π₁π₂-weighted, benchmark adults)**", nothing, nothing, :head),
    ("Δ(v₂ − v₁)", "v_total", nothing, :diff), ("  child value ΔΛ", "v_lam", nothing, :diff),
    ("  consumption μ Δlog C", "v_cons", nothing, :diff), ("    of which floor cost", "v_floor", nothing, :diff),
    ("  rent term −μ aH Δlog(R₂/R₁)", "v_rent", nothing, :diff), ("  amenity", "v_amen", nothing, :diff),
    ("Δ(v₂ − v₁), teachers", "v_total_T", nothing, :diff), ("Δ(v₂ − v₁), non-teachers", "v_total_O", nothing, :diff),
    ("first-order Δ suburban adult share, Σω Δv/(σν Σ mass)", "v_pred_share", nothing, :diff),
    ("**Floor (Stone–Geary)**", nothing, nothing, :head),
    ("mass at the floor (a feasible location exists)", "floor_mass", nothing, :diff),
    ("mass without a feasible location", "infeasible_mass", nothing, :diff),
    ("**Convergence**", nothing, nothing, :head),
    ("outer iterations", "iters", nothing, :none), ("last iteration's error", "last_err", nothing, :none),
    ("max |log H/stock| (clearing)", "clear_resid", nothing, :none), ("fund residual", "fund_resid", nothing, :none),
    ("school budget residual", "budget_resid", nothing, :none), ("seconds", "seconds", nothing, :none)]

getv(d, key, idx) = (v = get(d, key, NaN); v isa AbstractVector ? Float64(v[idx]) : v isa Bool ? Float64(v) : Float64(v))
fmt(x) = isnan(x) ? "" : (x == 0 ? "0" : abs(x) < 1e-3 || abs(x) ≥ 1e4 ? @sprintf("%.2e", x) : @sprintf("%.5f", x))
fmtd(x) = isnan(x) ? "" : (x == 0 ? "0" : abs(x) < 1e-4 ? @sprintf("%+.1e", x) : @sprintf("%+.5f", x))
change(a, b, kind) = kind === :dlog ? log(b / a) : b - a

function case_table(dir, case)
    res = Dict(s => TOML.parsefile(joinpath(dir, s, "cf.toml")) for s in SCEN_ORDER if isfile(joinpath(dir, s, "cf.toml")))
    haskey(res, "bench") || return nothing
    io = IOBuffer()
    b  = res["bench"]
    chk = isfile(joinpath(dir, "bench", "bench_check.toml")) ? TOML.parsefile(joinpath(dir, "bench", "bench_check.toml")) : Dict()
    @printf(io, "## %s\n\nBenchmark reproduction: %d saved keys, max |Δ| %.2e (%s). aH %.3f, hmin %.4f, %s, μ %.4f.\n\n",
            case, get(chk, "n_keys", 0), get(chk, "max_abs", NaN), get(chk, "worst_key", ""), b["aH"], b["hmin"],
            b["rentfund"] ? "rent fund" : "absentee owners", b["mu"])
    for (title, cols) in (("κ₂ × 1.10", ["A", "B", "C"]), ("κ₂ × 1.05 (linearity)", ["B5"]), ("B₂ + 0.05", ["aA", "aB", "aC"]))
        cols = [c for c in cols if haskey(res, c)]
        isempty(cols) && continue
        @printf(io, "### %s\n\n| outcome | benchmark | %s | %s |\n|---|---:|%s%s\n", title, join(cols, " | "),
                join(("Δ " * c for c in cols), " | "), repeat("---:|", length(cols)), repeat("---:|", length(cols)))
        for (lab, key, idx, kind) in ROWS
            if kind === :head
                @printf(io, "| %s |%s\n", lab, repeat(" |", 1 + 2 * length(cols)))
                continue
            end
            v0 = getv(b, key, idx)
            vs = [getv(res[c], key, idx) for c in cols]
            ds = kind === :none ? fill(NaN, length(cols)) : [change(v0, v, kind) for v in vs]
            @printf(io, "| %s%s | %s | %s | %s |\n", lab, kind === :dlog ? " (Δ log)" : "", fmt(v0),
                    join(fmt.(vs), " | "), join(fmtd.(ds), " | "))
        end
        println(io)
    end
    # capitalization
    sh(c) = getv(res[c], "adult_share", 2) - getv(b, "adult_share", 2)
    shp(c) = getv(res[c], "pupil_share", 2) - getv(b, "pupil_share", 2)
    dv(c, k) = getv(res[c], k, nothing) - getv(b, k, nothing)
    for (A, Bs) in (("A", ("B", "C")), ("aA", ("aB", "aC")))
        haskey(res, A) || continue
        println(io, "### Capitalization, $(A == "A" ? "κ₂ × 1.10" : "B₂ + 0.05")\n")
        @printf(io, "Given rents (%s): Δ suburban adult share %+.5f, pupils %+.5f; Δ(v₂ − v₁) %+.5f utils (%+.5f log consumption; π₁π₂-weighted).\n\n",
                A, sh(A), shp(A), dv(A, "v_total"), dv(A, "v_total") / b["mu"])
        for B in Bs
            haskey(res, B) || continue
            off = dv(B, "v_rent") + dv(B, "v_floor")
            @printf(io, "- %s: Δ log(R₂/R₁) %+.5f; surviving share of the adult response %.3f (pupils %.3f); rent offset %+.5f utils (rent term %+.5f, floor %+.5f; %+.5f log consumption) = %.3f of the given-rents Δ(v₂ − v₁)\n",
                    B, dv(B, "dlogR"), sh(B) / sh(A), shp(B) / shp(A), off, dv(B, "v_rent"), dv(B, "v_floor"), off / b["mu"],
                    -off / dv(A, "v_total"))
        end
        println(io)
    end
    if haskey(res, "B5") && haskey(res, "B")
        r = log(1.05) / log(1.10)
        println(io, "### Linearity (fixed stocks): Δ(κ₂ × 1.05)/Δ(κ₂ × 1.10), against log 1.05/log 1.10 = $(@sprintf("%.4f", r))\n")
        for (lab, key, idx) in (("log(R₂/R₁)", "dlogR", nothing), ("suburban adult share", "adult_share", 2),
                                ("t₂", "t", 2), ("gap_logQ", "gap_logQ", nothing), ("gap_teachers_pp", "gap_teachers_pp", nothing),
                                ("gap_income", "gap_income", nothing), ("Δ(v₂ − v₁)", "v_total", nothing))
            d10 = getv(res["B"], key, idx) - getv(b, key, idx)
            d5  = getv(res["B5"], key, idx) - getv(b, key, idx)
            @printf(io, "- %s: %+.5f vs %+.5f, ratio %.4f\n", lab, d5, d10, d5 / d10)
        end
        println(io)
    end
    return String(take!(io))
end

function run_summary(own)
    cases = isempty(own["cases"]) ? sort([d for d in readdir(own["out"]) if isdir(joinpath(own["out"], d))]) :
            split(own["cases"], ',')
    parts = String[]
    for c in cases
        t = case_table(joinpath(own["out"], c), c)
        t === nothing && (println("no benchmark for $c"); continue)
        write(joinpath(own["out"], c, "table.md"), t)
        push!(parts, t)
    end
    write(joinpath(own["out"], "summary.md"),
          "# Housing counterfactuals (housing_counterfactual.jl --summary, " * Libc.strftime("%Y-%m-%d %H:%M", time()) * ")\n\n" *
          join(parts, "\n"))
    println(join(parts, "\n"))
end

OWN["summary"] ? run_summary(OWN) : run_scenario(OWN, REST)
