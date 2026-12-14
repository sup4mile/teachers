# Spatial model of occupational choice, teacher spillovers and altruism
#
# Parents choose where their children attend school but pay none of their education
# costs (ε = 0). School quality shapes the next generation's skills, including those
# of future teachers.
#
# Start at `main` for a baseline run or `solve_ge` (§8) for the equilibrium loop.
#   1. `build_grids` (§2) uses current teacher inputs, populations and taxes.
#   2. `solve_household` (§6) chooses schooling time s and goods e (§3).
#      It integrates over occupations (§4) to update parental valuations Λ (§5)
#      and repeats until occupation values converge.
#   3. `stationary_phi` and `aggregate_sums` (§7) update the population, teacher
#      inputs and local budgets. `solve_ge` adjusts the guesses and repeats.
#   4. `verify_solution` and `report_ge` (§9) check and summarise the result.
#
# A cell groups people by gender g, birthplace l and ability index zi. Within a
# cell, ϵ denotes an occupation shock. T denotes teaching and O the best outside
# option. `gr` holds grids and shock distributions, `hh` household policies and
# `sol` the equilibrium.
#
# See notes/spatial_teachers_model_eps0.md for derivations,
# spatial_continuous_script.jl for tests and calibration/README.md for estimation.

using LinearAlgebra
using Printf
using Optim
using Dierckx
using QuadGK
using Distributions

const C_FLOOR = 1e-6    # consumption below which smooth_log is linearised
const M_FLOOR = 1e-8    # population floor in Q_l (guards 0/0 if a location empties)
const TAX_CAP = 0.9     # local tax rates are clamped to [0, TAX_CAP]

"log(C), continued linearly below δ so the optimiser always sees a finite gradient."
@inline smooth_log(C, δ = C_FLOOR) = C > δ ? log(C) : log(δ) + (C - δ) / δ

is_log_kernel(ψ) = isapprox(ψ, 1.0; atol = 1e-10)

"""
    warm(h, ψ, href)

Warm-glow kernel f(h) = ((h/href)^{1−ψ} − 1)/(1−ψ), with the log limit at ψ = 1.
ψ < 1 makes f convex in log h, so the value of a better school rises with the
child's ability. `expm1` avoids cancellation as ψ → 1.
"""
@inline warm(h, ψ, href) = is_log_kernel(ψ) ? log(h / href) :
                           expm1((1 - ψ) * log(h / href)) / (1 - ψ)

# -----------------------------------------------------------------------------
# 1. Parameters
#
# `Params()` uses moving costs in goods and linear warm glow. The regression
# benchmark `nesting_params()` uses moving costs in utility and log warm glow. See
# `check_params` for restrictions on combining extensions.
#
# The benchmark fixes mean child human capital and consumption at Nz = 5 and nϵT =
# nXO = 48. MCOST_BENCH matches the utility cost at that consumption level (μ = 1).
# -----------------------------------------------------------------------------
const TAUMOVE_BENCH = 0.20
const HBAR_BENCH    = 0.1685483614
const CBAR_BENCH    = 0.1619724217
const MCOST_BENCH   = (1 - exp(-TAUMOVE_BENCH / 1.0)) * CBAR_BENCH

"L×L matrix with `x` off the diagonal and zeros on it."
offdiag(x, L) = [l == lp ? 0.0 : Float64(x) for l in 1:L, lp in 1:L]

Base.@kwdef struct Params
    # Occupations and technology
    T::Int             = 1             # index of teaching within 1:I
    A::Vector{Float64} = [NaN, 1.5]    # productivity of non-teaching occupations (A[T] unused)
    α::Float64 = 0.30                  # ability elasticity of human capital
    φ::Float64 = 0.40                  # time (s) elasticity of human capital
    η::Float64 = 0.20                  # goods (e) elasticity of human capital
    σ::Float64 = 0.25                  # curvature of the teacher-quality index Q
    γ::Float64 = 0.80                  # human-capital elasticity of the teaching wage
    β::Float64 = 0.15                  # teacher input aggregates h_eff^(β/σ)
    ψa::Float64 = 0.0                  # elasticity of school quality in peer input P
    peer_input::Symbol = :ability      # student ability or adult human capital (:hc)
    peer_total::Bool   = false         # multiply the geometric mean by group size
    κ::Vector{Float64} = [0.75, 0.9]   # teaching-wage shifter by location

    # Preferences
    μ::Float64    = 1.00               # weight on log consumption
    λ::Float64    = 0.70               # altruism weight on the warm glow f(h')
    ψ::Float64    = 0.0                # warm-glow curvature (ψ = 1: log kernel)
    href::Float64 = HBAR_BENCH         # warm-glow normalisation (fixed, not solved in GE)

    # Residence and moving costs
    B::Vector{Float64}     = [0.0, 0.1]              # amenity by location
    σν::Float64            = 0.20                    # scale of the Gumbel location taste shock
    τmove::Matrix{Float64} = zeros(2, 2)             # utility cost of moving l → l'
    mcost::Matrix{Float64} = offdiag(MCOST_BENCH, 2) # goods cost of moving l → l'
    Cbar::Float64          = CBAR_BENCH              # consumption level `mcost` is denominated at
    pres::Vector{Float64}  = [0.0, 0.0]              # recurring goods cost of residence in l'
    Bz::Vector{Float64}    = [0.0, 0.0]              # taste for l' per unit of log z

    # Teaching requirements and subsistence
    sT_min::Float64        = 0.0                     # minimum schooling time for teachers
    cT::Float64            = 0.0                     # non-pecuniary cost of teaching (utils)
    cTz::Float64           = 0.0                     # its gradient per unit of log z
    csub::Float64          = 0.0                     # subsistence in units of Cbar

    # Wedges by occupation and gender
    τω::Matrix{Float64} = [0.0 0.0; 0.0 0.1]   # labour-income wedge, leaving a share 1 − τω
    τe::Matrix{Float64} = [0.0 0.0; 0.0 0.0]   # education wedge, raising goods cost to (1 + τe)e

    # Ability and population
    ρz::Float64   = 0.9                # AR(1) persistence of log z
    σξ::Float64   = 0.20               # AR(1) innovation std of log z
    σϵ::Float64   = 0.30               # std of log ϵ (iid across occupations)
    Mtot::Float64 = 2.0                # total population, both genders

    # Residence and workplace (§3b). When enabling split, set σw ≤ σν.
    split::Bool           = false      # workers choose a residence r and a workplace w
    σw::Float64           = 0.25       # workplace logit scale, requires 0 < σw ≤ σν
    τk::Float64           = 0.0        # commuting loss as a share of after-tax earnings
    jobs::Vector{Float64} = [0.5, 0.5] # non-teaching job shares by workplace
    BT::Vector{Float64}   = zeros(2)   # utility of teaching at workplace w
    κc::Float64           = 0.0        # utility cost of commuting in addition to τk
    fte_rule::Float64     = NaN        # log staffing gap per pupil targeted via BT[2] (NaN disables)

    # Education before occupation (§3c)
    college::Bool = false              # choose a BA (d = 1) or no BA (d = 0) before shocks ϵ
    sBA::Float64  = 16 / 25            # BA floor and non-BA cap on s, also the pay reference
    ρc::Float64   = 0.0                # BA log wage premium outside teaching
    ρT0::Float64  = 0.0                # log pay penalty of a teacher without a BA
    ϑs::Float64   = 0.0                # extra pay elasticity in s for BA teachers
    Fc::Float64   = 0.0                # BA tuition in units of Cbar
    cC::Float64   = 0.0                # utility cost of a BA, common to every BA holder
    cCz::Float64  = 0.0                # its gradient per unit of log z
    σd::Float64   = 0.25               # scale of the college taste shock
    sT0::Float64  = 0.0                # time-share floor of a teacher without a BA (0: none)
    cT0::Float64  = 0.0                # extra non-pecuniary cost of teaching without a BA (utils)
    Bd::Vector{Float64} = [0.0, 0.0]   # residence amenity for BA holders, also affects BA choice

    # Income and residence choice
    By::Vector{Float64} = [0.0, 0.0]   # residence taste per log point of predicted income
    lyref::Float64      = NaN          # fixed log income reference required when By ≠ 0
    lyT_fixed::Float64  = NaN          # override teacher log income in By only (NaN uses own)

    # Fertility (§3d)
    pkid::Float64       = 1.0          # share of adults with children (1 disables the shock)
    pkid_z::Float64     = 0.0          # fertility logit slope per stationary SD of log z

    # Teacher salary schedule
    schedT::Float64     = NaN          # total pay elasticity in s without college (NaN disables)

    # Constant class size and random assignment (§3e)
    ccs::Bool           = false        # equal class sizes within each location
    ccs_nq::Int         = 3            # quadrature nodes for log quality (1 uses its mean)
    ccs_draws::Int      = 1            # independent teachers per student
    ccs_rho::Float64    = 1.0          # reliability ρ scales log effectiveness variance by 1/ρ²

    # Housing (§7b). Set aH or hmin above zero to enable.
    aH::Float64            = 0.0          # housing share of spending above the floor
    hmin::Float64          = 0.0          # housing floor in units of Cbar at unit rent
    rent::Vector{Float64}  = [1.0, 1.0]   # rents by residence, initial guesses under :stock
    hsupply::Symbol        = :rents       # :rents fixes rents, :stock solves for them
    hstock::Vector{Float64} = [NaN, NaN]  # supply at rent0 under :stock
    rent0::Vector{Float64} = [1.0, 1.0]   # benchmark rents
    ξH::Vector{Float64}    = [0.0, 0.0]   # local supply elasticities (0 fixes stock)
    rentfund::Bool         = false        # redistribute rents in proportion to taxable income
    hdiv::Float64          = 0.0          # dividend per taxable dollar, solved when rentfund is on

    # Teacher effectiveness h_eff = h_T z^{−(1−ωz)α} for Q and the CFR experiment
    ωz::Float64   = 1.0

    # Calibration metadata only
    occ_sample::Symbol = :acs2009_13   # sample for occupational moments
    move_util::Bool = false            # interpret the fitted moving cost in utility units
end

"""
    Params(I, L; ...)

Build defaults for `I` occupations and `L` locations. Location 1 uses the base
values of κ and B. The rest share `κ_other` and `B_other`. Only `τω[2, 2]` gets
`τω_other`. Keywords override the defaults.

`mcost_off` is in goods. Use `redenominate_move_cost` to convert utility costs at a
different consumption level.
"""
function Params(I::Int, L::Int;
                T::Int = 1,
                A_other::Float64 = 1.5,
                κ_base::Float64 = 0.75, κ_other::Float64 = 0.9,
                B_base::Float64 = 0.0,  B_other::Float64 = 0.1,
                τmove_off::Float64 = 0.0,
                mcost_off::Float64 = MCOST_BENCH,
                τω_other::Float64 = 0.1,
                kwargs...)
    A = fill(A_other, I)
    A[T] = NaN
    τω = zeros(I, 2)
    I ≥ 2 && (τω[2, 2] = τω_other)
    defaults = (; T, A, τω, τe = zeros(I, 2),
                κ = vcat(κ_base, fill(κ_other, L - 1)),
                B = vcat(B_base, fill(B_other, L - 1)),
                τmove = offdiag(τmove_off, L), mcost = offdiag(mcost_off, L),
                pres = zeros(L), Bz = zeros(L), Bd = zeros(L), By = zeros(L), jobs = fill(1.0 / L, L), BT = zeros(L),
                rent = ones(L), hstock = fill(NaN, L), rent0 = ones(L), ξH = zeros(L))
    return Params(; merge(defaults, NamedTuple(kwargs))...)
end

"""
    nesting_params(; kwargs...)

Regression benchmark with utility moving costs and log warm glow. This fixes the
reference levels HBAR_BENCH and CBAR_BENCH.
"""
function nesting_params(; kwargs...)
    defaults = (; τmove = offdiag(TAUMOVE_BENCH, 2), mcost = zeros(2, 2),
                ψ = 1.0, href = 1.0, Cbar = 1.0)
    return Params(; merge(defaults, NamedTuple(kwargs))...)
end

"Copy of `p` with the named fields replaced."
with_params(p::Params; kwargs...) =
    Params(; merge(NamedTuple(k => getfield(p, k) for k in fieldnames(Params)),
                   NamedTuple(kwargs))...)

"""
    redenominate_move_cost(p, Cbar) -> Params

Replace utility costs with goods costs m = (1 − exp(−τmove/μ)) Cbar. At consumption
`Cbar`, moving reduces utility by the same amount under either convention.
"""
function redenominate_move_cost(p::Params, Cbar::Float64)
    L = length(p.B)
    m = [(1 - exp(-p.τmove[l, lp] / p.μ)) * Cbar for l in 1:L, lp in 1:L]
    m[diagind(m)] .= 0.0
    return with_params(p; τmove = zeros(L, L), mcost = m, Cbar)
end

function check_params(p::Params)
    I, L = length(p.A), length(p.B)
    @assert I ≥ 2 && 1 ≤ p.T ≤ I "need a teaching and at least one non-teaching occupation"
    @assert length(p.κ) == L && size(p.τmove) == (L, L) && size(p.mcost) == (L, L) &&
            length(p.pres) == L && length(p.Bz) == L && length(p.Bd) == L && length(p.By) == L &&
            size(p.τω) == (I, 2) && size(p.τe) == (I, 2) "Params dimensions are inconsistent"
    @assert all(iszero, diag(p.mcost)) "mcost must have a zero diagonal"
    @assert 0.0 ≤ p.sT_min < 1.0 "sT_min must lie in [0, 1)"
    @assert p.csub ≥ 0.0 "csub must be nonnegative"
    @assert isfinite(p.ψa) "ψa must be finite"
    @assert p.peer_input in (:ability, :hc) "peer_input must be :ability (the students' ability) or :hc (the adults' human capital), got :$(p.peer_input)"
    @assert 0.0 ≤ p.τk < 1.0 "τk must lie in [0, 1)"
    @assert p.κc ≥ 0.0 && isfinite(p.κc) "κc must be nonnegative and finite"
    @assert all(isfinite, p.Bd) "Bd must be finite"
    @assert all(isfinite, p.By) "By must be finite"
    @assert all(iszero, p.By) || isfinite(p.lyref) "the income-graded taste By ≠ 0 needs its frozen reference lyref (--external lyref=…)"
    @assert !isinf(p.lyT_fixed) "lyT_fixed must be finite (NaN: off)"
    @assert 0.0 < p.pkid ≤ 1.0 "pkid, the probability of having a child, must lie in (0, 1] (1: off)"
    @assert isfinite(p.pkid_z) "pkid_z must be finite"
    @assert iszero(p.pkid_z) || p.pkid < 1.0 "pkid_z, the ability gradient of the fertility shock, needs pkid < 1"
    # Fertility selection changes the stationary ability distribution used to centre
    # peer effects.
    @assert iszero(p.pkid_z) || iszero(p.ψa) "pkid_z ≠ 0 is not implemented with peer effects (ψa ≠ 0)"
    if !isnan(p.fte_rule)
        @assert isfinite(p.fte_rule) "fte_rule must be finite (NaN: off)"
        @assert p.split && L == 2 "the teacher-demand closure (fte_rule) needs the split and two locations"
    end
    @assert all(≥(0.0), p.jobs) && isapprox(sum(p.jobs), 1.0; atol = 1e-12) "jobs must be nonnegative shares summing to one"
    if p.split
        @assert length(p.jobs) == L && length(p.BT) == L "the split needs one `jobs` and one `BT` entry per location"
        @assert 0.0 < p.σw ≤ p.σν "σw must lie in (0, σν]: σw = ρw σν with 0 < ρw ≤ 1"
    end
    @assert 0.0 ≤ p.sBA < 1.0 "sBA must lie in [0, 1)"
    @assert p.σd > 0.0 && p.Fc ≥ 0.0 && p.ϑs ≥ 0.0 && p.ωz ≥ 0.0 "σd must be positive; Fc, ϑs and ωz nonnegative"
    p.college && !iszero(p.ϑs) && @assert p.sBA > 0.0 "the salary schedule (s/sBA)^ϑs needs sBA > 0"
    if !isnan(p.schedT)
        @assert isfinite(p.schedT) && p.schedT > 0.0 "schedT, the schedule's pay elasticity in s, must be positive and finite (NaN: off)"
        @assert !p.college "schedT is the schedule without college; under `college` the BA teachers' schedule is ϑs"
        @assert p.sBA > 0.0 "the salary schedule schedT is normalised at s = sBA, which must be positive"
    end
    # College under constant class size would require draw-specific BA choices.
    @assert !(p.ccs && p.college) "constant class size (ccs) is not implemented with `college`: the college choice would need P₁ by teacher draw"
    @assert p.ccs_nq ≥ 1 "ccs_nq, the number of Gauss nodes of the teacher-draw rule, must be at least 1"
    @assert p.ccs_draws ≥ 1 "ccs_draws, the number K_d of independent teacher draws, must be at least 1"
    @assert 0.0 < p.ccs_rho ≤ 1.0 "ccs_rho, the CFR reliability of teacher effectiveness, must lie in (0, 1] (1: no ν)"
    @assert 0.0 ≤ p.sT0 < 1.0 "sT0 must lie in [0, 1)"
    p.college && p.sBA > 0.0 && @assert p.sT0 ≤ p.sBA "the floor of non-BA teachers, sT0, may not exceed the BA schooling sBA (their cap)"
    # Housing supply and rent redistribution
    @assert 0.0 ≤ p.aH < 1.0 "aH, the budget share of housing, must lie in [0, 1) (0 with hmin = 0: off)"
    @assert p.hmin ≥ 0.0 && isfinite(p.hmin) "hmin, the housing floor in units of Cbar, must be nonnegative and finite"
    @assert p.hsupply in (:rents, :stock) "hsupply must be :rents (rents given) or :stock (stocks given, rents clear), got :$(p.hsupply)"
    @assert p.hdiv ≥ 0.0 && isfinite(p.hdiv) "hdiv, the rent fund's dividend per unit of taxable income, must be nonnegative and finite"
    if housing_on(p)
        @assert length(p.rent) == L && all(r -> isfinite(r) && r > 0.0, p.rent) "rent needs one positive, finite entry per location"
    end
    @assert !p.rentfund || housing_on(p) "the rent fund (rentfund) needs the housing sector (aH > 0 or hmin > 0)"
    @assert iszero(p.hdiv) || housing_on(p) "hdiv, the rent fund's dividend, needs the housing sector (aH > 0 or hmin > 0): without rents it is unfunded income"
    if p.hsupply === :stock
        @assert p.aH > 0.0 "hsupply = :stock needs aH > 0: with aH = 0 housing demand does not depend on the rent, and none clears the market at given residents"
        @assert length(p.hstock) == L && all(h -> isfinite(h) && h > 0.0, p.hstock) "hsupply = :stock needs the stocks hstock, one positive entry per location (invert them at benchmark rents: `housing_stock_params`)"
        @assert length(p.rent0) == L && all(r -> isfinite(r) && r > 0.0, p.rent0) "rent0, the benchmark rents of the supply curve, needs one positive entry per location"
        @assert length(p.ξH) == L && all(x -> isfinite(x) && x ≥ 0.0, p.ξH) "ξH, the housing-supply elasticities, needs one nonnegative entry per location"
    end
    # The X_O* collapse needs a common τe across non-teaching occupations.
    nonteach = [i for i in 1:I if i != p.T]
    @assert all(p.τe[i, g] == p.τe[nonteach[1], g] for i in nonteach, g in 1:2) "τe must be common across non-teaching occupations"
    return nothing
end

# -----------------------------------------------------------------------------
# 2. Discretisation
# -----------------------------------------------------------------------------
"Rouwenhorst discretisation of log z' = ρ log z + σξ, ξ ~ N(0,1). Returns (z, Π)."
function rouwenhorst(N::Int, ρ::Float64, σ::Float64)
    q = (1 + ρ) / 2
    Π = [q 1-q; 1-q q]
    for n in 3:N
        Πp = Π
        Π = zeros(n, n)
        @views Π[1:n-1, 1:n-1] .+= q     .* Πp
        @views Π[1:n-1, 2:n  ] .+= (1-q) .* Πp
        @views Π[2:n  , 1:n-1] .+= (1-q) .* Πp
        @views Π[2:n  , 2:n  ] .+= q     .* Πp
        @views Π[2:n-1, :]     ./= 2
    end
    zmax = sqrt(N - 1) * σ / sqrt(1 - ρ^2)
    return exp.(range(-zmax, zmax; length = N)), Π
end

"Stationary distribution π = πΠ of a row-stochastic matrix, by power iteration."
function stationary(Π; tol = 1e-12, max_iter = 10_000)
    π = fill(1 / size(Π, 1), size(Π, 1))
    for _ in 1:max_iter
        π_new = vec(π' * Π)
        converged = maximum(abs, π_new .- π) < tol
        π = π_new
        converged && break
    end
    return π ./ sum(π)
end

"""
    fertility_probs(p, z, Πz) -> Vector

Return parenthood probabilities pk(z). With `pkid_z` nonzero, use a logit in
standardised log ability. Each parent has 1/pkid children, so diag(pk(z)) Πz / pkid
must have leading eigenvalue one. Bisect on the intercept to keep the population
stationary and the parent share at `pkid`.
"""
function fertility_probs(p::Params, z, Πz)
    iszero(p.pkid_z) && return fill(p.pkid, length(z))
    erg = stationary(Πz)
    lz  = log.(z)
    m   = dot(erg, lz)
    x   = (lz .- m) ./ sqrt(dot(erg, (lz .- m) .^ 2))
    pk(a) = @. 1 / (1 + exp(-(a + p.pkid_z * x)))
    root(a) = maximum(real, eigvals(Diagonal(pk(a)) * Πz))
    lo, hi = -50.0, 50.0                          # ρ rises in a from 0 to 1
    while hi - lo > 1e-13
        mid = (lo + hi) / 2
        root(mid) < p.pkid ? (lo = mid) : (hi = mid)
    end
    return pk((lo + hi) / 2)
end

"Force a vector to be strictly increasing (for spline inversion)."
function make_increasing(v::AbstractVector)
    w = collect(float.(v))
    @inbounds for i in 2:length(w)
        w[i] = max(w[i], w[i-1] + 1e-12)
    end
    return w
end

"""
    build_grids(p; H̃T, M, t, la, Nz, nϵT, nXO, q_lo, q_hi, ccs, pad)

Build the state grids and shock distributions at the current aggregates.

- `z`, `Πz` and `pk` give ability, its transition matrix and parenthood
   probabilities.
- `Q = QT .* exp.(ψa .* la)` combines teacher quality with log peer input `la`. `PT`
   gives pupil shares for workplace choice.
- `dT` describes teaching shocks ϵ_T. `dO[i,g]` describes outside income capacity
   Θᵢϵᵢ^α, where Θᵢ = (1 − τωᵢ)Aᵢ. `logΘ` recovers skills from capacity.
- `ϵTgrid` and `XOgrid[:,g]` span quantiles of ϵ_T and the maximum outside capacity.
   Equal log spacing resolves the upper tail where many teachers enter. Splines and
   quadrature use `lϵT` and `lXO` in logs.

With equal class sizes, `ccs_grids` (§3e) widens the grids by `pad` and supplies a
shock distribution for each teacher draw.
"""
function build_grids(p::Params; H̃T, M, t, la = zeros(length(p.B)), Nz = 5, nϵT = 64, nXO = 64,
                     q_lo = 1e-5, q_hi = 1 - 1e-6, ccs = nothing, pad = 0.0)
    I, L = length(p.A), length(p.B)
    z, Πz = rouwenhorst(Nz, p.ρz, p.σξ)
    # Spline integration can give slightly negative teacher input in nearly empty
    # locations. Floor it before raising it to σ.
    QT = p.ccs ? exp.(ccs_lQT(p, ccs, H̃T, M)) : (2 .* max.(H̃T, M_FLOOR) ./ max.(M, M_FLOOR)) .^ p.σ
    Q  = iszero(p.ψa) ? copy(QT) : QT .* exp.(p.ψa .* la)

    dT     = LogNormal(-p.σϵ^2 / 2, p.σϵ)
    ϵTgrid = exp.(range(log(quantile(dT, q_lo)), log(quantile(dT, q_hi)), nϵT))

    nonteach = [i for i in 1:I if i != p.T]
    dO   = Matrix{LogNormal{Float64}}(undef, I, 2)
    logΘ = fill(NaN, I, 2)
    for g in 1:2, i in nonteach
        logΘ[i, g] = log((1 - p.τω[i, g]) * p.A[i])
        dO[i, g]   = LogNormal(logΘ[i, g] - p.α * p.σϵ^2 / 2, p.α * p.σϵ)
    end

    XOgrid = Matrix{Float64}(undef, nXO, 2)
    for g in 1:2
        lo = quantile_xo(dO, nonteach, g, q_lo)
        hi = quantile_xo(dO, nonteach, g, q_hi)
        XOgrid[:, g] = exp.(range(log(lo), log(hi), nXO))
    end
    p.ccs && return ccs_grids(p, (; z, Πz, Nz, Q, QT, la = collect(Float64, la), t, I, L, ϵTgrid, XOgrid, logΘ, nonteach,
                                    PT = max.(M, M_FLOOR) ./ sum(max.(M, M_FLOOR)), pk = fertility_probs(p, z, Πz)), ccs, pad)
    return (; z, Πz, Nz, Q, QT, la = collect(Float64, la), t, I, L, dT, ϵTgrid, dO, XOgrid,
              lϵT = log.(ϵTgrid), lXO = log.(XOgrid),
              logΘ, nonteach, nϵT, nXO, PT = max.(M, M_FLOOR) ./ sum(max.(M, M_FLOOR)),
              pk = fertility_probs(p, z, Πz))
end

"""
    quantile_xo(dO, nonteach, g, q)

Find the q-quantile of maximum outside capacity by bisection in log space. The
largest individual q-quantile bounds it below. The union bound gives the upper
bracket at 1 − (1 − q)/n.
"""
function quantile_xo(dO, nonteach, g, q)
    isone(length(nonteach)) && return quantile(dO[nonteach[1], g], q)
    n = length(nonteach)
    a = log(maximum(quantile(dO[i, g], q) for i in nonteach))
    b = log(maximum(quantile(dO[i, g], 1 - (1 - q) / n) for i in nonteach))
    while b - a > 1e-12 * max(1.0, abs(a))
        c = (a + b) / 2
        prod(cdf(dO[i, g], exp(c)) for i in nonteach) < q ? (a = c) : (b = c)
    end
    return exp((a + b) / 2)
end

"The CDF of maximum outside capacity is the product of individual CDFs."
@inline Fxo(gr, g, x) = prod(cdf(gr.dO[i, g], x) for i in gr.nonteach)

"Compute the density f = F · Σᵢ fᵢ/Fᵢ in one pass over outside occupations."
function fxo(gr, g, x)
    F = 1.0
    ratio_sum = 0.0
    for i in gr.nonteach
        Fi = cdf(gr.dO[i, g], x)
        F *= Fi
        Fi > 0.0 && (ratio_sum += pdf(gr.dO[i, g], x) / Fi)
    end
    return F <= 0.0 ? 0.0 : F * ratio_sum
end

"""
    argmax_mean(f, gr, g, x)

E[f(log Θ_{i*}) | X_O* = x], where i* is the non-teaching occupation attaining the
max. P(i* = i | X_O* = x) ∝ f_i(x)/F_i(x). Exact (degenerate) with one
non-teaching occupation.
"""
function argmax_mean(f, gr, g, x)
    (; nonteach, dO, logΘ) = gr
    i0 = nonteach[1]
    isone(length(nonteach)) && return f(logΘ[i0, g])
    num = den = 0.0
    for i in nonteach
        w = pdf(dO[i, g], x) / max(cdf(dO[i, g], x), 1e-300)
        num += w * f(logΘ[i, g])
        den += w
    end
    return den > 0.0 ? num / den : f(logΘ[i0, g])
end

"E[Θ_{i*}^{−(1−ψ)} | X_O* = x]."
EΘpow(gr, g, x, ψ) = argmax_mean(lθ -> exp(-(1 - ψ) * lθ), gr, g, x)

"Expected shock in the winning outside occupation given maximum capacity x."
Eϵ_nonteach(gr, g, x, α) = x^(1 / α) * argmax_mean(lθ -> exp(-lθ / α), gr, g, x)

# -----------------------------------------------------------------------------
# 3. Household choices at one shock grid point
#
# At a given shock and occupation, choose schooling time s and goods e before
# choosing a destination. Income scales with (s^φ e^η)^γb, where γb = γ for teaching
# and 1 otherwise. A salary schedule adds a factor s^ϑs.
#
# `consumption` returns spending left after education and fixed costs. Households
# value its log plus location tastes and, for parents, the child's prospects Λ. A
# `Node` has one entry per destination. A `NestedNode` uses residence and workplace
# pairs (§3b).
# -----------------------------------------------------------------------------
"Inputs to the household problem for one occupation and shock."
abstract type AbstractNode end

struct Node <: AbstractNode
    c::Vector{Float64}    # income coefficient c_{l'}
    γb::Float64           # income elasticity of s^φ e^η
    τe::Float64           # education barrier
    m::Vector{Float64}    # fixed goods costs by destination
    Λ::Vector{Float64}    # parent tastes and altruism by residence
    l::Int                # birth location
    smin::Float64         # minimum schooling time
    smax::Float64         # maximum schooling time (Inf if uncapped)
    ϑs::Float64           # extra pay elasticity in s
    Λ0::Vector{Float64}   # childless tastes, unused at pk = 1
    pk::Float64           # probability of becoming a parent given z
end

"Baseline schooling bounds and pay schedule."
Node(c, γb, τe, m, Λ, l, smin) = Node(c, γb, τe, m, Λ, l, smin, Inf, 0.0)

"Default to universal parenthood."
Node(c, γb, τe, m, Λ, l, smin, smax, ϑs) = Node(c, γb, τe, m, Λ, l, smin, smax, ϑs, Λ, 1.0)

"""
    fertile(p) -> Bool

True when some adults have no children and omit altruism from location choice.
"""
fertile(p::Params) = p.pkid < 1.0

"""
    childless_term(Λz, zi, p, gr) -> Vector

Start childless adults with ability tastes only. Education and income tastes enter
both types later.
"""
childless_term(Λz, zi, p::Params, gr) = fertile(p) ? p.Bz .* log(gr.z[zi]) : Λz

"""
    goods_cost(l, p)

Fixed goods costs by residence include moving, access, subsistence and minimum
housing. These costs enter both consumption and the time choice through Ξ.
"""
goods_cost(l, p::Params) = iszero(p.hmin) ? p.mcost[l, :] .+ p.pres .+ p.csub * p.Cbar :
                           p.mcost[l, :] .+ p.pres .+ p.csub * p.Cbar .+ (p.hmin * p.Cbar) .* p.rent

"""
    housing_on(p) -> Bool

Enable housing with a positive expenditure share or housing floor.
"""
housing_on(p::Params) = p.aH > 0.0 || p.hmin > 0.0

"""
    housing_ge(p) -> Bool

True when the solver must update rents or the rent dividend in equilibrium.
"""
housing_ge(p::Params) = housing_on(p) && (p.hsupply === :stock || p.rentfund)

"""
    amenity(p) -> Vector

Residence amenity net of the rent term in indirect utility, Bᵣ − μ aH log Rᵣ.
"""
amenity(p::Params) = iszero(p.aH) ? p.B : p.B .- (p.μ * p.aH) .* log.(p.rent)

"""
    net_rate(t, p)

Share of taxable income retained after local tax and the untaxed rent dividend.
"""
@inline net_rate(t, p::Params) = iszero(p.hdiv) ? 1 - t : 1 - t + p.hdiv

"""
    teach_node(ϵT, zi, l, g, Λ, p, gr; d)
    nonteach_node(XO, zi, l, g, Λ, p, gr; d)

Build a location problem for teaching shock ϵT or best outside capacity XO. Apply
education branch `d` before computing income tastes so predicted pay includes
credentials.
"""
function teach_node(ϵT, zi, l, g, Λ, p::Params, gr; d = nothing)
    nd = p.split ? nested_teach_node(ϵT, zi, l, g, Λ, p, gr) : plain_teach_node(ϵT, zi, l, g, Λ, p, gr)
    nd = p.college ? with_education(nd, p, d, :teach) : nd
    return isnan(p.lyT_fixed) ? income_taste(nd, p, gr) : income_taste(nd, p, gr; ly = p.lyT_fixed)
end

function nonteach_node(XO, zi, l, g, Λ, p::Params, gr; d = nothing)
    nd = p.split ? nested_nonteach_node(XO, zi, l, g, Λ, p, gr) : plain_nonteach_node(XO, zi, l, g, Λ, p, gr)
    nd = p.college ? with_education(nd, p, d, :nonteach) : nd
    return income_taste(nd, p, gr)
end

"""
    teach_schedule(p) -> (scale, ϑ)

Outside the college model, set ϑ = schedT − γφ so κ h^γ (s/sBA)^ϑ has total
schooling elasticity `schedT`. Return the scale sBA^(−ϑ) and ϑ, or (1, 0) when
disabled.
"""
teach_schedule(p::Params) = isnan(p.schedT) || p.college ? (1.0, 0.0) :
    (ϑ = p.schedT - p.γ * p.φ; (p.sBA^(-ϑ), ϑ))

"The baseline teaching node (§3)."
function plain_teach_node(ϵT, zi, l, g, Λ, p::Params, gr)
    k = (1 - p.τω[p.T, g]) * (gr.Q[l] * (gr.z[zi] * ϵT)^p.α)^p.γ
    c = [net_rate(gr.t[lp], p) * p.κ[lp] * k for lp in 1:gr.L]
    Λz = Λ[zi, :] .+ p.Bz .* log(gr.z[zi])
    isnan(p.schedT) && return Node(c, p.γ, p.τe[p.T, g], goods_cost(l, p), Λz, l,
                                   p.sT_min, Inf, 0.0, childless_term(Λz, zi, p, gr), gr.pk[zi])
    scale, ϑ = teach_schedule(p)
    return Node(c .* scale, p.γ, p.τe[p.T, g], goods_cost(l, p), Λz, l,
                p.sT_min, Inf, ϑ, childless_term(Λz, zi, p, gr), gr.pk[zi])
end

"The baseline non-teaching node (§3)."
function plain_nonteach_node(XO, zi, l, g, Λ, p::Params, gr)
    k = gr.Q[l] * gr.z[zi]^p.α * XO
    c = [net_rate(gr.t[lp], p) * k for lp in 1:gr.L]
    Λz = Λ[zi, :] .+ p.Bz .* log(gr.z[zi])
    return Node(c, 1.0, p.τe[gr.nonteach[1], g], goods_cost(l, p),
                Λz, l, 0.0, Inf, 0.0, childless_term(Λz, zi, p, gr), gr.pk[zi])
end

function consumption(nd::Node, s, e, p::Params)
    y = nd.c .* (s^p.φ * e^p.η)^nd.γb
    iszero(nd.ϑs) || (y = y .* s^nd.ϑs)       # salary schedule
    return y .- (1 + nd.τe) * e .- nd.m
end

location_values(nd::Node, C, p::Params) = p.μ .* smooth_log.(C) .+ nd.Λ

"Teacher human capital h_T = Q_l (z ϵ_T)^α s^φ e^η."
teacher_h(ϵT, zi, l, s, e, p::Params, gr) = gr.Q[l] * (gr.z[zi] * ϵT)^p.α * s^p.φ * e^p.η

"Non-teaching income capacity (1−τω)A_{i*} h_O = Q_l z^α X_O* s^φ e^η."
nonteach_cap(XO, zi, l, s, e, p::Params, gr) = gr.Q[l] * gr.z[zi]^p.α * XO * s^p.φ * e^p.η

"Return location values and teacher human capital for education branch `d`."
function W_teach(ϵT, zi, l, g, e, s, Λ, p::Params, gr; d = nothing)
    nd = teach_node(ϵT, zi, l, g, Λ, p, gr; d)
    return location_values(nd, consumption(nd, s, e, p), p), teacher_h(ϵT, zi, l, s, e, p, gr)
end

"Return location values and outside income capacity including any BA premium."
function W_nonteach(XO, zi, l, g, e, s, Λ, p::Params, gr; d = nothing)
    nd = nonteach_node(XO, zi, l, g, Λ, p, gr; d)
    return location_values(nd, consumption(nd, s, e, p), p), nonteach_cap(XO, zi, l, s, e, p, gr) * credential(p, d)
end

"Return the inclusive value and logit probabilities over locations."
function logsum_probs(W, l, p::Params)
    B = amenity(p)
    v = [(W[lp] + B[lp] - p.τmove[l, lp]) / p.σν for lp in eachindex(W)]
    vmax = maximum(v)
    ev = exp.(v .- vmax)
    S = sum(ev)
    return p.σν * (vmax + log(S)), ev ./ S
end

"""
    time_share(γb, p, Ξ = 0)

Optimal schooling time (Proposition 2′). Combining the first-order conditions for s
and e leaves one term that varies across nodes, Ξ = Σ π m/C. Without fixed goods
costs, Ξ = 0 and the time share is constant within an occupation.
"""
@inline function time_share(γb, p::Params, Ξ = 0.0)
    b = p.μ * p.φ * (1 + Ξ) * γb
    return b / (b + 1 - γb * p.η)
end

"""
    time_share(γb, p, Ξ, ϑs)

A salary schedule changes the exponent on s from γb φ to γb φ + ϑs.
"""
@inline function time_share(γb, p::Params, Ξ, ϑs)
    b = p.μ * (p.φ * γb + ϑs) * (1 + Ξ)
    return b / (b + 1 - γb * p.η)
end

"""
    node_share(nd, p, Ξ) -> s

Apply the schooling floor and cap to the optimal time share.
"""
@inline node_share(nd::AbstractNode, p::Params, Ξ = 0.0) =
    min(max(iszero(nd.ϑs) ? time_share(nd.γb, p, Ξ) : time_share(nd.γb, p, Ξ, nd.ϑs), nd.smin), nd.smax)

"Time share by occupation without a salary schedule or schooling bounds."
s_of(i::Int, p::Params, Ξ = 0.0) = time_share(i == p.T ? p.γ : 1.0, p, Ξ)

"""
    predicted_log_income(nd, p, gr) -> Float64

Predict pre-tax log income at the birthplace with no commute. Use the bounded time
share at Ξ = 0 and the common-destination condition (1 + τe)e = ηγb y. This keeps
the income taste fixed as the household chooses s, e and its destination.
"""
function predicted_log_income(nd::AbstractNode, p::Params, gr)
    l   = nd.l
    own = nd isa NestedNode ? (l - 1) * gr.L + l : l
    a   = p.η * nd.γb
    s   = node_share(nd, p, 0.0)
    return (log(nd.c[own] / net_rate(gr.t[l], p)) + (p.φ * nd.γb + nd.ϑs) * log(s) + a * log(a / (1 + nd.τe))) / (1 - a)
end

"""
    income_taste(nd, p, gr; ly = nothing) -> node

Add Byᵣ (log ŷ − lyref) to residence tastes for both fertility types. `ly` overrides
predicted log income for the teacher diagnostic. Skip prediction when `By` is zero.
"""
function income_taste(nd::Node, p::Params, gr; ly = nothing)
    all(iszero, p.By) && return nd
    τy = p.By .* ((ly === nothing ? predicted_log_income(nd, p, gr) : ly) - p.lyref)
    Λ = nd.Λ .+ τy
    return Node(nd.c, nd.γb, nd.τe, nd.m, Λ, nd.l, nd.smin, nd.smax, nd.ϑs,
                nd.pk < 1.0 ? nd.Λ0 .+ τy : Λ, nd.pk)
end

# NestedNode is defined in §3b.
function income_taste(nd::AbstractNode, p::Params, gr; ly = nothing)
    all(iszero, p.By) && return nd
    τy = p.By .* ((ly === nothing ? predicted_log_income(nd, p, gr) : ly) - p.lyref)
    Λ = nd.Λ .+ τy
    return NestedNode(nd.c, nd.γb, nd.τe, nd.m, Λ, nd.bw, nd.lP, nd.l, nd.smin, nd.smax, nd.ϑs,
                      nd.pk < 1.0 ? nd.Λ0 .+ τy : Λ, nd.pk)
end

"Fall back to bounded Brent search over u = log e."
function solve_e_bracket(nd::Node, s, p::Params; lo, hi)
    V(u) = logsum_probs(location_values(nd, consumption(nd, s, exp(u), p), p), nd.l, p)[1]
    e = exp(Optim.minimizer(optimize(u -> -V(u), lo, hi)))
    C = consumption(nd, s, e, p)
    V̄, π = logsum_probs(location_values(nd, C, p), nd.l, p)
    return e, V̄, C, π
end

"""
    solve_e(nd, s, u0, p)

Maximise inclusive value over u = log e at fixed s. Return (e, V̄, C, π).

For destination derivatives w = μ(ηγb y − (1 + τe)e)/C, the gradient is Eπ[w] and
the Hessian is Eπ[∂w/∂u] + Varπ(w)/σν. Switch from Newton to bounded Brent search if
consumption hits the floor, curvature is too weak or a step leaves the bracket.
"""
function solve_e(nd::Node, s, u0, p::Params;
                 lo = log(1e-8), hi = log(1e4), maxit = 30, gtol = 1e-10)
    nd.pk < 1.0 && return solve_e_fert(nd, s, u0, p; lo, hi, maxit, gtol)     # §3d
    a  = p.η * nd.γb
    y1 = nd.c .* s^(p.φ * nd.γb)        # income at e = 1
    iszero(nd.ϑs) || (y1 = y1 .* s^nd.ϑs)
    u  = clamp(isfinite(u0) ? u0 : log(1e-3), lo, hi)
    for _ in 1:maxit
        e  = exp(u)
        y  = y1 .* e^a
        mc = (1 + nd.τe) * e
        C  = y .- mc .- nd.m
        V̄, π = logsum_probs(location_values(nd, C, p), nd.l, p)
        any(≤(C_FLOOR), C) && break
        w = @. p.μ * (a * y - mc) / C
        g = dot(π, w)
        abs(g) < gtol && return e, V̄, C, π
        H = (dot(π, w .^ 2) - g^2) / p.σν + dot(π, @. p.μ * (a^2 * y - mc) / C - w^2 / p.μ)
        H ≥ -1e-14 && break
        u -= g / H
        (isfinite(u) && lo ≤ u ≤ hi) || break
    end
    return solve_e_bracket(nd, s, p; lo, hi)
end

"""
    solve_node(nd, p, u0, s0; maxit = 12, relax_maxit = 200, tol = 1e-10)

Alternate `solve_e` with the time update `node_share` until the absolute change in s
falls below `tol`. Near zero consumption, fixed costs can make s oscillate. After
`maxit` passes, start taking half steps and halve the weight again whenever the
residual grows.

Return (e, V̄, s, residual, passes, relaxed). `relaxed` records whether the second
phase ran.
"""
function solve_node(nd::AbstractNode, p::Params, u0, s0; maxit = 12, relax_maxit = 200, tol = 1e-10)
    s = min(max((isfinite(s0) && 0.0 < s0 < 1.0) ? s0 : node_share(nd, p), nd.smin), nd.smax)
    e = V̄ = NaN
    resid = Inf
    passes = 0
    while passes < maxit && resid ≥ tol
        passes += 1
        e, V̄, C, π = solve_e(nd, s, u0, p)
        Ξ = sum(π[lp] * nd.m[lp] / max(C[lp], 1e-8) for lp in eachindex(π))
        s_new = node_share(nd, p, Ξ)
        resid = abs(s_new - s)
        s = s_new
    end
    relaxed = resid ≥ tol
    ω = 0.5
    while passes < maxit + relax_maxit && resid ≥ tol
        passes += 1
        e, V̄, C, π = solve_e(nd, s, u0, p)
        Ξ = sum(π[lp] * nd.m[lp] / max(C[lp], 1e-8) for lp in eachindex(π))
        s_new = node_share(nd, p, Ξ)
        r = abs(s_new - s)
        r > resid && (ω /= 2)
        resid = r
        s = r < tol ? s_new : s + ω * (s_new - s)
    end
    return e, V̄, s, resid, passes, relaxed
end

# -----------------------------------------------------------------------------
# 3b. Residence and workplace (`split`)
#
# Residence r determines the child's school and the local tax rate. Workplace w
# determines teacher pay. Commuting reduces after-tax earnings by a fraction τk
# and utility by κc.
#
# The inner logit chooses w given r (scale σw), weighting jobs by pupil shares for
# teachers and `jobs` for other workers. The outer logit chooses r (scale σν). With
# σw = σν this is a single logit over pairs. Commuting can shift staffing away from
# pupil shares even at equal pay. Set `fte_rule` to solve for BT[2] at a target
# staffing gap.
#
# Destination d = (r − 1)L + w. Reshape a destination vector to L × L and index it
# as [w, r].
# -----------------------------------------------------------------------------
"Ignore destinations at the consumption floor with probability at or below this cutoff."
const P_FLOOR = 1e-14

"""
    NestedNode

Store `c` and `m` by destination pair, `Λ` and `Λ0` by residence, and `bw` and `lP`
by workplace.
"""
struct NestedNode <: AbstractNode
    c::Vector{Float64}    # income coefficient with local tax, pay and commuting
    γb::Float64           # income elasticity of s^φ e^η
    τe::Float64           # education barrier
    m::Vector{Float64}    # fixed goods costs by destination
    Λ::Vector{Float64}    # parent tastes and altruism by residence
    bw::Vector{Float64}   # workplace utility (BT for teachers, zero otherwise)
    lP::Vector{Float64}   # log position weights in the workplace logit
    l::Int                # birth location
    smin::Float64         # minimum schooling time
    smax::Float64         # maximum schooling time (Inf if uncapped)
    ϑs::Float64           # extra pay elasticity in s
    Λ0::Vector{Float64}   # childless tastes, unused at pk = 1
    pk::Float64           # probability of becoming a parent given z
end

"Default schooling bounds and pay schedule for a nested node."
NestedNode(c, γb, τe, m, Λ, bw, lP, l, smin) = NestedNode(c, γb, τe, m, Λ, bw, lP, l, smin, Inf, 0.0)

"Default to universal parenthood."
NestedNode(c, γb, τe, m, Λ, bw, lP, l, smin, smax, ϑs) = NestedNode(c, γb, τe, m, Λ, bw, lP, l, smin, smax, ϑs, Λ, 1.0)

"A vector over residences r, stacked over the destinations d = (r − 1)L + w."
by_residence(x) = repeat(x; inner = length(x))

"A vector over workplaces w, stacked over the destinations d = (r − 1)L + w."
by_workplace(x) = repeat(x, length(x))

"""
Commuting reduces after-tax earnings. The rent dividend uses the full tax base, so
it escapes the commuting loss.
"""
commuting_income(t, f, k, τk, D = 0.0) = iszero(D) ?
    vec([(1 - t[r]) * f[w] * k * (r == w ? 1.0 : 1 - τk) for w in eachindex(f), r in eachindex(t)]) :
    vec([((1 - t[r]) * (r == w ? 1.0 : 1 - τk) + D) * f[w] * k for w in eachindex(f), r in eachindex(t)])

"""
    nested_teach_node(ϵT, zi, l, g, Λ, p, gr) -> NestedNode

Use pupil shares as job weights and workplace-specific teacher pay κ and amenities
BT.
"""
function nested_teach_node(ϵT, zi, l, g, Λ, p::Params, gr)
    k = (1 - p.τω[p.T, g]) * (gr.Q[l] * (gr.z[zi] * ϵT)^p.α)^p.γ
    Λz = Λ[zi, :] .+ p.Bz .* log(gr.z[zi])
    isnan(p.schedT) && return NestedNode(commuting_income(gr.t, p.κ, k, p.τk, p.hdiv), p.γ, p.τe[p.T, g],
                                         by_residence(goods_cost(l, p)), Λz,
                                         p.BT, log.(gr.PT), l, p.sT_min, Inf, 0.0, childless_term(Λz, zi, p, gr), gr.pk[zi])
    scale, ϑ = teach_schedule(p)       # salary schedule outside the college model
    return NestedNode(commuting_income(gr.t, p.κ, k * scale, p.τk, p.hdiv), p.γ, p.τe[p.T, g],
                      by_residence(goods_cost(l, p)), Λz,
                      p.BT, log.(gr.PT), l, p.sT_min, Inf, ϑ, childless_term(Λz, zi, p, gr), gr.pk[zi])
end

"""
    nested_nonteach_node(XO, zi, l, g, Λ, p, gr) -> NestedNode

Use `jobs` as workplace weights. The maximum outside capacity pools home production
with market jobs, so home producers also choose a workplace and incur commuting
costs. Market commuting moments exclude them.
"""
function nested_nonteach_node(XO, zi, l, g, Λ, p::Params, gr)
    k = gr.Q[l] * gr.z[zi]^p.α * XO
    Λz = Λ[zi, :] .+ p.Bz .* log(gr.z[zi])
    return NestedNode(commuting_income(gr.t, ones(gr.L), k, p.τk, p.hdiv), 1.0, p.τe[gr.nonteach[1], g],
                      by_residence(goods_cost(l, p)), Λz,
                      zeros(gr.L), log.(p.jobs), l, 0.0, Inf, 0.0, childless_term(Λz, zi, p, gr), gr.pk[zi])
end

function consumption(nd::NestedNode, s, e, p::Params)
    y = nd.c .* (s^p.φ * e^p.η)^nd.γb
    iszero(nd.ϑs) || (y = y .* s^nd.ϑs)
    return y .- (1 + nd.τe) * e .- nd.m
end

"Flag pairs with r ≠ w in destination order."
commuting_indicator(L) = vec([r == w ? 0.0 : 1.0 for w in 1:L, r in 1:L])

"""
Destination utility before residence amenities and moving costs. The commuting
penalty κc enters the workplace logit at scale σw. It changes investment incentives
through choice probabilities.
"""
function location_values(nd::NestedNode, C, p::Params)
    W = p.μ .* smooth_log.(C) .+ by_workplace(nd.bw) .+ by_residence(nd.Λ)
    return iszero(p.κc) ? W : W .- p.κc .* commuting_indicator(length(nd.Λ))
end

"""
    nested_logsum_probs(W, l, nd, p) -> (V̄, π, πr, πw, I)

Compute workplace inclusive values `I[r]` and probabilities `πw[w,r]` conditional on
residence. The outer logit gives `πr[r]`. Each entry of `π` is their product.
"""
function nested_logsum_probs(W, l, nd::NestedNode, p::Params)
    L    = length(nd.Λ)
    x    = reshape(W ./ p.σw, L, L) .+ nd.lP         # [w, r]
    xmax = maximum(x; dims = 1)
    ex   = exp.(x .- xmax)
    Sw   = sum(ex; dims = 1)
    I    = vec(p.σw .* (xmax .+ log.(Sw)))
    πw   = ex ./ Sw
    u    = (I .+ amenity(p) .- p.τmove[l, :]) ./ p.σν
    umax = maximum(u)
    eu   = exp.(u .- umax)
    Su   = sum(eu)
    πr   = eu ./ Su
    return p.σν * (umax + log(Su)), vec(πw .* πr'), πr, πw, I
end

"""
    nested_value_derivs(nd, s, u, p) -> (; V̄, g, H, C, π, ok)

Differentiate the nested inclusive value in u = log e. Start with mean destination
curvature. Add the average within-residence variance of slopes divided by σw and
the variance of residence means divided by σν. Set `ok = false` if a pair at the
consumption floor has probability above `P_FLOOR`.
"""
function nested_value_derivs(nd::NestedNode, s, u, p::Params)
    L  = length(nd.Λ)
    a  = p.η * nd.γb
    e  = exp(u)
    y1 = nd.c .* s^(p.φ * nd.γb)                          # income at e = 1
    iszero(nd.ϑs) || (y1 = y1 .* s^nd.ϑs)
    y  = y1 .* e^a
    mc = (1 + nd.τe) * e
    C  = y .- mc .- nd.m
    V̄, π, πr, πw = nested_logsum_probs(location_values(nd, C, p), nd.l, nd, p)
    floored = C .≤ C_FLOOR
    any(floored .& (π .> P_FLOOR)) && return (; V̄, g = NaN, H = NaN, C, π, ok = false)
    w  = @. p.μ * (a * y - mc) / C
    dw = @. p.μ * (a^2 * y - mc) / C - w^2 / p.μ
    w[floored] .= 0.0
    dw[floored] .= 0.0
    wr = vec(sum(πw .* reshape(w, L, L); dims = 1))
    g  = dot(π, w)
    H  = dot(π, dw) + dot(πr, vec(sum(πw .* (reshape(w, L, L) .- wr') .^ 2; dims = 1))) / p.σw +
         dot(πr, (wr .- g) .^ 2) / p.σν
    return (; V̄, g, H, C, π, ok = true)
end

"`solve_e_bracket` for a `NestedNode`."
function solve_e_bracket(nd::NestedNode, s, p::Params; lo, hi)
    V(u) = nested_logsum_probs(location_values(nd, consumption(nd, s, exp(u), p), p), nd.l, nd, p)[1]
    e = exp(Optim.minimizer(optimize(u -> -V(u), lo, hi)))
    C = consumption(nd, s, e, p)
    V̄, π = nested_logsum_probs(location_values(nd, C, p), nd.l, nd, p)
    return e, V̄, C, π
end

"Newton and Brent steps for the nested location problem."
function solve_e(nd::NestedNode, s, u0, p::Params;
                 lo = log(1e-8), hi = log(1e4), maxit = 30, gtol = 1e-10)
    nd.pk < 1.0 && return solve_e_fert(nd, s, u0, p; lo, hi, maxit, gtol)     # §3d
    u = clamp(isfinite(u0) ? u0 : log(1e-3), lo, hi)
    for _ in 1:maxit
        d = nested_value_derivs(nd, s, u, p)
        d.ok || break
        abs(d.g) < gtol && return exp(u), d.V̄, d.C, d.π
        d.H ≥ -1e-14 && break
        u -= d.g / d.H
        (isfinite(u) && lo ≤ u ≤ hi) || break
    end
    return solve_e_bracket(nd, s, p; lo, hi)
end

# -----------------------------------------------------------------------------
# 3d. Fertility (`pkid` and `pkid_z`)
#
# Adults learn whether they have children after choosing occupation, s and e, but
# before choosing where to live. Only parents value their children's human capital.
#
# Average the two types' inclusive values and derivatives using parenthood
# probability `gr.pk[zi]`. The mixed probabilities determine adult locations and Ξ.
# Children follow parents, with 1/pkid children per parent. See `parent_probs` for
# transition weights.
# -----------------------------------------------------------------------------
"Use childless tastes and set pk = 1 to evaluate a single type."
childless(nd::Node) = Node(nd.c, nd.γb, nd.τe, nd.m, nd.Λ0, nd.l, nd.smin, nd.smax, nd.ϑs, nd.Λ0, 1.0)
childless(nd::NestedNode) =
    NestedNode(nd.c, nd.γb, nd.τe, nd.m, nd.Λ0, nd.bw, nd.lP, nd.l, nd.smin, nd.smax, nd.ϑs, nd.Λ0, 1.0)

"""
    plain_value_derivs(nd, s, u, p) -> (; V̄, g, H, C, π, ok)

Compute the inclusive value and its first two derivatives in log goods for one
fertility type. At the consumption floor, `ok = false` requests a bracketed search.
"""
function plain_value_derivs(nd::Node, s, u, p::Params)
    a  = p.η * nd.γb
    y1 = nd.c .* s^(p.φ * nd.γb)            # income at e = 1
    iszero(nd.ϑs) || (y1 = y1 .* s^nd.ϑs)
    e  = exp(u)
    y  = y1 .* e^a
    mc = (1 + nd.τe) * e
    C  = y .- mc .- nd.m
    V̄, π = logsum_probs(location_values(nd, C, p), nd.l, p)
    any(≤(C_FLOOR), C) && return (; V̄, g = NaN, H = NaN, C, π, ok = false)
    w = @. p.μ * (a * y - mc) / C
    g = dot(π, w)
    H = (dot(π, w .^ 2) - g^2) / p.σν + dot(π, @. p.μ * (a^2 * y - mc) / C - w^2 / p.μ)
    return (; V̄, g, H, C, π, ok = true)
end

"Dispatch on the location model for a single fertility type."
value_derivs(nd::Node, s, u, p::Params) = plain_value_derivs(nd, s, u, p)
value_derivs(nd::NestedNode, s, u, p::Params) = nested_value_derivs(nd, s, u, p)

"""
    fert_value_derivs(nd, s, u, p) -> (; V̄, g, H, C, π, π1, ok)

Average values and derivatives across fertility types. `π` covers all adults and
`π1` covers parents.
"""
function fert_value_derivs(nd::AbstractNode, s, u, p::Params)
    d1 = value_derivs(nd, s, u, p)
    d0 = value_derivs(childless(nd), s, u, p)
    q  = nd.pk
    return (; V̄ = q * d1.V̄ + (1 - q) * d0.V̄, g = q * d1.g + (1 - q) * d0.g, H = q * d1.H + (1 - q) * d0.H,
              C = d1.C, π = q .* d1.π .+ (1 - q) .* d0.π, π1 = d1.π, ok = d1.ok && d0.ok)
end

"Inclusive value and probabilities for one fertility type at consumption `C`."
type_logsum(nd::Node, C, p::Params) = logsum_probs(location_values(nd, C, p), nd.l, p)
function type_logsum(nd::NestedNode, C, p::Params)
    V̄, π = nested_logsum_probs(location_values(nd, C, p), nd.l, nd, p)
    return V̄, π
end

"""
    fert_logsum(nd, C, p) -> (V̄, π, π1, π0)

Return expected value and location probabilities for all adults, parents and
childless adults, in that order.
"""
function fert_logsum(nd::AbstractNode, C, p::Params)
    V1, π1 = type_logsum(nd, C, p)
    V0, π0 = type_logsum(childless(nd), C, p)
    q = nd.pk
    return q * V1 + (1 - q) * V0, q .* π1 .+ (1 - q) .* π0, π1, π0
end

"Bounded Brent search over log e before fertility is known."
function solve_e_bracket_fert(nd::AbstractNode, s, p::Params; lo, hi)
    V(u) = fert_logsum(nd, consumption(nd, s, exp(u), p), p)[1]
    e = exp(Optim.minimizer(optimize(u -> -V(u), lo, hi)))
    C = consumption(nd, s, e, p)
    V̄, π = fert_logsum(nd, C, p)
    return e, V̄, C, π
end

"""
Optimise expected value before fertility is known. Return (e, V̄, C, π) with mixed
probabilities for Ξ.
"""
function solve_e_fert(nd::AbstractNode, s, u0, p::Params; lo, hi, maxit, gtol)
    u = clamp(isfinite(u0) ? u0 : log(1e-3), lo, hi)
    for _ in 1:maxit
        d = fert_value_derivs(nd, s, u, p)
        d.ok || break
        abs(d.g) < gtol && return exp(u), d.V̄, d.C, d.π
        d.H ≥ -1e-14 && break
        u -= d.g / d.H
        (isfinite(u) && lo ≤ u ≤ hi) || break
    end
    return solve_e_bracket_fert(nd, s, p; lo, hi)
end

"""
    node_probs(nd, C, p; who = :all) -> Vector

Return destination probabilities for `:all`, `:parents` or `:childless`. Without a
fertility shock all three requests return the same probabilities.
"""
function node_probs(nd::AbstractNode, C, p::Params; who::Symbol = :all)
    who in (:all, :parents, :childless) || throw(ArgumentError("who must be :all, :parents or :childless, got :$who"))
    nd.pk < 1.0 || return type_logsum(nd, C, p)[2]
    who === :parents   && return type_logsum(nd, C, p)[2]
    who === :childless && return type_logsum(childless(nd), C, p)[2]
    return fert_logsum(nd, C, p)[2]
end

# -----------------------------------------------------------------------------
# 3c. Education before occupation (`college`)
#
# Before seeing occupation shocks, each young person chooses whether to earn a BA.
# For each branch d, integrate the better of teaching and the best outside option
# over shocks. The BA logit uses (EV₁ − EV₀ − cC − cCz log z)/σd.
#
# `hh.br1` and `hh.br0` hold separate policies for BA and non-BA workers. Both share
# the same parental valuation Λ. `hh.P1[g,l,zi]` gives the BA probability. Use
# `cell_branches` to weight policies, location choices and outcomes consistently.
#
# The credential premium applies to all outside jobs, including home production. It
# raises income capacity `capO`. Remove it when computing human capital for warm
# glow.
# -----------------------------------------------------------------------------
"Use (1, 0) for BA and non-BA branches, or (1,) without college choice."
branch_ids(p::Params) = p.college ? (1, 0) : (1,)

"Return branch `d` or the whole household solution without college choice."
branch_of(hh, p::Params, d) = !p.college ? hh : d == 1 ? hh.br1 : hh.br0

"Select branch d from a probability pair. Without college, return π unchanged."
branch_probs(π, p::Params, d) = !p.college ? π : d == 1 ? π[1] : π[2]

"""
    cell_branches(hh, p, g, l, zi)
    cell_branches(hh, πT, πO, p, g, l, zi)

Iterate over a cell's education branches. Each entry gives policies `h`, probability
`w` and label `d`. The second form includes location probabilities. Without college
the single branch has weight one.
"""
@inline cell_branches(hh, p::Params, g, l, zi) = p.college ?
    ((; h = hh.br1, w = hh.P1[g, l, zi], d = 1), (; h = hh.br0, w = 1 - hh.P1[g, l, zi], d = 0)) :
    ((; h = hh, w = 1.0, d = 1),)
@inline cell_branches(hh, πT, πO, p::Params, g, l, zi) = p.college ?
    ((; h = hh.br1, πT = πT[1], πO = πO[1], w = hh.P1[g, l, zi], d = 1),
     (; h = hh.br0, πT = πT[2], πO = πO[2], w = 1 - hh.P1[g, l, zi], d = 0)) :
    ((; h = hh, πT, πO, w = 1.0, d = 1),)

"BA multiplier exp(ρc) for every non-teaching occupation."
@inline credential(p::Params, d) = p.college && d == 1 ? exp(p.ρc) : 1.0

"""
Multiply teacher pay κ h^γ by (s/sBA)^ϑs with a BA or exp(−ρT0) without one. When
college choice is disabled, `teach_schedule` determines the adjustment.
"""
@inline pay_factor(s, p::Params, d) =
    !p.college ? (isnan(p.schedT) ? 1.0 : (s / p.sBA)^teach_schedule(p)[2]) :
    d == 1 ? (iszero(p.ϑs) ? 1.0 : (s / p.sBA)^p.ϑs) : exp(-p.ρT0)

"`pay_factor` at each time share of the vector `sT`."
teacher_pay_factor(sT, p::Params, d) = [pay_factor(s, p, d) for s in sT]

"""
    teacher_logpay_shift(hb, g, l, zi, luT, u, p, d)

Evaluate log pay adjustments at log shocks `u`. Interpolate the cell's schooling
policy on `luT` when pay depends on s.
"""
function teacher_logpay_shift(hb, g, l, zi, luT, u, p::Params, d)
    if !p.college
        isnan(p.schedT) && return 0.0
        ls = Spline1D(luT, log.(hb.sT[g, l, zi, :]))
        return teach_schedule(p)[2] .* (ls(u) .- log(p.sBA))
    end
    d == 0 && return -p.ρT0
    iszero(p.ϑs) && return 0.0
    ls = Spline1D(luT, log.(hb.sT[g, l, zi, :]))
    return p.ϑs .* (ls(u) .- log(p.sBA))
end

"""
Teacher effectiveness h_T z^{−(1−ωz)α} enters school quality and the CFR experiment.
Setting ωz = 0 removes the direct ability term. Pay always uses h_T.
"""
effective_h(h, zi, p::Params, gr) = p.ωz == 1.0 ? h : h .* gr.z[zi]^(-(1 - p.ωz) * p.α)

"""
    with_education(nd, p, d, kind) -> Node or NestedNode

Adjust pay, fixed costs, schooling bounds and residence tastes for `:teach` or
`:nonteach`. The same rules apply to both location models.

- BA holders pay tuition Fc Cbar and study at least sBA. Teachers also face sT_min
   and the BA pay schedule. Other workers earn the credential premium.
- Without a BA, sBA caps schooling when positive. Teachers face floor sT0 and pay
   penalty ρT0. `solve_household_college` subtracts their utility cost cT0
   separately.
"""
function with_education(nd::Node, p::Params, d, kind::Symbol)
    scale, m, smin, smax, ϑs = education_terms(nd.m, p, d, kind)
    Λ = education_amenity(nd.Λ, p, d)
    return Node(nd.c .* scale, nd.γb, nd.τe, m, Λ, nd.l, smin, smax, ϑs,
                nd.pk < 1.0 ? education_amenity(nd.Λ0, p, d) : Λ, nd.pk)
end

function with_education(nd::NestedNode, p::Params, d, kind::Symbol)
    scale, m, smin, smax, ϑs = education_terms(nd.m, p, d, kind)
    Λ = education_amenity(nd.Λ, p, d)
    return NestedNode(nd.c .* scale, nd.γb, nd.τe, m, Λ, nd.bw, nd.lP, nd.l,
                      smin, smax, ϑs, nd.pk < 1.0 ? education_amenity(nd.Λ0, p, d) : Λ, nd.pk)
end

"""
    education_amenity(Λ, p, d)

Add `Bd` to BA holders' residence tastes. This affects location choices and the
value of a BA, while `hh.Λ` retains only altruism. Raising every entry equally is
equivalent to lowering `cC` by the same amount.
"""
education_amenity(Λ, p::Params, d) = d == 1 && !all(iszero, p.Bd) ? Λ .+ p.Bd : Λ

"""
    education_terms(m, p, d, kind) -> (scale, m′, smin, smax, ϑs)

Return the branch's income multiplier, fixed costs, schooling bounds and extra pay
elasticity in s.
"""
function education_terms(m, p::Params, d, kind::Symbol)
    d in (0, 1) || throw(ArgumentError("college is on: pass the education branch d ∈ {0, 1}, got d = $d"))
    teach = kind === :teach
    scale = d == 1 ? (teach ? (iszero(p.ϑs) ? 1.0 : p.sBA^(-p.ϑs)) : credential(p, 1)) :
                     (teach ? exp(-p.ρT0) : 1.0)
    return (scale, d == 1 ? m .+ p.Fc * p.Cbar : m,
            d == 1 ? (teach ? max(p.sT_min, p.sBA) : p.sBA) : (teach ? p.sT0 : 0.0),
            d == 1 || iszero(p.sBA) ? Inf : p.sBA, d == 1 && teach ? p.ϑs : 0.0)
end

"""
    college_values(hh, gr) -> (EV1, EV0)

For each education branch, integrate max(W_T, W_O) over occupation shocks. Use the
same capped values as `choice_maps` so the expectation agrees with the occupation
decision.
"""
function college_values(hh, gr)
    EV1 = zeros(2, gr.L, gr.Nz); EV0 = zeros(2, gr.L, gr.Nz)
    for g in 1:2, l in 1:gr.L, zi in 1:gr.Nz
        for (EV, hb) in ((EV1, hh.br1), (EV0, hh.br0))
            cm = choice_maps(hb, g, l, zi, gr)
            EV[g, l, zi] = sum(integrate_choice(cm.WTv, cm.WOv, cm, gr))
        end
    end
    return EV1, EV0
end

"""
    college_choice!(hh, p, gr) -> hh

Update `hh.P1` in place using the expected BA gain net of cC + cCz log z.
"""
function college_choice!(hh, p::Params, gr)
    EV1, EV0 = college_values(hh, gr)
    for g in 1:2, l in 1:gr.L, zi in 1:gr.Nz
        Δ = EV1[g, l, zi] - EV0[g, l, zi] - p.cC - p.cCz * log(gr.z[zi])
        hh.P1[g, l, zi] = 1 / (1 + exp(-Δ / p.σd))
    end
    return hh
end

"""
    solve_household_college(p, gr; tol, maxit, verbose, print_every, hh0, Λ0)

Solve both branches given Λ, update BA probabilities, then recompute Λ using the
mixed warm glow. Iterate until both branches' values converge. `hh0` initialises
policies and BA probabilities. The diagnostics in `solve_household` cover both
branches.
"""
function solve_household_college(p::Params, gr; tol = 1e-6, maxit = 500,
                                 verbose = false, print_every = 25,
                                 hh0 = nothing, Λ0 = hh0 === nothing ? nothing : hh0.Λ)
    (; Nz, L, nϵT, nXO) = gr
    szT, szO = (2, L, Nz, nϵT), (2, L, Nz, nXO)
    Λ  = (Λ0 !== nothing && size(Λ0) == (Nz, L)) ? copy(Λ0) : zeros(Nz, L)
    branch() = (; eT = zeros(szT), sT = fill(s_of(p.T, p), szT), WT = zeros(szT), hT = zeros(szT),
                  eO = zeros(szO), sO = fill(s_of(gr.nonteach[1], p), szO), WO = zeros(szO),
                  capO = zeros(szO), Λ, infeasT = falses(szT), infeasO = falses(szO))
    br1, br0 = branch(), branch()
    P1 = fill(0.5, 2, L, Nz)
    if hh0 !== nothing && haskey(hh0, :br1) && size(hh0.br1.eT) == szT && size(hh0.br1.eO) == szO
        for (b, b0) in ((br1, hh0.br1), (br0, hh0.br0))
            b.eT .= b0.eT; b.sT .= b0.sT; b.eO .= b0.eO; b.sO .= b0.sO
        end
        P1 .= hh0.P1
    end
    hh = (; college = true, br1, br0, P1, Λ)

    # Track residuals, pass counts and relaxed updates for this branch.
    function solve_branch!(b, d)
        s_resid, s_passes, n_relaxed = 0.0, 0, 0
        cred = credential(p, d)
        cT0  = d == 0 ? p.cT0 : 0.0                  # the extra cost of teaching without a BA
        for g in 1:2, l in 1:L, zi in 1:Nz
            for k in 1:nϵT
                ϵ  = gr.ϵTgrid[k]
                nd = teach_node(ϵ, zi, l, g, Λ, p, gr; d)
                e, V̄, s, r, n, rx = solve_node(nd, p, log(b.eT[g, l, zi, k]), b.sT[g, l, zi, k])
                b.eT[g, l, zi, k] = e
                b.sT[g, l, zi, k] = s
                b.WT[g, l, zi, k] = log(1 - s) + V̄ - p.cT - p.cTz * log(gr.z[zi]) - cT0
                b.hT[g, l, zi, k] = teacher_h(ϵ, zi, l, s, e, p, gr)
                b.infeasT[g, l, zi, k] = all(≤(C_FLOOR), consumption(nd, s, e, p))
                s_resid, s_passes, n_relaxed = max(s_resid, r), max(s_passes, n), n_relaxed + rx
            end
            for k in 1:nXO
                x  = gr.XOgrid[k, g]
                nd = nonteach_node(x, zi, l, g, Λ, p, gr; d)
                e, V̄, s, r, n, rx = solve_node(nd, p, log(b.eO[g, l, zi, k]), b.sO[g, l, zi, k])
                b.eO[g, l, zi, k]   = e
                b.sO[g, l, zi, k]   = s
                b.WO[g, l, zi, k]   = log(1 - s) + V̄
                b.capO[g, l, zi, k] = nonteach_cap(x, zi, l, s, e, p, gr) * cred
                b.infeasO[g, l, zi, k] = all(≤(C_FLOOR), consumption(nd, s, e, p))
                s_resid, s_passes, n_relaxed = max(s_resid, r), max(s_passes, n), n_relaxed + rx
            end
        end
        return s_resid, s_passes, n_relaxed
    end

    s_resid, s_passes, s_relaxed = 0.0, 0, 0
    t0 = time()
    for it in 1:maxit
        old = (copy(br1.WT), copy(br1.WO), copy(br0.WT), copy(br0.WO))
        s_resid, s_passes, n_relaxed = 0.0, 0, 0
        for (b, d) in ((br1, 1), (br0, 0))
            r, n, rx = solve_branch!(b, d)
            s_resid, s_passes, n_relaxed = max(s_resid, r), max(s_passes, n), n_relaxed + rx
        end
        s_relaxed = max(s_relaxed, n_relaxed)
        college_choice!(hh, p, gr)
        Λ .= compute_lambda(hh, p, gr)
        err = max(maximum(abs, br1.WT .- old[1]), maximum(abs, br1.WO .- old[2]),
                  maximum(abs, br0.WT .- old[3]), maximum(abs, br0.WO .- old[4]))
        if verbose && (it == 1 || it % print_every == 0 || err < tol)
            @printf("    HH %4d/%d  err=%.3e  BA share %.4f  elapsed=%.1fs\n", it, maxit, err,
                    sum(P1) / length(P1), time() - t0)
            flush(stdout)
        end
        err < tol && break
    end
    return (; hh..., s_resid, s_passes, s_relaxed)
end

"""
    college_child_Ef(l, g, zi, hh, p, gr)

Average expected warm glow across education branches using the child's BA
probability. Remove the credential premium from outside income capacity first.
"""
function college_child_Ef(l, g, zi, hh, p::Params, gr)
    P1 = hh.P1[g, l, zi]
    function Ef(hb, d)
        cred = credential(p, d)
        cm = choice_maps(hb, g, l, zi, gr)
        fT = warm.(hb.hT[g, l, zi, :], p.ψ, p.href)
        fO = [Ewarm_nonteach(hb.capO[g, l, zi, k] / cred, gr.XOgrid[k, g], g, p, gr) for k in 1:gr.nXO]
        return sum(integrate_choice(fT, fO, cm, gr))
    end
    return P1 * Ef(hh.br1, 1) + (1 - P1) * Ef(hh.br0, 0)
end

"Return location probabilities grouped by occupation, then education ((πT₁, πT₀), (πO₁, πO₀))."
function college_location_probs(hh, p::Params, gr; who::Symbol = :all)
    pr1 = location_probs(hh.br1, p, gr; d = 1, who)
    pr0 = location_probs(hh.br0, p, gr; d = 0, who)
    return (pr1[1], pr0[1]), (pr1[2], pr0[2])
end

"Teaching share by birthplace, averaging over genders and education branches."
function college_teaching_share(hh, l, Φ, gr, p::Params)
    mass = sum(@view Φ[:, l])
    return sum(Φ[zi, l] / mass / 2 * br.w * integrate_teach(ones(gr.nϵT), choice_maps(br.h, g, l, zi, gr), gr)
               for zi in 1:gr.Nz, g in 1:2 for br in cell_branches(hh, p, g, l, zi))
end

# -----------------------------------------------------------------------------
# 4. Occupational choice
#
# Outside jobs share an education wedge, so their highest income capacity
# X_O* = maxᵢ Θᵢϵᵢ^α summarises them all. Only two shocks remain, ϵ_T and X_O*.
#
# Teach when W_T(ϵ_T) > W_O(X_O*). For a given teaching shock, invert W_O at W_T to
# find the largest outside capacity a teacher would turn down. Its CDF gives the
# probability of teaching. Reverse the roles for outside work. Fit splines in log
# shocks for accuracy in the tails.
# -----------------------------------------------------------------------------
struct ChoiceMaps{G}
    splWT::Spline1D;    splWO::Spline1D      # W_T(log ϵ_T), W_O(log X_O*)
    splWTinv::Spline1D; splWOinv::Spline1D   # their inverses, returning logs
    WTv::Vector{Float64}; WOv::Vector{Float64}
    g::Int
    gr::G
end

# `make_increasing` handles round-off. Warn about larger reversals before fitting
# inverse splines.
const NONMONO_WARNINGS = Ref(0)
function warn_nonmonotone(v::AbstractVector, name::String)
    drop  = maximum(v[i-1] - v[i] for i in 2:length(v); init = 0.0)
    scale = max(abs(v[end] - v[1]), 1e-12)
    if drop > 1e-8 * scale && NONMONO_WARNINGS[] < 5
        NONMONO_WARNINGS[] += 1
        suffix = NONMONO_WARNINGS[] == 5 ? " (suppressing further warnings)" : ""
        @printf("  ⚠ %s non-monotone (max drop %.3e vs range %.3e): occupation threshold may be off%s\n",
                name, drop, scale, suffix)
        flush(stdout)
    end
end

function choice_maps(WTv, WOv, g, gr)
    warn_nonmonotone(WTv, "W_T(ϵ_T)")
    warn_nonmonotone(WOv, "W_O(X_O*)")
    return ChoiceMaps(Spline1D(gr.lϵT, WTv), Spline1D(gr.lXO[:, g], WOv),
                      Spline1D(make_increasing(WTv), gr.lϵT; k = 1),
                      Spline1D(make_increasing(WOv), gr.lXO[:, g]; k = 1),
                      WTv, WOv, g, gr)
end

"""
    cap_infeasible(WTv, WOv, infT, infO) -> (WTv′, WOv′)

When every destination hits the consumption floor, the linear penalty can make the
cubic spline overshoot and spuriously select an infeasible occupation. Give these
nodes a common value per branch, at most its lowest feasible value and at least one
utility unit below the other branch's lowest feasible value. Leave cells with no
feasible options unchanged.
"""
function cap_infeasible(WTv, WOv, infT, infO)
    aT = minimum(view(WTv, .!infT); init = Inf)
    aO = minimum(view(WOv, .!infO); init = Inf)
    cT, cO = min(aO - 1, aT), min(aT - 1, aO)
    WT, WO = copy(WTv), copy(WOv)
    isfinite(cT) && (WT[infT] .= cT)
    isfinite(cO) && (WO[infO] .= cO)
    return WT, WO
end

"""
    choice_maps(hh, g, l, zi, gr) -> ChoiceMaps (or MixedMaps under CCS)

Build a cell's value splines and inverses after capping infeasible nodes when
flagged. With random teacher assignment, return `MixedMaps` for the birthplace. The
vector overload takes values as supplied.
"""
function choice_maps(hh, g, l, zi, gr)
    WTv, WOv = hh.WT[g, l, zi, :], hh.WO[g, l, zi, :]
    if haskey(hh, :infeasT)
        infT, infO = hh.infeasT[g, l, zi, :], hh.infeasO[g, l, zi, :]
        (any(infT) || any(infO)) && ((WTv, WOv) = cap_infeasible(WTv, WOv, infT, infO))
    end
    ccs_on(gr) && return mixed_maps(WTv, WOv, g, l, gr)       # §3e
    return choice_maps(WTv, WOv, g, gr)
end

"P(teach | log ϵ_T = u)."
@inline function teach_wt_log(cm::ChoiceMaps, u)
    wT = cm.splWT(u)
    wT <= cm.WOv[1]   && return 0.0
    wT >= cm.WOv[end] && return 1.0
    return Fxo(cm.gr, cm.g, exp(cm.splWOinv(wT)))
end

"P(don't teach | log X_O* = v)."
@inline function nonteach_wt_log(cm::ChoiceMaps, v)
    wO = cm.splWO(v)
    wO <= cm.WTv[1]   && return 0.0
    wO >= cm.WTv[end] && return 1.0
    return cdf(cm.gr.dT, exp(cm.splWTinv(wO)))
end

@inline teach_wt(cm::ChoiceMaps, ϵT) = teach_wt_log(cm, log(ϵT))
@inline nonteach_wt(cm::ChoiceMaps, XO) = nonteach_wt_log(cm, log(XO))

# Integrate over log shocks using density f(exp(u)) exp(u). Assign mass outside the
# grid to the endpoints. Cubic splines are the default. For nonnegative quantities
# use k = 1 to avoid undershoot. Split linear quadrature at each knot so it catches
# narrow transitions in indicators.
function integrate_teach(q, cm::ChoiceMaps, gr; k = 3)
    (; dT, ϵTgrid, lϵT) = gr
    lo, hi = ϵTgrid[1], ϵTgrid[end]
    spl = Spline1D(lϵT, q; k)
    f(u) = (w = teach_wt_log(cm, u); w <= 0.0 ? 0.0 : (ϵ = exp(u); pdf(dT, ϵ) * ϵ * spl(u) * w))
    I = k == 1 ? quadgk(f, lϵT...)[1] : quadgk(f, lϵT[1], lϵT[end])[1]
    return I +
           cdf(dT, lo)  * q[1]   * teach_wt(cm, lo) +
           ccdf(dT, hi) * q[end] * teach_wt(cm, hi)
end

function integrate_nonteach(q, cm::ChoiceMaps, gr; k = 3)
    g = cm.g
    lx = view(gr.lXO, :, g)
    lo, hi = gr.XOgrid[1, g], gr.XOgrid[end, g]
    spl = Spline1D(lx, q; k)
    f(v) = (w = nonteach_wt_log(cm, v); w <= 0.0 ? 0.0 : (x = exp(v); fxo(gr, g, x) * x * spl(v) * w))
    I = k == 1 ? quadgk(f, lx...)[1] : quadgk(f, lx[1], lx[end])[1]
    return I +
           Fxo(gr, g, lo)       * q[1]   * nonteach_wt(cm, lo) +
           (1 - Fxo(gr, g, hi)) * q[end] * nonteach_wt(cm, hi)
end

"Return the teaching and outside integrals for one cell."
integrate_choice(qT, qO, cm::ChoiceMaps, gr; k = 3) =
    (integrate_teach(qT, cm, gr; k), integrate_nonteach(qO, cm, gr; k))

# -----------------------------------------------------------------------------
# 3e. Constant class size and random assignment (`ccs`)
#
# Within each location, class size N equals pupils per teacher. Each student draws
# `ccs_draws` independent teachers before choosing occupation and schooling. The
# teacher component of quality is Q̄ r, with log Q̄ = β mean(log h_eff) − σ log N.
# The draw x = log r captures the student's deviation from this mean in log quality.
#
# Quality enters skills multiplicatively. By Proposition 5 we can solve once at mean
# log quality using effective shocks ϵ̃_T = r^(1/α) ϵ_T and X̃_O = r X_O. Each draw
# shifts the shock distributions while sharing the same policies and value splines.
#
# `MixedMaps` averages the §4 integrals across draws. Use `over_draws` when a
# quantity needs the original shock or a draw-specific distribution. The top-level
# `gr.dT` and `gr.dO` are `nothing` to prevent accidentally integrating at r = 1.
# -----------------------------------------------------------------------------
"""
    ccs_on(gr) -> Bool

True for a grid with teacher draws. Each individual draw has its own distribution
and returns false here.
"""
ccs_on(gr) = hasproperty(gr, :ccs) && gr.ccs !== nothing

"Log quality by location. Initialise from efficient class sizes if no CCS state is available."
ccs_lQT(p::Params, ccs, H̃T, M) = ccs === nothing ? p.σ .* log.(2 .* max.(H̃T, M_FLOOR) ./ max.(M, M_FLOOR)) :
                                                    collect(Float64, ccs.lQT)

"""
    moments_to_cumulants(m) -> κ

Convert raw or central moments to cumulants. `m[j + 1]` holds order j and `m[1]` is
mass. Cumulants of order two and above are invariant to centring.
"""
function moments_to_cumulants(m::AbstractVector)
    μ = m ./ m[1]
    n = length(m) - 1
    κ = zeros(n)
    for j in 1:n
        s = μ[j + 1]
        for k in 1:j-1
            s -= binomial(j - 1, k - 1) * κ[k] * μ[j - k + 1]
        end
        κ[j] = s
    end
    return κ
end

"Recover moments of orders 0 through n with unit mass from cumulants of orders 1 through n."
function cumulants_to_moments(κ::AbstractVector)
    n = length(κ)
    μ = zeros(n + 1)
    μ[1] = 1.0
    for j in 1:n
        s = 0.0
        for k in 1:j
            s += binomial(j - 1, k - 1) * κ[k] * μ[j - k + 1]
        end
        μ[j + 1] = s
    end
    return μ
end

"""
    draw_cumulants(c, β, K_d, ρ = 1.0) -> κ
    draw_moments(c, β, K_d, ρ = 1.0) -> m

Convert local teachers' central moments of log effectiveness into the distribution
of log r. Gaussian noise scales variance by 1/ρ² and leaves higher cumulants
unchanged. Averaging K_d independent draws and multiplying by β scales cumulant j by
β^j / K_d^(j−1). The mean is already in log Q̄, so log r has mean zero.
"""
function draw_cumulants(c::AbstractVector, β, K_d, ρ = 1.0)
    κ = moments_to_cumulants(c)
    κ[1] = 0.0
    length(κ) ≥ 2 && (κ[2] /= ρ^2)
    for m in eachindex(κ)
        κ[m] *= β^m / Float64(K_d)^(m - 1)
    end
    return κ
end

draw_moments(c::AbstractVector, β, K_d, ρ = 1.0) = cumulants_to_moments(draw_cumulants(c, β, K_d, ρ))

"""
    gauss_from_moments(m, n; sd_tol = 1e-12, diag_tol = 1e-7) -> (x, w)

Construct an n-point Gauss rule matching moments through order 2n − 1. `m[j + 1]`
holds order j. Standardise before applying Golub–Welsch. Jacobi eigenvalues give
nodes, and squared first eigenvector components give weights.

Factor only the leading n × n Hankel block and solve for the last column separately.
This avoids needing moment 2n or a positive final pivot for exactly n support
points. If the leading block is singular or a pivot too small, retry with fewer
nodes. For negligible variance use the mean alone.
"""
function gauss_from_moments(m::AbstractVector, n::Int; sd_tol = 1e-12, diag_tol = 1e-7)
    K = length(m) - 1
    μ = m[2] / m[1]
    # central moments about μ, normalised to mass 1
    cm = [sum(binomial(j, i) * (m[i + 1] / m[1]) * (-μ)^(j - i) for i in 0:j) for j in 0:K]
    sd = K ≥ 2 && cm[3] > 0.0 ? sqrt(cm[3]) : 0.0
    (n ≤ 1 || !(sd ≥ sd_tol)) && return ([μ], [1.0])
    s = [cm[j + 1] / sd^j for j in 0:K]
    for nn in min(n, (K + 1) ÷ 2):-1:2
        H = [s[i + j - 1] for i in 1:nn, j in 1:nn]          # orders 0..2nn−2
        F = cholesky(Symmetric(H); check = false)
        issuccess(F) || continue
        R = F.U
        all(R[j, j] > diag_tol for j in 1:nn) || continue
        r = zeros(nn)                                         # the last column r_{j,nn+1}: orders nn−1..2nn−1
        for j in 1:nn
            r[j] = (s[j + nn] - sum(R[k, j] * r[k] for k in 1:j-1; init = 0.0)) / R[j, j]
        end
        a = [(j < nn ? R[j, j + 1] : r[nn]) / R[j, j] - (j > 1 ? R[j - 1, j] / R[j - 1, j - 1] : 0.0) for j in 1:nn]
        b = [R[j + 1, j + 1] / R[j, j] for j in 1:nn-1]
        E = eigen(SymTridiagonal(a, b))
        w = E.vectors[1, :] .^ 2
        (all(isfinite, E.values) && all(isfinite, w) && all(>(0.0), w)) || continue
        return (μ .+ sd .* E.values, w ./ sum(w))
    end
    return ([μ], [1.0])
end

"""
    ccs_rule(c, p) -> (; x, w)

Build local quadrature nodes `x` and weights `w` for log r from teacher moments `c`.
With no dispersion or only one node, all weight falls on x = 0.
"""
function ccs_rule(c, p::Params)
    c === nothing && return (; x = [0.0], w = [1.0])
    x, w = gauss_from_moments(draw_moments(c, p.β, p.ccs_draws, p.ccs_rho), p.ccs_nq)
    return (; x, w)
end

"""
    ccs_law(g0, x, p) -> NamedTuple

Share the effective shock grids across draws. For x = log r, shift the log means of
teaching shocks by x/α and outside capacities by x. At x = 0 these are the original
distributions. This object supplies only the fields needed for integration.
"""
function ccs_law(g0, x::Real, p::Params)
    I = size(g0.logΘ, 1)
    dT = LogNormal(-p.σϵ^2 / 2 + x / p.α, p.σϵ)
    dO = Matrix{LogNormal{Float64}}(undef, I, 2)
    for g in 1:2, i in g0.nonteach
        dO[i, g] = LogNormal(g0.logΘ[i, g] - p.α * p.σϵ^2 / 2 + x, p.α * p.σϵ)
    end
    return (; dT, dO, ϵTgrid = g0.ϵTgrid, lϵT = g0.lϵT, XOgrid = g0.XOgrid, lXO = g0.lXO, nonteach = g0.nonteach,
              logΘ = g0.logΘ, nϵT = g0.nϵT, nXO = g0.nXO, x = Float64(x))
end

"Extend both ends by n log steps of size Δ, then return levels."
pad_grid(v, Δ, n) = n == 0 ? copy(v) : vcat(exp.(log(v[1]) .- Δ .* (n:-1:1)), v, exp.(log(v[end]) .+ Δ .* (1:n)))

"""
    ccs_grids(p, g0, ccs, pad) -> gr

Extend the log grids by at least pad/α for teaching and pad for outside work.
Preserve spacing and use the same number of outside nodes for both genders.
`gr.ccs.laws[l][k]` holds the distribution for draw k in location l.
"""
function ccs_grids(p::Params, g0, ccs, pad)
    pad ≥ 0.0 || throw(ArgumentError("the CCS grid pad must be nonnegative, got $pad"))
    L = g0.L
    lT0 = log.(g0.ϵTgrid)
    ΔT  = (lT0[end] - lT0[1]) / (length(lT0) - 1)
    nT  = pad > 0.0 ? ceil(Int, pad / p.α / ΔT) : 0
    ϵTgrid = pad_grid(g0.ϵTgrid, ΔT, nT)
    ΔO  = [(log(g0.XOgrid[end, g]) - log(g0.XOgrid[1, g])) / (size(g0.XOgrid, 1) - 1) for g in 1:2]
    nO  = pad > 0.0 ? maximum(ceil(Int, pad / ΔO[g]) for g in 1:2) : 0
    XOgrid = nO == 0 ? copy(g0.XOgrid) : hcat((pad_grid(g0.XOgrid[:, g], ΔO[g], nO) for g in 1:2)...)
    gl = (; ϵTgrid, lϵT = log.(ϵTgrid), XOgrid, lXO = log.(XOgrid), nonteach = g0.nonteach, logΘ = g0.logΘ,
            nϵT = length(ϵTgrid), nXO = size(XOgrid, 1))
    c     = ccs === nothing ? nothing : ccs.c
    rules = [ccs_rule(c === nothing ? nothing : c[l], p) for l in 1:L]
    laws  = [[ccs_law(gl, x, p) for x in r.x] for r in rules]
    lQT   = log.(g0.QT)
    return (; g0.z, g0.Πz, g0.Nz, g0.Q, g0.QT, g0.la, g0.t, g0.I, g0.L, dT = nothing, gl.ϵTgrid, dO = nothing,
              gl.XOgrid, gl.lϵT, gl.lXO, g0.logΘ, g0.nonteach, gl.nϵT, gl.nXO, g0.PT, g0.pk,
              ccs = (; x = [r.x for r in rules], w = [r.w for r in rules], laws, base = ccs_law(gl, 0.0, p),
                       pad = Float64(pad), lQT = ccs === nothing ? lQT : collect(Float64, ccs.lQT),
                       c = c === nothing ? nothing : [copy(v) for v in c], nq = p.ccs_nq, draws = p.ccs_draws, rho = p.ccs_rho))
end

"""
    MixedMaps

Each `maps[k]` pairs common value splines with the shock distribution for draw
`x[k]`. The integration helpers average across draws using `w`. Use `over_draws` for
draw-dependent quantities and evaluate occupation probabilities within each draw.
"""
struct MixedMaps{C<:ChoiceMaps}
    maps::Vector{C}
    w::Vector{Float64}
    x::Vector{Float64}
    g::Int
    WTv::Vector{Float64}; WOv::Vector{Float64}
end

"Build the cell's splines once and pair them with each local draw."
function mixed_maps(WTv, WOv, g, l, gr)
    laws = gr.ccs.laws[l]
    cm1  = choice_maps(WTv, WOv, g, laws[1])
    maps = [k == 1 ? cm1 : ChoiceMaps(cm1.splWT, cm1.splWO, cm1.splWTinv, cm1.splWOinv, cm1.WTv, cm1.WOv, g, laws[k])
            for k in eachindex(laws)]
    return MixedMaps(maps, gr.ccs.w[l], gr.ccs.x[l], g, cm1.WTv, cm1.WOv)
end

"Average teaching integrals over local teacher draws."
function integrate_teach(q, cm::MixedMaps, gr; k = 3)
    I = 0.0
    for j in eachindex(cm.w)
        I += cm.w[j] * integrate_teach(q, cm.maps[j], cm.maps[j].gr; k)
    end
    return I
end

"Average outside integrals over local teacher draws."
function integrate_nonteach(q, cm::MixedMaps, gr; k = 3)
    I = 0.0
    for j in eachindex(cm.w)
        I += cm.w[j] * integrate_nonteach(q, cm.maps[j], cm.maps[j].gr; k)
    end
    return I
end

"`integrate_choice` over the draws of a `MixedMaps`."
integrate_choice(qT, qO, cm::MixedMaps, gr; k = 3) =
    (integrate_teach(qT, cm, gr; k), integrate_nonteach(qO, cm, gr; k))

"""
    over_draws(f, cm, gr)

Average `f(cm_k, law_k, x_k)` over teacher draws. Pass `law_k` to integration and
conditional expectation helpers. Recover true shocks as ϵ_T = ϵ̃_T exp(−x/α) and X_O
= X̃_O exp(−x). Without random assignment, call `f(cm, gr, 0.0)` once.
"""
over_draws(f, cm::ChoiceMaps, gr) = f(cm, gr, 0.0)
function over_draws(f, cm::MixedMaps, gr)
    acc = cm.w[1] .* f(cm.maps[1], cm.maps[1].gr, cm.x[1])
    for k in 2:length(cm.w)
        acc = acc .+ cm.w[k] .* f(cm.maps[k], cm.maps[k].gr, cm.x[k])
    end
    return acc
end

"Standard deviation of log r under the quadrature rule (zero for one node)."
rule_sd(x, w) = sqrt(max(sum(w .* x .^ 2) - sum(w .* x)^2, 0.0))

# -----------------------------------------------------------------------------
# 5. Parental altruism
#
# `compute_lambda` averages expected warm glow across the child's gender and
# inherited ability using Πz, then multiplies by λ. Outside teaching, the winning
# occupation is uncertain given X_O*. Average the warm-glow kernel over its
# conditional distribution.
# -----------------------------------------------------------------------------
function Ewarm_nonteach(cap, x, g, p::Params, gr)
    is_log_kernel(p.ψ) && return log(cap / p.href) - argmax_mean(identity, gr, g, x)
    u = (1 - p.ψ) * log(cap / p.href) + log(EΘpow(gr, g, x, p.ψ))
    return expm1(u) / (1 - p.ψ)
end

"""
    child_Ef(l, g, zi, hh, p, gr)

Expected warm glow for a child of gender g and ability index zi born in l. Integrate
over occupations and, with random assignment, teacher draws. Each draw changes the
conditional distribution of outside productivity Θ.
"""
function child_Ef(l, g, zi, hh, p::Params, gr)
    p.college && return college_child_Ef(l, g, zi, hh, p, gr)
    cm = choice_maps(hh, g, l, zi, gr)
    fT = warm.(hh.hT[g, l, zi, :], p.ψ, p.href)
    return over_draws(cm, gr) do cmk, law, _
        fO = [Ewarm_nonteach(hh.capO[g, l, zi, k], law.XOgrid[k, g], g, p, law) for k in 1:law.nXO]
        sum(integrate_choice(fT, fO, cmk, law))
    end
end

function compute_lambda(hh, p::Params, gr)
    (; Nz, L, Πz) = gr
    iszero(p.λ) && return zeros(Nz, L)
    Ef = [(child_Ef(l, 1, zi, hh, p, gr) + child_Ef(l, 2, zi, hh, p, gr)) / 2
          for zi in 1:Nz, l in 1:L]
    return p.λ .* (Πz * Ef)
end

# -----------------------------------------------------------------------------
# 6. Household fixed point
# -----------------------------------------------------------------------------
"""
    solve_household(p, gr; tol, maxit, verbose, print_every, hh0, Λ0)

Given Λ, solve each node, update Λ with `compute_lambda` and repeat until occupation
values converge. `hh0` supplies initial policies and, by default, Λ.

Policies (e, s), values W, teacher skills hT and outside capacity capO use [gender,
birthplace, ability index, shock index]. With college, read them from `hh.br1` and
`hh.br0` using `cell_branches`.

`infeasT` and `infeasO` flag nodes where all destinations hit the consumption floor.
`s_resid` and `s_passes` are final-sweep maxima. `s_relaxed` is the largest number
of nodes requiring damping in any sweep.
"""
function solve_household(p::Params, gr; tol = 1e-6, maxit = 500,
                         verbose = false, print_every = 25,
                         hh0 = nothing, Λ0 = hh0 === nothing ? nothing : hh0.Λ)
    p.college && return solve_household_college(p, gr; tol, maxit, verbose, print_every, hh0, Λ0)
    (; Nz, L, nϵT, nXO) = gr
    szT, szO = (2, L, Nz, nϵT), (2, L, Nz, nXO)
    eT = zeros(szT); sT = fill(s_of(p.T, p), szT);           WT = zeros(szT); hT   = zeros(szT)
    eO = zeros(szO); sO = fill(s_of(gr.nonteach[1], p), szO); WO = zeros(szO); capO = zeros(szO)
    infeasT, infeasO = falses(szT), falses(szO)       # no destination above the consumption floor
    if hh0 !== nothing && size(hh0.eT) == szT && size(hh0.eO) == szO
        eT .= hh0.eT; sT .= hh0.sT; eO .= hh0.eO; sO .= hh0.sO
    end
    Λ  = (Λ0 !== nothing && size(Λ0) == (Nz, L)) ? copy(Λ0) : zeros(Nz, L)
    hh = (; eT, sT, WT, hT, eO, sO, WO, capO, Λ, infeasT, infeasO)

    s_resid, s_passes, s_relaxed = 0.0, 0, 0
    t0 = time()
    for it in 1:maxit
        WT_old, WO_old = copy(WT), copy(WO)
        s_resid, s_passes, n_relaxed = 0.0, 0, 0
        # A zero e (unset) gives u0 = −Inf, which the e-solver treats as a cold start.
        for g in 1:2, l in 1:L, zi in 1:Nz
            for k in 1:nϵT
                ϵ  = gr.ϵTgrid[k]
                nd = teach_node(ϵ, zi, l, g, Λ, p, gr)
                e, V̄, s, r, n, rx = solve_node(nd, p, log(eT[g, l, zi, k]), sT[g, l, zi, k])
                eT[g, l, zi, k] = e
                sT[g, l, zi, k] = s
                WT[g, l, zi, k] = log(1 - s) + V̄ - p.cT - p.cTz * log(gr.z[zi])
                hT[g, l, zi, k] = teacher_h(ϵ, zi, l, s, e, p, gr)
                infeasT[g, l, zi, k] = all(≤(C_FLOOR), consumption(nd, s, e, p))
                s_resid, s_passes, n_relaxed = max(s_resid, r), max(s_passes, n), n_relaxed + rx
            end
            for k in 1:nXO
                x  = gr.XOgrid[k, g]
                nd = nonteach_node(x, zi, l, g, Λ, p, gr)
                e, V̄, s, r, n, rx = solve_node(nd, p, log(eO[g, l, zi, k]), sO[g, l, zi, k])
                eO[g, l, zi, k]   = e
                sO[g, l, zi, k]   = s
                WO[g, l, zi, k]   = log(1 - s) + V̄
                capO[g, l, zi, k] = nonteach_cap(x, zi, l, s, e, p, gr)
                infeasO[g, l, zi, k] = all(≤(C_FLOOR), consumption(nd, s, e, p))
                s_resid, s_passes, n_relaxed = max(s_resid, r), max(s_passes, n), n_relaxed + rx
            end
        end
        s_relaxed = max(s_relaxed, n_relaxed)
        Λ .= compute_lambda(hh, p, gr)
        err = max(maximum(abs, WT .- WT_old), maximum(abs, WO .- WO_old))
        if verbose && (it == 1 || it % print_every == 0 || err < tol)
            @printf("    HH %4d/%d  err=%.3e  elapsed=%.1fs\n", it, maxit, err, time() - t0)
            flush(stdout)
        end
        err < tol && break
    end
    return (; hh..., s_resid, s_passes, s_relaxed)
end

# -----------------------------------------------------------------------------
# 7. Location choice, stationary population and aggregates
#
# Use all adults for employment, taxes and housing. Use parents for the next
# generation's birthplace and school. Φ[zi,l] is the mass of young people by ability
# and birthplace. It sums to Mtot/2, one cohort. Each gender receives half the cell
# mass in the integrals below.
# -----------------------------------------------------------------------------
"""
Return teaching and outside probabilities indexed [g, l, zi, k, destination]. With
`split`, the last two indices are residence r and workplace w. With `college`, each
occupation has a pair of arrays (BA, no BA). `who` selects `:all`, `:parents` or
`:childless`.
"""
function location_probs(hh, p::Params, gr; d = nothing, who::Symbol = :all)
    p.college && d === nothing && return college_location_probs(hh, p, gr; who)
    p.split && return nested_location_probs(hh, p, gr; d, who)
    (; Nz, L, nϵT, nXO) = gr
    πT = zeros(2, L, Nz, nϵT, L)
    πO = zeros(2, L, Nz, nXO, L)
    for g in 1:2, l in 1:L, zi in 1:Nz
        for k in 1:nϵT
            nd = teach_node(gr.ϵTgrid[k], zi, l, g, hh.Λ, p, gr; d)
            C  = consumption(nd, hh.sT[g, l, zi, k], hh.eT[g, l, zi, k], p)
            πT[g, l, zi, k, :] .= node_probs(nd, C, p; who)
        end
        for k in 1:nXO
            nd = nonteach_node(gr.XOgrid[k, g], zi, l, g, hh.Λ, p, gr; d)
            C  = consumption(nd, hh.sO[g, l, zi, k], hh.eO[g, l, zi, k], p)
            πO[g, l, zi, k, :] .= node_probs(nd, C, p; who)
        end
    end
    return πT, πO
end

"""
    parent_probs(hh, p, gr, πT, πO) -> (πTk, πOk)

Children attend school where their parents live. With ability-dependent fertility,
multiply parents' probabilities by `gr.pk[zi] / p.pkid`. Entries then count expected
children per adult at each destination. With universal parenthood, reuse the adult
arrays.
"""
function parent_probs(hh, p::Params, gr, πT, πO)
    fertile(p) || return (πT, πO)
    πTk, πOk = location_probs(hh, p, gr; who = :parents)
    iszero(p.pkid_z) && return (πTk, πOk)
    c = gr.pk ./ p.pkid
    return fertility_weighted(πTk, c), fertility_weighted(πOk, c)
end

"Scale each ability slice by `c[zi]` in every education branch."
function fertility_weighted(π::AbstractArray, c)
    out = copy(π)
    for zi in axes(out, 3)
        selectdim(out, 3, zi) .*= c[zi]
    end
    return out
end
fertility_weighted(π::Tuple, c) = map(x -> fertility_weighted(x, c), π)

"""
    migration_probs(πT, πO, hh, p, gr) -> πbar

Integrate over occupation, gender and education to get `πbar[l, zi, r]` from
birthplace l to residence r. Adult inputs describe migration. Inputs from
`parent_probs` describe where children are born.
"""
function migration_probs(πT, πO, hh, p::Params, gr)
    (; Nz, L) = gr
    πbar = zeros(L, Nz, L)
    for l in 1:L, zi in 1:Nz, g in 1:2, br in cell_branches(hh, πT, πO, p, g, l, zi)
        cm = choice_maps(br.h, g, l, zi, gr)
        for lp in 1:L
            IT, IO = integrate_choice(br.πT[g, l, zi, :, lp], br.πO[g, l, zi, :, lp], cm, gr)
            πbar[l, zi, lp] += br.w * (IT + IO) / 2
        end
    end
    return πbar
end

"""
    stationary_phi(πT, πO, hh, p, gr) -> (Φ, πbar)

Combine the birthplace transition `πbar` with ability inheritance `Πz` to get the
stationary mass `Φ[zi,l]`. Pass `parent_probs` when fertility varies. With `pkid_z ≠
0`, row sums equal expected children per adult and can differ from one. Normalise
the left Perron vector at each iteration.
"""
function stationary_phi(πT, πO, hh, p::Params, gr)
    (; Nz, L, Πz) = gr
    πbar = migration_probs(πT, πO, hh, p, gr)
    idx(l, zi) = (l - 1) * Nz + zi
    P = zeros(L * Nz, L * Nz)
    for l in 1:L, zi in 1:Nz, lp in 1:L, zpi in 1:Nz
        P[idx(l, zi), idx(lp, zpi)] = πbar[l, zi, lp] * Πz[zi, zpi]
    end
    Φ = (fertile(p) && !iszero(p.pkid_z) ? perron_left(P) : stationary(P)) .* (p.Mtot / 2)
    return reshape(Φ, Nz, L), πbar
end

"Compute the unit-mass left Perron vector by normalised power iteration."
function perron_left(K; tol = 1e-13, max_iter = 100_000)
    v = fill(1 / size(K, 1), size(K, 1))
    for _ in 1:max_iter
        v_new = vec(v' * K)
        v_new ./= sum(v_new)
        converged = maximum(abs, v_new .- v) < tol
        v = v_new
        converged && break
    end
    return v
end

"""
    peer_log_ability(Φ, gr) -> Vector

Centre students' mean log ability in each school location on the stationary mean
under Πz. The student-weighted average is zero in equilibrium without fertility
selection. Empty locations receive zero.
"""
function peer_log_ability(Φ, gr)
    lz  = log.(gr.z)
    ref = dot(stationary(gr.Πz), lz)
    return [(m = sum(view(Φ, :, l)); m > 0 ? dot(view(Φ, :, l), lz) / m - ref : 0.0) for l in 1:gr.L]
end

"""
    adult_log_h(Φ, πT, πO, hh, p, gr) -> (; m, H, Hbar)

Use all adults' location choices, including home producers and childless adults.
Return resident mass `m`, mean log human capital `H` by residence (NaN if empty) and
the population mean `Hbar`.

Adults acquired skills at their birthplace. For outside workers, subtract the log BA
premium and expected log productivity from log capacity. `argmax_mean` conditions on
outside capacity within each teacher draw.
"""
function adult_log_h(Φ, πT, πO, hh, p::Params, gr)
    (; Nz, L, nXO) = gr
    ccs = ccs_on(gr)
    EΘ = ccs ? nothing :
         [[argmax_mean(identity, gr, g, gr.XOgrid[k, g]) for k in 1:nXO] for g in 1:2]   # E[log Θ_{i*} | X_O*], by gender
    m = zeros(L); S = zeros(L)
    for l in 1:L, zi in 1:Nz, g in 1:2, br in cell_branches(hh, πT, πO, p, g, l, zi)
        mass = Φ[zi, l] / 2 * br.w
        iszero(mass) && continue
        cm  = choice_maps(br.h, g, l, zi, gr)
        lhT = log.(br.h.hT[g, l, zi, :])
        if ccs                                   # remove credentials before averaging over teacher draws
            lcO = log.(br.h.capO[g, l, zi, :] ./ credential(p, br.d))
            for lp in 1:L
                πTv, πOv = br.πT[g, l, zi, :, lp], br.πO[g, l, zi, :, lp]
                mT, mO = integrate_choice(πTv, πOv, cm, gr)
                sT = integrate_teach(πTv .* lhT, cm, gr)
                sO = over_draws(cm, gr) do cmk, law, _
                    EΘk = [argmax_mean(identity, law, g, law.XOgrid[k, g]) for k in 1:nXO]
                    integrate_nonteach(πOv .* (lcO .- EΘk), cmk, law)
                end
                m[lp] += mass * (mT + mO)
                S[lp] += mass * (sT + sO)
            end
            continue
        end
        lhO = log.(br.h.capO[g, l, zi, :] ./ credential(p, br.d)) .- EΘ[g]
        for lp in 1:L
            πTv, πOv = br.πT[g, l, zi, :, lp], br.πO[g, l, zi, :, lp]
            mT, mO = integrate_choice(πTv, πOv, cm, gr)
            sT, sO = integrate_choice(πTv .* lhT, πOv .* lhO, cm, gr)
            m[lp] += mass * (mT + mO)
            S[lp] += mass * (sT + sO)
        end
    end
    return (; m, H = [m[l] > 0 ? S[l] / m[l] : NaN for l in 1:L], Hbar = sum(S) / sum(m))
end

"""
    peer_spec(p) -> String

A and B use student ability. C and D use adult human capital. B and D include group
size.
"""
peer_spec(p::Params) = p.peer_input === :ability ? (p.peer_total ? "B" : "A") : (p.peer_total ? "D" : "C")

"Description of the peer specification of `p` (`peer_spec`)."
peer_spec_name(p::Params) = string(p.peer_total ? "total " : "mean ",
                                   p.peer_input === :ability ? "ability of the students" : "human capital of the adult residents")

"""
    peer_terms(Φ, πT, πO, hh, p, gr; adults) -> (; mean, scale, mass)

Return local group size `mass`, centred mean log skill `mean` and `scale` =
log(group size / average size). Both log terms are zero in empty locations. Pass
`adults` to reuse `adult_log_h` results.
"""
function peer_terms(Φ, πT, πO, hh, p::Params, gr;
                    adults = p.peer_input === :hc ? adult_log_h(Φ, πT, πO, hh, p, gr) : nothing)
    if p.peer_input === :ability
        mterm = peer_log_ability(Φ, gr)
        mass  = vec(sum(Φ; dims = 1))
    else
        mass  = adults.m
        mterm = [mass[l] > 0 ? adults.H[l] - adults.Hbar : 0.0 for l in 1:gr.L]
    end
    avg = sum(mass) / gr.L
    return (; mean = mterm, scale = [mass[l] > 0 ? log(mass[l] / avg) : 0.0 for l in 1:gr.L], mass)
end

"""
    peer_log_input(Φ, πT, πO, hh, p, gr; adults) -> Vector

Return `la` = log P, the peer term in Q = QT P^ψa. Use student ability (`:ability`)
or adult residents' human capital (`:hc`). Centring adult log skills on their
economy-wide mean keeps the overall level of Q from feeding back through skills.

With `peer_total`, add log relative group size to the mean term. This allows changes
in group size to affect the level of school quality.
"""
function peer_log_input(Φ, πT, πO, hh, p::Params, gr;
                        adults = p.peer_input === :hc ? adult_log_h(Φ, πT, πO, hh, p, gr) : nothing)
    p.peer_input === :ability && !p.peer_total && return peer_log_ability(Φ, gr)    # default student mean
    t = peer_terms(Φ, πT, πO, hh, p, gr; adults)
    return p.peer_total ? t.mean .+ t.scale : t.mean
end

"""
    aggregates(Φ, πT, πO, hh, p, gr) -> (H̃_T, M, t)

Return teacher input HT = ∫ h_eff^(β/σ), population M = 2 Σ_z Φ and local tax rates
t. Each rate funds the teacher wage bill from taxable income, subject to `TAX_CAP`.

`aggregate_sums` also returns `wagebill` and `income`. The tax base includes teacher
pay after the earnings wedge and outside capacity including credentials and home
production. The rent fund uses this same base.
"""
function aggregates(Φ, πT, πO, hh, p::Params, gr)
    a = aggregate_sums(Φ, πT, πO, hh, p, gr)
    return a.HT, a.M, a.t
end

function aggregate_sums(Φ, πT, πO, hh, p::Params, gr)
    (; Nz, L) = gr
    expo = p.β / p.σ
    HT = zeros(L); income = zeros(L); wagebill = zeros(L)
    for l in 1:L, zi in 1:Nz
        mass0 = Φ[zi, l] / 2                     # per gender
        iszero(mass0) && continue
        for g in 1:2, br in cell_branches(hh, πT, πO, p, g, l, zi)
            mass = mass0 * br.w
            cm   = choice_maps(br.h, g, l, zi, gr)
            hTv  = br.h.hT[g, l, zi, :]
            hEv  = effective_h(hTv, zi, p, gr)
            pf   = teacher_pay_factor(br.h.sT[g, l, zi, :], p, br.d)
            capO = br.h.capO[g, l, zi, :]
            for lp in 1:L
                πTv = br.πT[g, l, zi, :, lp]
                wT  = integrate_teach(πTv .* p.κ[lp] .* hTv .^ p.γ .* pf, cm, gr)
                HT[lp]       += mass * integrate_teach(πTv .* hEv .^ expo, cm, gr)
                wagebill[lp] += mass * wT
                income[lp]   += mass * ((1 - p.τω[p.T, g]) * wT +
                                        integrate_nonteach(br.πO[g, l, zi, :, lp] .* capO, cm, gr))
            end
        end
    end
    M = 2 .* vec(sum(Φ; dims = 1))
    t = [income[lp] > 0 ? clamp(wagebill[lp] / income[lp], 0.0, TAX_CAP) : 0.0 for lp in 1:L]
    return (; HT, M, t, income, wagebill)
end

# Residence and workplace marginals serve different purposes below.
"Joint probabilities [g, l, zi, k, r, w], one array per education branch."
const JointProbs = Union{AbstractArray{<:Real,6}, Tuple{AbstractArray{<:Real,6}, AbstractArray{<:Real,6}}}

"Sum over workplaces to get residence probabilities."
residence_probs(π::AbstractArray{<:Real,6}) = dropdims(sum(π; dims = 6); dims = 6)
residence_probs(π::Tuple) = map(residence_probs, π)

"Sum over residences to get workplace probabilities."
workplace_probs(π::AbstractArray{<:Real,6}) = dropdims(sum(π; dims = 5); dims = 5)
workplace_probs(π::Tuple) = map(workplace_probs, π)

"The joint probabilities of node k in cell (g, l, zi) as a vector over the pairs d = (r − 1)L + w."
pair_probs(π, g, l, zi, k) = vec(permutedims(π[g, l, zi, k, :, :]))

"""
    nested_location_probs(hh, p, gr; d = nothing, who = :all) -> (πTW, πOW)

Return joint residence and workplace probabilities indexed [g, l, zi, k, r, w]. `d`
selects the education branch and `who` selects the fertility group.
"""
function nested_location_probs(hh, p::Params, gr; d = nothing, who::Symbol = :all)
    (; Nz, L, nϵT, nXO) = gr
    πT = zeros(2, L, Nz, nϵT, L, L)
    πO = zeros(2, L, Nz, nXO, L, L)
    for g in 1:2, l in 1:L, zi in 1:Nz
        for k in 1:nϵT
            nd = teach_node(gr.ϵTgrid[k], zi, l, g, hh.Λ, p, gr; d)
            C  = consumption(nd, hh.sT[g, l, zi, k], hh.eT[g, l, zi, k], p)
            πT[g, l, zi, k, :, :] .= reshape(node_probs(nd, C, p; who), L, L)'
        end
        for k in 1:nXO
            nd = nonteach_node(gr.XOgrid[k, g], zi, l, g, hh.Λ, p, gr; d)
            C  = consumption(nd, hh.sO[g, l, zi, k], hh.eO[g, l, zi, k], p)
            πO[g, l, zi, k, :, :] .= reshape(node_probs(nd, C, p; who), L, L)'
        end
    end
    return πT, πO
end

"""
Sum over workplaces before computing Φ because children attend school where they
live.
"""
stationary_phi(πT::JointProbs, πO::JointProbs, hh, p::Params, gr) =
    stationary_phi(residence_probs(πT), residence_probs(πO), hh, p, gr)

"Use residence marginals to track migration from birthplace to adult residence."
migration_probs(πT::JointProbs, πO::JointProbs, hh, p::Params, gr) =
    migration_probs(residence_probs(πT), residence_probs(πO), hh, p, gr)

"Group adults' human capital by residence."
adult_log_h(Φ, πT::JointProbs, πO::JointProbs, hh, p::Params, gr) =
    adult_log_h(Φ, residence_probs(πT), residence_probs(πO), hh, p, gr)

"""
Residents finance local schools. Sum taxable income by residence before commuting
costs, and teacher input and pay by workplace. The tax rate in r funds teachers
working there from the incomes of residents.
"""
function aggregate_sums(Φ, πT::JointProbs, πO::JointProbs, hh, p::Params, gr)
    (; Nz, L) = gr
    expo = p.β / p.σ
    HT = zeros(L); income = zeros(L); wagebill = zeros(L)
    for l in 1:L, zi in 1:Nz
        mass0 = Φ[zi, l] / 2                     # per gender
        iszero(mass0) && continue
        for g in 1:2, br in cell_branches(hh, πT, πO, p, g, l, zi)
            mass = mass0 * br.w
            cm   = choice_maps(br.h, g, l, zi, gr)
            hTv  = br.h.hT[g, l, zi, :]
            hEv  = effective_h(hTv, zi, p, gr)
            pf   = teacher_pay_factor(br.h.sT[g, l, zi, :], p, br.d)
            capO = br.h.capO[g, l, zi, :]
            for r in 1:L
                πOr = vec(sum(br.πO[g, l, zi, :, r, :]; dims = 2))        # non-teachers: residence only
                income[r] += mass * integrate_nonteach(πOr .* capO, cm, gr)
                for w in 1:L
                    πTv = br.πT[g, l, zi, :, r, w]
                    wT  = integrate_teach(πTv .* p.κ[w] .* hTv .^ p.γ .* pf, cm, gr)
                    HT[w]       += mass * integrate_teach(πTv .* hEv .^ expo, cm, gr)
                    wagebill[w] += mass * wT
                    income[r]   += mass * (1 - p.τω[p.T, g]) * wT
                end
            end
        end
    end
    M = 2 .* vec(sum(Φ; dims = 1))
    t = [income[r] > 0 ? clamp(wagebill[r] / income[r], 0.0, TAX_CAP) : 0.0 for r in 1:L]
    return (; HT, M, t, income, wagebill)
end

"""
    split_probs(hh, p, gr) -> NamedTuple

`Pi_TW` and `Pi_OW` are joint probabilities. `Pi_Tr` and `Pi_Or` are residence
marginals. With college each is a (BA, no BA) pair. The unsplit fields `Pi_T` and
`Pi_O` are `nothing`.

`πbar` tracks adult migration. Fields ending in `k` and `πbar_kid` use
`parent_probs` for the next generation, including fertility weights when needed.
These determine Φ.
"""
function split_probs(hh, p::Params, gr)
    Pi_TW, Pi_OW = location_probs(hh, p, gr)
    Pi_TWk, Pi_OWk = parent_probs(hh, p, gr, Pi_TW, Pi_OW)
    Φ, πbar_kid = stationary_phi(Pi_TWk, Pi_OWk, hh, p, gr)
    πbar = fertile(p) ? migration_probs(Pi_TW, Pi_OW, hh, p, gr) : πbar_kid
    Pi_Tr, Pi_Or = residence_probs(Pi_TW), residence_probs(Pi_OW)
    Pi_Trk, Pi_Ork = fertile(p) ? (residence_probs(Pi_TWk), residence_probs(Pi_OWk)) : (Pi_Tr, Pi_Or)
    return (; Pi_T = nothing, Pi_O = nothing, Pi_Tr, Pi_Or, Pi_TW, Pi_OW, Φ, πbar,
              Pi_Tk = nothing, Pi_Ok = nothing, Pi_TWk, Pi_OWk, Pi_Trk, Pi_Ork, πbar_kid)
end

"""
    teachers_by_workplace(Φ, πT, πO, hh, p, gr) -> Vector

Integrate teacher mass by workplace for the staffing target `fte_rule`.
"""
function teachers_by_workplace(Φ, πT::JointProbs, πO::JointProbs, hh, p::Params, gr)
    (; Nz, L) = gr
    n = zeros(L)
    for l in 1:L, zi in 1:Nz, g in 1:2, br in cell_branches(hh, πT, πO, p, g, l, zi)
        mass = Φ[zi, l] / 2 * br.w
        iszero(mass) && continue
        cm = choice_maps(br.h, g, l, zi, gr)
        for r in 1:L, w in 1:L
            n[w] += mass * integrate_teach(br.πT[g, l, zi, :, r, w], cm, gr)
        end
    end
    return n
end

"""
    fte_gap(Φ, πT, πO, hh, p, gr) -> Float64

Log teachers per pupil in location 2 minus location 1 (`gap_teachers_pp`). Count
teachers by workplace and pupils by residence.
"""
function fte_gap(Φ, πT::JointProbs, πO::JointProbs, hh, p::Params, gr)
    n = teachers_by_workplace(Φ, πT, πO, hh, p, gr)
    S = vec(sum(Φ; dims = 1))
    return log(n[2] / S[2]) - log(n[1] / S[1])
end

"""
    ccs_teacher_moments(Φ, πT, πO, hh, p, gr; c0 = nothing, order = 2 * p.ccs_nq) -> (; n, μ, c)

By workplace, return teacher mass `n`, mean log effectiveness `μ` and its central
moments `c[w][j + 1]` for orders j = 0 through `order`. These determine class size,
mean log quality and the random assignment rule. Pass the previous mean as `c0` to
centre powers accurately. Otherwise estimate it in a preliminary pass.

Use cubic splines for `n` and `μ` to match `aggregates`. For the moments, integrate
all powers together using linear splines for nonnegative workplace probabilities.
Normalise and centre with this pass's own mass and mean. Shared quadrature weights
keep the moment matrix positive semidefinite.
"""
function ccs_teacher_moments(Φ, πT, πO, hh, p::Params, gr; c0 = nothing, order::Int = 2 * p.ccs_nq)
    (; Nz, L, lϵT) = gr
    if c0 === nothing || !all(isfinite, c0)
        c0 = order ≤ 1 ? zeros(L) : ccs_teacher_moments(Φ, πT, πO, hh, p, gr; c0 = zeros(L), order = 1).μ
        c0 = [isfinite(v) ? v : 0.0 for v in c0]
    end
    J = order
    raw = [zeros(J + 1) for _ in 1:L]
    n, s1 = zeros(L), zeros(L)
    for l in 1:L, zi in 1:Nz, g in 1:2, br in cell_branches(hh, πT, πO, p, g, l, zi)
        mass = Φ[zi, l] / 2 * br.w
        iszero(mass) && continue
        cm  = choice_maps(br.h, g, l, zi, gr)
        lh  = log.(effective_h(br.h.hT[g, l, zi, :], zi, p, gr))
        slh = Spline1D(lϵT, lh)
        for w in 1:L
            πv = br.πT[g, l, zi, :, w]
            all(iszero, πv) && continue
            # Match the cubic integrals in `aggregates` so n equals HT when β = 0.
            n[w]  += mass * integrate_teach(πv, cm, gr)
            s1[w] += mass * integrate_teach(πv .* lh, cm, gr)
            sπ = Spline1D(lϵT, πv; k = 1)
            v  = over_draws(cm, gr) do cmk, law, _
                teacher_moment_pass(cmk, law, slh, sπ, lh, πv, c0[w], J)
            end
            raw[w] .+= mass .* v
        end
    end
    μ = [n[w] > 0.0 ? s1[w] / n[w] : NaN for w in 1:L]
    c = map(1:L) do w
        raw[w][1] > 0.0 || return fill(NaN, J + 1)
        m = raw[w] ./ raw[w][1]                  # raw moments about c0, mass 1 (the pass's own measure)
        d = m[2]                                  # μ − c0
        [sum(binomial(j, i) * m[i + 1] * (-d)^(j - i) for i in 0:j) for j in 0:J]
    end
    return (; n, μ, c)
end

"""
    teacher_moment_pass(cm, law, slh, sπ, lh, πv, c0, J) -> Vector

For one cell, draw and workplace, integrate powers 0 through J of log effectiveness
minus c0. Weight by shock density, teaching probability and workplace probability.
Include tail mass at the endpoints.
"""
function teacher_moment_pass(cm::ChoiceMaps, law, slh, sπ, lh, πv, c0, J)
    (; dT, ϵTgrid, lϵT) = law
    function f(u)
        wt = teach_wt_log(cm, u)
        wt <= 0.0 && return zeros(J + 1)
        ϵ = exp(u)
        a = pdf(dT, ϵ) * ϵ * wt * max(sπ(u), 0.0)
        d = slh(u) - c0
        return [a * d^j for j in 0:J]
    end
    I  = quadgk(f, lϵT...)[1]
    lo, hi = ϵTgrid[1], ϵTgrid[end]
    a1 = cdf(dT, lo) * πv[1] * teach_wt(cm, lo)
    a2 = ccdf(dT, hi) * πv[end] * teach_wt(cm, hi)
    return I .+ a1 .* (lh[1] - c0) .^ (0:J) .+ a2 .* (lh[end] - c0) .^ (0:J)
end

"Use workplace marginals for teacher moments."
ccs_teacher_moments(Φ, πT::JointProbs, πO::JointProbs, hh, p::Params, gr; kw...) =
    ccs_teacher_moments(Φ, workplace_probs(πT), workplace_probs(πO), hh, p, gr; kw...)

"Initial response of the staffing gap to b = BT[2], refined by secant steps."
const FTE_SLOPE0 = 3.0
"A small estimated slope can make the staffing update overshoot."
const FTE_SLOPE_MIN, FTE_SLOPE_MAX = 1.5, 48.0
"Maximum change in b per iteration (utility units)."
const FTE_STEP_MAX = 0.25
"Wait for other aggregates to settle before updating b."
const FTE_SETTLE = 1e-2
"Estimate the slope only from settled iterations with a measurable change in b."
const FTE_SECANT_ERR, FTE_SECANT_DB = 1e-4, 1e-4

# -----------------------------------------------------------------------------
# 7b. Housing (Eckert and Kleineberg 2024)
#
# Adults spend a fraction aH of income remaining after fixed costs and subsistence
# on housing above the floor h̲ = hmin Cbar. For a resident with `consumption` S
# facing rent R, housing demand is h̲ + aH S/R. Indirect utility adds −μ aH log R to
# `amenity`, and `goods_cost` includes R h̲.
#
# With `hsupply = :rents`, observed rents imply stocks through demand. With
# `:stock`, `solve_ge` adjusts rents until demand equals supply by residence. Use
# `housing_stock_params` to anchor a supply curve at a benchmark.
#
# Absentee owners receive rents by default. With `rentfund`, adults receive pooled
# rents in proportion to taxable earnings. The untaxed dividend raises the return to
# schooling and stays outside the school budget. See housing/housing.jl for
# distributional diagnostics.
# -----------------------------------------------------------------------------
"Largest step of a log rent in one outer iteration of `solve_ge` (`hsupply = :stock`)."
const RENT_STEP_MAX = 0.5
"Floor of the gain on the rent differences in `solve_ge` (its ceiling is `damping`)."
const RENT_GAIN_MIN = 0.005
"Largest fall and rise of that gain in one outer iteration (factors)."
const RENT_GAIN_DOWN, RENT_GAIN_UP = 0.25, 2.0

"""
    housing_spending(C, r, p)
    housing_outlay(C, r, p)

Return an adult's housing spending and total consumption outlay, respectively. `C`
is spending above both floors. Add the floors back to measure the housing share.
"""
housing_spending(C, r, p::Params) = p.rent[r] * p.hmin * p.Cbar + p.aH * C
housing_outlay(C, r, p::Params)   = C + p.rent[r] * p.hmin * p.Cbar + p.csub * p.Cbar

"""
    housing_demand(Φ, πT, πO, hh, p, gr) -> (; adults, S, X, H, spend, outlay)

Aggregate adults and spending by residence, summing over workplaces. `S` is spending
above both floors. `X` adds back minimum housing costs and `outlay` also adds back
subsistence goods. Housing demand `H` equals housing spending `spend` divided by
rent.
"""
function housing_demand(Φ, πT, πO, hh, p::Params, gr)
    (; Nz, L, nϵT, nXO) = gr
    joint  = πT isa JointProbs
    adults = zeros(L); S = zeros(L)
    PT = zeros(nϵT, L); CT = zeros(nϵT, L); PO = zeros(nXO, L); CO = zeros(nXO, L)
    # Each row holds residence probabilities and probability-weighted consumption.
    function by_residence!(P, Cs, k, C, π)
        if joint                                  # destinations d = (r − 1)L + w: [w, r]
            πm, Cm = reshape(π, L, L), reshape(C, L, L)
            for r in 1:L
                P[k, r]  = sum(view(πm, :, r))
                Cs[k, r] = sum(πm[w, r] * Cm[w, r] for w in 1:L)
            end
        else
            for r in 1:L
                P[k, r]  = π[r]
                Cs[k, r] = π[r] * C[r]
            end
        end
        return nothing
    end
    for l in 1:L, zi in 1:Nz
        mass0 = Φ[zi, l] / 2                     # per gender
        iszero(mass0) && continue
        for g in 1:2, br in cell_branches(hh, πT, πO, p, g, l, zi)
            mass = mass0 * br.w
            hb   = br.h
            for k in 1:nϵT
                nd = teach_node(gr.ϵTgrid[k], zi, l, g, hb.Λ, p, gr; d = br.d)
                by_residence!(PT, CT, k, consumption(nd, hb.sT[g, l, zi, k], hb.eT[g, l, zi, k], p),
                              joint ? pair_probs(br.πT, g, l, zi, k) : br.πT[g, l, zi, k, :])
            end
            for k in 1:nXO
                nd = nonteach_node(gr.XOgrid[k, g], zi, l, g, hb.Λ, p, gr; d = br.d)
                by_residence!(PO, CO, k, consumption(nd, hb.sO[g, l, zi, k], hb.eO[g, l, zi, k], p),
                              joint ? pair_probs(br.πO, g, l, zi, k) : br.πO[g, l, zi, k, :])
            end
            cm = choice_maps(hb, g, l, zi, gr)
            for r in 1:L
                adults[r] += mass * sum(integrate_choice(PT[:, r], PO[:, r], cm, gr))
                S[r]      += mass * sum(integrate_choice(CT[:, r], CO[:, r], cm, gr))
            end
        end
    end
    h̲     = p.hmin * p.Cbar
    X     = S .+ p.rent .* h̲ .* adults
    spend = p.rent .* h̲ .* adults .+ p.aH .* S
    return (; adults, S, X, H = spend ./ p.rent, spend, outlay = X .+ p.csub * p.Cbar .* adults)
end

"""
    housing_supply(p) -> Vector

Evaluate each location's supply curve at current rents.
"""
housing_supply(p::Params) = p.hstock .* (p.rent ./ p.rent0) .^ p.ξH

"""
    clearing_rent(X, m, r, p) -> R

For resident mass m and outlay X, solve (1 − aH) hmin Cbar m + aH X/R = hstock
(R/rent0)^ξH. Use the closed form for fixed stock and bisect in log rent otherwise.
Return Inf if fixed stock cannot cover rent-independent demand, or NaN for
nonpositive outlay.
"""
function clearing_rent(X, m, r, p::Params)
    X > 0.0 || return NaN
    f = (1 - p.aH) * p.hmin * p.Cbar * m          # the part of demand that does not respond to the rent
    ξ, H0, R0 = p.ξH[r], p.hstock[r], p.rent0[r]
    iszero(ξ) && return H0 > f ? p.aH * X / (H0 - f) : Inf
    excess(ρ) = log(f + p.aH * X * exp(-ρ)) - log(H0) - ξ * (ρ - log(R0))     # log demand − log supply at R = e^ρ
    lo = hi = log(R0)
    while excess(lo) < 0.0; lo -= 1.0; end
    while excess(hi) > 0.0; hi += 1.0; end
    while hi - lo > 1e-14 * max(1.0, abs(lo))
        mid = (lo + hi) / 2
        excess(mid) > 0.0 ? (lo = mid) : (hi = mid)
    end
    return exp((lo + hi) / 2)
end

"""
    housing_block(sol) -> NamedTuple

Compute `sol.housing` by residence. With given rents, stock equals demand. With
given supply curves, `resid` is log(H/stock) and `rent_clear` clears the market
holding residents fixed.

`share` divides total housing spending by total outlay. `share_r` gives local shares
and `gap_mean` the log gap in spending per adult (location 2 minus 1).

`budget_resid` is local tax revenue less teacher pay. `D_implied` divides rents by
taxable income. `fund_resid` is the fraction of rents left after paying the actual
dividend `D`.
"""
function housing_block(sol)
    (; Φ, hh, p, gr, t) = sol
    πT, πO = sol_probs(sol)
    hd   = housing_demand(Φ, πT, πO, hh, p, gr)
    agg  = aggregate_sums(Φ, πT, πO, hh, p, gr)
    L    = gr.L
    stockmode  = p.hsupply === :stock
    stock      = stockmode ? housing_supply(p) : copy(hd.H)
    rent_clear = stockmode ? [clearing_rent(hd.X[r], hd.adults[r], r, p) for r in 1:L] : copy(p.rent)
    rents, base = sum(hd.spend), sum(agg.income)
    spend_pc = hd.spend ./ hd.adults
    return (; rent = copy(p.rent), H = hd.H, stock, resid = log.(hd.H ./ stock), rent_clear, spend = hd.spend,
              adults = hd.adults, S = hd.S, outlay = hd.outlay, share = rents / sum(hd.outlay),
              share_r = hd.spend ./ hd.outlay, spend_pc, gap_mean = L == 2 ? log(spend_pc[2] / spend_pc[1]) : NaN,
              income = agg.income, wagebill = agg.wagebill, budget_resid = t .* agg.income .- agg.wagebill,
              D = p.hdiv, D_implied = rents / base, fund_resid = (rents - p.hdiv * base) / rents,
              hsupply = p.hsupply, rentfund = p.rentfund)
end

"Attach housing results and iteration count when housing is enabled."
with_housing(sol, iters::Int) = housing_on(sol.p) ? merge(sol, (; housing = merge(housing_block(sol), (; iters)))) : sol

"""
    housing_stock_params(sol; ξH = zeros(L)) -> Params

Anchor supply at the solution's rents and housing demand. Changing `ξH` preserves
the benchmark equilibrium while changing how supply responds in counterfactuals.
"""
function housing_stock_params(sol; ξH = zeros(length(sol.p.B)))
    housing_on(sol.p) || throw(ArgumentError("housing_stock_params needs a solution with the housing sector on (aH > 0 or hmin > 0)"))
    hb = hasproperty(sol, :housing) ? sol.housing : housing_block(sol)
    return with_params(sol.p; hsupply = :stock, hstock = copy(hb.H), rent0 = copy(sol.p.rent), ξH = collect(Float64, ξH))
end

# -----------------------------------------------------------------------------
# 8. General equilibrium
# -----------------------------------------------------------------------------
fmtvec(v) = "(" * join((@sprintf("%.4f", x) for x in v), ", ") * ")"
reldiff(new, old; floor = 1e-3) = maximum(abs.(new .- old) ./ max.(abs.(old), floor))

# Constant class size adds log quality and teacher moments to the outer loop.
"Initialise teacher moments with unit mass and zero dispersion."
ccs_degenerate(p::Params) = vcat(1.0, zeros(2 * p.ccs_nq))

"""
    ccs_start(p, HT, M, init) -> (; lQT, c, μ)

Start with efficient class sizes and zero dispersion. For a compatible `init`, reuse
its log quality when available and recompute moments on its own grids at the
requested order. This also accepts a solution with efficient class sizes.
"""
function ccs_start(p::Params, HT, M, init)
    L = length(HT)
    if init !== nothing && length(init.HT) == L
        lQT = hasproperty(init, :ccs) && init.ccs !== nothing ? collect(Float64, init.ccs.lQT) :
              p.σ .* log.(2 .* max.(init.HT, M_FLOOR) ./ max.(init.M, M_FLOOR))
        tm = ccs_teacher_moments(init.Φ, sol_probs(init)..., init.hh, p, init.gr)
        ok = [tm.n[l] > M_FLOOR && isfinite(tm.μ[l]) && all(isfinite, tm.c[l]) for l in 1:L]
        return (; lQT, c = [ok[l] ? tm.c[l] : ccs_degenerate(p) for l in 1:L], μ = [ok[l] ? tm.μ[l] : NaN for l in 1:L])
    end
    return (; lQT = p.σ .* log.(2 .* max.(HT, M_FLOOR) ./ max.(M, M_FLOOR)),
              c = [ccs_degenerate(p) for _ in 1:L], μ = fill(NaN, L))
end

"""
    ccs_implied(tm, Φ, live, lQT, c, μ, p) -> (; lQT, c, μ, ok)

Compute log Q̄ = β μ − σ log(pupils/teachers) and updated moments before damping.
Keep the previous state where the location is empty or teacher moments are
unavailable.
"""
function ccs_implied(tm, Φ, live, lQT, c, μ, p::Params)
    S  = vec(sum(Φ; dims = 1))
    L  = length(S)
    ok = [live[l] && tm.n[l] > M_FLOOR && isfinite(tm.μ[l]) && all(isfinite, tm.c[l]) for l in 1:L]
    return (; lQT = [ok[l] ? p.β * tm.μ[l] - p.σ * log(S[l] / tm.n[l]) : lQT[l] for l in 1:L],
              c = [ok[l] ? copy(tm.c[l]) : copy(c[l]) for l in 1:L],
              μ = [ok[l] ? tm.μ[l] : μ[l] for l in 1:L], ok)
end

"""
    ccs_rule_change(rules, c, p) -> Float64

Return the largest absolute change in draw nodes or weights across locations. A
change in node count returns 1.0 so the solver waits for the rule to stabilise.
"""
function ccs_rule_change(rules, c, p::Params)
    Δ = 0.0
    for l in eachindex(c)
        r = ccs_rule(c[l], p)
        if length(r.x) == length(rules.x[l])
            Δ = max(Δ, maximum(abs, r.x .- rules.x[l]), maximum(abs, r.w .- rules.w[l]))
        else
            Δ = max(Δ, 1.0)
        end
    end
    return Δ
end

"max_l,k |x_k| over the rules of the moments `c` by location (`ccs_rule`)."
ccs_max_x(c, p::Params) = maximum(maximum(abs, ccs_rule(v, p).x) for v in c)

"Pad by 1.25 times the largest absolute draw, rounded up to a multiple of 0.05."
ccs_auto_pad(c, p::Params) = max(0.0, 0.05 * ceil(1.25 * ccs_max_x(c, p) / 0.05 - 1e-9))

"Mixing centred distributions preserves positive semidefiniteness of the moment matrix."
ccs_damp(c, cn, damping) = [(1 - damping) .* c[l] .+ damping .* cn[l] for l in eachindex(c)]

"SD(ln r) of the rules of a CCS grid, by location (`rule_sd`)."
ccs_sds(gr) = [rule_sd(gr.ccs.x[l], gr.ccs.w[l]) for l in 1:gr.L]

"Linear interpolation at `xn` of the values `v` on the increasing nodes `xo`, flat beyond both ends."
function interp_flat(xo, v, xn)
    n = length(xo)
    out = zeros(length(xn))
    for (i, x) in enumerate(xn)
        if x <= xo[1]
            out[i] = v[1]
        elseif x >= xo[n]
            out[i] = v[n]
        else
            j = searchsortedlast(xo, x)
            θ = (x - xo[j]) / (xo[j + 1] - xo[j])
            out[i] = (1 - θ) * v[j] + θ * v[j + 1]
        end
    end
    return out
end

"""
    ccs_regrid_warm(hh0, gr_old, gr_new) -> hh0′

When grid sizes change, interpolate log e and s linearly in log shocks with flat
tails. Keep Λ unchanged. If the cell layout changes, `solve_household` handles the
cold start.
"""
function ccs_regrid_warm(hh0, gr_old, gr_new)
    (hh0 === nothing || gr_old === nothing) && return hh0
    (; Nz, L, nϵT, nXO) = gr_new
    (size(hh0.eT) == (2, L, Nz, nϵT) && size(hh0.eO) == (2, L, Nz, nXO)) && return hh0
    (size(hh0.eT, 4) == length(gr_old.lϵT) && size(hh0.eO, 4) == size(gr_old.lXO, 1)) || return hh0
    (size(hh0.eT)[1:3] == (2, L, Nz) && size(hh0.eO)[1:3] == (2, L, Nz)) || return hh0
    eT = zeros(2, L, Nz, nϵT); sT = zeros(2, L, Nz, nϵT)
    eO = zeros(2, L, Nz, nXO); sO = zeros(2, L, Nz, nXO)
    for g in 1:2, l in 1:L, zi in 1:Nz
        e = hh0.eT[g, l, zi, :]
        all(>(0.0), e) && (eT[g, l, zi, :] .= exp.(interp_flat(gr_old.lϵT, log.(e), gr_new.lϵT)))
        sT[g, l, zi, :] .= interp_flat(gr_old.lϵT, hh0.sT[g, l, zi, :], gr_new.lϵT)
        e = hh0.eO[g, l, zi, :]
        all(>(0.0), e) && (eO[g, l, zi, :] .= exp.(interp_flat(gr_old.lXO[:, g], log.(e), gr_new.lXO[:, g])))
        sO[g, l, zi, :] .= interp_flat(gr_old.lXO[:, g], hh0.sO[g, l, zi, :], gr_new.lXO[:, g])
    end
    return (; eT, sT, eO, sO, Λ = hh0.Λ)
end

"""
    ccs_solution(hh, p, gr, HT, M, t, la, converged, s_relaxed, lQT, c, μ, pad) -> sol

Attach `sol.ccs`. The grid uses `lQT` and `c`. Compare these with `lQT_now` and
`c_now` implied by the final teachers to check the fixed point. `nT`, `μ` and `N`
give teacher mass, mean log effectiveness and class size by workplace. `x`, `w` and
`sd` describe the draw rule.

`HT` uses the final teachers. `lQeff` reports the log quality they would deliver
with efficient class sizes.
"""
function ccs_solution(hh, p::Params, gr, HT, M, t, la, converged, s_relaxed, lQT, c, μ, pad)
    if p.split
        sol = (; hh, split_probs(hh, p, gr)..., HT, M, t, la, gr, p, converged,
                 s_resid = hh.s_resid, s_passes = hh.s_passes, s_relaxed)
        πT, πO = sol.Pi_TW, sol.Pi_OW
    else
        Pi_T, Pi_O = location_probs(hh, p, gr)
        Pi_Tk, Pi_Ok = parent_probs(hh, p, gr, Pi_T, Pi_O)
        Φ, πbar_kid = stationary_phi(Pi_Tk, Pi_Ok, hh, p, gr)
        πbar = fertile(p) ? migration_probs(Pi_T, Pi_O, hh, p, gr) : πbar_kid
        sol = (; hh, Pi_T, Pi_O, Φ, πbar, HT, M, t, la, gr, p, converged,
                 s_resid = hh.s_resid, s_passes = hh.s_passes, s_relaxed, Pi_Tk, Pi_Ok, πbar_kid)
        πT, πO = Pi_T, Pi_O
    end
    tm = ccs_teacher_moments(sol.Φ, πT, πO, hh, p, gr; c0 = μ)
    S  = vec(sum(sol.Φ; dims = 1))
    N  = [tm.n[l] > M_FLOOR ? S[l] / tm.n[l] : NaN for l in 1:gr.L]
    HTnow = aggregates(sol.Φ, πT, πO, hh, p, gr)[1]
    return merge(sol, (; HT = HTnow, ccs = (; lQT = copy(lQT), c = [copy(v) for v in c], nT = tm.n, μ = tm.μ, N,
                                  x = gr.ccs.x, w = gr.ccs.w, pad, nq = p.ccs_nq, draws = p.ccs_draws, rho = p.ccs_rho,
                                  sd = ccs_sds(gr),
                                  lQT_now = p.β .* tm.μ .- p.σ .* log.(N), c_now = tm.c,
                                  lQeff = p.σ .* log.(max.(HTnow, M_FLOOR) ./ max.(S, M_FLOOR)))))
end

"""
    solve_ge(p = Params(); Nz, nϵT, nXO, damping, tol, maxit, hh_tol, hh_maxit,
             verbose, init, q_lo, q_hi, la_start, ccs_pad)

Solve for stationary equilibrium. Each iteration solves households at the current
grids, computes migration and the stationary population, then moves the aggregates
toward their implied values. The baseline checks relative changes in teacher input
`HT` and population `M` and absolute changes in taxes `t` against `tol`. Household
values use `hh_tol`.

Optional equilibrium conditions

- Peer effects add log peer input `la`. In two locations, `la_start` sets the
   initial pair (−la_start, la_start) when `init` lacks `la`. Strong feedback can
   make the equilibrium depend on this starting point.
- Constant class size replaces HT in the convergence test with log quality and
   changes in the teacher draw rules. `ccs_pad = :auto` expands the log shock grids
   as needed. A fixed pad must cover every draw.
- Housing adds log rent and excess demand residuals under `:stock`, plus the
   dividend residual with `rentfund`. See `housing_block`.
- A finite `fte_rule` adds the staffing gap residual. Update `BT[2]` only after the
   other aggregates settle, so their movement does not distort the estimated slope.

Pass a previous solution as `init` to reuse aggregates and policies. Rents and
dividends always start from `p`, so pass `init.p` to carry those forward too.

The final household solve uses the last aggregates even if `maxit` was reached.
Check `sol.converged` before interpreting results, then run `verify_solution(sol)`.
Read equilibrium parameters from `sol.p` and location probabilities with
`sol_probs`. See `solve_household` for the time-choice diagnostics. `s_relaxed`
covers the entire run.
"""
function solve_ge(p::Params = Params();
                  Nz = 5, nϵT = 64, nXO = 64, damping = 0.3, tol = 1e-5,
                  maxit = 1000, hh_tol = 1e-6, hh_maxit = 1000, verbose = true,
                  init = nothing, q_lo = 1e-5, q_hi = 1 - 1e-6, la_start = 0.0, ccs_pad = :auto)
    check_params(p)
    I, L = length(p.A), length(p.B)
    (ccs_pad === :auto || (ccs_pad isa Real && ccs_pad ≥ 0)) ||
        throw(ArgumentError("ccs_pad must be :auto or a nonnegative number (log units of r), got $ccs_pad"))
    (iszero(p.ψa) || iszero(la_start)) || @assert L == 2 "la_start starts the peer input at la_start·(−1, +1): it needs two locations (city, suburb)"
    grid_kw = (; Nz, nϵT, nXO, q_lo, q_hi)

    if verbose
        @printf("  [ε=0, continuous]  I=%d, L=%d, Nz=%d  shock grids: nϵT=%d, nXO=%d\n",
                I, L, Nz, nϵT, nXO)
        print("  Ξ=0 reference s: ")
        for i in 1:I
            @printf("%s s=%.4f   ", i == p.T ? "T" : "occ$i", s_of(i, p))
        end
        @printf("| ψ=%.3f href=%.4f  max mcost=%.4f\n", p.ψ, p.href, maximum(p.mcost))
        p.split && @printf("  split: σw=%.4f (σw/σν=%.3f), τk=%.4f, jobs=%s, BT=%s\n", p.σw, p.σw / p.σν, p.τk,
                           fmtvec(p.jobs), fmtvec(p.BT))
        p.college && @printf("  college: σd=%.3f sBA=%.3f ρc=%.3f ρT0=%.3f ϑs=%.3f Fc=%.4f cC=%.3f cCz=%.3f ωz=%.2f sT0=%.3f cT0=%.3f\n",
                             p.σd, p.sBA, p.ρc, p.ρT0, p.ϑs, p.Fc, p.cC, p.cCz, p.ωz, p.sT0, p.cT0)
        isnan(p.schedT) || @printf("  salary schedule: schedT=%.4f (pay κ h^γ (s/sBA)^%.4f, sBA=%.4f; teachers' s at Ξ = 0: %.4f)\n",
                                   p.schedT, teach_schedule(p)[2], p.sBA, time_share(p.γ, p, 0.0, teach_schedule(p)[2]))
        iszero(p.ψa) || @printf("  peers: ψa=%.3f, specification %s, the %s (Q_l = (2H̃_T/M_l)^σ P_l^ψa)%s\n", p.ψa,
                                peer_spec(p), peer_spec_name(p), iszero(la_start) ? "" : @sprintf("; cold start log P = %.4f·(−1, +1)", la_start))
        iszero(p.κc) || @printf("  commuting friction: κc=%.4f utils per commuting pair (r ≠ w)\n", p.κc)
        all(iszero, p.Bd) || @printf("  BA amenity: Bd=%s utils (residence r, BA holders)\n", fmtvec(p.Bd))
        all(iszero, p.By) || @printf("  income-graded taste: By=%s utils per log point of predicted income (lyref=%.4f)\n",
                                     fmtvec(p.By), p.lyref)
        isnan(p.fte_rule) || @printf("  teacher-demand closure: positions per pupil gap %.4f; BT[2] solved in GE\n", p.fte_rule)
        isnan(p.lyT_fixed) || @printf("  diagnostic: teachers' income taste graded at ln ŷ = lyT_fixed = %.4f (non-teachers: their own)%s\n",
                                      p.lyT_fixed, all(iszero, p.By) ? "  [By = 0: inert]" : "")
        fertile(p) && @printf("  fertility shock: P(child) = pkid = %.4f; only parents value Λ, children follow the parents (§3d)\n", p.pkid)
        fertile(p) && !iszero(p.pkid_z) && @printf("    ability-graded: logit slope pkid_z = %.4f per ergodic SD of log z; 1/pkid children per parent\n", p.pkid_z)
        p.ccs && @printf("  constant class size (§3e): N_l = S_l/n_T,l, random assignment; n_q = %d Gauss nodes, K_d = %d teacher draws, ρ = %.3f; pad %s\n",
                         p.ccs_nq, p.ccs_draws, p.ccs_rho, ccs_pad === :auto ? ":auto" : @sprintf("%.3f", ccs_pad))
        housing_on(p) && @printf("  housing (§7b): aH = %.4f, hmin = %.4f C̄; %s; rents %s\n", p.aH, p.hmin,
                                 p.hsupply === :stock ? "stocks " * fmtvec(p.hstock) * " at rents " * fmtvec(p.rent0) * ", elasticities " * fmtvec(p.ξH) * ": rents solved in GE from " * fmtvec(p.rent) :
                                                        "rents given, " * fmtvec(p.rent) * " (stocks residual)",
                                 p.rentfund ? @sprintf("paid to adults per unit of taxable income (D solved in GE from %.4f)", p.hdiv) :
                                              iszero(p.hdiv) ? "paid to absentee owners" : @sprintf("paid to absentee owners; dividend held at D = %.4f", p.hdiv))
        housing_on(p) && p.hsupply === :rents && (any(!isnan, p.hstock) || any(!=(1.0), p.rent0) || any(!iszero, p.ξH)) &&
            println("  ⚠ housing: hstock, rent0 and ξH are set but ignored under hsupply = :rents (rents given, stocks the residual)")
        flush(stdout)
    end

    # Start from defaults or a solution with the same number of locations.
    HT = fill(1.0, L); M = fill(p.Mtot / L, L); t = fill(0.10, L)
    la = zeros(L)                                 # log peer input
    peer = !iszero(p.ψa)
    la_warm = false
    closure = p.split && !isnan(p.fte_rule)       # solve for the workplace amenity b = BT[2]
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
    ccs = p.ccs
    if ccs
        cs = ccs_start(p, HT, M, init)
        lQT, cmom, cμ = cs.lQT, cs.c, cs.μ
        pad = ccs_pad === :auto ? 0.0 : Float64(ccs_pad)
        gr_prev = init !== nothing && length(init.HT) == L ? init.gr : nothing   # grid used for the previous policies
        pad_warned = false
    end
    rentge = housing_on(p) && p.hsupply === :stock     # solve for rents
    fund   = housing_on(p) && p.rentfund               # solve for the dividend
    lR     = rentge ? log.(p.rent) : Float64[]
    D      = p.hdiv
    dR_prev, resR = zeros(L), zeros(L)
    gR = rentge ? damping / (1 + p.μ * p.aH / p.σν) : NaN       # initial gain from the logit response

    converged = false
    s_relaxed = 0
    iters = 0
    for it in 1:maxit
        iters = it
        # Solve households at the current aggregates. Expand the grids if needed.
        if ccs
            ccs_pad === :auto && (pad = max(pad, ccs_auto_pad(cmom, p)))
            if verbose && !pad_warned && ccs_pad !== :auto
                xmax = ccs_max_x(cmom, p)
                if xmax > pad
                    @printf("  ⚠ CCS: max |x| = %.4f exceeds the fixed pad %.4f (ccs_pad): the draws' laws leave the grid\n", xmax, pad)
                    pad_warned = true
                end
            end
        end
        gr = ccs ? build_grids(p; H̃T = HT, M, t, la, grid_kw..., ccs = (; lQT, c = cmom), pad) :
                   build_grids(p; H̃T = HT, M, t, la, grid_kw...)
        ccs && (hh0 = ccs_regrid_warm(hh0, gr_prev, gr); gr_prev = gr)
        t_hh = @elapsed (hh0 = solve_household(p, gr; tol = hh_tol, maxit = hh_maxit,
                                                verbose = verbose && it == 1, hh0))
        s_relaxed = max(s_relaxed, hh0.s_relaxed)
        t_pi  = @elapsed ((πT, πO) = location_probs(hh0, p, gr))
        # Parents determine the next cohort. All adults enter the tax base.
        t_phi = @elapsed ((Φ, _) = stationary_phi(parent_probs(hh0, p, gr, πT, πO)..., hh0, p, gr))
        t_agg = @elapsed (agg = aggregate_sums(Φ, πT, πO, hh0, p, gr))
        HTn, Mn, tn = agg.HT, agg.M, agg.t

        # Hold tax rates and peer inputs fixed in empty locations.
        live = Mn .≥ M_FLOOR
        tn[.!live] .= t[.!live]
        t_err = any(live) ? maximum(abs, tn[live] .- t[live]) : 0.0
        # Check the implied aggregates before damping. Under CCS, log quality
        # and the draw rules replace HT in the convergence test.
        err = ccs ? max(reldiff(Mn, M), t_err) : max(reldiff(HTn, HT), reldiff(Mn, M), t_err)
        if peer
            lan = peer_log_input(Φ, πT, πO, hh0, p, gr)
            lan[.!live] .= la[.!live]
            err = max(err, maximum(abs, lan .- la))
            @. la = (1 - damping) * la + damping * lan
        end
        if ccs
            tm   = ccs_teacher_moments(Φ, πT, πO, hh0, p, gr; c0 = cμ)
            imp  = ccs_implied(tm, Φ, live, lQT, cmom, cμ, p)
            err  = max(err, maximum(abs, imp.lQT .- lQT), ccs_rule_change(gr.ccs, imp.c, p))
            @. lQT = (1 - damping) * lQT + damping * imp.lQT
            cmom = ccs_damp(cmom, imp.c, damping)
            cμ   = imp.μ
        end

        # Include housing and the fund in the error before adjusting staffing.
        if rentge || fund
            hd = housing_demand(Φ, πT, πO, hh0, p, gr)
            if rentge
                Rc    = [clearing_rent(hd.X[r], hd.adults[r], r, p) for r in 1:L]
                nanR  = [live[r] && isnan(Rc[r]) for r in 1:L]
                resR .= [!live[r] || nanR[r] ? 0.0 : log(Rc[r]) - lR[r] for r in 1:L]
                Hs    = housing_supply(p)
                resQ  = [live[r] && !nanR[r] ? abs(log(hd.H[r] / Hs[r])) : 0.0 for r in 1:L]
                err   = max(err, maximum(abs, resR), maximum(resQ), any(nanR) ? Inf : 0.0)
                # Relative rents move residents and can cause cycles. Damp the
                # common change normally and adapt the step for rent differences
                # using the previous response.
                if any(nanR)
                    dR_prev .= 0.0
                    verbose && @printf("  ⚠ housing: no positive outlay in location%s %s, so no rent clears: rents held, not converged\n",
                                       count(nanR) > 1 ? "s" : "", join(findall(nanR), ", "))
                elseif all(isfinite, resR)
                    cR  = sum(resR[live]; init = 0.0) / max(count(live), 1)
                    dR  = [live[r] ? resR[r] - cR : 0.0 for r in 1:L]
                    den = dot(dR_prev, dR_prev)
                    if den > 1e-24
                        fac = 1 - dot(dR, dR_prev) / den            # = gR (1 + |s|) for a linear response
                        gR  = clamp(gR * clamp(fac > 0 ? damping / fac : RENT_GAIN_UP, RENT_GAIN_DOWN, RENT_GAIN_UP),
                                    RENT_GAIN_MIN, damping)
                    end
                    step = @. damping * cR + gR * dR
                    # Skip the secant estimate after a clipped step.
                    maximum(abs, step) > RENT_STEP_MAX ? (dR_prev .= 0.0) : (dR_prev .= dR)
                    @. lR += clamp(step, -RENT_STEP_MAX, RENT_STEP_MAX)
                else                                                # fixed stock falls short of minimum demand
                    dR_prev .= 0.0
                    @. lR += clamp(damping * resR, -RENT_STEP_MAX, RENT_STEP_MAX)
                end
            end
            if fund
                Dn  = sum(hd.spend) / sum(agg.income)
                err = max(err, abs(Dn - D))
                D  += damping * (Dn - D) / (1 - p.aH)
            end
            p = with_params(p; rent = rentge ? exp.(lR) : p.rent, hdiv = D)
        end

        # Wait for other markets to settle before estimating the staffing response.
        fte = NaN
        if closure
            fte = fte_gap(Φ, πT, πO, hh0, p, gr)
            res = p.fte_rule - fte
            if err < FTE_SETTLE
                if max(err, e_prev) < FTE_SECANT_ERR && abs(b - b_prev) > FTE_SECANT_DB
                    sec = (fte - f_prev) / (b - b_prev)
                    isfinite(sec) && sec > 0 && (slope = clamp(sec, FTE_SLOPE_MIN, FTE_SLOPE_MAX))
                end
                isfinite(r_prev) && res * r_prev < 0 && abs(res) > abs(r_prev) &&
                    (slope = min(2 * slope, FTE_SLOPE_MAX))   # a growing overshoot: halve the step
                b_prev, f_prev, e_prev, r_prev = b, fte, err, res
                b  += clamp(damping * res / slope, -FTE_STEP_MAX, FTE_STEP_MAX)
                p   = with_params(p; BT = [p.BT[1], b])
            end
            err = max(err, abs(res))
        end

        # Damp the baseline aggregates and test the largest residual.
        @. HT = (1 - damping) * HT + damping * HTn
        @. M  = (1 - damping) * M  + damping * Mn
        @. t  = (1 - damping) * t  + damping * tn

        if verbose
            @printf("GE %3d  err=%.3e  H̃_T=%s  M=%s  t=%s%s%s  [hh=%.1fs pi=%.1fs phi=%.1fs agg=%.1fs]\n",
                    it, err, fmtvec(HT), fmtvec(M), fmtvec(t), peer ? "  log P=" * fmtvec(la) : "",
                    closure ? @sprintf("  FTE gap=%.5f b=%.5f (slope %.2f)", fte, b, slope) : "",
                    t_hh, t_pi, t_phi, t_agg)
            (rentge || fund) && @printf("        housing: R=%s%s%s\n", fmtvec(p.rent),
                                        rentge ? @sprintf("  max |Δ log R|=%.2e  max |log H^d/H^s|=%.2e (gain %.3f)", maximum(abs, resR), maximum(resQ), gR) : "",
                                        fund ? @sprintf("  D=%.6f", D) : "")
            ccs && @printf("        CCS: ln Q̄=%s  SD(ln r)=%s  nodes=%s  pad=%.2f (nϵT=%d, nXO=%d)\n", fmtvec(lQT),
                           fmtvec(ccs_sds(gr)), "(" * join(length.(gr.ccs.x), ", ") * ")", pad, gr.nϵT, gr.nXO)
            flush(stdout)
        end
        if err < tol
            converged = true
            verbose && println("GE aggregates converged.")
            break
        end
    end
    verbose && !converged && println("  ⚠ GE did not converge in $maxit iterations.")

    # Rebuild policies and choices at the last updated aggregates.
    ccs && ccs_pad === :auto && (pad = max(pad, ccs_auto_pad(cmom, p)))
    gr = ccs ? build_grids(p; H̃T = HT, M, t, la, grid_kw..., ccs = (; lQT, c = cmom), pad) :
               build_grids(p; H̃T = HT, M, t, la, grid_kw...)
    ccs && (hh0 = ccs_regrid_warm(hh0, gr_prev, gr))
    hh = solve_household(p, gr; tol = hh_tol, maxit = hh_maxit, hh0)
    ccs && return with_housing(ccs_solution(hh, p, gr, HT, M, t, la, converged, max(s_relaxed, hh.s_relaxed), lQT, cmom, cμ, pad), iters)
    p.split && return with_housing((; hh, split_probs(hh, p, gr)..., HT, M, t, la, gr, p, converged,
                                      s_resid = hh.s_resid, s_passes = hh.s_passes, s_relaxed = max(s_relaxed, hh.s_relaxed)), iters)
    Pi_T, Pi_O = location_probs(hh, p, gr)
    Pi_Tk, Pi_Ok = parent_probs(hh, p, gr, Pi_T, Pi_O)
    Φ, πbar_kid = stationary_phi(Pi_Tk, Pi_Ok, hh, p, gr)
    πbar = fertile(p) ? migration_probs(Pi_T, Pi_O, hh, p, gr) : πbar_kid
    return with_housing((; hh, Pi_T, Pi_O, Φ, πbar, HT, M, t, la, gr, p, converged,
                           s_resid = hh.s_resid, s_passes = hh.s_passes, s_relaxed = max(s_relaxed, hh.s_relaxed),
                           Pi_Tk, Pi_Ok, πbar_kid), iters)
end

# -----------------------------------------------------------------------------
# 9. Diagnostics and summary statistics
# -----------------------------------------------------------------------------
"""
    verify_solution(sol; δ = C_FLOOR, tclamp = TAX_CAP, s_atol = 1e-8, h_atol = 1e-4)

Check consumption at every destination, interior tax rates and the final schooling
residual. Using relaxed steps is informational. With random teacher assignment,
check grid coverage. With housing, check market clearing and any dividend payout,
including a fixed positive dividend.

Return true if these checks pass. Check `sol.converged` separately for convergence
of the equilibrium loop.
"""
function verify_solution(sol; δ = C_FLOOR, tclamp = TAX_CAP, s_atol = 1e-8, h_atol = 1e-4)
    (; hh, t, gr, p, s_resid, s_passes, s_relaxed) = sol
    minC = Inf
    n_binding = 0
    for g in 1:2, l in 1:gr.L, zi in 1:gr.Nz, d in branch_ids(p)
        hb = branch_of(hh, p, d)
        for k in 1:gr.nϵT
            nd = teach_node(gr.ϵTgrid[k], zi, l, g, hb.Λ, p, gr; d)
            C  = consumption(nd, hb.sT[g, l, zi, k], hb.eT[g, l, zi, k], p)
            minC = min(minC, minimum(C)); n_binding += count(≤(δ), C)
        end
        for k in 1:gr.nXO
            nd = nonteach_node(gr.XOgrid[k, g], zi, l, g, hb.Λ, p, gr; d)
            C  = consumption(nd, hb.sO[g, l, zi, k], hb.eO[g, l, zi, k], p)
            minC = min(minC, minimum(C)); n_binding += count(≤(δ), C)
        end
    end
    ok = true
    if s_resid > s_atol
        @printf("  ⚠ s fixed point residual %.2e (> %.1e) after %d passes\n", s_resid, s_atol, s_passes)
        ok = false
    end
    @printf("  (e, s) update: relaxed step needed at up to %d of %d nodes in a sweep\n", s_relaxed,
            length(branch_ids(p)) * 2 * gr.L * gr.Nz * (gr.nϵT + gr.nXO))
    if n_binding > 0
        @printf("  ⚠ smooth_log barrier BINDING at %d (node, l') cells (min C = %.3e ≤ δ = %.1e)\n",
                n_binding, minC, δ)
        ok = false
    end
    for lp in 1:gr.L
        if t[lp] >= tclamp - 1e-9 || t[lp] <= 0.0
            @printf("  ⚠ tax rate t[%d] = %.4f is on the clamp [0, %.1f]: budget not balanced\n",
                    lp, t[lp], tclamp)
            ok = false
        end
    end
    if ccs_on(gr)
        xmax = maximum(maximum(abs, x) for x in gr.ccs.x)
        if xmax > gr.ccs.pad + 1e-12
            @printf("  ⚠ CCS: max |x| = %.4f of the draw rules exceeds the grid pad %.4f: the shifted laws leave the grid\n",
                    xmax, gr.ccs.pad)
            ok = false
        else
            @printf("  CCS: draw rules within the grid pad, max |x| = %.4f ≤ pad = %.4f (nϵT = %d, nXO = %d)\n",
                    xmax, gr.ccs.pad, gr.nϵT, gr.nXO)
        end
    end
    if housing_on(p)
        hb = hasproperty(sol, :housing) ? sol.housing : housing_block(sol)
        paid = p.rentfund || !iszero(p.hdiv)      # include fixed dividends in the budget check
        bad  = maximum(abs, hb.resid) > h_atol || (paid && abs(hb.fund_resid) > h_atol)
        @printf("  %s housing: clearing residual max |log(H/stock)| = %.2e%s\n", bad ? "⚠" : " ", maximum(abs, hb.resid),
                paid ? @sprintf(", fund residual (rents − dividends)/rents = %.2e%s", hb.fund_resid,
                                p.rentfund ? "" : " (D held fixed)") : "")
        bad && (ok = false)
    end
    ok && @printf("  ✓ feasibility audit passed: min C = %.4e > δ = %.1e; taxes interior t = %s; s residual %.1e (≤ %d passes)\n",
                  minC, δ, fmtvec(t), s_resid, s_passes)
    return ok
end

"""
    sol_probs(sol) -> (πT, πO)

Return adult location probabilities for `cell_branches`. With `split`, use joint
residence and workplace arrays. With `college`, each occupation has a pair of
arrays.
"""
sol_probs(sol) = sol.p.split ? (sol.Pi_TW, sol.Pi_OW) : (sol.Pi_T, sol.Pi_O)

"""
    cell_mean(sol, qT, qO; law = false)

Compute a population mean weighted by Φ, education probabilities and occupation
choice. `qT(br, g, l, zi)` and `qO(br, g, l, zi)` return vectors on the teaching and
outside grids for education branch `br`.

Set `law = true` for quantities that depend on the teacher draw. Each callback then
takes two more arguments, the draw's shock distribution and x = log r. Without
random assignment these are `gr` and 0.0.
"""
function cell_mean(sol, qT, qO; law::Bool = false)
    (; hh, Φ, gr, p) = sol
    PT, PO = sol_probs(sol)
    onesT, onesO = ones(gr.nϵT), ones(gr.nXO)
    num = den = 0.0
    for l in 1:gr.L, zi in 1:gr.Nz, g in 1:2, br in cell_branches(hh, PT, PO, p, g, l, zi)
        mass = Φ[zi, l] / 2 * br.w
        iszero(mass) && continue
        cm = choice_maps(br.h, g, l, zi, gr)
        if law
            v = over_draws(cm, gr) do cmk, lw, x
                sum(integrate_choice(qT(br, g, l, zi, lw, x), qO(br, g, l, zi, lw, x), cmk, lw))
            end
            num += mass * v
        else
            num += mass * sum(integrate_choice(qT(br, g, l, zi), qO(br, g, l, zi), cm, gr))
        end
        den += mass * sum(integrate_choice(onesT, onesO, cm, gr))
    end
    return num / den
end

"""
    mean_predicted_log_income(sol)

Population mean of predicted log income. Calibration fixes `lyref` at this mean in
the reference solution for the residence taste `By`.
"""
function mean_predicted_log_income(sol)
    (; gr, p) = sol
    qT(br, g, l, zi) = [predicted_log_income(teach_node(gr.ϵTgrid[k], zi, l, g, br.h.Λ, p, gr; d = br.d), p, gr)
                        for k in 1:gr.nϵT]
    qO(br, g, l, zi) = [predicted_log_income(nonteach_node(gr.XOgrid[k, g], zi, l, g, br.h.Λ, p, gr; d = br.d), p, gr)
                        for k in 1:gr.nXO]
    return cell_mean(sol, qT, qO)
end

"""
    mean_child_h(sol)

Mean child human capital. The benchmark fixes `href` at this value. Strip the BA
premium from outside capacity and average inverse productivity under each draw's
distribution.
"""
function mean_child_h(sol)
    (; hh, gr, p) = sol
    hO(br, g, l, zi, lw = gr, x = 0.0) = [br.h.capO[g, l, zi, k] / credential(p, br.d) * EΘpow(lw, g, lw.XOgrid[k, g], 0.0)
                                         for k in 1:lw.nXO]
    ccs_on(gr) && return cell_mean(sol, (br, g, l, zi, _...) -> br.h.hT[g, l, zi, :], hO; law = true)
    return cell_mean(sol, (br, g, l, zi) -> br.h.hT[g, l, zi, :], hO)
end

"""
    mean_consumption(sol)

Mean spending above subsistence and housing floors, averaged over destinations. The
benchmark value `CBAR_BENCH` anchors the moving cost conversion.
"""
function mean_consumption(sol)
    sol.p.split && return mean_consumption_split(sol)
    (; gr, p) = sol
    CT(br, g, l, zi) = map(1:gr.nϵT) do k
        nd = teach_node(gr.ϵTgrid[k], zi, l, g, br.h.Λ, p, gr; d = br.d)
        dot(br.πT[g, l, zi, k, :], consumption(nd, br.h.sT[g, l, zi, k], br.h.eT[g, l, zi, k], p))
    end
    CO(br, g, l, zi) = map(1:gr.nXO) do k
        nd = nonteach_node(gr.XOgrid[k, g], zi, l, g, br.h.Λ, p, gr; d = br.d)
        dot(br.πO[g, l, zi, k, :], consumption(nd, br.h.sO[g, l, zi, k], br.h.eO[g, l, zi, k], p))
    end
    return cell_mean(sol, CT, CO)
end

function mean_consumption_split(sol)
    (; gr, p) = sol
    CT(br, g, l, zi) = map(1:gr.nϵT) do k
        nd = teach_node(gr.ϵTgrid[k], zi, l, g, br.h.Λ, p, gr; d = br.d)
        dot(pair_probs(br.πT, g, l, zi, k), consumption(nd, br.h.sT[g, l, zi, k], br.h.eT[g, l, zi, k], p))
    end
    CO(br, g, l, zi) = map(1:gr.nXO) do k
        nd = nonteach_node(gr.XOgrid[k, g], zi, l, g, br.h.Λ, p, gr; d = br.d)
        dot(pair_probs(br.πO, g, l, zi, k), consumption(nd, br.h.sO[g, l, zi, k], br.h.eO[g, l, zi, k], p))
    end
    return cell_mean(sol, CT, CO)
end

"""
Return mean schooling time by occupation and the range across nodes. Means by BA
status are NaN when college choice is disabled.
"""
function s_summary(sol)
    (; hh, Φ, gr, p) = sol
    numT = numO = denT = denO = 0.0
    num = zeros(2, 2); den = zeros(2, 2)           # [teacher / non-teacher, d = 1 / d = 0]
    for l in 1:gr.L, zi in 1:gr.Nz, g in 1:2, br in cell_branches(hh, p, g, l, zi)
        mass = Φ[zi, l] / 2 * br.w
        iszero(mass) && continue
        cm = choice_maps(br.h, g, l, zi, gr)
        sT, sO = integrate_choice(br.h.sT[g, l, zi, :], br.h.sO[g, l, zi, :], cm, gr)
        mT, mO = integrate_choice(ones(gr.nϵT), ones(gr.nXO), cm, gr)
        numT += mass * sT; denT += mass * mT
        numO += mass * sO; denO += mass * mO
        j = br.d == 1 ? 1 : 2
        num[1, j] += mass * sT; den[1, j] += mass * mT
        num[2, j] += mass * sO; den[2, j] += mass * mO
    end
    ext(name) = extrema(vcat((vec(getproperty(branch_of(hh, p, d), name)) for d in branch_ids(p))...))
    return (; meanT = numT / denT, meanO = numO / denO, rangeT = ext(:sT), rangeO = ext(:sO),
              meanT_ba = p.college ? num[1, 1] / den[1, 1] : NaN,
              meanT_nonba = p.college ? num[1, 2] / den[1, 2] : NaN,
              meanO_ba = p.college ? num[2, 1] / den[2, 1] : NaN,
              meanO_nonba = p.college ? num[2, 2] / den[2, 2] : NaN)
end

"BA share overall and by ability, weighted by Φ. Requires college choice."
function ba_share_young(sol)
    (; hh, Φ, gr) = sol
    w = [hh.P1[g, l, zi] * Φ[zi, l] / 2 for g in 1:2, l in 1:gr.L, zi in 1:gr.Nz]
    return sum(w) / sum(Φ), [sum(w[:, :, zi]) / sum(Φ[zi, :]) for zi in 1:gr.Nz]
end

"Teaching share among the young born in `l` (both genders)."
function teaching_share_endo(hh, l, Φ, gr, p::Params)
    p.college && return college_teaching_share(hh, l, Φ, gr, p)
    mass = sum(@view Φ[:, l])
    return sum(Φ[zi, l] / mass / 2 * integrate_teach(ones(gr.nϵT), choice_maps(hh, g, l, zi, gr), gr)
               for zi in 1:gr.Nz, g in 1:2)
end

"""
    student_ability_moments(sol)

By birthplace and occupation, compare persistent ability z with ability in the
chosen occupation a = zϵ. For outside jobs use `Eϵ_nonteach` to average the winning
shock.

Return means, masses and teaching shares by birthplace, plus `ΦT` and `ΦO` splitting
Φ by occupation. Names ending in `_all` pool locations.
"""
function student_ability_moments(sol)
    (; hh, Φ, gr, p) = sol
    (; z, Nz, L, nϵT, nXO) = gr
    onesT, onesO = ones(nϵT), ones(nXO)
    ΦT = zeros(Nz, L); ΦO = zeros(Nz, L)
    aT = zeros(L);     aO = zeros(L)
    for l in 1:L, zi in 1:Nz, g in 1:2, br in cell_branches(hh, p, g, l, zi)
        mass = Φ[zi, l] / 2 * br.w
        iszero(mass) && continue
        cm  = choice_maps(br.h, g, l, zi, gr)
        if cm isa MixedMaps                      # §3e: the true shocks, ϵ_T = ϵ̃_T e^{−x/α} and ϵ_{i*} = ϵ̃_{i*} e^{−x/α}
            mT, mO = integrate_choice(onesT, onesO, cm, gr)
            IaT, IaO = over_draws(cm, gr) do cmk, law, x
                sc = exp(-x / p.α)
                integrate_choice(z[zi] .* law.ϵTgrid .* sc,
                                 [z[zi] * Eϵ_nonteach(law, g, law.XOgrid[k, g], p.α) * sc for k in 1:nXO], cmk, law)
            end
            ΦT[zi, l] += mass * mT; ΦO[zi, l] += mass * mO
            aT[l]     += mass * IaT; aO[l]    += mass * IaO
            continue
        end
        aTv = z[zi] .* gr.ϵTgrid
        aOv = [z[zi] * Eϵ_nonteach(gr, g, gr.XOgrid[k, g], p.α) for k in 1:nXO]
        mT, mO = integrate_choice(onesT, onesO, cm, gr)
        IaT, IaO = integrate_choice(aTv, aOv, cm, gr)
        ΦT[zi, l] += mass * mT; ΦO[zi, l] += mass * mO
        aT[l]     += mass * IaT; aO[l]    += mass * IaO
    end
    ratio(num, den) = [den[l] > 0 ? num[l] / den[l] : NaN for l in 1:L]
    massT, massO = vec(sum(ΦT; dims = 1)), vec(sum(ΦO; dims = 1))
    mass = massT .+ massO
    zT, zO = vec(z' * ΦT), vec(z' * ΦO)
    return (; mass, massT, massO, ΦT, ΦO,
              teach_share  = ratio(massT, mass),
              mean_a       = ratio(aT .+ aO, mass),
              mean_a_teach = ratio(aT, massT),
              mean_a_non   = ratio(aO, massO),
              mean_z       = ratio(zT .+ zO, mass),
              mean_z_teach = ratio(zT, massT),
              mean_z_non   = ratio(zO, massO),
              teach_share_all  = sum(massT) / sum(mass),
              mean_a_all       = sum(aT .+ aO) / sum(mass),
              mean_a_teach_all = sum(aT) / sum(massT),
              mean_a_non_all   = sum(aO) / sum(massO),
              mean_z_all       = sum(zT .+ zO) / sum(mass),
              mean_z_teach_all = sum(zT) / sum(massT),
              mean_z_non_all   = sum(zO) / sum(massO))
end

"""
    student_ability_density(sol, l, agrid) -> (fT, fO)

Evaluate the density of a = zϵ by birthplace directly to avoid artefacts from
binning quadrature nodes. The two densities integrate jointly to one. The integral
of `fT` is the teaching share.

Weight each shock density by occupation choice. For outside jobs also weight by the
probability that job i has the highest capacity. With random assignment, use true
shocks for densities and effective shocks for choice probabilities, averaged over
draws.
"""
function student_ability_density(sol, l, agrid)
    (; hh, Φ, gr, p) = sol
    ccs_on(gr) && return ccs_student_ability_density(sol, l, agrid)
    (; z, Nz, dT, dO, nonteach, logΘ) = gr
    fT = zeros(length(agrid)); fO = zeros(length(agrid))
    for zi in 1:Nz, g in 1:2, br in cell_branches(hh, p, g, l, zi)
        mass = Φ[zi, l] / 2 * br.w
        iszero(mass) && continue
        cm = choice_maps(br.h, g, l, zi, gr)
        for (ia, a) in enumerate(agrid)
            ϵ  = a / z[zi]
            fϵ = mass * pdf(dT, ϵ) / z[zi]
            fT[ia] += fϵ * teach_wt(cm, ϵ)
            for i in nonteach
                x = exp(logΘ[i, g]) * ϵ^p.α
                wins = prod((cdf(dO[j, g], x) for j in nonteach if j != i); init = 1.0)
                fO[ia] += fϵ * wins * nonteach_wt(cm, x)
            end
        end
    end
    mass = sum(@view Φ[:, l])
    return fT ./ mass, fO ./ mass
end

"Combine true shock densities with draw-averaged choice probabilities."
function ccs_student_ability_density(sol, l, agrid)
    (; hh, Φ, gr, p) = sol
    (; z, Nz, nonteach, logΘ) = gr
    (; dT, dO) = gr.ccs.base                    # the laws of the true shocks (r = 1)
    fT = zeros(length(agrid)); fO = zeros(length(agrid))
    for zi in 1:Nz, g in 1:2, br in cell_branches(hh, p, g, l, zi)
        mass = Φ[zi, l] / 2 * br.w
        iszero(mass) && continue
        cm = choice_maps(br.h, g, l, zi, gr)
        for (ia, a) in enumerate(agrid)
            ϵ  = a / z[zi]
            fϵ = mass * pdf(dT, ϵ) / z[zi]
            xs = [exp(logΘ[i, g]) * ϵ^p.α for i in nonteach]
            ws = [prod((cdf(dO[j, g], xs[ii]) for j in nonteach if j != i); init = 1.0) for (ii, i) in enumerate(nonteach)]
            tw, ow = over_draws(cm, gr) do cmk, _, x
                (teach_wt(cmk, ϵ * exp(x / p.α)), sum(ws[ii] * nonteach_wt(cmk, xs[ii] * exp(x)) for ii in eachindex(xs)))
            end
            fT[ia] += fϵ * tw
            fO[ia] += fϵ * ow
        end
    end
    mass = sum(@view Φ[:, l])
    return fT ./ mass, fO ./ mass
end

function report_ge(sol)
    (; hh, Φ, πbar, HT, M, t, gr, p) = sol
    (; z, Nz, Q, Πz, L) = gr

    println("\n===== GE stationary solution (ε = 0, continuous distributions) =====")
    ss = s_summary(sol)
    @printf("  s (choice-weighted mean [min, max]):  T=%.4f [%.4f, %.4f]   nonteach=%.4f [%.4f, %.4f]\n",
            ss.meanT, ss.rangeT..., ss.meanO, ss.rangeO...)
    if p.college
        ba, ba_z = ba_share_young(sol)
        @printf("  s by education: BA teachers %.4f, non-BA teachers %.4f, BA non-teachers %.4f, non-BA non-teachers %.4f;  BA share of the young %.4f, by z %s\n",
                ss.meanT_ba, ss.meanT_nonba, ss.meanO_ba, ss.meanO_nonba, ba, fmtvec(ba_z))
    end
    @printf("  H̃_T    = %s\n", fmtvec(HT))
    @printf("  M      = %s      [total %.4f]\n", fmtvec(M), sum(M))
    @printf("  t      = %s\n", fmtvec(t))
    @printf("  Q      = %s\n", fmtvec(Q))
    if ccs_on(gr) && hasproperty(sol, :ccs)     # §3e: constant class size
        cc   = sol.ccs
        Qeff = exp.(cc.lQeff)                       # (2H̃_T/M)^σ at the solution's teachers
        @printf("  CCS    : n_q = %d nodes, K_d = %d teacher draws, ρ = %.3f, pad = %.2f;  teachers n_T = %s, μ = E[ln h_eff | l] = %s\n",
                cc.nq, cc.draws, cc.rho, cc.pad, fmtvec(cc.nT), fmtvec(cc.μ))
        @printf("           class size N_l = S_l/n_T,l = %s;  Q̄_l = %s (ln Q̄ = %s; implied now %s);  SD(ln q | l) = %s\n",
                fmtvec(cc.N), fmtvec(gr.QT), fmtvec(cc.lQT), fmtvec(cc.lQT_now), fmtvec(cc.sd))
        @printf("           efficient-equivalent Q^eff = (2H̃_T/M)^σ = %s;  ln Q^eff − ln Q̄ = %s\n",
                fmtvec(Qeff), fmtvec(cc.lQeff .- cc.lQT))
        for l in 1:L
            @printf("           R_%d: x = %s  w = %s\n", l, fmtvec(cc.x[l]), fmtvec(cc.w[l]))
        end
    end
    if !iszero(p.ψa)         # Decompose peer input into mean and group size.
        PT, PO = sol_probs(sol)
        ad = adult_log_h(Φ, PT, PO, hh, p, gr)
        pt = peer_terms(Φ, PT, PO, hh, p, gr; adults = ad)
        @printf("  peers  : ψa = %.3f, specification %s (the %s);  log P = %s (at Φ: %s = mean %s + scale %s);  teacher part Q_T = %s\n",
                p.ψa, peer_spec(p), peer_spec_name(p), fmtvec(gr.la), fmtvec(peer_log_input(Φ, PT, PO, hh, p, gr; adults = ad)),
                fmtvec(pt.mean), fmtvec(p.peer_total ? pt.scale : zeros(L)), fmtvec(gr.QT))
        @printf("           students' log ā = %s;  adult residents' mean log h − economy mean = %s (adults %s)\n",
                fmtvec(peer_log_ability(Φ, gr)), fmtvec(ad.H .- ad.Hbar), fmtvec(ad.m))
    end

    if housing_on(p)         # §7b: the housing sector
        hb = hasproperty(sol, :housing) ? sol.housing : housing_block(sol)
        @printf("  housing: aH = %.4f, hmin = %.4f C̄;  rents R = %s (%s)  log R_2/R_1 = %.4f\n", p.aH, p.hmin, fmtvec(hb.rent),
                p.hsupply === :stock ? "clearing the stocks; elasticities " * fmtvec(p.ξH) : "given; stocks residual",
                L == 2 ? log(hb.rent[2] / hb.rent[1]) : NaN)
        @printf("           stock H = %s, demand %s, clearing residual log(H^d/H) = (%s);  adult residents %s\n", fmtvec(hb.stock),
                fmtvec(hb.H), join((@sprintf("%.1e", x) for x in hb.resid), ", "), fmtvec(hb.adults))
        @printf("           spending R H = %s, per adult %s (suburb − city log gap %.4f);  housing share ΣRH/ΣY′ = %.4f, by location %s\n",
                fmtvec(hb.spend), fmtvec(hb.spend_pc), hb.gap_mean, hb.share, fmtvec(hb.share_r))
        @printf("           rents %s:  D = %.5f per unit of taxable income (rents/tax base = %.5f; fund residual %.1e);  rents/wage bill = %.3f\n",
                p.rentfund ? "paid to adults in proportion to taxable income" : "paid to absentee owners", hb.D, hb.D_implied,
                p.rentfund ? hb.fund_resid : NaN, sum(hb.spend) / sum(hb.wagebill))
    end

    ergodic = stationary(Πz)
    println("\n  Endogenous ability distribution  G_l(z)   (vs ergodic G*):")
    @printf("    %10s", "z")
    for l in 1:L; @printf(" %10s", "G_$(l)(z)"); end
    @printf(" %10s\n", "G*(z)")
    for zi in 1:Nz
        @printf("    %10.4f", z[zi])
        for l in 1:L; @printf(" %10.4f", Φ[zi, l] / sum(@view Φ[:, l])); end
        @printf(" %10.4f\n", ergodic[zi])
    end
    mean_z(w) = dot(z, w) / sum(w)
    print("    mean z: ")
    for l in 1:L; @printf(" loc %d = %.4f  ", l, mean_z(@view Φ[:, l])); end
    @printf("ergodic = %.4f\n", mean_z(ergodic))

    println("\n  Migration matrix  Π̄[born→work]  (rows sum to 1):")
    for l in 1:L
        row = [dot(Φ[:, l], πbar[l, :, lp]) / sum(@view Φ[:, l]) for lp in 1:L]
        print("    born $l :")
        for lp in 1:L; @printf("  ->%d %.4f", lp, row[lp]); end
        println()
    end
    if fertile(p)            # Report birthplace transitions separately from adult locations.
        (; πbar_kid) = sol
        @printf("  parents (P(child) = %.4f)%s:\n", p.pkid,
                iszero(p.pkid_z) ? "" : @sprintf(", children per young (P(child | z) = %s, slope %.3f)", fmtvec(gr.pk), p.pkid_z))
        for l in 1:L
            row = [dot(Φ[:, l], πbar_kid[l, :, lp]) / sum(@view Φ[:, l]) for lp in 1:L]
            print("    born $l :")
            for lp in 1:L; @printf("  ->%d %.4f", lp, row[lp]); end
            println()
        end
        adults = [sum(Φ[zi, l] * πbar[l, zi, lp] for l in 1:L, zi in 1:Nz) for lp in 1:L]
        @printf("  adults by location %s (shares %s) vs the young %s\n", fmtvec(2 .* adults),
                fmtvec(adults ./ sum(adults)), fmtvec(vec(sum(Φ; dims = 1)) ./ sum(Φ)))
    end

    println("\n  Teaching share among young born in l (endogenous G_l):")
    for l in 1:L
        @printf("    born %d :  %.4f\n", l, teaching_share_endo(hh, l, Φ, gr, p))
    end

    sa = student_ability_moments(sol)
    println("\n  Student ability by birth location  (choice-weighted; a = z·ϵ in the chosen occupation):")
    @printf("    %-6s %-8s %-9s %-9s %-11s %-13s %-11s %-13s\n",
            "born", "teach", "mean z", "mean a", "a | teach", "a | nonteach",
            "z | teach", "z | nonteach")
    for l in 1:L
        @printf("    %-6d %-8.4f %-9.4f %-9.4f %-11.4f %-13.4f %-11.4f %-13.4f\n",
                l, sa.teach_share[l], sa.mean_z[l], sa.mean_a[l],
                sa.mean_a_teach[l], sa.mean_a_non[l],
                sa.mean_z_teach[l], sa.mean_z_non[l])
    end
    @printf("    %-6s %-8.4f %-9.4f %-9.4f %-11.4f %-13.4f %-11.4f %-13.4f\n",
            "all", sa.teach_share_all, sa.mean_z_all, sa.mean_a_all,
            sa.mean_a_teach_all, sa.mean_a_non_all,
            sa.mean_z_teach_all, sa.mean_z_non_all)
    println("====================================================================\n")
end

# -----------------------------------------------------------------------------
# 10. Run
# -----------------------------------------------------------------------------
function main()
    println("Solving spatial model (ε = 0, continuous) in general equilibrium ...")
    sol = solve_ge(Params(); Nz = 3, nϵT = 48, nXO = 48, damping = 0.75,
                   tol = 1e-6, hh_tol = 1e-6, maxit = 500, hh_maxit = 1000)
    report_ge(sol)
    verify_solution(sol)
    return sol
end

if abspath(PROGRAM_FILE) == @__FILE__
    @time main()
end
