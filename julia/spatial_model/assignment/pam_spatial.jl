# Spatial toy: teacher -> student assignment with equal class sizes, in L locations.
# pam_toy.jl plus the location choice of notes/spatial_teachers_model_eps0.md: one gender, two occupations (T teaching,
# O other), a utility cost of moving and no goods cost of moving. Not calibrated.
#   Young, schooled in l:  h = q (z ϵ_i)^α s^φ e^η,  q = h_T^β N_l^{-σ},  N_l = S_l / n_T,l (equal classes within l).
#   Adult: draws Gumbel tastes, chooses where to live and work, l'. O earns (1-t_l') A h, T earns (1-t_l') κ_l' h^γ;
#     e is paid out of income; her child is schooled in l'. Value of l': μ ln C_l' + B_l' - τm 1{l' ≠ l} + Λ_l'(z),
#     with Λ_l'(z) = λ E[f(h') | l', z] the warm glow from the child (f = log at ψ = 1).
#   Assignment within l: Gaussian copula between the student's rank in z among the students of l and her teacher's rank
#     in h_T among the teachers working in l,
#       ζ_teacher = ϱ ζ_z|l + sqrt(1-ϱ²) ξ,   ϱ = 0: random (CCS),  ϱ = 1: positive assortative matching within l.
#     A child's teacher therefore depends on who else is schooled in l, and so does Λ.
#   Taxes: t_l (income earned in l) = teacher wage bill in l (`taxes = false`: no taxes, as in pam_toy.jl).
# Without a goods cost of moving, incomes are homogeneous in the agent's ability index (baseline Proposition 4a), so the
# time share is a constant per occupation, location probabilities depend on (occupation, l, z) only, and the teaching
# cutoff is in closed form as in pam_toy.jl; one scalar problem per (occupation, l, z) gives the goods investment.
# Fixed point: by location, the quantile function of ln h_T among teachers and ln N; the students' distribution Φ_l(z);
# the children's expected warm glow by (z, l); and the tax rates.
#
# Run from the repository root (about 5 minutes); the output of the last run is in pam_spatial_output.txt:
#   julia --project=julia julia/spatial_model/assignment/pam_spatial.jl
# `include` it to use `solve` and `moments` without running `main`. `check_nesting()` compares L = 1 with pam_toy.jl.

using Distributions, Printf, Statistics

module Toy
include(joinpath(@__DIR__, "pam_toy.jl"))
end
using .Toy: NORM, ugrid, lin, sO, sT

# Parameters; the first two blocks default to those of pam_toy.jl, and B and the ratio of κ to `Params()` in
# ../spatial_continuous.jl. The number of locations is length(κ).
@kwdef struct SP
    α::Float64 = 0.30    # ability elasticity of human capital
    φ::Float64 = 0.40    # time (s) elasticity of human capital
    η::Float64 = 0.20    # goods (e) elasticity of human capital
    σ::Float64 = 0.25    # class-size elasticity: q = h_T^β N^{-σ}
    γ::Float64 = 0.80    # human-capital elasticity of the teaching wage κ h^γ
    β::Float64 = 0.15    # elasticity of human capital in the teacher's human capital
    μ::Float64 = 1.0     # weight on log consumption
    A::Float64 = 1.5     # productivity of the non-teaching occupation (wage A h)
    ρz::Float64 = 0.9    # AR(1) persistence of ln z across generations
    σξ::Float64 = 0.20   # AR(1) innovation sd of ln z
    σϵ::Float64 = 0.30   # sd of the occupational shocks ln ϵ_T, ln ϵ_O (iid, unit mean)
    ϱ::Float64 = 0.0     # assignment: copula correlation of student and teacher ranks within a location (0 random, 1 PAM)
    κ::Vector{Float64} = [0.75, 0.90]   # teaching-wage shifter by location (`main` scales it to hit a teacher share)
    B::Vector{Float64} = [0.0, 0.1]     # amenity by location
    σν::Float64 = 0.20   # scale of the Gumbel location taste shock
    τm::Float64 = 0.20   # utility cost of living away from where one was schooled
    λ::Float64 = 0.70    # altruism: weight on the warm glow f(h')
    ψ::Float64 = 1.0     # warm-glow curvature, f(h) = ((h/h̄)^{1-ψ} - 1)/(1-ψ); 1: log
    lhref::Float64 = 0.0 # ln h̄ (irrelevant at ψ = 1)
    taxes::Bool = true   # local income taxes fund local teacher pay (false: no taxes)
end

# Naming follows pam_toy.jl: a leading `l` is a log and ζ a normal score. Matrices over (z, location) are nz × L; `l` is
# the location of schooling and `l2` the location of adult life (l' in the notes).

"Location-stage objects at ln ê = `le` for incomes a[l2] K e^θ: fills the choice probabilities π; returns (FOC in ê, D)."
function locval!(π, p, a, θ, b, le)
    e = exp(le); vmax = -Inf
    for l2 in eachindex(a)
        π[l2] = (p.μ * log(a[l2] * e^θ - e) + b[l2]) / p.σν; vmax = max(vmax, π[l2])
    end
    tot = 0.0
    for l2 in eachindex(a)
        π[l2] = exp(π[l2] - vmax); tot += π[l2]
    end
    f = 0.0
    for l2 in eachindex(a)
        π[l2] /= tot; f += π[l2] * (θ * a[l2] * e^(θ - 1) - 1) / (a[l2] * e^θ - e)
    end
    return f, p.σν * (vmax + log(tot))
end

"""
    locstage!(π, p, a, θ, b)

Location stage of an occupation whose income in l2 is a[l2] K e^θ (K the ability index: O has θ = η, T has θ = γη), at
destination values b[l2] (amenity, moving cost, warm glow). With e = K^{1/(1-θ)} ê, consumption in l2 is
K^{1/(1-θ)} (a[l2] ê^θ - ê), so ê and the choice probabilities do not depend on K. ê solves
Σ π[l2] (θ a[l2] ê^{θ-1} - 1)/(a[l2] ê^θ - ê) = 0, by bisection between the destinations' own optima (θ a[l2])^{1/(1-θ)}.
Fills π and returns (ln ê, D), where the value of the stage is μ ln K/(1-θ) + D.
"""
function locstage!(π, p, a, θ, b)
    amin, amax = extrema(a)
    θ * amax < amin || error("locstage!: incomes differ too much across locations for positive consumption everywhere")
    lo = log(θ * amin) / (1 - θ); hi = log(θ * amax) / (1 - θ)
    for _ in 1:60
        hi - lo < 1e-13 && break
        mid = (lo + hi) / 2
        locval!(π, p, a, θ, b, mid)[1] > 0 ? (lo = mid) : (hi = mid)
    end
    le = (lo + hi) / 2
    return le, locval!(π, p, a, θ, b, le)[2]
end

"""
    qfun!(Q, ζg, val, w; nx = 401)

Quantile function, at the normal scores `ζg`, of the values `val` with masses `w`: a histogram on a grid centred and
scaled by the mean and sd, each mass split linearly between its two neighbouring grid points (as in pam_toy.jl).
Returns (total mass, mean, sd).
"""
function qfun!(Q, ζg, val, w; nx = 401)
    tot = 0.0; s1 = 0.0; s2 = 0.0
    @inbounds for m in eachindex(val)
        tot += w[m]; s1 += w[m] * val[m]; s2 += w[m] * val[m]^2
    end
    mean_ = s1 / tot; sd = sqrt(max(s2 / tot - mean_^2, 1e-24))
    x0 = mean_ - 9sd; dx = 18sd / (nx - 1); hist = zeros(nx + 1)
    @inbounds for m in eachindex(val)
        t = clamp((val[m] - x0) / dx, 0.0, nx - 1 - 1e-9); b0 = floor(Int, t); f = t - b0
        hist[b0+1] += w[m] * (1 - f); hist[b0+2] += w[m] * f
    end
    cdfx = cumsum(hist) ./ tot; b1 = 1
    for g in eachindex(ζg)
        u = cdf(NORM, ζg[g])
        while b1 < nx - 1 && cdfx[b1+1] < u
            b1 += 1
        end
        lo = cdfx[b1]; hi = cdfx[b1+1]
        # the mass at a grid point stands for values within half a step on either side, so cdfx is the CDF half a step up
        Q[g] = x0 + dx * (b1 - 0.5 + (hi > lo ? clamp((u - lo) / (hi - lo), 0.0, 1.0) : 0.0))
    end
    return tot, mean_, sd
end

"""
    grids(p; nz, nξ, nϵ)

Grids and work arrays. ln z = σz ζz on a uniform grid of normal scores, with the Markov matrix `Pz` of the AR(1)
(conditional normal densities, rows scaled to one) and its stationary distribution `wz`.
"""
function grids(p::SP; nz = 121, nξ = 41, nϵ = 161)
    L = length(p.κ)
    σz = p.σξ / sqrt(1 - p.ρz^2)
    ζz = collect(range(-4.5, 4.5; length = nz)); sc = sqrt(1 - p.ρz^2)
    Pz = [pdf(NORM, (ζz[j] - p.ρz * ζz[i]) / sc) for i in 1:nz, j in 1:nz]
    rs = vec(sum(Pz; dims = 2)); Pz ./= rs
    wz = pdf.(NORM, ζz) .* rs; wz ./= sum(wz)                  # stationary: the joint density is symmetric in (i, j)
    ξ, wξ  = p.ϱ ≥ 1 ? ([0.0], [1.0]) : ugrid(-4.5, 4.5, nξ)   # assignment noise (none under PAM)
    xϵ, wϵ = ugrid(-5.0, 5.0, nϵ)
    leTg   = -p.σϵ^2 / 2 .+ p.σϵ .* xϵ                         # grid of ln ϵ_T (ϵ_O is integrated in closed form)
    ζg     = collect(range(-3.25, 3.25; length = 131))         # teacher ranks (normal scores) at which Qf is stored
    n      = L * nz * length(ξ) * nϵ                           # number of (l, z, ξ, ϵ_T) cells
    return (; L, σz, ζz, wz, Pz, ξ, wξ, leTg, wϵ, ζg, val = zeros(n), wgt = zeros(n), wd = zeros(n))
end

"""
    pass(p, G, x)

One pass through the model at the state `x = (; Qf, lN, Φ, g, t)`:

    Qf[:, l]   quantile function of ln h_T among the teachers working in l, on the normal-score grid G.ζg
    lN[l]      ln class size in l
    Φ[i, l]    mass of young schooled in l with ability G.ζz[i] (sums to one over i and l)
    g[i, l]    E[f(h) | z_i, schooled in l], which gives the warm glow Λ = λ Pz g
    t[l]       tax rate in l

It solves the location stage and the students' problems, then the stationary Φ under the implied migration kernel, and
from it the teachers of every location. Returns the updated state (`Qn`, `lNn`, `Φn`, `gn`, `tn`) and the conditional
moments by (z, l) that `moments` uses.
"""
function pass(p::SP, G, x)
    (; Qf, lN, Φ, g, t) = x
    (; L, σz, ζz, ξ, wξ, leTg, wϵ, ζg, val, wgt, wd) = G
    nz = length(ζz); nξ = length(ξ); nϵ = length(leTg)
    a1 = p.α / (1 - p.η)                     # slope of ln h_O in ln ϵ_O
    m0 = -p.σϵ^2 / 2                         # mean of ln ϵ_O
    θT = p.γ * p.η; s_O = sO(p); s_T = sT(p); χ = 1 - p.ψ
    # 1. each student's rank in z among the students of her location, as a normal score (mid-ranks on the grid)
    S = vec(sum(Φ; dims = 1)); ζr = similar(Φ)
    for l in 1:L
        cum = 0.0
        for i in 1:nz
            ζr[i, l] = quantile(NORM, clamp((cum + Φ[i, l] / 2) / S[l], 1e-12, 1 - 1e-12)); cum += Φ[i, l]
        end
    end
    # 2. location stage by (occupation, l, z): goods investment, value and choice probabilities
    Λ  = p.λ .* (G.Pz * g)                   # Λ[i, l2]: warm glow of a parent with z_i from a child schooled in l2
    aT = (1 .- t) .* p.κ; aO = (1 .- t) .* p.A
    πT = zeros(L, nz, L); πO = zeros(L, nz, L)                    # π[l2, i, l]
    leT = zeros(nz, L); DT = zeros(nz, L); leO = zeros(nz, L); DO = zeros(nz, L); b = zeros(L)
    for l in 1:L, i in 1:nz
        for l2 in 1:L
            b[l2] = p.B[l2] - (l2 != l) * p.τm + Λ[i, l2]
        end
        leT[i, l], DT[i, l] = locstage!(view(πT, :, i, l), p, aT, θT, b)
        leO[i, l], DO[i, l] = locstage!(view(πO, :, i, l), p, aO, p.η, b)
    end
    # 3. students' problems. Conditional on (z_i, l): P(teach), moments of ln h by occupation (each times the
    #    occupation's indicator), E[h_T^γ 1_T] and E[h_O 1_O] for incomes, the warm glow, and the school input.
    PT = zeros(nz, L); ElhT = zeros(nz, L); ElhT2 = zeros(nz, L); EhTγ = zeros(nz, L)
    ElhO = zeros(nz, L); ElhO2 = zeros(nz, L); EhO = zeros(nz, L); gn = zeros(nz, L)
    Emt = zeros(nz, L); Elq = zeros(nz, L); Elq2 = zeros(nz, L)   # E[ln h_T of one's teacher], E[ln q], E[(ln q)²]
    m = 0
    @inbounds for l in 1:L, i in 1:nz
        lz = σz * ζz[i]
        for k in 1:nξ
            lht = lin(ζg, view(Qf, :, l), p.ϱ * ζr[i, l] + sqrt(max(1 - p.ϱ^2, 0)) * ξ[k])   # her teacher's ln h_T
            lq  = p.β * lht - p.σ * lN[l]
            Emt[i, l] += wξ[k] * lht; Elq[i, l] += wξ[k] * lq; Elq2[i, l] += wξ[k] * lq^2
            bO   = lq + p.α * lz + p.φ * log(s_O)                 # ln h before goods at ϵ_O = 1
            lhO0 = bO / (1 - p.η) + p.η * leO[i, l]               # ln h_O at ϵ_O = 1; slope a1 in ln ϵ_O
            WO0  = log(1 - s_O) + p.μ * bO / (1 - p.η) + DO[i, l] # value of O at ϵ_O = 1; slope μ a1 in ln ϵ_O
            for j in 1:nϵ
                bT  = lq + p.α * (lz + leTg[j]) + p.φ * log(s_T)
                lhT = bT / (1 - θT) + p.η * leT[i, l]
                WT  = log(1 - s_T) + p.μ * p.γ * bT / (1 - θT) + DT[i, l]
                cs  = ((WT - WO0) / (p.μ * a1) - m0) / p.σϵ       # standardised cutoff of ln ϵ_O: teach iff below
                pT  = cdf(NORM, cs); pO = ccdf(NORM, cs)
                λm  = pdf(NORM, cs) / max(pO, 1e-300)             # E[x | x > cs], x standard normal
                mO  = lhO0 + a1 * (m0 + p.σϵ * λm)                # E[ln h_O | not teaching]
                mO2 = (lhO0 + a1 * m0)^2 + 2 * (lhO0 + a1 * m0) * a1 * p.σϵ * λm + (a1 * p.σϵ)^2 * (1 + cs * λm)
                w   = wξ[k] * wϵ[j]
                m += 1; val[m] = lhT; wgt[m] = w * pT
                PT[i, l] += w * pT; ElhT[i, l] += w * pT * lhT; ElhT2[i, l] += w * pT * lhT^2
                EhTγ[i, l] += w * pT * exp(p.γ * lhT)
                ElhO[i, l] += w * pO * mO; ElhO2[i, l] += w * pO * mO2
                # lognormal partial expectations over ln ϵ_O above the cutoff
                EhO[i, l] += w * exp(lhO0 + a1 * m0 + (a1 * p.σϵ)^2 / 2) * ccdf(NORM, cs - a1 * p.σϵ)
                gn[i, l]  += w * (χ == 0 ? pT * (lhT - p.lhref) + pO * (mO - p.lhref) :
                                  (pT * exp(χ * (lhT - p.lhref)) + exp(χ * (lhO0 + a1 * m0 - p.lhref) + (χ * a1 * p.σϵ)^2 / 2) *
                                   ccdf(NORM, cs - χ * a1 * p.σϵ) - 1) / χ)
            end
        end
    end
    # 4. migration kernel over occupations and shocks, and the stationary Φ: adults (l, z_i) move to l2, and their
    #    children draw z' from Pz[i, :]
    πbar = zeros(L, nz, L)
    for l in 1:L, i in 1:nz, l2 in 1:L
        πbar[l2, i, l] = PT[i, l] * πT[l2, i, l] + (1 - PT[i, l]) * πO[l2, i, l]
    end
    Φn = copy(Φ); A_ = zeros(nz, L)                               # A_[i, l2]: adults with z_i living in l2
    for _ in 1:20000
        fill!(A_, 0.0)
        for l in 1:L, i in 1:nz, l2 in 1:L
            A_[i, l2] += Φn[i, l] * πbar[l2, i, l]
        end
        Φ2 = G.Pz' * A_
        d = sum(abs, Φ2 .- Φn); Φn = Φ2
        d < 1e-14 && break
    end
    # 5. by location of work l2: the teachers' quantile function, class size, and the balanced budget
    Qn = similar(Qf); nT = zeros(L); mT = zeros(L); sdT = zeros(L); W = zeros(L); IO = zeros(L)
    for l2 in 1:L
        m = 0
        @inbounds for l in 1:L, i in 1:nz
            f = Φn[i, l] * πT[l2, i, l]
            for _ in 1:nξ*nϵ
                m += 1; wd[m] = f * wgt[m]
            end
            W[l2]  += p.κ[l2] * f * EhTγ[i, l]                           # teacher wage bill in l2
            IO[l2] += p.A * Φn[i, l] * πO[l2, i, l] * EhO[i, l]          # non-teachers' income earned in l2
        end
        nT[l2], mT[l2], sdT[l2] = qfun!(view(Qn, :, l2), ζg, val, wd)
    end
    Sn  = vec(sum(Φn; dims = 1))
    lNn = log.(Sn ./ nT)
    tn  = p.taxes ? W ./ (W .+ IO) : zeros(L)
    return (; Qn, lNn, Φn, gn, tn, ζr, Λ, πT, πO, πbar, PT, ElhT, ElhT2, EhTγ, ElhO, ElhO2, EhO, Emt, Elq, Elq2,
            nT, mT, sdT, W, IO)
end

"""
    solve(p; nz, nξ, nϵ, damp, tol, maxit, verbose, init)

Stationary equilibrium of the spatial toy: a damped fixed point of `pass` in the state `(; Qf, lN, Φ, g, t)`. `init` is
a starting state (for example a previous solution; any named tuple with those fields). The default start is symmetric
across locations: identical teachers, a class size of 15, and the stationary distribution of z split equally.
"""
function solve(p::SP; nz = 121, nξ = 41, nϵ = 161, damp = 0.5, tol = 1e-9, maxit = 2000, verbose = false, init = nothing)
    G = grids(p; nz, nξ, nϵ); L = G.L
    x = init === nothing ?
        (; Qf = zeros(length(G.ζg), L), lN = fill(log(15.0), L), Φ = G.wz * fill(1 / L, 1, L), g = zeros(nz, L), t = zeros(L)) :
        (; Qf = copy(init.Qf), lN = copy(init.lN), Φ = copy(init.Φ), g = copy(init.g), t = copy(init.t))
    it = 0; err = Inf
    while it < maxit
        it += 1
        r = pass(p, G, x)
        err = max(maximum(abs, r.Qn .- x.Qf), maximum(abs, r.lNn .- x.lN), sum(abs, r.Φn .- x.Φ),
                  maximum(abs, r.gn .- x.g), maximum(abs, r.tn .- x.t))
        verbose && it % 20 == 0 && @printf("  it %4d  err %.2e  shares %s\n", it, err, string(round.(vec(sum(r.Φn; dims = 1)); digits = 4)))
        x = (; Qf = (1 - damp) .* x.Qf .+ damp .* r.Qn, lN = (1 - damp) .* x.lN .+ damp .* r.lNn,
             Φ = (1 - damp) .* x.Φ .+ damp .* r.Φn, g = (1 - damp) .* x.g .+ damp .* r.gn, t = (1 - damp) .* x.t .+ damp .* r.tn)
        err < tol && break
    end
    return (; p, G, x..., r = pass(p, G, x), it, err)
end

"""
    moments(s)

Moments of the solution `s` of `solve`, as a named tuple. Vectors are by location:

    S          share of the young schooled in l (= share of adults living in l)
    N, t       class size and tax rate
    shT        teachers per adult in l
    mT, sdT    mean and sd of ln h_T among the teachers working in l;  zT  their mean ln z, in sd of ln z
    zS, sdzS   mean and sd of ln z among the students of l, in sd of ln z
    b          slope in ln z of the assignment map E[ln h_T of one's teacher | z, l] across the students of l
    mq, sdq    mean and sd of ln q among the students of l
    mh, my     mean ln h and mean ln income (before tax) of the adults living in l
    stay       share of the adults schooled in l who live in l

and scalars are for the whole economy:

    nT         teacher share
    sdh, rho_pc   sd of ln h, and the parent-child correlation of ln h
    Y          output of the non-teachers, per adult
    dΛ, sh     Λ_L - Λ_1 and the share of adults living in location L, each at own ln z = -1, 0, +1 sd (3-tuples)
"""
function moments(s)
    p, G, r, Φ = s.p, s.G, s.r, s.Φ
    (; L, σz, ζz, wz) = G; nz = length(ζz)
    S = vec(sum(Φ; dims = 1))
    zS   = [sum(Φ[:, l] .* ζz) / S[l] for l in 1:L]
    sdzS = [sqrt(sum(Φ[:, l] .* (ζz .- zS[l]) .^ 2) / S[l]) for l in 1:L]
    b = map(1:L) do l                                  # weighted regression of the assignment map on ln z within l
        mb = sum(Φ[:, l] .* r.Emt[:, l]) / S[l]
        sum(Φ[:, l] .* (r.Emt[:, l] .- mb) .* (ζz .- zS[l])) / (S[l] * sdzS[l]^2 * σz)
    end
    mq  = [sum(Φ[:, l] .* r.Elq[:, l]) / S[l] for l in 1:L]
    sdq = [sqrt(max(sum(Φ[:, l] .* r.Elq2[:, l]) / S[l] - mq[l]^2, 0)) for l in 1:L]
    # adults by location of residence l2: teachers' ability, mean ln h and mean ln income
    zT = zeros(L); mh = zeros(L); my = zeros(L); R = zeros(L)
    for l2 in 1:L, l in 1:L, i in 1:nz
        fT = Φ[i, l] * r.πT[l2, i, l]; fO = Φ[i, l] * r.πO[l2, i, l]
        R[l2]  += fT * r.PT[i, l] + fO * (1 - r.PT[i, l])
        zT[l2] += fT * r.PT[i, l] * ζz[i]
        mh[l2] += fT * r.ElhT[i, l] + fO * r.ElhO[i, l]
        my[l2] += fT * (r.PT[i, l] * log(p.κ[l2]) + p.γ * r.ElhT[i, l]) + fO * ((1 - r.PT[i, l]) * log(p.A) + r.ElhO[i, l])
    end
    stay = [sum(Φ[:, l] .* r.πbar[l, :, l]) / S[l] for l in 1:L]
    # all adults: sd of ln h, and its parent-child covariance (through z and the parent's choice of location)
    Eh = sum(Φ .* (r.ElhT .+ r.ElhO)); Eh2 = sum(Φ .* (r.ElhT2 .+ r.ElhO2))
    Ec = G.Pz * (r.ElhT .+ r.ElhO)                     # Ec[i, l2]: E[ln h of the child | parent's z_i, child schooled in l2]
    cov = -Eh^2
    for l in 1:L, i in 1:nz, l2 in 1:L
        cov += Φ[i, l] * (r.πT[l2, i, l] * r.ElhT[i, l] + r.πO[l2, i, l] * r.ElhO[i, l]) * Ec[i, l2]
    end
    at(v, ζ) = lin(ζz, v, ζ)
    dΛ = ntuple(k -> at(r.Λ[:, L] .- r.Λ[:, 1], k - 2.0), 3)
    sh = ntuple(k -> at([sum(Φ[i, l] * r.πbar[L, i, l] for l in 1:L) for i in 1:nz] ./ wz, k - 2.0), 3)
    return (; S, N = exp.(s.lN), t = s.t, shT = r.nT ./ R, mT = r.mT, sdT = r.sdT, zT = zT ./ r.nT, zS, sdzS, b, mq, sdq,
            mh = mh ./ R, my = my ./ R, stay, nT = sum(r.nT), sdh = sqrt(Eh2 - Eh^2), rho_pc = cov / (Eh2 - Eh^2),
            Y = sum(r.IO), dΛ, sh, it = s.it, err = s.err)
end

"A copy of the parameters `p` with the fields in `kw` replaced."
with(p::SP; kw...) = SP(; (f => getfield(p, f) for f in fieldnames(SP))..., kw...)

"The factor on every κ_l that gives an economy-wide teacher share `share` at the parameters `p` (coarse grids)."
function calib_κ(p::SP; share = 0.07)
    lo, hi = 0.05, 20.0                 # bisection in the log of the factor; the teacher share rises with it
    for _ in 1:30
        mid = sqrt(lo * hi)
        sum(solve(with(p; κ = mid .* p.κ); nz = 61, nξ = 21, nϵ = 81, tol = 1e-7, maxit = 400).r.nT) < share ? (lo = mid) : (hi = mid)
    end
    return sqrt(lo * hi)
end

"Print the moments `m` by location, with the row label `lab`."
function report(lab, m)
    for l in eachindex(m.S)
        @printf("%s  %d | %.4f %5.1f  %.4f  %.4f  %+.4f  %.4f  %+.3f | %+.3f  %.3f  %6.3f  %+.4f  %.4f | %+.4f  %+.4f  %.3f |",
                l == 1 ? lab : " "^length(lab), l, m.S[l], m.N[l], m.t[l], m.shT[l], m.mT[l], m.sdT[l], m.zT[l],
                m.zS[l], m.sdzS[l], m.b[l], m.mq[l], m.sdq[l], m.mh[l], m.my[l], m.stay[l])
        l == 1 && @printf("  %.4f  %.4f  %.4f  %.4f | %+.4f %+.4f %+.4f | %.3f %.3f %.3f | %4d %.0e",
                          m.nT, m.sdh, m.rho_pc, m.Y, m.dΛ..., m.sh..., m.it, m.err)
        println()
    end
end

const HEADER = "loc |  share     N     tax    T/adult  E lnhT  sd lnhT  z̄_T(sd) | z̄_S(sd) sd z_S  slope b   E ln q  sd ln q |  E ln h   E ln y   stay |" *
               "  T share  sd ln h   ρ_pc      Y    | Λ_L-Λ_1 at z = -1, 0, +1 sd | share in L at same | iters err"

"L = 1 without taxes against pam_toy.jl at the same parameters: the two should agree up to the discretisation of z."
function check_nesting(; ϱs = (0.0, 0.5, 1.0), κ = 0.8047, β = 0.15)
    println("L = 1, no taxes, against pam_toy.jl (spatial | toy)")
    for ϱ in ϱs
        m  = moments(solve(SP(; κ = [κ], B = [0.0], β, ϱ, taxes = false)))
        mt = Toy.moments(Toy.solve(Toy.P(; κ, β, ϱ)))
        @printf("  ϱ %.2f  share %.5f | %.5f   sd lnhT %.5f | %.5f   slope b %.4f | %.4f   sd ln h %.5f | %.5f   ρ_pc %.5f | %.5f   Y %.5f | %.5f\n",
                ϱ, m.nT, mt.nT, m.sdT[1], mt.sdT, m.b[1], mt.b, m.sdh, mt.sdh, m.rho_pc, mt.rho_pc, m.Y, mt.Y)
    end
end

"The experiments whose output is in pam_spatial_output.txt."
function main()
    base = SP()
    check_nesting()
    # 1. random assignment to PAM (ϱ from 0 to 1) with two unequal locations (location 2: higher amenity and teacher
    #    pay), at two values of β. Columns: see `moments`; rows are locations, and the economy-wide columns are on the
    #    first row.
    println("\nTwo locations, B = ", base.B, ", κ_2/κ_1 = ", base.κ[2] / base.κ[1],
            ". κ is scaled at each β to give a 7% teacher share under random assignment (ϱ = 0), then held fixed across ϱ.\n")
    println("   β     ϱ  ", HEADER)
    for β in (0.15, 0.30)
        c = calib_κ(with(base; β))
        for ϱ in (0.0, 0.5, 0.8, 1.0)
            report(@sprintf("  %.2f  %.2f", β, ϱ), moments(solve(with(base; κ = c .* base.κ, β, ϱ))))
        end
    end
    # 2. identical locations under PAM, started from sorted students (location 2 holds more of the high-z): does the
    #    economy return to the symmetric equilibrium?
    println("\nIdentical locations (B = 0, common κ), β = 0.30: solved from the symmetric start and from a start with the students sorted on z\n")
    println("    ϱ  start ", HEADER)
    sym = with(base; B = [0.0, 0.0], κ = [0.8, 0.8], β = 0.30)
    c = calib_κ(sym)
    for ϱ in (0.0, 1.0)
        p = with(sym; κ = c .* sym.κ, ϱ)
        s0 = solve(p)
        report(@sprintf("  %.2f  symm ", ϱ), moments(s0))
        tilt = cdf.(NORM, s0.G.ζz)                                # share of each z schooled in location 2 at the start
        Φ0 = hcat(s0.G.wz .* (1 .- tilt), s0.G.wz .* tilt)
        report(@sprintf("  %.2f  sorted", ϱ), moments(solve(p; init = (; s0.Qf, s0.lN, Φ = Φ0, s0.g, s0.t))))
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && main()
