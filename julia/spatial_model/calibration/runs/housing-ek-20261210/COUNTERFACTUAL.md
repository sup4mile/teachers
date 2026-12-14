# Housing counterfactual: a 10% suburban teacher pay raise (2026-12-11)

- At each fitted benchmark (`runs/exp-housing-ek/<case>`, N_z = 9, code `runs/_code/housing-r1`): κ₂ × 1.10 (δκ + log 1.1), city pay unchanged, school finance still the local labour-income tax (t₂ adjusts).
- Three supply assumptions through the same benchmark: **A** given rents (stocks adjust); **B** fixed stocks (ξ = 0, rents clear); **C** H_r = H⁰_r (R_r/R⁰_r)^ξ_r, ξ = (1.93, 2.69). With the rent fund, D is re-solved in all three; with absentee owners D = 0.
- Every counterfactual starts from the benchmark solution. The benchmark is first re-solved from a cold start and matches the fit's `moments.toml` exactly (186 keys, max |Δ| = 0, both cases).
- Δ(v₂ − v₁): change in the suburb − city value of residence, v_r = μ log C_r + Λ_r(z) + B_r − μ aH log R_r (μ = 1). It is averaged over the benchmark's adults, weighted by π₁π₂ (the logit's marginal density); dividing by σν (0.25) gives the first-order change in the share living in the suburb.
- Code: `housing/housing_counterfactual.jl`, `.sh`. Outputs: `runs/exp-housing-ek-cf/<case>/<scenario>/`; full tables in `<case>/table.md` and `summary.md`.

## ek (Cobb–Douglas, aH 0.258, rent gap 0.037, rent fund)

Each A, B, C cell gives the level and, in brackets, the change from the benchmark. Shares of adults and of pupils coincide (no fertility shock).

| outcome | benchmark | A given rents | B fixed stocks | C elastic stocks |
|---|---:|---:|---:|---:|
| R₁; R₂ | 1; 1.0382 | 1; 1.0382 | 1.0645; 1.1176 | 1.0191; 1.0607 |
| log(R₂/R₁) | 0.0374 | 0.0374 (0) | 0.0487 (+0.0112) | 0.0400 (+0.0026) |
| Δ log stocks H₁; H₂ | — | +0.053; +0.081 | 0; 0 | +0.036; +0.058 |
| D (per unit of tax base) | 0.2879 | 0.2875 | 0.2875 | 0.2875 |
| t₂ (t₁) | 0.0171 (0.0163) | 0.0216 (0.0153) | 0.0216 (0.0153) | 0.0216 (0.0153) |
| Δ log mean teacher pay, suburb; city | — | +0.163; −0.023 | +0.163; −0.023 | +0.163; −0.023 |
| suburban share of adults (= pupils) | 0.5930 | 0.5803 (−0.0127) | 0.5763 (−0.0167) | 0.5794 (−0.0136) |
| enrollment gap `gap_pupils` | 0.3764 | 0.3240 | 0.3076 | 0.3203 |
| Δ log Q₁; Δ log Q₂ | — | −0.021; +0.123 | −0.020; +0.123 | −0.021; +0.123 |
| `gap_logQ` | 0.0149 | 0.1592 | 0.1588 | 0.1591 |
| `gap_teachers_pp` | 0.0234 | 0.2210 | 0.2203 | 0.2209 |
| teachers' mean log h: gap (Δ city; Δ suburb) | 0.0104 | 0.1606 (−0.039; +0.111) | 0.1604 | 0.1605 |
| SEDA score-level gap `score_gap` | 0.0605 | 0.6700 | 0.6685 | 0.6696 |
| median earnings gap `gap_income` | −0.0102 | 0.0906 | 0.0913 | 0.0908 |
| city share by parental income, T1; T3 | 0.4026; 0.4134 | 0.4720; 0.3882 | 0.4764; 0.3918 | 0.4730; 0.3890 |
| `city_share_gradient` (income); by own z | +0.0108; +0.0026 | −0.0838; −0.0054 | −0.0847; −0.0055 | −0.0840; −0.0054 |
| child-poverty gap | 0.0024 | −0.0649 | −0.0651 | −0.0649 |
| Δ(v₂ − v₁) [ΔΛ; μ Δlog C; rent] | — | −0.0086 [+0.0183; −0.0268; 0] | −0.0115 [same; same; −0.0029] | −0.0092 [same; same; −0.0007] |
| Δ(v₂ − v₁): teachers; others | — | +0.123; −0.0105 | +0.120; −0.0134 | +0.122; −0.0112 |
| first-order Δ adult share, Σω Δv/(σν Σ mass) | — | −0.0053 | −0.0071 | −0.0057 |
| surviving share of A's adult response | — | 1 | 1.32 | 1.07 |
| rent term / A's Δ(v₂ − v₁) | — | — | +0.34 (adds to it) | +0.08 |
| iterations; last error; max abs log(H/stock); fund residual | 15 (cold) | 9; 8.1e-7; 0; 1.3e-7 | 13; 3.4e-7; 3.0e-8; 3e-10 | 10; 9.2e-7; 5.0e-7; 3.3e-8 |

## ek_abs (same with absentee owners, D = 0)

| outcome | benchmark | A | B | C |
|---|---:|---:|---:|---:|
| R₁; R₂ | 1; 1.0382 | 1; 1.0382 | 1.0668; 1.1153 | 1.0204; 1.0597 |
| log(R₂/R₁): level; change in A, B, C | 0.0374 | 0 | +0.0071 | +0.0004 |
| Δ log stocks H₁; H₂ | — | +0.059; +0.076 | 0; 0 | +0.039; +0.055 |
| t₂ | 0.0171 | 0.0216 | 0.0216 | 0.0216 |
| suburban share of adults (= pupils) | 0.5930 | 0.5781 (−0.0149) | 0.5756 (−0.0174) | 0.5780 (−0.0151) |
| `gap_pupils`; `gap_logQ`; `gap_teachers_pp` | 0.376; 0.015; 0.023 | 0.315; 0.159; 0.221 | 0.305; 0.159; 0.220 | 0.314; 0.159; 0.221 |
| teachers' mean log h gap; `score_gap` | 0.010; 0.061 | 0.160; 0.669 | 0.160; 0.668 | 0.160; 0.669 |
| `gap_income`; `city_share_gradient`; poverty gap | −0.010; +0.011; 0.002 | 0.091; −0.084; −0.065 | 0.092; −0.085; −0.065 | 0.091; −0.084; −0.065 |
| Δ(v₂ − v₁) [ΔΛ; μ Δlog C; rent] | — | −0.0102 [+0.0182; −0.0284; 0] | −0.0120 [rent −0.0018] | −0.0103 [rent −0.0001] |
| surviving share; rent term / A's Δ(v₂ − v₁) | — | 1; — | 1.17; +0.18 | 1.01; +0.01 |
| iterations; last error; max abs log(H/stock) | 15 | 10; 4.0e-7; 0 | 11; 5.1e-7; 1.1e-7 | 12; 3.9e-7; 3.2e-8 |

## Stone–Geary cases (run after the fits were final)

Jobs 8788900 (`sg`: benchmark, A, B, C and the amenity check), 8788901 (`sg_abs`), 8788902 (`sgS_g114`), submitted with `CF_CASE=<case>` (options read from each fit's report.txt). Each benchmark re-solve matches the fit's `moments.toml` exactly (186 keys, max |Δ| = 0). Full tables: `runs/exp-housing-ek-cf/<case>/table.md`.

| outcome | sg: benchmark | A | B | C | sg_abs: A | B | C | sgS_g114: A | B | C |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Δ log R₁; Δ log R₂ | — | 0; 0 | +0.080; +0.075 | +0.019; +0.014 | 0; 0 | +0.085; +0.072 | +0.022; +0.014 | 0; 0 | +0.081; +0.071 | +0.019; +0.012 |
| Δ log(R₂/R₁) | — | 0 | −0.0050 | −0.0046 | 0 | −0.0128 | −0.0086 | 0 | −0.0105 | −0.0069 |
| D | 0.2881 | 0.2798 | 0.2875 | 0.2814 | 0 | 0 | 0 | 0.2774 | 0.2842 | 0.2787 |
| t₂ | 0.0230 | 0.0302 | 0.0301 | 0.0302 | 0.0301 | 0.0301 | 0.0301 | 0.0399 | 0.0400 | 0.0399 |
| Δ suburban share of adults | — (0.5930) | −0.0212 | −0.0199 | −0.0195 | −0.0249 | −0.0207 | −0.0217 | −0.0251 | −0.0219 | −0.0224 |
| `gap_logQ` | 0.0136 | 0.2210 | 0.2229 | 0.2218 | 0.2202 | 0.2225 | 0.2213 | 0.2362 | 0.2370 | 0.2363 |
| `gap_teachers_pp` | 0.0209 | 0.3028 | 0.3064 | 0.3044 | 0.3016 | 0.3062 | 0.3040 | 0.3252 | 0.3262 | 0.3255 |
| `score_gap` | 0.0568 | 0.8910 | 0.8973 | 0.8934 | 0.8885 | 0.8957 | 0.8919 | 0.9409 | 0.9432 | 0.9408 |
| `gap_income` | −0.0051 | 0.1410 | 0.1415 | 0.1407 | 0.1410 | 0.1409 | 0.1402 | 0.1649 | 0.1634 | 0.1636 |
| `city_share_gradient` (income) | +0.0059 | −0.1366 | −0.1374 | −0.1361 | −0.1370 | −0.1368 | −0.1359 | −0.1637 | −0.1624 | −0.1620 |
| child-poverty gap | −0.0011 | −0.1029 | −0.1038 | −0.1029 | −0.1025 | −0.1032 | −0.1024 | −0.1202 | −0.1201 | −0.1196 |
| Δ(v₂ − v₁) | — | −0.0143 | −0.0135 | −0.0131 | −0.0169 | −0.0141 | −0.0146 | −0.0178 | −0.0156 | −0.0159 |
| of which rent term; floor cost | — | 0; 0 | +0.0009; −0.0008 | +0.0008; +0.0003 | 0; 0 | +0.0023; +0.0002 | +0.0015; +0.0007 | 0; 0 | +0.0019; −0.0011 | +0.0012; +0.0004 |
| surviving share of A's adult response | — | 1 | 0.94 | 0.92 | 1 | 0.83 | 0.87 | 1 | 0.87 | 0.89 |

The benchmarks of `sg_abs` and `sgS_g114` are in their tables (`sgS_g114`: `gap_income` +0.0054, gradient −0.0052, `score_gap` 0.0706, t₂ 0.0305). Mass without a feasible location is 0 in every solve, and the mass at the consumption floor is below 1e−50.

Amenity check at `sg` (B₂ + 0.05): suburban adult share +0.0662 (A), +0.0181 (B; log(R₂/R₁) +0.120), +0.0416 (C; +0.062). Surviving shares 0.27 and 0.63, against 0.41 and 0.69 under Cobb–Douglas: the floor's rent cost adds to the rent term, so capitalization is stronger (0.74 and 0.38 of the given-rents Δ(v₂ − v₁)).

## Checks (ek)

- Linearity (B, κ₂ × 1.05 against × 1.10; log 1.05/log 1.10 = 0.512): suburban adult share 0.53, t₂ 0.48, `gap_logQ` 0.50, `gap_teachers_pp` 0.50, `gap_income` 0.51, Δ(v₂ − v₁) 0.53; the relative rent 0.43 (+0.0049 against +0.0112), convex.
- Demand shock B₂ + 0.05: suburban adult share +0.0668 (A), +0.0276 (B; log(R₂/R₁) +0.1155), +0.0463 (C; +0.0613). Surviving shares 0.41 and 0.69; the rent term offsets 0.60 (B) and 0.32 (C) of the +0.050 given-rents Δ(v₂ − v₁). These match the housing tests (README). First-order share +0.031 against +0.067 solved.
- `verify_solution` flags the smooth_log barrier at about 1,000 massless (node, destination) cells in every solve, as at the benchmark (1,013 cells, `n_binding`). The floor and infeasible mass is below 1e-24 everywhere; taxes are interior; (e, s) residuals are at most 1e-10.

## Reading

1. **At given rents the raise pushes residents out of the suburb.** Funding it raises t₂ by 0.45 points. Teachers value the suburb more (+0.12 utils), but they are 1.5% of marginal adults. For everyone else the tax outweighs better schooling for their children: ΔΛ +0.018 against μ Δlog C −0.028. The suburban share falls by 1.3 points (1.5 with absentee owners). That is 2.4 times the first-order effect at the benchmark's birth distribution, because children are schooled where their parents live, so the shift compounds across generations.
2. **Schools: a large teacher-market effect, almost untouched by housing.** The raise draws more teachers, and more able ones, into suburban schools. The teacher-per-pupil gap rises by 0.20, teachers' log h gap by 0.15, Δ log Q by 0.144 and the score gap by 0.61. A, B and C differ by at most 0.0015 in each.
3. **Rents rise in both places with fixed stocks.** Better suburban schools raise the human capital of children raised there. Mean consumption rises 7%, so housing demand rises everywhere: R₁ +6.3%, R₂ +7.4%. The suburb's relative rent still rises (+0.011 with the fund, +0.007 with absentee owners), despite fewer residents, because its residents' incomes rise more. Elastic supply absorbs most of this (+0.003 and +0.0004).
4. **So rents amplify the outflow instead of absorbing an inflow.** The rent term adds 34% (B) and 8% (C) to the given-rents fall in Δ(v₂ − v₁) under the fund. The suburban share response is 1.32× and 1.07× its given-rents value. With absentee owners the amplification is 1.17× and 1.01×.
5. **Sorting moves toward the data, through schooling rather than through rents.** The parental-income gradient of the city share goes from +0.011 to −0.084 (data −0.187 in the ACS within CZs, the scored concept; −0.295 in the NLSY79) and the earnings gap from −0.010 to +0.091. The ability gradient barely moves (−0.008): higher-income families cluster in the suburb because suburban-raised adults earn more, not because the able sort. A, B and C give the same answer within 0.001.
6. **Under Stone–Geary the responses are larger and rents dampen the outflow.** The floor fits need higher teacher pay, so the raise is a larger budget item: t₂ rises by 0.72 points (0.45 under Cobb–Douglas) and the suburban share falls by 2.1 points at given rents. The school and sorting responses are about 40% larger: the score gap rises by 0.83 and the earnings gap reaches +0.141 (data +0.112). With fixed stocks both rents still rise 7–8%, but the suburb's relative rent now falls (−0.005 with the fund, −0.013 with absentee owners), so 6–17% of the outflow is undone instead of 17–32% being added. The supply assumption again changes no school or sorting outcome by more than 0.008.
7. **These are comparisons of steady states.** The large school responses build up over generations of children schooled where their parents live; they are not impact effects.
