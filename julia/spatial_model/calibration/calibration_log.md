# Spatial calibration log

[Overview](README.md) · [Calibration tables](spatial_calibration.md) · [Saved evidence](runs/README.md) · [Run instructions](slurm/README.md)

## Guide to the log

| Question | Section |
| --- | --- |
| How well does the baseline fit? | [September estimates and numerical checks](#exactly-identified-fit-2026-09-29-the-baseline) · [Known issues](#known-issues-at-the-current-fit) |
| Where do the numbers come from? | [1. External inputs and first stage](#1-external-inputs) · [2. Targets and validation](#2-internal-calibration) · [3. Evidence and model counterparts](#3-mapping-evidence-to-model-objects) |
| What changed across specifications? | [4. Estimation and experiments by date](#4-estimation-and-sensitivity) · [Table 5 sensitivity panel](#table-5-sensitivity-panel) |
| Which decisions still apply? | [Baseline and scope](#baseline-and-scope) · [5. Decisions and plans](#5-to-do) · [Outstanding work](#outstanding-work) |

## Baseline and scope

**Current mechanism adoption scope (2026-10-19).** Only six additional mechanisms are eligible for adoption: residence/workplace separation with commuting, local housing costs, fertility/parenthood shocks, education-based teacher salary schedules, teacher education/licensure requirements, and peer effects. The first-pass 2026-09-29 exact calibration remains the baseline. This narrows the earlier development plans; it adopts no extension, parameterization or fitted candidate. All other added mechanisms remain outside the current adoption scope. [Decision and rationale](#mechanism-adoption-scope-2026-10-19).

**Baseline policy (2026-10-18).** Keep the first-pass standard calibration as the baseline until the authors decide otherwise: the exactly identified 2026-09-29 fit in [`runs/exact-polish-base/`](runs/exact-polish-base/), recorded in the first-pass commit `d88afb4` (2026-09-30). Preserve its specification, fitted parameters, inputs, targets and untargeted validation outcomes. Alternative fits and development-candidate selections remain experimental. Passing acceptance criteria or improving a score is evidence for review, not permission to replace the baseline. A change requires convincing evidence and an explicit decision by the authors; this instruction takes precedence over earlier development plans and adoption language in this log.

**Model spec restored (2026-10-18).** [`spatial_teachers_model_eps0.md`](../../../notes/spatial_teachers_model_eps0.md) is restored byte-for-byte from `d88afb4`; its content is identical to `c87c113` (2026-07-28) and the September 28 calibration-infrastructure commit `bc080f7`. Keep this spec unchanged until model changes are supported with confidence and explicitly approved by the authors. Record experiments in calibration or separate experimental notes. The four pre-edit documentation files, including the spec's uncommitted October additions, are preserved and hash-verified in `runs/_code/baseline-policy-20261018/`. Existing code, fitted results and run directories are unchanged; no model jobs were launched.

The [solver correction](#4-estimation-and-sensitivity) supersedes earlier equilibrium results and leaves the first stage unchanged. The [dated summaries](#historical-round-summaries) preserve how the team interpreted the experiments at the time.

## Known issues at the current fit

| Issue | Evidence and implication |
|---|---|
| Household sorting | Earnings gap −0.010 versus 0.112; score gap 0.061 versus 0.289 SD; poverty +0.2 versus −8.9 pp. Tested parameter and weighting changes do not resolve these misses. C4′ reaches only 0.034, 0.082 and −2.3 pp. The own-AFQT sorting miss replicates in NLSY97 (2026-10-05). Local peer effects in school quality add no sorting (2026-10-07). Persistence does not help either: raising ρz to 0.90 moves V6a by −0.004, because school quality is worth only ≈0.002 utils to parents against σν = 0.25. A BA-graded suburban amenity reaches V6a only by also moving teachers (2026-10-15). With the non-pecuniary staffing closure R it reaches V6a, V6z and poverty with staffing matched (S1·R·E, $S_{1015}$ 105). But it does so as a weakly identified reduced form, with ζ_BA ≈ 1.4 utils. It overshoots earnings and scores, puts teachers' residences in the suburb at five times the data gap, and fails the Nz = 9 grid check (2026-10-15b). Income-graded sorting (Y) with a staffing closure matches V6a (targeted) and most of V3, and overshoots V1 by about 3 SE. V6z still misses by about 5 SE. V4 misses by 2.3–4.7 SE at ρ = 1 and by 5.3 SE in the selection (P·TB·Y·D0·ρ), where ρ = 0.3 trades V4 for growth. Within race (the R bound), the ρ = 0.3 fits come close on V4 and V6z (selection +0.7 and +1.3 SE), while V1 and V6a overshoot (+8.8 and −5.5 SE, the latter by construction). At ρ = 1 the closure fits instead overshoot V4 and growth by up to 5 and 7 SE (2026-10-16). Stronger peer effects, and peer inputs of total ability or adults' human capital, amplify or create school-quality gaps but not ability sorting. The totals sort income only at magnitudes whose score, growth and staffing gaps miss by 6–50 SE (2026-10-25). |
| Teacher allocation | Salary fit implies FTE/pupil +0.023 versus −0.018 and SEDA growth 0.012 versus 0.003 SD/grade. With a residence/workplace split and positively selected teachers (C4′): +0.020 and 0.013. The split's staffing-ratio response to suburban pay is ≈31. Audited on 2026-10-15: C4′'s workplace nest is hypersensitive, with a small-district elasticity ≈68 against 1.4–3.7 in the literature. The repair S1 (ρw = 1 plus a commuting friction) gives a full-GE own-location elasticity of 1.6. With realistic supply, however, a salary-matched δκ over-staffs the suburb (FTE +0.064), and an FTE-matched δκ cuts suburban pay (−0.040) and removes the suburb's school-quality edge. The model lacks a demand side or position rationing ([§4](#model-experiments-2026-10-15)). A non-pecuniary workplace taste $b_T$ (closure R) matches FTE and salary together. On its own, like SC, it removes the suburb's school-quality edge (2026-10-15b). With Y, teacher quality follows teachers' own predicted income. At a fixed workplace, the selected candidate's teacher pay contrast by residence is 3.4× the PUMS (0.073 versus 0.021), although growth is matched with CFR's ρ = 0.3 (2026-10-16). |
| Teacher education and selection | Baseline: schooling ratio 0.76 versus 1.18; teacher pay well below market pay; teachers' ability −0.29 SD versus +0.61. The college choice with licensure (M3) gives 1.14, premia −0.10/+0.01 versus +0.06/+0.09, and ability +0.55 SD (−0.29 versus BA non-teachers, data −0.33), without a schooling floor or teacher utility costs. Still missed: MA premium 0.07 versus 0.16; non-BA teachers' schooling 0.37 versus 0.52. The regular Roy model ($\gamma=1$) brings baseline teacher pay to market pay (premia −0.09/+0.01) but removes selection (0.00 SD) and raises teachers' 90/10 to 3.75 versus 2.77. Under M3 it overpays teachers (+0.25/+0.37) (2026-10-07). Without college, the simple teacher block TB (schooling requirement plus ability-graded cost) matches both premia and teachers' latent z (+0.61 SD), all three of them TB's targets (2026-10-16). |
| Occupational wages | Cell wage levels and dispersion are missed. The market gender log-wage gap is 0.30 versus 0.10, and 0.36 under M3. In the 2026-10-16 selection (TB, no college) it is 0.39, with a cell-wage correlation of 0.11. |
| Family inputs and participation | Latent sibling correlation 0.33 versus 0.606; non-teaching participation is independent of inherited ability, unlike the data. Parents finance none of their children's investment. A family component shared by siblings would fix the sibling check, but it would not create sorting (2026-10-15 persistence test). |
| Measurement and inference | ACS/NLSY samples differ; public mobility data cannot isolate within-MSA moves; BFM score units use an assumed ICC; poverty uses a provisional threshold. Teacher payroll is 2.5% of model market income (4.5% under M3), versus ≈1.6% in the data; the comparator is not like-for-like (age and income definitions). Full calibration bootstrap and literature transport uncertainty remain open. |

The [model](../spatial_continuous.jl) ([writeup](../../../notes/spatial_teachers_model_eps0.md)) represents city and suburb within a CZ. Spatial gaps are enrollment-weighted within-CZ contrasts, suburb minus city, in logs unless stated otherwise. District inputs are from 2018, SEDA pools 2009–19, and occupations use ACS 2009–13. Revenue and SES partitions are robustness checks. In the baseline, residence, workplace and school are bundled; housing and teacher effort are omitted, and home production is taxed.

Code: `spatial_calibrate.jl` (inputs and targets), `spatial_first_stage.jl` (Table 2), `spatial_moments.jl` (counterparts), `spatial_estimate.jl` (search), `spatial_diagnose.jl` (polish, Jacobian and checks), `spatial_cli.jl` (options); batch scripts in `slurm/`.

## 1. External inputs

### Table 1: Fixed inputs

Asterisks mark provisional values not yet rebuilt from the 2018 sample.

| Parameter | Value | Basis | Source |
|---|---|---|---|
| Ability elasticity $\alpha$ | 1 | Normalization; only $\alpha\sigma_\epsilon$, $\alpha s_z$ identified | — |
| Population $M$, amenity $B_1$, home-production productivity $A_{HP}$ | 2, 0, 1 | Normalizations | — |
| Consumption weight $\mu$ | 1 | Normalization (below) | — |
| Goods-investment elasticity $\eta$ | 0.080 | $(S-t)/(1-t)$, $S=0.102$, $t\approx0.023$ | [NCES 605.20](https://nces.ed.gov/programs/digest/d21/tables/dt21_605.20.asp); [PWT 11](https://fred.stlouisfed.org/series/LABSHPUSA156NRUG); [NCES 211.60](https://nces.ed.gov/programs/digest/d18/tables/dt18_211.60.asp), [236.20](https://nces.ed.gov/programs/digest/d20/tables/dt20_236.20.asp) |
| Time-investment elasticity $\phi$ | 1.0584 | Non-teacher time share $s_O=13.64/25=0.5457$ at the reference $\Xi$ | ACS 2009–13 (`Mincer_YrsSchool.xlsx`); HHJK (2019) mapping |
| Class-size curvature $\sigma$ | 0.56* | Class-size wage effect | [FOO (2013)](https://pure.uva.nl/ws/files/1912854/124460_394782.pdf#page=26) |
| Location taste scale $\sigma_\nu/\mu$ | 0.25* | Literature | [Eckert–Kleineberg (2024)](https://www.fpeckert.me/papers/ek_2024.pdf#page=17) |
| Warm-glow curvature $\psi$ | 0 | Linear warm glow | — |
| Earnings–achievement bridge $\chi$ | 0.113 | $\log 1.12$; converts school-driven score changes only, not $s_z$ (section 3) | [CFR (2014b)](https://opportunityinsights.org/wp-content/uploads/2018/03/teachers2.pdf) |
| School years of exposure $K$ | 12 | Grades 1–12, equal per-year exposure | Model timing |

**Goods investment.** Spending over labor income is $S=\eta(1-t)+t$, where $t$ funds teacher payroll, so $\eta=(S-t)/(1-t)$. For 2018, $S=0.060/0.591=0.102$ and $t\approx0.023$ (3.2 million FTE teachers at \$60,483, benefits at 0.43 of salary, against GDP of \$20.66 trillion), giving $\eta=0.0807$ (`eta_2018`). Using gross $S$ would count teacher pay twice. Counting all instructional staff instead gives $\eta=0.073$. Model tax rates also include home-production output in the base, so they are not directly comparable to the market-income payroll share.

**Time investment.** With zero goods moving costs, $s_O=\mu\phi/(\mu\phi+1-\eta)$ and $s_T=\mu\phi\gamma/(\mu\phi\gamma+1-\gamma\eta)$, which depend only on $\mu\phi$. Location choice and WTP depend only on ratios to $\mu$, and $\bar\kappa$ absorbs its remaining role, so $\mu=1$ and $\phi$ matches non-teachers' schooling ($s=$ years/25). With $r_m>0$, evaluate at the reference $\Xi$.

**Schooling (T2).** From `data/Mincer_YrsSchool.xlsx` (sheet `years_of_school`, 2013 column: ACS 2009–13, ages 25–34, years capped at 9–17), averaged over occupation-by-gender cells with the Table 2 counts: non-teachers, home production included, 13.64 years (men 13.44, women 13.84) and K–12 teachers 16.04 (both genders), so $s_O=0.5457$ and $s_T/s_O=1.176$. The $\Xi=0$ formula gives $\phi=1.105$; the goods moving cost raises time shares through $\Xi$, and `calibrate_phi` sets $\phi=1.0584$ so that non-teachers' mean $s_O$ at the reference solution is 0.5457 (C̄, h̄ iterated jointly). The ACS microdata pull (T4) cross-checks the workbook.

**Known miss.** A common $\phi$ with $\gamma<1$ gives teachers less schooling: $s_T/s_O=0.76$ at the baseline versus 1.18 in the data. The implied leisure advantage lets the model match teaching shares at low pay. Non-teacher schooling is close to target ($s_O=0.550$ versus 0.546).

**Exposure.** Per-year evidence pins $\sigma/K$ and $\beta/K$, while $\beta/\sigma$ is free of $K$, so $K$ sets how much schools matter. $K=5$ (SEDA's tested grades) is a sensitivity case.

**Location tastes.** Without housing, effective dispersion is roughly $\sigma_\nu/\mu$ plus housing share over supply elasticity ($\approx0.45$), so 0.25 likely overstates population responses; sensitivity extends to 0.50.

**Units.** Moving costs and warm glow use the fixed reference in `spatial_reference.toml`: $\bar C=0.044114$, $\bar h=0.095780$, set after the 2026-09-29 solver correction and schooling calibration. Keep these fixed across comparative statics; rebuilding the reference requires a consistent external block and $\phi$.

### Table 2: Occupations and ability, estimated outside the equilibrium

Targets come from the ACS 2009–13 sample in `data/LaborMarketData/wages_occ_shares_v2.xlsx`: ages 25–34 with at least one year of high school, military and unemployed dropped. Home production is out of the labor force or under 15 hours a week; 15–29 hours are split equally between home production and the reported occupation. Wages are hourly, for workers employed at least 48 weeks/year and 30 hours/week, with annual wage-and-salary plus business/farm income of at least \$1,000 in 2010 dollars (workbook `readme`, cells A3:B3). No percentile trimming is specified in the workbook. The model has 21 occupations: the file's 19 market occupations, home production and K–12 teaching (postsecondary and other teachers are market occupations).

| Parameter | Target | Value | Estimate (T2b) | Source |
|---|---|---|---|---|
| Relative productivities $A_i/A_{HP}$, 19 market occupations | Men's shares over the 20 non-teaching occupations | `moments_shares` | $\log A_i/A_{HP}\in[-1.53,-0.33]$ | ACS 2009–13 |
| Relative female wedges $\tau^\omega_{i,f}$, 19 free | Women's shares over the 20 non-teaching occupations | `moments_shares` | $\log r_i\in[-1.58,0.44]$ | ACS 2009–13 |
| Ability dispersion $\sigma_\epsilon$ | Weighted within-occupation 90/10 of hourly wages, non-teachers | 3.74 | 0.786 (Nz = 5) | ACS 2009–13 |
| Ability persistence $\rho_z$ | Mother–child correlation of latent test scores (net of the $Q_l$ channel) | 0.577 (SE 0.014); 0.53–0.63 across samples | 0.577 | NLSY79 AFQT, CNLSY PIAT/PPVT |
| Stationary dispersion $s_z$ | Slope of log wage on standardized latent AFQT, $\approx s_z/(1-\eta)$ | 0.213 (SE 0.008) | 0.196 (SE 0.007) | NLSY79; NLSY97 0.199 |
| *Check only* | Occupation-specific 90/10s | `90_10_hr_wages_weighted` | Missed (below) | ACS 2009–13 |
| *Check only* | Mean log wages by occupation, and teachers' | ACS 2009–13 PUMS (`acs_occupations.py`) | Missed (§4, *Mean wages*) | ACS 2009–13 |
| *Check only* | Mother–child and sibling correlations: earnings 0.135 and 0.281; latent scores 0.606 (siblings) | `nlsy_ability.md` | $\rho_z^2=0.33$ (siblings) | NLSY79, CNLSY |

Forty-one parameters, forty-one moments. No education wedges and no wage wedges for men or teaching. The levels of $A_i$ and of the female outside option relative to teaching are internal (Table 3).

**Ability block.** The first stage fixes $Q_l,t_l$ and ignores teaching selection consistently in shares and wage distributions. Non-teacher log wages are $b[\alpha\log z+\log(\Theta_{i,g}\epsilon_i^\alpha)]$ plus a constant, with $b=1/(1-\eta)$. Latent mother–child correlation pins $\rho_z=0.577$; the latent wage slope pins $s_z=0.21266(1-\eta)/\alpha=0.1956$; the pooled wage 90/10 then pins $\sigma_\epsilon$. Scores measure $z$, not occupational shocks, separating the two dispersions. Composite reliabilities (0.92 mothers, 0.89 children) matter for observed-score checks. Read $\rho_z$ as reduced form, including assortative mating; the model has no spouses. The sibling correlation $\rho_z^2=0.33$ versus 0.606 remains a miss. Section 4 checks teaching selection and spatial variation in the full equilibrium.

**Ability grid.** Use the same Rouwenhorst grid in the first stage and equilibrium. It matches the variance and autocorrelation of $\log z$ exactly; quantiles still require convergence checks. Estimates of $\sigma_\epsilon$ are 0.7861, 0.7866 and 0.7867 at Nz = 5, 9 and 15, versus 0.7870 under continuous $z$. Nz = 5 stays within 0.1% of the continuous pooled 90/10; equilibrium grid checks are in section 4.

**Scale and $\chi$ (decided).** $s_z$ targets the NLSY latent-score/log-wage slope; $\chi$ converts school-driven achievement changes only. The score loading is $c=b s_z/\chi\approx1.88$. The [CNLSY replication](../../../data/spatial/estimates/nlsy_extensions.md) supports distinguishing the slopes: earnings at 28 relative to the mean rise 0.230 per observed score SD without lagged-score controls and 0.118 with lagged-score cubics and parental controls, close to CFR's conditional 12%. The alternative $b s_z=\chi$ implies $s_z=0.104$, about 13 SEs below the NLSY estimate, and is a sensitivity case. Neither association identifies the causal return to inherited ability.

**NLSY moments (T2a).** From `nlsy_ability.py`; rerun with 200 bootstrap draws (seed 20260928), clustered over NLSY79 households and NLSY97 persons, with no failed draws. Full results: [NLSY report](../../../data/spatial/estimates/nlsy_ability.md).

**Wage sample.** Both NLSY cohorts require 48 weeks/year, 30 hours/week and \$1,000 annual wage-and-salary income in 2010 dollars, with no percentile trimming. Deflate using the prior calendar year (the income reference year); year dummies absorb deflation in log-wage regressions. The NLSY79 slope is 0.213 on 37,870 person-years (7,219 people; 95% CI [0.200, 0.229]); 1/99 trimming gives 0.196 (SE 0.007). NLSY97 gives 0.199 (SE 0.009).

These are **ACS-matched cutoffs, not identical samples**. The ACS workbook includes business/farm income; the NLSY extracts contain wages and salary only. NLSY uses age at interview and prior-calendar-year income/hours/weeks, with weekly hours constructed as annual hours divided by weeks worked. Existing status and education filters also differ: NLSY79 excludes armed forces (ESR = 4) but does not drop current unemployment or missing ESR; NLSY97 has no military-status filter in this extract and retains missing highest grade. These differences remain explicit limitations of the comparison.

- *Persistence:* the latent mother–child correlation is 0.577. Sample choices move it more than sampling error (0.53 with cross-sectional mothers, 0.63 unweighted), so both variants go to Table 5. Sorting on $Q_l$ raises the score correlation, so expect $\rho_z$ at or somewhat below 0.58. The sibling ratio $\mathrm{cov}_{sib}/\mathrm{cov}_{pc}=1.05$ is a check only (siblings share inputs outside the model).
- *Scale:* the log-wage slope is 0.213 per latent SD (men 0.190, women 0.247), so $s_z\approx0.1955$ (SE 0.007); NLSY97, the ACS cohorts, gives 0.199, so vintage does not close the gap to $\chi$. The NLSY79 slope exceeds $\chi$ by 0.099 (SE 0.008).
- *Selection into work:* each observed composite SD raises full-year full-time wage work (including the real-income floor) by 0.08 and lowers working under 15 hours by 0.06 (0.08 for women). The model makes participation independent of $z$, so mothers' earnings are a selected measure.

**Pooled 90/10.** The target averages cell ratios with occupation-by-gender wage-sample weights (`occ_gender_weights`; home production has zero weight); build the model counterpart the same way. Age-residualized, it is 3.64.

**First-stage results (T2b).** `spatial_first_stage.jl` matches pooled 90/10 = 3.737 at $\hat\sigma_\epsilon=0.786$. Shares depend on $\log\Theta/(\alpha\sigma_\epsilon)$, so the inversion is solved once and rescaled. Roy selection is essential: an unselected-lognormal calculation gives only 0.431. Sensitivity estimates range from 0.766 (age-residualized 90/10) to 0.844 ($b s_z=\chi$). Full estimates and refits: [first-stage report](../../../data/spatial/estimates/first_stage.md).

**First-stage verification (2026-09-29).** The script reproduces the saved tables, workbook counts, 38 wage ratios and weights, and NLSY constants. Independent Python integration gives $\hat\sigma_\epsilon=0.786108$ versus 0.786107 in [first_stage.toml](../../../data/spatial/estimates/first_stage.toml), with shares agreeing to $4.4\times10^{-13}$. `EXTERNAL` uses four-decimal estimates. These checks validate the first stage; full-equilibrium consistency is reported separately.

*Cell 90/10s (check only) are missed.* Common $\sigma_\epsilon$ gives cell ratios [3.21, 4.15] versus [2.80, 6.59], with weighted correlation −0.19 across 38 cells. The model gives men/women 3.65/3.85 versus 3.82/3.63. Occupation-specific dispersion would need additional identification; matching the pooled target does not validate the cells.

**Why no equilibrium.** Among non-teaching alternatives, agents maximize $(1-\tau^\omega_{i,g})A_i\epsilon_i^\alpha$; $z$, $Q_l$ and spatial terms cancel. Conditional non-teaching shares therefore identify this Roy block when teaching selection is ignored. Small aggregate teaching shares do not guarantee small errors within occupations or wage tails; recheck after each substantive model change.

**Caveats.**

1. If $z$ alone gives a 90/10 above 3.74, $\sigma_\epsilon$ is at a corner. Fix $\eta$ first, since wages load on ability through $\alpha/(1-\eta)$.
2. Measurement error and transitory shocks in ACS wages bias $\sigma_\epsilon$ up given $s_z$.
3. Table 2 and the teaching margin use ACS 2009–13, against late-2010s spatial targets. Wage dispersion was rising (90/10 of 3.36 in 2000), and men's home-production share (22.9%, against 18.6% in 2000) reflects the recession, lowering market $A_i$ and the levels set against them, including $\bar\kappa$. T7 measures it: on 2016–19 the pooled 90/10 is 3.82 and $\hat\sigma_\epsilon$ 0.806, market $A_i$ rise 5% against home production, and the internal fit barely moves.
4. Mean wages and cell-level 90/10s are untargeted checks on a common $\sigma_\epsilon$.

## 2. Internal calibration

Write $\kappa_1=\bar\kappa$, $\kappa_2=\bar\kappa e^{\delta_\kappa}$, $B=(0,\Delta B)$, $m_{12}=m_{21}=r_m\bar C$ and $1-\tau^\omega_{i,f}=\omega_f r_i$. The pay level enters as $\bar\kappa=\tilde\kappa\,\bar h^{1-\gamma}$, so a teacher with the reference human capital $\bar h$ earns $\tilde\kappa\bar h$ in the city at any $\gamma$; without this normalization the admissible $\bar\kappa$ shifts with $\gamma$ (since $h<1$), a diagonal valley for the search. Fit all parameters jointly; each row names the main source of identification. District moments are from [spatial_moments.md](../../../data/spatial/estimates/spatial_moments.md).

### Table 3: Internal parameters and targets

| Parameter | Target | Value | Source |
|---|---|---|---|
| ***Teaching margin*** | | | |
| Teacher pay scale $\tilde\kappa$ | Male teaching share | 1.9% | ACS 2009–13 |
| Female outside-option level $\omega_f$ | Female teaching share | 6.0% | ACS 2009–13 |
| Teacher wage curvature $\gamma$ | Teachers' 90/10 of hourly wages | 2.77 | ACS 2009–13 |
| ***Spatial block*** | | | |
| Spatial pay gap $\delta_\kappa$ | Adjusted salary log gap | 0.0086 (SE 0.0092) | District, 188 CZs (audited) |
| Amenity gap $\Delta B$ | Enrollment log gap | 0.3764 (SE 0.1154) | District, 188 CZs |
| Teacher spillover $\beta$ | Earnings at 28 per teacher-quality SD-year | 1.34% (SE 0.41 pp) | CFR (2014b), Table 3 col. 2 |
| Altruism $\lambda$ | WTP per SD of school-average scores, share of consumption | 0.595% (SE 0.224%): \$19.70 (SE \$7.40) over \$3,309/month | BFM (2007), Table 7; CE 1990–91 |
| Goods moving cost $r_m=m/\bar C$ | City↔suburb move rate, ages 14–16 to 25–34 | 0.216 (SE 0.011; scale 0.05) | NLSY79 |

Eight parameters, eight moments: scales affect the search, not the exact fit. FTE/pupil was the first fit's ninth target and is now validation; `--activate gap_teachers_pp` restores it. Earnings barely respond to $r_m$, so mobility identifies moving costs and earnings remain validation; `--activate gap_income` adds them to the criterion.

**Target definitions.**

- **Teaching shares:** K–12 teachers over all 25–34-year-olds of each gender, home production included in the denominator (Table 2 sample). Scale: 10% of the value.
- **Teacher 90/10:** wage-sample-weighted average of men's (2.597) and women's (2.830) ratios (weights 0.2444 and 0.7556, the K–12 wage-sample counts 12,118 and 37,465), 2.773. The model counterpart pools teachers across locations by gender (pre-tax $(1-\tau^\omega_{T,g})\kappa_{l'}h_T^\gamma$) and averages the two ratios with the same weights (`teacher_wage_stats`). Scale: 5% of the value.
- **District scales (T5):** whole-CZ bootstrap SEs, B = 1999, seed 20260929, holding the screen, partition and filters fixed ([bootstrap report](../../../data/spatial/estimates/district_bootstrap.md), `district_bootstrap.py`). They are 1.2–1.8 times the old SD/√n placeholders: the pupil weights leave about 42 effective CZs of 188 (the top 5 carry 26%). Target draws are correlated (pupils–income 0.53, salary–income 0.32, FTE–pupils −0.26), which the diagonal weighting ignores. The 2018 district moments were rebuilt on this machine from fresh downloads and reproduce the tracked `spatial_moments.json` exactly (68 non-trend estimates; the trends need earlier years).
- **Salary gap:** CWIFT-adjusted; matches $\Delta\log[\kappa_l\,\mathbb E(h_T^\gamma\mid T,l)]$, which includes teacher composition. Prefer standardized schedules where available. Audit ([district audit](../../../data/spatial/estimates/district_audit.md)): the published 0.0162 covers 176 CZs, losing New York (F-33 files the city under one agency) and every CZ in Illinois, New Mexico and Alaska (zero-coded teacher-salary fields), and counts pre-K teachers in the FTE denominator while their pay is mostly outside the four F-33 teacher-salary fields (within-CZ elasticity of pay per FTE to the pre-K share −0.73, SE 0.28). The target fills the zero-coded wage bills with 0.881 × instruction salaries, treats New York City as one district and divides by K–12 FTE: 0.0086 (SE 0.0092) on 188 CZs; the published value is a Table 5 case. The sign comes from the CWIFT deflator alone (undeflated 0.0003); across trimming, deflator and sample variants the gap runs from 0.004 to 0.026, so read it as small and imprecise.
- **Enrollment:** equals the population-share gap with equal cohorts.
- **WTP:** BFM's \$19.70 is monthly housing user cost (rent; house value/264.1 for owners), 1990 Census, mean over all households, per SD of school-average 1992–93 CLAS grade-4 scores (Table 7 panel B col. 4; also Table 8 row 1). Over mean monthly consumption in the San Francisco area (CE 1990–91, \$39,707 a year) it is 0.595% (SE 0.224%); US (\$2,365) and West (\$2,705) denominators give 0.833% and 0.728% (Table 5). One school-average SD is $\sqrt{\mathrm{ICC}}\approx0.45$ student SDs (grade-4 ICCs near 0.2; range 0.41–0.49; BFM report no student-level SD), `Measurement().wtp_score_sd`. Parents: BFM's Table 8 puts households with children \$7.41 (SE 3.58) above the mean, about \$24.6 (a Table 5 case). Sources and arithmetic: [literature targets](../../../data/spatial/estimates/literature_targets.md).
- **CFR:** Table 3 col. 2, \$285.55 (SE 87.64) on mean earnings \$21,256 at 28, 0.01334 (SE 0.00407) in logs, with CFR's SE as the scale. Col. 1 (1.65%, SE 0.43 pp) is a Table 5 case.
- **Income:** the model counterpart is the gap in log median pre-tax earnings of market workers, teachers included and home producers excluded (`income = :log_median_market`); the model has no hours margin, so the data counterpart is full-time year-round earnings. It is the log of each location's median over its pooled ACS 2014–18 earnings distribution (B20005 bins summed over the location's districts, linear interpolation within bins, which reproduces published district medians to a mean log error of 0.008): 0.1122 (SE 0.0168). No school-district table cuts earnings by age, so this is all workers 16+. The household-income proxy it replaces (0.2708) is twice every earnings-based gap: all earners 0.1435, men 0.194, women 0.091, the mean of district log medians 0.158; household income is 0.249 even for householders 25–44, so the wedge is households versus individuals, not age. Both are Table 5 cases. The gap does not identify $r_m$ (§4, *First internal fit*), so it is validation.
- **FTE per pupil:** matches teacher headcount per student $n_l/S_l$. K–12 teachers per K–12 pupil (pre-K teachers and pupils removed, consistent with the salary gap): −0.0177 (SE 0.0131), against −0.0122 with pre-K. The sign is carried by the largest CZs (unweighted CZ mean −0.048). Validation (Table 4): it was the one overidentifying moment, and no parameter vector found matches it together with the salary gap (§4, *Exactly identified fit*).
- **Move rate:** share of youths living in an MSA central city (suburb: in an MSA, outside the central city) at the 1979 interview, ages 14–16, who live in the other type in the rounds at 25–34, among those in an MSA at both ages; NLSY79, weighted, 1,498 persons, 0.216 (SE 0.011) (`nlsy_extensions.py`, [report](../../../data/spatial/estimates/nlsy_extensions.md)). Variants span 0.168 (adult years 1987–90) to 0.314 (NLSY97, whose origin and adult rounds straddle a change in MSA standards, an upper bound), hence the scale of 0.05. Cross-MSA moves cannot be separated in the public files. The model counterpart is the share of the young schooled in one location who live in the other, $\sum_l S_l(1-P_{ll})/\sum_l S_l$. By parental-income tercile the rate is flat (NLSY79 0.221, 0.226, 0.207; NLSY97 0.306, 0.318, 0.333), a check on $r_m$, which makes moving costlier for poorer children (`move_by_parent_income`).

### Table 4: Untargeted validation

| Outcome | Gap (data) | Model counterpart |
|---|---|---|
| Earnings gap (full-time year-round median) | 0.1122 (SE 0.0168) | Δ log median pre-tax earnings of market workers (`gap_income`, `income = :log_median_market`) |
| K–12 teacher FTE per K–12 pupil | −0.0177 (SE 0.0131) | Δ log teacher headcount per student, $n_l/S_l$ (`gap_teachers_pp`); a Table 3 target in the first fit |
| Child poverty | −8.88 pp (SE 0.90) | Share of children whose parent's pre-tax income (home production included) is below the economy-wide 18th percentile (`poverty_gap`; the line is provisional) |
| SEDA learning rate | 0.0031 SD/grade (SE 0.0030) | $\Delta\log Q/(\chi K(1-\eta))$ |
| SEDA score level | 0.2887 SD (SE 0.0327) | $\Delta\mathbb E[\log z+(g/K)c\log Q_l]$ at $g=5.5$ over the young, in cohort SDs of that signal (`score_gap`); composition plus $Q$, descriptive |
| Local revenue share | 0.4726 (SE 0.0206) | Diagnostic only |
| Move rate by parental-income tercile | NLSY79 0.221, 0.226, 0.207 (flat) | `move_by_parent_income` |

## 3. Mapping evidence to model objects

**Teacher quality (CFR).** With teacher headcount $n_l$ and student mass $S_l=M_l/2$,

$$
Q_l=\left[\frac{n_l}{S_l}\,\mathbb E(h_T^{\beta/\sigma}\mid T,l)\right]^\sigma .
$$

The efficient class-size allocation leaves no equilibrium variation in teacher value added, so match CFR with an auxiliary intervention: raise one teacher's log human capital by one SD for one year, holding class size and location fixed. For a non-teaching child,

$$
\Delta\log y'\simeq\frac{\beta\,s_{\log h_T}}{K(1-\eta)}\;\longrightarrow\;\log(1.013).
$$

This assumes one SD of teacher human capital equals one SD of causal effectiveness.

**Class size.** FOO (2013, Table V, col. 1) find log wages fall 0.0063 (SE 0.0033) per extra pupil over grades 4–6. With three years of exposure and mean class size 24.357,

$$
\sigma\simeq(1-\eta)\frac{K}{3}(24.357)(0.0063)=0.565
\quad\text{at }\eta=0.080,\ K=12,
$$

with a 95% interval of $[-0.015,\,1.144]$; it is 0.235 at $K=5$. Proposition 1 requires $\sigma<1$. Cross-checks: Krueger's STAR kindergarten comparison gives 0.687, and [JJP (2016)](https://www.nber.org/papers/w20847)'s spending elasticity of about 0.7 is close to the implied $\sigma/(1-\eta)\simeq0.61$. Recompute $\sigma$ whenever $K$ or $\eta$ changes.

**Earnings–achievement bridge.** $\Delta\log y_{\rm adult}=\chi\,\Delta a$, with $a$ in student test-score SDs. CFR (2014b) report about 12% higher earnings at 28 per score SD, a conditional association; $\chi=\log1.12$. It is used only for school-driven score changes (SEDA, WTP), read as $b\,s_z/c$; the ability scale $s_z$ comes from the NLSY (section 1, *Scale and $\chi$*).

**SEDA.** The weighted learning-rate gap is 0.0031 SD/grade (SE 0.0030) and the score-level gap 0.2887 SD; with CZ effects, 0.0046 (0.0022) raw and −0.0042 (0.0022) with SES controls. Compare via $\Delta g\simeq\Delta\log Q/(\chi K(1-\eta))$. Growth also reflects families and peers, so the gap is neither a causal teacher effect nor an upper bound on one.

**Willingness to pay.** Compute compensating consumption $a$ from

$$
\mu\log C+\lambda\,\mathbb E[f(h'_0)]=\mu\log(C-a)+\lambda\,\mathbb E[f(h'_1)],
$$

converting BFM's school-average SD (74 points) to student-level SDs before applying $\chi$. Use the \$19.70 structural estimate, not the \$17.30 hedonic one (Table 3 panel B col. 4, SE 5.9). The test is the 1992–93 CLAS, not the CAP, and the 74 points is the SD over BFM's full sample of 242,100 households, not the boundary sample behind the \$19.70. With no student-level SD reported, one school-average SD is $\sqrt{\mathrm{ICC}}\approx0.45$ student SDs, so $x=0.45\chi$ (`wtp_score_sd`). The model computes $a$ for every parent and divides mean $a$ by mean consumption (`school_quality_wtp`).

## 4. Estimation and sensitivity

| 2026 | Results and checks |
| --- | --- |
| Sep 29 | [Exact baseline](#exactly-identified-fit-2026-09-29-the-baseline) · [Earlier nine-target fit](#first-internal-fit-overidentified-2026-09-29) · [Sensitivity](#table-5-sensitivity-panel) |
| Oct 2–7 | [Target and measurement changes](#calibration-experiments-2026-10) · [Combined mechanisms](#model-experiments-2026-10-05) · [Roy and peer effects](#model-experiments-2026-10-07) |
| Oct 15–16 | [Teacher supply and staffing](#model-experiments-2026-10-15) · [Measurement and teacher quality](#round-2026-10-16-measurement-concepts-the-teacher-quality-route-and-a-simpler-comparison) |
| Oct 18–25 | [Fertility](#fertility-shock-2026-10-18) · [Fertility by ability](#ability-graded-fertility-shock-2026-10-18b) · [64 mechanism combinations](#factorial-round-the-six-eligible-mechanisms-in-every-combination-2026-10-19) · [Peer specifications](#peer-effect-strength-and-specification-2026-10-25) |
| Oct 26–Nov 2 | [Constant class size](#constant-class-size-and-random-teacher-assignment-2026-10-26) · [One or several teachers](#simple-constant-class-size-baseline-and-the-θk_d-comparison-2026-11-01) · [Interactions with the six mechanisms](#ccs-with-the-six-eligible-mechanisms-2026-11-02) |
| Nov 18 | [Assortative teacher assignment](#assortative-assignment-of-teachers-within-a-location-2026-11-18) |
| Dec 10 | [Rents, housing supply and a suburban teacher-pay increase](#housing-sector-after-eckert-and-kleineberg-2026-12-10) |

Minimize $[\mathcal M(\vartheta)-\widehat{\mathcal M}]'W[\mathcal M(\vartheta)-\widehat{\mathcal M}]$. The baseline uses diagonal inverse fit-scale weights; correlated district weights are available for overidentified cases. With eight parameters and eight matched moments, weights affect the search but not the root. Full bootstrap inference, including Table 2 re-estimation and literature transport uncertainty, remains to be done.

- **Solver correction (2026-09-29).** Quantile-spaced shock grids with level splines under-resolved the teacher tail after $\sigma_\epsilon$ increased. Grids, splines and quadrature now use log shocks. All earlier equilibrium results, including `runs/fit1-quantile-grid-invalid`, are superseded. The first stage is unaffected; $\phi$ and the reference units were recalibrated.
- **Solution checks.** Verify equilibrium and household residuals, consumption support, nonnegative probability masses, stationarity, multiple starts and finer ability/shock grids. `spatial_diagnose.jl --grid Nz=9` (or `nXO=96`) re-solves with the reference fixed. Nonmonotonicity warnings occurred at distant trial points, not near the baseline.
- **External-block consistency.** Recompute occupation shares, cell and pooled 90/10s, wage–score slope and mother–child score correlation with teaching selection, $Q_l$ and taxes operating. Re-estimate Table 2 if distortions are material. A selection correction depending on $z$ must use the selected joint distribution in both shares and wages.
- **Measurement implementation.** `micro_sample` integrates adult choices on 600 log-shock midpoints; 300–1,200 midpoint comparisons move quantile gaps by less than $10^{-5}$. Earlier Monte Carlo checks agreed with the counterparts but preceded the solver correction. Score exposure is $(g/K)c\log Q_l$: adults $g=K$, CNLSY children $g=4$, SEDA $g=5.5$. `--consistency` reports the first-stage comparisons.

### Exactly identified fit (2026-09-29): the baseline

Eight Table 3 targets match at criterion $1.6\times10^{-19}$ in [`runs/exact-polish-base/`](runs/exact-polish-base/). After a 512-point Sobol screen, Levenberg–Marquardt from 15 dispersed starts converges to the same root (`runs/exact-ms/`); no alternative root was found. FTE and earnings remain validation. Distant search points produced nonmonotonicity warnings; the final polish and grid checks did not.

| Parameter | $\log\tilde\kappa$ | $\delta_\kappa$ | $\Delta B$ | $\beta$ | $\lambda$ | $r_m$ | $\omega_f$ | $\gamma$ |
|---|---|---|---|---|---|---|---|---|
| Estimate | −1.2038 ($\bar\kappa=0.123$) | 0.0045 | 0.0662 | 0.2278 | 0.1245 | 0.206 | 0.9664 | 0.6194 |
| First fit (nine moments) | −1.2080 ($\bar\kappa=0.120$) | −0.0018 | 0.0557 | 0.2240 | 0.1236 | 0.248 | 0.9682 | 0.6107 |

All eight targets are matched to at least six significant digits (teachers' 90/10 2.773: men 2.65, women 2.81). The equilibrium local tax rates are $t_1=0.016346$ (city, 1.635%) and $t_2=0.017115$ (suburb, 1.712%); their definition and experimental comparisons are below.

| Validation moment | Data | Model | $(m-t)/se$ | First fit |
|---|---|---|---|---|
| FTE per pupil gap | −0.0177 (SE 0.0131) | +0.0234 | +3.14 | +0.0048 (+1.72, targeted) |
| Earnings gap | 0.1122 (SE 0.0168) | −0.0102 | −7.28 | −0.0152 (−7.6) |
| SEDA learning-rate gap | 0.0031 SD/grade (SE 0.0030) | 0.0119 | +2.93 | 0.0021 (−0.3) |
| SEDA score-level gap | 0.2887 SD (SE 0.0327) | 0.061 | −7.0 | 0.007 |
| Child-poverty gap | −8.88 pp (SE 0.90) | +0.24 pp | | +0.52 pp |
| Move rate by parental-income tercile | 0.221, 0.226, 0.207 | 0.205, 0.216, 0.226 | | 0.170, 0.182, 0.191 |

- **Pay–staffing tradeoff.** Dropping the FTE target lets the salary gap match exactly, but raises FTE/pupil to +0.023 versus −0.018. The overidentified first fit split the discrepancy between salary (−1.23 SE) and FTE (+1.72 SE).
- **Sorting still fails.** The earnings gap is −0.010, the poverty gap +0.2 pp and the score-level gap 0.061 SD against 0.289. The larger suburban pay premium raises $\Delta\log Q$ from 0.003 to 0.015, so the SEDA growth gap, which the first fit matched, is now 0.0119 SD/grade, 2.9 SEs above the data. The move rate by tercile now matches the data in level but still rises with parental income, while the data are flat.
- **Identification.** The standardized 8 × 8 Jacobian has full rank, singular values 6.94–210 and condition number 30.3. Pay scale and $\beta$ overlap through teaching shares, but the full set of moments separates them. The [saved baseline report](runs/exact-polish-base/report.txt) gives the Jacobian and its normalization.
- **External-block consistency.** Occupation shares move by at most 0.15 pp (men) and 0.75 pp (women); the wage slope is 0.214 versus 0.213 and mother–child correlation 0.5760 versus 0.5766. Pooled non-teacher 90/10 falls to 3.622 versus 3.737. Absorbing this would raise $\sigma_\epsilon$ roughly 3%, within the tested sensitivity range; the first stage is retained.
- **Mean wages (untargeted).** Essentially unchanged: cell deviations from the market mean correlate 0.09 with the data (SD 0.17 vs. 0.26), the market gender gap is 0.30 against 0.10, teachers earn 0.72 (men) and 0.63 (women) log points below the market mean against 0.04 and 0.07 above it, and $s_T/s_O=0.76$.
- **Solution checks.** Stationarity deviation $1.5\times10^{-5}$; the population share choosing a location at the consumption floor is $1\times10^{-23}$. Re-solving at the estimate on finer grids keeps every target matched: the criterion is $4.6\times10^{-6}$ at Nz = 9, $9.3\times10^{-6}$ at Nz = 15 and $2.4\times10^{-6}$ with nϵT = nXO = 96 (largest residual about 0.003 SE), and the validation moments move by at most 0.0001 (`runs/exact-grid-*`).

### First internal fit, overidentified (2026-09-29)

Historical reference for Table 5: [`runs/polish-noincome/`](runs/polish-noincome/), nine moments including FTE, criterion 5.15. Salary misses by −1.23 SE and FTE by +1.72 SE; earnings are −0.015 versus 0.112 and scores 0.007 versus 0.289. A second minimum near $r_m=0$ has criterion 28.6. Removing FTE from the criterion yields the single root found above, with a larger FTE validation miss. Detailed reports and search journals remain in `runs/`.

### Table 5: Sensitivity panel

The original 40-case panel uses the **overidentified first fit**, including FTE (`runs/panel/`, `slurm/panel_cases.tsv`; [results](../../../data/spatial/estimates/sensitivity_panel.md)). Only $\sigma$, $K$, location-taste and WTP variants have been rerun at the exact baseline (`runs/panel-exact/`). Do not compare criteria across different target sets.

| Experiment | Main finding at the first fit |
|---|---|
| Moving-cost profile | Criterion 28.7 at $r_m=0$, 5.15 near 0.248, 5.44 at 0.30. Mobility identifies moving costs; income does not. |
| Location-taste scale, 1/7–0.50 | $r_m$ ranges roughly 0.14–0.44, with similar fit. The cost level depends on assumed taste dispersion. |
| Warm glow, score bridge, ability, persistence, investment, WTP and CFR variants | Criteria roughly 5.1–5.4; validation misses persist. WTP changes $\lambda$, CFR changes $\beta$. First-stage refits: [report](../../../data/spatial/estimates/first_stage.md). |
| Earnings targets (FTYR, all-earner, household) | Criteria 54, 63 and 112; model earnings gap remains near zero. |
| Class-size curvature and exposure | At $\sigma=0.30,0.56,0.85$, $\lambda\approx0.036,0.124,0.49$ and $r_m\approx0.89,0.25,0.06$. $\sigma=0.15$ and $K=5$ hit $r_m=1$. Some parameter movement reflects frozen reference units rather than different outcomes. |
| ACS 2016–19 occupational block (T7) | Pooled 90/10 rises to 3.82 and $\sigma_\epsilon$ to 0.806; refit criterion 5.03, validation misses unchanged. This refit also predates the exact baseline. [Report](../../../data/spatial/estimates/first_stage_t7.md). |

For any remaining exact-baseline reruns: explicitly activate FTE when targeted; dropping mobility leaves seven moments for eight parameters unless another restriction is supplied; use a separate `PANEL_OUT`. The baseline grid checks do not establish numerical accuracy of every extended specification.

### Calibration experiments (2026-10)

Six experiments compared with the unchanged baseline on a pre-registered validation table: district earnings, staffing, poverty and SEDA gaps; NLSY parental-income composition and flows; teacher pay and schooling; gender wages and first-stage consistency. Own-AFQT location gradients and teacher ability were added during the experiments. Detailed cases and tables: `slurm/cases_*.tsv`, `runs/experiments-2026-10/` (untracked); final-code evaluations: `runs/exp-final/`, generated by `slurm/experiments_summary.py`. Late housing runs are separate (below; fixed-charge cases revalidated 2026-10-05).

**Prototype switches.** All are off in the baseline: recurring suburban residence cost $r_p\bar C$; suburban taste $\zeta\log z/s_z$; teacher schooling floor $s_T\ge16.04/25$; teaching utility cost $c_T+c_{Tz}\log z/s_z$. The floor uses observed **mean** schooling, not an independently measured minimum. The teaching cost changes occupational utility, not a training technology. These switches diagnose missing mechanisms; they are not proposed baseline assumptions ([model note §12](../../../notes/spatial_teachers_model_eps0.md)).

Experimental teacher-premium targets use occupation-count weights (+0.056/+0.086 men/women; gender gap 0.105), unlike the wage-sample-weighted checks above (+0.042/+0.070; 0.103). Other added targets are schooling ratio 1.176, city-share gradients by parental income −0.295 (SE 0.037) and own AFQT −0.222 (0.036), and teachers' latent AFQT relative to employed non-teachers +0.614 (0.062). All are inactive unless explicitly targeted. `--district SCHEME` changes district targets; `--weight corr` uses their bootstrap correlations. Data: `data/spatial/estimates/settings/`.

**Headline comparison (October 2–3 experiments).** This is the comparison discussed in the calibration review, with equilibrium local tax rates added. Earnings and staffing gaps are suburb minus city in logs; scores are in SDs and learning rates in SD/grade. The two taste specifications target the own-AFQT location gradient, not these four validation outcomes.

| Specification | Earnings gap | Teachers/pupil gap | Score gap, SD | Learning-rate gap, SD/grade | City tax $t_1$, % | Suburb tax $t_2$, % |
|---|---|---|---|---|---|---|
| Data | 0.112 | −0.018 | 0.289 | 0.0031 | — | — |
| Original baseline | −0.010 | 0.023 | 0.060 | 0.0119 | 1.635 | 1.712 |
| Schooling floor + teaching costs, including ability gradient | −0.011 | 0.022 | 0.051 | 0.0102 | 3.267 | 3.419 |
| Ability-dependent suburb taste, fitted to AFQT sorting | 0.072 | −0.147 | 0.115 | −0.0533 | 1.942 | 1.562 |
| Same taste + teacher extensions | 0.173 | 0.112 | 0.765 | 0.0732 | 3.461 | 3.295 |

The teacher extensions alone leave household sorting essentially absent. Adding the suburb taste improves income sorting but displaces teachers from suburbs under the baseline's negative ability selection; with the teacher extensions, it instead concentrates teachers there and overshoots both educational gaps. These are diagnostic results, not an adopted specification.

**Local taxes.** The reported rates are endogenous model outcomes, $t_l=\mathcal W_l/\mathcal I_l$: local teacher payroll divided by the model's taxable income, including home-production output. They fund teacher wages only and are not observed total local tax rates. The baseline is **1.635% in the city and 1.712% in the suburb**; the teacher extensions roughly double both rates. Values are $100\times t$ from each saved `moments.toml`, ordered city then suburb. No empirical tax-rate target is supplied here.

**Additional composition and housing diagnostics.** Poverty and city-share gradients are fractions; the score composition term is the gap with the $Q$ term removed, in the same cohort SD units as the total score.

| Specification | Poverty gap | Score gap without $Q$ | City-share gradient by parental income |
|---|---|---|---|
| Data | −0.089 | Not separately observed | −0.295 |
| Original baseline | +0.002 | −0.005 | +0.011 |
| Teacher floor and costs | +0.003 | −0.005 | +0.012 |
| … + AFQT-targeted taste | −0.097 | 0.384 | −0.165 |
| … at baseline $Q$ (partial equilibrium) | −0.058 | 0.388 | −0.110 |
| AFQT-targeted taste, baseline teacher block | −0.025 | 0.413 | −0.067 |
| Schooling floor + $c_T$ + ACS residence cost | −0.019 | 0.009 | −0.025 |

At baseline $Q$, the bundled taste case gives earnings 0.115, scores 0.453 and growth 0.0119; taxes remain fixed at that case's equilibrium rates (3.461%, 3.295%), not the baseline's tax rates. With the schooling floor, $c_T$ and ACS residence cost, earnings are 0.024, FTE/pupil 0.029, scores 0.086 and growth 0.0140; city/suburb taxes are 3.422%/3.470%.

Sources: `runs/exp-final/{p0_baseline,pr3_teacher_sel,pc_taste_afqt,pr3_teacher_sel_taste_afqt,pc_teacher_housing_acs}/moments.toml` and `runs/exp-counterfactual/teacher_sel_taste_afqt`. Teacher costs target premia and ability selection. Fixed-$Q$ re-solves hold taxes and teacher stocks fixed; they do not satisfy the full teacher-allocation equilibrium.

1. **Revenue partition.** On 621 CZs, salary and FTE gaps are both positive (0.018 and 0.035), unlike the locale split. Holding $r_m$ at its locale value (NLSY mobility does not measure revenue-group transitions), the model fits seven targets exactly. Adding FTE gives criterion 2.0, or 2.3 with correlation weights. Sorting still fails: earnings 0.011 versus 0.129, poverty −0.007 versus −0.036, scores 0.059 versus 0.199. Signs persist on common CZs. State aid offsets 0.47 of each local dollar, so local revenue is not directly a model object.
2. **Target tradeoffs.** Restoring FTE gives criterion 5.1. Adding earnings leaves the gap at or below 0.013 under either weighting. Adding teacher pay and schooling pushes $\gamma$ to 1 and the teacher 90/10 about 6 SE above target. Combining these targets gives weighted criterion 107.
3. **Focused sensitivity.** Refits of class-size curvature, exposure, location-taste dispersion and WTP at the exact baseline change no validation conclusion (`runs/panel-exact/`). Most fit exactly; $\sigma=0.15$ and $K=5$ hit the moving-cost bound. WTP mainly changes $\lambda$; taste dispersion changes moving-cost units and other parameters without generating sorting.
4. **Teacher education/pay.** The schooling floor raises $s_T/s_O$ from 0.76 to 1.17. Adding $c_T$ brings pay near the market; adding $c_{Tz}<0$ changes teacher ability from −0.29 to +0.61 SD. The gender wage gap worsens to 0.39 versus 0.10. NLSY teachers are +0.61 SD against employed non-teachers but −0.24 within college graduates (−0.33 for all teachers against non-teacher graduates). ASVAB at ages 15–23 may already reflect schooling. See [teacher-selection evidence](../../../data/spatial/estimates/settings/nlsy_teachers.md).
5. **Residential sorting.** ACS housing spending implies $r_p\approx0.028$ even if the entire suburb–city difference is a fixed charge. It produces little sorting and displaces the baseline's underpaid teachers. Ability-targeted taste produces strong $z$ sorting, but sends teachers away from suburbs under negative selection and into suburbs under positive selection. Targeting FTE in the latter case still leaves growth +9.6 SE above the data. With $Q$ equalized, the bundled AFQT case gives earnings 0.110, scores 0.400 and parental-income city-share gradient −0.106: commuting alone would not solve the remaining composition mismatch.
6. **Validation.** Half-A refits repeat the failures on half B: the bundled taste case overshoots scores by 14 SE and growth by 16 SE. Although half-B results were sealed, model selection used full-sample moments; this is a stability check, not independent out-of-sample validation. CRDC shows fewer novice teachers in suburbs (10.2% versus 13.1%) and more certified teachers (+2.1 pp). Converting the novice gap into about +0.01 log teacher human capital requires assumed experience effects and the CFR mapping; it is suggestive, not direct validation of teacher productivity.

#### Explicit housing / cost-of-living experiment (2026-10-02–03)

**Question and specification.** Could a recurring suburban cost generate persistent income sorting and improve the earnings, poverty and SEDA validation gaps? The prototype adds $p=(0,r_p\bar C)$ to the household budget: $C_{l'}=y_{l'}-(1+\tau^e)e-m_{l,l'}-p_{l'}$. Every suburban resident pays it each model period, including stayers. A fixed charge takes a larger share of poorer households' resources, so it can sort the resident stock as well as movers. This is a reduced-form housing/access or COL differential; it does not introduce housing quantities, endogenous rents, supply or a general COL price index. The baseline keeps $r_p=0$. See [model note §12](../../../notes/spatial_teachers_model_eps0.md).

**Which location costs more in the data? Suburbs.** The [housing-cost estimates](../../../data/spatial/estimates/settings/housing_costs.md) use ACS 2014–18 housing tables merged to the 2018 school-district panel, with city locales 11–13 and suburb locales 21–23. Across 188 commuting zones, pupil-weighted means of within-CZ pooled median monthly housing costs are **$1,224 in cities and $1,365 in suburbs**, in 2018 dollars: **+$141/month (SE $22)** and a mean within-CZ log gap of **0.114 (SE 0.017)**. Renter-weighted district median gross rent is also higher in suburbs, by $69/month (SE $15). These are housing-spending comparisons within this sample, not quality-adjusted prices or a universal urban/suburban ranking.

Converting the annual housing-spending gap using CE-2018 mean expenditures per consumer unit ($61,224.13) gives $r_p=0.0276$ (SE 0.0044), rounded to **0.028** in the experiment. Treating the entire spending gap as a fixed charge is an upper-bound interpretation: it includes housing quantity/quality, tenure and mortgage principal, and is not adjusted for household size. It also assumes housing costs and consumption scale together when mapping household data to the per-adult model. Locale measures imply $r_p$ around 0.013–0.033; **0.058** is a broad sensitivity value from the range across measures and partitions, including SES, rather than the upper confidence limit for the city–suburb estimate.

**Saved results.** The first two housing cases fix the charge and refit the original eight targets. The third frees $r_p$ in [0, 0.15] and adds earnings to the criterion, so earnings is targeted there. Gaps are suburb minus city; earnings and staffing are logs, scores are SDs and growth is SD/grade.

| Case | $r_p$ | Earnings gap | FTE/pupil gap | Score gap | Learning-rate gap | Move rate |
|---|---|---|---|---|---|---|
| Data | — | 0.112 | −0.018 | 0.289 | 0.0031 | 0.216 |
| Original baseline | 0 | −0.010 | 0.023 | 0.060 | 0.0119 | 0.216 |
| ACS charge, baseline teacher block (`housing_acs`) | 0.028 | −0.004 | −0.063 | −0.120 | −0.0230 | 0.216 |
| High charge, baseline teacher block (`housing_acs_hi`, revalidated) | 0.058 | 0.005 | −0.152 | −0.306 | −0.0597 | 0.216 |
| Charge fitted with earnings (`housing_income`) | 0.0798 | 0.077 | −0.169 | −0.370 | −0.0772 | 0.314 |
| ACS charge + teacher schooling floor + $c_T$ | 0.028 | 0.024 | 0.029 | 0.086 | 0.0140 | 0.219 |

Sources: [case definitions](slurm/cases_housing.tsv), local `theta.toml`, `moments.toml` and `report.txt` in `runs/exp-housing/`, and `runs/exp-final/pc_teacher_housing_acs/`. The last row also targets teacher wage premia and is the combined case reported above. `housing_nlsy` (charge fitted to parental-income location sorting) and `housing_taste` (charge plus ability-dependent taste fitted to earnings and parental-income sorting) have report headers but no saved final parameters or moments; no completed estimates are reported for them.

**Interpretation and numerical status.** At the ACS charge, income sorting remains nearly absent and suburban staffing and school-quality gaps turn negative under the baseline's teacher selection. Teacher extensions restore positive school gaps but leave earnings sorting weak. The fixed-charge cases match their eight calibration targets; the earnings-targeted fit has criterion 10.82 and sacrifices mobility while still missing earnings. **Revalidation (2026-10-05).** The runs were refit on code with the floored-node spline cap, the relaxed solver and `--floor-tol 1e-5` (`runs/exp-housing-reval/`).
- **ACS charge:** results unchanged; floor mass $3\times10^{-36}$.
- **High charge:** still an exact fit, now with nonnegative floor mass ($1\times10^{-28}$; previously −0.000015). Its row above is the revalidated one; the original was 0.007, −0.134, −0.273, −0.053.
- **Earnings-targeted row:** superseded. Spurious teachers at floored nodes had moved its salary gap from 0.014 to 0.076. Its refit stopped at criterion 7.0 after 26 iterations, still improving slowly (originally 10.8), when its node lost the ResearchDrive mount.
- **Free-charge fits:** none is exact.
  - Fitted to parental-income sorting: criterion 34, $r_p$ 0.119, gradient −0.091.
  - Charge plus taste: criterion 21, with ζ at its upper bound of 1.0; earnings 0.138.
  - Both empty suburban schools: FTE −0.72/−0.78, score −1.20/−0.76, growth −0.29.
- **Reading:** under the bundled baseline teacher block, a uniform charge cannot sort households without draining suburban schools. This matches the 2026-10-05 results below. These saved prototypes do not establish a validation improvement or justify replacing the baseline. Failure of a uniform residence charge does not reject an endogenous housing market.

**Assessment.** The experiments identify structural restrictions rather than a replacement calibration. Household sorting must coexist with modest school-effectiveness differences, and teacher schooling/selection need an economic explanation. Within the current score mapping, observed growth contributes approximately $5.5\times0.0031=0.017$ SD to the 0.289 score gap; the remaining roughly 0.272 SD is composition or other accumulated differences. This is model accounting, not a causal decomposition of SEDA. The next experiments are in §5.

### Model experiments (2026-10-05)

The 10-03 mechanisms were tested under a pre-registration written before any result (`runs/experiments-2026-10b/PREREG.md`, amendments 1–3; specs, reviews, working `LOG.md` and `scores_final.md` in the same untracked directory; runs in `runs/exp-{m2,m3,c3}/`).
- **Score:** $S=\sum z^2+2k$ over a fixed validation set: V1 earnings, V2 FTE, V3 poverty, V4 score, V5 growth, V6/V6z city-share gradients, V9 teacher premia, V11 gender gap, V12 wage slope and mother–child ρ, and payroll per pupil. $k$ counts parameters beyond the base eight. Lowest $S$ is selected.
- **Sealed set:** NLSY97 and half-B district moments, opened only after selection.
- **Numerics:** every fit is exact (criterion ≤ $2\times10^{-19}$; floor mass ≤ $10^{-28}$) on main-tree code checked bitwise against the prototypes and the baseline.

| Candidate | Added mechanism (free parameters ↔ added targets) | $k$ | $S$, data SE | $S$, + model SE |
|---|---|---|---|---|
| C0 | Baseline | 0 | 797 | 352 |
| C1 | M2: all workers choose a workplace (position-weighted logit; commuting cost $\tau_k=0.03$ of the wage); $\rho_w$ ↔ crossing share 0.107 | 1 | 801 | 300 |
| C2 | M3: BA choice; licensure with a non-BA teaching track and MA margin; $s_z,\sigma_\epsilon$ internal. 9 parameters ↔ BA shares, premium and AFQT gap, BA wage slope, schooling, pooled 90/10, BA − non-BA teacher pay | 9 | 384 | 274 |
| C3 | M2 + M3 | 10 | 437 | 215 |
| **C4′** | C3 + suburban access charge $r_p=0.04\bar C$ (fixed; replaces M1, below) | 10 | **284** | **110** |

Unscored variants:
- $r_p=0.075$: $S$ = 266.
- Staffing closure ($\delta_\kappa$ ↔ FTE, salary as validation): C3 535, C4′ 376.

Model SEs come from the delta method (`spatial_uncertainty.jl`). They leave the order unchanged. For C4′ they come mostly from the taste dispersion $\sigma$, whose linearization is unreliable, so the data-SE score is primary.

C4′ parameters:
- Base eight: $\log\tilde\kappa$ −0.778, $\delta_\kappa$ −0.002, $\Delta B$ 0.109, $\beta$ 0.239, $\lambda$ 0.095, $r_m$ 0.245, $\omega_f$ 0.932, $\gamma$ 0.610.
- Workplace and college blocks: $\rho_w$ 0.068, $\rho_c$ −0.110, $c_C$ 0.084, $c_{Cz}$ −0.468, $\rho_{T0}$ 0.410, $\vartheta_s$ 1.143, $s_z$ 0.151, $\sigma_\epsilon$ 0.803, $d\log\phi$ −0.230, $c_{T0}$ 0.510.

| Validation († targeted) | Earnings | FTE/pupil | Poverty | Score | Growth | V6 | V6z | Premia m/f | Gender gap | Teachers' z vs all |
|---|---|---|---|---|---|---|---|---|---|---|
| Data | 0.112 | −0.018 | −0.089 | 0.289 | 0.0031 | −0.295 | −0.222 | 0.06/0.09 | 0.105 | +0.61 |
| C0 | −0.010 | 0.023 | 0.002 | 0.061 | 0.0119 | 0.011 | 0.003 | −0.72/−0.63 | 0.302 | −0.29 |
| C1 | −0.001 | 0.043 | −0.004 | 0.117 | 0.0220 | 0.002 | 0.002 | −0.72/−0.63 | 0.302 | −0.29 |
| C2 | −0.001 | 0.036 | −0.002 | 0.092 | 0.0173 | 0.003 | 0.002 | −0.10/0.01 | 0.357 | +0.55 |
| C3 | 0.013 | 0.065 | −0.011 | 0.179 | 0.0330 | −0.010 | 0.001 | −0.10/0.01 | 0.357 | +0.55 |
| **C4′** | 0.034 | 0.020 | −0.023 | 0.082 | 0.0127 | −0.034 | −0.007 | −0.10/0.00 | 0.356 | +0.55 |
| C4′ $z$: data SE / + model SE | −4.6/−2.1 | +2.9/+0.5 | +7.3/+3.2 | −6.3/−1.4 | +3.2/+0.3 | +7.0/+4.9 | +6.0/+5.7 | m −3.2/−1.5, f −1.6/−0.8 | +5.0/+3.5 | −1.0/−0.9 |
| ζ diagnostic (below) | 0.119 | −0.018† | −0.058 | 0.436 | 0.0057 | −0.112 | −0.222† | −0.10/0.01 | 0.358 | +0.55 |

**Model levels.** Some levels are the same in every case: population 0.407/0.593 city/suburb, pinned by the pupil-gap target; teaching shares 1.9%/6.0% (men/women); home production 22.6%/34.1%; and $P(1\to2)$, $P(2\to1)$ = 0.265, 0.182. Taxes are $t_l$ as defined above.

| | C0 | C1 | C2 | C3 | C4′ | Data |
|---|---|---|---|---|---|---|
| Local tax $t$, city/suburb (%) | 1.63/1.71 | 1.62/1.72 | 2.94/3.10 | 2.91/3.12 | 3.04/3.02 | — |
| Teacher payroll / market income (%) | 2.53 | 2.53 | 4.54 | 4.54 | 4.54 | ≈1.6 (not like-for-like) |
| $\Delta\log Q$ | 0.015 | 0.028 | 0.022 | 0.041 | 0.016 | — |
| Pupils per teacher, city/suburb | 25.6/25.0 | 25.9/24.8 | 25.8/24.9 | 26.2/24.6 | 25.5/25.0 | — |
| Mean schooling $s$, teachers/others | 0.42/0.55 | 0.42/0.55 | 0.62/0.55 | 0.62/0.55 | 0.62/0.55 | ratio 1.18 |
| BA share | — | — | 0.345 | 0.345 | 0.345 | 0.339 |
| Children's mean log $z$, suburb − city (SD) | −0.005 | −0.004 | −0.003 | −0.002 | +0.013 | — |
| WTP income elasticity | 1.09 | 1.09 | 1.10 | 1.10 | 1.12 | 0.38 (SE 0.17) |
| Teachers' crossing share | — | 0.118 | — | 0.114 | 0.113 | 0.084 |
| Teachers per employed resident, gap | — | −0.007 | — | −0.018 | 0.001 | +0.298 |
| Staffing-ratio elasticity to suburban pay (PE) | — | 31 | — | 32 | 31 | No matched counterpart yet |

**Elasticity qualification (2026-10-15).** The last row reports $\partial\log(n_2/n_1)/\partial\log\kappa_2$ at fixed aggregates, with $\kappa_1$ unchanged. The previously displayed literature range 1.4–3.7 concerns own-employer teacher supply. It is a comparator requiring a mapping, not a direct data counterpart; see the [proposed audit](#recommended-sequence-2026-10-15).

- **M1, income-driven demand: not built.** The baseline's WTP income elasticity is already 1.09 against BFM's 0.38. The suburb's school quality is worth 4.6×10⁻⁴ utils to the average parent, against ≈0.4 needed. The endogenous-rent block was gated on a data price wedge ≥ 0.08 $\bar C$. The ACS/CE wedge is ≈0.036 $\bar C$ (missing cheap suburban rentals 0.023 + car 0.013), with an upper value of 0.075, so the gate failed. C4′ instead prices access at 0.04.
- **M2, workplace split.** The crossing share pins a small workplace dispersion: most teachers work where they live, yet staffing becomes very pay-elastic. Alone (C1), it worsens FTE and growth. The model's teachers are negatively selected and are not suburbanites (net commuting −0.05 against +0.075). The split decouples staffing from residential sorting only with positive teacher selection.
- **M3, education and occupation.** M3 produces positive teacher selection overall and negative selection within college graduates (−0.29 against −0.33). It raises teacher pay close to market without teacher-specific utility costs. The licensure barrier on the non-BA track ($c_{T0}$) carries the teachers' BA share: without it the share is 0.53, against 0.87 in the data. Misses: BA teachers within BA −0.12 (data −0.24), the MA premium and the gender gap. Sorting is unchanged. First-stage recheck (`--consistency`): $s_z$ falls to 0.151, as the BA-conditional wage slope predicts (0.148). The unconditional wage slope is 0.199 against 0.213 (−1.7 SE), and mother–child ρ is 0.576 against 0.577.
- **Combined (C4′).** The charge adds a little sorting: earnings 0.034, V6 −0.034, children's ability gap +0.013 SD. Unlike in the bundled model, it does not drain suburban schools (FTE +0.020, growth 0.013). Sorting and the gender gap remain the main misses.
- **Diagnostic: M2 + M3 absorb a sorting force.** The ζ row replaces the charge with the AFQT-graded suburb taste (ζ = 0.21, fitted to V6z) under the staffing closure ($S$ = 125). Earnings, score and growth come close to the data, and teachers per employed resident is +0.36 (data +0.30). Net commuting overshoots: +0.39. With salary targeted instead, FTE is −0.16. ζ is a stand-in, not a mechanism: it shows what a sorting mechanism must deliver, and that the extended teacher block can absorb it.
- **Sealed set (opened after selection).** The sorting miss replicates in a new cohort, and M3's selection pattern holds out of sample.
  - NLSY97 city share by own AFQT, top − bottom tercile: −0.157 (design SE 0.026). NLSY79 −0.222; C4′ −0.007.
  - NLSY97 teachers' latent AFQT: vs employed non-teachers +0.44 (0.06; model +0.55); vs BA non-teachers −0.28 (0.06; model −0.29); BA teachers within BA −0.20 (0.06; model −0.12).
  - Half-B city-share gradient of children by family income: −0.189 (0.022), against −0.185 in half A.
  - The teachers' wage–AFQT slope is not in the sealed file.
  - Disclosure: the read also displayed NLSY97 flows, BA shares and adult suburb shares, which the pre-registration had set aside. They are not used.

### Model experiments (2026-10-07)

Items 1–2 of the 2026-10-07 list (§5), on main-tree code: working log `runs/experiments-2026-10c/LOG.md` (untracked), fits in `runs/exp-roy/` and `runs/exp-peer/`. These are diagnostics, not a pre-registered comparison, because the NLSY97 sealed set is spent. Every case is refitted exactly (criterion ≤ $10^{-15}$) and scored with `score_candidates.py` on the 10-05 set, with data SEs.

**Regular Roy model, $\gamma=1$.** Teaching pays $\kappa_l h$, linear like every other occupation, so $z$ and $Q$ cancel from the teaching threshold and $s_T=s_O$ ([note §12](../../../notes/spatial_teachers_model_eps0.md)). γ is fixed at 1 (`--fix gamma=1`). Its target, teachers' 90/10, becomes validation (`--deactivate teacher_p9010`), which leaves 7 × 7 in the baseline and 17 × 17 in C4′; $k$ falls by one.

| | $S$ | Teachers' 90/10 | Premia m/f | Teachers' $z$ vs all | $s_T/s_O$ | Gender gap | FTE/pupil | Growth | Score | Earnings |
|---|---|---|---|---|---|---|---|---|---|---|
| Data | | 2.77 | 0.06/0.09 | +0.61 | 1.18 | 0.105 | −0.018 | 0.0031 | 0.289 | 0.112 |
| C0 | 797 | 2.77† | −0.72/−0.63 | −0.29 | 0.76 | 0.302 | 0.023 | 0.0119 | 0.061 | −0.010 |
| C0, γ = 1 | 408 | 3.75 | −0.09/0.01 | 0.00 | 1.00 | 0.482 | 0.047 | 0.0213 | 0.113 | −0.001 |
| C4′ | 284 | 2.77† | −0.10/0.00 | +0.55 | 1.14 | 0.356 | 0.020 | 0.0127 | 0.082 | 0.034 |
| C4′, γ = 1 | 372 | 3.79 | +0.25/+0.37 | +0.66 | 1.17 | 0.533 | 0.002 | 0.0038 | 0.033 | 0.033 |

- **Baseline.** ϑ: $\log\tilde\kappa$ −1.061, $\delta_\kappa$ 0.010, $\Delta B$ 0.068, β 0.273, λ 0.118, $r_m$ 0.198, $\omega_f$ 0.828.
  - Teacher pay moves to market pay (premia −0.09/0.01). A lower $\omega_f$ holds the female teaching share, which widens the market gender gap to 0.48.
  - Selection on ability disappears: teachers' $z$ is the population's (data +0.61 SD), and their 90/10 rises to the market's, 3.75 (+7 at the 5% scale).
  - The salary gap buys more staffing: FTE +0.047 and growth 0.021 ($z$ = +5.0 and +6.1). Sorting is unchanged.
  - Levels: $t$ 3.0/3.2%, teacher payroll 4.6% of market income.
- **Identification.** Condition number 47.8 (C0 30.3). With $Q$ cancelling, β no longer moves the teaching shares: the $R^2$ of the $\tilde\kappa$ and β columns on the others falls from 0.90 to 0.43 and 0.70.
- **Score.** 408 against 797. All of the gain is the teacher premia (V9 446 → 12); FTE, growth and the gender gap worsen. Counting the released 90/10 gives ≈ 458.
- **C4′.** ϑ stays near C4′ except $\omega_f$ 0.79 (0.93), $\rho_{T0}$ 0.72 (0.41), $\vartheta_s$ 0.78 (1.14) and $c_{T0}$ 0.28 (0.51).
  - The licensure track still selects teachers positively (+0.66 SD; data +0.61), and the schooling ratio fits (1.17). Within the BA, selection disappears: BA teachers −0.01 SD against −0.24.
  - Teachers are therefore overpaid (premia +0.25/+0.37), and their 90/10 is the market's (3.79; BA teachers 3.65 against 2.42).
  - The staffing gradient fits: FTE +0.002, growth 0.0038 ($z$ = +1.5, +0.2), payroll per pupil +0.011, with $\Delta\log Q$ 0.005.
  - The gender gap widens to 0.53 and the score gap falls to 0.033. Taxes rise to 4.4%, and salaries reach 6.4% of market income.
  - Score 372 against 284, or ≈ 426 counting the 90/10.
- **Reading.** In the bundled baseline, γ = 1 is a cheap fix for the teacher premia, which dominate its score, but it gets selection and dispersion wrong. M3 already fixes the premia at γ ≈ 0.61 while keeping the negative selection within the BA and targeting the 90/10. Setting γ = 1 there improves the staffing gradient and SEDA growth, but worsens pay, dispersion and the gender gap. C4′ stays preferred: γ < 1 is what draws the weaker BA graduates into teaching.

**Local peer effects, $\psi_a$.** School quality carries the students' mean ability: $Q_l=(2\tilde H_{T,l}/M_l)^\sigma\,\bar a_l^{\psi_a}$, where $\ln\bar a_l$ is the mean log $z$ of the young schooled in $l$ minus its ergodic mean (`Params.ψa`; ϑ entry `ψ_a`, alias `psi_a`, box [0, 1]; note §12).
- ā is a fourth aggregate of the outer fixed point. $\psi_a=0$ reproduces the earlier fits bitwise (C0 and C4′ checked), and new moments split $\Delta\log Q$ into teacher and peer parts.
- $\psi_a$ has no target of its own, so it is fixed at 0.25 or 1 and each specification is refitted to its own targets.

| | $\psi_a$ | Children's $z$ gap (SD) | $\Delta\log Q$: teachers, peers | FTE/pupil | Growth | Score | Earnings | V6 | $S$ |
|---|---|---|---|---|---|---|---|---|---|
| Data | | | | −0.018 | 0.0031 | 0.289 | 0.112 | −0.295 | |
| C0 | 0 | −0.005 | 0.015, 0 | 0.023 | 0.0119 | 0.061 | −0.010 | 0.011 | 797 |
| | 0.25 | −0.005 | 0.015, −0.0002 | 0.024 | 0.0119 | 0.060 | −0.010 | 0.011 | 798 |
| | 1 | −0.005 | 0.016, −0.0010 | 0.025 | 0.0117 | 0.059 | −0.010 | 0.011 | 799 |
| C4′ | 0 | +0.013 | 0.016, 0 | 0.020 | 0.0127 | 0.082 | 0.034 | −0.034 | 284 |
| | 0.25 | +0.013 | 0.016, 0.0005 | 0.019 | 0.0128 | 0.083 | 0.034 | −0.034 | 283 |
| ζ benchmark | 0 | +0.41 | 0.007, 0 | −0.018† | 0.0057 | 0.436 | 0.119 | −0.112 | 125 |
| | 0.25 | +0.41 | 0.010, 0.015 | −0.018† | 0.0199 | 0.509 | 0.129 | −0.122 | 176 |
| | 1, not refitted | +0.41 | 0.001, 0.062 | −0.045 | 0.0503 | 0.662 | 0.158 | −0.149 | 471 |

- **Peers do not create sorting.** At the baseline and C4′ the children's ability gap is near zero. The peer part of $\Delta\log Q$ is therefore at most 0.002, and the refits move only $\delta_\kappa$. Starting the fixed point from sorted states (log ā = ±0.1, half an SD of log $z$) returns to the same equilibrium. With λ pinned by the BFM WTP, parents value school quality far too little (M1 above) for peer ability to start a sorting spiral.
- **With sorting imposed, peers add quality, not sorting.** In the ζ benchmark (children's ability gap +0.41 SD, held by ζ ↔ V6z), $\psi_a=0.25$ adds 0.015 to $\Delta\log Q$, and refitting $\delta_\kappa$ to FTE raises the teacher part as well (0.007 → 0.010). SEDA growth rises from 0.006 to 0.020 (data 0.003, SE 0.003). The score and earnings gaps, already above the data here, rise further (0.509, 0.129). ζ barely moves (0.215 → 0.214): peers do not substitute for the sorting force.
- **Bound.** Growth is linear in $\psi_a$. If sorting is as large as the data require, the SEDA growth gap bounds $\psi_a\lesssim0.06$ at +2 SE (0.08 without the refit), with no room at the point estimate. In the score mapping, that is at most 0.04 score SDs per SD of the peers' mean ability. The bound inherits the mapping, which counts school quality, peers included, as growth over 5.5 grades; peer effects that act before grade 3 would escape it.

### Model experiments (2026-10-15)

This is the [recommended sequence](#recommended-sequence-2026-10-15), run as a pre-registered round. The pre-registration (amendments 1–5), case lists, scores and working log are in `runs/experiments-2026-10d/` (untracked); fits are in `runs/exp-1015/`. Code before the round is frozen in `runs/_code/pre-20261015/`. Every new mechanism is a switch that is off by default, checked bitwise against C0 and C4′, and now in the main tree (note §12).

**Scoring.** $S_{1015}$ is the 10-05 set with V6 replaced by its ACS within-CZ counterpart V6a, −0.187 (SE 0.017), scored with data SEs plus $2k$. The acceptance criteria are measured against C4′ ($S_{1015}$ = 315.1):
- A1: lower $S$.
- A2: no sorting moment worse by more than 1 SE, and at least three better by 1 SE.
- A3: FTE, growth and payroll $|z|$ at most C4′'s + 1.
- A4: teachers' $z$ at least 0.40 SD and a within-BA gap of at most 0.
- A5: an exact fit and grid checks.
- A6: small-district supply elasticity at most 10 and own-location elasticity at most 3.7.
- A8: for utility moving costs, the own-AFQT move gradient within 2 SE of NLSY79's +7.8 pp.

**Supply audit** (`spatial_supply_audit.jl`; [table](runs/exp-1015/audit/README.md)). The ratio elasticity 31 at C4′ is the household-PE response of $n_2/n_1$, and 91% of it is workplace switching inside $\sigma_w\approx0.017$. In full equilibrium, $\varepsilon_{22}$ is 5.9 and the ratio 12.3. The small-district elasticity $\mu y/(\sigma_wC)$ is ≈68; reaching 3.7 would need $\sigma_w>\sigma_\nu$, which a RUM does not allow.

The repair **S1** fixes $\rho_w=1$ and fits a utility commuting friction $\kappa_c$ (0.49) to the crossing share. Under S1 the full-GE $\varepsilon_{22}$ is 1.6 and the small-district elasticity 4.7, within the Falch–Ransom–Sims range. The literature note (`audit/literature.md`) supports a flat residence–workplace nest. The direction of non-teachers' commuting stays reversed in every fit (city→suburb 0.13 and suburb→city 0.09, against ACS 0.09 and 0.12).

**Candidates** (all exact unless stated; $z$ in parentheses):

| | $S_{1015}$ | sorting / allocation | Earnings, score, V6a, V6z | FTE, growth, salary | own-AFQT move gap | fails |
|---|---|---|---|---|---|---|
| Data | | | 0.112, 0.289, −0.187, −0.222 | −0.018, 0.0031, 0.009 | +7.8 pp | |
| C4′ | 315.1 | 232 / 23 | 0.034, 0.082, −0.034, −0.007 | 0.020 (2.9), 0.0127 (3.2), † | +9.2 | — |
| S1 | 393.7 | 143 / 190 | 0.056, 0.222, −0.055, −0.009 | 0.064 (6.2), 0.038 (11.5), † | +9.1 | A1, A3 |
| U (C4′, utility moving cost) | 404.0 | 299 / 45 | 0.037, −0.064, −0.036, −0.013 | −0.041, −0.016, † | −0.2 | A1–A3, A6, A8 |
| S1·U | 279.3 | 134 / 85 | 0.067, 0.170, −0.065, −0.014 | 0.037 (4.2), 0.026 (7.7), † | −0.2 | A3, A8 |
| S1·E (ζ_BA ↔ V6a) | 1708.5 | 234 / 1412 | 0.194, 0.741, −0.187†, −0.123 | 0.169, 0.103, † | +5.3 | A1–A3 |
| S1·U·E | 1523.1 | 193 / 1267 | 0.194, 0.694, −0.187†, −0.111 | 0.166, 0.097, † | −1.5 | A1–A3, A8 |
| S1·SC (δκ ↔ FTE) | 448.8* | 342 / 46* | 0.014, −0.028, −0.016, −0.005 | †, −0.0068, −0.040 (−5.3) | +9.2 | A1–A3 |
| S1·U·SC | 310.7* | 235 / 16* | 0.045, 0.013, −0.045, −0.013 | †, −0.0020, −0.021 (−3.2) | −0.2 | A2, A8 |
| S1·R (b_T ↔ FTE; round b) | 407.1 | 338 / 12 | 0.017, −0.030, −0.017, −0.005 | †, −0.0072 (−3.4), † | +9.3 | A1, A2 |
| **S1·R·E** (round b) | **105.1** | 40 / 3 | 0.201, 0.398, −0.187†, −0.225 | †, −0.0021 (−1.7), † | +3.0 | A5 (Nz = 9) |

\* With FTE targeted, the salary gap takes V2's place in the score (amendment 4).

Five fits did not reach an exact fit and were stopped. Their best iterates were re-evaluated (`exp-1015/reeval/*_last`):
- **Θ (θ_ν ↔ V6a), E and U·E on C4′.** Their criteria stalled at 9.1, 5.0 and 4.1, with θ_ν 0.044 and ζ_BA ≈ 1. With ρw free near C4′'s, they also fail A6 by construction.
- **S1·SC·E.** It stalled at criterion 0.25, holding FTE against the amenity with a suburban pay cut: salary −0.198 (z −22.5), S* 752.
- **S1·Θ.** It stalled at 12.1. It reaches V6a only through λ 0.45 (S1: 0.095) and fails A1, A3 and A6 (own elasticity 4.15).

**Reading.**
- *Teacher supply.* S1 makes it realistic, and then staffing exposes the missing demand side. With δκ on salary, FTE follows teachers' residence (+0.064). With δκ on FTE (SC), the suburban pay cut (salary −0.040) also removes the suburb's school-quality advantage, and the score gap (−0.03) with it. The data's score gap, 0.289 SD at FTE −0.018 and growth 0.003, must therefore come from household composition.
- *U.* Moving costs in utils release poor households and give the best score (S1·U, 279). But they remove the rise of mobility with own ability, which the criterion written for this risk rejects.
- *E.* The BA amenity matches V6a but carries BA teachers (87% BA) to the suburb, so it fails allocation by a wide margin.
- *Outcome of round a.* No candidate meets the criteria, and C4′ stays the development candidate. In the follow-up round, S1·R·E meets every criterion except A5's grid check ([below](#follow-up-round-2026-10-15b-a-non-pecuniary-staffing-closure)).
- *Hold-out.* The sealed B1 (BA share by residence) has not been opened: the repository's standing instruction requires the authors' explicit go-ahead (amendment 5). Model counterparts range from +0.007 (C4′) to +0.30 (S1·E) and +0.57 (S1·R·E).

**Persistence and family inputs** (exploratory, `exp-1015/explore/`). Raising $\rho_z$ from 0.58 to 0.90 at fixed ϑ, with $s_z$ held, moves V6a by −0.004 at C4′ and at S1, V6z by −0.008 and −0.012, and the score gap by 0.02–0.03. A family component known to parents works through the same predictable-ability term, so this bounds it from above. The suburb's school quality is worth about 0.002 utils to parents, against a taste scale $\sigma_\nu$ = 0.25. The reason is that λ is pinned by the BFM WTP and $\Delta\log Q$ by SEDA growth. No transmission mechanism that runs through school quality can amplify a force that small, so shared family inputs are not the next candidate.

#### Follow-up round 2026-10-15b: a non-pecuniary staffing closure

The round is informed by round a: its pre-registration cites those results. Files: `runs/experiments-2026-10e/` (PREREG, LOG, `scores_all.md`, `scores_profile.md`, `scores_nz9.md`; untracked); fits in `runs/exp-1015b/`; code `runs/_code/r1015r`.

**Design.** The data fill suburban positions at equal pay (salary +0.009, FTE −0.018), even though teachers live disproportionately in the suburb (+0.298 per employed resident). The closure **R** therefore puts the staffing wedge in non-pecuniary terms. It is teachers' value of a suburban teaching job, $b_T$: the existing `Params.BT`, now the 27th entry of ϑ (note §12), fitted to FTE while $\delta_\kappa$ stays on salary. It is a reduced form of rationed positions or of workplace preferences. Candidates: S1·R and S1·R·E (with ζ_BA ↔ V6a), under round a's criteria.

**S1·R** (exact, b_T −0.059) fails A1 and A2, as pre-registered. Like SC it removes the excess suburban staffing, and with it the school-quality part of the score gap (−0.030). It creates no sorting. Unlike SC, it needs no suburban pay cut.

**S1·R·E** is exact at ζ_BA = 1.3945, b_T −0.345, δκ −0.108 and c_C 1.23.
- *How the fit was found.* The LM crept along a ridge (ζ_BA with the college cost c_C that holds the BA share). So the fit was found through a profile: ζ_BA fixed on a grid, the other 19 targets fitted exactly, and V6a(ζ_BA) read off.
- *V6a saturates.* It is −0.175, −0.180, −0.183, −0.186, −0.187 and −0.188 at ζ_BA 0.90, 1.00, 1.10, 1.25, 1.40 and 1.50. Its slope at the root is −0.0075 per util, so one SE of V6a spans about 2 utils of ζ_BA.
- *Confirming the fit.* A secant step and a re-evaluation of the pre-registered case at the root give criterion 2.3e−15 over its 20 targets.

The other targeted and scored results:
- **Sorting** (z in parentheses): earnings 0.201 (+5.3), poverty −0.099 (−1.1), scores 0.398 (+3.4), V6z −0.225 (−0.1).
- **Allocation:** growth −0.0021 (−1.7). FTE and salary are targeted, and payroll follows from them.
- **Supply:** own-location elasticity 3.47, small-district elasticity 4.67.
- **Teachers:** latent z 0.546; within-BA gap −0.13.
- **Score:** $S_{1015}$ = 105.1, against C4′'s 315.1.

S1·R·E meets A1–A4, A6 and A5's convergence conditions (criterion 2.3e−15, floor mass 1e−94, stationarity 2.1e−5). **It fails A5's grid check.** Re-solved at Nz = 9 with the same ϑ, the score gap moves −0.32 SE and SEDA growth −0.26 SE, against a limit of 0.25; V6z moves +0.24 and V6a +0.13. Its strong ability sorting needs a finer ability grid than five nodes.

Round b's PREREG writes the grid check into A5 "for a selected candidate". Round a ran it only "before adoption". Read strictly, S1·R·E fails A5, so no candidate meets A1–A6 and **C4′ stays the development candidate**. S1·R·E is the best-scoring candidate, and the only criterion it fails is A5's grid check.

**Checks of S1·R·E** (§5 item 5, run for the best candidate):
- *Grid.* It fails at Nz = 9, as above. C4′ passes the same re-solve, with no scored moment moving more than 0.069 SE, so the sensitivity comes from S1·R·E's strong ability sorting: the children's log-ability gap is 0.41 SD, against 0.01 at C4′.
- *Identification.* The standardized Jacobian's condition number is 2,320, against C4′'s 56. The smallest singular value is 0.50, against 7.0 for the next. ζ_BA and c_C are almost collinear with the other columns (R² = 1.000), and the effect the others cannot mimic is only 0.58 and 0.99 box widths; every other parameter is at 7.5 or more.
- *Multistart.* Eight LM polishes at the root, with every other parameter perturbed by ±15%, all return to the same solution: ϑ within 2.6e−10 box widths, scored moments within 1e−8 SE. With the strictly decreasing profile, the fit is unique in these neighbourhoods. Its weakness is a flat direction, not a second solution.
- *Finer grid.* The ζ_BA profile was re-fitted at Nz = 9, with the other 19 targets exact. V6a is −0.18657, −0.18690 and −0.18716 at ζ_BA 1.3945, 1.45 and 1.50, so the Nz = 9 root lies at ζ_BA ≈ 1.47, inside the box but close to its bound.
  - Along that profile the scored moments match the Nz = 5 fit: V4 0.397–0.398, growth −0.0021 to −0.0027, V1 0.200–0.201, V6z −0.220 to −0.222. $S_{1015}$ is 104.7–106.7, and the points pass A1–A4 and A6.
  - So the grid failure reflects how the coarse grid maps ϑ to moments, and it moves the weakly identified ζ_BA by about 0.08 utils. The fitted moments are robust to the grid. That covers both S1·R·E's successes and its validation failures: teachers +1.57 and BA share +0.57 at Nz = 9.
  - Re-fitting at Nz = 9 and checking at Nz = 13 would repair A5 numerically. That step is informed by the failure, so it was not run as part of the pre-registered selection.

**What its validation says.** E and R are reduced forms, and the untargeted moments show them doing implausible work.
- *Teachers.* They are 87% BA, so they live with other BA holders in the suburb and commute back to city schools.
  - Teachers per employed resident +1.54 (data +0.298).
  - Teachers' net commuting +1.57 (+0.075).
  - Teacher crossing share 0.29 (0.084).
  - To hold staffing, b_T must be worth about 30 log points of suburban pay (b_T C/(μy)). The PREREG expected +0.4 and +0.2 to +0.35 for the two residence moments.
- *Sorting overshoots in income and scores.* BA-graded sorting carries more income and ability than the data's parental-income gradient implies.
- *Teacher premia rise to +0.13/+0.24* (data +0.06/+0.09). The pay level offsets the suburban workplace penalty.
- *Directional mobility by own AFQT becomes too sorted.* City→suburb is 0.12 and 0.57 for the bottom and top terciles (data 0.28 and 0.51). The own-AFQT move gap is +3.0 pp against +7.8.
- *ζ_BA ≈ 1.39 utils* is 5.6 σν and weakly identified.
- *The BA-share counterpart is +0.57,* against C4′'s +0.007. The sealed B1 tests exactly this; it has not been opened (amendment 5; A7 waits for the authors' instruction).

**Reading.** S1·R·E shows what the model needs: a sorting force that reaches V6a and V6z with poverty, together with staffing held by something other than pay. It also shows what the next mechanism must avoid. It should sort households by income without drawing teachers' residences five times past the data, and without overshooting earnings and scores.

#### Round 2026-10-15c: income-graded sorting (Y) and teacher demand (D)

The round follows the [accepted development plan](#accepted-development-plan-2026-10-15).
- **Files.** Pre-registration (amendments 1 and 2), case lists, working log and the bounded-test script are in `runs/experiments-2026-10f/` (untracked). Outputs are in `runs/exp-1015c/`; final scores in `runs/experiments-2026-10f/scores_final.md`. Code snapshots, all in `runs/_code/`:
  - `r1015c1`: the fits.
  - `r1015c2`: the robust closure update; S1·Y·D00's fit, the Nz = 13 re-solves and the re-evaluations.
  - `r1015c3`: r1015c2 plus the review fixes; its bitwise and closure tests, the C4′ closure check and the smoke test.

  The main tree equals r1015c3; the pre-round tree is frozen in `runs/_code/pre-20261015c`, and r1015c3 is bitwise identical to it with the switches off.
- **Switches.** Both are off by default and bitwise-inert at C0, C4′ and S1·R (every moment key identical).
  - **Y**, `Params.By` with `lyref`, ϑ entry 28 `ζ_y`: the suburb's value rises by ζ_y per log point of the node's predicted pre-tax income ŷ. ŷ is constant within a node, so Proposition 2′ and the X_O* collapse hold.
  - **D**, `Params.fte_rule`: positions per pupil follow a rule, and b_T becomes the rationing price that `solve_ge` solves so the FTE gap equals the rule. With the rule at −0.0177 it reproduces S1·R (b_T −0.0593 both ways). D0 sets the rule to 0, so FTE becomes validation.
- **Designated criteria, added to A1–A8:** teachers' net commuting (+0.075, |z| ≤ 3), teacher crossing share (×½ to ×2 of 0.084), commuting directions (×½ to ×2) and the school-quality WTP elasticity (≤ 1.22). The per-employed-resident gap (+0.298) is reported, not designated. The identity net commuting = residents gap − FTE gap + Δlog(employed residents per pupil) puts the last term at −0.24 in the data, and the model, with one child per adult, cannot reproduce it.
- **Bounded test** (S1·R's aggregates fixed; ΔB, r_m, b_T, κ_c and c_C re-matched; `runs/exp-1015c/bounded/`). At V6a = −0.187:
  - **Y** needs ζ_y = 0.27. It leaves teachers where S1·R has them (net commuting −0.01, crossing 0.107), but V6z is only −0.05 and V4 0.05, and V1 overshoots (0.166).
  - **E** saturates at −0.167 and moves teachers' residences 4.6 times past the data.
  - **Z**, ability-graded, overshoots V4 (0.52).
  - Income grading sorts on income, not ability. Part of the V1 overshoot is a concept gap: V6a is measured on family income, so household structure and race are in the data's gradient but not in the model's.
- **GE fits.** All are exact at Nz = 9 (criteria below 1e−16) and pass A5's re-solve at Nz = 13 (largest move 0.08 SE). D cases run with the closure; † marks a targeted moment.

| | C4′ | S1·D0 | S1·Y | S1·Y·D0 | S1·Y·R | S1·Y·D00 |
|---|---|---|---|---|---|---|
| S_1015 (k) | 315.1 (10) | 341.8 (10) | 810.4 (11) | **151.6** (11) | 133.9 (12) | 153.9 (10) |
| ζ_y; b_T | —; 0 | —; −0.047 | 0.353; 0 | 0.231; +0.058 | 0.244; +0.051 | 0.229; −0.029 |
| V1 earnings 0.112 | 0.034 | 0.025 | 0.159 | 0.169 | 0.168 | 0.170 |
| V3 poverty −0.089 | −0.023 | −0.017 | −0.050 | −0.074 | −0.071 | −0.074 |
| V4 scores 0.289 | 0.082 | 0.025 | −0.182 | 0.196 | 0.152 | 0.187 |
| V6a −0.187 | −0.034 | −0.025 | † | † | † | † |
| V6z −0.222 | −0.007 | −0.006 | −0.054 | −0.043 | −0.045 | −0.043 |
| FTE −0.018 | +0.020 | 0 (rule) | −0.153 | 0 (rule) | † | 0 (rule) |
| growth 0.003 | 0.013 | 0.0025 | −0.052 | 0.021 | 0.012 | 0.019 |
| payroll −0.009 | 0.029 | 0.009 | −0.145 | 0.009 | −0.009 | 0.069 |
| T1 net commuting 0.075 | −0.023 | 0.006 | 0.019 | −0.044 | −0.037 | −0.024 |
| ε22 (≤ 3.7) | 13.2 | 3.62 | 3.87 | 3.70 | 3.71 | 3.70 |
| fails | baseline | A1, A2 | A1–A3, A6‼ | A3 (growth z +6.0), T1 (z −3.1) | A6‼ (3.715) | A3 (growth, payroll) |

Under D the FTE gap equals the rule by construction. Its z (+1.4) tests the common positions-per-pupil norm, and S1·D0's lower growth comes from setting FTE to 0 rather than to −0.018. S1·Y·D00's salary gap is not scored: +0.069 (z +6.5).

- **Selection (pre-registered).** No candidate meets every criterion, so C4′ stays the development candidate. The best-scoring candidate without a severe failure is S1·Y·D0: S_1015 151.6 against C4′'s 315.1. B1 stays sealed.
  - The outcome is close to a knife-edge. S1·Y·R scores lowest (133.9) and fails only A6, by 0.015 (ε22 3.715 > 3.7), which counts as a severe failure under the pre-registration.
  - C4′ stays by default, although it fails A6 itself (ε22 13.2).
- **Reading.**
  - *Y needs a demand closure.* Alone, it prices teachers out of the suburb (FTE −0.153, growth −0.052). PREREG expected the opposite sign, as under E.
  - *With D0 or R, Y matches the targeted V6a and, untargeted, most of V3.* V1 overshoots by 3.4 SE, and V6z stays at z ≈ +5 against the all-race target. The race concept is discussed below.
  - *Growth overshoots through teachers.* Of S1·Y·D0's 0.196 score gap, 0.081 is composition and 0.115 is school quality.
    - With ψ_a = 0 and FTE fixed by the rule, Q can differ only through teachers' human capital. Suburban teachers' is 0.10 log points higher; without Y the gap is at most 0.02, and SEDA growth allows about 0.015.
    - The likely route is that higher-h teachers have higher predicted income, live in the suburb and mostly work there. It is not isolated yet.
    - The same gap shows in pay: holding the salary gap needs δκ ≈ −0.066.
    - The closure's shadow price is positive (+0.058), not the expected −0.1 to −0.4.
  - *Pay.* S1·Y·D00 shows that, under Y, the suburb's salary gap would be 0.069 without δκ ≈ −0.066.
- **Numerics.**
  - The first closure (r1015c1) could lock into a 2-cycle (S1·Y·D00's start). r1015c2 replaces it with a robust update: the secant is used only when the aggregates have settled, the slope doubles on growing sign flips, and the slope is bounded at 48.
  - The r1015c1 fits re-evaluated on r1015c2 agree to 4e−6.
  - From a cold start at C4′ (∂FTE/∂b ≈ 27), r1015c3 converges in 57 and 50 iterations (rules −0.0177 and 0).
  - With the switches off, the default model at L = 1 and 2 is bitwise identical under r1015c3 and pre-20261015c (smoke test, `tests/smoke_l12_*.txt`).
- **Review.** An Opus review with adversarial verification confirmed four findings and refuted three. The confirmed ones are the closure cycle, an L = 1 crash, inert `--externals` and a missing ζ_y display. All are fixed in r1015c3.
- **Diagnostic after the round: race composition.** The sorting targets include between-race composition, and the model has no race. The round's working log has the tables, scripts and caveats (`runs/experiments-2026-10f/race_concept/`; they read no sealed file, compute no BA statistic, and were checked by a second review).
  - *V6z.* NLSY79's own-AFQT gradient is ≈ 0 among non-Black non-Hispanic youth (−0.020, SE 0.039) and −0.14 to −0.19 among Black and Hispanic youth. Pooled within race it is −0.05 with 1979 shares and −0.08 to −0.10 with 2018 shares: 22–45% of −0.222. With 2018 shares it still separates C4′ (≈ +2.3 SE) from the Y fits (≈ +1 SE).
  - *V4.* SEDA's score gap is ≈ 0 for white students and 0.16–0.21 SD for Black and Hispanic students. Pooled within race it is ≈ 0.10 (SE 0.023): about a third of 0.289. S1·Y·D0's 0.196 overshoots that by ≈ 4 SE.
  - *V5.* Growth is ≈ 0 pooled within race.
  - *Covariates.* Household income and child-poverty gaps (total-population covariates) keep about three-quarters of their size within race.

  Part of the V4 and V6z shortfall of a raceless income-sorting model is therefore one of concept. Race composition does not explain the growth overshoot, which misses by about 6 SE against either concept. S1·Y·D0's composition part (0.081) is close to the within-race composition the data imply (≈ 0.09–0.10). Whether race explains the V1 overshoot depends on a within-race V6a, which has not been measured; household structure is the more direct candidate. The pre-registered selection is unaffected; [§5](#next-round-proposed-after-2026-10-15c) has the proposal.

### Round 2026-10-16: measurement concepts, the teacher-quality route and a simpler comparison

This round implements [§5's accepted sequence (2026-10-16)](#accepted-preferences-and-next-sequence-2026-10-16).
- **Files.** The pre-registration was written before any new statistic or fit. It, its three amendments, the case lists, scripts, working log and final scores (`scores_1016.md`) are in `runs/experiments-2026-10g/` (untracked). Outputs are in `runs/exp-1016/`.
- **Code.** `runs/_code/r1016a` is r1015c3 plus a diagnostic switch, a measurement choice and new unscored moments, all inert by default. It reproduces r1015c3 bit for bit in 15 same-node pairs. The five S fits (P·D0, P·Y·D0, P·Y·D0·rp04, P·TB·Y·D0 and M·Y·D0·rp0), their Nz = 13 re-solves and `reeval_pre/` ran on r1015c3, as Amendment 1 allows. The ρ fits (the selection among them) and their Nz = 13 re-solves, TX-M and TX-P with theirs, the T diagnostics, `reeval/`, `jac/` and `ms/` ran on r1016a, which the main tree now equals.

The plan, as pre-registered:
- **Measurement.** Four concepts for the sorting moments:
  - O, the targets;
  - R, pooled within race, a bound;
  - I, per-adult family income for V6a and V3, which matches the model's one-adult households;
  - RI, both.

  V1, V3 and V6a are new measurements, from ACS district tables by race and the 2018 PUMS. Every fit is re-scored under each concept as a diagnostic. Only I could serve as a refit target, because R would need a within-race first stage.
- **Teacher-quality route.** New unscored moments: teachers' human capital, pay and predicted income by residence and by workplace, and a decomposition of the teacher h gap. The data checks are PUMS teacher-pay contrasts. Fixed-ϑ re-solves switch the income taste off for teachers (`lyT_fixed`).
- **Simpler comparison and block removal.** Refits, all but one without college and licensure. P is the core model with the S1 split. The fits are:
  - P·D0, the closest to September;
  - P·Y·D0, alone and with r_p = 0.04;
  - P·TB·Y·D0, with the 2026-10-02 teacher block TB in place of M3;
  - M·Y·D0 without r_p.

  Round c's S1·Y·D0 and S1·Y·R are the college (M) family at r_p = 0.04 (S1·Y·D0 = M·Y·D0·rp04, as in the PREREG). The CFR variants M·Y·D0·ρ and M·Y·R·ρ are those two fits with ρ = 0.3.
- **CFR concept.** In the literature, teacher effectiveness correlates only about 0.17–0.32 with pay-relevant characteristics. The variant reads CFR with ρ = 0.3 (`Measurement.cfr_rho`), with no new parameter.
- **Criteria.** Those of round 2026-10-15c, with three pre-registered changes and one new criterion:
  - Without college, A4's within-BA part is n/a.
  - An overidentified fit meets A5's criterion test by LM convergence (relative change < 1e−6 at the last iteration). That is the polish's own stopping tolerance, so the test shows only that the run stopped by convergence rather than at the iteration cap or the damping limit; the multistart is the evidence of a minimum.
  - k = free parameters − 8. For exactly identified fits this is the old rule (active targets − 8); it gives the overidentified fits (P·TB·Y·D0, the selection and TX-P) k = 4 rather than 5.
  - New criterion G1: the gender gap may not worsen beyond C4′'s |z| + 1.

  Selection is under O and prefers a qualifier with fewer free parameters unless the richer one lowers S_1015 by at least 10. B1 stays sealed.

**Selection (pre-registered, under O): P·TB·Y·D0·ρ.** It is the first candidate of these rounds to meet every criterion, under the round's rules for fits without college and for overidentified fits (round c's A4 and A5 would fail it: it has no within-BA gap, and its criterion is 1.27). It replaces C4′ as the development candidate. It is not adopted: §5 item 4's remaining checks come first, and the September fit stays the reference.
- *What it is.* The core model plus four pieces:
  - the S1 split (ρw = 1, κ_c);
  - the income taste Y (ζ_y);
  - the D0 staffing closure;
  - TB: teaching requires s_T ≥ 0.642 and carries a non-pecuniary cost c_T + c_Tz ln z/s_z (c_Tz per SD of ln z), fitted to the two teacher premia and to teachers' latent z.

  The CFR bridge uses ρ = 0.3. The fit has 12 free parameters (C4′ 18, S1·Y·D0 19) for 13 targets, criterion 1.27.
- *Checks* (§5 item 4).
  - Nz = 13 moves no scored moment by more than 0.022 SE.
  - The standardized Jacobian has full rank, with condition number 22.4 (September baseline 30.3, C4′ 56). Its most collinear columns, r_m and ΔB, still have unique effects of about 10 box widths.
  - Eight LM polishes from ±15% perturbed starts all return to the fit: ϑ within 5e−5 box widths, criterion within 9e−7.
  - In equilibrium (the fit's `--consistency` report), the first stage's aggregates hold:
    - pooled non-teacher 90/10 3.698, against the first stage's 3.735 and the data's 3.737;
    - non-teacher occupation shares within 0.0064;
    - teachers' 90/10 2.767 against 2.773;
    - the NLSY slope and mother–child ρ within 0.03 SE.

    Cell wages (weighted correlation 0.112; C4′ 0.102, September 0.091) and the gender gap (0.388 against the report's 0.103; C4′ 0.356) are still missed, so this check stays open.
- *Lower score, not selected.* S1·R·E scores lower (105.1) but fails T1–T3 severely, as well as A5's grid check.

| | C4′ | S1·Y·D0 | P·TB·Y·D0 | **P·TB·Y·D0·ρ** | M·Y·D0·ρ |
|---|---|---|---|---|---|
| free (k) | 18 (10) | 19 (11) | 12 (4) | **12 (4)** | 19 (11) |
| S_1015 | 315.1 | 151.6 | 131.5 | **114.6** | 137.9 |
| β; ζ_y | 0.239; — | 0.241; 0.231 | 0.280; 0.290 | 0.084; 0.315 | 0.072; 0.279 |
| V1 earnings 0.112 (0.017) | 0.034 | 0.169 | 0.168 | 0.166 | 0.165 |
| V3 poverty −0.089 (0.009) | −0.023 | −0.074 | −0.069 | −0.064 | −0.066 |
| V4 scores 0.289 (0.033) | 0.082 | 0.196 | 0.202 | 0.116 | 0.115 |
| V6z −0.222 (0.036) | −0.007 | −0.043 | −0.044 | −0.046 | −0.046 |
| growth 0.0031 (0.0030) | 0.0127 | 0.0210 | 0.0220 | 0.0054 | 0.0053 |
| teacher premia m/f 0.056/0.086 | −0.10/0.00 | −0.12/−0.01 | † | † | −0.11/−0.01 |
| V11 gender gap 0.105 (0.05) | 0.356 | 0.357 | 0.389 | 0.388 | 0.358 |
| T1 net commuting 0.075 | −0.023 | −0.044 | 0.008 | 0.014 | −0.044 |
| ε22 (≤ 3.7) | 13.2 | 3.70 | 3.49 | 3.51 | 3.72 |
| teachers' latent z (SD) | 0.551 | 0.553 | 0.609 | 0.609 | 0.553 |
| teacher h gap by workplace | 0.020 | 0.101 | 0.084 | 0.076 | 0.088 |
| fixed-workplace pay contrast 0.021 (0.009) | 0.029 | 0.086 | 0.082 | 0.073 | 0.074 |
| fails | baseline | A3, T1 | A3 (growth) | **none** | A6‼, T1 |

Notes:
- V6a (−0.187) is targeted in every column except C4′'s (−0.034).
- FTE is 0 under the D0 rule (C4′ +0.020), and payroll is +0.009 (C4′ +0.029).
- † marks a targeted moment.
- Teachers' latent z, the teacher h gap and the fixed-workplace pay contrast are not in S_1015. Latent z is A4's criterion and a target of the TB fits.

- *Remaining misses.* The selected fit misses V4 (z −5.3), V6z (+4.9), V1 (+3.2) and the gender gap (+5.7, within G1's limit).
  - At a fixed workplace, the model still sorts teachers by pay-relevant human capital about 3.4 times as strongly as the PUMS shows (0.073 against 0.021 (0.009)).
  - ρ fixes growth by lowering β, not by removing that sorting.

**Block removal** (refits; the change in S_1015 when the block is removed):
- *College and licensure (M3).* Replacing M3 with TB lowers S_1015 by 19.1 with 7 fewer parameters (M·Y·D0 at r_p = 0 → P·TB·Y·D0).
  - So the preferred simplification costs little fit. TB targets the premia and teachers' latent z, which M3 produced untargeted, so most of the gain (−14.1) is in the teacher-pay block. Without that block, which is the comparison the PREREG requires for TB against M3, S_1015 still falls by 5.0 (135.3 → 130.3): seven fewer parameters (−14 in 2k) outweigh a rise of 9.0 in Σz² in the other blocks.
  - Without either block (P·TB·Y·D0 → P·Y·D0), S_1015 rises by 404.5. The teacher-pay block rises by more than that (+444.1); S without that block falls by 39.7 (130.3 → 90.6). Teachers are then negatively selected (latent z −0.29, A4 ✗) and their premia fall to −0.72/−0.63.
- *Y.* +347.6 without college, +190.1 with it.
- *D0.* +658.8: without a staffing closure, Y prices teachers out of the suburb (S1·Y·D0 → S1·Y).
- *S1.* The clean pair (exp-1015/s1 → C4′) is −78.6. S1 alone (393.7) is worse than C4′: it needs a staffing closure.
- *ρ.* +16.9 at P·TB·Y·D0: growth z goes from +0.8 to +6.3 and V4 z from −5.3 to −2.7. In the M family, removing ρ raises S_1015 by 13.7 (M·Y·D0·ρ → S1·Y·D0) but lowers it by 22.3 (M·Y·R·ρ → S1·Y·R). At S1·Y·R the growth miss is only z +3.1, so ρ's cost in V4 (z −4.2 → −6.6) dominates.
- *P·D0*, the specification closest to September (9 parameters), scores 883.5.

**Measurement concepts** (diagnostic; selection stays under O):

| moment | O | R | I | RI |
|---|---|---|---|---|
| V1 | 0.112 (0.017) | 0.049 (0.013) | = O | 0.049 |
| V3 | −0.089 (0.009) | −0.051 (0.006) | −0.085 (0.009) | −0.051 (0.007) |
| V4; V5 | 0.289; 0.003 | 0.100; 0.001 (seen) | = O | = R |
| V6a | −0.187 (0.017) | −0.110 (0.014) | −0.173 (0.016) | −0.103 (0.014) |
| V6z | −0.222 (0.036) | −0.099 (0.040) (seen) | = O | = R |
| S_1015: C4′ | 315.1 | 143.3 | 299.9 | 135.3 |
| S_1015: S1·Y·D0 | 151.6 | 251.6 | 151.1 | 255.0 |
| S_1015: P·TB·Y·D0·ρ | 114.6 | 160.0 | 113.0 | 165.3 |

- *I* (per-adult family income, I1, the primary) barely changes the targets (V6a ×0.92, V3 ×0.95), so the I refit was not triggered.
  - The pre-registered sensitivity I2 pairs each child with each co-resident parent and ranks by that parent's own earnings, which is the model's adult–child pair taken literally. It flattens V6a to −0.110 (0.011), ×0.59 (×0.58 against O on the same own children), as much as R does (×0.59).
  - I2 triggers no refit, but whether income is the family's or the individual's matters for V6a as much as race does.
- *Under R*, the income-taste fits (the 11 selectable Y fits; the teachers-exempt diagnostics TX-M and TX-P aside) overshoot V1 (+8.3 to +9.3 SE; +8.8 at the selection) and V6a (−5.5 SE, by construction, since Y targets the O value). The fits with a staffing closure also overshoot V3 (−2.0 to −5.0 SE; −2.2 at the selection).
  - Only the three ρ = 0.3 fits, the selection among them, fit V4, V5 and V6z within about 1.3 SE (V6z +1.29 to +1.33).
  - At ρ = 1 the closure fits overshoot V4 by 1.5–5.0 SE and growth by 2.3–7.1 SE (S1·Y·D0 +4.2 and +6.0, as the PREREG expected). S1·Y, which has no closure, undershoots both by 12–16 SE.
  - C4′, which barely sorts, scores best there.
  - So between-race composition decides how much income sorting the targets require. At the selection, V3 and V4 lie between the two concepts, V6a is at O (targeted), V1 exceeds both (0.166 against 0.112 and 0.049), and V6z is weaker than both (−0.046 against −0.222 and −0.099).
  - R pools V1 and V3 with national group shares, as §M specifies (50 states, DC and Puerto Rico; without Puerto Rico V1_R is 0.0004 lower and V3_R 0.0003 less negative). The first computation used the partition's shares (0.053, −0.053); it is kept as a sensitivity (`scores_1016_partition_shares.md`).
  - *Cross-checks* (PUMS, reported only): within race, V1 is 0.30 of its all-race value on the PUMS (+0.028 of +0.093), against 0.44 by the district route. The PUMS within-race V3 is −0.055 (0.007), against the district route's −0.051 (0.006).
- *Teacher pay* (PUMS 2018, age- and sex-adjusted log annual wage, suburb − city):
  - by residence +0.025 (0.017);
  - by workplace +0.009 (0.023);
  - at a fixed workplace +0.021 (0.009);
  - other workers by residence +0.050 (0.017).

  The workplace contrast is pinned by the targeted salary gap. The fixed-workplace contrast is the discriminating untargeted check.

**Teacher-quality route.**
- *Source.* At S1·Y·D0, the workplace gap in teachers' mean log h is 0.101; S1·D0, which has no Y, gives 0.014.
  - About 70% of the gap is the occupational shock ϵ_T. Birth-location Q contributes 12% and ability 5%.
  - By residence the gap is 0.128, with the same shares (ϵ_T 70%, Q 12%). At the selection it is 0.096, and ϵ_T alone gives 0.098 (ability, −0.010, offsets Q and investment).
  - Occupation is chosen per birth location before residence, on inclusive values. A suburban-born household mostly stays, so the suburb's taste enters both its options, and teaching gains ζ_y(ln ŷ_T − ln ŷ_O). The suburban-born therefore select into teaching on ϵ_T.
  - The residence gap (0.128) exceeds the workplace gap, so a hiring margin on crossers is not indicated (H-hire not triggered).
- *Teachers exempt from the income taste* (diagnostic) reverses the sorting instead of removing it.
  - At fixed ϑ the workplace gap is −0.141 and growth −0.025. Refitted, the reversal stays: −0.222 with college (TX-M, S_1015 417.7) and −0.293 without it (TX-P, 656.6). Both refits pass the Nz = 13 check (at most 0.024 and 0.025 SE).
  - Under D0 the closure absorbs the taste level, so T-a (lyT_fixed = lyref) ≈ T-b: G_w −0.143 against −0.141 at S1·Y·D0, and −0.197 against −0.197 at P·TB·Y·D0. Under R, where b_T is a fitted parameter and is not re-solved, it does not. At S1·Y·R, T-a gives G_w −0.070 with FTE +0.139 and growth +0.050, while T-b's growth of +0.002 comes with FTE +0.051.
  - With the gradient removed only from the teaching option, teaching's relative gain falls with the market option's income, so low-income suburban-born households enter teaching.
  - The route rule reads "confirmed" only on its one-sided wording, because the rule did not anticipate an overshoot. The evidence for the route is the decomposition together with S1·D0.
- *Reading.* Teacher quality by location follows the difference between the income grading of the teaching and the market option. Equal grading gives +0.101 and none gives −0.141 (at S1·Y·D0).
  - By linear interpolation between the base and T-b (not a model run), grading teachers at roughly 60–80% of non-teachers' would put the workplace gap near zero, and growth and the fixed-workplace contrast near the data: 58–71% at S1·Y·D0, 70–79% at P·TB·Y·D0 (both ρ = 1; there is no T-b run at the selection).
  - A household model would dilute the own-income gradient of both options, so where it lands needs a refit.

**CFR concept, ρ = 0.3.** β falls to ×0.30 in every fit, so school quality explains less of the score and growth gaps. At P·TB·Y·D0, growth z goes from +6.3 to +0.8 and V4 z from −2.7 to −5.3. In the college fits the own-location elasticity ends above A6's bound (3.72 and 3.73, severe): ρ pushes S1·Y·D0 past it (3.699 → 3.716 in M·Y·D0·ρ), while S1·Y·R was already above it at ρ = 1 (3.715 → 3.734 in M·Y·R·ρ). In P·TB·Y·D0, the only specification with a Jacobian at both values of ρ, ρ also sharpens β's identification: β's unique norm rises from 7.0 to 23.4.

**Review.** An Opus review with four independent auditors re-derived the scores, criteria, concept values (then with partition shares) and route statistics that were available before TX-M finished, and found no blocker. A second, read-only verification (2026-10-17) re-derived the national-share concepts and all 21 candidates' scores, criteria and block-removal rows. It found no error in any score or in the selection. Its documentation corrections are applied here, and the two TX re-solves at Nz = 13 it asked for were run. The first review led to these corrections:
- the national shares for R;
- the inventory fits S1·R·E and C1 added to the table;
- the clean S1 removal;
- the narrower readings of the route verdict and of the exemption above;
- a record that Amendment 2 followed login-node subset tests, without effect on any outcome.

The working log has the errata.

**Open decisions.**
1. *Race concept.* Under O the selection misses V4 and V6z by about 5 SE. Under R it fits them but overshoots V1 and V6a (V6a by construction, since it is targeted at its O value). A race-consistent target set needs a within-race first stage, or a group dimension in the model.
2. *Teacher sorting.* The remaining untargeted teacher-sorting miss is the fixed-workplace pay contrast, at 3.4× the data. By the interpolation above (at the ρ = 1 fits; not a model run), teachers' location taste would have to be about 60–80% as income-graded as non-teachers'. Household structure, with spouses' income in the location choice, is the structural candidate; a partial-grading re-solve at fixed ϑ would be a cheap first check of it. The I2 sensitivity shows that the V6a target itself depends on household structure.
3. *Adoption.* Three checks remain before P·TB·Y·D0·ρ could replace the September baseline: sample and payroll alignment, the in-equilibrium first stage (it holds the first stage's aggregates but misses the gender gap and cell wages; see *Checks*), and the full bootstrap. Opening B1 is the authors' call.

### Fertility shock (2026-10-18)

This round adds a binary child shock: whether an adult has a child, drawn with an exogenous probability at the transition to adulthood together with the location taste shocks, acting as a 0/1 multiplier on the altruism term, with the probability set to the empirical fertility rate. The model was then re-estimated. The intent is a group of adults who choose a location only for taxes, amenities and their own tastes, not for their children's schooling.
- **Files.** `runs/fertility-20261018/` (untracked): `LOG.md` has the specification fixed before the runs, every command, job ID and output. The code before the change is frozen and hash-listed in `runs/_code/pre-fertility-20261018/`. The model spec note is unchanged under the 2026-10-18 policy; the switch is documented here and in the header and §3d of `spatial_continuous.jl`.
- **Specification.** `Params.pkid` is an external input, with 1 (the default) as the old model.
  - At the transition to adulthood, after occupation and (s, e) and with the location taste shocks ν, each young adult draws d ~ Bernoulli(pkid). Parents value a location by μ log C + Λ(z, l′) + taste terms. The childless drop Λ and keep everything else: taxes, housing and moving costs, ΔB, and the income and education tastes where they are on.
  - Occupation and (s, e) are chosen before d is known, on pkid·V̄₁ + (1 − pkid)·V̄₀. Proposition 2′'s Ξ uses the mixed location probabilities.
  - Adults (workers, taxpayers, teachers) locate with the mixed probabilities. Each parent has 1/pkid children, which keeps one child per adult on average. Children are schooled where their parent lives, so Φ, pupils, M and Q follow the parents' probabilities.
  - The switch composes with the split, college, the income taste Y and the D closures.
  - Altruism is per parent. A parent has 1/pkid children but values Λ once, which λ absorbs under the linear warm glow (ψ = 0).
- **Input.** pkid = **0.802** (SE 0.005, n = 8,298): the NLSY79 share of adults of both genders who ever have a biological child, last observed at age ≥ 45, with last-round weights. That is the cohort of the move-rate and mother–child ρ targets. Women 0.831, men 0.775; with 1979 weights 0.801, unweighted 0.818, on the T3 move-rate sample 0.810. NSFG 2015–19 (ages 40–49) gives 0.843 for women and 0.765 for men. Source: `data/spatial/nlsy_fertility.py`, [`estimates/nlsy_fertility.md`](../../../data/spatial/estimates/nlsy_fertility.md), SLURM job 6176235.
- **Moments under the shock** (the data targets are unchanged):
  - Adult and worker moments use all adults: teaching shares, teacher 90/10, salary and earnings gaps, CFR.
  - Child moments use children by parent: the enrollment gap (pupils), FTE per pupil, child poverty, the move rate by parental income, parental-income composition, mother–child ρ.
  - The move rate is the young's own migration, which is mixed.
  - WTP keeps BFM's mean over all households. Only parents pay; the childless contribute zero, and the denominator is mean consumption over all adults. Parents' own WTP share is reported as a new moment.
  - Tables 3 and 4 describe pkid = 1, where the two populations coincide.
- **Code checks** (`runs/fertility-20261018/tests/`).
  - At pkid = 1 the new code is bitwise equal to the frozen code on every moment: 190 at the baseline (job 6176947) and the development candidate's split at Nz = 5 (job 6176948).
  - At 1 − 1e−9 the moments are continuous to the solver tolerance (largest change 1.5e−5, targets 1e−10).
  - In a toy economy, the mixed value derivatives match finite differences (gradient 4e−10, Hessian 1e−7 relative).
- **Estimation.** The September problem is unchanged: 8 parameters, 8 targets, the same external block, first stage and frozen reference (C̄, h̄). LM polish from the baseline (job 6176950).

| | baseline (pkid = 1) | baseline ϑ at pkid = 0.802 | **refit at pkid = 0.802** |
|---|---|---|---|
| logκ̃; δκ; ΔB | −1.20377; 0.00451; 0.06617 | (same) | −1.20379; 0.00455; 0.06606 |
| β; **λ** | 0.22777; **0.12452** | (same) | 0.22777; **0.15537** (×1.248) |
| r_m; ωf; γ | 0.20593; 0.96644; 0.61939 | (same) | 0.20594; 0.96644; 0.61939 |
| criterion | 1.6e−19 | 0.278 (WTP −0.53 SE, 0.00477) | 7.5e−17 (3 iterations) |
| Jacobian condition number | 30.3 | | 30.1 |
| V1 earnings, median market (0.112) | −0.0102 | −0.0103 | −0.0102 |
| FTE per pupil (−0.018) | +0.0234 | +0.0234 | +0.0234 |
| SEDA growth (0.0031) | 0.0119 | 0.0119 | 0.0119 |
| V4 score gap (0.289) | 0.0605 | 0.0603 | 0.0605 |
| V3 poverty (−0.089) | +0.0024 | +0.0024 | +0.0024 |
| V6a; V6z (−0.187; −0.222) | +0.0108; +0.0027 | +0.0108; +0.0027 | +0.0108; +0.0027 |
| move by parental tercile (0.221, 0.226, 0.207) | (0.205, 0.216, 0.226) | (same) | (0.205, 0.216, 0.226) |
| adults; pupils in the city | 0.4070; 0.4070 | 0.4071; 0.4070 | 0.4071; 0.4070 |
| parents' share of adults, city; suburb | — | 0.8019; 0.8021 | 0.8019; 0.8021 |
| parents' own WTP share (BFM with children ≈ 0.0074) | (= WTP) | 0.00595 | 0.00742 |
| ΔΛ, suburb's school quality (utils) | 4.5e−4 | 4.5e−4 | 5.7e−4 |

The baseline column is `runs/exp-1016/reeval/c0`, the September fit re-evaluated on current code. At the refit every other moment moves by at most 3e−4, and most by less than 1e−4; that includes teacher premia, s_T/s_O, the gender gap and teachers' latent z. The largest change is teachers per employed resident, 0.0209 → 0.0212 against 0.298 in the data.

- **Checks at the refit.**
  - *Grids.* Re-solved at Nz = 9, Nz = 15 and nϵT = nXO = 96 (jobs 6177380–2), every target stays matched: criteria 4.6e−6, 9.3e−6 and 2.5e−6, largest residual 0.003 SE. The baseline's own grid checks gave 4.6e−6, 9.3e−6 and 2.4e−6. No validation moment moves by more than 0.0001.
  - *Multistart.* LM from the September multistart's 15 dispersed starts (`runs/exact-ms/`, job array 6177371) returns to the fit every time: ϑ within 5e−10, criteria at most 1.5e−17, 7–18 iterations. No second root.
  - *Solution.* Stationarity deviation 1.5e−5; the population share at the consumption floor is 6e−24.
- **Review.** An Opus reviewer read the code against the specification and confirmed the core: the value mixture, its derivatives, Ξ, the assignment of every object to adults or to children, composition with split, college, Y and D, and the pkid = 1 bit-for-bit argument.
  - It found three bugs at pkid < 1, all in diagnostics, now fixed:
    - The consistency report's mother–child ρ used the adults' sample (`occupation_consistency`).
    - The split's option values were weighted by the parents' residence probabilities (`option_values`).
    - The runner's Φ-stationarity residual used the adults' migration (`spatial_continuous_script.jl`).
  - No targeted or validation moment is affected. After the fixes, the bitwise checks were rerun (jobs 6178191–2) and both fits re-evaluated (`postreview/`, jobs 6178193–4): pkid = 1 is still bit for bit the frozen code (190 moments, bundled and split). The refit's moments are identical, and the development candidate's change only in the three option values, by about 1e−6.
  - Its design points, the WTP mapping and the per-parent altruism, are recorded above.
- **Reading.**
  - *The shock is almost neutral for location.* Altruism is a negligible location motive: the location-varying part of Λ, the value of the suburb's school quality, averages 4.5e−4 utils at the baseline and 5.7e−4 at the refit, against a taste-shock scale σν = 0.25. Removing it for 20% of adults shifts their suburban probability by about π(1 − π)·ΔΛ/σν ≈ 5e−4. So the childless live almost exactly where parents do: the parents' share of adults differs between locations by 0.0003 in logs. Pupils, Q, teachers and every sorting moment stay put. Location choice in the baseline already rests almost entirely on taste shocks, ΔB, taxes and moving costs, which is the margin the shock was meant to add.
  - *The only first-order effect is on λ.* With the WTP target a mean over all households and the childless paying nothing, model WTP falls to 0.802 times the target at fixed ϑ. The refit restores it by raising λ by 1/0.802 (×1.248 against ×1.247). λ has almost no effect on other moments (Jacobian column), so nothing else changes.
  - *BFM's WTP by family type.* The refit's parents' WTP, 0.742% of consumption, is close to BFM's households with children (about \$24.6, 0.74%, a computation from their Table 8). That agreement is largely arithmetic coincidence: BFM's share of households with children under 18 is 0.333, not 0.80. More importantly, their households without children still pay about \$17.2, 70% of what parents pay. So BFM's own heterogeneity is much weaker than the shock's 0/1 multiplier. A model in which the childless value school quality partly, for instance through resale value, would sit between the baseline and this experiment.
  - *Sorting misses unchanged.* V1, V4, V6a, V6z, growth and FTE are where they were; the shock does not address them.
- **Development candidate (P·TB·Y·D0·ρ, Nz = 9; diagnostic).** At its own ϑ (job 6177462), only WTP moves (×0.802, −0.53 SE); every other moment moves by less than 4e−4. Refitted (job 6177463, 2 LM iterations), λ rises from 0.0687 to 0.0857 (×1.248), and every other parameter moves by at most 2.1e−4 (ΔB; ζ_y 1.5e−4). The criterion is 1.2699 against 1.2700 and the condition number 22.4 against 22.4. S_1015, from round 2026-10-16's scorer run on the outputs, is 114.7 against 114.6; no scored moment moves by more than 0.01 SE, under any measurement concept. The parents' share of adults differs between locations by 0.0002 in logs. The income taste Y, which drives this candidate's sorting, is a location taste the childless keep.
- **Not done.**
  - A data counterpart for the new untargeted moment, children per adult by location: the model predicts no gap (0.0003). It needs a district-level ACS table of children or households with children per adult. The table of adults 25+ that was first considered also feeds the sealed B1 hold-out, so it was not opened.
  - A variant in which the childless keep part of Λ.
- **Decision.** None is needed for the baseline. Under the 2026-10-18 policy the September fit stays the baseline. This is a documented experiment and the model spec note is unchanged. Adopting pkid = 0.802 would change only λ.
- **Parents vs childless (2026-10-26, for the paper's authors).** Re-solves of the four fertility fits split into parents and the childless (`runs/fertility-20261018/LOG.md`, jobs 6475216, 6475218, 6475221–2; no refit). Under the uniform shock the groups coincide: suburb share 0.5930 vs 0.5926 at the baseline and 0.5936 vs 0.5933 at the development candidate, identical ability, income, consumption and teacher share, and the same suburb share by own-income tercile. With the data's ability gradient (pkid_z = −0.15) the childless are 0.15 SD more able and earn and consume about 3.2 log points more. At the development candidate the income taste then puts them in the suburb 0.5 pp more often, but within an own-income tercile they still locate like parents. Any difference is composition, not a child-driven location motive.

### Ability-graded fertility shock (2026-10-18b)

This round makes the fertility shock depend on ability (or income), to reflect the fertility literature's view that children are a normal good, and asks whether that affects the calibration.
- **Files.** `runs/fertgrad-20261018/` (untracked).
  - `LOG.md` has the specification fixed before the runs, the review, every command, job ID and result.
  - The code before the switch is frozen and hash-listed in `runs/_code/pre-fertgrad-20261018/`.
  - The evidence is in `data/spatial/nlsy_fertility_gradient.py` and [`estimates/nlsy_fertility_gradient.md`](../../../data/spatial/estimates/nlsy_fertility_gradient.md).
  - The model spec note is unchanged.
- **Specification.** `Params.pkid_z` is an external input, with 0 (the default) as the 2026-10-18 shock.
  - P(child | z) = logistic(a + pkid_z x), where x is log z in ergodic SDs, so pkid_z is the logit slope per ability SD.
  - **Ability, not income.** z is set at birth, before every choice, so P(child | z) is common to all of a cell's options, and the level of the warm glow, which the model does not pin down, still drops out of every choice. A probability graded by realised income would make the occupation and (s, e) choices load on that level. Log income loads on log z at 1/(1 − η), so the ability gradient is the model's permanent-income gradient.
  - **Children per parent stay 1/pkid,** so children per adult are P(child | z)/pkid and rise with ability when pkid_z > 0, the normal-good reading.
  - **Intercept.** a solves ρ(diag(P(child | z)) Πz) = pkid. Whatever the location choices, the next generation's ability marginal evolves by diag(P(child | z)/pkid) Πz. So this keeps the population stationary and makes the parents' share of adults exactly pkid = 0.802.
  - **Tilt.** The young's ability distribution is the Perron vector of that matrix, tilted toward the more fertile: by ±0.040 ergodic SDs at |pkid_z| = 0.15, and +0.128 at 0.5.
  - **Implementation.** Nodes weight the parent's inclusive value by P(child | z). The parents' arrays (`parent_probs`) carry P(child | z)/pkid, so Φ, the pupils, Q, the children's sample and the parents' WTP count children and parents. Moments in SDs of log z use the tilted SD.
  - Data targets, the first stage, the external block and the frozen references are unchanged; peer effects are excluded.
- **Evidence** (NLSY79 completed fertility, n = 7,770 with AFQT, household-cluster bootstrap):
  - P(ever a child) falls with latent AFQT: −2.4 pp per SD (SE 0.6), logit −0.150 (0.038). Women −0.32 (0.06), men −0.03 (0.05). Quintiles Q1 → Q5: 83.0 → 77.2 pooled, 89.3 → 78.3 for women. No U-shape.
  - Own permanent earnings at ages 30–44, with latent AFQT held fixed: women −7.7 pp per log point, men +9.9.
  - Men's implied ability slope is +9.9 × 0.213 ≈ +2.1 pp per SD, a logit of about +0.13. Family income gives +3.9 pooled, but it is jointly determined with marriage.
  - Reading: the cross-sectional gradient is negative because of women's time cost of children. The literature's normal good is a causal income effect, e.g. Black, Kolesnikova, Sanders and Taylor (2013) on the coal boom and Lovenheim and Mumford (2013) on housing wealth. Doepke, Hannusch, Kindermann and Tertilt (2022) document that the cross-sectional income–fertility relation has flattened in rich countries.
- **Slopes run:** −0.15 (the NLSY79 cross-section), +0.15 (normal good: the mirror image, close to men's earnings route) and +0.5 (a strong bound: P(child) from 0.60 to 0.92 across the Nz = 5 nodes). All at pkid = 0.802, starting from the uniform-shock refits.
- **Code checks.**
  - At pkid_z = 0 the new code is bitwise equal to the frozen code on all 196 moments, at pkid = 1 and at 0.802, bundled and split (jobs 6181970–1).
  - At pkid_z = 1e−6 the moments move by at most 2.5e−6.
  - In a toy economy the Perron conditions hold: Φ's ability marginal, the parents' share and the value derivatives (job 6181253).
  - An Opus review found one bug, now fixed. The children's pseudo-sample clamped the weighted parents' arrays to 1, which under-counted the children of fertile stayers (affecting `city_share_gradient`, poverty, ρ_pc). The 12 runs launched before the fix were cancelled and rerun. A second review pass confirmed the fix.

| | uniform shock (pkid_z = 0) | −0.15 | +0.15 | +0.5 |
|---|---|---|---|---|
| **Baseline refit** criterion | 7.5e−17 | 3.3e−19 | 6.8e−19 | 1.0e−20 |
| log κ̃; λ; r_m | −1.2038; 0.1554; 0.2059 | −1.2078; 0.1582; 0.2035 | −1.1996; 0.1527; 0.2084 | −1.1895; 0.1473; 0.2136 |
| other parameters, largest move | | 7e−4 (γ) | 3e−4 (γ) | 3e−4 (ΔB) |
| largest untargeted move (excl. first stage) | | 0.03 SE | 0.01 SE | 0.02 SE |
| first stage: ρ_pc (0.577); wage slope (0.213) | 0.5760; 0.2138 | 0.5750; 0.2136 | 0.5750; 0.2136 | 0.5656; 0.2120 |
| parents per adult, log gap | 0.0003 | 0.0006 | 0.0000 | −0.0005 |
| **Development refit** criterion; S_1015 | 1.2699; 114.7 | 1.2698; 115.2 | 1.2709; 114.6 | 1.2755; 116.3 |
| ΔB; c_T; λ | −0.2168; 0.170; 0.0857 | −0.2128; 0.156; 0.0871 | −0.2209; 0.184; 0.0844 | −0.2307; 0.217; 0.0818 |
| V1; V4; V6z (z) | +3.2; −5.3; +4.9 | +3.3; −5.3; +4.9 | +3.1; −5.3; +4.9 | +3.0; −5.5; +5.0 |
| parents per adult; adults, log gap | 0.0002; 0.378 | −0.0043; 0.382 | +0.0046; 0.373 | +0.0136; 0.364 |

The young's mean log z moves by −0.040, +0.040 and +0.128 ergodic SDs. Condition numbers: baseline 30.1 in every case; development candidate 22.2, 22.6 and 23.1, against 22.4. Grid re-solves of the baseline refits at Nz = 9 and 15 keep every target matched: criteria at most 5.6e−4, largest residual 0.024 SE. No validation moment moves by more than 0.015 SE across grids.

- **Reading.**
  - *Baseline: nearly neutral.* At fixed ϑ the tilt raises the population's ability (at +0.15) and moves the teaching shares, the move rate and WTP by up to 0.09 SE. The refit absorbs this in three parameters:
    - log κ̃, through the teaching shares;
    - r_m, because a richer population pays a goods moving cost more easily;
    - λ, because richer parents pay more WTP for the same school quality.
    No sorting or validation moment moves by more than 0.03 SE. Without sorting, parents per adult are the same in both locations: the log gap is at most 0.0006.
  - *Development candidate: a composition channel.* Under the income taste (Y) the suburb is richer. At +0.15 it has 0.46% more parents per adult, and low mobility accumulates that into population over generations: at fixed ϑ the enrollment gap rises by 0.029 (0.25 SE), and by 0.090 at +0.5. ΔB absorbs it at the refit, so the adults' gap gives way instead (−0.004 / −0.013). Every scored moment stays within 0.1 SE at ±0.15, and within 0.22 SE at +0.5.
  - *The first stage* is the only place with a visible effect at +0.5. Weighting mother–child pairs by the mother's fertility shrinks the parental variance, so ρ_pc falls by 0.010 (−0.74 SE). A re-estimated ρz of about +0.01 would absorb that. At ±0.15 the fall is 0.001.
  - *Why the effect is small.* As with the uniform shock, altruism is a negligible location motive (ΔΛ ≈ 5e−4 utils against σν = 0.25). The gradient changes who the children are, not where adults choose to live. Its only location channel is composition through sorting that already exists. A strongly sorted toy economy (λ = 3) shows that this channel can be large: there, parents per adult are 0.65 and 0.85 in the two locations, and the split toy tips into a corner.
  - *Sorting misses unchanged.* V1, V4, V6z, growth and FTE stay where they were, at every slope and in both models.
- **Not done.**
  - A data counterpart for children (or households with children) per adult by location, which would discipline the composition channel. As noted under the uniform shock, the ACS table first considered also feeds the sealed B1 hold-out.
  - A gender-specific gradient (women −0.32, men −0.03).
  - A re-estimated first stage under the tilt.
  - Multistarts at the graded refits: the baseline problem is exactly identified, and the refits moved by at most 0.014 from a point whose multistart was unique.
- **Decision.** None is needed. The September fit stays the baseline and the model spec note is unchanged. At the supported slopes, adopting the gradient would move only λ, r_m and the pay scale (and ΔB in the development candidate), by 1–2%.

### Factorial round: the six eligible mechanisms in every combination (2026-10-19)

This round asks which combination of the six mechanisms eligible under the 2026-10-19 adoption scope fits untargeted moments best, and which combinations induce spatial sorting on income. The six are commuting (C), local housing costs (H), fertility shocks (F), an education-based salary schedule (S), licensure (L) and peer effects (P). All 2⁶ = 64 combinations were refitted. This is an experiment: the baseline, targets and model spec are unchanged, and no excluded mechanism is used (no tastes graded by income, ability or BA; no teaching costs; no college; no staffing closures R/D).
- **Files.** `runs/factorial-20261019/` (untracked): `PREREG.md` (design, magnitudes, scores, fixed before the fits), `LOG.md` (every job, command and result), `lit_memo.md` (the literature behind the magnitudes), `scores.md` and `scores.csv` (`factorial_score.py`), `gen_cases.py`, `tests/sched_check.jl`. Fits are in `runs/exp-factorial/<case>` (with `_nz13` re-solves). The code before the change is frozen in `runs/_code/pre-factorial-20261019/`; the run code is `runs/_code/factorial-r1/`.
- **New switch.** `Params.schedT` (NaN = off) is the salary schedule without college. Teacher pay is κ_w h^γ (s/sBA)^{schedT − γφ}, so a teacher's pay elasticity in her schooling time share is schedT, and the rest of h is paid with the compression γ. With the switch off, the code is bit for bit the old code: 199 moments and the solution arrays agree, bundled and split (jobs 6198397–8). An Opus review found no bug. It confirmed that the time share is the numerical optimum, including at the licensure floor. The other five mechanisms are existing switches.
- **Magnitudes** (fixed; none estimated):

  | Mechanism | Setting | Basis |
  |---|---|---|
  | C | Split with S1: ρw = 1, τk = 0.03, city job share 0.45. κ_c is fitted to the all-worker crossing share 0.107 (one parameter, one target). | As in rounds 2026-10-15/16 |
  | H | r_p = 0.020 | Cost floor of the cheapest suburban unit: renters' p10 gross-rent gap 0.198 × subsistence housing 0.097 C̄. |
  | F | pkid = 0.802, uniform | NLSY79 completed fertility |
  | S | schedT = 1.74 | NTPS 2017–18 MA-over-BA base salary at 1–5 years' experience, 0.156, over an MA of 1.5 full-time years |
  | L | sT_min = 16/25 | BA required for a standard license |
  | P | ψa = 0.10 | School-grade and intake-cohort peer designs (Burke–Sass grade level ≈ 0.03; Gibbons–Telhaj ≈ 0.16), mapped through the score loading |

  H uses the high end of the memo's range on purpose. A fixed charge stands for the cost of access to the cheapest unit, the margin that can sort by income. The quality-adjusted average price gap per unit (Albouy–Lue: ≈ 0.023 log) would give r_p ≈ 0.003 and make H inert by construction.
- **Estimation.** Every combination was refitted exactly: the September eight parameters to the September eight targets, plus κ_c under C. LM at Nz = 9, the baseline included.
  - Wave 1 (the baseline and the six single mechanisms) started from C0. Wave 2 (57 combinations) started from additive warm starts.
  - All 64 converge (largest criterion 1.0e−16) in 6–15 minutes on 17 CPUs.
  - The Nz = 13 re-solves move no scored moment by more than 0.002 SE.
  - At HSP, a 4-start multistart (±15%) returns to the fit (|Δϑ| ≤ 3e−10), and the Jacobian's condition number is 35.5 (baseline 30.3).
- **Score.** S13 is Σz² over the 13 moments of S_1015 (V1, V3, V4, V6a, V6z, V2, V5, payroll, V9 m/f, V11, V12 × 2). **Every one is untargeted in every combination.** S15 adds teachers' latent z (0.614) and s_T/s_O (1.176). The income-sorting index SI is the mean of V1/0.112, V3/(−0.089) and V6a/(−0.187).

**Results.** F and P never move S13 by more than 3.1, and adding L to a combination with S changes nothing (the BA floor does not bind at schedT = 1.74). The 64 fits therefore form 16 classes; one representative of each is shown.

| Class | S13 | Sorting | Allocation | Teacher pay | First stage | s_T/s_O | Premia m/f | V1 | V4 | V5 | SI |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Data | | | | | | 1.18 | 0.06/0.09 | 0.112 | 0.289 | 0.0031 | 1 |
| none (C0 at Nz = 9) | 864.1 | 379.1 | 23.3 | 446.1 | 15.7 | 0.76 | −0.72/−0.63 | −0.010 | 0.061 | 0.0119 | −0.06 |
| **HS** (= HSP, HSL, HFS, …) | **364.1** | 297.0 | 22.2 | 24.1 | 20.8 | 1.20 | −0.15/−0.05 | 0.012 | 0.069 | 0.0117 | 0.10 |
| HL | 397.6 | 317.5 | 11.0 | 48.9 | 20.3 | 1.15 | −0.22/−0.12 | 0.009 | 0.045 | 0.0075 | 0.08 |
| S (= SL) | 442.4 | 350.4 | 46.7 | 24.5 | 20.8 | 1.20 | −0.15/−0.05 | −0.005 | 0.090 | 0.0172 | −0.02 |
| CHL | 465.2 | 185.9 | 209.8 | 49.0 | 20.5 | 1.15 | −0.22/−0.13 | 0.036 | 0.220 | 0.0387 | 0.28 |
| L | 475.7 | 400.4 | 12.3 | 41.9 | 21.1 | 1.16 | −0.21/−0.10 | −0.013 | 0.038 | 0.0079 | −0.08 |
| CHS | 512.3 | 167.6 | 299.5 | 24.0 | 21.2 | 1.20 | −0.15/−0.05 | 0.042 | 0.260 | 0.0460 | 0.32 |
| CL | 536.6 | 249.9 | 222.6 | 42.6 | 21.4 | 1.16 | −0.21/−0.11 | 0.015 | 0.216 | 0.0397 | 0.12 |
| CS | 638.4 | 217.4 | 374.7 | 24.7 | 21.6 | 1.20 | −0.15/−0.05 | 0.024 | 0.278 | 0.0511 | 0.19 |
| CH | 703.3 | 258.0 | 36.4 | 392.1 | 16.8 | 0.78 | −0.67/−0.58 | 0.021 | 0.104 | 0.0178 | 0.16 |
| H | 876.2 | 434.9 | 32.8 | 391.6 | 16.8 | 0.78 | −0.67/−0.58 | −0.006 | −0.069 | −0.0131 | −0.03 |
| C | 949.8 | 249.0 | 237.9 | 447.1 | 15.9 | 0.76 | −0.72/−0.63 | 0.016 | 0.222 | 0.0409 | 0.12 |

Teachers' latent z is −0.22 to −0.29 SD in every combination (data +0.61), and the gender gap is 0.30–0.33 (0.105).

- **Best fit.** The best S13 is HSP at 363.96 (tied with HSLP; the tie goes to fewer mechanisms). The simplest combination within 10 of it is **HS** (364.1, two mechanisms), against 864.1 for the baseline.
  - The schedule removes most of the teacher-pay miss (446 → 24). Teachers' schooling rises to the data (s_T/s_O 1.20), and pay rises to −0.15/−0.05 against market.
  - The housing charge offsets the over-staffing that better-paid suburban teaching brings (FTE +0.036 → +0.023, growth 0.017 → 0.012), and adds a little sorting.
  - Without S, licensure does most of the same work (HL 397.6, L 475.7): S and L are substitutes (S × L interaction +380).
  - The remaining misses are the sorting block (297 of 364: V6a z +10, V3 +8.6, V4 −6.8, V1 −6.0, V6z +6.1), the gender gap (+4.5), the premia (−4.1/−2.7) and teacher selection (−0.23 SD against +0.61).
- **Income sorting.** No combination reaches the moderate class (SI ≥ 0.33).
  - Every combination with C is weak (0.12–0.32; highest CHS/CHSP at 0.32). HS is at the boundary (0.10). The rest are none.
  - Effect-coded main effects on SI: C +0.20, H +0.11, S +0.07, L +0.03, F and P ≈ 0.
  - **Most of C's sorting is school quality, not composition.** Without a staffing closure (outside the scope), the split over-staffs suburban schools. Alone and with a teacher block (S or L), FTE is +0.07 to +0.10 against −0.018, and growth is 0.039–0.051 (z +12 to +16). In CH the housing charge offsets part of it: FTE +0.020, growth z +4.9. The suburb-born carry that human capital and stay. Teachers' net commuting stays reversed: −0.03 to −0.04 against +0.075. Removing each worker's own schooling-Q effect (`gap_meanlog_mkt_Qadj`, a diagnostic computed after the registered scoring):
    - CHS's market-wage gap falls from 0.047 to 0.009, and C's from 0.017 to −0.017.
    - Across all 64, the Q-adjusted gap is at most 0.013 (≈ 10% of V1).
    - Children's ability gap is at most 0.009 SD. The C score gaps (0.10–0.28) are almost entirely Q.
  - **Housing is the only mechanism that sorts households by composition,** and the effect scales with the charge (sensitivity below). It sorts on income draws, not ability: V6z stays within −0.015 of zero against −0.222 in the data.
  - **F and P are inert.** Both act through the value of school quality, which is too small (λ pinned by BFM) to start sorting. Peers also need ability sorting that no combination produces.
- **Sensitivity** (refits; PREREG §4 for HSP and CHSP, with three cases marked † that were not pre-registered):

  | Case | S13 | SI | V1 | Q-adjusted wage gap | Children's z gap | V4 | V5 |
  |---|---|---|---|---|---|---|---|
  | HSP, r_p 0.003 / 0.020 / 0.035 / 0.058† | 429.7 / 364.0 / 317.6 / 271.4 | −0.01 / 0.10 / 0.20 / 0.34 | −0.002 / 0.012 / 0.025 / 0.044 | −0.015 / 0.006 / 0.025 / 0.054 | −0.003 / 0.005 / 0.011 / 0.022 | 0.087 / 0.069 / 0.051 / 0.020 | 0.016 / 0.012 / 0.007 / −0.000 |
  | CHSP, r_p 0.003 / 0.020 / 0.035 / 0.058† | 618.9 / 512.3 / 424.9 / 305.9 | 0.21 / 0.32 / 0.42 / 0.57 | 0.027 / 0.042 / 0.055 / 0.075 | −0.012 / 0.009 / 0.027 / 0.056 | 0.001 / 0.009 / 0.016 / 0.026 | 0.275 / 0.260 / 0.244 / 0.217 | 0.050 / 0.046 / 0.042 / 0.035 |
  | HSP, schedT 0.96 / 2.57 | 634.6 / 354.9 | 0.02 / 0.15 | | | | −0.018 / 0.111 | −0.004 / 0.019 |
  | HSLP at schedT 0.96† | 397.5 (= HLP) | 0.08 | | | | 0.045 | 0.0075 |
  | CHSP, schedT 0.96 / 2.57 | 570.8 / 656.2 | 0.21 / 0.39 | | | | 0.159 / 0.321 | 0.028 / 0.057 |
  | CHSLP at schedT 0.96† | 465.1 (= CHLP) | 0.28 | | | | 0.220 | 0.039 |
  | HSP, CHSP at ψa 0.25 | 363.7, 512.2 | 0.10, 0.32 | | | | | |

  - The housing charge is the only magnitude that matters for sorting. At the upper end of the eligible range (0.035, with the car requirement), sorting reaches the moderate class only with C. At 0.058, beyond the defensible range, HSP reaches SI 0.34, and its earnings gap is all composition. But the score gap collapses to 0.020, because teachers leave the suburb (Δlog Q ≈ 0).
  - At schedT 0.96 (the within-district lane premium ≈ 0.09), the schedule no longer clears the floor or the pay gap, and L becomes the active teacher block. At 2.57 (an MA of one year), premia overshoot (+0.13/+0.23) and s_T/s_O is 1.35.
- **Reading.**
  - Among the eligible mechanisms, a teacher block grounded in institutions (the education-based schedule, or licensure as the simpler alternative) plus a suburban housing-access cost gives the best untargeted fit. It is less than half the baseline's S13, and the teacher-pay block is nearly solved.
  - None of the 64 combinations produces household sorting by income or ability of the size in the data. The sorting the eligible mechanisms do produce is either school quality from over-staffed suburbs (C) or modest composition sorting on income luck (H), which grows with the charge.
  - Fertility and peer effects add nothing measurable.
  - Teacher selection on ability (+0.61 SD) and the gender gap are untouched by any of the six.
- **Not done.** An endogenous housing market (rents, quantities), a staffing closure for C, and teacher ability selection are outside the current scope. Within-race targets (§5) would lower the sorting the model must produce.
- **Decision.** None is needed. The baseline and the model spec are unchanged, and any adoption remains the authors' decision.

### Peer-effect strength and specification (2026-10-25)

This round asks three questions about local peer effects: (1) what a much stronger peer effect does, and whether it delivers the missing sorting; (2) what happens if the **total** ability of a location's students enters the human-capital technology instead of their mean; (3) what happens if the **total or mean human capital of the adults** in a location enters instead. Each alternative is a switch, off by default, and each was refitted to the September targets. This is an experiment: the baseline, targets and model spec are unchanged.
- **Files.** `runs/peer-20261025/` (untracked): `DESIGN.md`, `LOG.md` (every job, command and result, the code review and the fact-check errata), `gen_cases.py` and the case lists, `peer_score.py` → `scan_scores.md`, `scan2_scores.md`, `refit_scores.md` (and `.csv`), `doc_tables.py` (the tables below, read from the fits), `tests/`, `trace/`. Fixed-ϑ evaluations are in `runs/exp-peer2/scan/` and `scan2/`, refits in `runs/exp-peer2/<case>` (with `_nz13` re-solves). The code before the change is frozen in `runs/_code/pre-peer-20261025/`; the runs used `runs/_code/peer-r1/`.
- **Specifications.** School quality is $Q_l=Q_{T,l}\,P_l^{\psi_a}$, with $Q_{T,l}=(2\tilde H_{T,l}/M_l)^\sigma$ the teacher index and $P_l$ the peer input; the solver's fourth aggregate is $\log P_l$. Every mean is geometric, and "total" is number × mean relative to an average location's, so the four specifications differ by single terms:

  | Spec | Switches | $\log P_l$ |
  |---|---|---|
  | A, mean ability (the 2026-10-07 default) | none | $\log\bar a_l$ = students' mean log $z$ minus its ergodic mean |
  | B, total ability | `--external peer_total=1` | $\log(n_l/\bar n)+\log\bar a_l$, $n_l$ the students of $l$, $\bar n$ their mean over locations |
  | C, mean adult human capital | `--external peer_input=hc` | $\log\tilde h_l$ = adult residents' mean log $h$ minus the economy-wide adult mean |
  | D, total adult human capital | both | $\log(m_l/\bar m)+\log\tilde h_l$, $m_l$ the adult residents of $l$ |

  - The Params fields are `peer_input` (`:ability`, `:hc`) and `peer_total`; ψa is ϑ entry `ψ_a` as before (`--fix psi_a=x`). Adults are every old agent residing in $l$ (teachers, market workers, home producers; by residence under the split), with the human capital they acquired where they grew up ($h_T$ for teachers, $h_O=Q(z\epsilon_{i^*})^\alpha s^\phi e^\eta$ for the others; `adult_log_h`).
  - C's reference is the endogenous adult mean, so C moves quality across locations, like A. A level reference would feed Q back into its own level.
  - The scale term of B and D adds $\psi_a$ times the pupils' log gap, a **targeted** moment (0.376), to $\Delta\log Q$: it creates a quality gap from enrollment rather than amplifying one. It also raises the economy-wide mean log Q by $0.0174\,\psi_a$ at the baseline shares; A and C leave the level unchanged.
  - Adults and students have the same location distribution in a stationary equilibrium without the fertility shock. Hence D − C = B − A exactly: D is C plus B's scale term.
  - A new solver keyword `la_start` (`--grid la_start=x`) starts the fixed point from a sorted peer input, to look for multiple equilibria.
- **Code checks.**
  - At ψa = 0 every switch setting reproduces the old code bit for bit at the baseline fit (all 296 moments), and so do A and D under the split (310). A at ψa = 0.1 (the factorial's P) does too, bundled and split.
  - The adults' log h integral agrees with a pseudo-sample and a brute-force sum to within 1e−5.
  - The counterfactual re-solve holds $P_l$ fixed in every specification.
  - An independent review found no bug that changes results. It flagged the convergence limit below, that small `la_start` values are not sorted starts under B/D (starts of ±0.4 were added), and the level effect of B/D. Its nits were fixed in the main tree after the run snapshot; none changes a computed result.
- **Estimation.**
  - Fixed-ϑ scans at the Nz = 9 baseline fit: 31 specification–magnitude pairs (A at ψa 0.1–256, B 0.05–2, C 0.1–2, D 0.05–1.5), each from the unsorted start and two sorted starts (log P gap ±min(0.2, 4/ψa)): 93 runs, 80 converged. B and D also ran at ψa 0.25, 0.5 and 1 from la_start ±0.4, a log P gap of ±0.8, beyond the scale term's own 0.376. A further 12 runs were at the HS fit.
  - Refits: the September eight parameters to the eight September targets, ψa fixed, by LM at Nz = 9. 19 refits started from the baseline fit and 10 from the HS fit (housing $r_p=0.020$, salary schedule 1.74).
  - All 29 refits converge, with criterion ≤ 1e−16 except D at 0.1 (1.2e−10, residuals ≈ 1e−5 SE).
  - The Nz = 13 re-solves of all 29 move no scored moment by more than 0.15 SE (largest 0.145, A at ψa 64).
  - At HS + A, ψa 32, a 4-start multistart (±15%) returns to the fit ($|\Delta\vartheta|\le3\times10^{-10}$). The Jacobian's condition number is 63.5 (baseline 30.3, HSP 35.5).
- **Results** (refits; scored as in the factorial round, every S13 moment untargeted; SI = mean of V1/0.112, V3/−0.089 and V6a/−0.187; gaps suburb − city):

  | Fit | S13 | SI | V1 earnings | V3 poverty | V4 score | V6a | V2 FTE/pupil | V5 growth | Δlog Q: teachers / peers | Children's z gap (SD) | Adults' log h gap | δκ |
  |---|---|---|---|---|---|---|---|---|---|---|---|---|
  | Data | — | 1 | 0.112 | −0.089 | 0.289 | −0.187 | −0.018 | 0.0031 | | | | |
  | Baseline (ψa = 0) | 864.1 | −0.06 | −0.010 | 0.002 | 0.061 | 0.011 | 0.023 | 0.0119 | 0.015 / 0.000 | −0.0050 | −0.008 | 0.0045 |
  | A, mean ability, ψa 0.1 (factorial P) | 864.3 | −0.06 | −0.010 | 0.002 | 0.060 | 0.011 | 0.024 | 0.0119 | 0.015 / −0.000 | −0.0050 | — | 0.0045 |
  | A, ψa 1 | 866.0 | −0.06 | −0.010 | 0.003 | 0.059 | 0.011 | 0.025 | 0.0117 | 0.016 / −0.001 | −0.0050 | −0.008 | 0.0048 |
  | A, ψa 4 | 872.1 | −0.06 | −0.011 | 0.003 | 0.056 | 0.012 | 0.029 | 0.0111 | 0.018 / −0.004 | −0.0051 | −0.009 | 0.0057 |
  | A, ψa 16 | 904.0 | −0.08 | −0.014 | 0.005 | 0.040 | 0.014 | 0.049 | 0.0083 | 0.027 / −0.017 | −0.0054 | −0.011 | 0.0095 |
  | A, ψa 32 | 971.4 | −0.11 | −0.018 | 0.007 | 0.017 | 0.018 | 0.080 | 0.0041 | 0.042 / −0.037 | −0.0059 | −0.015 | 0.0154 |
  | A, ψa 64 | 1263.1 | −0.19 | −0.030 | 0.014 | −0.048 | 0.028 | 0.162 | −0.0074 | 0.082 / −0.092 | −0.0073 | −0.026 | 0.0314 |
  | C, mean adult h, ψa 0.5 | 873.1 | −0.07 | −0.011 | 0.003 | 0.055 | 0.012 | 0.030 | 0.0110 | 0.018 / −0.004 | −0.0051 | −0.009 | 0.0058 |
  | C, mean adult h, ψa 1 | 885.8 | −0.07 | −0.012 | 0.004 | 0.049 | 0.013 | 0.038 | 0.0098 | 0.022 / −0.010 | −0.0052 | −0.010 | 0.0074 |
  | C, mean adult h, ψa 1.75 | 917.3 | −0.09 | −0.015 | 0.005 | 0.035 | 0.015 | 0.056 | 0.0074 | 0.031 / −0.021 | −0.0055 | −0.012 | 0.0108 |
  | B, total ability, ψa 0.1 | 830.5 | −0.00 | −0.002 | −0.002 | 0.105 | 0.004 | −0.033 | 0.0199 | −0.013 / 0.038 | −0.0040 | −0.000 | −0.0065 |
  | B, total ability, ψa 0.25 | 921.8 | 0.08 | 0.010 | −0.010 | 0.172 | −0.007 | −0.119 | 0.0318 | −0.054 / 0.094 | −0.0026 | 0.011 | −0.0230 |
  | B, total ability, ψa 0.5 | 1453.9 | 0.22 | 0.030 | −0.022 | 0.282 | −0.025 | −0.261 | 0.0518 | −0.123 / 0.188 | −0.0001 | 0.030 | −0.0506 |
  | B, total ability, ψa 1 | 3949.2 | 0.50 | 0.071 | −0.047 | 0.493 | −0.060 | −0.547 | 0.0915 | −0.263 / 0.377 | 0.0047 | 0.068 | −0.1054 |
  | D, total adult h, ψa 0.1 | 830.5 | −0.00 | −0.002 | −0.002 | 0.105 | 0.004 | −0.033 | 0.0199 | −0.013 / 0.038 | −0.0040 | −0.000 | −0.0065 |
  | D, total adult h, ψa 0.25 | 931.5 | 0.08 | 0.011 | −0.010 | 0.175 | −0.008 | −0.123 | 0.0324 | −0.056 / 0.097 | −0.0025 | 0.012 | −0.0239 |
  | D, total adult h, ψa 1 | 5671.0 | 0.62 | 0.089 | −0.058 | 0.580 | −0.076 | −0.675 | 0.1089 | −0.325 / 0.462 | 0.0068 | 0.085 | −0.1295 |
  | HS (ψa = 0) | 364.1 | 0.10 | 0.012 | −0.012 | 0.069 | −0.012 | 0.023 | 0.0117 | 0.015 / 0.000 | 0.0045 | 0.015 | 0.0057 |
  | HSP: HS + A, ψa 0.1 | 364.0 | 0.10 | 0.012 | −0.012 | 0.069 | −0.012 | 0.022 | 0.0117 | 0.015 / 0.000 | 0.0045 | — | 0.0057 |
  | HS + A, ψa 16 | 343.6 | 0.12 | 0.015 | −0.014 | 0.089 | −0.015 | 0.000 | 0.0153 | 0.004 / 0.016 | 0.0050 | 0.018 | 0.0015 |
  | HS + A, ψa 32 | 335.6 | 0.15 | 0.019 | −0.016 | 0.115 | −0.019 | −0.027 | 0.0199 | −0.010 / 0.035 | 0.0056 | 0.021 | −0.0037 |
  | HS + C, ψa 1 | 341.3 | 0.13 | 0.016 | −0.014 | 0.093 | −0.016 | −0.003 | 0.0160 | 0.002 / 0.018 | 0.0051 | 0.018 | 0.0008 |
  | HS + C, ψa 1.5 | 335.6 | 0.15 | 0.018 | −0.016 | 0.110 | −0.018 | −0.022 | 0.0190 | −0.007 / 0.031 | 0.0055 | 0.021 | −0.0026 |
  | HS + B, ψa 0.1 | 336.2 | 0.16 | 0.020 | −0.017 | 0.119 | −0.020 | −0.031 | 0.0206 | −0.012 / 0.038 | 0.0056 | 0.022 | −0.0044 |
  | HS + B, ψa 0.25 | 434.0 | 0.24 | 0.031 | −0.024 | 0.194 | −0.031 | −0.112 | 0.0341 | −0.052 / 0.094 | 0.0074 | 0.033 | −0.0197 |
  | HS + D, ψa 0.1 | 336.9 | 0.16 | 0.020 | −0.017 | 0.122 | −0.020 | −0.034 | 0.0211 | −0.013 / 0.040 | 0.0057 | 0.022 | −0.0050 |

  The children's z gap is the students' Δ mean log z in SDs of log z. The adults' log h gap for the baseline and HS rows comes from the new code at the same ϑ.

**1. Strength.** A stronger mean-ability effect amplifies whatever ability sorting the rest of the model produces. It does not initiate sorting.
- **No multiple equilibria found.** At the fixed baseline ϑ, every converged case returns the same equilibrium (to solver tolerance) from all three starts, at every ψa up to 64.
  - Relative to its value at ψa 0.1, the students' log ā gap is 1.06× at ψa = 4, 1.28× at 16, 1.79× at 32 and 8.6× at 64.
  - At 128 and 256 no stationary equilibrium is found from any start; at 128 the iteration oscillates (`trace/`). Unstable equilibria were not searched for.
- **Sign.** At the baseline the students' ability is very slightly higher in the city (−0.005 SD), and so is the adults' human capital (−0.008). A peer effect therefore lowers the suburb's quality, and every sorting moment moves away from the data as ψa rises.
- **Refits.** The refit holds the salary gap by raising δκ (0.0045 → 0.031 at ψa 64). That draws teachers to the suburb: the teacher part of Δlog Q rises to +0.082, offsetting most of the peer part (−0.092). The FTE gap overshoots (+0.16, z +13.7).
  - S13 is 866 (ψa 1), 904 (16), 971 (32) and 1263 (64), against 864.
  - At fixed ϑ, ψa 64 scores 15919. The refit keeps the total Q gap small (−0.009), so the loop stays weak.
  - The children's ability gap stays between −0.005 and −0.007 SD.
- **Under HS the sign flips.** At the HS fit, students are slightly abler in the suburb (+0.0045 SD) and adults' log h is higher there (+0.015), so strong peers move quality to the suburb.
  - HS + A at ψa 32 scores S13 335.6 (HS 364.1; HSP, at ψa 0.1, 364.0), below all 64 factorial combinations at their registered magnitudes (the factorial's housing-charge sensitivities at r_p 0.035 and 0.058 scored 317.6 and 271.4).
  - Of the 28.5-point gain, the sorting moments contribute 21.5 (V1, V3 and V6a each improve by 0.4–0.5 SE), the score gap 17.2 (z −6.8 → −5.3) and staffing 13.2 (FTE z +3.1 → −0.7, payroll per pupil +2.1 → −0.5). Growth costs 23.4 (z +2.9 → +5.6).
  - Ability sorting barely moves: the children's ability gap is 0.0056 SD (HS 0.0045), and the Q-adjusted wage gap 0.0095 (0.0064). SI is 0.15 (HS 0.10).
  - The magnitude is 200–1000 times the literature's school-grade and cohort range (0.03–0.16; factorial memo).
- **Reading.** Parents value school quality far too little (λ is pinned by the BFM WTP) for the quality gaps this specification produces to sort households, so what a strong peer effect amplifies is school quality, not composition. SEDA growth bounds it, as in 2026-10-07.

**2. Total ability (B).** The scale term creates a quality gap from enrollment. Even at ψa 0.1 it adds 0.038 to Δlog Q, 2.5 times the baseline's teacher part.
- **Refits.** Suburban teachers grew up in better schools, so the refit holds the salary gap by lowering δκ: −0.0065 at ψa 0.1, −0.105 at 1. The suburb's teachers per pupil then fall: FTE −0.033, −0.12 (0.25), −0.55 (1). The teacher part of Δlog Q turns negative, and the scale term carries the suburb's quality.
- **Fit.** S13 is 837.9 at ψa 0.05 and 830.5 at 0.1, slightly below the baseline's 864: at 0.1 FTE improves from z +3.1 to −1.2 and V4 from −7.0 to −5.6, against growth (+2.9 → +5.6). It then rises steeply: 922 (0.25), 1454 (0.5), 3949 (1).
- **Sorting.** SI is 0.08 (ψa 0.25), 0.22 (0.5) and 0.50 (1).
  - At ψa 1, V1 is 0.071, V3 −0.047 and V6a −0.060; only D at ψa 1 sorts more (§3 below).
  - It comes with V4 at 0.49 (z +6.3), growth at 0.092 (z +29.5) and FTE at −0.55 (z −40).
  - Ability barely sorts: the children's gap stays ≤ 0.005 SD. Income composition does sort once the quality gap is large: the Q-adjusted wage gap is 0.009 at ψa 0.5 and 0.038 at 1, about half of the market-wage gap (0.073), against at most 0.013 in any factorial combination. At ψa 1, Δlog Q is 0.11, almost eight times the baseline's.
- **Uniqueness.** The ±0.4 starts return to the same equilibrium at ψa 0.25, 0.5 and 1. At ψa 2 the iteration oscillates from the unsorted and city-favoured starts and converges only from +0.1 (S13 16956).
- **Reading.** Total ability buys sorting moments only through a quality gap that scales with enrollment. That has no independent support, and it overshoots scores, growth and staffing many times over before income sorting reaches half the data. Growth rises by about 0.08 SD/grade per unit ψa at small ψa, from a baseline already 2.9 SE above the data.

**3. Adults' human capital (C, D).**
- **Mean (C).** Adults carry the quality of the place where they grew up, so the adults' gap feeds back on itself. It is its ψa = 0 value multiplied by 1/(1 − κψa), with a net feedback κ ≈ 0.50: the scan's gaps imply 0.506, 0.505 and 0.503 at ψa 1, 1.5 and 1.75. κ combines the persistence of residence (1 − p12 − p21 = 0.55 at the baseline) with the response of the teacher index.
  - Beyond ψa ≈ 2 the damped fixed point cannot converge, at any damping. At ψa 2 it drifts monotonically towards the city (log P gap −0.51 after 150 iterations).
  - At the baseline the sign is A's, so the refits to ψa 1.75 repeat A's pattern: S13 868 (0.25), 873 (0.5), 886 (1) and 917 (1.75).
  - Under HS, C moves quality to the suburb. HS + C at ψa 1.5 scores 335.6 and lands on the same point as HS + A at 32 and HS + B at 0.1: Δlog Q ≈ 0.024–0.026, FTE −0.02 to −0.03, growth 0.019–0.021.
- **Total (D).** D is C plus B's scale term, so it behaves like B. D at ψa 0.1 refits to B at 0.1 to every printed digit (830.5). D scores 931.5 at 0.25, 1598 at 0.5 and 5671 at 1; at ψa 1 it gives the most income sorting of the round (SI 0.62, Q-adjusted wage gap 0.051), with V4 0.58, growth 0.109 and FTE −0.68.
- **Reading.** Adults' human capital is a stronger amplifier than students' ability because it carries quality across generations. Ability sorting still barely changes.

**Overall.**
- No specification sorts households by ability. The children's ability gap is at most 0.008 SD in absolute value in every refit (0.0077 at HS + D, ψa 0.25), and V6z (the own-AFQT gradient) stays at z +6.1 to +6.3.
- The mean specifications (A, C) change only the school-quality gap, and SEDA growth bounds it.
- The totals (B, D) create a quality gap from enrollment. They reach moderate income sorting (SI ≥ 1/3) only at ψa ≈ 1 (B 0.50, D 0.62), where income composition sorts too (Q-adjusted wage gap 0.038, 0.051), but the score, growth and staffing gaps then miss by 6–50 SE.
- Within HS, strong mean-ability (ψa 32) or mean adult-h (1.5) peers, and the totals at the literature's central ψa 0.1, all reach S13 ≈ 336 against 364. They shift suburban quality from teachers to peers, improving staffing, the score gap and income sorting at the cost of growth. The mean forms need magnitudes far outside the literature; the totals rest on the unsupported scale term, and at ψa 0.25 they are worse than HS (434, 462).
- **Not done.** Unstable stationary equilibria beyond the convergence limits (they would need a Newton solve on log P; they are unstable across generations), and peer effects in combinations other than HS.
- **Decision.** None is needed. The baseline and model spec are unchanged, and the switches are off by default.

### Constant class size and random teacher assignment (2026-10-26)

This round builds a version of the model without Proposition 1's efficient class sizes. Classes are equal-sized within a location, students are randomly assigned to teachers, the realized teacher draw is a state of the young, and parents value a location by its whole teacher distribution. It also asks how the warm-glow kernel interacts with this (log utility, CRRA > 1). This is an experiment: the baseline, targets and model spec are unchanged.
- **Theory.** `notes/spatial_teachers_model_ccs.md`. This round ran the general code ($K_d$ draws, CFR noise when `ccs_rho` < 1). The note now treats $K_d=1$, ρ = 1 as the main model (§§1–5: one teacher for all of school, $q=h_T^\beta N_l^{-\sigma}$) and $K_d$, ρ as its extension (§6); see the 2026-11-01 subsection below.
  - Class size $N_l=S_l/n_{T,l}$ (equal within a location, endogenous). In the general form (note §6) the school input is $q=\prod_t(\theta_{j_t}^\beta N_l^{-\sigma})^{1/K_d}$ over $K_d$ independent draws of effectiveness $\log\theta=\log h_T+\nu$, so $\log q=\log\bar Q_l+\log r$ with $\log\bar Q_l=\beta\bar\ell_l-\sigma\log N_l$, $\bar\ell_l=\mathbb E[\log h_T\mid l]$, and the cumulants of $\log r$ equal to $\beta^m\kappa_m(\log\theta\mid l)/K_d^{m-1}$, where $\mathrm{Var}(\log\theta\mid l)=\mathrm{Var}(\log h_T\mid l)/\rho^2$ (`ccs_rho` = ρ; θ = $h_T$ at ρ = 1).
  - **Proposition 5:** the problem at a draw is the baseline problem at $\bar Q_l$ with effective shocks $\epsilon_T r^{1/\alpha}$, $X_O r$. Draws therefore shift the shock laws over which the same node solutions are integrated, and add no node dimension.
  - Parents value a power mean of teacher human capital of order χβ in the simple model (of θ, order χβ/$K_d$, in the extension), with χ = (1 − ψ)/(1 − η) in the note's notation (not the bridge χ = log 1.12). Dispersion raises a location's value at ψ = 0, is irrelevant to first order at ψ = 1 and lowers it at ψ > 1.
  - The model nests the baseline when $h^\beta$ is constant within a location.
  - At $K_d=K=12$ the CFR bridge pins the draw: SD(log r) = √12 δ ≈ 0.043, whatever β and ρ are.
- **Code.**
  - `Params.ccs`, `ccs_nq` (Gauss nodes, 3), `ccs_draws` ($K_d$), `ccs_rho` (1); `--external ccs=1 --external ccs_draws=K`; `solve_ge`'s `ccs_pad` (`--grid ccs_pad=x`; `:auto` by default).
  - Solver §3e: the rule from the teacher moments (Golub–Welsch), `ccs_law`, `MixedMaps`, `over_draws`, `ccs_teacher_moments`. Under CCS `gr.dT`/`gr.dO` are `nothing`, so a consumer not taught the draw throws.
  - Calibration: every moment integrates over the draws. New keys: `ccs_sd_logq`, `ccs_lQeff_gap`, `class_size`, `dLambda_geo`/`_disp` and `ccs_score_draw_share`. The counterfactual and supply-audit scripts refuse CCS. `ccs && college` is rejected.
  - Snapshots: `runs/_code/pre-ccs-20261026/` (before) and `runs/_code/ccs-r1/` (the runs).
- **Code checks.**
  - With `ccs` off the code is bit-for-bit inert. The September fit's `moments.toml` is byte-identical before and after (jobs 6475456, 6475536). The development candidate P·TB·Y·D0·ρ (split, Nz 9) reproduces its stored moments on all 156 keys, and a small-grid split check agrees on all 205 keys.
  - `ccs_tests(quick = false)` passes 30/30 (job 6475535): Proposition 5 at α = 0.3; the Gauss rules; every consumer against per-draw baseline problems; β = 0 nesting to 4e−11; n_q 3 vs 5 to 3e−8; the pad; K_d; ρ; the split.
  - Two independent reviews found no bug. Fixed after them: `sol.HT` is the measured H̃_T under CCS. The refits fix the pad, because `:auto` widens it in steps with the state.
- **Runs** (`runs/ccs-20261026/LOG.md`; outputs `runs/exp-ccs/`; tables `ccs-20261026/{base,dev,refit}_table.md` from `ccs_table.py`):
  - 14 fixed-ϑ evaluations at the September fit (`cases_ccs_base.tsv`, array 6475537);
  - 4 at the development candidate (`cases_ccs_dev.tsv`, 6475538; CCS with `ccs_rho` = 0.3 = `cfr_rho`);
  - 8 exact refits of the 8 September parameters to the 8 September targets (`cases_ccs_refit.tsv`, 6475560): CCS at $K_d$ = 1 and 12 × ψ = 0, 1, 2, and the efficient model at ψ = 1, 2;
  - their Jacobians and consistency reports (6475591).
- **Accuracy and cost.**
  - n_q = 3 is within 2e−4 of n_q = 5 on every targeted moment (teacher 90/10; 0.0015 SE), and the CCS effects agree at Nz 5 and 9 to 7e−4.
  - Mean field (n_q = 1) is identical at $K_d$ 1 and 12 and leaves ρ_pc at 0.576.
  - An evaluation costs 1.3× the baseline's (1.9× under the split at Nz 9); a refit 10–11 min against 6.
- **Results at the September fit (fixed ϑ).**
  - $K_d$ = 1: SD(log q) 0.160/0.157 (predicted 0.15), log Q^eff − log Q̄ 0.023 (predicted 0.02), class size 24.6/24.0, criterion 2.22 (teacher 90/10 +1.3 SE).
  - $K_d$ = 12: SD 0.044/0.043 (= √12 δ), criterion 0.13.
  - The draw's share of the adult latent score variance is 0.70 / 0.15, so ρ_pc falls to 0.283 / 0.517.
- **Results, exact refits** (all criteria ≤ 2e−17; condition numbers 28 at $K_d$ = 1 and 30 at 12, against 30.3; S13 untargeted):

  | Fit | β | γ | λ (ψ 0 / 1 / 2) | S13 | sorting / allocation / pay / first stage | ρ_pc | wage slope | V1 earnings | V4 score | V2 FTE | V5 growth | Δlog Q̄_T (quality / staffing) | draw share of score var | ΔΛ disp (ψ 0 / 1 / 2) |
  |---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
  | Data | | | | | | 0.577 | 0.213 | 0.112 | 0.289 | −0.018 | 0.0031 | | | |
  | Efficient (September) | 0.228 | 0.619 | 0.1245 / 0.1171 / 0.0740 | 864.1 | 379 / 23 / 446 / 16 | 0.576 | 0.214 | −0.010 | 0.061 | 0.023 | 0.0119 | 0.0149 (0.0018 / 0.0131) | — | — |
  | CCS, $K_d$ = 12 | 0.226 | 0.614 | 0.1278 / 0.1171 / 0.0719 | 896.2 | 380 / 22 / 461 / 33 | 0.518 | 0.216 | −0.010 | 0.058 | 0.022 | 0.0118 | 0.0148 (0.0025 / 0.0123) | 0.146 | −3.4e−6 / +2.8e−7 / +4.6e−6 |
  | CCS, $K_d$ = 1 | 0.211 | 0.569 | 0.1241 / 0.1171 / 0.0719 | 1472.8 | 393 / 16 / 620 / 445 | 0.298 | 0.258 | −0.012 | 0.042 | 0.017 | 0.0100 | 0.0125 (0.0029 / 0.0096) | 0.672 | −4.0e−5 / +3.9e−6 / +5.5e−5 |

  S13 and its blocks are those of ψ = 0. ψ = 1, 2 add at most 1 point to S13 in every model.
- **Reading.**
  - **No sorting.** The locations' draw laws are almost the same (SD 0.151 vs 0.149 at $K_d$ = 1), so the dispersion premium is nearly common to both. Its part of the suburb's ΔΛ is ≤ 4e−5, 3% of the quality part. Income and location sorting moments move by ≈ 0.002 at most, and children's ability gap stays −0.005 SD. The SEDA score gap falls because the draw's variance enters its SD normalization.
  - **The draw is luck that the first stage sees.** ρ_pc falls by 4.2 SE at $K_d$ = 12 and 20 SE at $K_d$ = 1. At $K_d$ = 1, two thirds of the adult latent score is teacher luck. The external block (s_z, ρz, c), read from NLSY scores as ability plus c log Q, would have to be re-estimated before taking that case seriously (2026-11-01: re-estimating ρz cannot repair it). `--consistency` compares against a first stage without the draw.
  - **Teachers select on worse draws** (γ < 1). Teacher premia worsen (−18 SE at $K_d$ = 1 vs −15.5), and teachers' latent z gap falls from −0.29 to −0.34 SD.
  - **$K_d$ = 12, the CFR-consistent case**, costs 32 S13 points (ρ_pc +17, premia +15) and changes no conclusion.
  - **Warm glow.** In every model ψ moves only λ; every other parameter is identical to four digits. The dispersion part of ΔΛ flips sign at ψ = 1 as predicted, but is negligible.
  - ψ does change the WTP income gradient, identically with and without CCS: income elasticity 1.09 / 1.02 / 0.94 (BFM 0.38), and the WTP share by parental-income tercile rises / is flat / falls. Sorting is unchanged (Σz² 379–393).
- **Caveats.**
  - href, C̄ and `lyref` stay at the baseline reference while mean h and ln ŷ shift under CCS.
  - The pad is fixed in the refits (0.6 at $K_d$ = 1, 0.3 at 12, against max |x| ≈ 0.28 and 0.08).
  - The development-candidate rows are fixed-ϑ only (`dev_table.md`). There, K_d = 12 with ρ = 0.3 gives S13 125.7 against 105.4 for the efficient model, and K_d = 1 with ρ = 0.3 gives 607.9; K_d = 1 is a bound, not a reading of the CFR bridge. Its intergenerational variance multiplier is ≈ 1.1, because the bridge pins β/ρ; ≈ 3 would need ρ = 0.3 at the September β.
- **Decision.** None is needed. The switch is off by default and the baseline is unchanged. CCS at $K_d$ = 12 is a consistent alternative to Proposition 1 with no sorting payoff.

### Simple constant-class-size baseline and the θ/K_d comparison (2026-11-01)

This round makes the simple model the CCS version's baseline: one teacher per student for all of school, $q=h_T^\beta N_l^{-\sigma}$, with $h_T$ drawn from the human-capital distribution of the teachers who work in $l$ (scaled to unit mass), and no effectiveness noise θ or $K_d$ draws. The richer θ/$K_d$ model is kept as an extension for comparison. This is an experiment: the baseline (the September efficient fit), targets and model spec are unchanged.
- **Theory.** `notes/spatial_teachers_model_ccs.md`, rewritten: §§1–5 are the simple model (Propositions 5 and 6, the Corollary, the relation to efficient class sizes, equilibrium); §6, "Extension: Noisy Effectiveness and Several Teachers", adds θ, with corr(log θ, log $h_T$ | l) = ρ, and $K_d$ independent draws. Its Table 1 compares efficient class sizes, the simple model and the extension.
- **Code.** No change. The simple model is `--external ccs=1` at the defaults `ccs_draws` = 1 and `ccs_rho` = 1 (and ωz = 1, so effectiveness is $h_T$). The extension sets `--external ccs_rho=ρ` with the matching CFR concept `--measure cfr_rho=ρ`, and `--external ccs_draws=K_d`. Every job ran the frozen tree `runs/_code/ccs-r1`, byte-identical to the main tree's model and calibration `.jl` files on 2026-11-01.
- **Runs** (`runs/ccs-simple-20261101/LOG.md`, with every command and configuration; outputs `runs/exp-ccs-simple/`; tables `ccs-simple-20261101/{compare,rhoz}_table.md` from `compare_table.py`):
  - The simple model's exact refit already existed: `runs/exp-ccs/refit/ccs1_psi0` (job 6475560, `_code/ccs-r1`), with $K_d$ = 12 at ρ = 1 in `ccs12_psi0`.
  - 3 exact refits of the 8 September parameters to the 8 September targets from the September fit, ψ = 0, default solver (`cases_ccs_simple_refit.tsv`, array 6774197, `refit/`): CCS + θ ($K_d$ 1, ρ 0.3), CCS + θ + K ($K_d$ 12, ρ 0.3) and the efficient model with the ρ = 0.3 CFR concept. They complete the 2×2 {$K_d$ 1, 12} × {ρ 1, 0.3}.
  - Their Jacobians and consistency reports (6774209, `jac/`).
  - 4 fixed-ϑ evaluations at `ccs1_psi0` with ρz = 0.5766 (control), 0.75, 0.90 and 0.97, holding $s_z$ (`--external rho_z`; `cases_ccs_simple_rhoz.tsv`, 6774212, `rhoz/`).
  - Grid-pad checks at each converged point (`padcheck.jl`, `padcheck/`): 6774210 at the two CCS refits at ρ 0.3; 6774305 at `ccs1_psi0`, `ccs12_psi0` and the ρz points. 6774305 resubmits 6774211, which failed in seconds because `padcheck.jl` resolved the relative `CODE` path against its own directory (fixed with `abspath`).
  - Apart from 6774211, every job COMPLETED 0:0 on econ-grad; none was preempted or requeued.
- **Accuracy and pads.**
  - The six refits are exact: criterion ≤ 1.5e−17, max |z| of the targets ≤ 3.1e−9.
  - The fixed pads cover every rule, checked exactly at each converged point: max |x| 0.2722 against 0.6 (simple), 0.2616 against 0.6 (CCS + θ), 0.0768 against 0.3 (CCS + K), 0.0754 against 0.3 (CCS + θ + K), and 0.2721 against 0.6 at every ρz. At ρ 0.3 the draw is nearly Gaussian (max |x| ≈ √3 SD(ln r)); at ρ 1 it is skewed (1.80–1.81 SD).
  - No ⚠ in any log or report, and no `cfr_rho`/`ccs_rho` warning (equal by construction). The only flag is `verify_solution`'s smooth-floor barrier in the pad checks: the September fit's known smooth consumption floor, with a population share ≤ 1.2e−23 in every case (min C ≈ −0.015 at ρ 0.3, the efficient model included; it comes with the higher r_m, not with CCS).
  - The ρz control reproduces `ccs1_psi0`'s `moments.toml` byte for byte.
- **Results, exact refits** (the 8 targets are matched in every row; every other column is untargeted; ψ = 0):

  | Fit | β | γ | λ | r_m | cond. | S13 | sorting / allocation / pay / first stage | ρ_pc (z) | wage slope (z) | draw share of score var | SD(ln q) | ln Q^eff − ln Q̄ | Δlog Q̄_T (quality / staffing) |
  |---|---|---|---|---|---|---|---|---|---|---|---|---|---|
  | Data | | | | | | | | 0.577 | 0.213 | | | | |
  | Efficient (September) | 0.2278 | 0.6194 | 0.1245 | 0.2059 | 30.3 | 864.1 | 379.2 / 23.2 / 446.0 / 15.7 | 0.576 (−0.0) | 0.214 (+0.1) | — | — | — | 0.0149 (0.0018 / 0.0131) |
  | Efficient, ρ 0.3 | 0.0683 | 0.6194 | 0.0713 | 0.3594 | 18.7 | 866.2 | 380.5 / 24.0 / 446.0 / 15.7 | 0.576 (−0.0) | 0.214 (+0.1) | — | — | — | 0.0146 (0.0006 / 0.0140) |
  | **Simple CCS** ($K_d$ 1, ρ 1) | 0.2108 | 0.5694 | 0.1241 | 0.2059 | 28.1 | 1472.8 | 393.0 / 15.8 / 619.5 / 444.6 | 0.298 (−19.9) | 0.258 (+5.9) | 0.672 | 0.1508 / 0.1487 | 0.0205 / 0.0199 | 0.0125 (0.0029 / 0.0096) |
  | CCS + θ ($K_d$ 1, ρ 0.3) | 0.0631 | 0.5684 | 0.0706 | 0.3621 | 19.2 | 1479.6 | 395.5 / 16.8 / 622.7 / 444.7 | 0.298 (−19.9) | 0.258 (+5.9) | 0.672 | 0.1508 / 0.1487 | 0.0018 / 0.0018 | 0.0119 (0.0008 / 0.0111) |
  | CCS + K ($K_d$ 12, ρ 1) | 0.2261 | 0.6145 | 0.1278 | 0.2007 | 30.2 | 896.2 | 380.4 / 22.2 / 460.6 / 33.1 | 0.518 (−4.2) | 0.216 (+0.4) | 0.146 | 0.0435 / 0.0429 | 0.0205 / 0.0199 | 0.0148 (0.0025 / 0.0123) |
  | CCS + θ + K ($K_d$ 12, ρ 0.3) | 0.0678 | 0.6145 | 0.0714 | 0.3590 | 18.7 | 899.3 | 382.4 / 23.2 / 460.6 / 33.1 | 0.518 (−4.2) | 0.216 (+0.4) | 0.146 | 0.0435 / 0.0429 | 0.0018 / 0.0018 | 0.0144 (0.0007 / 0.0137) |

  SD(ln q) and ln Q^eff − ln Q̄ are city / suburb. Δlog Q̄_T is the suburb − city gap in the log teacher index, split into teacher quality (β Δℓ̄) and staffing (−σ Δln N). cond. is the condition number of the scaled moment Jacobian.
- **Reading.**
  - **The simple model fits the targets, not the first stage.** S13 is 1472.8 against 864.1, mostly the first stage (444.6 against 15.7) and teacher pay (619.5 against 446.0: teachers select on worse draws, and the premia miss by −18.3 / −16.9 SE against −15.5 / −14.3). Sorting is unchanged: income and location sorting moments move by ≈ 0.002, children's ability gap stays −0.005 SD, and most of the sorting block's rise (379.2 → 393.0) is the SEDA score gap, whose SD normalization includes the draw's variance.
  - **CFR fixes the draw's share of the score.** With one teacher for all of school, the CFR target (e = 0.0133 per year, K = 12, η = 0.08) pins SD(ln q) ≈ $K(1-\eta)e$ = 0.147 whatever β (model 0.151 / 0.149); with $K_d$ draws it is $K(1-\eta)e/\sqrt{K_d}$ (0.043 at 12). The score loading is $c=s_z/((1-\eta)\chi)$, χ = log 1.12 the bridge, so the draw's share of the adult latent score variance is ≈ $(Ke)^2/(K_d\chi^2+(Ke)^2)$, independent of $s_z$: 0.666 at $K_d$ = 1 and 0.143 at 12, against `ccs_score_draw_share` 0.672 and 0.146. The gap is the model's SD(ln q), 2% above the approximation; with it the formula gives 0.673 / 0.146. The share is fixed by data, not by a free parameter.
  - **ρz cannot repair ρ_pc.** The draw is independent across generations, so at fixed $s_z$ ρ_pc ≈ $\rho_z\sqrt{(1-a)(1-b)}$ = 0.517 ρz, with a = 0.672 the adult draw share and b = 0.186 the child's at grade 4. The evaluations confirm it: ρ_pc 0.387 / 0.464 / 0.500 (z −13.5 / −8.0 / −5.4) at ρz 0.75 / 0.90 / 0.97, against the predicted 0.387 / 0.465 / 0.501. The ceiling at ρz → 1 is 0.517 (−4.3 SE); matching 0.577 would need ρz ≈ 1.12, and ρz² → 1 is far above the NLSY's latent sibling correlation of 0.606. The wage slope stays at 0.258 (+5.9 SE), the draw share at 0.672, and the targets hardly move (criterion ≤ 0.008 at the unchanged ϑ). At ρz 0.97 the first stage still contributes 77.1 and S13 is 1112.6.
  - **θ is almost a relabelling.** At ρ = 0.3, β ↦ ≈ ρβ (ratios 0.299–0.300) and λ, r_m and log κ̃ re-fit, but SD(ln q), the draw share, ρ_pc, the wage slope and the sorting moments are those of ρ = 1 within 0.003, and S13 moves by ≤ 7. CFR pins SD(ln r) = $\beta\,\mathrm{SD}(\ln h_T)/(\rho\sqrt{K_d})$ whatever ρ. What ρ does change:
    - ln Q^eff − ln Q̄ falls from 0.020 to 0.0018 (≈ ρ²);
    - the teacher-quality part of Δlog Q̄_T falls (0.0029 → 0.0008 at $K_d$ 1; 0.0018 → 0.0006 in the efficient model), and staffing takes the rest;
    - λ ≈ 0.125 → 0.071, r_m ≈ 0.205 → 0.36 and log κ̃ ≈ −1.2 → −1.0, in the efficient model too: they move with the CFR measurement concept, not with CCS;
    - the condition number falls to ≈ 19 (19.2, 18.7, 18.7 against 28.1, 30.2, 30.3). With ∂cfr_effect/∂β ∝ 1/ρ, the β column is about 3.3× longer in box-width units, which breaks its near-collinearity with log κ̃. β's box is unchanged, so this is a parametrization effect, not new information.
  - **Only $K_d$ moves the first stage.** CCS + K: ρ_pc 0.518 (−4.2 SE), wage slope 0.216 (+0.4 SE), first stage 33.1, S13 896.2 (+32.1 over the efficient model; 899.3 with θ).
- **Caveats.**
  - href, C̄ and `lyref` stay at the baseline reference, as in 2026-10-26.
  - The ρz rows are fixed-ϑ diagnostics with $s_z$ held, not a re-estimation of the external block. The draw shares a and b do not depend on $s_z$ (above), so re-estimating $s_z$ as well should not raise the ceiling; that was not run.
  - `rdmount` needs a password, which a non-interactive session cannot give; the stashed AD ticket was renewed with `kinit -R` before submission (`LOG.md`).
- **Decision.** None is taken. The baseline (the September efficient fit) is unchanged, and the switch is off by default. The simple model is the transparent starting point for CCS, but at $K_d$ = 1 it cannot be reconciled with the NLSY first stage under the CFR/χ bridge; $K_d$ = 12 is the CCS variant consistent with it. Which to carry forward, if either, is the authors' decision.

### CCS with the six eligible mechanisms (2026-11-02)

This round asks whether constant class size with random teacher assignment works in combination with the other accepted mechanisms (peer effects, housing costs, etc.), in the simple version and with $K_d$ and θ. This is an experiment: the baseline, targets and model spec are unchanged.
- **Design** (`runs/ccs-mech-20261102/`: `PREREG.md`, `LOG.md` with every job and command, `RESULTS.md`):
  - 161 exact refits: the 8 September parameters to the 8 September targets, plus κ_c under C. LM, ≤ 60 iterations, Nz 9. The mechanism flags and magnitudes are the factorial's bit for bit.
  - Simple CCS (`ccs1`, pad 0.6) and CCS + K (`ccs12`, $K_d$ 12, pad 0.3) × all 64 combinations.
  - CCS + θ (`ccs1r03`), CCS + θ + K (`ccs12r03`) and the efficient model with the ρ 0.3 CFR concept (`effr03`) × 11 combinations: none, the six singles, HS, HSP, CHS, CHFSLP.
  - Warm start: the factorial fit of the same combination plus the variant's shift without mechanisms (its Nz 5 refit minus the September fit).
  - The CCS cost is ΔS13 = S13 − S13 of the efficient comparator: the factorial fit at ρ 1, `effr03` at ρ 0.3. Every S13 moment is untargeted.
  - Pre-registered flags, from effect-coded OLS within `ccs1` and `ccs12`: m *mitigates* the CCS cost if its main effect on ΔS13 is < −10; CCS *amplifies* m's income sorting if m's main effect on ΔSI is ≥ +0.05.
- **Code.**
  - An audit found every mechanism correctly supported under `ccs = 1`:
    - P: the peer factor multiplies the common Q̄_T.
    - H: a fixed goods cost leaves Proposition 5's relabelling exact. Proposition 5b fails, but it is never used, and the baseline's r_m C̄ is already such a cost.
    - S and L: the schedule and the floor act on the node's true $h_T$.
    - F: Λ integrates the child's draw.
    - C: n_T is counted by workplace.
  - The only change is CCS-only keys in `spatial_moments.jl`, added to `model_moments` only when `p.ccs`:
    - `ccs_max_abs_x` and `ccs_pad`: refits solve with `verbose = false`, so the pad is now recorded and scored.
    - `ccs_draw_composition`: the adults' own draw by residence (`ccs_lr_adult`, `ccs_gap_lr_adult(_sd)`, `ccs_gap_lr_mkt`) and `ccs_gap_meanlog_mkt_Qbar_adj`, the market-wage gap net of $k\ln\bar Q$ only. `gap_meanlog_mkt_Qadj` also removes the worker's own $k\ln r$.
  - Snapshots: `runs/_code/pre-ccs-mech-20261102/` (= `ccs-r1`), `ccs-mech-c1/` (the reviewed candidate) and `ccs-mech-r1/` (the runs, a copy of c1).
- **Code checks.**
  - *Inert with `ccs` off.*
    - The September fit's `moments.toml` is byte-identical (6811590).
    - The factorial none, P, HSP and CHFSLP are byte-identical to their `ccs-r1` re-evaluations (6811591), which equal the stored factorial moments on every common key (6811185).
    - With CCS on, the stored CCS fits reproduce every old key (6811592).
  - *β = 0 nesting* with each mechanism and with all six: 8/8 (max 7.8e−11, π 1.1e−10). The draw is degenerate there, so this tests only the Q̄/N plumbing.
  - *Per-draw Proposition 5* with each mechanism: 120/120 on the run tree (6813362).
    - The first run failed 110/120 (6811184) on two test artefacts: a single cold node sweep, and comparing h̄ and mean consumption as a mixture of per-draw ratios.
    - They are now compared by numerator and denominator, at 1e−8.
  - *Smoke solves* at the factorial ϑ: 16/16 converged with the pads covered (6811593).
  - Independent reviews of phase 1 and of the results.
- **Runs** (econ-grad, `_code/ccs-mech-r1`, outputs `runs/exp-ccs-mech/`):

  | Run | Job | Tasks | Notes |
  |---|---|---|---|
  | Fits | 6813360 | 161 | all COMPLETED 0:0, 7–90 min; no retry |
  | Nz 13 re-solves | 6822945 | 15 | |
  | Pad checks | 6822946 | 15 | |
  | Multistart | 6822947 | 8 | 4 starts × (1 ± 0.15) at the best-S13 fits of `ccs1` and `ccs12` |
  | Jacobians | 6822948 | 2 | |
  | Sensitivities | 6822949 | 10 | r_p, schedT and ψa at the factorial's low and high values |
- **Accuracy.**
  - All 161 fits are exact: criterion ≤ 9.7e−17. The one exception is ccs1/HFP at 2.6e−13: GE failed at every ΔB + h Jacobian point, so ΔB was frozen; its ϑ equals HF's to 9e−6.
  - Every fit passes the numerics and the pad (max |x| ≤ 0.47 pad).
  - Nz 13 moves no scored moment at the selections by more than 0.0055 SE.
  - Pad checks: 15/15 pass. The only flag is the smooth-floor barrier of the fitted ϑ, present with CCS off too (6811875).
  - The multistarts return to the same ϑ (≤ 1.1e−9).
  - Condition numbers: 30.6 (ccs1/HSP) and 35.1 (ccs12/HSLP), against 35.5 for the factorial HSP.
- **Results** (exact refits; untargeted; blocks are Σ z²; ΔS13 against the efficient comparator, and for the efficient ρ 0.3 rows against the factorial). HSP and HSLP are one fit wherever the licensure floor is slack at schedT 1.74 (|Δϑ| ≤ 4.5e−11). The registered rule resolves a 1e−8 difference to HSLP in `ccs12`.

| Model | Case | S13 | ΔS13 | sorting / allocation / pay / first stage | SI | ρ_pc |
|---|---|---|---|---|---|---|
| Efficient (factorial) | none | 864.1 | — | 379.1 / 23.3 / 446.1 / 15.7 | −0.059 | 0.576 |
| Efficient (factorial) | HSP (best) | 364.0 | — | 296.9 / 22.1 / 24.1 / 20.8 | 0.103 | 0.576 |
| Efficient (factorial) | HS | 364.1 | — | 297.0 / 22.2 / 24.1 / 20.8 | 0.103 | 0.576 |
| Efficient (factorial) | CHS | 512.3 | — | 167.6 / 299.5 / 24.0 / 21.2 | 0.319 | 0.569 |
| Efficient (factorial) | CHFSLP | 509.9 | — | 167.5 / 297.2 / 24.0 / 21.2 | 0.318 | 0.569 |
| Simple CCS ($K_d$ 1) | none | 1473.9 | +609.8 | 393.0 / 15.7 / 620.6 / 444.6 | −0.070 | 0.298 |
| Simple CCS ($K_d$ 1) | HSP (best) | 827.1 | +463.1 | 304.2 / 21.9 / 62.8 / 438.2 | 0.099 | 0.295 |
| Simple CCS ($K_d$ 1) | HS | 827.2 | +463.1 | 304.3 / 21.9 / 62.8 / 438.2 | 0.099 | 0.295 |
| Simple CCS ($K_d$ 1) | CHS | 950.3 | +438.0 | 179.4 / 277.7 / 62.5 / 430.7 | 0.303 | 0.299 |
| Simple CCS ($K_d$ 1) | CHFSLP | 948.6 | +438.7 | 179.3 / 276.1 / 62.6 / 430.7 | 0.301 | 0.299 |
| CCS + K ($K_d$ 12) | none | 896.3 | +32.2 | 380.3 / 22.2 / 460.7 / 33.1 | −0.059 | 0.518 |
| CCS + K ($K_d$ 12) | HSLP (best; = HSP) | 383.2 | +19.2 | 296.9 / 21.5 / 26.7 / 38.1 | 0.106 | 0.517 |
| CCS + K ($K_d$ 12) | HS | 383.3 | +19.2 | 297.0 / 21.6 / 26.7 / 38.1 | 0.106 | 0.517 |
| CCS + K ($K_d$ 12) | CHS | 529.9 | +17.6 | 167.4 / 295.6 / 26.5 / 40.4 | 0.322 | 0.513 |
| CCS + K ($K_d$ 12) | CHFSLP | 527.5 | +17.7 | 167.3 / 293.4 / 26.5 / 40.3 | 0.321 | 0.513 |
| Efficient, ρ 0.3 | none | 866.2 | +2.0 | 380.5 / 24.0 / 446.1 / 15.7 | −0.060 | 0.576 |
| Efficient, ρ 0.3 | HSP (best) | 392.5 | +28.6 | 316.6 / 30.9 / 24.2 / 20.8 | 0.055 | 0.576 |
| Efficient, ρ 0.3 | HS | 392.6 | +28.5 | 316.6 / 30.9 / 24.2 / 20.8 | 0.055 | 0.576 |
| Efficient, ρ 0.3 | CHS | 558.6 | +46.3 | 189.0 / 324.1 / 24.2 / 21.3 | 0.261 | 0.569 |
| Efficient, ρ 0.3 | CHFSLP | 556.0 | +46.2 | 188.9 / 321.7 / 24.2 / 21.3 | 0.260 | 0.569 |
| CCS + θ ($K_d$ 1, ρ 0.3) | none | 1480.6 | +614.4 | 395.4 / 16.8 / 623.7 / 444.7 | −0.073 | 0.298 |
| CCS + θ ($K_d$ 1, ρ 0.3) | HSP (best) | 854.9 | +462.4 | 325.2 / 29.1 / 63.3 / 437.3 | 0.050 | 0.296 |
| CCS + θ ($K_d$ 1, ρ 0.3) | HS | 854.9 | +462.4 | 325.2 / 29.1 / 63.3 / 437.3 | 0.050 | 0.296 |
| CCS + θ ($K_d$ 1, ρ 0.3) | CHS | 994.2 | +435.6 | 201.7 / 299.1 / 63.2 / 430.2 | 0.243 | 0.299 |
| CCS + θ ($K_d$ 1, ρ 0.3) | CHFSLP | 992.4 | +436.3 | 201.6 / 297.4 / 63.2 / 430.2 | 0.242 | 0.299 |
| CCS + θ + K ($K_d$ 12, ρ 0.3) | none | 899.4 | +33.2 | 382.3 / 23.3 / 460.7 / 33.1 | −0.061 | 0.518 |
| CCS + θ + K ($K_d$ 12, ρ 0.3) | HSP (best) | 413.5 | +21.0 | 317.9 / 30.7 / 26.8 / 38.1 | 0.055 | 0.517 |
| CCS + θ + K ($K_d$ 12, ρ 0.3) | HS | 413.5 | +21.0 | 318.0 / 30.7 / 26.8 / 38.1 | 0.055 | 0.517 |
| CCS + θ + K ($K_d$ 12, ρ 0.3) | CHS | 579.2 | +20.6 | 190.2 / 321.7 / 26.7 / 40.5 | 0.260 | 0.513 |
| CCS + θ + K ($K_d$ 12, ρ 0.3) | CHFSLP | 576.7 | +20.7 | 190.1 / 319.4 / 26.7 / 40.5 | 0.259 | 0.513 |

- **Reading.**
  - **CCS works technically with every mechanism.** Every fit is exact, and every check passes.
  - **$K_d$ = 12 is nearly neutral and additive.**
    - The CCS cost is +17.6 to +34.5 across the 64 combinations.
    - Main effects are within 6.8 S13 points of the factorial's, and interactions within 10.8.
    - Best fit: HS/HSP at 383 against 364. At the best fit the cost is the first stage, 17.3 of 19.2 (ρ_pc 0.517).
  - **$K_d$ = 1's first-stage cost cannot be fixed by any mechanism.**
    - ΔS13 is 423–629. The first-stage block alone is +406 to +429: ρ_pc 0.295–0.300 contributes 391–404 in z².
    - S, L and C meet the pre-registered "mitigates" rule, with ΔS13 main effects of −86.9, −71.9 and −24.6. This is z² convexity.
    - CCS lowers the teacher premia by 0.09–0.14 in every combination. That shift costs less once S or L has brought the premia near the data. With the none-shift held fixed, convexity alone gives pay main effects of −66.1 (S) and −52.1 (L), against −66.7 and −62.3.
    - C's effect is the same in the allocation block (main effect −23.5), where CCS lowers the FTE, growth and payroll gaps that C over-predicts.
    - In `ccs1` S×L is +524 against the factorial's +380.
  - **θ adds nothing to CCS.** CCS + θ ≈ simple CCS (ΔS13 +436 to +622 against `effr03`), and CCS + θ + K ≈ CCS + K (+21 to +33).
  - **The ρ 0.3 CFR concept, without CCS, acts through the recalibrated β** (0.228 → 0.07).
    - Effect on S13: −30.0 at H, about +2 at none, F, P, S and L, +5 at C, +28.6 at HS/HSP and +46 at CHS/CHFSLP.
    - At HS it roughly halves composition sorting: SI 0.103 → 0.055; Q-adjusted wage gap +0.0064 → −0.0025.
    - At H it shrinks the suburb's teacher-quality deficit: Δlog Q −0.016 → −0.004.
  - **No sorting amplification.**
    - The largest CCS × m effect on SI is +0.0055 (L, `ccs1`) and +0.0031 (H, `ccs12`), against the +0.05 rule.
    - Simple CCS slightly lowers sorting (mean ΔSI −0.012) and the SEDA score gap.
    - The highest SI is CHSP: 0.303 (`ccs1`) and 0.322 (`ccs12`), against 0.320.
  - **Draw luck sorts only through H, negligibly.**
    - The adults' own-draw gap, suburb − city, is +0.002 to +0.010 SD of ln r with H (`ccs1`; ≤ +0.003 in `ccs12`) and −0.004 to −0.001 without.
    - The wage gaps net of $k(\ln\bar Q+\ln r)$ and of $k\ln\bar Q$ differ by ≤ 0.0016.
  - **F and P stay inert.** ψa 0.25 moves S13 by −0.2.
  - **The sensitivities match the efficient model's.** The exception is schedT under $K_d$ = 1: +340 / −57 at HSP, against +271 / −9.
- **Caveats.**
  - The checks and sensitivities ran on HSP in `ccs1` and HSLP in `ccs12`. The licensure floor binds only in HSLP at schedT 0.96, so that contrast (+340 against +34) is partly the selection.
  - In 3 of 179 LM runs, a Jacobian point failed to solve (GE not converged in 120 iterations); all three runs still ended exact.
  - No multistart was run at `effr03`.
  - href, C̄ and `lyref` stay at the baseline reference, as in the earlier CCS rounds.
- **Decision.** None is taken. The baseline (the September efficient fit) is unchanged, the switch is off by default, and the theory note is not edited. CCS is compatible with every eligible mechanism. Under $K_d$ = 12 it leaves the factorial's ranking and sorting conclusions intact. Under $K_d$ = 1 the first-stage miss remains whatever the mechanisms.

### Assortative assignment of teachers within a location (2026-11-18)

This round refits the simple CCS model with an assortative assignment of teachers to students and asks whether the degree of assortativeness can be estimated. It is an experiment: the baseline, targets and model spec are unchanged.

- **Model.** Simple CCS ($K_d$ = 1, ρ = 1, ψ = 0). A student's rank in ability among the students schooled in her location and her teacher's rank in ln h_eff among the teachers working there are linked by a Gaussian copula with correlation ϱ. ϱ = 0 is the random draw of the CCS model; ϱ = 1 is PAM. Classes stay equal-sized. Ability lies on Nz nodes and ties within a node are broken at random, so each cell (location, ability node) has its own law of the draw x, and the realised correlation of ln z and x at ϱ = 1 is 0.954 at Nz 5 and 0.978 at Nz 9.
- **Code.**
  - `assignment/pam_core.jl` holds the solver (`PamGrid`, the cell rules, `solve_ge_pam`), moved from `assignment/pam_full.jl`. `spatial_continuous.jl` is not edited.
  - ϱ is the 29th entry of ϑ (`:ϱ`; CLI names `varrho`, `rho_pam`), bounded to [0, 1] when freed and 0 otherwise. `--external pam=1` requires `--fix varrho=x` or `--free varrho`, CCS with `ccs_draws` = 1 and `ccs_rho` = 1, and no college.
  - `RHO_PC_TARGET` is the NLSY mother–child latent correlation (0.5766, SE 0.0140; the first stage's `NLSY.rho_pc`). It joins the target list only under PAM or with `--activate rho_pc`.
  - `--active-set` (in `--polish`) holds a parameter at a bound when the LM step points out of the box and re-solves the step for the others.
  - Moments under PAM: `micro_sample` and `micro_sample_split` use the laws of the student's cell; `ability_moments_pam` draws the child's teacher from her own cell (her mother's residence, her own node) and adds the cells' within-rule variance and the covariance of the draw with ability to the score SD; `quality_value` pools the cell rules across locations node by node. Every other key goes through the cell's `choice_maps` and keeps its definition. The audit of every key is in the round's `LOG.md` §3. New diagnostic keys carry the prefix `pam_`.
  - TikTak, the screen, the standard errors, the counterfactuals and the supply audit refuse PAM.
- **Verification** (`runs/pam-20261118/LOG.md` §5, `REVIEW1.md`).
  - Without the switch, four stored fits re-evaluate to byte-identical `moments.toml`.
  - At ϱ = 0 the PAM path matches the CCS path to solver tolerance (targets within 4.5e−6 relative), and the ϱ = 0 refit equals `exp-ccs/refit/ccs1_psi0` (S13 1472.8 in both).
  - Two independent Monte Carlo simulations from primitives, one of which builds the assignment from ranks without the cell rules, reproduce the mother–child correlation, the wage slope, the score SD and the teacher moments at ϱ = 0, 0.5–0.6 and 1 (largest gap in the correlation 2.4e−4).
- **Design** (`runs/pam-20261118/`; fits in `runs/exp-pam/`; code `_code/pam-r1/`; pad 0.9; LM from a single start).
  - Pre-registered: (A) a profile of exact 8-on-8 refits at ϱ ∈ {0, 0.25, 0.5, 0.75, 0.9, 1}; (B) ϱ free with the mother–child correlation as ninth target (the primary estimate), and a variant that also targets the wage slope.
  - Added before any refit result was read: (C) $s_z$ and σ_ϵ freed on the wage slope and the pooled 90/10, at ϱ ∈ {0, 0.5, 1} and with ϱ free; (D) the primary estimate at ρz = 0.65 and 0.75; (E) the primary estimate at Nz 9.
- **Results** ([`RESULTS.md`](runs/pam-20261118/RESULTS.md), [`compare_table.md`](runs/pam-20261118/compare_table.md)). S10 is S13 without the first-stage block.

  | Fit | ϱ | $s_z$ | β | γ | criterion | ρ_pc (z) | wage slope (z) | S13 | S10 |
  |---|---|---|---|---|---|---|---|---|---|
  | (A) | 0 | 0.196 | 0.211 | 0.569 | 7.6e−19 | 0.298 (−19.9) | 0.258 (+5.9) | 1472.8 | 1028.3 |
  | (A) | 0.25 | 0.196 | 0.203 | 0.546 | 4.4e−18 | 0.369 (−14.8) | 0.293 (+10.4) | 1476.3 | 1138.1 |
  | (A) | 0.5 | 0.196 | 0.197 | 0.528 | 3.7e−17 | 0.437 (−10.0) | 0.324 (+14.4) | 1560.3 | 1242.7 |
  | (A) | 0.75 | 0.196 | 0.191 | 0.513 | 5.2e−9 | 0.502 (−5.3) | 0.352 (+18.1) | 1707.1 | 1341.3 |
  | (A) | 0.9 | 0.196 | 0.189 | 0.505 | 3.3e−18 | 0.540 (−2.6) | 0.368 (+20.2) | 1821.1 | 1397.6 |
  | (A) | 1 | 0.196 | 0.187 | 0.501 | 3.4e−18 | 0.565 (−0.85) | 0.378 (+21.5) | 1906.9 | 1434.0 |
  | (B) ϱ free | 1 (bound) | 0.196 | 0.177 | 0.506 | 0.683 | 0.565 (−0.80)† | 0.368 (+20.2) | 1809.4 | 1392.3 |
  | (B) + wage slope | 0 (bound) | 0.196 | 0.029 | 0.619 | 8.84 | 0.565 (−0.80)† | 0.214 (+0.2)† | 868.5 | 852.1 |
  | (C) | 0 | 0.125 | 0.220 | 0.597 | 5.1e−18 | 0.298 (−19.9) | 0.213† | 1326.6 | 913.9 |
  | (C) | 0.5 | 0.073 | 0.220 | 0.598 | 6.0e−18 | 0.437 (−10.0) | 0.213† | 1030.3 | 914.9 |
  | (C) | 1 | 0.050 (bound) | 0.215 | 0.598 | 0.0062 | 0.565 (−0.83) | 0.213† | 933.2 | 916.8 |
  | (C) ϱ free | 1 (bound) | 0.050 (bound) | 0.214 | 0.598 | 0.696 | 0.565 (−0.83)† | 0.213† | 932.7 | 916.3 |
  | (D) ρz 0.65 | 0.789 | 0.196 | 0.191 | 0.511 | 7.9e−17 | 0.577† | 0.356 (+18.6) | 1714.5 | 1357.2 |
  | (D) ρz 0.75 | 0.525 | 0.196 | 0.196 | 0.526 | 7.3e−17 | 0.577† | 0.327 (+14.8) | 1484.4 | 1255.5 |
  | (E) Nz 9 | 1 (bound) | 0.196 | 0.183 | 0.497 | 0.163 | 0.571 (−0.40)† | 0.379 (+21.5) | 1926.4 | 1452.2 |

  † Targeted in that row.

  - **The refit exists and is smooth in ϱ.** β falls because PAM raises the teachers' SD of ln h_eff that the CFR experiment scales by (0.709 → 0.798); the SD of ln q within a location stays at 0.150.
  - **The estimate of ϱ is a corner that carries no information.** In the model ρ_pc rises with ϱ towards about ρz and cannot pass it, and the first stage set ρz equal to the data's ρ_pc. Unrefitted, ρ_pc at ϱ = 1 is 0.5635, 0.5703, 0.5730 and 0.5741 at Nz 5, 9, 15 and 21. ρz and ρ_pc share one sampling error, so no standard error for ϱ is meaningful.
  - **ρ_pc identifies a curve.** (D) fits exactly with an interior ϱ, close to the linear rule ρ_pc ≈ ρz (0.516 + 0.463 ϱ) read off the profile.
  - **The overidentified variant is not an estimate of ϱ.** It ends at ϱ = 0 with β = 0.029: it matches both first-stage moments by removing the draw (share of the score variance 0.03) and misses the CFR effect by 2.9 SEs. Its other parameters are the September fit's.
  - **PAM's cost on validation runs through $s_z$.** At the first-stage $s_z$, S10 rises by 406 from ϱ = 0 to 1, of which 393 is teacher pay; the non-teachers' 90/10 goes from 3.84 to 4.41 and the teachers' ability gap from −0.34 to −0.68 SD. In (C), S10 is 914–917 at every ϱ and the eight parameters hardly depend on ϱ.
  - **In (C) ability's own dispersion collapses.** Ability's own SD of log earnings, $s_z/(1-\eta)$, is 0.136, 0.079 and 0.054 at ϱ = 0, 0.5 and 1, against 0.16 for the draw, which the CFR target fixes. The ϱ = 1 fit sits at the lower bound of $s_z$ and is not exact (60 iterations, largest residual 0.08 SE).
  - **No sorting.** Children's ability gap −0.005 → −0.009 SD, earnings gap −0.012 → −0.016, SEDA score gap 0.042 → 0.020 over the profile; the sorting block 393.0 → 412.5.
- **Caveats.**
  - Grid: the corner fit's S10 moves by 60 between Nz 5 and 9, almost all in teacher pay, and pad 0.9 covers the cell rules only up to about Nz 15.
  - The score loading c = $s_z/((1-\eta)\chi)$ treats a score SD as $s_z$; the model's own score SD is 0.34 at ϱ = 0 and about 0.5 at ϱ = 1. Both first-stage moments depend on c.
  - Every fit is a local LM polish from one start. The lower-bound solution of the overidentified variant was reached from the ϱ = 0.5 profile point only.
  - Not tested under PAM: the split model, fertility, peers, and `pooled_p9010` against an independent computation.
- **Decision.** None is taken. The baseline (the September efficient fit) is unchanged and the switch is off by default. ϱ is not identified by the current targets separately from ρz. An estimate needs ρz, $s_z$ and ϱ estimated jointly with a moment that separates inherited ability from the assigned teacher. Candidates are the within-district correlation of teacher value added with students' prior achievement, and the latent sibling correlation (NLSY 0.606, reported by the first stage but not computed in equilibrium). PAM with $K_d$ > 1 is not implemented.

### Housing sector after Eckert and Kleineberg (2026-12-10)

This round adds a housing market to the two-location model, refits it and compares it with the baseline and HS. It is an experiment: the baseline, targets and model spec are unchanged.

- **Model.** Adults rent housing at $R_r$ in their residence. Indirect utility of an outlay X is μ[log(X − R_r hmin C̄) − aH log R_r]: Stone–Geary, and Cobb–Douglas (the paper's form) at hmin = 0. Rent enters in two places only, the amenity B_r − μ aH log R_r and the residence's goods cost R_r hmin C̄. Demand is H = hmin C̄ + aH S/R_r with S the supernumerary consumption. Supply is either given rents with residual stocks (`hsupply = :rents`, used in calibration) or H_r = hstock_r (R_r/rent0_r)^ξ_r with rents solved in `solve_ge` (`:stock`). Rents go to absentee owners or to a fund (`rentfund`) paying D per unit of the local tax base, untaxed and outside the school budget (EK App. A.6); the net rate on earnings is then 1 − t + D. Not built: EK's rent-tax school finance, shares by education and parenthood, and a lump-sum payout.
- **Nesting.** With a common share, no floor, absentee owners and given rents the model is the baseline with ΔB shifted by μ aH g, g = log(R₂/R₁). ΔB and g are not separately identified.
- **Code.**
  - `spatial_continuous.jl` §7b and the `Params` fields `aH`, `hmin`, `rent`, `hsupply`, `hstock`, `rent0`, `ξH`, `rentfund`, `hdiv`; `housing/` (README, `housing.jl` with `housing_stats`, tests, `housing_counterfactual.jl`).
  - Calibration: `--external aH=`, `hmin=`, `rent_gap=`, `rentfund=0|1`. `problem_setup` refuses `:stock`. The housing rows (`HOUSING_TARGETS`: share, shares by income tercile, median spending gap) are validation outputs and are never targeted. The dividend is excluded from every income moment. The WTP denominator adds back the floor cost (`outlay_addback`).
  - The rent fixed point damps the rent level and moves relative rents by a secant gain; plain damping cycles because residents respond to relative rents with a slope near −6. `:stock` solves start from the benchmark.
  - The assignment wrapper (`assignment/pam_core.jl`) refuses `:stock` and the fund.
- **Inputs** (`data/spatial/housing_ek.py`, `estimates/settings/housing_ek.md`). Quality-adjusted renters' gap g = 0.037 (SE 0.014; range 0.006–0.062), likely an upper bound; CE 2018 housing share 0.258 (0.004). Stone–Geary: aH = 0.178 and floor spending 0.0971 of the mean outlay (`housing_transport.md`), with hmin rescaled in a second pass to hold that ratio at the fit.
- **Verification** (`runs/housing-ek-20261210/LOG.md`, `REVIEW1.md`).
  - Sector off: solutions bitwise identical to the previous code in every model variant, and `moments.toml` of the baseline and HS byte-identical (157 keys).
  - Nesting: `ek_abs` reproduces the baseline's non-housing moments within 6.3e−10; Stone–Geary equals `pres` plus the amenity shift to 1.8e−15 in the toy model.
  - Stocks inverted at given rents and re-solved, cold or from perturbed rents, return the rents within 1.5e−7. Fund identity within 9.3e−8, school budget within 1.1e−6.
  - Independent review with its own quadrature: housing spending, D, the school budget and the (s, e) first-order conditions reproduced; four distant rent starts return to one equilibrium; no blocker.
  - Tests: `housing/test_housing.sh` (toy 172/172, baseline 37/37).
- **Design** (`runs/housing-ek-20261210/`; fits in `runs/exp-housing-ek/`; code `_code/housing-r1/`). Exact 8-on-8 refits at Nz 9 by LM polish, scored on the factorial's 13 untargeted moments. Cases: Cobb–Douglas (`ek`) and Stone–Geary (`sg`), each with the fund or absentee owners (`_abs`), at g = 0.006, 0.037 and 0.114, with and without the salary schedule (`S`; r_p = 0), and with η re-derived for the fund (`_eta`).
- **Results** ([`RESULTS.md`](runs/housing-ek-20261210/RESULTS.md), [`scores.md`](runs/housing-ek-20261210/scores.md)). Every case is an exact fit (criterion ≤ 7.3e−17; `eta_only` 2.2e−15). Blocks are sorting / allocation / pay / first stage.

  | case | S13 | blocks | SI | note |
  |---|---|---|---|---|
  | none (baseline refit) | 864.13 | 379.1 / 23.3 / 446.1 / 15.7 | −0.06 | |
  | S | 442.45 | 350.4 / 46.7 / 24.5 / 20.8 | −0.02 | schedule, r_p = 0 |
  | HS | 364.11 | 297.0 / 22.2 / 24.1 / 20.8 | +0.10 | schedule, r_p = 0.020 |
  | ek_abs | 864.13 | 379.1 / 23.3 / 446.1 / 15.7 | −0.06 | nests the baseline |
  | ek | 864.18 | 379.2 / 23.3 / 446.1 / 15.7 | −0.06 | D 0.288; g = 0.006 and 0.114 identical but for ΔB |
  | ek_eta | 805.43 | 376.1 / 25.7 / 387.4 / 16.3 | −0.05 | η 0.0620; `eta_only` (no housing) 805.37 |
  | sg_abs | 574.16 | 361.8 / 19.5 / 165.7 / 27.1 | −0.02 | hmin 0.0803 |
  | sg | 572.56 | 361.6 / 19.6 / 164.1 / 27.3 | −0.02 | hmin 0.1084, D 0.288 |
  | sg_g114 | 567.36 | 372.7 / 3.3 / 164.3 / 27.1 | −0.01 | |
  | sg_eta | 548.86 | 358.6 / 21.9 / 138.8 / 29.6 | −0.02 | |
  | sg_phi | 570.89 | 361.6 / 18.4 / 164.0 / 26.9 | −0.02 | absentee; φ lowered to hold s_O |
  | ekS | 442.56 | 350.5 / 46.7 / 24.5 / 20.8 | −0.02 | reproduces S |
  | sgS | 419.32 | 336.0 / 38.3 / 21.2 / 23.9 | +0.01 | |
  | sgS_g114 | 388.73 | 318.2 / 25.6 / 21.1 / 23.8 | +0.05 | best case without r_p |

  - **Cobb–Douglas housing is neutral.** ΔB is 0.0674, 0.0756 and 0.0953 at g = 0.006, 0.037 and 0.114, and nothing else moves. The share does not matter either (aH = 0.35: S13 864.20).
  - **The fund is a scale change.** D = 0.288 raises the net return to earnings from 0.984 to 1.272. The refit raises r_m in proportion to the outlay (r_m C̄/outlay stays 0.2256), and S13 moves by +0.05. Goods investment rises from 0.078 to 0.101 of earnings (data 0.0789), because the dividend is proportional to earnings and so subsidises the (s, e) margin. With η = (S − t)/(1 − t + D) = 0.0620 and φ scaled to hold s_O, goods investment is 0.0787 and S13 805.4; the fall is η's own.
  - **The floor moves teacher pay.** Under `sg`, log κ̃ rises from −1.204 to −1.116 and γ from 0.619 to 0.750; s_T/s_O goes from 0.761 to 0.900, teachers' ability from −0.287 to −0.148 SD and the premia from −0.72/−0.63 to −0.43/−0.33. The gender gap widens (0.302 → 0.347) and the wage slope falls (0.214 → 0.198). The gain survives holding s_O (`sg_phi`).
  - **The rent gap acts through the floor.** R_r hmin C̄ is a fixed charge that is higher in the suburb. At g = 0.114 the allocation block falls from 19.6 to 3.3 (FTE gap 0.021 → 0.002) but the score-level gap moves away from the data. With the schedule, `sgS_g114` closes about 60% of HS's gain over S in the sorting block and 86% in the allocation block.
  - **Housing validation.** Stone–Geary shares by income tercile are 0.337/0.274/0.226 (data 0.316/0.272/0.233); Cobb–Douglas shares are flat. The median spending gap is 0.010 (ek), 0.020 (sg) and 0.050–0.054 (g = 0.114) against 0.114.
  - **Grid.** At Nz 13 no scored moment of `ek`, `ek_eta`, `sg` or `sgS` moves by more than 0.0013 SE.
  - **Floor audit.** About 450 of the 1,728 teacher nodes (280 with the schedule) cannot pay the Stone–Geary floor in either location; they carry no mass, and the mass at the consumption floor is below 1e−35 in every case.
- **Counterfactual** ([`COUNTERFACTUAL.md`](runs/housing-ek-20261210/COUNTERFACTUAL.md)). A 10% suburban teacher-pay raise, financed by the suburb's tax, under given rents (A), fixed stocks (B) and stocks with elasticities 1.93 and 2.69 (C).
  - Every counterfactual starts from the benchmark, whose cold re-solve reproduces the fit's `moments.toml` exactly (186 keys).
  - **The raise pushes residents out of the suburb.** It raises t₂ by 0.45 points (`ek`) or 0.72 (`sg`). Teachers gain, but for everyone else the tax outweighs the better schools. The suburban share of adults falls by 1.3 points at given rents under `ek` and by 2.1 under `sg`.
  - **Schools and sorting respond strongly, and almost identically under A, B and C.** Under `ek` the teacher-per-pupil gap rises by 0.20, the score gap by 0.61, the earnings gap from −0.010 to +0.091 and the parental-income gradient of the city share from +0.011 to −0.084. Under `sg` the same changes are +0.28, +0.83, −0.005 → +0.141 and +0.006 → −0.137. A, B and C differ by at most 0.007 in any of them. These are steady-state comparisons.
  - **Rents.** With fixed stocks both rents rise 6–8%, because incomes rise. The suburb's relative rent rises under `ek` (+0.011; the outflow is 1.32 times its given-rents value, 1.07 with elastic stocks) and falls under `sg` (−0.005; 0.94 and 0.92).
  - **Amenity check.** A suburban amenity higher by 0.05 raises the suburban share by 0.067 at given rents; fixed stocks leave 41% of that under `ek` and 27% under `sg`, elastic stocks 69% and 63%.
- **Caveats.**
  - Rents are owed to the fund in proportion to earnings, EK's rule, which subsidises investment; the `_eta` cases correct the goods share but not σ_ϵ or the frozen C̄ and h̄.
  - The rent gap is measured for renters and is probably an upper bound on the constant-quality gap. The case g = 0.114 reads the whole spending gap as a price gap and is a sensitivity, not an estimate.
  - Stone–Geary fits are slow (35–60 minutes; up to 65 minutes per LM iteration with the schedule) and each needed a second pass to hold the floor ratio.
  - Every fit is a local LM polish from one start.
- **Decision.** None is taken. The baseline is unchanged and the sector is off by default.

## 5. To-do

The 2026-10-19 mechanism adoption scope and 2026-10-18 baseline policy control all plans below. Earlier permission to develop and test candidates does not authorize adopting mechanisms outside the current scope or changing the first-pass baseline or the restored model spec. Any proposed adoption requires evidence sufficient for confidence in the model changes and an explicit decision by the authors.

### Mechanism adoption scope (2026-10-19)

**Decision.** Following the review of likely referee objections, we accept the first group of mechanisms as the only additional mechanisms we are willing to adopt for now. The basis is an observable economic or institutional counterpart and independent evidence for the implementation, rather than improved calibration fit alone. Relative to the September first-pass model, the exclusive list is:

| Eligible mechanism | Evidence and implementation discipline |
|---|---|
| Separate residence and workplace choices; commuting | Match the relevant geography, residence/workplace flows and commuting costs. |
| Local housing costs | Distinguish housing expenditure from quality-adjusted prices and document the mapping into the household budget. |
| Fertility/parenthood shocks | Discipline parenthood probabilities and timing with demographic evidence; justify how parenthood changes school valuation. |
| Education-based teacher salary schedules | Ground pay rewards in observed salary schedules and credentials. |
| Teacher education and licensure requirements | Use actual entry requirements; observed mean teacher schooling is not a minimum requirement. |
| Peer effects | Independently support the magnitude, timing and functional form, and distinguish peer composition from teacher effectiveness. |

**Eligibility is not adoption.** Keep the exactly identified 2026-09-29 fit in `runs/exact-polish-base/` (first-pass commit `d88afb4`, 2026-09-30) as the baseline, with its specification, parameters, inputs, targets and validation outcomes preserved. This decision changes no model code, configuration or fit, and does not approve a particular historical prototype. Changing the baseline or restored model spec still requires supporting evidence and an explicit decision by the authors.

**Outside the current scope.** Every additional mechanism outside the six above remains ineligible for adoption unless this policy is revised. This includes ability-, BA- and income-graded suburban tastes; general and ability-graded teaching costs; teacher-specific preference exemptions; endogenous college choice; fitted suburban teaching-job preferences and staffing closures; and other extensions in the lower-ranked groups of the review. Institutional licensure requirements do not approve the earlier fitted licensure-cost block. Parenthood heterogeneity does not by itself approve a special ability-fertility gradient or zero school valuation for childless households. The list also gives no blanket approval to richer housing/access specifications or other separately ranked extensions.

**Historical work and calibration diagnostics.** Preserve all previous experiments, code switches, fitted outputs, candidate designations and run histories. C4′ and P·TB·Y·D0·ρ remain historical experimental candidates; neither is eligible for adoption as a package under this scope because each contains excluded mechanisms. Earlier plans below remain as provenance and are superseded where they propose a broader adoption scope. Measurement checks, sensitivity analysis and calibration validation remain distinct from adopting additional mechanisms; they do not change the baseline or its target definitions. B1 remains sealed. This documentation update launches no jobs.

### Accepted preferences and next sequence (2026-10-16)

Historical preferences and sequence, superseded on adoption scope by the October 19 decision above.

**Decision.** The recommendations following round 2026-10-15c are provisionally accepted, provided all previous work is preserved. The preference is to err on the side of simplicity, with skepticism about several recent extensions, specifically college choice and licensure, because they substantially depart from the previous model structure. New mechanisms may nevertheless be tried to make progress. This accepts an experimental direction, not any particular extension or final specification.

**Implications for model selection.**

- Preserve the September exact fit as the reference and retain C4′, S1·R·E and the round-c fits as historical evidence. Their existing designations and selection outcomes are unchanged.
- Treat M3's college choice and licensure as optional experimental blocks. The October 15 instruction to retain them is no longer a requirement for every new candidate. Their documented gains in teacher schooling and selection remain evidence, but must be weighed against the departure from the original structure.
- Include a simpler candidate close to the September model and comparisons with extensions removed where feasible. Refit comparable targets, state any changed identification/target map, and report the fit lost or gained when a block is removed. Do not assume simply switching a block off at another model's fitted parameters establishes its best attainable fit.
- Prefer the smallest change that addresses an identified failure. Record extra parameters, economic assumptions and independent identifying evidence alongside fit; do not select a more complex model on its aggregate score alone. Retain unsuccessful experiments rather than deleting them.
- New household groups, detailed housing demand and hiring rules are hypotheses to assess. None is adopted by this approval, and no complexity penalty or acceptance threshold is changed retroactively.

**Authorized next sequence.**

1. **Measurement first.** Pre-specify the population, weighting, income and race-composition concepts before the remaining calculations. Re-score existing fits under both the original and alternative definitions. Acknowledge that within-race V4, V5 and V6z have already been inspected. Keep the exercise diagnostic: a replacement target set requires consistent first-stage estimation and a separately specified comparison.
2. **Isolate teacher-quality sorting.** Measure teacher human capital by residence and workplace, and use the income preference switched off for teachers as a diagnostic. Start from the saved Y/D and staffing-targeted comparators, while retaining the simpler reference. This diagnostic exemption is not itself a proposed permanent economic assumption.
3. **Test a small, simple comparison.** If the teacher-quality route is confirmed, test a minimal allocation/hiring margin that changes who fills positions, with independent teacher-composition evidence where available. Compare simpler variants before building out college/licensure, explicit household groups or detailed housing. Decide whether those larger additions are needed from the measurement and mechanism evidence.
4. **Validate before adoption and inference.** Pre-specify targets versus validation and joint acceptance criteria, including staffing, teacher residence/commuting, selection, achievement levels and growth, and the gender wage gap. Use Nz ≥ 9 and a finer-grid check for strongly sorted candidates. Complete identification, sample/payroll alignment and in-equilibrium first-stage checks before the full bootstrap.

**What the current mechanisms mean.**

- **Income-dependent sorting (Y).** Residential sorting means households with different incomes choose different locations. The implemented Y term adds $\zeta_y(\log\hat y-\ell_{y,\mathrm{ref}})$ to the utility of suburban residence, with the city interaction normalized to zero. Here $\hat y$ is the node's predicted pre-tax income and the reference is frozen. For positive $\zeta_y$, higher-income households receive a larger suburban preference. It affects location choice and, through location values, occupation/education choices. It is a reduced-form stand-in for income-dependent willingness to pay for housing or amenities; it does not solve housing quantities, rents or housing supply. Its coefficient is fitted to the parental-income city-share gradient, so matching that gradient is a target fit rather than independent validation.
- **Teacher demand (D).** The earlier supply-driven allocation lets teachers' choices determine staffing at the posted pay schedules. D instead imposes a rule for the suburb/city gap in teaching positions per pupil (`fte_rule`). The solver adjusts the relative workplace access/rationing term $b_T$ until teachers' workplace choices satisfy that rule. D0 sets the log gap to zero: equal teacher positions per pupil, not equal total teacher counts. The rule is imposed rather than derived from district optimization or a detailed budget, and the existing choice model still determines teacher quality among those filling positions. Thus D is a minimal staffing closure, not yet a full model of district hiring. R is the comparator that fits $b_T$ to the observed FTE gap; at an exact fit it corresponds to D with that observed gap as the rule.
- **Why test them together?** Y asks whether income-related location preferences can account for household sorting; D asks whether limited teaching positions can prevent household location choices from determining staffing unchecked. The latest tests show their combination improves several moments, but excessive teacher-quality sorting remains. These results do not establish that either device must survive in the final specification.

**Preservation.** All existing source, fitted parameters, moments, outputs, inputs, preregistrations and snapshots remain intact. Never overwrite historical runs; use a new named round, separate output directories, and switches/configurations that preserve prior behavior. Preserve uncommitted work and sealed-data ignore rules. Before this documentation edit, the calibration note, this log and `runs/README.md` were archived and every member verified by SHA-256 in `runs/_code/accepted-preferences-20261016/`. This is a local documentation snapshot; the earlier source/evidence checkpoint remains separately available. No source or model output changes in this update.

**Readiness.** Clear to proceed with measurement design, diagnostic re-scoring and the small experimental sequence above without another general approval request. The immediate deliverable is the pre-specified measurement comparison and simple candidate/target map. Final specification choice remains open; approval does not authorize opening sealed B1. Parallel or potentially long computations must use SLURM with the existing credential, logging and provenance requirements. This documentation update launches no estimation or data jobs.

### Next round (proposed after 2026-10-15c)

Historical proposal, provisionally accepted on October 16 subject to the simplicity and preservation preferences above. Measurement diagnostics may proceed; explicit group structure remains an option to assess, not a selected model requirement. The original proposal is retained to distinguish its recommendations from the subsequent qualifications.

1. **Decide how the model treats race before adding mechanisms.** Every sorting target mixes in between-race composition, and the model has no race ([round 2026-10-15c](#round-2026-10-15c-income-graded-sorting-y-and-teacher-demand-d)). A raceless model with the full income distribution should produce the part of the between-race location differences that runs through income, but not the rest: segregation, wealth, discrimination and preferences.
   - **(a) Race-consistent re-scoring: a diagnostic and data work only; first.**
     - Re-measure V1, V3, V4, V5, V6a and V6z under a race-consistent concept, on the same partition, sample and bootstrap. Prefer a concept that removes only the between-race differences not explained by income, for example by reweighting groups to a common income distribution. Pooled within-race gaps are a bound. Sources: SEDA subgroups, ACS district tables by race, NLSY79 by race.
     - Register every construction choice before computing V1, V3 and V6a by race: population shares (1979 or 2018, national or CZ), groups, tercile convention, `wa` or `wp`, CZ sample and weights, and the income concept (family income or individual earnings, i.e. household structure). The registration must state that within-race V4, V5 and V6z have already been seen.
     - Re-score every fit (C4′, S1·R·E and all round-c candidates) under both concepts in one permanent table. This needs no new runs.
     - This is not a replacement target set unless the first stage (ability, wage dispersion, teacher shares) is re-estimated on the same concept. Any selection under new targets is a new round.
   - **(b) Model the group dimension: likely needed for this model's purpose.**
     - Teacher mobility responds to student composition (Hanushek, Kain and Rivkin 2004; Jackson 2009). Without the group dimension the model absorbs that in b_T, and pay or composition counterfactuals inherit the error.
     - A minimal version adds an exogenous household type whose location composition comes from the data: white students are 29% of city and 54% of suburban assessments. Teachers' workplace value may then depend on composition.
     - Frame group differences as resources and circumstances, not as the model's inherited ability.
   - *Recommendation:* run (a) first, because it is cheap and shows how much of each sorting miss is concept. Then decide on (b).
2. **Then teacher-quality sorting.** Growth misses by about 6 SE against either race concept.
   - First isolate the route: add a teacher-human-capital-by-residence moment and check ζ_y switched off for teachers.
   - Then test a hiring margin that limits how far teacher quality follows teachers' residence, for example filling positions from a common applicant pool by credentials or seniority.
   - Discipline it with teacher-quality gaps by locale, such as the CRDC shares of novice and uncertified teachers.
3. **Keep the demand closure.** Income-graded sorting without it prices teachers out of the suburb (S1·Y). D0 and R give the same sorting; D0 leaves FTE as validation.
4. **B1.** It stays sealed.
   - When it is opened, on the authors' instruction, it is compared as sealed with the model's `ba_share_gap`, as an all-race moment.
   - Under race-consistent targets, its between-race component is a stated caveat.
   - A within-race B1 needs the authors' instruction and a definition fixed before opening.
5. **Unchanged.** M3 with γ < 1 and S1; fits at Nz ≥ 9 with Nz = 13 checks; non-homothetic housing (CGHH-style quality tiers) as the structural successor to the reduced-form ζ_y once the concepts are settled.

### Accepted development plan (2026-10-15)

Historical authorization and sequence. The October 19 exclusive mechanism list above controls adoption scope and supersedes the broader October 15 and 16 plans. Preserve this plan and its associated results as the record of that round.

**Decision and scope.** After reviewing both October 15 rounds, the recommendations were provisionally accepted on condition that previous work remains preserved. Development can proceed without another general approval request. This accepts a research direction, not a fitted specification: retain the September exact baseline, C4′ as the designated development candidate and S1·R·E as a diagnostic benchmark. The historical experiment scores and selection decisions stand. This documentation update launches no model runs.

**Preservation is a requirement of the accepted plan.** Before this update, current source, configuration, spatial notes and selected fit evidence were copied into the verified local archive `runs/_code/accepted-direction-20261015/`. It contains 505 files with a SHA-256 manifest, the Git HEAD and working-tree status, including uncommitted source changes. The archive is Git-ignored and local to ResearchDrive; it is not a separate off-site backup or a complete optimizer/raw-data checkpoint. All existing run directories, empirical inputs, preregistrations, working logs and earlier code snapshots remain in place. Sealed hold-out contents were not read or archived.

- Never overwrite historical fitted parameters, moments, diagnostics, case lists, protocols or snapshots. Use a new named round and separate output directories; keep reference units and input vintages explicit.
- Add new mechanisms through configurations/switches that retain existing behavior when disabled. Verify the September baseline and C4′ configurations before substantive new runs, and preserve S1·R·E for comparison.
- Snapshot the new round's code, configuration and input provenance before estimation. Keep raw/generated/hold-out ignore rules and the untracked status of local `AGENTS.md` intact. Do not reset, clean or discard existing uncommitted work.

**Next sequence.**

1. **Write a small comparison before running it.** Specify the economic mechanisms, parameter-to-moment map, candidate configurations, scoring components and numerical acceptance thresholds. The main comparison should distinguish the contribution of income-dependent sorting from explicit teacher demand, then evaluate their combination. Keep new parameters tied to independent evidence where available; any outcome used to estimate a parameter must be labelled targeted.
2. **Retain the successful education block and repair supply.** Carry forward M3's college/occupation choice and licensure, with estimated $\gamma<1$, and use S1's commuting-friction repair in new candidates. Preserve the original C4′ configuration for comparison. Report own-location, cross-location, ratio and small-district elasticities with their adjustment margins; matching all-worker crossing alone is insufficient.
3. **Test income-dependent residential sorting.** Prioritize non-homothetic housing or amenity demand, meaning expenditure shares vary with income, rather than an amenity exclusively for BA holders. Discipline it using housing budget shares and rental distributions, recognizing that spending is not a quality-adjusted price. A bounded calculation with explicitly fixed aggregates should precede full equilibrium. The failed uniform charge and bounded-access test do not reject housing quantities/endogenous rents. Do not try to obtain sorting simply by raising school-quality WTP, already too income-elastic. Additional broad Roy, contemporaneous peer-effect or persistence searches are lower priority.
4. **Replace the staffing reduced form with teacher demand.** Test district budgets, authorized positions, hiring/rationing rules or class-size constraints that jointly explain salary and FTE per pupil. Define how available positions are filled and how selection affects school quality. Keep $b_T$ as a diagnostic comparator, not an unexplained permanent substitute for demand.
5. **Strengthen joint acceptance criteria.** Require explicit checks of teacher residence (+0.298 log gap per employed resident), teacher crossing (0.084), net commuting (+0.075) and both commuting directions, with sample/geography limitations recorded. Evaluate these alongside earnings, parental-income and own-AFQT location gradients, poverty, staffing, teacher selection, score levels and growth. Retain own-AFQT mobility, the gender wage gap, MA premium and non-BA schooling checks. Fix thresholds before new results; a lower aggregate score cannot offset a severe failure on the designated criteria. Report target status, component discrepancies and added parameters so fitted moments are not presented as independent validation.
6. **Resolve numerics and identification before inference.** Estimate strongly sorted candidates at $N_z\ge9$ and re-solve at a finer grid, initially $N_z=13$, using a pre-specified fixed-parameter tolerance. Check equilibrium residuals, multistarts, Jacobians and profiles for weak parameters. After choosing a satisfactory specification, align samples/payroll definitions, recheck the first stage in equilibrium, and complete the full calibration bootstrap with Table 2 re-estimated and literature-input sensitivities. Parallel or potentially long computations go through SLURM, with refreshed ResearchDrive credentials, existing log directories and recorded jobs/configurations/output paths.

**Hold-out.** B1 stays sealed for evaluation of the structural candidate. Acceptance of this plan is not an instruction to open it; explicit instruction from the authors is still required. Previously used NLSY97 evidence is not a fresh hold-out, and overlapping ACS vintages are not automatically independent validation.

**Readiness.** Clear to proceed with design and implementation under this accepted plan. The next deliverable is the mechanism specification and pre-specified comparison, not another commuting audit or immediate adoption of S1·R·E. Exact parameterizations and numerical thresholds remain implementation work; their absence does not require repeating the general authorization. Joint empirical and numerical assessment informs any proposed change; under the 2026-10-18 instruction, new baseline adoption also requires an explicit decision by the authors.

### Recommended sequence (2026-10-15)

**Historical sequence, before the October 15 rounds.** Retained to explain the completed experiments; the accepted development plan above now sets priorities. Keep `runs/exact-polish-base/` as the reference and develop from C4′ (`runs/exp-c3/c4p/`). C4′ substantially improves teacher pay and selection, but still gives earnings 0.034 against 0.112, scores 0.082 against 0.289 SD, and growth 0.0127 against 0.0031 SD/grade. Further optimization of the already exact baseline is not the next priority. The milestone is household sorting that coexists with credible teacher allocation and small learning-rate gaps.

1. **Audit commuting and teacher supply before changing the block.** The current `teacher_supply_elasticity` in [spatial_moments.jl](spatial_moments.jl) computes $\varepsilon_{\rm ratio}=\partial\log(n_2/n_1)/\partial\log\kappa_2$, holding $\kappa_1$, teacher human-capital aggregates, population, taxes, school quality, position weights and the stationary distribution fixed. Here $n_w$ is teacher mass by workplace. Household occupation, residence and workplace choices adjust; under M3 education also adjusts. Thus $\varepsilon_{\rm ratio}=\varepsilon_{22}-\varepsilon_{12}$, where $\varepsilon_{w2}=\partial\log n_w/\partial\log\kappa_2$. The saved value near 31 is not the own-location elasticity $\varepsilon_{22}$.

   [Falch (2010)](https://www.journals.uchicago.edu/doi/abs/10.1086/649905) estimates supply to individual Norwegian schools at about 1.4; [Ransom–Sims (2010)](https://www.journals.uchicago.edu/doi/abs/10.1086/649904) infer supply to Missouri school districts from wage responses of quits, obtaining about 3.7. Before using either as a restriction, report the model's own-location, cross-location and ratio responses separately, distinguish fixed-education/residence responses from those allowing these choices to adjust, and report full-equilibrium responses separately. Align the pay change, geographic aggregation and adjustment horizon. The code comment interpreting the employer estimates as upper bounds also needs this justification.

   Audit both commuting directions and teacher-specific crossing shares alongside the all-worker share currently targeted. The [ACS flow report](../../../data/spatial/estimates/settings/commuting_all.md) uses POWPUMA classes: within-county city/suburb crossings can be invisible, so measured crossing shares are lower bounds. Reconcile public versus all K–12 teachers and sample ages across flow and staffing moments. If excessive responsiveness remains after this audit, test workplace attachment or heterogeneous commuting costs with independent identifying evidence. Keep the staffing closure ($\delta_\kappa$ ↔ FTE, salary as validation) as a sensitivity case; changing the closure does not repair the supply mechanism.

2. **Test heterogeneous housing access next.** The [housing report](../../../data/spatial/estimates/settings/housing_transport.md) gives suburban gross-rent gaps of 0.198 log points at the 10th percentile and 0.023 at the 90th. This motivates a test of limited inexpensive suburban housing through quantities, minimum bundles or availability, with endogenous rents. These spending distributions do not identify quality-adjusted prices; the mechanism remains a hypothesis. Failure of the uniform residence charge does not reject it.

   Discipline housing parameters with rental distributions and housing budget shares. Start with a bounded calculation holding school quality fixed and state which other aggregates remain fixed; ask whether empirically supported parameters produce meaningful income and ability sorting. If they do, proceed to full equilibrium and joint recalibration. Compare with the existing $\zeta$ benchmark, retaining its diagnostic status. If a sorting moment identifies a new parameter, label it targeted and assess the remaining sorting outcomes as validation. If housing access cannot deliver the required sorting, parental investment/shared family inputs remain a subsequent candidate, motivated by the sibling-correlation miss.

3. **Carry forward M3 and estimated wage compression.** Retain college/occupation choice, licensure and the residence/workplace split in the candidate, with $\gamma$ estimated rather than fixed at 1. M3 improves teacher schooling and pay and produces positive overall selection with negative selection within college graduates. The completed regular-Roy and contemporaneous peer-effect experiments do not justify another broad round of either: the former worsens dispersion and selection under C4′, while the latter adds little sorting and raises growth once sorting is imposed. Keep the market gender gap, MA premium and non-BA teacher schooling as unresolved checks.

4. **Pre-specify acceptance criteria.** Fix the candidate set, identifying moments, validation set and numerical checks before inspecting new results. Require joint improvement in earnings, parental-income and AFQT location gradients, staffing, and both score levels and growth while preserving teacher-selection gains. Retain poverty as a check with its provisional measurement caveat. Report component discrepancies alongside the aggregate score so that improvements in teacher pay cannot conceal failures elsewhere. Every new free parameter needs an explicit source of identification, and a moment promoted to a target must lose its validation label. Reserve genuinely unused evidence: the earlier NLSY97 holdout is spent, and overlapping ACS vintages provide stability checks rather than automatically independent validation.

5. **Complete calibration and inference after specification choice.** Align occupational and spatial sample definitions and build the like-for-like teacher-payroll comparator. Recheck first-stage moments inside the chosen equilibrium and revisit the occupational wage block where discrepancies persist. Run the extended specification's own grid, equilibrium-residual, multistart and identification checks; the baseline's numerical checks do not establish its accuracy. Then complete the full calibration bootstrap, re-estimating Table 2, and literature-input sensitivities. Use SLURM for parallel or potentially long workloads, refresh ResearchDrive credentials before submission, and record job IDs, commands, configurations and outputs.

**Immediate deliverable:** the commuting-elasticity audit, deciding whether teacher supply needs repair before the housing-access experiment. Adoption of a new baseline follows the joint validation assessment, not this documentation update.

**Status after the 2026-10-15 rounds** ([§4](#model-experiments-2026-10-15)):
1. *Supply: done.* S1 repairs teacher supply (full-equilibrium own-location elasticity 1.6). No fit reproduces the direction of non-teachers' commuting. Under S1, staffing needs a closure that pay does not provide.
2. *Housing access: done.* It fails its bounded gate. Persistence bounds shared family inputs from above (ρz 0.90 moves V6a by −0.004), so they are not the next candidate either.
3. *Carry forward M3 with γ < 1: kept.* γ ≈ 0.61 in every fit.
4. *Pre-specified criteria: done.* A1–A8, $S_{1015}$ and the sealed B1 are in place. B1 is still sealed.
5. *Inference after specification choice: not reached,* because no candidate was selected. For the best candidate, S1·R·E, the grid, identification and multistart checks were run:
   - The grid check fails at fixed ϑ but holds after a re-fit.
   - The condition number is 2,320, with ζ_BA weakly identified.
   - The multistart finds a unique solution.
   - The bootstrap and the in-equilibrium first-stage recheck remain open.

**Recommendations at round close (subsequently accepted and expanded above).**
- **A sorting mechanism graded by income, not education.** S1·R·E shows the sorting and staffing targets can be met together once staffing is held by something other than pay. But a BA-graded amenity overshoots earnings and scores, moves teachers' residences fivefold, and is weakly identified.
  - Proposition 4 implies that log utility with proportional location premia does not sort. A non-homothetic location demand is the structural candidate, for example income-elastic demand for housing quantity or for a suburban amenity.
  - Discipline it jointly by V1, V6a and V6z, with the teacher-residence moments as validation (+0.298 per employed resident; net commuting +0.075).
  - It must not raise the school-quality WTP income elasticity, already 1.14 against BFM's 0.38.
- **A teacher-demand side** to replace b_T. In S1·R·E, b_T ≈ −0.35 is worth about 30 log points of pay. District hiring rules, budgets or class-size floors would make the staffing closure testable against FTE and salary together.
- **Finer ability grids for sorted candidates.** Score any candidate with a large composition gap at Nz ≥ 9 (S1·R·E: 0.41 SD), and check it at a finer grid still.
- **B1.** Keep it for the structural mechanism unless the authors instruct otherwise. S1·R·E predicts +0.57.

### Additional model experiments (2026-10-07)

Historical task list; the sequence above now sets the order of remaining work.

1. **Regular Roy model.** Solve and calibrate the regular Roy model with $\gamma = 1$. *Done* ([§4](#model-experiments-2026-10-07)): exact fits of C0 and C4′, neither adopted.
2. **Local peer effects.** Add average ability in location $l$, $\bar a_l$, raised to a power $\psi$ as a multiplicative component of $Q_l$ in the human capital production function: for example, $h = \bar a_l^{\psi} z \epsilon \cdots$. The current specification sets $\psi = 0$. *Done* ([§4](#model-experiments-2026-10-07)): implemented as $\psi_a$ (`Params.ψa`; $\psi$ is the warm glow). It creates no sorting at the fitted λ, and once sorting is imposed SEDA growth bounds $\psi_a\lesssim0.06$.
3. **Teacher commuting.** Allow teachers to commute across locations so their residence can differ from their workplace. Build on the residence/workplace prototypes in §4; the reference baseline still requires teachers to live where they work.

### Next model experiments (2026-10-05)

Historical task list; the 2026-10-15 sequence above refines the commuting comparison and prioritizes housing access.

The 2026-10-03 list (income-driven demand, residence vs. workplace, joint education and occupation) is done: see §4, 2026-10-05. Household sorting by income and ability is now the binding problem. It replicates in NLSY97, and the ζ diagnostic shows that the extended teacher block can absorb a sorting force.

1. **A sorting mechanism.** It must deliver:
   - earnings ≈ 0.11, poverty ≈ −0.09 and city-share gradients of −0.2 to −0.3;
   - small quality and growth gaps;
   - neither a higher WTP income elasticity (already 3× BFM) nor a uniform price wedge above the measured ≈0.04 $\bar C$.

   Candidates:
   - Income-graded access with endogenous rents. Suburban rents exceed city rents by 0.20 log points at the 10th percentile but 0.02 at the 90th: the suburb lacks cheap rentals.
   - Peer composition in school quality or children's outcomes. This gives self-reinforcing sorting at a small $\Delta\log Q$; check it against SEDA growth. Tested in school quality on 2026-10-07 ([§4](#model-experiments-2026-10-07)): no self-reinforcing sorting at the fitted λ, and growth bounds the elasticity.
   - Parental investment and shared family inputs (sibling correlation 0.33 against 0.61).

   Compare each with the ζ benchmark row.
2. **Teacher supply elasticity.** The saved staffing-ratio diagnostic gives 31 at the fitted $\rho_w$, and ≈4 only with no crossing or 46% crossing. The original comparison to 1.4–3.7 treated this as an own-employer elasticity; audit the mapping before concluding that the commuting and supply evidence cannot be matched. The [2026-10-15 recommendation](#recommended-sequence-2026-10-15) makes workplace attachment conditional on that audit and retains the staffing closure as sensitivity rather than the default.
3. **Wages under M3.** Market gender gap 0.36 against 0.10; MA premium 0.07 against 0.16; non-BA teachers' schooling 0.37 against 0.52; BA teachers within BA −0.12 against −0.24.
4. **Level comparators.** Build a like-for-like teacher-payroll share (model ages and income definition) and check the tax levels against it.

**Evaluation.** Keep the protocol: pre-registration, fixed scored set, `score_candidates.py`, and sealed data opened only after selection. The pre-registered NLSY97 sealed moments are now used, and the other NLSY97 statistics were partly displayed. The next round needs a fresh holdout, for example district moments from another ACS vintage, or the teachers' wage–AFQT slope once computed.

### Outstanding work

- The full calibration bootstrap with Table 2 re-estimated, and literature transport uncertainty. The delta-method tool covers targets and externals at $k=1$.
- Exact-baseline sensitivity reruns where informative.

Configuration, first-stage estimation, target construction, moment implementation and the historical T7 vintage check are complete; their sources and results are linked above.

## Historical round summaries

These are the original October and November summaries. Candidate labels refer to
the decisions in each round. See [Section 4](#4-estimation-and-sensitivity) for
the full record, including the December housing experiments.

**2026-10-05 round:** a pre-registered comparison of the 10-03 mechanisms selects **C4′** (residence/workplace split + college choice + priced suburban access; [§4](#model-experiments-2026-10-05)). Its validation score is about a third of the baseline's, but the household-sorting misses remain, so the 09-29 fit stays the reference until a specification is adopted.

**2026-10-07 round:** two further mechanisms ([§4](#model-experiments-2026-10-07)), neither adopted. The regular Roy model ($\gamma=1$) fixes the baseline's teacher premia but removes teachers' selection within occupation and raises their wage dispersion to the market's; on C4′ it worsens the validation score. Local peer effects in school quality create no sorting. Once sorting is imposed, SEDA growth bounds their elasticity at $\psi_a\lesssim0.06$.

**2026-10-15 recommendations (historical, before the rounds):** use C4′ as the development candidate, beginning with an audit of commuting and teacher-supply estimands, then a bounded experiment with heterogeneous housing access. The September fit remains the reference. [Recommended sequence](#recommended-sequence-2026-10-15); the completed rounds and accepted follow-up are recorded separately.

**2026-10-15 rounds (done; [§4](#model-experiments-2026-10-15)).** The sequence above was carried out as a pre-registered round and an informed follow-up. Files: `runs/experiments-2026-10d/` and `-10e/` (untracked); code before the round is frozen in `runs/_code/pre-20261015/`. New mechanisms are switches, off by default. Scores are $S_{1015}$, which replaces the NLSY79 parental-income gradient with its ACS 2014–18 within-CZ counterpart, −0.187. C4′ scores 315.1.

- *Supply.* C4′'s teacher supply is hypersensitive: the small-district elasticity is ≈68, because σw ≈ 0.017. The repair S1 (ρw = 1 plus a utility commuting friction κc fitted to the crossing share) gives a full-equilibrium own-location elasticity of 1.6. Non-teachers' commuting direction stays reversed in every fit.
- *Staffing closures.* Under S1, a salary-matched δκ over-staffs the suburb (FTE +0.064). An FTE-matched δκ cuts suburban pay (−0.040) and removes the score gap. A non-pecuniary closure, R, matches salary and FTE together: teachers' value of a suburban job, $b_T$ (the existing `Params.BT`), fitted to FTE.
- *Sorting.* Four forces create almost no household sorting: θν, bounded housing access, persistence (ρz up to 0.90) and peer effects. School quality is worth only ≈0.002 utils to parents. A utility moving cost (U) flattens the own-AFQT mobility gradient. Only the BA-graded suburban amenity ζ_BA (E) reaches the parental-income gradient V6a.
- *Best candidate.* S1·R·E (S1 + R + E) scores 105 against C4′'s 315.
  - It matches V6a, V6z (−0.225 against −0.222), poverty (−1.1 SE), staffing, salary and supply, and passes A1–A4 and A6.
  - It fails A5's grid check: re-solved at Nz = 9 with the same parameters, the score gap moves 0.32 SE. Re-fitted at
    Nz = 9, its moments are unchanged. **C4′ therefore stays the development candidate.**
  - It is a reduced form. ζ_BA ≈ 1.39 utils is weakly identified, because V6a saturates. Earnings and scores overshoot (+5.3 and +3.4 SE). Teachers' residence and net-commuting gaps are 5 and 20 times the data.
- *Hold-out.* B1, the BA share by residence, stays sealed until the authors instruct otherwise (amendment 5). S1·R·E predicts +0.57.

**Experimental direction (2026-10-16; historical, subject to the 2026-10-19 adoption scope and 2026-10-18 baseline policy above):** the latest recommendations are provisionally accepted, conditional on preserving previous work, with an explicit preference for simplicity and skepticism about college choice and licensure as large departures from the earlier model. Begin with measurement comparisons and re-scoring, then isolate teacher-quality sorting and test minimal changes. Keep richer extensions as benchmarks and compare simpler alternatives; no extension is mandatory merely because it improved past fit. The [accepted preferences and next sequence](#accepted-preferences-and-next-sequence-2026-10-16) qualify the October 15 plan within this experimental scope. No baseline has been replaced and B1 remains sealed.

**2026-10-16 round (done; [§4](#round-2026-10-16-measurement-concepts-the-teacher-quality-route-and-a-simpler-comparison)).** The pre-registered selection, under the original targets, is **P·TB·Y·D0·ρ**. It is the first candidate of these rounds to meet every criterion (under the round's pre-registered A4 rule for fits without college and A5 rule for overidentified fits), and it becomes the development candidate in place of C4′. The September fit stays the reference.
- *What it is.* The core model with the S1 split, the income taste Y, the D0 staffing closure and the simple 2026-10-02 teacher block TB in place of college and licensure, with CFR read at ρ = 0.3.
- *Fit.* 12 free parameters; S_1015 114.6 against C4′'s 315.1 (18 parameters).
- *Checks passed.* The Nz = 13 grid, identification (condition number 22.4) and an 8-start multistart.
- *Block removal.* Replacing M3 with TB improves the score by 19.1 with 7 fewer parameters, 14.1 of it in the teacher-pay block that TB targets (5.0 without that block). Removing TB costs 404.5, all of it in the teacher-pay block.
- *Remaining misses.* V4 and V6z (z −5.3, +4.9), V1 (+3.2) and the gender gap (+5.7). Within race (concept R) the selection instead fits V4 and V6z but overshoots V1 (+8.8 SE) and V6a (−5.5 SE, by construction, since V6a is targeted at its O value). At a fixed workplace, teacher sorting by pay-relevant human capital is 3.4 times the PUMS.
- *Open.* The race concept and household structure are the authors' decisions; sample and payroll alignment, the in-equilibrium first stage and the full bootstrap remain before adoption.

**Fertility shock (2026-10-18; done; [§4](#fertility-shock-2026-10-18)).** A binary child shock was built as the switch `Params.pkid`: it is drawn with the location taste shock and multiplies the altruism term, and P(child) = 0.802, the NLSY79 completed-fertility rate. The September problem was then re-estimated.
- *Fit.* It fits exactly again (criterion 7.5e−17) and passes the grid, multistart and identification checks.
- *Effect.* The shock is nearly neutral. λ rises by 1/0.802 (0.125 → 0.155) to restore the all-household WTP target. Every other parameter moves by at most 1.1e−4, and every target and validation outcome by at most 3e−4.
- *Why.* The childless live almost exactly where parents do, because school quality is worth about 5e−4 utils against σν = 0.25.
- *Development candidate.* The same holds there (S_1015 114.7 against 114.6).
- *Baseline.* Unchanged; the model spec note is not edited.

**Ability-graded fertility shock (2026-10-18b; done; [§4](#ability-graded-fertility-shock-2026-10-18b)).** P(child) was made to depend on ability, to reflect children as a normal good. The switch is `Params.pkid_z`, the logit slope per ability SD, with the mean held at 0.802 and 1/0.802 children per parent. The September problem and the development candidate were then re-estimated at three slopes.
- *Evidence.* In the NLSY79 cross-section, P(ever a child) falls with latent AFQT: −2.4 pp per SD, a logit slope of −0.15. The fall comes from women; for men the slope is flat. Own earnings net of AFQT raise men's probability (+9.9 pp per log point) and lower women's (−7.7). The normal-good finding is a causal income effect, which the cross-section confounds with the price of time. Slopes run: −0.15 (the data), +0.15 (normal good) and +0.5 (a strong bound).
- *Baseline.* All three refits are exact. At ±0.15, λ moves by 1.7%, r_m by 1.2% and log κ̃ by 0.004; every other parameter moves by at most 7e−4. Every untargeted moment outside the first stage moves by at most 0.03 SE. The first-stage mother–child ρ moves −0.07 SE at ±0.15 and −0.74 SE at +0.5.
- *Development candidate.* Income sorting gives the richer suburb more (or fewer) children per adult, and low mobility accumulates that into population. ΔB absorbs it: ±0.004, and −0.014 at +0.5. S_1015 is 114.6–116.3, against 114.7.
- *Reading.* The gradient changes who the children are, not where adults live, so the calibration is unchanged at the supported slopes. The baseline and the spec note are unchanged.

**Factorial round (2026-10-19; done; [§4](#factorial-round-the-six-eligible-mechanisms-in-every-combination-2026-10-19)).** All 64 combinations of the six eligible mechanisms were refitted exactly at Nz = 9, with externally fixed magnitudes and every scored moment untargeted. The schedule needed a new switch for the model without college, `Params.schedT`.
- *Best fit.* Housing cost + salary schedule (HS): S13 364 against the baseline's 864. The schedule fixes teacher schooling and most of the pay gap, and the housing charge offsets the suburban over-staffing that follows. Licensure substitutes for the schedule (HL 398). Fertility and peers add nothing (≤ 3 points).
- *Sorting on income.* No combination reaches a third of the data's income-sorting gaps. Commuting gives the most (CHS: 32%), but mostly through school quality in over-staffed suburban schools (growth z +12 to +16). The composition part is at most 0.013 log points, and children's ability gap at most 0.009 SD.
- *The housing charge.* It is the only mechanism that sorts by composition, and the effect rises with the charge (Q-adjusted gap 0.025 at r_p = 0.035, 0.054 at 0.058). It sorts on income draws, not ability.
- *Baseline.* Unchanged; adoption remains the authors' decision.

**Peer-effect strength and specification (2026-10-25; done; [§4](#peer-effect-strength-and-specification-2026-10-25)).** The peer effect was made much stronger and given three alternative inputs: the total ability of a location's students, and the mean or total human capital of its adults. The switches are `Params.peer_input` and `Params.peer_total`, off by default. Every case was refitted exactly to the September targets.
- *Strength.* No multiple equilibria were found up to ψa = 64, and no stationary equilibrium at 128. At the baseline the peer effect amplifies a slight reverse ability sorting, so every sorting moment worsens (S13 864 → 1263 at ψa 64). Under HS the sign flips: HS + A at ψa 32 scores 335.6 against 364.1, through the sorting, score and staffing moments, with growth worse.
- *Total ability.* It adds ψa times the pupils' log gap to Δlog Q, a quality gap created by enrollment. Income sorting reaches SI 0.50 at ψa 1, partly by income composition (Q-adjusted wage gap 0.038), but the score, growth and FTE gaps are far off (S13 3949).
- *Adults' human capital.* The mean version carries quality across generations, with a multiplier 1/(1 − 0.5ψa); there is no convergent equilibrium beyond ψa ≈ 2. Otherwise it behaves like mean ability. The total version is the mean version plus total ability's scale term (SI 0.62 at ψa 1).
- *Reading.* No specification sorts households by ability (children's ability gap ≤ 0.008 SD). Income composition sorts only in the totals at ψa ≈ 1, with score and growth gaps far off, and SEDA growth bounds every specification. The baseline is unchanged.

**CCS with the six eligible mechanisms (2026-11-02; done; [§4](#ccs-with-the-six-eligible-mechanisms-2026-11-02)).** Constant class size was combined with the eligible mechanisms. The variants were the simple model, $K_d$ = 12 and θ (ρ 0.3), and every fit was refitted exactly: 161 refits, all 64 combinations under simple CCS and under $K_d$ = 12.
- *Compatibility.* Every mechanism is correctly supported under CCS, and all fits are exact. The only code change is inert diagnostic keys (the pad and the adults' own draw by residence).
- *$K_d$ = 12.* Nearly neutral and additive: CCS costs 18–34 S13 points, and the mechanisms' effects are the factorial's. Best HS/HSP 383 against 364.
- *$K_d$ = 1.* The first-stage miss (ρ_pc ≈ 0.30) costs 406–429 in every combination; no mechanism fixes it. S, L and C pass the registered "mitigates" rule only through z² convexity. θ adds nothing beyond relabelling.
- *Sorting.* CCS amplifies no mechanism's income sorting: the largest CCS × m effect on SI is 0.006. Draw luck sorts only through H, negligibly. The baseline is unchanged.

**Assortative assignment of teachers (2026-11-18; done; [§4](#assortative-assignment-of-teachers-within-a-location-2026-11-18)).** The simple CCS model was given a rank assignment of teachers to students within a location, with copula correlation ϱ (0 random, 1 PAM), and refitted; ϱ was then estimated on the mother–child correlation.
- *Refit.* Exact at every ϱ tried. ϱ = 0 reproduces the simple CCS fit; without the switch every result is unchanged bit for bit.
- *Estimate.* The corner ϱ = 1, by construction: the first stage sets ρz to the same correlation. At ρz = 0.65 and 0.75 the estimate is interior (0.79, 0.53). The targets identify a curve in (ρz, ϱ), not ϱ.
- *Fit.* At the first-stage $s_z$, PAM overshoots the wage slope (+21.5 SE) and worsens teacher pay. With $s_z$ and σ_ϵ re-estimated the cost disappears, but $s_z$ falls to its lower bound 0.05 at ϱ = 1.
- *Sorting.* None. The baseline is unchanged.
