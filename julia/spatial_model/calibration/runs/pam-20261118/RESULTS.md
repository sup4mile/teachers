# PAM round 2026-11-18/19: results

## Sources
- Design, code, moment audit, verification and jobs: LOG.md (§2 design, §3 audit, §5 verification, §8 launched runs,
  §8.2 Amendment 1, §8.5 status).
- Independent review of the calibration path: REVIEW1.md (findings F1–F7; scripts and outputs in review/).
- Tables: compare_table.md, from `python3 -B -I compare_table.py` (pure Python, reads the run directories below).
- Outputs: runs/exp-pam/{profile, estimate, fs, locus, estimate_nz9}/<case>. Code: runs/_code/pam-r1.

Conventions:
- z = (model − data)/se. S13 = Σz² over the 13 validation moments of score_1015.py (`SET_1015`), computed as in
  earlier rounds (it reproduces ccs1_psi0's 1472.8 and its blocks 393.0 / 15.8 / 619.5 / 444.6).
- `wage_slope` and `rho_pc` belong to S13's first-stage block and are targets in some rows. Rows are compared on
  **S10 = S13 excluding the first-stage block** (sorting + teacher allocation + teacher pay; never targeted). The
  first-stage block is reported moment by moment.
- "Exact" means criterion ≤ 1e-10 over the active targets.

## 1. Question and design

The round asks whether the assignment of teachers to students within a location can be estimated in the simple
constant-class-size model (one teacher per student for all K = 12 school years, K_d = 1; no peer effects, ψ = 0).
Assignment is a Gaussian copula between a student's rank in ability z and her teacher's rank in ln h_eff, with
correlation ϱ: ϱ = 0 is random assignment (the simple CCS model), ϱ = 1 positive assortative matching (PAM) up to the
ability grid. ϱ is the 29th entry of ϑ, bounded to [0, 1].

Pre-registered (LOG preamble, §6): ϱ is identified by the NLSY mother–child latent score correlation ρ_pc (0.5766, SE
0.0140). The primary estimate is est_exact: the eight baseline parameters plus ϱ on the eight targets plus ρ_pc
(9 on 9). If ρ_pc at ϱ = 1, after refitting the other eight, is below 0.5766, the estimate is the corner ϱ = 1. A
profile (A) at fixed ϱ ∈ {0, 0.25, 0.5, 0.75, 0.9, 1} and est_over (adds `wage_slope` as a tenth target) were also
registered.

Amendment 1 (LOG §8.2) was written on 2026-11-19, after the profile (A) was launched at 00:41 and before any of its
results were read; it was informed only by the unrefitted first look (LOG §5.4). It keeps (B) unchanged and adds:
- (C) first-stage-consistent refits: s_z and σ_ϵ freed with `wage_slope` and `pooled_p9010` as targets, at fixed
  ϱ ∈ {0, 0.5, 1} (10 on 10) and with ϱ free and ρ_pc a target (est_fs, 11 on 11);
- (D) the locus: est_exact at ρz = 0.65 and 0.75 (s_z held) instead of the first-stage 0.5766;
- (E) est_exact at Nz = 9.

(B)–(E) were launched at 01:22 (LOG §8.4). All PAM runs use pad 0.9 and `--polish --consistency`.

## 2. Verification

- Without `--external pam=1` the code is inert: four stored fits (simple CCS, K_d 12, split model, September baseline)
  re-evaluate to byte-identical moments.toml (LOG §5.1; REVIEW1 §5).
- At ϱ = 0 the PAM solver reproduces random assignment to solver tolerance: targets within 4.5e-6 relative, ρ_pc
  within 4.4e-6 (LOG §5.2). After refitting, prof_r000 equals ccs1_psi0 (§3.1 below).
- Quadrature agrees with Monte Carlo from primitives at ϱ = 0, 0.5 and 1 for ρ_pc, the wage slope, the score SD and
  corr(z, x), within about 1 MC SE (LOG §5.3). The review's own Monte Carlo builds the assignment from ranks without the
  cell rules and agrees within 2.4e-4 on ρ_pc (0.02 data SE) and 0.1–0.2% elsewhere (REVIEW1 §2).
- The review found no bug (REVIEW1 summary). Its findings bear on interpretation:
  - F1: ρ_pc cannot identify ϱ, because the first stage set ρz equal to the same data moment.
  - F2: the corner verdict depends on Nz.
  - F3: the score loading c is not the score's own standardisation.

## 3. Results

### 3.1 The ϱ = 0 identity

prof_r000 (PAM solver, pad 0.9, refitted from ccs1_psi0) and ccs1_psi0 (CCS solver, pad 0.6):

| comparison | largest gap |
|---|---|
| ϑ (8) | logκ̃ −1.0e-5 absolute; δκ −3.1e-5 relative |
| 8 targets | 3.0e-9 SE (both exact) |
| S13 moments | teacher_premium_f, −4.1e-4 SE (2.0e-5 absolute) |
| S13 / S10 | 1472.79 vs 1472.84 / 1028.22 vs 1028.25 |
| ρ_pc | 0.2975959 vs 0.2975919 |
| all 113 common scalar moments | 2.0e-5 absolute (teacher_premium_f); 9.7e-4 relative (poverty_gap, 0.0031) |

The consumption-floor counts at unchosen cells (`n_binding` 770 vs 870, `minC`) differ with the pad's grid. The mass
choosing those cells is ≈ 0 in both runs.

### 3.2 (A) Profile at fixed ϱ: the refit exists and moves the parameters smoothly

| ϱ | β | γ | logκ̃ | λ | ωf | criterion | LM its (min) | ρ_pc (z) | wage slope (z) |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 0.2108 | 0.5694 | −1.2553 | 0.1241 | 0.9812 | 7.6e-19 | 3 (7.9) | 0.2976 (−19.9) | 0.2581 (+5.9) |
| 0.25 | 0.2029 | 0.5461 | −1.2803 | 0.1210 | 0.9869 | 4.4e-18 | 4 (10.3) | 0.3693 (−14.8) | 0.2925 (+10.4) |
| 0.5 | 0.1966 | 0.5276 | −1.3043 | 0.1182 | 0.9906 | 3.7e-17 | 5 (12.7) | 0.4367 (−10.0) | 0.3235 (+14.4) |
| 0.75 | 0.1914 | 0.5127 | −1.3273 | 0.1155 | 0.9929 | **5.2e-9** | 24 (130.0) | 0.5016 (−5.3) | 0.3519 (+18.1) |
| 0.9 | 0.1889 | 0.5053 | −1.3406 | 0.1139 | 0.9937 | 3.3e-18 | 5 (10.5) | 0.5396 (−2.6) | 0.3680 (+20.2) |
| 1 | 0.1873 | 0.5008 | −1.3492 | 0.1129 | 0.9941 | 3.4e-18 | 5 (14.3) | 0.5647 (−0.85) | 0.3783 (+21.5) |

- Five of the six refits are exact.
- prof_r075 is not exact by the 1e-10 rule. It reached criterion 5.2e-9, with every target within 7e-5 SE, after
  24 LM iterations; trial points near it fail the GE iteration cap (LOG §8.5).
- β, γ, logκ̃, δκ and λ fall monotonically in ϱ. ωf and ΔB rise. r_m rises from 0.2059 to 0.2099 and is flat above
  ϱ = 0.75.
- β falls because PAM raises the teachers' SD of ln h_eff that CFR's experiment scales by (`cfr_sd_eff` 0.709 →
  0.798). SD(ln q | l) stays at the CFR-pinned 0.150.
- ρ_pc and the wage slope both rise almost linearly in ϱ.

### 3.3 (B) The pre-registered estimate is the corner ϱ = 1

| case | ϱ | β | γ | criterion | ρ_pc (z) | cfr_effect (z) | wage slope (z) | S13 | S10 |
|---|---|---|---|---|---|---|---|---|---|
| prof ϱ 1 (8 on 8) | 1 fixed | 0.1873 | 0.5008 | 3.4e-18 | 0.5647 (−0.85) | exact | 0.3783 (+21.5) | 1906.9 | 1434.0 |
| est_exact (9 on 9) | 1 at bound | 0.1775 | 0.5062 | 0.683 | 0.5654 (−0.80)† | 0.0125 (−0.20)† | 0.3679 (+20.2) | 1809.4 | 1392.3 |
| est_exact, Nz 9 (E) | 1 at bound | 0.1831 | 0.4972 | 0.163 | 0.5710 (−0.40)† | 0.0132 (−0.05)† | 0.3786 (+21.5) | 1926.4 | 1452.2 |
| est_over (9 on 10) | **0 at bound** | 0.0294 | 0.6193 | 8.841 | 0.5653 (−0.80)† | 0.0017 (−2.86)† | 0.2140 (+0.18)† | 868.5 | 852.1 |

† = target in that row.

- est_exact ends at the upper bound. The criterion of 0.683 is the ρ_pc residual (0.64) plus a small CFR residual.
  The other eight parameters trade a little CFR fit for ρ_pc: β 0.187 → 0.177, SD(ln q | l) 0.150 → 0.141.
- Refitting adds little to the unrefitted ρ_pc(1):
  - Nz 5: +0.0012 at fixed ϱ (0.5635 → 0.5647) and +0.0019 with ρ_pc in the criterion (0.5654);
  - Nz 9: +0.0007 with ρ_pc in the criterion (0.5703 → 0.5710).
- At Nz 9 the corner persists, 0.40 SE below the data. The review's unrefitted sequence is 0.5635, 0.5703, 0.5730 and
  0.5741 at Nz 5, 9, 15 and 21, and extrapolates to ≈ 0.5767 ≈ ρz (REVIEW1 F2).
  - Whether the continuum estimate is exactly 1 or just inside depends on that extrapolation and on a refit gain that
    shrinks with Nz. Neither was computed beyond Nz 9.
- The realised within-location corr(z, x) at the corner is 0.954 (Nz 5) and 0.978 (Nz 9). ϱ = 1 is "PAM across
  ability nodes".
- The corner's validation fit is grid-dependent: S10 is 1392.3 at Nz 5 and 1452.2 at Nz 9. Teacher pay accounts for
  +59 of the difference.
- **est_over is not an estimate of ϱ.**
  - It ends at the lower bound ϱ = 0 with β = 0.029. That shuts the teacher draw down: SD(ln q | l) 0.019, draw share
    of the adult score variance 0.033.
  - With the draw almost gone, ρ_pc ≈ ρz (0.565) and the wage slope ≈ its first-stage value (0.214) hold at ϱ = 0. The
    fit gives up the CFR effect instead: 0.0017 against 0.0133, −2.86 SE, 8.2 of the 8.84 criterion.
  - Its other parameters return close to the efficient September fit (γ 0.6193 vs 0.6194, ωf 0.9663 vs 0.9664). S13
    is 868.5 against 864.1.
  - How much ϱ matters at this β was not evaluated. With a draw share of 0.03 the effect must be small.
  - est_over started from prof_r050. No other start was tried.

### 3.4 (D) ρ_pc identifies a locus in (ρz, ϱ)

| ρz | ϱ̂ | criterion | corr(z, x) | β | wage slope (z) | 90/10 GE (z) | S10 |
|---|---|---|---|---|---|---|---|
| 0.5766 (first stage) | 1 (corner) | 0.683 | 0.954 | 0.1775 | 0.3679 (+20.2) | 4.349 (+3.3) | 1392.3 |
| 0.65 | 0.789 | 7.9e-17 | 0.753 | 0.1907 | 0.3562 (+18.6) | 4.288 (+2.9) | 1357.2 |
| 0.75 | 0.525 | 7.3e-17 | 0.501 | 0.1960 | 0.3265 (+14.8) | 4.134 (+2.1) | 1255.5 |

- Both raised-ρz cases are exact with an interior ϱ̂. ϱ̂ falls as ρz rises, roughly as the linear interpolation
  ρ_pc ≈ ρz [0.516 + 0.463 ϱ] read off the ρz = 0.5766 profile predicts (0.80 and 0.55).
- The same ρ_pc is matched by any point on this curve. The current targets do not separate ρz from ϱ.
- The locus points are not first-stage consistent either: s_z is held at 0.1956, and the wage slope stays 15–19 SE
  above the data.

### 3.5 What PAM costs at the first-stage s_z and σ_ϵ (profile)

| ϱ | wage slope z | 90/10 GE (z) | premium m / f | teachers' z vs market (SD) | sorting | allocation | pay | first stage | S13 | S10 |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 | +5.9 | 3.838 (+0.5) | −0.859 / −0.758 | −0.336 | 393.0 | 15.7 | 619.5 | 444.6 | 1472.8 | 1028.3 |
| 0.25 | +10.4 | 3.978 (+1.3) | −0.935 / −0.826 | −0.424 | 399.8 | 13.3 | 725.1 | 338.2 | 1476.3 | 1138.1 |
| 0.5 | +14.4 | 4.120 (+2.0) | −1.003 / −0.886 | −0.512 | 405.1 | 11.5 | 826.0 | 317.6 | 1560.3 | 1242.7 |
| 0.75 | +18.1 | 4.265 (+2.8) | −1.064 / −0.939 | −0.598 | 409.3 | 10.3 | 921.8 | 365.8 | 1707.1 | 1341.3 |
| 0.9 | +20.2 | 4.354 (+3.3) | −1.098 / −0.968 | −0.649 | 411.3 | 9.7 | 976.6 | 423.5 | 1821.1 | 1397.6 |
| 1 | +21.5 | 4.413 (+3.6) | −1.119 / −0.986 | −0.682 | 412.5 | 9.4 | 1012.1 | 472.9 | 1906.9 | 1434.0 |

Data: premia +0.056 / +0.086; teachers' z vs market +0.614; non-teacher 90/10 3.737 (first stage 3.737).

- PAM moves the wage slope, the non-teacher 90/10, both teacher premia and the teachers' ability gap monotonically
  away from the data:
  - PAM puts the better teachers' draws on the high-z students, so the draw covaries with ability. That raises the
    score–wage slope and the non-teachers' effective dispersion.
  - Teachers have lower z than market workers, so under PAM they also received lower draws as students. The
    widening of the teacher gaps is consistent with that; it was not decomposed.
- S10 rises by 406 from ϱ = 0 to ϱ = 1. Of that, teacher pay contributes +393 and sorting +19.5.
- The teacher-allocation block improves slightly (15.7 → 9.4: FTE, growth and payroll gaps all fall), and so does V11
  (+3.6 → +3.1 SE). So the cost is on almost every margin, not every one.
- The first-stage block is U-shaped: 444.6 → 317.6 at ϱ = 0.5 → 472.9 at ϱ = 1. Above ϱ ≈ 0.5 the wage slope's cost
  outgrows ρ_pc's gain, and S13 is lowest at ϱ = 0 (1472.8).

### 3.6 (C) First-stage-consistent refits

| case | ϱ | s_z | σ_ϵ | β | γ | criterion | ρ_pc (z) | c | earnings SD ability / draw | premium m | teachers' z vs market | S10 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| prof ϱ 0 (first stage) | 0 | 0.1956 | 0.7861 | 0.2108 | 0.5694 | 7.6e-19 | 0.2976 (−19.9) | 1.876 | 0.213 / 0.163 | −0.859 | −0.336 | 1028.3 |
| fs ϱ 0 | 0 | 0.1247 | 0.8116 | 0.2195 | 0.5971 | 5.1e-18 | 0.2976 (−19.9) | 1.196 | 0.136 / 0.163 | −0.772 | −0.191 | 913.9 |
| fs ϱ 0.5 | 0.5 | 0.0726 | 0.8112 | 0.2198 | 0.5979 | 6.0e-18 | 0.4367 (−10.0) | 0.696 | 0.079 / 0.163 | −0.770 | −0.220 | 914.9 |
| fs ϱ 1 | 1 | **0.0500 (bound)** | 0.8117 | 0.2147 | 0.5981 | 0.0062 | 0.5650 (−0.83) | 0.480 | 0.054 / 0.159 | −0.769 | −0.288 | 916.8 |
| est_fs (11 on 11) | **1 (bound)** | **0.0500 (bound)** | 0.8117 | 0.2144 | 0.5982 | 0.696 | 0.5650 (−0.83)† | 0.480 | 0.054 / 0.158 | −0.769 | −0.287 | 916.3 |

Earnings SD: ability b s_z and own draw b √v̄, with b = 1/(1 − η).

- fs_r000 and fs_r050 are exact. Matching the wage slope and the pooled 90/10 needs s_z = 0.125 at ϱ = 0 and 0.073 at
  ϱ = 0.5, against 0.196 in the first stage. σ_ϵ rises to 0.81 (first stage 0.786) to restore the 90/10.
- **fs_r100 is not exact.**
  - s_z sits at its lower bound 0.05. The run ended at the 60-iteration limit (115 minutes) with criterion 0.0062,
    still falling by 1e-4 relative per iteration. It was run without `--active-set`, so the bounded s_z was clipped each
    step.
  - All residuals are ≤ 0.08 SE in absolute value: wage slope +0.01, cfr_effect −0.08. With s_z at the bound, the
    remaining wage-slope excess is absorbed by a slightly lower β (0.2147 vs 0.2195 at ϱ = 0).
  - Under PAM, the slope target would need s_z below 0.05.
- **ρ_pc is unchanged** (0.2976, 0.4367, 0.5650, as in the profile). The score's variance shares do not depend on s_z
  (c = b s_z/χ scales with it):
  - ϱ = 0: draw 0.672;
  - ϱ = 0.5: draw 0.464 + covariance 0.309;
  - ϱ = 1: draw 0.348 + covariance 0.474, so 0.18 is left to ability and Q̄ alone.
- **What changes is the wage side.**
  - CFR pins the draw's log-earnings SD at ≈ 0.16.
  - The wage-slope target cuts ability's own SD to 0.136 (ϱ = 0), 0.079 (ϱ = 0.5) and 0.054 (ϱ = 1, bound). Of the two
    variances the draw is 59%, 81% and 90%.
  - Ability z remains the variable that ranks students for assignment. Its own contribution to earnings dispersion
    becomes small.
- **With s_z and σ_ϵ refitted, PAM is nearly free on the other margins.**
  - The eight parameters are almost the same across ϱ (β 0.2195 / 0.2198 / 0.2147, γ 0.597 / 0.598 / 0.598).
  - S10 is 913.9 / 914.9 / 916.8 at ϱ = 0 / 0.5 / 1. The premia are −0.772 / −0.770 / −0.769.
  - The teachers' ability gap moves a little (−0.191 / −0.220 / −0.288 SD).
  - The costs in §3.5 come through the first-stage s_z, not through assignment as such.
- **est_fs ends at the double corner ϱ = 1, s_z = 0.05.**
  - Starting from fs_r100, it stopped after 2 LM iterations (11.3 minutes) at a relative change of 1e-7.
  - The criterion is 0.696. Of that, 0.69 is the ρ_pc residual (0.5650, −0.83 SE) and the rest is cfr_effect (−0.08).
    The wage slope and the 90/10 are matched.
  - Freeing s_z and σ_ϵ therefore leaves the pre-registered verdict unchanged: corner ϱ = 1, ρ_pc just below the data,
    for the reason in §4.
- In (C), ρ_pc is the only moment that distinguishes ϱ values, and it favours ϱ = 1, against a ρz that is still the
  first stage's.
  - S13 falls from 1326.6 (ϱ = 0) to 1030.3 (ϱ = 0.5) and 933.2 (ϱ = 1), with the first-stage block at 412.6 / 115.4 /
    16.4.
  - fs ϱ 1 and est_fs have the lowest S13 of any K_d = 1 fit in this round: 933.2 and 932.7, against 864.1 for the
    efficient September fit. Their S10 is 916.8 and 916.3 against September's 848.5; the gap is mostly teacher pay
    (506.0 vs 446.0).
  - This rests on the wage slope being a target in that row and on ρz = ρ_pc by construction. It is a statement about
    fit, not evidence for PAM.
- Freeing s_z and σ_ϵ improves S10 at ϱ = 0 by 114 (1028.3 → 913.9), mostly in teacher pay (619.5 → 509.1).

### 3.7 Sorting across locations

| case | children's Δ log z (SD) | adults' Δ log z (SD) | V1 earnings gap | V4 SEDA score gap | V6a city share by income | V6z by own AFQT | Δ log Q̄_T | sorting block |
|---|---|---|---|---|---|---|---|---|
| data | — | — | 0.1122 | 0.2887 | −0.187 | −0.222 | — | — |
| prof ϱ 0 | −0.0051 | −0.0089 | −0.0123 | 0.0416 | 0.0123 | 0.0028 | 0.0125 | 393.0 |
| prof ϱ 0.5 | −0.0068 | −0.0118 | −0.0145 | 0.0275 | 0.0136 | 0.0037 | 0.0105 | 405.1 |
| prof ϱ 1 | −0.0085 | −0.0148 | −0.0162 | 0.0199 | 0.0144 | 0.0046 | 0.0094 | 412.5 |
| est_exact | −0.0083 | −0.0145 | −0.0159 | 0.0210 | 0.0143 | 0.0045 | 0.0096 | 411.4 |
| fs ϱ 0 | −0.0032 | −0.0056 | −0.0111 | 0.0461 | 0.0115 | 0.0017 | 0.0133 | 387.1 |
| fs ϱ 0.5 | −0.0035 | −0.0061 | −0.0111 | 0.0376 | 0.0115 | 0.0019 | 0.0131 | 391.0 |
| fs ϱ 1 | −0.0044 | −0.0077 | −0.0111 | 0.0326 | 0.0115 | 0.0024 | 0.0130 | 393.7 |

- PAM creates no ability or income sorting across locations. Every sorting moment moves slightly away from the data
  as ϱ rises:
  - children's ability gap −0.005 → −0.009 SD;
  - earnings gap −0.012 → −0.016;
  - SEDA score gap 0.042 → 0.020, as the suburb's teacher-quality lead Δ log Q̄_T shrinks with β.
- The sorting block rises 393.0 → 412.5. The ρz = 0.65 / 0.75 locus points are the same (410.6, 407.3).
- In (C), the sorting block moves only from 387.1 to 393.7 across ϱ, and the income gap does not move at all
  (−0.0111). The SEDA score gap still falls with ϱ (0.046 → 0.033).

## 4. What can and cannot be concluded about ϱ

- A PAM refit of the simple CCS model exists for every ϱ ∈ [0, 1], moves the parameters smoothly, and reproduces
  random assignment at ϱ = 0. It is exact at five of the six profile points. prof_r075 matches its targets to 7e-5 SE.
- The pre-registered estimate is the corner ϱ = 1 at Nz 5 and Nz 9. ρ_pc there is 0.80 and 0.40 SE below the data.
  The first-stage-consistent estimate est_fs is the same corner (ρ_pc −0.83 SE, s_z at its bound 0.05). On
  a finer grid the unrefitted ρ_pc(1) approaches ρz (REVIEW1 F2), so the continuum estimate is 1 or within about 0.01 of
  it. That rests on an extrapolation and was not computed.
- **The estimate carries no information about assignment.**
  - The first stage sets ρz equal to the NLSY ρ_pc (0.5766), and in the model ρ_pc ≤ ≈ ρz for every ϱ. With ρz held
    there, ϱ̂ ≈ 1 whatever the data value is (REVIEW1 F1; LOG §8.2).
  - The locus (D) shows the same thing empirically: ρz = 0.65 and 0.75 give exact interior fits at ϱ̂ = 0.79 and 0.53.
  - ρz and ρ_pc's sampling errors are the same error, so no standard error for ϱ is meaningful. spatial_uncertainty.jl
    does not support PAM in any case.
- est_over does not estimate ϱ. It matches both first-stage moments by turning the teacher draw off (β 0.029) at the
  cost of the CFR effect (−2.86 SE).
- At the first-stage s_z, PAM worsens the validation fit: S10 rises by 406 at ϱ = 1, almost all of it in teacher pay.
  Once s_z and σ_ϵ are refitted (C), that cost almost disappears: S10 is 913.9, 914.9 and 916.8 at ϱ = 0, 0.5 and 1.
  So the validation set does not reject PAM either, provided ability's own dispersion is allowed to shrink. At ϱ = 1
  that takes s_z to its lower bound of 0.05, a quarter of the first-stage value.
- PAM does not generate cross-location sorting at any ϱ.
- Bottom line: ϱ is not identified by the current targets separately from ρz. An estimate needs ρz, s_z and ϱ
  estimated jointly, with a moment that separates persistent ability from the inherited draw. Candidates:
  - the within-district correlation of teacher value added with students' prior achievement;
  - the latent sibling correlation (`rho_sib`, NLSY 0.606, SE 0.017). The first stage reports it as a check (model
    ρz²), but the GE moment code does not compute it. If ρz were set from it alone (ρz = 0.78), the locus would put ϱ
    below 0.53. But the GE sibling score correlation is itself affected by the draws and the shared location, so this
    is only indicative.
- K_d > 1 is probably needed as well. With one teacher for twelve years the draw carries 67% of the adult score
  variance at ϱ = 0, against 15% at K_d = 12, so assignment is not a perturbation. PAM with K_d > 1 is refused by the
  current code and was not run.

## 5. Limits and open points

- **fs_r100** (job 7982555) is not exact. It stopped at the 60-iteration limit with s_z at its lower bound and
  criterion 0.0062 (max |z| 0.08). Its numbers are a near-fit at a bound, not a solution of the 10 equations.
- **est_fs** (job 7984665, PANEL_MAX_ITER = 20, from fs_r100, `--active-set`) converged in 2 iterations at both upper
  and lower bounds (ϱ = 1, s_z = 0.05).
  - Its criterion is the ρ_pc residual. The fit cannot say whether ϱ = 1 would survive s_z < 0.05.
  - The s_z lower bound (0.05, EXTENSION_BOUNDS) binds in fs_r100 and est_fs, so their s_z is a bound, not an estimate.
- **Grid.** The Nz 5 profile is not grid-converged in ϱ's direction:
  - teacher_p9010 and cfr_effect move with Nz at ϱ = 1 (REVIEW1 F2);
  - S10 at the corner moves by 60 between Nz 5 and 9.
  - Pad 0.9 covers the cell rules only up to about Nz 15 at ϱ = 1.
- **The score loading c** assumes a score SD of s_z. The model's own score SD sd_S is 0.342 at ϱ = 0 and 0.471 at
  ϱ = 1 after refitting (REVIEW1 F3). ρ_pc and the wage slope depend on c through the draw's weight in the score.
- **Local search only.** Every fit is an LM polish from a single start. TikTak, spatial_screen.jl and
  spatial_uncertainty.jl refuse PAM.
- **est_over's lower-bound solution** was reached from prof_r050 only. Whether a second local minimum exists near
  ϱ = 1 with a large draw was not checked.
- **Untested under PAM:** the split model, fertility, peers, the elasticity keys, and `pooled_p9010` against an
  independent computation (LOG §7; REVIEW1 §7). `pooled_p9010` is a target in (C).
