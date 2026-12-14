# Housing calibration round (Eckert–Kleineberg sector), 2026-12-10/11: results

Exact 8-on-8 refits of ϑ = (log κ̃, δκ, ΔB, β, λ, r_m, ωf, γ) on the eight targets with the housing sector (§7b of
`spatial_continuous.jl`) switched on, at N_z = 9. They are compared with the baseline refit `runs/exp-factorial/none`
(S13 864.13) and HS (`runs/exp-factorial/HS`, S13 364.11) on the 13 untargeted moments of the factorial round. Scoring
uses `evaluate` of `factorial-20261019/factorial_score.py`, unchanged, through `score_housing.py`.

- Benchmark rents are data and the stocks are residuals (`hsupply = :rents`).
- Fits are in `runs/exp-housing-ek/<case>/`, the first passes of two-pass cases in `runs/exp-housing-ek/pass1/`, and N_z = 13
  re-solves in `<case>_nz13/`.
- Code: the frozen tree `runs/_code/housing-r1`.
- The full tables are `scores.md` and `scores.csv`. Scale diagnostics are in `eta_check/<case>.toml` (`eta_check.jl`).
  The run record is `LOG.md` ("Calibration"). This file is assembled by `make_results.py` from `results_template.md` and
  `scores.md`.

## Specifications

The cases share the baseline's external block and frozen reference (C̄, h̄) unless noted.

**Preferences.** The housing share is `aH`. EK cases use Cobb–Douglas preferences, the paper's form: aH = 0.258, the CE
2018 shelter-plus-utilities share. SG cases add a Stone–Geary floor `hmin`, in units of C̄ at R = 1: aH = 0.178, with
hmin set so that floor spending is 0.0971 of the mean outlay at the fit, the subsistence ratio of `housing_transport.md`.

**Rents.** The rent gap g = log(R_suburb/R_city) is 0.037444 in the central cases, the quality-adjusted renters' gap. The
alternatives are g = 0.005668 (`_g006`, its lower end) and g = 0.11374 (`_g114`, the median housing-cost gap read as a
price gap).

**Who receives the rents.**
- `_abs`: absentee owners.
- Otherwise the fund (`rentfund`): a dividend D per unit of the local tax base, solved in equilibrium (EK App. A.6).

**Variants.**
- `S` suffix: the teacher salary schedule (schedT = 1.74). The residence charge r_p is fixed at 0, so the comparison is
  with the factorial's S (S13 442.45); HS adds r_p = 0.020.
- `_eta`: η re-derived for the fund. `ek_etaX` also re-derives s_z and σ.
- `eta_only`: ek_eta's η and φ without the housing sector.
- `sg_phi`: φ restored to hold s_O, with absentee owners.
- `ek_a35`: aH = 0.35, EK's own level.

Every case is an exact fit (criterion ≤ 1e−14) unless the text says otherwise.

| Outcome | Data | Baseline (none) | HS | ek | ek_eta | sg | sg_g114 | ekS | sgS | sgS_g114 |
|---|---|---|---|---|---|---|---|---|---|---|
| Median full-time year-round earnings gap | +0.1122 | −0.0102 | +0.0122 | −0.0102 | −0.0095 | −0.0051 | −0.0028 | −0.0050 | −0.0008 | +0.0054 |
| Child-poverty gap (pp; provisional model poverty line) | −8.88 | +0.24 | −1.18 | +0.24 | +0.22 | −0.11 | −0.20 | −0.05 | −0.39 | −0.78 |
| SEDA score-level gap (SD) | +0.2887 | +0.0605 | +0.0685 | +0.0605 | +0.0634 | +0.0567 | +0.0164 | +0.0896 | +0.0831 | +0.0706 |
| City-share gradient by parental income (ACS within-CZ) | −0.1870 | +0.0108 | −0.0123 | +0.0108 | +0.0103 | +0.0059 | +0.0031 | +0.0064 | +0.0019 | −0.0052 |
| City-share gradient by own AFQT (NLSY79) | −0.2220 | +0.0026 | −0.0024 | +0.0026 | +0.0026 | +0.0015 | +0.0001 | +0.0025 | +0.0013 | −0.0006 |
| K–12 teacher FTE per pupil gap | −0.0177 | +0.0234 | +0.0226 | +0.0234 | +0.0253 | +0.0209 | +0.0017 | +0.0358 | +0.0316 | +0.0246 |
| SEDA learning-rate gap (SD/grade) | +0.0031 | +0.0119 | +0.0117 | +0.0119 | +0.0124 | +0.0109 | +0.0030 | +0.0172 | +0.0156 | +0.0127 |
| Teacher payroll per pupil gap | −0.0091 | +0.0320 | +0.0312 | +0.0320 | +0.0339 | +0.0295 | +0.0103 | +0.0444 | +0.0402 | +0.0332 |
| Male teacher log-wage premium over market mean | +0.0557 | −0.7195 | −0.1490 | −0.7195 | −0.6674 | −0.4299 | −0.4301 | −0.1514 | −0.1304 | −0.1303 |
| Female teacher log-wage premium over market mean | +0.0860 | −0.6311 | −0.0497 | −0.6311 | −0.5816 | −0.3317 | −0.3320 | −0.0494 | −0.0492 | −0.0491 |
| Market gender log-wage gap | +0.1046 | +0.3024 | +0.3281 | +0.3024 | +0.3049 | +0.3467 | +0.3466 | +0.3296 | +0.3181 | +0.3181 |
| Log-wage slope per latent score SD | +0.2127 | +0.2138 | +0.2058 | +0.2138 | +0.2092 | +0.1976 | +0.1979 | +0.2068 | +0.1944 | +0.1946 |
| Mother–child latent score correlation | +0.5766 | +0.5760 | +0.5761 | +0.5760 | +0.5759 | +0.5761 | +0.5766 | +0.5754 | +0.5756 | +0.5760 |
| **S13: sum of squared standardized errors, above 13 rows** | — | **864.13** | **364.11** | **864.18** | **805.43** | **572.56** | **567.36** | **442.56** | **419.32** | **388.73** |
| Teachers' latent ability relative to market workers (SD) | +0.614 | −0.287 | −0.225 | −0.287 | −0.267 | −0.148 | −0.148 | −0.228 | −0.205 | −0.205 |
| Teacher/non-teacher schooling ratio | 1.176 | 0.761 | 1.203 | 0.761 | 0.776 | 0.900 | 0.900 | 1.204 | 1.196 | 1.196 |
| Move rates by parental-income tercile (low, middle, high) | 0.221, 0.226, 0.207 | 0.205, 0.216, 0.226 | 0.206, 0.216, 0.225 | 0.205, 0.216, 0.226 | 0.205, 0.216, 0.226 | 0.205, 0.216, 0.226 | 0.205, 0.216, 0.226 | 0.205, 0.216, 0.226 | 0.205, 0.216, 0.226 | 0.205, 0.216, 0.225 |
| Income-sorting index SI | 1 | −0.06 | +0.10 | −0.06 | −0.05 | −0.02 | −0.01 | −0.02 | +0.01 | +0.05 |

## Reading

**EK housing leaves the fit unchanged.** With given rents and Cobb–Douglas preferences, the sector enters the location
choice only through −μ aH log R_l. That term is a location constant, and ΔB absorbs it one for one: ΔB is
0.0674/0.0756/0.0953 at g = 0.006/0.037/0.114, and every other parameter and moment is identical across g. The
housing share does not matter either (ek_a35: S13 864.20). With absentee owners the sector nests the baseline: ek_abs
gives S13 864.13, and its non-housing moments are within 6e−10 of the baseline's. The fund is a pure scale change. The
dividend D = 0.288 raises the net return to earnings from 0.984 to 1.272, the refit raises r_m in proportion to the
outlay, and S13 moves by +0.05.

**The fund and η.** At the baseline η, the dividend raises goods investment from 0.078 to 0.101 of labor earnings (data
0.0789). Re-deriving η = (S − t)/(1 − t + D) = 0.0620 restores 0.0787 (ek_eta) and lowers S13 to 805.4. The fall is
η's own: the same η and φ without the sector give 805.37 (eta_only). At a consistent η, the EK sector with the fund
adds +0.06 to S13.

**The Stone–Geary floor is what moves the fit: S13 864 → 573 (sg).** The gain comes from teacher pay, not sorting.

| case | sorting | allocation | pay | first stage |
|---|---|---|---|---|
| none | 379 | 23 | 446 | 16 |
| sg | 362 | 20 | 164 | 27 |

- Holding the targeted teacher share needs a higher teacher-pay level: log κ̃ goes from −1.204 to −1.116, and γ from
  0.619 to 0.750.
- Teachers invest more time: s_T goes from 0.419 to 0.524, so s_T/s_O goes from 0.761 to 0.900 (data 1.176).
- Teachers are less negatively selected: −0.287 → −0.148 SD (data +0.614).
- The teacher premia rise from −0.72/−0.63 to −0.43/−0.33 (data +0.06/+0.09).
- The reading: the floor is a larger share of a low earner's outlay, so it makes low pay costlier in utility.

The costs: the market gender gap widens (0.302 → 0.347; data 0.105), the wage slope falls (0.214 → 0.198) and the
first-stage block rises. The fund is neutral under the floor too (sg_abs 574.16, sg 572.56). The floor also raises the
non-teacher time share s_O, an inactive row (0.551 → 0.582 in sg_abs). Lowering φ to 0.936 restores it: in sg_phi
(absentee owners) s_O is 0.553, against 0.551 in the baseline, and S13 is 570.89. The gain therefore does not come
from the higher time share; s_T/s_O stays at 0.892. With η re-derived for the fund, sg_eta gives 548.86. Its η effect
(−23.7) is smaller than under EK (−58.8).

**Sorting barely moves.** SI is −0.02 to −0.01 in the Stone–Geary cases without the schedule (baseline −0.06, HS
+0.10, data 1). The city-share gradient by parental income is +0.006 in sg (data −0.187).

**The rent gap acts through the floor.** Under Stone–Geary, the floor's rent cost R_l hmin C̄ is a fixed charge that is
higher in the suburb. At g = 0.114 (sg_g114) the suburb's school advantage nearly vanishes:

| gap | sg | sg_g114 | data |
|---|---|---|---|
| FTE per pupil | 0.0209 | 0.0017 | −0.0177 |
| payroll per pupil | 0.0295 | 0.0103 | −0.0091 |
| learning rate | 0.0109 | 0.0030 | 0.0031 |
| score level | 0.0567 | 0.0164 | 0.289 |

The allocation block falls from 19.6 to 3.3. But the score-level gap moves away from the data, so the sorting block rises
from 361.6 to 372.7, and S13 falls by only 5.2 (567.36). Under EK the same rent gap is absorbed by ΔB.

**With the salary schedule.**
- ekS reproduces S: 442.56 against 442.45.
- The schedule already fixes teacher pay, so the floor gains less on top of it. sgS gives 419.32, which is −23.1
  against S, mostly in sorting and allocation.
- With the rent gap at 0.114, sgS_g114 reaches 388.73 and SI +0.055. This is the closest case to HS (364.11,
  SI +0.10). With a floor, a suburban rent premium works like HS's residence charge r_p.

| case | S13 | Δ vs none | sorting | alloc. | pay | first st. | SI | class | V1 earn. | V3 pov. | V4 score | V6a | V2 FTE | V9 m/f | V11 | teach. z | s_T/s_O | criterion | numerics | Nz13 max Δz |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| none | 864.13 | +0.00 | 379.1 | 23.3 | 446.1 | 15.7 | −0.059 | none | −0.0102 | +0.0024 | +0.0605 | +0.0108 | +0.0234 | −0.719/−0.631 | +0.302 | −0.287 | 0.761 | 4.5e-18 | ok | 0.001 |
| HS | 364.11 | -500.02 | 297.0 | 22.2 | 24.1 | 20.8 | +0.103 | weak | +0.0122 | −0.0118 | +0.0685 | −0.0123 | +0.0226 | −0.149/−0.050 | +0.328 | −0.225 | 1.203 | 5.6e-19 | ok | 0.001 |
| H | 876.16 | +12.03 | 434.9 | 32.8 | 391.6 | 16.8 | −0.031 | none | −0.0060 | +0.0009 | −0.0693 | +0.0053 | −0.0382 | −0.673/−0.583 | +0.309 | −0.264 | 0.783 | 1.5e-17 | ok | 0.001 |
| S | 442.45 | -421.68 | 350.4 | 46.7 | 24.5 | 20.8 | −0.024 | none | −0.0050 | −0.0005 | +0.0896 | +0.0064 | +0.0358 | −0.151/−0.049 | +0.330 | −0.228 | 1.204 | 2.0e-18 | ok | 0.001 |
| eta_only | 805.37 | -58.76 | 376.0 | 25.7 | 387.4 | 16.3 | −0.055 | none | −0.0095 | +0.0022 | +0.0634 | +0.0103 | +0.0253 | −0.667/−0.582 | +0.305 | −0.267 | 0.776 | 2.2e-15 | ok | — |
| ek_abs | 864.13 | -0.00 | 379.1 | 23.3 | 446.1 | 15.7 | −0.059 | none | −0.0102 | +0.0024 | +0.0605 | +0.0108 | +0.0234 | −0.719/−0.631 | +0.302 | −0.287 | 0.761 | 6.8e-19 | ok | — |
| ek | 864.18 | +0.05 | 379.2 | 23.3 | 446.1 | 15.7 | −0.059 | none | −0.0102 | +0.0024 | +0.0605 | +0.0108 | +0.0234 | −0.719/−0.631 | +0.302 | −0.287 | 0.761 | 4.0e-18 | ok | 0.001 |
| ek_g006 | 864.18 | +0.05 | 379.2 | 23.3 | 446.1 | 15.7 | −0.059 | none | −0.0102 | +0.0024 | +0.0605 | +0.0108 | +0.0234 | −0.719/−0.631 | +0.302 | −0.287 | 0.761 | 3.7e-19 | ok | — |
| ek_g114 | 864.18 | +0.05 | 379.2 | 23.3 | 446.1 | 15.7 | −0.059 | none | −0.0102 | +0.0024 | +0.0605 | +0.0108 | +0.0234 | −0.719/−0.631 | +0.302 | −0.287 | 0.761 | 5.3e-20 | ok | — |
| ek_a35 | 864.20 | +0.07 | 379.2 | 23.3 | 446.1 | 15.7 | −0.059 | none | −0.0102 | +0.0024 | +0.0605 | +0.0108 | +0.0234 | −0.719/−0.631 | +0.302 | −0.287 | 0.761 | 5.1e-20 | ok | — |
| ek_eta | 805.43 | -58.70 | 376.1 | 25.7 | 387.4 | 16.3 | −0.055 | none | −0.0095 | +0.0022 | +0.0634 | +0.0103 | +0.0253 | −0.667/−0.582 | +0.305 | −0.267 | 0.776 | 2.0e-19 | ok | 0.001 |
| ek_etaX | 815.75 | -48.38 | 376.5 | 25.1 | 398.4 | 15.8 | −0.055 | none | −0.0096 | +0.0022 | +0.0630 | +0.0104 | +0.0246 | −0.678/−0.591 | +0.303 | −0.276 | 0.773 | 7.3e-17 | ok | — |
| sg_abs | 574.16 | -289.97 | 361.8 | 19.5 | 165.7 | 27.1 | −0.022 | none | −0.0051 | −0.0011 | +0.0567 | +0.0060 | +0.0208 | −0.432/−0.334 | +0.346 | −0.149 | 0.899 | 9.6e-19 | ok | — |
| sg_phi | 570.89 | -293.24 | 361.6 | 18.4 | 164.0 | 26.9 | −0.020 | none | −0.0048 | −0.0012 | +0.0549 | +0.0057 | +0.0200 | −0.430/−0.332 | +0.346 | −0.151 | 0.892 | 2.0e-18 | ok | — |
| sg | 572.56 | -291.57 | 361.6 | 19.6 | 164.1 | 27.3 | −0.021 | none | −0.0051 | −0.0011 | +0.0567 | +0.0059 | +0.0209 | −0.430/−0.332 | +0.347 | −0.148 | 0.900 | 7.2e-18 | ok | 0.001 |
| sg_g114 | 567.36 | -296.77 | 372.7 | 3.3 | 164.3 | 27.1 | −0.006 | none | −0.0028 | −0.0020 | +0.0164 | +0.0031 | +0.0017 | −0.430/−0.332 | +0.347 | −0.148 | 0.900 | 2.9e-17 | ok | — |
| sg_eta | 548.86 | -315.27 | 358.6 | 21.9 | 138.8 | 29.6 | −0.018 | none | −0.0045 | −0.0014 | +0.0598 | +0.0054 | +0.0228 | −0.392/−0.297 | +0.348 | −0.134 | 0.909 | 6.4e-18 | ok | — |
| ekS | 442.56 | -421.57 | 350.5 | 46.7 | 24.5 | 20.8 | −0.024 | none | −0.0050 | −0.0005 | +0.0896 | +0.0064 | +0.0358 | −0.151/−0.049 | +0.330 | −0.228 | 1.204 | 1.5e-19 | ok | — |
| ekS_eta | 437.16 | -426.97 | 349.9 | 47.6 | 17.3 | 22.4 | −0.023 | none | −0.0048 | −0.0006 | +0.0896 | +0.0062 | +0.0368 | −0.122/−0.022 | +0.333 | −0.208 | 1.199 | 1.8e-18 | ok | — |
| sgS | 419.32 | -444.81 | 336.0 | 38.3 | 21.2 | 23.9 | +0.009 | none | −0.0008 | −0.0039 | +0.0831 | +0.0019 | +0.0316 | −0.130/−0.049 | +0.318 | −0.205 | 1.196 | 6.1e-18 | ok | 0.001 |
| sgS_g114 | 388.73 | -475.40 | 318.2 | 25.6 | 21.1 | 23.8 | +0.055 | none | +0.0054 | −0.0078 | +0.0706 | −0.0052 | +0.0246 | −0.130/−0.049 | +0.318 | −0.205 | 1.196 | 2.2e-18 | ok | — |

**The schedule cases.** The block columns are sorting, allocation, pay and first stage.

| case | S13 | sorting | allocation | pay | first stage | SI |
|---|---|---|---|---|---|---|
| S (schedule alone) | 442.45 | 350.4 | 46.7 | 24.5 | 20.8 | −0.02 |
| HS (S plus r_p = 0.020) | 364.11 | 297.0 | 22.2 | 24.1 | 20.8 | +0.10 |
| ekS | 442.56 | 350.5 | 46.7 | 24.5 | 20.8 | −0.02 |
| ekS_eta | 437.16 | 349.9 | 47.6 | 17.3 | 22.4 | −0.02 |
| sgS | 419.32 | 336.0 | 38.3 | 21.2 | 23.9 | +0.01 |
| sgS_g114 | 388.73 | 318.2 | 25.6 | 21.1 | 23.8 | +0.05 |

- ekS reproduces the factorial's S.
- With the schedule fixing teacher pay, the floor has little left to do in the pay block (sgS 21.2 against S 24.5).
  Against S it gains −14.4 in sorting and −8.4 in allocation.
- With g = 0.114, the floor's suburban rent cost acts like HS's residence charge. sgS_g114 closes about 60% of HS's
  gain over S in the sorting block (−32.2 against −53.4) and 86% in the allocation block (−21.1 against −24.5).
  The rent gap's own part (sgS → sgS_g114) is −30.6: −17.8 in sorting and −12.7 in allocation.
- sgS_g114 has the largest SI after HS: V1 +0.0054, V3 −0.78 pp and V6a −0.0052, against data
  +0.112, −8.88 pp and −0.187.

## Parameters

r_m and hmin are in units of the frozen C̄. Under the fund the mean outlay is about 1.1–1.5 C̄, against 0.91 C̄ in the
baseline, so r_m C̄ is reported as a share of the mean outlay. That share is 0.2256 in both ek and the baseline: the
refit scales r_m with the outlay. The WTP share is a ratio of outlays and stays at its target. "stocks per adult" are the
residual stocks H_r/(adults_r C̄) implied by the benchmark rents.

| case | logκ̃ | δκ | ΔB | β | λ | r_m | ωf | γ | r_p | r_m C̄/outlay | g | aH | hmin | fund | D | stocks per adult (C̄) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| none | −1.2035 | 0.0045 | 0.0662 | 0.2276 | 0.1244 | 0.2061 | 0.9664 | 0.6194 | 0.0000 | — | — | — | — | — | — | — |
| HS | −1.0045 | 0.0057 | 0.0905 | 0.2456 | 0.1071 | 0.2336 | 0.9439 | 0.6696 | 0.0200 | — | — | — | — | — | — | — |
| H | −1.1842 | −0.0030 | 0.0917 | 0.2354 | 0.1265 | 0.2020 | 0.9585 | 0.6375 | 0.0200 | — | — | — | — | — | — | — |
| S | −1.0024 | 0.0119 | 0.0669 | 0.2432 | 0.1061 | 0.2364 | 0.9449 | 0.6630 | 0.0000 | — | — | — | — | — | — | — |
| eta_only | −1.1552 | 0.0049 | 0.0661 | 0.2375 | 0.1146 | 0.2286 | 0.9595 | 0.6346 | 0.0000 | — | — | — | — | — | — | — |
| ek_abs | −1.2035 | 0.0045 | 0.0758 | 0.2276 | 0.1244 | 0.2061 | 0.9664 | 0.6194 | 0.0000 | 0.2256 | 0.0374 | 0.258 | 0.0000 | no | 0.0000 | 0.2352, 0.2273 |
| ek | −1.1922 | 0.0045 | 0.0756 | 0.2276 | 0.1208 | 0.2744 | 0.9664 | 0.6194 | 0.0000 | 0.2256 | 0.0374 | 0.258 | 0.0000 | yes | 0.2879 | 0.3132, 0.3027 |
| ek_g006 | −1.1922 | 0.0045 | 0.0674 | 0.2276 | 0.1208 | 0.2744 | 0.9664 | 0.6194 | 0.0000 | 0.2256 | 0.0057 | 0.258 | 0.0000 | yes | 0.2879 | 0.3132, 0.3125 |
| ek_g114 | −1.1922 | 0.0045 | 0.0953 | 0.2276 | 0.1208 | 0.2744 | 0.9664 | 0.6194 | 0.0000 | 0.2256 | 0.1137 | 0.258 | 0.0000 | yes | 0.2879 | 0.3132, 0.2805 |
| ek_a35 | −1.1874 | 0.0045 | 0.0790 | 0.2276 | 0.1193 | 0.3103 | 0.9664 | 0.6194 | 0.0000 | 0.2256 | 0.0374 | 0.350 | 0.0000 | yes | 0.4360 | 0.4805, 0.4644 |
| ek_eta | −1.1467 | 0.0049 | 0.0755 | 0.2375 | 0.1120 | 0.3042 | 0.9595 | 0.6346 | 0.0000 | 0.2274 | 0.0374 | 0.258 | 0.0000 | yes | 0.2947 | 0.3442, 0.3330 |
| ek_etaX | −1.1676 | 0.0048 | 0.0755 | 0.2360 | 0.1174 | 0.2898 | 0.9609 | 0.6303 | 0.0000 | 0.2272 | 0.0374 | 0.258 | 0.0000 | yes | 0.2948 | 0.3283, 0.3175 |
| sg_abs | −1.1245 | 0.0045 | 0.0786 | 0.2853 | 0.1429 | 0.1699 | 0.9117 | 0.7490 | 0.0000 | 0.1992 | 0.0374 | 0.178 | 0.0803 | no | 0.0000 | 0.2172, 0.2127 |
| sg_phi | −1.1157 | 0.0044 | 0.0788 | 0.2838 | 0.1380 | 0.1756 | 0.9127 | 0.7463 | 0.0000 | 0.1984 | 0.0374 | 0.178 | 0.0850 | no | 0.0000 | 0.2268, 0.2221 |
| sg | −1.1159 | 0.0045 | 0.0784 | 0.2858 | 0.1385 | 0.2268 | 0.9112 | 0.7501 | 0.0000 | 0.1989 | 0.0374 | 0.178 | 0.1084 | yes | 0.2881 | 0.2912, 0.2852 |
| sg_g114 | −1.1145 | 0.0023 | 0.1013 | 0.2858 | 0.1385 | 0.2271 | 0.9113 | 0.7500 | 0.0000 | 0.1992 | 0.1137 | 0.178 | 0.1035 | yes | 0.2881 | 0.2866, 0.2671 |
| sg_eta | −1.0883 | 0.0049 | 0.0783 | 0.2974 | 0.1281 | 0.2522 | 0.9047 | 0.7668 | 0.0000 | 0.2007 | 0.0374 | 0.178 | 0.1192 | yes | 0.2946 | 0.3206, 0.3141 |
| ekS | −0.9922 | 0.0119 | 0.0761 | 0.2432 | 0.1029 | 0.3150 | 0.9449 | 0.6630 | 0.0000 | 0.2271 | 0.0374 | 0.258 | 0.0000 | yes | 0.2842 | 0.3564, 0.3457 |
| ekS_eta | −0.9632 | 0.0121 | 0.0760 | 0.2540 | 0.0959 | 0.3470 | 0.9371 | 0.6813 | 0.0000 | 0.2288 | 0.0374 | 0.258 | 0.0000 | yes | 0.2908 | 0.3896, 0.3781 |
| sgS | −1.0423 | 0.0090 | 0.0787 | 0.2652 | 0.1125 | 0.2812 | 0.9354 | 0.7232 | 0.0000 | 0.2006 | 0.0374 | 0.178 | 0.1328 | yes | 0.2854 | 0.3571, 0.3504 |
| sgS_g114 | −1.0409 | 0.0065 | 0.1021 | 0.2653 | 0.1125 | 0.2812 | 0.9354 | 0.7232 | 0.0000 | 0.2006 | 0.1137 | 0.178 | 0.1267 | yes | 0.2854 | 0.3508, 0.3285 |

## Housing validation outputs (not targeted)

The data:
- Housing share 0.258 (0.004).
- Shares by pre-tax income tercile 0.316/0.272/0.233.
- Suburb − city log gap in median housing spending per adult 0.1137 (0.0169).

**Housing shares.**
- EK: the housing share equals aH by construction and is flat across income terciles.
- Stone–Geary: the shares by tercile are 0.337/0.274/0.226. They are regressive, as in the data, and slightly too
  steep at the bottom.
- The aggregate share is 0.257–0.259 in every Stone–Geary case, from aH = 0.178 plus a floor of about 0.097 of the
  outlay.

**The suburb–city gap in median housing spending per adult is too small everywhere.**

| case | gap | log rent gap |
|---|---|---|
| EK | 0.010 | 0.037 |
| sg | 0.020 | 0.037 |
| sg_g114 | 0.050 | 0.114 |
| data | 0.114 | — |

With given rents, a spending gap beyond the rent gap needs higher suburban incomes, and the model's income sorting
is weak (SI ≤ 0).

**Stocks.** The residual stocks per adult are 1.9–3.4% lower in the suburb at g = 0.037. They are higher in level under
the fund (the outlay is larger).

| output | data | eta_only | ek_abs | ek | ek_g006 | ek_g114 | ek_a35 | ek_eta | ek_etaX | sg_abs | sg_phi | sg | sg_g114 | sg_eta | ekS | ekS_eta | sgS | sgS_g114 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Housing share ΣRH/ΣY′ | 0.258 (0.004) | — | 0.2580 | 0.2580 | 0.2580 | 0.2580 | 0.3500 | 0.2580 | 0.2580 | 0.2572 | 0.2587 | 0.2580 | 0.2579 | 0.2577 | 0.2580 | 0.2580 | 0.2576 | 0.2576 |
| Share by pre-tax income tercile | 0.316, 0.272, 0.233 | — | 0.258, 0.258, 0.258 | 0.258, 0.258, 0.258 | 0.258, 0.258, 0.258 | 0.258, 0.258, 0.258 | 0.350, 0.350, 0.350 | 0.258, 0.258, 0.258 | 0.258, 0.258, 0.258 | 0.336, 0.274, 0.225 | 0.339, 0.276, 0.226 | 0.337, 0.274, 0.226 | 0.337, 0.274, 0.226 | 0.335, 0.274, 0.226 | 0.258, 0.258, 0.258 | 0.258, 0.258, 0.258 | 0.334, 0.274, 0.226 | 0.333, 0.274, 0.226 |
| Log gap, median housing spending per adult | 0.1137 (0.0169) | — | 0.0101 | 0.0103 | 0.0103 | 0.0103 | 0.0104 | 0.0085 | 0.0102 | 0.0204 | 0.0206 | 0.0204 | 0.0498 | 0.0216 | 0.0122 | 0.0120 | 0.0225 | 0.0542 |
| Log gap, mean housing spending per adult | — | — | 0.0032 | 0.0034 | 0.0034 | 0.0034 | 0.0035 | 0.0044 | 0.0043 | 0.0162 | 0.0164 | 0.0164 | 0.0433 | 0.0170 | 0.0069 | 0.0075 | 0.0187 | 0.0480 |
| Rents (city, suburb) | data: gap 0.037 (0.014) | — | 1.0000, 1.0382 | 1.0000, 1.0382 | 1.0000, 1.0057 | 1.0000, 1.1205 | 1.0000, 1.0382 | 1.0000, 1.0382 | 1.0000, 1.0382 | 1.0000, 1.0382 | 1.0000, 1.0382 | 1.0000, 1.0382 | 1.0000, 1.1205 | 1.0000, 1.0382 | 1.0000, 1.0382 | 1.0000, 1.0382 | 1.0000, 1.0382 | 1.0000, 1.1205 |
| Stock per adult (units of C̄ at R = 1) | — | — | 0.2352, 0.2273 | 0.3132, 0.3027 | 0.3132, 0.3125 | 0.3132, 0.2805 | 0.4805, 0.4644 | 0.3442, 0.3330 | 0.3283, 0.3175 | 0.2172, 0.2127 | 0.2268, 0.2221 | 0.2912, 0.2852 | 0.2866, 0.2671 | 0.3206, 0.3141 | 0.3564, 0.3457 | 0.3896, 0.3781 | 0.3571, 0.3504 | 0.3508, 0.3285 |
| Dividend D (per unit of taxable income) | — | — | 0.0000 | 0.2879 | 0.2879 | 0.2879 | 0.4360 | 0.2947 | 0.2948 | 0.0000 | 0.0000 | 0.2881 | 0.2881 | 0.2946 | 0.2842 | 0.2908 | 0.2854 | 0.2854 |
| Rents over the tax base | — | — | 0.2227 | 0.2879 | 0.2879 | 0.2879 | 0.4360 | 0.2947 | 0.2948 | 0.2219 | 0.2232 | 0.2881 | 0.2881 | 0.2946 | 0.2842 | 0.2908 | 0.2854 | 0.2854 |
| Mean outlay per adult (units of C̄) | — | — | 0.9134 | 1.2164 | 1.2164 | 1.2164 | 1.3757 | 1.3374 | 1.2755 | 0.8529 | 0.8851 | 1.1400 | 1.1402 | 1.2566 | 1.3871 | 1.5168 | 1.4015 | 1.4015 |
| Floor spending over outlay | 0.0971 (0.0066) | — | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0963 | 0.0982 | 0.0973 | 0.0973 | 0.0970 | 0.0000 | 0.0000 | 0.0969 | 0.0969 |
| Floor at R = 1 over mean outlay | — | — | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0942 | 0.0960 | 0.0951 | 0.0908 | 0.0949 | 0.0000 | 0.0000 | 0.0947 | 0.0904 |
| WTP share (a target) | 0.00595 | 0.00595 | 0.00595 | 0.00595 | 0.00595 | 0.00595 | 0.00595 | 0.00595 | 0.00595 | 0.00595 | 0.00595 | 0.00595 | 0.00595 | 0.00595 | 0.00595 | 0.00595 | 0.00595 | 0.00595 |
| Mean supernumerary consumption (model units) | — | 0.04434 | 0.04030 | 0.05366 | 0.05366 | 0.05366 | 0.06069 | 0.05900 | 0.05627 | 0.03400 | 0.03521 | 0.04540 | 0.04541 | 0.05006 | 0.06119 | 0.06691 | 0.05584 | 0.05584 |

## Scale: the dividend, goods investment and the outlay

**The dividend acts as a proportional earnings subsidy at the (s, e) margin.** D is paid in proportion to the tax base,
so the net return to every unit of earnings, and hence to time and goods invested in them, is 1 − t + D instead of 1 − t.

At the baseline η = 0.080, goods investment is 0.0782 of labor earnings in the baseline and 0.0778 in sg_abs. The data
value is S − t = 0.0789. Under the fund it is 0.1010 in ek, which is ×1.293, the ratio of net rates 1.2715/0.9837. It
is also 0.1007 in sg and 0.0994 in ekS.

The mean outlay is 1.22 C̄ in ek against 0.91 C̄ in the baseline. The refit holds r_m C̄/outlay at 0.2256, so the WTP
share and the other targets are unaffected.

**Re-deriving η.** The derivation of `eta_2018` (`spatial_calibrate.jl`) is S = η(1 − t) + t. Under the fund the net
rate is 1 − t + D, so η = (S − t)/(1 − t + D). At the fund's D this gives η = 0.0620–0.0622.
φ is scaled by (1 − η)/(1 − 0.080), which holds s_O (`phi_from_schooling`). This brings goods investment back to the
data:

| case | goods/earnings | s_O | S13 | S13 at the baseline η |
|---|---|---|---|---|
| ek_eta | 0.0787 | 0.5507 | 805.43 | 864.18 (ek) |
| sg_eta | 0.0785 | 0.5824 | 548.86 | 572.56 (sg) |
| ekS_eta | 0.0777 | 0.5506 | 437.16 | 442.56 (ekS) |

ek_etaX also scales s_z and σ by (1 − η)/(1 − 0.080), their (1 − η) mappings, and gives S13 815.75. Not re-derived:
- σϵ, the Roy first stage, which has no (1 − η) mapping;
- the frozen C̄ and h̄.

sgS and sgS_g114 keep the baseline η (goods/earnings 0.0996); no Stone–Geary schedule case with η re-derived was run.

sg_eta's η is set from a first-pass D of 0.29353, against a realized 0.29464; the implied η differs by 0.09%. The
second passes of ek_eta and ekS_eta moved D by less than 0.0002.

Earnings = the tax base (pre-tax labor earnings incl. home production; the dividend excluded). Goods = (1 + τe) e. Data: S − t = 0.0789 (`eta_2018`).

| case | η | φ | s_z | σ | D | t (city, suburb) | 1 − t + D | earnings/adult | e/earnings | goods/earnings | outlay/C̄ | r_m C̄/outlay | s_O | s_T |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| none | 0.08000 | 1.0584 | 0.1956 | 0.5600 | 0.0000 | 0.0163, 0.0171 | 0.9837, 0.9829 | 0.04669 | 0.07815 | 0.07815 | 0.9134 | 0.2256 | 0.55060 | 0.41875 |
| HS | 0.08000 | 1.0584 | 0.1956 | 0.5600 | 0.0000 | 0.0291, 0.0297 | 0.9709, 0.9703 | 0.05394 | 0.07689 | 0.07689 | 1.0306 | 0.2266 | 0.55413 | 0.66657 |
| eta_only | 0.06204 | 1.0791 | 0.1956 | 0.5600 | 0.0000 | 0.0173, 0.0181 | 0.9827, 0.9819 | 0.05047 | 0.06054 | 0.06054 | 1.0051 | 0.2274 | 0.55069 | 0.42737 |
| ek_abs | 0.08000 | 1.0584 | 0.1956 | 0.5600 | 0.0000 | 0.0163, 0.0171 | 0.9837, 0.9829 | 0.04669 | 0.07815 | 0.07815 | 0.9134 | 0.2256 | 0.55060 | 0.41875 |
| ek | 0.08000 | 1.0584 | 0.1956 | 0.5600 | 0.2879 | 0.0163, 0.0171 | 1.2715, 1.2708 | 0.04809 | 0.10104 | 0.10104 | 1.2164 | 0.2256 | 0.55060 | 0.41875 |
| ek_g006 | 0.08000 | 1.0584 | 0.1956 | 0.5600 | 0.2879 | 0.0163, 0.0171 | 1.2715, 1.2708 | 0.04809 | 0.10104 | 0.10104 | 1.2164 | 0.2256 | 0.55060 | 0.41875 |
| ek_g114 | 0.08000 | 1.0584 | 0.1956 | 0.5600 | 0.2879 | 0.0163, 0.0171 | 1.2715, 1.2708 | 0.04809 | 0.10104 | 0.10104 | 1.2164 | 0.2256 | 0.55060 | 0.41875 |
| ek_a35 | 0.08000 | 1.0584 | 0.1956 | 0.5600 | 0.4360 | 0.0163, 0.0171 | 1.4197, 1.4189 | 0.04871 | 0.11281 | 0.11281 | 1.3757 | 0.2256 | 0.55060 | 0.41875 |
| ek_eta | 0.06204 | 1.0791 | 0.1956 | 0.5600 | 0.2947 | 0.0173, 0.0181 | 1.2774, 1.2766 | 0.05165 | 0.07871 | 0.07871 | 1.3374 | 0.2274 | 0.55069 | 0.42737 |
| ek_etaX | 0.06204 | 1.0791 | 0.1994 | 0.5709 | 0.2948 | 0.0171, 0.0179 | 1.2777, 1.2768 | 0.04925 | 0.07872 | 0.07872 | 1.2755 | 0.2272 | 0.55068 | 0.42553 |
| sg_abs | 0.08000 | 1.0584 | 0.1956 | 0.5600 | 0.0000 | 0.0221, 0.0229 | 0.9779, 0.9771 | 0.04361 | 0.07775 | 0.07775 | 0.8529 | 0.1992 | 0.58240 | 0.52354 |
| sg_phi | 0.08000 | 0.9356 | 0.1956 | 0.5600 | 0.0000 | 0.0221, 0.0229 | 0.9779, 0.9771 | 0.04526 | 0.07774 | 0.07774 | 0.8851 | 0.1984 | 0.55289 | 0.49291 |
| sg | 0.08000 | 1.0584 | 0.1956 | 0.5600 | 0.2881 | 0.0221, 0.0230 | 1.2660, 1.2652 | 0.04503 | 0.10067 | 0.10067 | 1.1400 | 0.1989 | 0.58273 | 0.52443 |
| sg_g114 | 0.08000 | 1.0584 | 0.1956 | 0.5600 | 0.2881 | 0.0224, 0.0227 | 1.2657, 1.2654 | 0.04503 | 0.10067 | 0.10067 | 1.1402 | 0.1992 | 0.58272 | 0.52438 |
| sg_eta | 0.06209 | 1.0790 | 0.1956 | 0.5600 | 0.2946 | 0.0230, 0.0239 | 1.2716, 1.2707 | 0.04849 | 0.07849 | 0.07849 | 1.2566 | 0.2007 | 0.58240 | 0.52959 |
| ekS | 0.08000 | 1.0584 | 0.1956 | 0.5600 | 0.2842 | 0.0284, 0.0300 | 1.2558, 1.2542 | 0.05555 | 0.09940 | 0.09940 | 1.3871 | 0.2271 | 0.55052 | 0.66269 |
| ekS_eta | 0.06223 | 1.0788 | 0.1956 | 0.5600 | 0.2908 | 0.0293, 0.0310 | 1.2615, 1.2598 | 0.05936 | 0.07768 | 0.07768 | 1.5168 | 0.2288 | 0.55060 | 0.66024 |
| sgS | 0.08000 | 1.0584 | 0.1956 | 0.5600 | 0.2854 | 0.0294, 0.0307 | 1.2560, 1.2547 | 0.05581 | 0.09958 | 0.09958 | 1.4015 | 0.2006 | 0.58270 | 0.69664 |
| sgS_g114 | 0.08000 | 1.0584 | 0.1956 | 0.5600 | 0.2854 | 0.0296, 0.0305 | 1.2558, 1.2549 | 0.05581 | 0.09958 | 0.09958 | 1.4015 | 0.2006 | 0.58269 | 0.69664 |

## Consumption-floor audit

Every fit runs with `--floor-tol 1e-5`. That is the largest population share allowed at the consumption floor
(C ≤ 1e−6, where `smooth_log` is linearised), with or without a feasible location. The fits are far inside it:
- The mass at the floor is below 1e−35 in every case.
- The mass at nodes without a feasible location is exactly 0.

In the Stone–Geary cases, roughly 450 of the 1,728 teacher nodes (about 280 with the schedule) have no location where
the floor can be paid. These
nodes carry no mass, so the floor binds on no one in equilibrium. Non-teacher nodes are always feasible.

The count of (node, l′) pairs at the floor rises from about 1,000 under EK (870 with the schedule) to 1,260–1,570 under
Stone–Geary. These are
massless choice cells: the floor mass column is their total weight.

| case | hmin | floor spending/outlay | (node, l′) pairs at the floor | min C | floor mass | infeasible mass | nodes without a feasible location: teachers | non-teachers |
|---|---|---|---|---|---|---|---|---|---|
| none | 0.0000 | — | 1013 | −0.0085 | 2.1e-57 | 0.0e+00 | 0/1728 | 0/1728 |
| HS | 0.0000 | — | 885 | −0.0104 | 3.2e-36 | 0.0e+00 | 0/1728 | 0/1728 |
| eta_only | 0.0000 | — | 1003 | −0.0094 | 1.4e-35 | 0.0e+00 | 0/1728 | 0/1728 |
| ek_abs | 0.0000 | 0.0000 | 1013 | −0.0085 | 2.1e-57 | 0.0e+00 | 0/1728 | 0/1728 |
| ek | 0.0000 | 0.0000 | 1013 | −0.0113 | 2.7e-71 | 0.0e+00 | 0/1728 | 0/1728 |
| ek_g006 | 0.0000 | 0.0000 | 1013 | −0.0113 | 2.7e-71 | 0.0e+00 | 0/1728 | 0/1728 |
| ek_g114 | 0.0000 | 0.0000 | 1013 | −0.0113 | 2.7e-71 | 0.0e+00 | 0/1728 | 0/1728 |
| ek_a35 | 0.0000 | 0.0000 | 1013 | −0.0128 | 1.5e-78 | 0.0e+00 | 0/1728 | 0/1728 |
| ek_eta | 0.0000 | 0.0000 | 1003 | −0.0126 | 1.6e-41 | 0.0e+00 | 0/1728 | 0/1728 |
| ek_etaX | 0.0000 | 0.0000 | 1000 | −0.0119 | 4.1e-57 | 0.0e+00 | 0/1728 | 0/1728 |
| sg_abs | 0.0803 | 0.0963 | 1555 | −0.0106 | 1.2e-69 | 0.0e+00 | 446/1728 | 0/1728 |
| sg_phi | 0.0850 | 0.0982 | 1566 | −0.0111 | 2.4e-64 | 0.0e+00 | 456/1728 | 0/1728 |
| sg | 0.1084 | 0.0973 | 1561 | −0.0142 | 2.2e-119 | 0.0e+00 | 452/1728 | 0/1728 |
| sg_g114 | 0.1035 | 0.0973 | 1555 | −0.0144 | 4.9e-60 | 0.0e+00 | 450/1728 | 0/1728 |
| sg_eta | 0.1192 | 0.0970 | 1542 | −0.0158 | 7.5e-51 | 0.0e+00 | 444/1728 | 0/1728 |
| ekS | 0.0000 | 0.0000 | 871 | −0.0127 | 2.0e-105 | 0.0e+00 | 0/1728 | 0/1728 |
| ekS_eta | 0.0000 | 0.0000 | 872 | −0.0141 | 3.6e-84 | 0.0e+00 | 0/1728 | 0/1728 |
| sgS | 0.1328 | 0.0969 | 1270 | −0.0168 | 1.0e-72 | 0.0e+00 | 284/1728 | 0/1728 |
| sgS_g114 | 0.1267 | 0.0969 | 1260 | −0.0170 | 2.5e-39 | 0.0e+00 | 274/1728 | 0/1728 |

## N_z = 13 checks

ϑ is held at the N_z = 9 fit and the model is re-solved at N_z = 13 (`<case>_nz13/`, `PANEL_MAX_ITER=0`). The
table gives the criterion over the eight targets at the re-solve and the largest change of a scored moment, in
standardized units (column "Nz13 max Δz" above).

| case | criterion at N_z = 13 | max \|Δz\| | other |
|---|---|---|---|
| ek | 5.1e−7 | 0.0013 | — |
| ek_eta | 8.7e−7 | 0.0012 | — |
| sg | 1.2e−5 | 0.0010 | floor share 0.0973, D 0.2881 (unchanged to 4 digits) |
| sgS | 3.7e−6 | 0.0010 | floor share 0.0969 |
| none, HS (factorial) | — | 0.001 | — |

The finer grid moves no scored moment by more than 0.0013 SE. Run
times on 1 CPU were 5–10 min (ek, ek_eta, sg) and 54 min (sgS), using 1.6–1.7 GB.

## Failed, slow and re-run cases

Job IDs, case files and timings are in `LOG.md`.

**Memory (job 8785806, 5 CPUs × 1300M).** ek_a35 ran out of memory, sg_g114 died of a bus error at the cgroup limit,
and sg stalled. They were re-run at 4 CPUs × 1650M (3 workers; about 5.7–6.4 GB used).

**Slow Stone–Geary solves.** Every evaluation solves from the same cold start, so the time depends on the parameter
point. Typical costs:
- EK: 12–17 min per fit.
- Stone–Geary: 35–60 min per fit, and up to 30 min per LM iteration with the schedule.

sg from the baseline ϑ printed no start criterion in 26–28 min, twice (8785973_1 and a task of 8785806, both
cancelled). It was restarted from sg_g114's first-pass ϑ, with ΔB shifted by μ aH Δg. An intermediate restart (8786119)
was cancelled once sg_g114's floor share was known.

**Floor share.** The floor share is proportional to hmin at given ϑ but moves with the refit. Each Stone–Geary first
pass was therefore followed by a second pass with hmin rescaled to the target 0.0971. The first passes are kept in
`runs/exp-housing-ek/pass1/`:

| case | first-pass floor share | final |
|---|---|---|
| sg_abs | 0.1068 | 0.0963 |
| sg_g114 | 0.1018 | 0.0973 |
| sgS_g114 | 0.0948 | 0.0969 |
| sg_phi | 0.0918 | 0.0982 |

sg_phi's first pass also undershot s_O (0.545 against 0.551 in the baseline). sg_eta is a single pass at a predicted hmin: floor share 0.0970.

**η passes.** ek_eta, ek_etaX and ekS_eta were re-run with η set at their first-pass D.

**sgS.** The first pass (8785911_10) took 205 min: 4 LM iterations of 30–65 min each. It is exact (criterion 6.0e−17) at floor share 0.0948 (S13 419.80) and is kept in `pass1/sgS`.

The second pass (8786398, hmin 0.132765) converged in 3 iterations (142 min): criterion 6.1e−18, floor share 0.0969. It was started from the first pass's iteration-2 ϑ before the first pass ended, written to a staging root, and then moved to `runs/exp-housing-ek/sgS`.

No iteration cap was needed. Every case, the main sg and sgS included, is an exact fit: criterion ≤ 7.3e−17 for the
housing cases and 2.2e−15 for eta_only.

**eta_check.** Job 8785919 failed at start (a relative include path) and was re-run.
