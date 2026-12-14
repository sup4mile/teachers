# Saved calibration evidence

The [September 29 baseline report](exact-polish-base/report.txt) and
[fitted parameters](exact-polish-base/theta.toml) are the starting point for the
[spatial calibration](../README.md). Later rounds are experiments.
See [baseline policy](#baseline-policy-2026-10-18) and
[scope of extensions](#mechanism-adoption-scope-2026-10-19) for the authors' decisions.

## Results by question

| Question | Saved results | Run details |
| --- | --- | --- |
| Does the fit survive grid changes and different starting values? | [Finer ability grid](exact-grid-Nz_15/report.txt) · [Finer shock grids](exact-grid-neT_96_nXO_96/report.txt) · [15 starts](exact-ms/) | [Baseline and earlier fits](#evidence-inventory) |
| What happens when staffing is targeted? | [Earlier nine-target fit](polish-noincome/report.txt) · [Historical sensitivity panel](../../../../data/spatial/estimates/sensitivity_panel.md) | [Sensitivity and early experiments](#local-experiment-runs-not-tracked) |
| How do commuting and workplace choice affect teacher supply? | [Teacher-supply audit](exp-1015/audit/README.md) | [Supply and staffing](#supply-and-staffing) |
| Which mechanisms improve validation? | [64 combinations](factorial-20261019/scores.md) · [Peer effects](peer-20261025/refit_scores.md) | [Fertility](#fertility) · [Combined mechanisms and peers](#combined-mechanisms-and-peers) |
| How much does class size matter? | [Random assignment](ccs-20261026/refit_table.md) · [Teacher exposure](ccs-simple-20261101/compare_table.md) · [Combined mechanisms](ccs-mech-20261102/RESULTS.md) | [Constant class size](#constant-class-size) |
| What if students and teachers are matched by rank? | [Findings](pam-20261118/RESULTS.md) · [Refits](pam-20261118/compare_table.md) | [Assortative assignment](#assortative-assignment) |
| Do rents or housing supply change the results? | [Housing fits](housing-ek-20261210/RESULTS.md) · [Suburban pay raise](housing-ek-20261210/COUNTERFACTUAL.md) | [Housing markets](#housing-markets) |

## Reading the files

- `report.txt` gives the fit and diagnostics. `theta.toml` stores fitted parameters.
  Later runs also write `moments.toml` with the model outcomes and target settings.
- The [ignore rules](.gitignore) retain selected evidence. Dated directories often
  contain a summary table in Git while the underlying `exp-*/` fits, logs, code
  snapshots and optimizer journals stay on ResearchDrive. The saved files alone
  are insufficient to resume an optimization. Add explicit exceptions to the
  ignore rules when retaining new evidence.
- The September reports use the old path `julia/spatial_model/runs/`.
  Here that directory is `julia/spatial_model/calibration/runs/`.
  Use a [fresh output directory](../slurm/README.md) for each new experiment.

## Evidence inventory

- `screen-1-512/screen.jsonl` and `screen/screen.jsonl`: both Sobol screen batches.
  `screen/plots/` retains the figures and combined `screen_points.csv`.
- `exact-polish-base/`: current exactly identified baseline, including fitted
  parameters, moment diagnostics, Jacobian and first-stage consistency checks.
- `exact-grid-*/`: finer-grid checks at that baseline.
- `exact-ms/*/`: the 15 multistart fits used to check for other roots.
- `polish-noincome/` and `grid-*/`: the earlier overidentified baseline and its
  grid checks, retained as historical evidence.
- `panel/*/`: sensitivity reports and fitted parameters around that earlier
  baseline, including preliminary narrow-box cases. These are not sensitivity
  results for the current exactly identified baseline.
- `t7-2016-19/`: the historical alternative occupational-sample fit.
- `exp-c3/c4p/`: C4′, the development candidate until round 2026-10-16 (`report.txt`, `theta.toml`, `moments.toml`), and
  `exp-1015/reeval/c4p/`, its re-solve on the 2026-10-15 code.
- `exp-1015b/s1_r_e_fit/`: S1·R·E's exact fit, the diagnostic benchmark.
- `exp-1015/audit/README.md`: the teacher-supply audit table.

## Local experiment runs (not tracked)

The following paths describe the working directories behind the
[October experiments](../calibration_log.md#calibration-experiments-2026-10).
The inventory above lists the retained fits.

- `exp-final/*/`: the October 2026 calibration experiments, every case re-solved at its
  estimate on the final code (`../slurm/cases_final.tsv`; `moments.toml` holds every model
  moment and the case's targets). The prefix names the experiment: `p0_` baseline, `p1_`
  revenue, `p2_` target tradeoffs, `p3_` focused panel, `p4_` teacher pay, `p5_`/`pc_`/`pr3_`
  sorting and combined specifications (`pr3_teacher_sel` is the teacher block with ability
  selection), `p6_` hold-out half-A refits.
- `panel-exact/*/`: the focused sensitivity panel's Levenberg–Marquardt runs.
- `exp-counterfactual/*/`: validation outcomes with teacher composition held fixed
  (`spatial_counterfactual.jl`).
- `exp-roy/*/` and `exp-peer/*/`: the 2026-10-07 experiments, the regular Roy model (γ = 1) and
  local peer effects (ψ_a), as Levenberg–Marquardt refits (`report.txt`, `theta.toml`, `moments.toml`);
  case lists and the working log are in `experiments-2026-10c/` (untracked).
- The other experiment directories (`exp-teacher/`, `exp-round3/`, …) hold the original
  Levenberg–Marquardt runs; `exp-final/` reproduces their estimates.

### Supply and staffing

- `exp-1015/`: the pre-registered 2026-10-15 round (`report.txt`, `theta.toml`, `moments.toml` per case): the
  supply repair `s1` and its combinations with the utility moving cost (`_u`), the BA suburban amenity (`_e`) and
  the staffing closure (`_sc`); `u_c4p`, `e_c4p`, `u_e_c4p`, `theta_c4p` on C4′; the θν sensitivity `c4p_tnu*`.
  `reeval/` re-solves fits on the final code (with the own-ability mobility moments), `explore/` holds the
  persistence exploration (ρz raised at fixed ϑ), and `audit/` the teacher-supply audit
  (`spatial_supply_audit.jl`; table in `audit/README.md`). `exp-1015b/` is the follow-up round with the
  non-pecuniary staffing closure (b_T):
  - `s1_r` is S1·R.
  - `s1_r_e_fit` is S1·R·E's exact fit, with its Nz = 9 re-solve `_nz9` and identification Jacobian `_jac`;
    `s1_r_e_root` re-fits it from the same start.
  - The fit was found through the ζ_BA profile `s1_r_e_pz*` (diagnostics with ζ_BA fixed; `_nz9` at Nz = 9).
  - `s1_r_e_pzroot_ms*` is the multistart at the root.
  - `c4p_nz9` re-solves C4′ at Nz = 9.

  Pre-registrations, case lists, scores and working logs are in `experiments-2026-10d/` and
  `experiments-2026-10e/` (untracked); frozen code in `_code/` (untracked).
- `exp-1015c/`: round 2026-10-15c, income-graded sorting (Y, `ζ_y`) and teacher demand (D, `fte_rule`):
  - the GE fits at Nz = 9 (`s1_d0`, `s1_y`, `s1_y_d0`, `s1_y_r`, `s1_y_d00`) and their Nz = 13 re-solves
    (`*_nz13`);
  - `*_c2eval`: the r1015c1 fits of S1·D0 and S1·Y·D0 re-evaluated with r1015c2's closure update;
  - `bitwise_pre/`, `bitwise_dev/` and `tests/`, `tests_c2/`, `tests_c3/`: the switch-off checks and the closure tests
    for each code snapshot;
  - `bounded/`: the bounded test at S1·R's aggregates (`{y,z,yz}_root`).

  No candidate met every criterion, so the round retained C4′. S1·Y·D0 is the best without a severe failure.

  The round's files are in `experiments-2026-10f/` (untracked): the pre-registration, case lists, scripts
  (`spatial_bounded.jl`, `score_1015c.py`), scores (`scores_final.md`), working log and the race-composition
  diagnostic (`race_concept/`).

  Code:
  - The fits ran on `_code/r1015c1`.
  - S1·Y·D00's fit, the Nz = 13 re-solves and the `*_c2eval` re-evaluations ran on `r1015c2`, which changes only the
    closure update.
  - `tests_c3/`, the C4′ closure check and the smoke test ran on `r1015c3` (r1015c2 plus review fixes). The main
    tree matched `r1015c3` at the end of the round.
- `exp-1016/`: round 2026-10-16, which covers measurement concepts, the teacher-quality route and the simpler
  (no-college) comparison:
  - fits at Nz = 9:
    - `p_d0`, `p_y_d0`, `p_y_d0_rp04`, `p_tb_y_d0`, `m_y_d0_rp0`;
    - the CFR-ρ variants `m_y_d0_rho`, `m_y_r_rho` and `p_tb_y_d0_rho` (the selected development candidate);
    - their Nz = 13 re-solves (`*_nz13`);
  - `tx_m_y_d0`, `tx_p_tb_y_d0`: diagnostic refits with teachers exempt from the income taste (never selectable),
    with their Nz = 13 re-solves (`*_nz13`, run 2026-10-17);
  - `t/`: the fixed-ϑ route diagnostics (`*_Ta`, `*_Tb`);
  - `jac/`: the identification check of the selection and of its ρ = 1 version;
  - `ms/`: the 8-start multistart of the selection;
  - `reeval/`: the ten inventory fits and the five S fits re-evaluated on r1016a, which adds the teacher-sorting moments
    (the ρ and TX fits ran on r1016a directly). It also holds `s1`, the clean S1 fit of exp-1015 used for the S1
    removal row;
  - `reeval_pre/`, `reeval_pre_pair/`: the same on r1015c3, alone and in same-node pairs with r1016a (the bitwise check).

  The selection is P·TB·Y·D0·ρ, the first candidate to meet every criterion (under the round's pre-registered A4 and
  A5 rules for fits without college and for overidentified fits), and it replaced C4′ as the development candidate for that round. The September fit stays the reference.
  The new development candidate's files (`exp-1016/p_tb_y_d0_rho/report.txt`, `theta.toml`, `moments.toml`) are local
  and untracked; tracking them needs a `.gitignore` exception like C4′'s.

  The round's files are in `experiments-2026-10g/` (untracked):
  - the pre-registration and its amendments;
  - case lists and the working log;
  - measurement scripts and outputs (`measure/`);
  - the scorer (`score_1016.py`, `score_final.sh`) and the final scores (`scores_1016.md`, plus the
    partition-share sensitivity);
  - the route rule and multistart scripts.

  Code: the five S fits (`p_d0`, `p_y_d0`, `p_y_d0_rp04`, `p_tb_y_d0`, `m_y_d0_rp0`), their `*_nz13` re-solves,
  `reeval_pre/` and `reeval_pre_pair/` ran on `_code/r1015c3`. Everything else, including the selected `p_tb_y_d0_rho`
  and both `tx_*` refits, ran on `_code/r1016a`, which matched the main tree at the close of the round.

## Fertility

- `fertility-20261018/`: the fertility-shock experiment (2026-10-18, `--external pkid=0.802`;
  [log](../calibration_log.md#fertility-shock-2026-10-18)):
  - `fit/`: the September problem re-estimated with the shock; `fixed_theta/`: the September ϑ at pkid = 0.802;
  - `grid-Nz_9/`, `grid-Nz_15/`, `grid-neT_96_nXO_96/`: re-solves at the fit, as `exact-grid-*`;
  - `ms/`: LM from the 15 starts of `exact-ms/` (`ms/cases.tsv`);
  - `dev_fixed_theta/`, `dev_fit/`: the development candidate P·TB·Y·D0·ρ at pkid = 0.802, at its ϑ and refitted;
  - `postreview/`: both fits re-evaluated after the review's diagnostic fixes;
  - `tests/`: the code checks (toy economy; old against new code at pkid = 1);
  - `LOG.md`: specification, commands and job IDs.

  The code before the switch is frozen in `_code/pre-fertility-20261018/`. The main tree adds it, off by default
  (pkid = 1 reproduces the old code bit for bit). Everything here is untracked; tracking `fit/` would need a
  `.gitignore` exception.
- `fertgrad-20261018/`: the ability-graded fertility shock (2026-10-18b, `--external pkid=0.802 --external pkid_z=…`;
  [log](../calibration_log.md#ability-graded-fertility-shock-2026-10-18b)):
  - `fixed_{m015,p015,p050}/`, `fit_{…}/`: the September problem at the uniform-shock refit's ϑ and refitted, at
    pkid_z = −0.15 (the NLSY79 cross-section), +0.15 (a normal-good income effect) and +0.5 (a strong bound);
  - `grid_*`: Nz = 9 and 15 re-solves of the refits;
  - `dev_fixed_{…}/`, `dev_fit_{…}/`: the development candidate P·TB·Y·D0·ρ at the three slopes;
  - `tests/`: the code checks (toy economy; old against new code at pkid_z = 0); `compare.py`: the comparison
    tables; `submit.sh`: every submission; `LOG.md`: specification, review, commands and job IDs.

  The code before the switch is frozen in `_code/pre-fertgrad-20261018/`. The main tree adds it, off by default
  (pkid_z = 0 reproduces the 2026-10-18 shock bit for bit). Everything here is untracked.

## Combined mechanisms and peers

- `factorial-20261019/` and `exp-factorial/`: the 2⁶ factorial of the six eligible mechanisms (2026-10-19;
  [log](../calibration_log.md#factorial-round-the-six-eligible-mechanisms-in-every-combination-2026-10-19)):
  - `factorial-20261019/`: `PREREG.md`, `LOG.md` (jobs, commands), `lit_memo.md` (magnitudes), `design.json`,
    `gen_cases.py` (case lists and warm starts in `starts/`), `panel_snap.sh`, `factorial_score.py` →
    `scores.md`/`scores.csv`, `tests/sched_check.jl` (old against new code with `schedT` off);
  - `exp-factorial/<case>`: the 64 exact refits at Nz = 9, named by their mechanisms (C commuting, H housing,
    F fertility, S salary schedule, L licensure, P peers; `none` is C0 at Nz = 9), `<case>_nz13` their Nz = 13
    re-solves, `HSP__*`/`CHSP__*`/`*SLP__sched_low` the magnitude sensitivities, `HSP_ms1–4` and `HSP_jac` the
    multistart and identification checks.

  The code before `Params.schedT` is frozen in `_code/pre-factorial-20261019/`; the runs used `_code/factorial-r1/`.
  The main tree adds the switch, off by default (NaN reproduces the old code bit for bit). Tracked: `factorial-20261019/scores.md` and
  `exp-factorial/{none,HS,HSP}/moments.toml`, cited in the calibration note; everything else here is untracked.
- `peer-20261025/` and `exp-peer2/`: peer-effect strength and specification (2026-10-25;
  [log](../calibration_log.md#peer-effect-strength-and-specification-2026-10-25)):
  - `peer-20261025/`: `DESIGN.md` (specifications A–D, runs), `LOG.md` (jobs, commands, review), `gen_cases.py` and
    the case lists `cases_*.tsv`, `panel_snap.sh`, `peer_score.py` → `scan_scores.md`, `scan2_scores.md`,
    `refit_scores.md` (and `.csv`), `tests/` (the implementation tests, with the tested code in `tests/code-new/`),
    `trace/` (verbose GE iterations where the scan did not converge), `starts/` (multistart starts);
  - `exp-peer2/scan/<case>` and `exp-peer2/scan2/<case>`: fixed-ϑ evaluations at the Nz = 9 baseline and HS fits
    (`<SPEC>_psi<ψa>`, `_sp`/`_sm` sorted starts, `_sp4`/`_sm4` the ±0.4 starts of B/D);
  - `exp-peer2/<case>`: the exact refits (`<SPEC>_psi<ψa>` at the baseline, `HS_<SPEC>_psi<ψa>` with housing and the
    salary schedule), `<case>_nz13` their Nz = 13 re-solves, `HS_A_psi32_ms1–4` and `HS_A_psi32_jac` the checks.

  The code before the switches is frozen in `_code/pre-peer-20261025/`; the runs used `_code/peer-r1/`. The main tree
  adds `Params.peer_input`, `Params.peer_total` and `solve_ge`'s `la_start`, inert at their defaults (bit for bit
  whenever ψa = 0, and for the default specification at any ψa). Tracked: `peer-20261025/refit_scores.md`; everything else here is
  untracked.

## Constant class size

- `ccs-20261026/` and `exp-ccs/`: constant class size with random teacher assignment (2026-10-26;
  [log](../calibration_log.md#constant-class-size-and-random-teacher-assignment-2026-10-26), theory in
  `notes/spatial_teachers_model_ccs.md`):
  - `ccs-20261026/`: `LOG.md` (every job, command, configuration and result), `ge_checks.sh` (the solver checks
    `ccs_tests(quick = false)`), `jac.sh` (Jacobians at the refits), `ccs_table.py` → `base_table.md`,
    `dev_table.md`, `refit_table.md`, and `inert/pre`, `inert/post` (the bit-for-bit inertness check);
  - `exp-ccs/base/<case>`: fixed-ϑ evaluations at the September fit (`eff`/`ccs1`/`ccs12` × ψ 0, 1, 2; n_q 1 and 5;
    Nz 9), `exp-ccs/dev/<case>`: at the development candidate P·TB·Y·D0·ρ, `exp-ccs/refit/<case>`: the exact-ID
    refits, `exp-ccs/jac/<case>`: their Jacobians and consistency reports.

  The code before the switch is frozen in `_code/pre-ccs-20261026/`; the runs used `_code/ccs-r1/`
  (`_code/ccs-a1/`, `ccs-a2/` are the solver at the two GE-check rounds). The main tree adds `Params.ccs`,
  `ccs_nq`, `ccs_draws`, `ccs_rho` and `solve_ge`'s `ccs_pad`, bit-for-bit inert with `ccs` off. Case lists:
  `slurm/cases_ccs_base.tsv`, `cases_ccs_dev.tsv`, `cases_ccs_refit.tsv`; `slurm/reeval_code.sh` and
  `slurm/panel.sh`'s `CODE` run a frozen tree. Tracked: `ccs-20261026/refit_table.md`; everything else here is
  untracked.
- `ccs-simple-20261101/` and `exp-ccs-simple/`: the simple CCS model (one teacher for all of school, ρ = 1; its
  refit is `exp-ccs/refit/ccs1_psi0`) as the CCS baseline, against the θ/$K_d$ extension and the efficient model
  (2026-11-01; [log](../calibration_log.md#simple-constant-class-size-baseline-and-the-θk_d-comparison-2026-11-01)):
  - `ccs-simple-20261101/`: `LOG.md` (every job, command, configuration and result), `jac.sh` (Jacobians at the
    refits), `padcheck.jl`, `padcheck.sh` and `padcheck_cases.tsv` (the grid-pad check at a converged point),
    `compare_table.py` → `compare_table.md` (the six exact refits, targeted and untargeted) and `rhoz_table.md` (the
    ρz diagnostic);
  - `exp-ccs-simple/refit/<case>`: the exact-ID refits at ρ = 0.3 in the draw and the CFR concept (`ccs1_rho03`,
    `ccs12_rho03`, and `eff_rho03` with efficient class sizes), `exp-ccs-simple/jac/<case>`: their Jacobians and
    consistency reports, `exp-ccs-simple/rhoz/<case>`: fixed-ϑ evaluations at `exp-ccs/refit/ccs1_psi0` with ρz
    raised and $s_z$ held (`rhoz_05766` is the control), `exp-ccs-simple/padcheck/<case>.toml`: max |x| of the draw
    rule against the pad.

  No code changed; every job ran `_code/ccs-r1`, byte-identical to the main tree's model and calibration files on
  2026-11-01. Case lists: `slurm/cases_ccs_simple_refit.tsv`, `cases_ccs_simple_rhoz.tsv`. Tracked:
  `ccs-simple-20261101/compare_table.md` and `rhoz_table.md`; everything else here is untracked.
- `ccs-mech-20261102/` and `exp-ccs-mech/`: CCS combined with the six eligible mechanisms of the factorial (2026-11-02;
  [log](../calibration_log.md#ccs-with-the-six-eligible-mechanisms-2026-11-02)):
  - `ccs-mech-20261102/`: `PREREG.md` (design, with the §9 amendments made before any fit), `LOG.md` (the phase-1
    audit, every job, command, configuration and result), `RESULTS.md` (the interpretation), `gen_cases.py` (case
    lists `cases_*.tsv` and warm starts in `starts/`; mechanism flags imported from the factorial), `submit.sh`
    (the waves; dry run unless `GO=1`), `freeze_r1.sh`, `panel_snap.sh`, `preflight.sh`, `ccsmech_score.py` →
    `scores.md`, `scores.csv`, `compare.md`, `selection.json`, and `tests/` (`ccs_mech_check.jl`: β = 0 nesting and
    per-draw Proposition 5 with each mechanism; `smoke.jl`: smoke and pad checks; `compare_moments.py`);
  - `exp-ccs-mech/<variant>/<case>`: the exact refits, variants `ccs1` (simple CCS) and `ccs12` (K_d 12) × the 64
    combinations, `ccs1r03`, `ccs12r03` (ρ 0.3 in the draw and the CFR concept) and `effr03` (efficient, ρ 0.3) × 11
    combinations; `<case>_nz13`, `_ms1–4`, `_jac` and `__<tag>` (sensitivities) are the checks;
    `exp-ccs-mech/smoke/<code tree>/<case>`: smoke and pad checks; `exp-ccs-mech/inert/`, `reeval/`: the inertness
    re-evaluations of phase 1.

  The code before the round is frozen in `_code/pre-ccs-mech-20261102/` (= `ccs-r1`); the candidate in
  `_code/ccs-mech-c1/` and the production runs in `_code/ccs-mech-r1/` (a copy of the candidate). The main tree adds
  CCS-only diagnostic keys to `spatial_moments.jl` (`ccs_max_abs_x`, `ccs_pad`, and `ccs_draw_composition`: the
  adults' own draw by residence and the market-wage gap net of k ln Q̄ only), bit-for-bit inert with `ccs` off.
  Tracked: `ccs-mech-20261102/RESULTS.md` and `scores.md`; everything else here is untracked.

## Assortative assignment

- `pam-20261118/` and `exp-pam/`: the simple CCS model with assortative assignment of teachers to students within a
  location, copula correlation ϱ (2026-11-18;
  [log](../calibration_log.md#assortative-assignment-of-teachers-within-a-location-2026-11-18)):
  - `pam-20261118/`: `LOG.md` (design, the audit of every moment under PAM, verification, every job, command and
    output, and the amendment to the design), `REVIEW1.md` and `review/` (the independent review and its Monte
    Carlo), `RESULTS.md` (the interpretation), `compare_table.py` → `compare_table.md`, `pam_refit.sh` (the SLURM
    array over a case list), `freeze.sh`, `tests/` and `out/` (inertness, the ϱ = 0 identity, Monte Carlo, the first
    look, LM smoke);
  - `exp-pam/profile/prof_r<ϱ>`: exact refits at fixed ϱ; `exp-pam/estimate/est_exact`, `est_over`: ϱ free on the
    mother–child correlation, and with the wage slope added; `exp-pam/fs/fs_r<ϱ>`, `est_fs`: $s_z$ and σ_ϵ freed on
    the wage slope and the pooled 90/10; `exp-pam/locus/est_exact_rz065`, `_rz075`: ρz raised;
    `exp-pam/estimate_nz9/est_exact_nz9`: Nz 9.

  The code before the round is frozen in `_code/pre-pam-20261118/` and the runs used `_code/pam-r1/`. The main tree
  adds `assignment/pam_core.jl`, the ϑ entry ϱ, `RHO_PC_TARGET`, `--external pam=1`, `--active-set` and the PAM
  moment paths, bit-for-bit inert without the switch. Case lists: `slurm/cases_pam_refit.tsv`,
  `cases_pam_refit2.tsv`. The ignore rules retain `pam-20261118/RESULTS.md` and `compare_table.md`.
  Other run files stay local.

## Housing markets

- `housing-ek-20261210/`, `exp-housing-ek/` and `exp-housing-ek-cf/`: the housing sector after Eckert and Kleineberg
  (2026-12-10; [log](../calibration_log.md#housing-sector-after-eckert-and-kleineberg-2026-12-10)):
  - `housing-ek-20261210/`: `LOG.md` (design, every job, command and output), `EK_REFERENCE.md` (the paper's housing
    block), `REVIEW1.md` (the independent review), `RESULTS.md` (fits, scores, housing validation, scale and floor
    audits; built by `make_results.py` from `score_housing.py`'s `scores.md`), `COUNTERFACTUAL.md` (the suburban
    teacher-pay raise under three housing-supply assumptions), `eta_check.jl` (scale diagnostics);
  - `exp-housing-ek/<case>`: exact 8-on-8 refits at Nz 9. `ek*` are Cobb–Douglas (the paper's form), `sg*` add a
    Stone–Geary floor, an `S` adds the salary schedule, `_abs` has absentee owners (otherwise the rent fund), `_g006`
    and `_g114` change the rent gap, `_eta` re-derives η for the fund; `pass1/` keeps first passes and `<case>_nz13/`
    the Nz 13 re-solves;
  - `exp-housing-ek-cf/<case>/<scenario>`: counterfactual solves (`housing/housing_counterfactual.jl`), with
    `table.md` per case and `summary.md`.

  The code before the round is frozen in `_code/pre-housing-20261210/` and the runs used `_code/housing-r1/`. The main
  tree adds §7b of `spatial_continuous.jl`, `housing/`, the externals `aH`, `hmin`, `rent_gap` and `rentfund`, and the
  housing validation keys, bit-for-bit inert with the sector off. Case lists: `slurm/cases_housing_ek.tsv` (the lists for later passes, `cases_housing_ek_*.tsv`, stay local). Data
  inputs: `data/spatial/estimates/settings/housing_ek.md`. The ignore rules retain `housing-ek-20261210/RESULTS.md`,
  `COUNTERFACTUAL.md` and `scores.md`. Other run files stay local.

## Screen plots

Run this from the repository root to write the screen plots to a fresh directory.

```bash
plots=$(mktemp -d julia/spatial_model/calibration/runs/plots-XXXXXXXX) || exit 1
python3 julia/spatial_model/calibration/screen_plots.py \
    julia/spatial_model/calibration/runs/screen-1-512/screen.jsonl \
    julia/spatial_model/calibration/runs/screen/screen.jsonl \
    --out "$plots"
```

## Mechanism adoption scope (2026-10-19)

For now, the only additional mechanisms eligible for adoption are residence/workplace
separation with commuting, local housing costs, fertility/parenthood shocks,
education-based teacher salary schedules, teacher education/licensure requirements,
and peer effects. The first-pass 2026-09-29 calibration in `exact-polish-base/`
remains the baseline. Eligibility adopts no extension, implementation or candidate;
a baseline change still needs supporting evidence and an explicit decision by the authors.
All other added mechanisms remain outside the current adoption scope. Earlier
development plans and candidate designations below are historical evidence, not
exceptions to this restriction. In particular, C4′ and P·TB·Y·D0·ρ contain excluded
mechanisms and are not eligible for adoption as packages. Preserve their runs and
all other historical evidence. See the [full decision and implementation qualifications](../calibration_log.md#mechanism-adoption-scope-2026-10-19).

## Baseline policy (2026-10-18)

The first-pass standard calibration in [`exact-polish-base/`](exact-polish-base/)
(exactly identified 2026-09-29 fit; first-pass commit `d88afb4`, 2026-09-30)
remains the baseline until the authors decide otherwise. Preserve its
parameters, inputs and moment definitions. All subsequent candidates and
measurement alternatives remain experimental; passing checks does not authorize
adoption. Changing the baseline or the restored model spec requires convincing
evidence and an explicit decision by the authors. This policy controls the earlier plans
and candidate designations below.

The [model spec](../../../../notes/spatial_teachers_model_eps0.md) is restored
byte-for-byte from `d88afb4`, identical to its July 28 version. Keep experimental
specifications in calibration or separate experimental notes. The four pre-edit
documents, including the uncommitted spec additions, are hash-verified in
`_code/baseline-policy-20261018/` (local, untracked).
Code and historical outputs remain intact.

## Preservation for the accepted next phase (2026-10-15)

**Update (2026-10-16).** The next measurement and mechanism diagnostics are
provisionally accepted, conditional on preserving previous work, with a preference
for simplicity. College choice and licensure are optional experimental benchmarks;
new comparisons should include simpler alternatives close to the earlier model.
The [current preferences and sequence](../calibration_log.md#accepted-preferences-and-next-sequence-2026-10-16)
qualify the earlier plan below. Historical candidate designations are unchanged.

`_code/accepted-preferences-20261016/` (local, untracked)
holds the three pre-edit documentation files in a hash-verified local archive.
It supplements the earlier source/evidence checkpoint; it is not a new full
source or run backup. This documentation update changes no source or fit,
launches no jobs, and leaves B1 sealed.

The authors accepted the [development plan](../calibration_log.md#accepted-development-plan-2026-10-15)
conditional on preserving previous work. Existing runs, including unsuccessful
experiments, preregistrations, working logs and code snapshots must remain intact.
New experiments use new named output directories; do not reuse historical paths.
The September exact fit remains the reference, C4′ the designated development
candidate and S1·R·E a diagnostic benchmark.

`_code/accepted-direction-20261015/` (local, untracked)
contains a verified local archive of 505 files: current source/configuration,
pre-update spatial documentation and selected fit evidence, including uncommitted
source work. Its manifest records SHA-256 hashes; Git HEAD and status are recorded
separately. The archive is local and Git-ignored, not an off-site backup or a full
optimizer/raw-data checkpoint. Existing empirical inputs and other run artifacts
remain in their original locations. Sealed data were not read or archived; B1
still requires explicit instruction from the authors before opening.
