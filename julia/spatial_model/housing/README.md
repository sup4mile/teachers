# Housing sector

A housing sector in the manner of Eckert and Kleineberg (2024), built into `../spatial_continuous.jl` (§7b there)
as `Params` switches. It is off by default (`aH = hmin = 0`), and off it reproduces the code before it bit for bit.

Adults buy housing services H at the rent R_r of their residence r. Preferences over the numéraire and housing are
Stone–Geary with floor `hmin`·C̄ and share `aH`, so the indirect utility of an outlay X is
μ [log(X − R_r hmin C̄) − aH log R_r]. Rent therefore enters the model in two places only:

- the amenity of the location choice becomes B_r − μ aH log R_r (`amenity`);
- the goods cost of living in r gains R_r hmin C̄ (`goods_cost`), like `pres`.

With S the supernumerary consumption (the model's `consumption`), demand is H = hmin C̄ + aH S / R_r, spending is
R_r H = R_r hmin C̄ + aH S, the outlay is Y′ = S + R_r hmin C̄ + csub C̄, and the housing share is Σ R H / Σ Y′.

| field | meaning |
|---|---|
| `aH`, `hmin` | housing share and floor (units of C̄ at R = 1); the sector is on if either is positive |
| `rent` | rents R_r: given (`hsupply = :rents`, stocks are the residual) or the start of the search |
| `hsupply = :stock`, `hstock`, `rent0`, `ξH` | supply H_r = hstock_r (R_r / rent0_r)^ξH_r; rents clear each market in `solve_ge` |
| `rentfund` | false: absentee owners. true: rents are pooled and paid to every adult as D per unit of taxable income |
| `hdiv` | the dividend D (solved under `rentfund`; the returned `p` carries it, as it carries the rents) |

The dividend is paid on the base of the local tax (teachers' pay and non-teachers' income capacity, home production
included), is not taxed and is outside the school budget: net income is (1 − t_r + D) y, and Σ R H = D Σ y (under the
split it is not reduced by commuting time). Being proportional to earnings, it acts as a proportional earnings subsidy
at the (s, e) margin: the return to investment is the net rate 1 − t + D, not 1 − t. A lump-sum payout, which would
leave that margin alone, is not implemented. School finance is unchanged (a tax on labour income); EK's rent-tax
finance and type-specific shares are not built. `hdiv` > 0 is refused with the sector off.

`solve_ge` returns `sol.housing` (`housing_block`: rents, stocks, demand, clearing residual, spending, shares, D, the
fund's residual, iterations). `report_ge` prints it; `verify_solution` audits the clearing residual and, whenever a
dividend is paid (solved or held fixed), the fund's. `housing_stock_params(sol; ξH)` inverts the stocks at given rents.
`housing.jl` adds `housing_stats(sol)`: the housing share, in aggregate and by tercile of pre-tax income, and the
suburb − city log gap in mean and median housing spending per adult.

Relative rents move by a secant-set gain (residents respond to them far more than a damped step allows), the common
level by the solver's damping; convergence needs the rent residual and the excess demand below `tol`. `hstock`, `rent0`
and `ξH` are ignored under `:rents`. Start counterfactuals from the benchmark (`init = sol`): a cold start moves the
rent level far before the aggregates settle. Works with every switch (`pres`, `csub`, `schedT`, `split`, `fte_rule`,
`pkid`, `pkid_z`, `college`, `ccs`, `ψa`); the assignment wrapper (`../assignment/`) takes given rents, absentee owners.

Tests: `sbatch --array=1-2 julia/spatial_model/housing/test_housing.sh` from the repository root (serial, about 30 minutes;
summaries in `test_housing_output_<group>.txt`). Task 1, toy: two occupations, ten model variants, tolerance 1e-9.
Task 2, baseline calibration: 21 occupations, the calibration's solver (1e-6).

| check | toy | baseline |
|---|---|---|
| sector off = previous code | identical, all variants | identical |
| `aH` at given rents = amenity shift, max difference | 0 | 0 (1.5e-10 through ΔB + μ aH g) |
| `aH`, `hmin` = `pres` + amenity shift | ≤ 1.8e-15 | 0 |
| fixed stocks re-solved, cold or from rents × (1.25, 0.8): distance of log rents | ≤ 5.9e-10 | ≤ 7.4e-8 |
| iterations, fixed stocks vs given rents | 39–83 vs 38–87 | 17–19 vs 15 |
| fund: (Σ R H − D Σ y) / Σ R H; school budget | ≤ 6e-11; ≤ 3.5e-10 | ≤ 9.3e-8; ≤ 1.1e-6 |

At the baseline with `aH` = 0.258 and the measured rent gap 0.0374: a suburban amenity higher by 0.05 raises the
suburban share of adults by 0.067 at given rents, 0.028 with fixed stocks (relative rent +0.115) and 0.046 with supply
elasticities (1.93, 2.69) (+0.061). The fund's dividend is D = 0.289 of taxable income (rents are 0.223 of it without
the fund) and raises mean consumption by 31 percent. With `aH` = 0.178 and `hmin` = 0.0971 the aggregate share is 0.266
(0.350, 0.284, 0.231 by income tercile); with `hmin` = 0 it is `aH` in every group.
