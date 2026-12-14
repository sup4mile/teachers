# Housing sector inputs: quality-adjusted suburb-city rent gap and expenditure shares

Generated 2026-12-10T23:51:13 by `housing_ek.py`. ACS 5-year 2014-18 school-district tables (dollars of 2018), locale partition of `district_bootstrap.py` (city = NCES locale 11-13, suburb = 21-23; 188 CZs, 3291 districts), CZ weights = partitioned pupils, whole-CZ bootstrap (B = 1999, seed 20260929; the draws of `housing_costs.py`). CE = BLS Consumer Expenditure Survey 2018. Log gaps are suburb minus city, SE in parentheses.

## Summary

- **log(R_suburb / R_city) = 0.037 (0.014)**, range 0.006-0.062 (95% interval; the other adjustments and the literature lie at 0.019-0.062). Renters' gross rent within bedroom cells (0.031 (0.014)), further adjusted for units in structure and year built by pooled slopes. Unadjusted renters' gap 0.059 (0.013). Against the all-tenure housing-COST gap, 0.114 (0.017) (`housing_costs.md`), about 33% of the spending gap is price if the renters' price gap holds for all housing; the rest is quantity and quality.
- **Size gradient.** Within bedroom cells the gap is 0.079 / -0.001 / 0.021 / 0.058 / 0.098 / 0.157 for 0 / 1 / 2 / 3 / 4 / 5+ bedrooms (studios are few in the suburbs); from one bedroom up the gap rises with size. Same-size suburban units are likely larger and on bigger lots, so small units, the closest to a constant-quality comparison, point to the lower half of the range.
- **Literature.** Albouy-Lue housing-cost index (rents and imputed rents, structure and lot controls): suburbs +0.023 over central cities (2000 Census, national means of PUMA indices, not within metros).
- **Owners (cross-check).** Log median value gap 0.104 (0.039) raw; 0.043 (0.033) within year-built cells with bedroom and structure slopes, 0.093 (0.029) with district slopes only.
- **Shares.** All 0.258 (0.004); below a bachelor's 0.274 (0.005), bachelor's or more 0.247 (0.005); parents 0.249 (0.006), others 0.261 (0.004). The published tables do not cross education with parenthood.

## (A) Rent gap holding unit characteristics fixed (renters paying cash rent)

**One characteristic, cells.** Cell gaps (cash-renter-weighted district log medians, or log of summed aggregate rent over cash renters) weighted by the CZ-pooled renter distribution (`adj`), by the city or suburb distribution, or by each location's own (`raw`); `comp` = raw - adj; last column: renter units in cells observed in both locations.

| cells | adj | adj, city wts | adj, suburb wts | raw | comp | coverage |
|---|---|---|---|---|---|---|
| bedrooms (B25031 district medians, B25068 cash renters) | 0.031 (0.014) | 0.029 | 0.032 | 0.067 | 0.036 (0.005) | 100% |
| year built (B25111 district medians) | 0.036 (0.011) | 0.029 | 0.041 | 0.054 | 0.017 (0.004) | 100% |
| year built (B25112 aggregate rent / B25036 cash renters) | 0.019 (0.012) | 0.009 | 0.026 | 0.041 | 0.022 (0.005) | 96% |
| units in structure (B25066 aggregate rent / B25032 cash renters) | 0.062 (0.019) | 0.056 | 0.065 | 0.069 | 0.008 (0.003) | 86% |

**Joint.** Pooled-slope Oaxaca-Blinder: slopes on the district renter-stock shares (bedrooms 0/1/3/4/5+, units in structure 1 detached / 1 attached / 2-4 / 20-49 / 50+ / mobile-other, year built in 9 classes; references 2 bedrooms, 5-19 units, 1970-79) from a cash-renter-weighted regression with a suburb indicator and CZ (or CZ x cell) fixed effects; per CZ, base gap minus slopes x composition gap. `coef` = the regression's suburb coefficient (renter weights, not pupil weights).

| specification | adjusted | base | comp | coef |
|---|---|---|---|---|
| renters, bedroom cells (B25031) + units in structure + year built **(central)** | 0.037 (0.014) | 0.031 | -0.006 (0.019) | 0.022 (0.014) |
| renters, year-built cells (B25111) + bedrooms + units in structure | 0.059 (0.012) | 0.036 | -0.023 (0.013) | 0.048 (0.012) |
| renters, district medians: bedrooms + units in structure + year built | 0.030 (0.012) | 0.059 | 0.029 (0.016) | 0.021 (0.013) |
| renters, district medians: bedrooms + units in structure + year built + mean rooms | 0.024 (0.012) | 0.059 | 0.035 (0.015) | 0.015 (0.013) |
| renters, district medians: bedrooms (diagnostic) | 0.050 (0.014) | 0.059 | 0.010 (0.008) | 0.052 (0.015) |

Unadjusted: district medians 0.059 (0.013) (`housing_costs.md`, renter weights 0.060); pooled mean gross rent 0.055 (0.012) ($1,202 city, $1,261 suburb). Renter stock, city / suburb (CZ-weighted): 3+ bedrooms 0.26 / 0.33; one-unit structures 0.28 / 0.36; built 1990 or later 0.25 / 0.34.

**Choice.** The district-level joint adjustment was planned as the central estimate. Its bedroom-only version gives 0.050 against 0.031 within bedroom cells: slopes on district bedroom shares mix unit size with location (districts with large rentals are cheaper places), so bedrooms are held fixed by cells and only structure and age use slopes. Point estimates of the other adjustments: 0.019 (cells_yb_mean) to 0.062 (cells_str_mean); the range is the 95% interval [0.006, 0.060] extended to cover them.

Owners: value is a capitalized price and equals the rent gap only with equal price-rent ratios. Cells: by year built 0.038 (0.031) (medians), -0.001 (0.037) (aggregates); by units in structure 0.022 (0.064). Joint with rooms 0.078 (0.021).

## (B) Housing expenditure shares, CE 2018

(Shelter + utilities, fuels and public services) / average annual expenditures, ratio of aggregates over consumer units (CUs); SE from the published SEs, independent errors (an upper bound).

| group | CUs (000) | children < 18 per CU | shelter + utilities | shelter | housing | table |
|---|---|---|---|---|---|---|
| all consumer units | 131,439 | 0.60 | 0.258 (0.004) | 0.192 | 0.328 | 2010 |
| highest education of any member below a bachelor's | 74,123 | 0.60 | 0.274 (0.005) | 0.193 | 0.340 | 2010 |
| bachelor's or more | 57,316 | 0.60 | 0.247 (0.005) | 0.192 | 0.320 | 2010 |
| parents: married couple with oldest child < 18, one parent | 26,558 | 1.93 | 0.249 (0.006) | 0.188 | 0.329 | 1502 |
| others: other married couples, single and other CUs | 104,881 | 0.24 | 0.261 (0.004) | 0.193 | 0.328 | 1502 |
| married couples with oldest child < 18 | 19,778 | 2.01 | 0.241 (0.006) | 0.184 | 0.323 | 1502 |
| married couples only or oldest child 18+ | 40,234 | 0.15 | 0.233 (0.005) | 0.169 | 0.300 | 1502 |
| central city | 47,626 | 0.50 | 0.275 (0.007) | 0.212 | 0.340 | 1702 |
| other urban | 72,892 | 0.60 | 0.256 (0.006) | 0.189 | 0.329 | 1702 |
| rural | 10,921 | 0.60 | 0.193 (0.014) | 0.111 | 0.255 | 1702 |
| renters | 48,007 | 0.60 | 0.329 (0.006) | 0.267 | 0.384 | 1702 |
| homeowners | 83,433 | 0.60 | 0.233 (0.005) | 0.165 | 0.308 | 1702 |

Eckert-Kleineberg (Table 1, Panel A.1): non-college / college 0.34 / 0.33 for non-parents, 0.38 / 0.36 for parents; CE 2010 interview microdata, shelter only, mean of household ratios, married couples, so their levels are not comparable with the aggregates above. Crossing education with parenthood needs the CE interview microdata (FMLI files), not used here.

## Caveats

- **Not a full hedonic price.** Bedrooms, structure type and building age are held fixed; floor area, lot size, condition, unit amenities and tenure length are not. Suburban rentals are likely larger and better on these margins, so the adjusted gap more likely overstates than understates the price per unit of housing services. Neighbourhood quality (schools, safety, access) is deliberately not held fixed: in the model it is part of what the location price R buys.
- **District medians.** Locations average district log medians; the structure and age slopes come from variation across districts within CZs (ecological), and year-built and structure cells scale renter counts by the district cash-rent share. Aggregate-rent tables (B25066, B25112, B25080, B25108) are unpublished (null) for many districts, so the aggregate-based cells cover a selected subset. Rent control lowers measured rents in New York and San Francisco and raises the gap there.
- **Renters only.** Renters occupy 49% of city and 31% of suburban occupied units (CZ-weighted); the owner value gaps run higher and are noisier. Pupil weights make the large CZs dominate, as in every locale-partition estimate.
- **CE.** Education is the highest of any member (Table 2010), not the reference person's; 'others' include some children in 'other married couple' and 'single person and other' CUs (see children per CU); the type-of-area table uses the CE's urban classification, not the locale partition.

Sources: ACS 2014-18 tables B25031, B25042, B25063, B25065, B25066, B25068, B25111, B25112, B25032, B25036, B25022, B25077, B25107, B25108, B25080 (Census API); BLS CE 2018 Tables 2010, 1502, 1702 (<https://www.bls.gov/cex/tables/calendar-year/mean-item-share-average-standard-error.htm>); D. Albouy and B. Lue, 'Driving to Opportunity: Local Wages, Commuting, and Sub-Metropolitan Quality of Life', draft of August 8, 2011 (AEA 2014 meetings, https://www.aeaweb.org/conference/2014/retrieve.php?pdfid=803), Table 1 Panel A col. 2 'housing-cost index' (2000 Census, 2,071 PUMAs; text p. 10-11: 'the housing-cost index is 2 log points higher in suburban areas than in central cities'); published as Journal of Urban Economics 89 (2015) 74-92 (NBER w19922); the project's literature memo reads 0.060 / 0.083 from the w19922 Table 1, the same +0.023; F. Eckert and T. Kleineberg, 'The Geography of Opportunity: Education, Work, and Intergenerational Mobility Across US Counties', version of April 2024 (https://fpeckert.me/papers/ek_2024.pdf): eq. (3) p. 8; Table 1 Panel A.1 p. 21; Online Appendix p. OA-3.
