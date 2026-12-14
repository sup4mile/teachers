#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
housing_ek.py -- data inputs for an Eckert-Kleineberg (2024)-style housing sector in the
spatial model: Cobb-Douglas housing with budget share a and two rents, R_city and R_suburb,
that clear two housing markets (julia/spatial_model/calibration/spatial_housing_plan.md, step 3).  Two pieces:

 (A) the QUALITY-ADJUSTED suburb-minus-city rent gap within commuting zones (CZs), i.e. the
     log gross-rent gap holding unit characteristics fixed, the benchmark for log(R_2 / R_1).
     ACS 5-year 2014-18 school-district tables (three layers), the district panel, locale
     partition (city = NCES locale 11-13, suburb = 21-23), CZ weights (partitioned pupils)
     and whole-CZ bootstrap draws (B = 1999, seed 20260929) of `housing_costs.py` /
     `housing_transport.py`.  Renters paying cash rent:
       - cell-wise gaps that hold ONE characteristic fixed: bedrooms (B25031 medians by
         bedrooms, cash-renter counts from B25068 / B25042), year built (B25111 medians;
         B25112 aggregate rent over B25036 renter counts) and units in structure (B25066
         aggregate rent over B25032 renter counts).  Within a CZ and a location the cell
         statistic pools the districts (cash-renter-weighted mean of district log medians, or
         log of summed aggregate rent over summed cash renters); the adjusted gap weights the
         cell gaps by the CZ-pooled renter distribution (city and suburb distributions as
         variants), the unadjusted counterpart by each location's own distribution, so their
         difference is the composition effect;
       - a JOINT adjustment for bedrooms, units in structure and year built (and mean rooms):
         slopes from a cash-renter-weighted regression of log median gross rent on the
         district renter-stock composition shares, a suburb indicator and CZ fixed effects;
         the gap of each CZ is the base gap minus slopes x composition gap (Oaxaca-Blinder
         with pooled slopes), averaged with the CZ weights; the bootstrap redraws the slopes.
         The CENTRAL estimate holds bedrooms fixed by cells (a district x bedroom panel of
         B25031 medians with CZ x bedroom fixed effects; base = the bedroom-cell gap) and
         units in structure and year built by slopes: district slopes on bedroom shares
         under-adjust against the bedroom cells (see the report).
       - cross-check for owners: the same joint adjustments of log median value (B25077,
         B25107 cells) and cell-wise value gaps by year built (B25107, B25108) and units in
         structure (B25080).
     Literature: Albouy and Lue (2011 draft / 2015 JUE), PUMA housing-cost index with
     structure and lot controls: suburbs +0.023 log over central cities (national means).
 (B) housing expenditure shares from the CE 2018 tables: the common share (shelter +
     utilities over average annual expenditures, a ratio of aggregates), by highest education
     of any member (Table 2010: college graduate vs less), by composition of the consumer unit
     (Table 1502: parents of a child under 18 vs others) and by type of area (Table 1702:
     central city / other urban / rural, a validation of the location split).  Eckert and
     Kleineberg's own values (CE 2010 microdata, shelter only, education x parenthood) are
     recorded for reference.

Everything downloaded is cached under raw/housing_ek/ (gitignored).  The Census key is read
from the environment (CENSUS_API_KEY, `set -a; source .env; set +a`) and never printed or
written (the pull machinery is `acs_earnings.py`'s, which scrubs it from error strings); the
requests carry a generic user agent.  The BLS site refuses most automated downloads: if
`fetch` cannot get a CE workbook, save it by hand from
https://www.bls.gov/cex/tables/calendar-year/mean-item-share-average-standard-error.htm
under raw/housing_ek/ with the file name of CE_FILES.  The two papers quoted in the report
(Eckert-Kleineberg 2024, Albouy-Lue 2011 draft) are cached there too, for reference only.

Writes (under estimates/settings/):
    housing_ek.md, housing_ek.json, housing_ek_targets.toml

Usage (from data/spatial)
    set -a; source .env; set +a
    uv run python housing_ek.py fetch                 # ACS school-district tables, serial (a few minutes)
    uv run python housing_ek.py build                 # B = 1999, seed 20260929
    uv run python housing_ek.py build --B 199 --outdir <dir>   # quick check

Written with help from Claude Code.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import logging
import math
import os
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

LOG = logging.getLogger("housing_ek")

RAW = HERE / "raw" / "housing_ek"
YEAR = 2018                                   # ACS 5-year vintage 2014-18, dollars of 2018
SEED = 20260929
B_DEFAULT = 1999
UA_GENERIC = "spatial-data-client/1.0"
UA_BROWSER = ("Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) "
              "Chrome/120.0 Safari/537.36")

# ACS tables pulled at the school-district level (three layers, state by state); each pull is
# at most 49 variables + NAME (the API limit is 50).
DISTRICT_PULLS: dict[str, tuple[list[str], str]] = {
    "acs_rent_cells_school_districts": (
        [f"B25031_{j:03d}E" for j in range(1, 8)]                          # median gross rent by bedrooms
        + [f"B25068_{j:03d}E" for j in (2, 3, 11, 12, 20, 21, 29, 30)]      # renters / cash renters by bedrooms
        + [f"B25042_{j:03d}E" for j in range(2, 16)]                       # tenure by bedrooms (no total)
        + ["B25065_001E"]                                                  # aggregate gross rent
        + [f"B25066_{j:03d}E" for j in range(1, 9)]                        # aggregate gross rent by units in structure
        + [f"B25111_{j:03d}E" for j in range(1, 12)],                      # median gross rent by year built
        "B25031/B25068/B25042/B25065/B25066/B25111 rent cells"),
    "acs_stock_school_districts": (
        [f"B25032_{j:03d}E" for j in range(1, 24)]                         # tenure by units in structure
        + [f"B25036_{j:03d}E" for j in range(1, 24)],                      # tenure by year built
        "B25032/B25036 stock composition"),
    "acs_value_cells_school_districts": (
        [f"B25112_{j:03d}E" for j in range(1, 12)]                         # aggregate gross rent by year built
        + [f"B25107_{j:03d}E" for j in range(1, 12)]                       # median value by year built
        + [f"B25108_{j:03d}E" for j in range(1, 12)]                       # aggregate value by year built
        + [f"B25080_{j:03d}E" for j in range(1, 9)]                        # aggregate value by units in structure
        + [f"B25022_{j:03d}E" for j in range(1, 4)]                        # aggregate rooms by tenure
        + [f"B25021_{j:03d}E" for j in range(1, 4)],                       # median rooms by tenure
        "B25112/B25107/B25108/B25080/B25022/B25021 value and rooms"),
}

# BLS Consumer Expenditure Survey 2018 tables ('mean-item-share-average-standard-error')
CE_BASE = "https://www.bls.gov/cex/tables/calendar-year/mean-item-share-average-standard-error"
CE_FILES = {
    "education": ("cu-education-highest-2018.xlsx", "Table 2010, highest education level of any member"),
    "composition": ("cu-composition-2018.xlsx", "Table 1502, composition of consumer unit"),
    "area": ("cu-housing-tenure-area-type-2018.xlsx", "Table 1702, housing tenure and type of area"),
}


# --------------------------------------------------------------------------
# fetch
# --------------------------------------------------------------------------

def fetch_district_tables(year: int, workers: int, refresh: bool) -> None:
    import acs_earnings as ae
    todo = {k: v for k, v in DISTRICT_PULLS.items()
            if refresh or not (RAW / f"{k}_{year}.parquet").exists()}
    if not todo:
        LOG.info("cached   school-district ACS tables")
        return
    key = os.environ.get("CENSUS_API_KEY")
    if not key:
        raise SystemExit("CENSUS_API_KEY is not set (set -a; source .env; set +a)")
    sess = ae.make_session()
    sess.headers["User-Agent"] = UA_GENERIC
    base = f"https://api.census.gov/data/{year}/acs/acs5"
    r = sess.get(f"{base}?get=NAME&for=state:*&key={key}", timeout=60)
    r.raise_for_status()
    states = [row[-1] for row in r.json()[1:]]
    for name, (vars_, label) in todo.items():
        assert len(vars_) <= 49, (name, len(vars_))
        out = ae.pull(sess, base, states, key, ",".join(["NAME"] + vars_), workers, label)
        if out.empty:
            LOG.error("%s: nothing returned", label)
            continue
        out["year"] = year
        for c in out.columns:
            if c[:1] == "B" and c[-1] in "EM":
                out[c] = pd.to_numeric(out[c], errors="coerce")
        keep = ["leaid", "sd_layer", "year"] + vars_
        path = RAW / f"{name}_{year}.parquet"
        out[keep].to_parquet(path, index=False)
        LOG.info("wrote    %s (%d rows x %d cols)", path.name, len(out), len(keep))


def fetch_ce(refresh: bool) -> list[str]:
    """CE workbooks; BLS refuses most automated clients, so a failure only logs where to put the
    file by hand."""
    import requests
    missing = []
    for _, (fn, label) in CE_FILES.items():
        dest = RAW / fn
        if dest.exists() and dest.stat().st_size > 10_000 and not refresh:
            LOG.info("cached   %s", fn)
            continue
        try:
            r = requests.get(f"{CE_BASE}/{fn}", headers={"User-Agent": UA_BROWSER}, timeout=120)
            ok = r.status_code == 200 and r.content[:2] == b"PK" and len(r.content) > 10_000
        except Exception as exc:                                         # noqa: BLE001
            LOG.warning("  %s: %s", fn, exc)
            ok = False
        if ok:
            dest.write_bytes(r.content)
            LOG.info("fetched  %s (%s bytes)", fn, f"{len(r.content):,}")
        else:
            LOG.error("could not fetch %s (%s): save %s/%s by hand as %s", fn, label, CE_BASE, fn, dest)
            missing.append(fn)
    return missing


def cmd_fetch(args: argparse.Namespace) -> int:
    RAW.mkdir(parents=True, exist_ok=True)
    fetch_district_tables(YEAR, args.workers, args.refresh)
    missing = fetch_ce(args.refresh)
    return 1 if missing else 0


# --------------------------------------------------------------------------
# (A) panel and district arrays
# --------------------------------------------------------------------------

BED = ("0", "1", "2", "3", "4", "5+")
YB = ("2014+", "2010-13", "2000-09", "1990-99", "1980-89", "1970-79", "1960-69", "1950-59",
      "1940-49", "1939-")
STR_R = ("1 unit", "2-4", "5-19", "20-49", "50+", "mobile home", "boat, RV, van")     # B25066 cells
STR_O = ("1 detached", "1 attached", "2", "3-4", "5+", "mobile home", "boat, RV, van")  # B25080 cells
RENT_BOTTOM, VALUE_BOTTOM = 99, 9999          # bottom-coded medians dropped, as housing_costs.py


def load_panel(indir: Path) -> pd.DataFrame:
    """The panel of `housing_transport.load_panel` (district panel, earnings, B25104 and the
    tenure-specific cost bins) plus the tables of `fetch`: 'Remainder of <state>' rows dropped,
    one row per district id, Census annotation codes (negative) masked."""
    import housing_transport as ht
    panel = ht.load_panel(indir)
    attrs = dict(panel.attrs)
    for name in DISTRICT_PULLS:
        path = RAW / f"{name}_{YEAR}.parquet"
        if not path.exists():
            raise SystemExit(f"no {path.name}: run `housing_ek.py fetch` first")
        a = pd.read_parquet(path)
        a = a[~a.leaid.str.endswith("99999")].drop_duplicates("leaid")
        cols = [c for c in a.columns if c[:1] == "B" and c.endswith("E")]
        x = a[cols].where(a[cols] >= 0)
        x.insert(0, "leaid", a.leaid.to_numpy())
        panel = panel.merge(x, on="leaid", how="left")
    panel.attrs.update(attrs)
    return panel


def _c(d: pd.DataFrame, c: str) -> np.ndarray:
    return d[c].to_numpy(float) if c in d else np.full(len(d), np.nan)


def _cols(d: pd.DataFrame, tbl: str, nums: list[Any]) -> np.ndarray:
    """Columns of table `tbl`; an entry of `nums` that is a tuple is summed."""
    out = []
    for n in nums:
        ns = n if isinstance(n, tuple) else (n,)
        out.append(sum(_c(d, f"{tbl}_{k:03d}E") for k in ns))
    return np.column_stack(out)


def district_arrays(d: pd.DataFrame) -> dict[str, np.ndarray]:
    """Per-district cell statistics and counts.  Cash renters by cell: B25068 for 0 / 1 / 2 and
    3+ bedrooms (3+ split into 3, 4, 5+ with the B25042 renter counts); renter counts of
    B25036 / B25032 times the district's cash-rent share (B25063_002 / B25063_001) for year built
    and units in structure (no table counts cash renters by those)."""
    A: dict[str, np.ndarray] = {}
    with np.errstate(invalid="ignore", divide="ignore"):
        kappa = _c(d, "B25063_002E") / _c(d, "B25063_001E")
        A["cash"] = _c(d, "B25063_002E")
        A["kappa"] = kappa
        med = _cols(d, "B25031", list(range(1, 8)))
        med = np.where(med > RENT_BOTTOM, med, np.nan)
        A["y_rent"] = np.log(med[:, 0])
        A["med_bed"] = med[:, 1:]
        rb = _cols(d, "B25042", list(range(10, 16)))                 # renters by bedrooms 0..5+
        c3p = _c(d, "B25068_030E")
        s3 = rb[:, 3:].sum(axis=1)
        A["cash_bed"] = np.column_stack([_c(d, "B25068_003E"), _c(d, "B25068_012E"), _c(d, "B25068_021E")]
                                        + [c3p * rb[:, k] / s3 for k in (3, 4, 5)])
        A["rent_bed"] = rb
        A["own_bed"] = _cols(d, "B25042", list(range(3, 9)))
        my = _cols(d, "B25111", list(range(2, 12)))
        A["med_yb"] = np.where(my > RENT_BOTTOM, my, np.nan)
        A["agg_yb"] = _cols(d, "B25112", list(range(2, 12)))
        A["rent_yb"] = _cols(d, "B25036", list(range(14, 24)))
        A["cash_yb"] = A["rent_yb"] * kappa[:, None]
        A["own_yb"] = _cols(d, "B25036", list(range(3, 13)))
        mv = _cols(d, "B25107", list(range(2, 12)))
        A["medv_yb"] = np.where(mv > VALUE_BOTTOM, mv, np.nan)
        A["aggv_yb"] = _cols(d, "B25108", list(range(2, 12)))
        A["agg_str"] = _cols(d, "B25066", list(range(2, 9)))
        A["rent_str"] = _cols(d, "B25032", [(14, 15), (16, 17), (18, 19), 20, 21, 22, 23])
        A["cash_str"] = A["rent_str"] * kappa[:, None]
        A["aggv_str"] = _cols(d, "B25080", list(range(2, 9)))
        A["own_str"] = _cols(d, "B25032", [3, 4, 5, 6, (7, 8, 9, 10), 11, 12])
        A["agg_rent"] = _c(d, "B25065_001E")
        # composition shares for the joint adjustment (renters, owners)
        rt = _c(d, "B25032_013E")
        A["x_rent_bed"] = rb[:, [0, 1, 3, 4, 5]] / _c(d, "B25042_009E")[:, None]           # ref. 2 bedrooms
        rs = _cols(d, "B25032", [14, 15, (16, 17), 20, 21, (22, 23)])                       # ref. 5-19 units
        A["x_rent_str"] = rs / rt[:, None]
        ry = _cols(d, "B25036", [(14, 15), 16, 17, 18, 20, 21, 22, 23])                     # ref. 1970-79
        A["x_rent_yb"] = ry / _c(d, "B25036_013E")[:, None]
        A["x_rent_rooms"] = (_c(d, "B25022_003E") / rt)[:, None]
        ot = _c(d, "B25032_002E")
        A["x_own_bed"] = A["own_bed"][:, [0, 1, 2, 4, 5]] / _c(d, "B25042_002E")[:, None]   # ref. 3 bedrooms
        os_ = _cols(d, "B25032", [4, (5, 6), (7, 8, 9, 10), (11, 12)])                      # ref. 1 detached
        A["x_own_str"] = os_ / ot[:, None]
        oy = _cols(d, "B25036", [(3, 4), 5, 6, 7, 9, 10, 11, 12])                           # ref. 1970-79
        A["x_own_yb"] = oy / _c(d, "B25036_002E")[:, None]
        A["x_own_rooms"] = (_c(d, "B25022_002E") / ot)[:, None]
        v = _c(d, "h_value")                                      # B25077, merged by housing_costs.py
        A["y_value"] = np.log(np.where(v > VALUE_BOTTOM, v, np.nan))
        A["owners"] = _c(d, "B25042_002E")
    return A


# --------------------------------------------------------------------------
# (A) cell-wise gaps
# --------------------------------------------------------------------------

def location_cells(ci: np.ndarray, loc: np.ndarray, n_cz: int, stat: np.ndarray, n: np.ndarray,
                   kind: str) -> tuple[np.ndarray, np.ndarray]:
    """L[c, l, b]: the cell statistic of location l of CZ c, pooled over its districts: the
    n-weighted mean of the district log medians (kind 'median') or the log of summed aggregate
    over summed units (kind 'mean').  N[c, l, b]: units of the cell in the location (all
    districts with a valid count), the composition weights."""
    nb = stat.shape[1]
    L = np.full((n_cz, 2, nb), np.nan)
    N = np.zeros((n_cz, 2, nb))
    for li, lv in enumerate((1, 2)):
        for b in range(nb):
            nn, s = n[:, b], stat[:, b]
            okn = (loc == lv) & np.isfinite(nn) & (nn >= 0)
            N[:, li, b] = np.bincount(ci[okn], weights=nn[okn], minlength=n_cz)
            if kind == "median":
                ok = okn & np.isfinite(s) & (nn > 0)
                num = np.bincount(ci[ok], weights=nn[ok] * np.log(s[ok]), minlength=n_cz)
                den = np.bincount(ci[ok], weights=nn[ok], minlength=n_cz)
                with np.errstate(invalid="ignore", divide="ignore"):
                    L[:, li, b] = np.where(den > 0, num / den, np.nan)
            else:
                ok = okn & np.isfinite(s) & (s >= 0)
                num = np.bincount(ci[ok], weights=s[ok], minlength=n_cz)
                den = np.bincount(ci[ok], weights=nn[ok], minlength=n_cz)
                with np.errstate(invalid="ignore", divide="ignore"):
                    L[:, li, b] = np.where((den > 0) & (num > 0), np.log(num / den), np.nan)
    return L, N


def cell_gaps(L: np.ndarray, N: np.ndarray) -> dict[str, np.ndarray]:
    """Per-CZ gaps over the cells observed in both locations: `adj` with the CZ-pooled cell
    distribution, `adj_city` / `adj_suburb` with one location's distribution, `raw` with each
    location's own distribution (so raw - adj is the composition effect), `coverage` the share
    of the CZ's units in the common cells."""
    both = np.isfinite(L[:, 0, :]) & np.isfinite(L[:, 1, :])
    d = np.where(both, L[:, 1, :] - L[:, 0, :], 0.0)
    L1, L2 = np.where(both, L[:, 0, :], 0.0), np.where(both, L[:, 1, :], 0.0)
    out = {}

    def wavg(W, x):
        W = np.where(both, W, 0.0)
        s = W.sum(axis=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(s > 0, (W * x).sum(axis=1) / s, np.nan)

    out["adj"] = wavg(N[:, 0, :] + N[:, 1, :], d)
    out["adj_city"] = wavg(N[:, 0, :], d)
    out["adj_suburb"] = wavg(N[:, 1, :], d)
    out["raw"] = wavg(N[:, 1, :], L2) - wavg(N[:, 0, :], L1)
    tot = (N[:, 0, :] + N[:, 1, :]).sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        out["coverage"] = np.where(tot > 0, np.where(both, N[:, 0, :] + N[:, 1, :], 0).sum(axis=1) / tot, np.nan)
    return out


CELL_SPECS = {   # key -> (label, stat array, count array, kind, cells)
    "bed_median": ("bedrooms (B25031 district medians, B25068 cash renters)", "med_bed", "cash_bed", "median", BED),
    "yb_median": ("year built (B25111 district medians)", "med_yb", "cash_yb", "median", YB),
    "yb_mean": ("year built (B25112 aggregate rent / B25036 cash renters)", "agg_yb", "cash_yb", "mean", YB),
    "str_mean": ("units in structure (B25066 aggregate rent / B25032 cash renters)", "agg_str", "cash_str", "mean", STR_R),
    "own_yb_median": ("owners, value by year built (B25107 district medians)", "medv_yb", "own_yb", "median", YB),
    "own_yb_mean": ("owners, value by year built (B25108 aggregate / B25036 owners)", "aggv_yb", "own_yb", "mean", YB),
    "own_str_mean": ("owners, value by units in structure (B25080 aggregate / B25032 owners)", "aggv_str", "own_str", "mean", STR_O),
}


def cell_block(A: dict[str, np.ndarray], ci: np.ndarray, loc: np.ndarray, boot: Any) -> dict[str, Any]:
    out: dict[str, Any] = {}
    n_cz = boot.n_cz
    for key, (label, s, n, kind, cells) in CELL_SPECS.items():
        L, N = location_cells(ci, loc, n_cz, A[s], A[n], kind)
        gp = cell_gaps(L, N)
        r = dict(label=label, cells=list(cells), kind=kind)
        for k in ("adj", "adj_city", "adj_suburb", "raw"):
            r[k] = boot.wmean(gp[k])
        comp = gp["raw"] - gp["adj"]
        r["composition"] = boot.wmean(comp)
        m = np.isfinite(gp["coverage"]) & (boot.w > 0)
        r["coverage"] = float(np.average(gp["coverage"][m], weights=boot.w[m]))
        # cell gaps and location distributions (CZ-weighted means over CZs with the cell in both)
        with np.errstate(invalid="ignore", divide="ignore"):
            S = N / N.sum(axis=2, keepdims=True)
        r["cell_gap"], r["share_city"], r["share_suburb"] = {}, {}, {}
        for b, nm in enumerate(cells):
            dd = L[:, 1, b] - L[:, 0, b]
            if np.isfinite(dd).sum() >= 5:
                r["cell_gap"][nm] = boot.wmean(dd)
            for tag, li in (("share_city", 0), ("share_suburb", 1)):
                x = S[:, li, b]
                mm = np.isfinite(x) & (boot.w > 0)
                r[tag][nm] = float(np.average(x[mm], weights=boot.w[mm])) if mm.any() else None
        out[key] = r
        LOG.info("  %-14s adj %.4f (%.4f)  raw %.4f  composition %.4f  coverage %.3f", key,
                 r["adj"]["value"], r["adj"]["boot_se"], r["raw"]["value"], r["composition"]["value"],
                 r["coverage"])
    return out


# --------------------------------------------------------------------------
# (A) joint adjustment: pooled-slope Oaxaca-Blinder on district medians
# --------------------------------------------------------------------------

JOINT_SPECS = {   # key -> (label, y, weight, blocks, cells: None = district level, else (cell stat, cell count))
    "rent_bed": ("renters, district medians: bedrooms", "y_rent", "cash", ("x_rent_bed",), None),
    "rent_joint": ("renters, district medians: bedrooms + units in structure + year built", "y_rent", "cash",
                   ("x_rent_bed", "x_rent_str", "x_rent_yb"), None),
    "rent_joint_rooms": ("renters, district medians: bedrooms + units in structure + year built + mean rooms", "y_rent",
                         "cash", ("x_rent_bed", "x_rent_str", "x_rent_yb", "x_rent_rooms"), None),
    "rent_cellbed_joint": ("renters, bedroom cells (B25031) + units in structure + year built", "y_rent", "cash",
                           ("x_rent_str", "x_rent_yb"), ("med_bed", "cash_bed")),
    "rent_cellyb_joint": ("renters, year-built cells (B25111) + bedrooms + units in structure", "y_rent", "cash",
                          ("x_rent_bed", "x_rent_str"), ("med_yb", "cash_yb")),
    "own_joint": ("owners (value), district medians: bedrooms + units in structure + year built", "y_value", "owners",
                  ("x_own_bed", "x_own_str", "x_own_yb"), None),
    "own_joint_rooms": ("owners (value), district medians: bedrooms + units in structure + year built + mean rooms",
                        "y_value", "owners", ("x_own_bed", "x_own_str", "x_own_yb", "x_own_rooms"), None),
    "own_cellyb_joint": ("owners (value), year-built cells (B25107) + bedrooms + units in structure", "y_value", "owners",
                         ("x_own_bed", "x_own_str"), ("medv_yb", "own_yb")),
}
CENTRAL = "rent_cellbed_joint"


def _demean(v: np.ndarray, w: np.ndarray, grp: np.ndarray) -> np.ndarray:
    _, gi = np.unique(grp, return_inverse=True)
    sw = np.bincount(gi, weights=w)
    if v.ndim == 1:
        return v - (np.bincount(gi, weights=w * v) / sw)[gi]
    return np.column_stack([v[:, j] - (np.bincount(gi, weights=w * v[:, j]) / sw)[gi] for j in range(v.shape[1])])


def oaxaca(A: dict[str, np.ndarray], ycol: str, wcol: str, blocks: tuple[str, ...], cells: tuple[str, str] | None,
           ci: np.ndarray, loc: np.ndarray, boot: Any) -> dict[str, Any]:
    """Pooled-slope Oaxaca-Blinder.  Slopes b on the composition shares X from a weighted
    regression with a suburb indicator and fixed effects, CZ for district medians (`cells` None)
    or CZ x cell for a district x cell panel of cell medians (the cell characteristic is then held
    fixed exactly, by comparing like cells); `housing_transport.wls_fe_boot` gives b and its
    whole-CZ bootstrap draws (with CZ x cell effects the data are demeaned within CZ x cell first;
    the cells are nested in CZs, so the CZ resampling is unchanged).  Per CZ the base gap (the
    gap of the weighted location means of y, or the cell-wise gap with CZ-pooled cell weights of
    `cell_gaps`) minus b'(gap in the location means of X, district level, weight `wcol`);
    CZ-weighted mean with the shared multiplicities, each draw with its own b."""
    import housing_transport as ht
    n_cz = boot.n_cz
    Xd = np.column_stack([A[b] for b in blocks])
    wd = A[wcol]
    if cells is None:
        y, X, w, cc, lc, grp = A[ycol], Xd, wd, ci, loc, None
    else:
        S, Nn = A[cells[0]], A[cells[1]]
        di, bi = np.nonzero(np.isfinite(S) & np.isfinite(Nn) & (Nn > 0) & (S > 0))
        y, X, w, cc, lc = np.log(S[di, bi]), Xd[di], Nn[di, bi], ci[di], loc[di]
        grp = cc * S.shape[1] + bi
    ok = np.isfinite(y) & np.isfinite(X).all(axis=1) & np.isfinite(w) & (w > 0)
    y, X, w, cc, lc = y[ok], X[ok], w[ok], cc[ok], lc[ok]
    Z = np.column_stack([(lc == 2).astype(float), X])
    if grp is not None:
        grp = grp[ok]
        y, Z = _demean(y, w, grp), _demean(Z, w, grp)
    reg = ht.wls_fe_boot(y, Z, w, cc, boot, {i: i for i in range(n_cz)})
    # location means of X (district level) and the base gap
    okd = np.isfinite(Xd).all(axis=1) & np.isfinite(wd) & (wd > 0)
    if cells is None:
        okd &= np.isfinite(A[ycol])
    k = Xd.shape[1]
    xbar = np.full((n_cz, 2, k), np.nan)
    ybar = np.full((n_cz, 2), np.nan)
    for li, lv in enumerate((1, 2)):
        m = okd & (loc == lv)
        sw = np.bincount(ci[m], weights=wd[m], minlength=n_cz)
        with np.errstate(invalid="ignore", divide="ignore"):
            for j in range(k):
                xbar[:, li, j] = np.bincount(ci[m], weights=wd[m] * Xd[m, j], minlength=n_cz) / sw
            if cells is None:
                ybar[:, li] = np.bincount(ci[m], weights=wd[m] * A[ycol][m], minlength=n_cz) / sw
    if cells is None:
        g = ybar[:, 1] - ybar[:, 0]
    else:
        L, N = location_cells(ci, loc, n_cz, A[cells[0]], A[cells[1]], "median")
        g = cell_gaps(L, N)["adj"]
    dx = xbar[:, 1, :] - xbar[:, 0, :]
    valid = np.isfinite(g) & np.isfinite(dx).all(axis=1) & (boot.w > 0)
    wc = np.where(valid, boot.w, 0.0)
    g0, dx0 = np.where(valid, g, 0.0), np.where(valid[:, None], dx, 0.0)
    bx = np.asarray(reg["beta"][1:])
    est = float((wc * (g0 - dx0 @ bx)).sum() / wc.sum())
    base = float((wc * g0).sum() / wc.sum())
    m = boot.counts
    den = m @ wc
    with np.errstate(invalid="ignore", divide="ignore"):
        base_d = (m @ (wc * g0)) / den
        comp_d = np.einsum("bk,bk->b", m @ (wc[:, None] * dx0), reg["draws"][:, 1:]) / den
    return dict(adj=boot.stat_of_draws(est, base_d - comp_d, int(valid.sum())),
                base=boot.stat_of_draws(base, base_d, int(valid.sum())),
                composition=boot.stat_of_draws(base - est, comp_d, int(valid.sum())),
                suburb_coef=dict(value=float(reg["beta"][0]), boot_se=float(reg["se_boot"][0]),
                                 se_cluster=float(reg["se_cluster"][0])),
                n_obs=int(reg["n"]), n_cz_regression=int(reg["n_cz"]), r2_within=reg["r2_within"],
                slopes=dict(zip([f"{b}[{i}]" for b in blocks for i in range(A[b].shape[1])], [float(x) for x in bx])),
                base_kind="raw gap" if cells is None else f"cell-wise gap ({cells[0]})")


def joint_block(A: dict[str, np.ndarray], ci: np.ndarray, loc: np.ndarray, boot: Any) -> dict[str, Any]:
    out = {}
    for key, (label, ycol, wcol, blocks, cells) in JOINT_SPECS.items():
        r = oaxaca(A, ycol, wcol, blocks, cells, ci, loc, boot)
        r["label"] = label
        out[key] = r
        LOG.info("  %-18s adj %.4f (%.4f)  base %.4f  suburb coef %.4f (%.4f)  n %d / %d CZs", key,
                 r["adj"]["value"], r["adj"]["boot_se"], r["base"]["value"], r["suburb_coef"]["value"],
                 r["suburb_coef"]["boot_se"], r["n_obs"], r["adj"]["n"])
    return out


def reference_block(A: dict[str, np.ndarray], ci: np.ndarray, loc: np.ndarray, boot: Any) -> dict[str, Any]:
    """Unadjusted renters' gaps: the cash-renter-weighted mean of district log median gross rent
    (B25031_001 = B25064) and the log ratio of pooled mean gross rent (B25065 / B25063_002)."""
    n_cz = boot.n_cz
    L, _ = location_cells(ci, loc, n_cz, np.exp(A["y_rent"])[:, None], A["cash"][:, None], "median")
    Lm, _ = location_cells(ci, loc, n_cz, A["agg_rent"][:, None], A["cash"][:, None], "mean")
    lev = np.exp(Lm[:, :, 0])
    return dict(median=boot.wmean(L[:, 1, 0] - L[:, 0, 0]),
                mean=boot.wmean(Lm[:, 1, 0] - Lm[:, 0, 0], lev[:, 0], lev[:, 1]))


# --------------------------------------------------------------------------
# (A) literature
# --------------------------------------------------------------------------

ALBOUY_LUE = dict(
    value=0.023, central_city=0.048, suburban=0.071, composition_central_city=-0.047, composition_suburban=0.036,
    published_version=dict(central_city=0.060, suburban=0.083, composition_central_city=-0.100,
                           composition_suburban=0.057),
    source=("D. Albouy and B. Lue, 'Driving to Opportunity: Local Wages, Commuting, and Sub-Metropolitan Quality of "
            "Life', draft of August 8, 2011 (AEA 2014 meetings, https://www.aeaweb.org/conference/2014/retrieve.php?pdfid=803), "
            "Table 1 Panel A col. 2 'housing-cost index' (2000 Census, 2,071 PUMAs; text p. 10-11: 'the housing-cost index is "
            "2 log points higher in suburban areas than in central cities'); published as Journal of Urban Economics 89 (2015) "
            "74-92 (NBER w19922); the project's literature memo reads 0.060 / 0.083 from the w19922 Table 1, the same +0.023."),
    method=("log gross rent and imputed rent (value x 7.85% + utilities), units acquired in the last 10 years, on PUMA "
            "indicators and controls for size, rooms, acreage, commercial use, kitchen and plumbing, type and age of building "
            "and persons per room, interacted with tenure; rent-control correction for New York and San Francisco; central "
            "city = OMB 1999 central cities, suburban = rest of the MSA; population-weighted national means of PUMA indices "
            "(not a within-metro contrast)"))
EMS = dict(note=("Edlund, Machado and Sviatschi (NBER w21729, rev. 2019): median price of 2-3-bedroom single-family homes "
                 "in the 27 largest US cities; by 2010 the 0-3-mile core about 40% above the 20-35-mile ring (1980: ring 50% "
                 "above core); cited from the project's literature memo, not re-verified here"))


# --------------------------------------------------------------------------
# (B) CE expenditure shares
# --------------------------------------------------------------------------

def _num(v: Any) -> float | None:
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def parse_ce_multi(path: Path) -> dict[str, Any]:
    """A CE 'mean-item-share-average-standard-error' workbook with a nested header (Tables 2010,
    1502, 1702): column paths (the header rows, merged cells filled within their parent span),
    consumer units (thousands) and, per item, the Mean / SE rows (first occurrence of a label)."""
    import openpyxl
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        wb = openpyxl.load_workbook(path, data_only=True)
    rows = [list(r) for r in wb.worksheets[0].iter_rows(values_only=True)]
    r0 = next(i for i, r in enumerate(rows) if str(r[0] or "").startswith("Number of consumer units"))
    ncol = max(len(r) for r in rows[:r0 + 1])
    head = [[(str(x).replace("\n", " ").strip() if x is not None else None) for x in (rows[i] + [None] * ncol)[:ncol]]
            for i in range(2, r0)]
    filled, start = [], []
    for i, h in enumerate(head):
        f, s = [None] * ncol, [None] * ncol
        for j in range(1, ncol):
            parent_same = i == 0 or (start[i - 1][j] == start[i - 1][j - 1] and head[i - 1][j] is None)
            if h[j] is not None:
                f[j], s[j] = h[j], j
            elif j > 1 and parent_same and f[j - 1] is not None:      # inside a merged cell
                f[j], s[j] = f[j - 1], s[j - 1]
        filled.append(f)
        start.append(s)
    paths = []
    for j in range(1, ncol):
        p = [filled[i][j] for i in range(len(head)) if filled[i][j] is not None]
        paths.append(" / ".join(dict.fromkeys(p)))
    k = ncol - 1
    num = lambda r: [_num(v) for v in (r + [None] * ncol)[1:1 + k]]
    out: dict[str, Any] = dict(title=str(rows[0][0]), columns=paths, n_cu_thousands=num(rows[r0]), items={}, chars={})
    cur = None
    for r in rows[r0 + 1:]:
        lab = str(r[0]).strip() if r[0] is not None else ""
        if not lab:
            continue
        vals = num(r)
        if lab in ("Mean", "SE", "Share", "CV(%)"):
            if cur is not None and lab not in out["items"][cur]:
                out["items"][cur][lab] = vals
        elif all(v is None for v in vals):
            cur = lab
            out["items"].setdefault(cur, {})
        else:
            out["chars"].setdefault(lab, vals)
            cur = None
    return out


def ce_groups(ce: dict[str, Any], groups: dict[str, list[str]]) -> dict[str, Any]:
    """Shares of average annual expenditures for groups of columns (a ratio of aggregates over the
    columns, consumer-unit weights): shelter + utilities (the central definition), shelter,
    housing.  SE by the delta method from the published SEs of the means, independent across
    columns and between item and total (an upper bound, as in housing_transport.py)."""
    cols = ce["columns"]
    it = lambda nm, st="Mean": np.array([np.nan if v is None else v for v in ce["items"][nm][st]], float)
    n = np.array([np.nan if v is None else v for v in ce["n_cu_thousands"]], float)
    Y, seY = it("Average annual expenditures"), it("Average annual expenditures", "SE")
    sh, seSh = it("Shelter"), it("Shelter", "SE")
    ut, seUt = it("Utilities, fuels, and public services"), it("Utilities, fuels, and public services", "SE")
    ho, seHo = it("Housing"), it("Housing", "SE")
    # children under 18 per CU; 'a/' (none to display, e.g. couples without children) counts as zero
    kids = np.array([0.0 if v is None else v for v in ce["chars"].get("Children under 18", [None] * len(cols))], float)
    defs = {"shelter_utilities": (sh + ut, np.sqrt(seSh ** 2 + seUt ** 2)), "shelter": (sh, seSh), "housing": (ho, seHo)}
    out = {}
    for g, names in groups.items():
        idx = [cols.index(c) for c in names]
        w = n[idx]
        Ysum, vY = float((w * Y[idx]).sum()), float((w ** 2 * seY[idx] ** 2).sum())
        r: dict[str, Any] = dict(columns=names, n_cu_thousands=float(w.sum()),
                                 expenditures=Ysum / w.sum(), children_under18_per_cu=float((w * kids[idx]).sum() / w.sum()))
        for dk, (M, seM) in defs.items():
            Ms, vM = float((w * M[idx]).sum()), float((w ** 2 * seM[idx] ** 2).sum())
            s = Ms / Ysum
            r[dk] = dict(value=s, se=s * math.sqrt(vM / Ms ** 2 + vY / Ysum ** 2))
        out[g] = r
    return out


EK_SHARES = dict(non_college_non_parent=0.34, non_college_parent=0.38, college_non_parent=0.33, college_parent=0.36,
                 source=("F. Eckert and T. Kleineberg, 'The Geography of Opportunity: Education, Work, and Intergenerational "
                         "Mobility Across US Counties', version of April 2024 (https://fpeckert.me/papers/ek_2024.pdf): eq. (3) "
                         "p. 8; Table 1 Panel A.1 p. 21; Online Appendix p. OA-3"),
                 definition=("CE 2010 interview microdata (fmli111x): shelter (sheltcq) over total expenditure (totexpcq), "
                             "average of household shares by education and presence of children, family types 1-4 with weekly "
                             "income >= $150; shelter only, no utilities; a mean of ratios"))


def ce_block() -> dict[str, Any]:
    paths = {k: RAW / fn for k, (fn, _) in CE_FILES.items()}
    for k, p in paths.items():
        if not p.exists():
            raise SystemExit(f"no {p.name}: run `housing_ek.py fetch` or save it by hand (see the docstring)")
    edu = parse_ce_multi(paths["education"])
    com = parse_ce_multi(paths["composition"])
    are = parse_ce_multi(paths["area"])
    c = com["columns"]
    find = lambda cols, *keys: [x for x in cols if all(kk in x for kk in keys)]
    groups_edu = {"all": find(edu["columns"], "All consumer units"),
                  "less_than_ba": [x for x in edu["columns"] if x.startswith("Less than college graduate") and x.endswith("Total")],
                  "ba_plus": [x for x in edu["columns"] if x.startswith("College graduate") and x.endswith("Total")]}
    parents = find(c, "Oldest child under 6") + find(c, "Oldest child 6 to 17") + find(c, "One parent")
    nonparents = (find(c, "Married couple only") + find(c, "Oldest child 18 or older") + find(c, "Other married couple")
                  + find(c, "Single person"))
    groups_com = {"all": find(c, "All consumer units"), "parents": parents, "non_parents": nonparents,
                  "couples_parents": find(c, "Oldest child under 6") + find(c, "Oldest child 6 to 17"),
                  "couples_non_parents": find(c, "Married couple only") + find(c, "Oldest child 18 or older")}
    a = are["columns"]
    groups_are = {"central_city": find(a, "Central City"), "other_urban": find(a, "Other Urban"),
                  "rural": find(a, "Rural"), "renters": find(a, "Renter"),
                  "owners": [x for x in a if x.startswith("Housing tenure / Homeowner") and x.endswith("Total")]}
    for gs in (groups_edu, groups_com, groups_are):
        for g, v in gs.items():
            if not v:
                raise SystemExit(f"CE column group {g!r} not found")
    tot_parents = sum(com["n_cu_thousands"][c.index(x)] for x in parents + nonparents)
    return dict(education=dict(title=edu["title"], groups=ce_groups(edu, groups_edu)),
                composition=dict(title=com["title"], groups=ce_groups(com, groups_com),
                                 check_partition_n_cu=tot_parents),
                area=dict(title=are["title"], groups=ce_groups(are, groups_are)),
                ek=EK_SHARES)


# --------------------------------------------------------------------------
# build, recommendation, output
# --------------------------------------------------------------------------

RANGE_KEYS = ("rent_joint", "rent_joint_rooms", "rent_cellyb_joint")
RANGE_CELLS = ("bed_median", "yb_median", "yb_mean", "str_mean")


def recommend(res: dict[str, Any]) -> dict[str, Any]:
    """Central rent gap: bedroom cells compared like with like, units in structure and year built
    by pooled slopes (`CENTRAL`).  The district-level joint adjustment was planned as the central
    estimate; its bedroom-only version under-adjusts against the bedroom cells (district slopes
    on bedroom shares mix size with location), so bedrooms are held fixed by cells.  Range: the
    95% bootstrap interval of the central estimate, extended (if needed) to cover every other
    renter adjustment (joint and one-characteristic cells) and the Albouy-Lue value."""
    c = res["joint"][CENTRAL]["adj"]
    variants = {k: res["joint"][k]["adj"]["value"] for k in RANGE_KEYS}
    variants.update({f"cells_{k}": res["cells"][k]["adj"]["value"] for k in RANGE_CELLS})
    variants["albouy_lue"] = ALBOUY_LUE["value"]
    ce = res["ce"]
    e, p = ce["education"]["groups"], ce["composition"]["groups"]
    return dict(rent_gap=dict(value=c["value"], se=c["boot_se"], ci95_lo=c["ci95_lo"], ci95_hi=c["ci95_hi"],
                              lo=min(c["ci95_lo"], *variants.values()), hi=max(c["ci95_hi"], *variants.values()),
                              variants_min=min(variants.values()), variants_max=max(variants.values()),
                              lo_from=min(variants, key=variants.get), hi_from=max(variants, key=variants.get),
                              n_cz=c["n"], variants=variants),
                share_all=e["all"]["shelter_utilities"],
                share_less_than_ba=e["less_than_ba"]["shelter_utilities"], share_ba_plus=e["ba_plus"]["shelter_utilities"],
                share_parents=p["parents"]["shelter_utilities"], share_non_parents=p["non_parents"]["shelter_utilities"],
                share_couples_parents=p["couples_parents"]["shelter_utilities"],
                share_couples_non_parents=p["couples_non_parents"]["shelter_utilities"])


def cmd_build(args: argparse.Namespace) -> int:
    import housing_transport as ht
    indir = Path(args.indir).resolve()
    if args.outdir is None and (args.B != B_DEFAULT or args.seed != SEED):
        raise SystemExit("non-default B or seed: pass --outdir so the tracked outputs are not overwritten")
    outdir = Path(args.outdir).resolve() if args.outdir else indir / "estimates" / "settings"
    outdir.mkdir(parents=True, exist_ok=True)
    t0 = dt.datetime.now()
    panel = load_panel(indir)
    part, g = ht.cz_table(panel, "locale")
    boot = ht.Boot(len(g), args.B, args.seed, g.pupils.to_numpy(float))
    cz_pos = {cz: i for i, cz in enumerate(g.czone.to_numpy())}
    ci = part.czone.map(cz_pos).to_numpy()
    if np.isnan(ci.astype(float)).any():
        raise SystemExit("district CZ not in the CZ table")
    ci = ci.astype(int)
    loc = part.loc_id.to_numpy(int)
    LOG.info("locale partition: %d CZs, %d districts", len(g), len(part))
    A = district_arrays(part)
    has = np.isfinite(A["y_rent"]) & np.isfinite(A["med_bed"]).any(axis=1)
    pu = part.pupils.fillna(0).to_numpy(float)
    res: dict[str, Any] = dict(coverage=dict(n_districts=int(len(part)), share_districts_rent_tables=float(has.mean()),
                                             share_pupils_rent_tables=float(pu[has].sum() / pu.sum())))
    Lr, _ = location_cells(ci, loc, boot.n_cz, _c(part, "acsh_rent")[:, None], _c(part, "acsh_occ")[:, None], "mean")
    for li, nm in ((0, "renter_share_city"), (1, "renter_share_suburb")):
        x = np.exp(Lr[:, li, 0])
        m = np.isfinite(x) & (boot.w > 0)
        res["coverage"][nm] = float(np.average(x[m], weights=boot.w[m]))
    LOG.info("(A) reference gaps")
    res["reference"] = reference_block(A, ci, loc, boot)
    LOG.info("(A) cell-wise gaps")
    res["cells"] = cell_block(A, ci, loc, boot)
    LOG.info("(A) joint adjustment")
    res["joint"] = joint_block(A, ci, loc, boot)
    res["literature"] = dict(albouy_lue=ALBOUY_LUE, ems=EMS)
    LOG.info("(B) CE shares")
    res["ce"] = ce_block()
    res["recommended"] = recommend(res)
    # reproduction: housing_costs.json's renter-weighted district median gap (B25064, renter weights)
    hcj = indir / "estimates" / "settings" / "housing_costs.json"
    if hcj.exists():
        s = json.loads(hcj.read_text())["partitions"]["locale"]["statistics"]["ln_h_rent_tw"]
        res["reproduction"] = dict(housing_costs_ln_h_rent_tw=s["value"], se=s["boot_se"])
    meta = dict(generated=t0.isoformat(timespec="seconds"), script="data/spatial/housing_ek.py", year=YEAR, B=args.B,
                seed=args.seed, n_cz=int(len(g)), n_districts=int(len(part)),
                rng="numpy default_rng (PCG64) via district_bootstrap.draw_counts; one (B x n_CZ) multiplicity matrix "
                    "shared by every statistic; resampling unit = whole CZ; CZ weights = partitioned pupils")
    (outdir / "housing_ek.json").write_text(json.dumps(ht.clean({"meta": meta, **res}), indent=1))
    (outdir / "housing_ek.md").write_text(write_md(res, meta))
    (outdir / "housing_ek_targets.toml").write_text(toml_text(res, meta))
    LOG.info("wrote housing_ek.{md,json} and housing_ek_targets.toml to %s", outdir)
    return 0


def fse(v: Any, se: Any, d: int = 3) -> str:
    import housing_transport as ht
    return ht.fse(v, se, d)


SHARE_LABELS = {
    "share_all": ("housing_share", "all consumer units (Table 2010 'All consumer units')"),
    "share_less_than_ba": ("housing_share_by_type.less_than_ba", "highest education of any member below a bachelor's (Table 2010)"),
    "share_ba_plus": ("housing_share_by_type.ba_plus", "highest education of any member a bachelor's or more (Table 2010)"),
    "share_parents": ("housing_share_by_type.parents", "married couples with oldest child under 18 and one-parent CUs (Table 1502)"),
    "share_non_parents": ("housing_share_by_type.non_parents", "all other CUs (Table 1502)"),
    "share_couples_parents": ("housing_share_by_type.couples_parents", "married couples with oldest child under 18 (Table 1502)"),
    "share_couples_non_parents": ("housing_share_by_type.couples_non_parents",
                                  "married couples only, or with oldest child 18 or older (Table 1502)"),
}


def toml_text(res: dict[str, Any], meta: dict[str, Any]) -> str:
    import housing_transport as ht
    rec, j, cl = res["recommended"], res["joint"], res["cells"]
    rg = rec["rent_gap"]
    L = ["# housing_ek_targets.toml -- inputs for the Eckert-Kleineberg-style housing sector (julia/spatial_model/calibration/spatial_housing_plan.md, step 3).",
         f"# Generated {meta['generated']} by data/spatial/housing_ek.py; see housing_ek.md for definitions, sources and caveats.",
         f"# value / se: estimate and whole-CZ bootstrap SE (B = {meta['B']}, seed {meta['seed']}) or CE sampling SE (upper bound);",
         "# lo / hi: range for sensitivity runs. Log gaps: suburb (NCES locale 21-23) minus city (11-13) within CZs,",
         f"# CZ weights = partitioned pupils ({meta['n_cz']} CZs). Shares: (shelter + utilities) / expenditures, ratio of aggregates.",
         ""]
    ht.toml_section(L, "meta", dict(generated=meta["generated"], script=meta["script"], year=meta["year"], B=meta["B"],
                                    seed=meta["seed"], n_cz=meta["n_cz"]))
    ht.toml_section(L, "rent_gap", dict(
        value=rg["value"], se=rg["se"], lo=rg["lo"], hi=rg["hi"], ci95_lo=rg["ci95_lo"], ci95_hi=rg["ci95_hi"], n_cz=rg["n_cz"],
        use="benchmark log(R_suburb / R_city): price per unit of housing services, renters",
        definition=("ACS 2014-18 school districts, renters paying cash rent: gross-rent gap within bedroom cells (B25031 district "
                    "medians, CZ-pooled bedroom weights) minus pooled slopes x gap in the renter stock's units-in-structure and "
                    "year-built shares (CZ x bedroom fixed effects)"),
        variants_min=rg["variants_min"], variants_max=rg["variants_max"],
        note=("lo / hi = 95% bootstrap interval, covering every other adjustment and Albouy-Lue; within bedroom cells the "
              "gap rises with unit size, so the lower half of the range is the more likely constant-quality value")))
    ref = res["reference"]["median"]
    ht.toml_section(L, "rent_gap.unadjusted", dict(value=ref["value"], se=ref["boot_se"],
                                                   label="renters' log median gross rent, cash-renter-weighted district medians"))
    for k in ("rent_joint", "rent_joint_rooms", "rent_cellyb_joint", "own_joint", "own_cellyb_joint"):
        ht.toml_section(L, f"rent_gap.variants.{k}", dict(value=j[k]["adj"]["value"], se=j[k]["adj"]["boot_se"], label=j[k]["label"]))
    for k in RANGE_CELLS:
        ht.toml_section(L, f"rent_gap.variants.cells_{k}", dict(value=cl[k]["adj"]["value"], se=cl[k]["adj"]["boot_se"],
                                                                 label=cl[k]["label"]))
    al = ALBOUY_LUE
    ht.toml_section(L, "rent_gap.literature.albouy_lue", dict(value=al["value"], central_city=al["central_city"],
                                                              suburban=al["suburban"], source=al["source"]))
    for k, (name, lab) in SHARE_LABELS.items():
        s = rec[k]
        ht.toml_section(L, name, dict(value=s["value"], se=s["se"], label=lab, source="BLS CE 2018"))
    area = res["ce"]["area"]["groups"]
    ht.toml_section(L, "housing_share_validation.type_of_area", dict(
        central_city=area["central_city"]["shelter_utilities"]["value"], other_urban=area["other_urban"]["shelter_utilities"]["value"],
        rural=area["rural"]["shelter_utilities"]["value"], renters=area["renters"]["shelter_utilities"]["value"],
        homeowners=area["owners"]["shelter_utilities"]["value"], source="BLS CE 2018 Table 1702 (CE urban classification)"))
    ek = res["ce"]["ek"]
    ht.toml_section(L, "housing_share_reference.eckert_kleineberg", {k: ek[k] for k in (
        "non_college_non_parent", "non_college_parent", "college_non_parent", "college_parent", "definition", "source")})
    return "\n".join(L) + "\n"


def write_md(res: dict[str, Any], meta: dict[str, Any]) -> str:
    import housing_transport as ht
    f = ht.fmt
    rec, j, cl, ref, cv = res["recommended"], res["joint"], res["cells"], res["reference"], res["coverage"]
    rg, ce, al = rec["rent_gap"], res["ce"], ALBOUY_LUE
    cj = j[CENTRAL]
    S = lambda st: fse(st["value"], st["boot_se"])                                     # noqa: E731
    L: list[str] = []
    a = L.append
    a("# Housing sector inputs: quality-adjusted suburb-city rent gap and expenditure shares\n")
    a(f"Generated {meta['generated']} by `housing_ek.py`. ACS 5-year 2014-18 school-district tables (dollars of 2018), locale "
      f"partition of `district_bootstrap.py` (city = NCES locale 11-13, suburb = 21-23; {meta['n_cz']} CZs, {meta['n_districts']} "
      f"districts), CZ weights = partitioned pupils, whole-CZ bootstrap (B = {meta['B']}, seed {meta['seed']}; the draws of "
      "`housing_costs.py`). CE = BLS Consumer Expenditure Survey 2018. Log gaps are suburb minus city, SE in parentheses.\n")
    a("## Summary\n")
    a(f"- **log(R_suburb / R_city) = {S(cj['adj'])}**, range {f(rg['lo'])}-{f(rg['hi'])} (95% interval; the other "
      f"adjustments and the literature lie at {f(rg['variants_min'])}-{f(rg['variants_max'])}). Renters' gross rent within bedroom cells "
      f"({S(cj['base'])}), further adjusted for units in structure and year built by pooled slopes. Unadjusted renters' gap "
      f"{S(ref['median'])}. Against the all-tenure housing-COST gap, 0.114 (0.017) (`housing_costs.md`), about "
      f"{100 * cj['adj']['value'] / 0.1137:.0f}% of the spending gap is price if the renters' price gap holds for all housing; "
      "the rest is quantity and quality.")
    bg = cl["bed_median"]["cell_gap"]
    a("- **Size gradient.** Within bedroom cells the gap is " + " / ".join(
        f"{f(bg[k]['value'])}" for k in BED if k in bg) + " for " + " / ".join(k for k in BED if k in bg) +
      " bedrooms (studios are few in the suburbs); from one bedroom up the gap rises with size. Same-size suburban units "
      "are likely larger and on bigger lots, so small units, the closest to a "
      "constant-quality comparison, point to the lower half of the range.")
    a(f"- **Literature.** Albouy-Lue housing-cost index (rents and imputed rents, structure and lot controls): suburbs "
      f"+{al['value']:.3f} over central cities (2000 Census, national means of PUMA indices, not within metros).")
    a(f"- **Owners (cross-check).** Log median value gap {S(j['own_joint']['base'])} raw; {S(j['own_cellyb_joint']['adj'])} "
      f"within year-built cells with bedroom and structure slopes, {S(j['own_joint']['adj'])} with district slopes only.")
    a(f"- **Shares.** All {fse(rec['share_all']['value'], rec['share_all']['se'])}; below a bachelor's "
      f"{fse(rec['share_less_than_ba']['value'], rec['share_less_than_ba']['se'])}, bachelor's or more "
      f"{fse(rec['share_ba_plus']['value'], rec['share_ba_plus']['se'])}; parents {fse(rec['share_parents']['value'], rec['share_parents']['se'])}, "
      f"others {fse(rec['share_non_parents']['value'], rec['share_non_parents']['se'])}. The published tables do not cross "
      "education with parenthood.\n")
    a("## (A) Rent gap holding unit characteristics fixed (renters paying cash rent)\n")
    a("**One characteristic, cells.** Cell gaps (cash-renter-weighted district log medians, or log of summed aggregate rent over "
      "cash renters) weighted by the CZ-pooled renter distribution (`adj`), by the city or suburb distribution, or by each "
      "location's own (`raw`); `comp` = raw - adj; last column: renter units in cells observed in both locations.\n")
    a("| cells | adj | adj, city wts | adj, suburb wts | raw | comp | coverage |")
    a("|---|---|---|---|---|---|---|")
    for k in RANGE_CELLS:
        c = cl[k]
        a(f"| {c['label']} | {S(c['adj'])} | {f(c['adj_city']['value'])} | {f(c['adj_suburb']['value'])} | "
          f"{f(c['raw']['value'])} | {S(c['composition'])} | {100 * c['coverage']:.0f}% |")
    a("")
    a("**Joint.** Pooled-slope Oaxaca-Blinder: slopes on the district renter-stock shares (bedrooms 0/1/3/4/5+, units in "
      "structure 1 detached / 1 attached / 2-4 / 20-49 / 50+ / mobile-other, year built in 9 classes; references 2 bedrooms, 5-19 "
      "units, 1970-79) from a cash-renter-weighted regression with a suburb indicator and CZ (or CZ x cell) fixed effects; per CZ, "
      "base gap minus slopes x composition gap. `coef` = the regression's suburb coefficient (renter weights, not pupil weights).\n")
    a("| specification | adjusted | base | comp | coef |")
    a("|---|---|---|---|---|")
    for k in ("rent_cellbed_joint", "rent_cellyb_joint", "rent_joint", "rent_joint_rooms", "rent_bed"):
        c = j[k]
        tag = " **(central)**" if k == CENTRAL else (" (diagnostic)" if k == "rent_bed" else "")
        a(f"| {c['label']}{tag} | {S(c['adj'])} | {f(c['base']['value'])} | {S(c['composition'])} | "
          f"{fse(c['suburb_coef']['value'], c['suburb_coef']['boot_se'])} |")
    a("")
    cb, cy, cs = cl["bed_median"], cl["yb_median"], cl["str_mean"]
    sh = lambda c, side, keys: sum(c[side][k] or 0 for k in keys)                     # noqa: E731
    a(f"Unadjusted: district medians {S(ref['median'])} (`housing_costs.md`, renter weights "
      f"{f(res.get('reproduction', {}).get('housing_costs_ln_h_rent_tw'))}); pooled mean gross rent {S(ref['mean'])} "
      f"(${f(ref['mean']['level_1'], 0)} city, ${f(ref['mean']['level_2'], 0)} suburb). Renter stock, city / suburb (CZ-weighted): "
      f"3+ bedrooms {sh(cb, 'share_city', BED[3:]):.2f} / {sh(cb, 'share_suburb', BED[3:]):.2f}; one-unit structures "
      f"{cs['share_city']['1 unit']:.2f} / {cs['share_suburb']['1 unit']:.2f}; built 1990 or later {sh(cy, 'share_city', YB[:4]):.2f} / "
      f"{sh(cy, 'share_suburb', YB[:4]):.2f}.\n")
    a(f"**Choice.** The district-level joint adjustment was planned as the central estimate. Its bedroom-only version gives "
      f"{f(j['rent_bed']['adj']['value'])} against {f(cb['adj']['value'])} within bedroom cells: slopes on district bedroom shares "
      "mix unit size with location (districts with large rentals are cheaper places), so bedrooms are held fixed by cells and "
      f"only structure and age use slopes. Point estimates of the other adjustments: {f(rg['variants_min'])} ({rg['lo_from']}) to "
      f"{f(rg['variants_max'])} ({rg['hi_from']}); the range is the 95% interval [{f(rg['ci95_lo'])}, {f(rg['ci95_hi'])}] "
      "extended to cover them.\n")
    a("Owners: value is a capitalized price and equals the rent gap only with equal price-rent ratios. Cells: by year built "
      f"{S(cl['own_yb_median']['adj'])} (medians), {S(cl['own_yb_mean']['adj'])} (aggregates); by units in structure "
      f"{S(cl['own_str_mean']['adj'])}. Joint with rooms {S(j['own_joint_rooms']['adj'])}.\n")
    a("## (B) Housing expenditure shares, CE 2018\n")
    a("(Shelter + utilities, fuels and public services) / average annual expenditures, ratio of aggregates over consumer units "
      "(CUs); SE from the published SEs, independent errors (an upper bound).\n")
    a("| group | CUs (000) | children < 18 per CU | shelter + utilities | shelter | housing | table |")
    a("|---|---|---|---|---|---|---|")
    rows = [("all consumer units", ce["education"]["groups"]["all"], "2010"),
            ("highest education of any member below a bachelor's", ce["education"]["groups"]["less_than_ba"], "2010"),
            ("bachelor's or more", ce["education"]["groups"]["ba_plus"], "2010"),
            ("parents: married couple with oldest child < 18, one parent", ce["composition"]["groups"]["parents"], "1502"),
            ("others: other married couples, single and other CUs", ce["composition"]["groups"]["non_parents"], "1502"),
            ("married couples with oldest child < 18", ce["composition"]["groups"]["couples_parents"], "1502"),
            ("married couples only or oldest child 18+", ce["composition"]["groups"]["couples_non_parents"], "1502"),
            ("central city", ce["area"]["groups"]["central_city"], "1702"),
            ("other urban", ce["area"]["groups"]["other_urban"], "1702"),
            ("rural", ce["area"]["groups"]["rural"], "1702"),
            ("renters", ce["area"]["groups"]["renters"], "1702"),
            ("homeowners", ce["area"]["groups"]["owners"], "1702")]
    for lab, gr, src in rows:
        a(f"| {lab} | {gr['n_cu_thousands']:,.0f} | {f(gr['children_under18_per_cu'], 2)} | "
          f"{fse(gr['shelter_utilities']['value'], gr['shelter_utilities']['se'])} | {f(gr['shelter']['value'])} | "
          f"{f(gr['housing']['value'])} | {src} |")
    a("")
    ek = ce["ek"]
    a(f"Eckert-Kleineberg (Table 1, Panel A.1): non-college / college {ek['non_college_non_parent']} / {ek['college_non_parent']} "
      f"for non-parents, {ek['non_college_parent']} / {ek['college_parent']} for parents; CE 2010 interview microdata, shelter only, "
      "mean of household ratios, married couples, so their levels are not comparable with the aggregates above. Crossing "
      "education with parenthood needs the CE interview microdata (FMLI files), not used here.\n")
    a("## Caveats\n")
    a("- **Not a full hedonic price.** Bedrooms, structure type and building age are held fixed; floor area, lot size, "
      "condition, unit amenities and tenure length are not. Suburban rentals are likely larger and better on these margins, so "
      "the adjusted gap more likely overstates than understates the price per unit of housing services. Neighbourhood quality "
      "(schools, safety, access) is deliberately not held fixed: in the model it is part of what the location price R buys.")
    a("- **District medians.** Locations average district log medians; the structure and age slopes come from variation "
      "across districts within CZs (ecological), and year-built and structure cells scale renter counts by the district "
      "cash-rent share. Aggregate-rent tables (B25066, B25112, B25080, B25108) are unpublished (null) for many districts, so "
      "the aggregate-based cells cover a selected subset. Rent control lowers measured rents in New York and San Francisco and "
      "raises the gap there.")
    a(f"- **Renters only.** Renters occupy {100 * cv['renter_share_city']:.0f}% of city and {100 * cv['renter_share_suburb']:.0f}% "
      "of suburban occupied units (CZ-weighted); the owner value gaps run higher and are noisier. Pupil weights make the "
      "large CZs dominate, as in every locale-partition estimate.")
    a("- **CE.** Education is the highest of any member (Table 2010), not the reference person's; 'others' include some "
      "children in 'other married couple' and 'single person and other' CUs (see children per CU); the type-of-area table "
      "uses the CE's urban classification, not the locale partition.")
    a(f"\nSources: ACS 2014-18 tables B25031, B25042, B25063, B25065, B25066, B25068, B25111, B25112, B25032, B25036, B25022, "
      "B25077, B25107, B25108, B25080 (Census API); BLS CE 2018 Tables 2010, 1502, 1702 "
      f"(<{CE_BASE}.htm>); {al['source'].rstrip('.')}; {ek['source']}.")
    return "\n".join(L) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    pf = sub.add_parser("fetch", help="download and cache the inputs under raw/housing_ek/")
    pf.add_argument("--refresh", action="store_true")
    pf.add_argument("--workers", type=int, default=1, help="concurrent API requests (default serial)")
    pb = sub.add_parser("build", help="compute (A) and (B) and write the report, JSON and TOML")
    pb.add_argument("--indir", default=str(HERE))
    pb.add_argument("--outdir", default=None, help="default: <indir>/estimates/settings")
    pb.add_argument("--B", type=int, default=B_DEFAULT)
    pb.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s  %(levelname)-7s %(message)s", datefmt="%H:%M:%S")
    logging.getLogger("data_estimate").setLevel(logging.WARNING)
    return cmd_fetch(args) if args.cmd == "fetch" else cmd_build(args)


if __name__ == "__main__":
    raise SystemExit(main())
