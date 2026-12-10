#!/usr/bin/env python3
"""vet_range.py - automatic vetting of one finished kbonus range.  Maintained by Mikromatrix.

    python vet_range.py results\\hunt-<start>-<end>.csv [--offline] [--no-gaia] [--top N]

Writes next to the input csv:  vet-<start>-<end>.md, vet-<start>-<end>.csv, vet-<start>-<end>.json

Checks (all read-only, nothing in the hunt csv is changed):
  * candidate selection exactly like hunt.py (fail empty and model score >= 4), for the real light curves and
    for the inverted-flux control
  * "same period in N other stars" (period within 0.05%), with the number expected by chance and whether any
    partner also has the same phase (same transit times = instrumental systematic)
  * NASA Exoplanet Archive (TAP): KOI cumulative table (incl. CONFIRMED / FALSE POSITIVE) and DR25 TCEs,
    within 600" at the same period or a simple harmonic
  * Kepler Eclipsing Binary Catalog (Kirk+2016, VizieR J/AJ/151/68), if reachable
  * Gaia DR3: parallax, G, BP-RP -> rough M-dwarf radius -> implied companion radius from the depth;
    neighbours within 8" (Kepler pixels are 4")
  * one verdict per candidate, plus a table of candidate filter rules (real vs control survivors)
Every network step has a timeout and falls back to a cache under <data>/vet-cache, or is skipped and reported.
Only numpy and astropy are needed (both already in the kbonus venv).
"""
import argparse
import csv
import io
import json
import math
import os
import re
import socket
import sys
import time
import urllib.parse
import urllib.request

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("NEB_KBONUS_DATA", os.path.join(HERE, "data"))
CACHE = os.path.join(DATA, "vet-cache")
UA = {"user-agent": "neb-kbonus-vet"}
TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
VIZIER = ["https://vizier.cds.unistra.fr/viz-bin/asu-tsv", "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"]
MSTARS_URL = "https://archive.stsci.edu/hlsps/kbonus-bkg/catalogs/hlsp_kbonus-bkg_kepler_kepler_mstars-catalog_kepler_v1.0_cat.fits"
SCORE_MIN = 4
HARM = (1.0, 2.0, 0.5, 3.0, 1 / 3, 1.5, 2 / 3)
NOTES = []          # what was skipped / failed, goes into the report


def note(msg):
    NOTES.append(msg)
    print("note:", msg, flush=True)


def fnum(x, default=float("nan")):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def finite(x):
    return isinstance(x, float) and x == x and abs(x) != float("inf")


def http(url, data=None, timeout=60):
    req = urllib.request.Request(url, data=data, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", "replace")


def cached_text(name, fetch, offline, max_age_days=30):
    """text from CACHE/name; refreshed with fetch() when older than max_age_days (unless offline)"""
    path = os.path.join(CACHE, name)
    fresh = os.path.exists(path) and (time.time() - os.path.getmtime(path)) < max_age_days * 86400
    if not offline and not fresh:
        try:
            txt = fetch()
            if txt and len(txt) > 100:
                os.makedirs(CACHE, exist_ok=True)
                with open(path + ".part", "w", encoding="utf-8") as f:
                    f.write(txt)
                os.replace(path + ".part", path)
                return txt, "online"
        except Exception as e:  # noqa: BLE001
            note("%s: download failed (%s)%s" % (name, str(e)[:80], ", using cache" if os.path.exists(path) else ""))
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            return f.read(), "cache"
    return None, "unavailable"


def tap_csv(query, timeout=180):
    body = urllib.parse.urlencode({"query": query, "format": "csv"}).encode()
    return http(TAP, body, timeout)


def sep_arcsec(ra, de, ra2, de2):
    return 3600 * np.hypot((ra2 - ra) * np.cos(np.radians(de)), de2 - de)


def harmonic(P, p):
    if not (p > 0):
        return None
    for h in HARM:
        if abs(P / p - h) < 0.002 * h:
            return h
    return None


# ------------------------------------------------------------------------------------------------------- catalogs
def load_positions(offline):
    path = os.path.join(DATA, "mstars-cat.fits")
    if not os.path.exists(path):
        if offline:
            note("mstars-cat.fits missing: no positions, catalog cross-match skipped")
            return {}
        try:
            os.makedirs(DATA, exist_ok=True)
            with urllib.request.urlopen(urllib.request.Request(MSTARS_URL, headers=UA), timeout=300) as r, \
                    open(path + ".part", "wb") as f:
                f.write(r.read())
            os.replace(path + ".part", path)
        except Exception as e:  # noqa: BLE001
            note("mstars-cat.fits download failed (%s): no positions" % str(e)[:80])
            return {}
    from astropy.io import fits
    d = fits.open(path)[1].data
    out = {}
    for fn, ra, de, g in zip(np.array(d["fname"]).astype(str), d["ra"], d["dec"], np.array(d["gaia_designation"]).astype(str)):
        gid = g.strip().split()[-1] if g.strip() else ""
        out[fn.strip()] = (float(ra), float(de), gid)
    return out


def read_table(txt):
    if not txt:
        return []
    return list(csv.DictReader(io.StringIO(txt)))


def load_koi(offline):
    q = ("select kepid,kepoi_name,kepler_name,koi_disposition,koi_period,koi_time0bk,koi_depth,koi_prad,ra,dec "
         "from cumulative")
    txt, src = cached_text("koi-cumulative.csv", lambda: tap_csv(q), offline)
    rows = read_table(txt)
    if not rows:  # fall back to the table hunt.py already downloaded
        p = os.path.join(DATA, "koi-cumulative-radec.csv")
        if os.path.exists(p):
            rows, src = list(csv.DictReader(open(p, encoding="utf-8"))), "hunt cache (no confirmed names)"
    return [r for r in rows if fnum(r.get("koi_period")) > 0], src


def load_tce(offline):
    q = "select kepid,tce_plnt_num,tce_period,tce_time0bk,tce_depth,ra,dec from q1_q17_dr25_tce"
    txt, src = cached_text("tce-dr25.csv", lambda: tap_csv(q), offline)
    return [r for r in read_table(txt) if fnum(r.get("tce_period")) > 0], src


def parse_vizier_tsv(txt):
    rows, hdr = [], None
    for line in txt.splitlines():
        if line.startswith("#"):
            hdr = None
            continue
        if not line.strip():
            continue
        parts = [p.strip() for p in line.split("\t")]
        if hdr is None:
            if "KIC" in parts and "Per" in parts:
                hdr = parts
            continue
        if len(parts) != len(hdr) or set("".join(parts)) <= set("-"):
            continue
        r = dict(zip(hdr, parts))
        P = fnum(r.get("Per"))
        if P > 0:
            rows.append({"kic": r.get("KIC", ""), "period": P, "ra": fnum(r.get("RAJ2000")), "dec": fnum(r.get("DEJ2000"))})
    return rows


def load_eb(offline):
    """Kepler EB catalog rows {kic, period, ra, dec} from VizieR J/AJ/151/68 (any table with KIC, Per and coordinates)"""
    def fetch():
        last = None
        for base in VIZIER:
            try:
                url = base + "?-source=J/AJ/151/68&-out.max=unlimited&-out=KIC&-out=Per&-out=RAJ2000&-out=DEJ2000"
                txt = http(url, timeout=90)
                if parse_vizier_tsv(txt):
                    return txt
                last = "VizieR returned no catalog rows"
            except Exception as e:  # noqa: BLE001
                last = str(e)[:60]
        raise RuntimeError(last or "no VizieR mirror answered")
    txt, src = cached_text("kepler-eb.tsv", fetch, offline, max_age_days=365)
    rows = parse_vizier_tsv(txt) if txt else []
    # the main catalog table has no coordinates: take them from the Kepler stellar table (NASA Exoplanet Archive)
    need = sorted({r["kic"].lstrip("0") for r in rows if not finite(r["ra"])})
    if need:
        def fetch_coords():
            parts = []
            for i in range(0, len(need), 300):
                q = "select distinct kepid,ra,dec from keplerstellar where kepid in (%s)" % ",".join(need[i:i + 300])
                t = tap_csv(q).strip().splitlines()
                parts += t if not parts else t[1:]
            return "\n".join(parts) + "\n"
        ctxt, _ = cached_text("kepler-eb-coords.csv", fetch_coords, offline, max_age_days=365)
        co = {c["kepid"]: (fnum(c["ra"]), fnum(c["dec"])) for c in read_table(ctxt)}
        for r in rows:
            if not finite(r["ra"]) and r["kic"].lstrip("0") in co:
                r["ra"], r["dec"] = co[r["kic"].lstrip("0")]
        rows = [r for r in rows if finite(r["ra"])]
        if not rows:
            note("Kepler EB catalog loaded but no coordinates could be found")
    return rows, (src if rows else "unavailable")


def gaia_query(q, timeout):
    body = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}).encode()
    return read_table(http(GAIA_TAP, body, timeout=timeout))


def gaia_params(gids, offline, budget_s):
    if offline or not gids:
        return {}, "skipped"
    q = ("select source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_over_error,ruwe from gaiadr3.gaia_source "
         "where source_id in (%s)" % ",".join(gids))
    try:
        return {r["source_id"]: r for r in gaia_query(q, min(240, budget_s))}, "online"
    except Exception as e:  # noqa: BLE001
        note("Gaia DR3 query failed (%s): no radii" % str(e)[:80])
        return {}, "failed"


def gaia_neighbours(ra, de, gid, timeout):
    q = ("select source_id,phot_g_mean_mag,DISTANCE(POINT(%f,%f),POINT(ra,dec))*3600 as sep from gaiadr3.gaia_source "
         "where 1=CONTAINS(POINT(ra,dec),CIRCLE(%f,%f,%f))" % (ra, de, ra, de, 8.0 / 3600))
    return [r for r in gaia_query(q, timeout) if r["source_id"] != gid]


# main-sequence M_G -> radius (Pecaut & Mamajek 2013 table, K5..M6), interpolated; only a rough guide (no extinction)
MG_TAB = np.array([7.0, 7.4, 8.0, 8.6, 9.2, 10.0, 11.0, 12.4, 13.5])
R_TAB = np.array([0.68, 0.63, 0.59, 0.50, 0.44, 0.39, 0.26, 0.20, 0.15])


def stellar_radius(g):
    G, plx, poe = fnum(g.get("phot_g_mean_mag")), fnum(g.get("parallax")), fnum(g.get("parallax_over_error"))
    if plx > 0 and poe >= 3:
        MG = G + 5 * math.log10(plx / 100.0)
        return float(np.interp(MG, MG_TAB, R_TAB)), "M_G=%.1f" % MG
    return 0.45, "no good parallax, R*=0.45 assumed"


# ----------------------------------------------------------------------------------------------------------- core
def survivors(rows, tag):
    return [r for r in rows if fnum(r.get(tag + "_period")) > 0 and (r.get(tag + "_fail") or "") == ""
            and fnum(r.get(tag + "_score"), -99) >= SCORE_MIN]


def pile_info(rows, tag):
    """per survivor: (n same period, n same period AND phase, n expected by chance, aligned sources)"""
    ok = [r for r in rows if fnum(r.get(tag + "_period")) > 0]
    P = np.array([fnum(r[tag + "_period"]) for r in ok])
    T = np.array([fnum(r[tag + "_t0"]) for r in ok])
    src = np.array([r["source"] for r in ok])
    out = {}
    for r in survivors(rows, tag):
        p, t0, d = fnum(r[tag + "_period"]), fnum(r[tag + "_t0"]), fnum(r[tag + "_dur_h"]) / 24
        m = (np.abs(P / p - 1) < 0.0005) & (src != r["source"])
        dph = np.abs(((T[m] - t0) / p + 0.5) % 1 - 0.5) * p
        dens = ((P > p * 0.9) & (P < p * 1.1)).sum() / (0.2 * p)          # periods per day near p
        out[r["source"]] = (int(m.sum()), int((dph < d).sum()), dens * 2 * 0.0005 * p, list(src[m][dph < d]))
    return out


RULES = [
    ("baseline (hunt.py: PASS + score>=4)", lambda x: True),
    ("drop phase-aligned shared period", lambda x: x["aligned"] == 0),
    ("drop any shared period (N>=1)", lambda x: x["pile"] == 0),
    ("drop shared period N>=2", lambda x: x["pile"] < 2),
    ("drop shared period N>=3", lambda x: x["pile"] < 3),
    ("depth <= 30000 ppm", lambda x: x["depth"] <= 30000),
    ("depth <= 10000 ppm", lambda x: x["depth"] <= 10000),
    ("MES >= 7.5", lambda x: x["mes"] >= 7.5),
    ("MES >= 8", lambda x: x["mes"] >= 8),
    ("MES >= 9", lambda x: x["mes"] >= 9),
    ("odd/even < 1.5 sigma", lambda x: x["oe"] < 1.5),
    ("|secondary| < 2 sigma", lambda x: abs(x["sec"]) < 2),
    ("season ratio < 3 (or n/a)", lambda x: not (x["sr"] >= 3)),
    ("score >= 8", lambda x: x["score"] >= 8),
    ("score >= 10", lambda x: x["score"] >= 10),
    ("n transits >= 20", lambda x: x["n"] >= 20),
    ("combo A: no aligned pile + depth<=30000 + |sec|<2 + odd/even<1.5",
     lambda x: x["aligned"] == 0 and x["depth"] <= 30000 and abs(x["sec"]) < 2 and x["oe"] < 1.5),
    ("combo B: A + MES>=8", lambda x: x["aligned"] == 0 and x["depth"] <= 30000 and abs(x["sec"]) < 2 and x["oe"] < 1.5 and x["mes"] >= 8),
    ("combo C: A + season ratio<3 + score>=8",
     lambda x: x["aligned"] == 0 and x["depth"] <= 30000 and abs(x["sec"]) < 2 and x["oe"] < 1.5 and not (x["sr"] >= 3) and x["score"] >= 8),
    ("combo D: MES>=9 + depth<=30000", lambda x: x["mes"] >= 9 and x["depth"] <= 30000),
    ("combo E: MES>=7.5 + |sec|<2", lambda x: x["mes"] >= 7.5 and abs(x["sec"]) < 2),
    ("combo F: E + no aligned pile + depth<=30000", lambda x: x["mes"] >= 7.5 and abs(x["sec"]) < 2 and x["aligned"] == 0 and x["depth"] <= 30000),
    ("combo G: F + season ratio<3", lambda x: x["mes"] >= 7.5 and abs(x["sec"]) < 2 and x["aligned"] == 0 and x["depth"] <= 30000 and not (x["sr"] >= 3)),
]


def feats(r, tag, piles):
    pl = piles.get(r["source"], (0, 0, 0, []))
    return {"pile": pl[0], "aligned": pl[1], "depth": fnum(r[tag + "_depth_ppm"], 0), "mes": fnum(r[tag + "_mes"], 0),
            "oe": fnum(r[tag + "_odd_even_sigma"], 0), "sec": fnum(r[tag + "_secondary_sigma"], 0),
            "sr": fnum(r[tag + "_season_ratio"]), "score": fnum(r[tag + "_score"], 0), "n": fnum(r[tag + "_n_transits"], 0)}


def rule_table(rows):
    pr, pi = pile_info(rows, "real"), pile_info(rows, "inv")
    sr, si = survivors(rows, "real"), survivors(rows, "inv")
    return [{"rule": name, "real": sum(1 for r in sr if f(feats(r, "real", pr))),
             "control": sum(1 for r in si if f(feats(r, "inv", pi)))} for name, f in RULES]


def verdict(c):
    why = []
    if c["koi_match"]:
        if any("FALSE POSITIVE" in k for k in c["koi_match"]):
            return "known KOI false positive nearby (contamination)", ["same period as " + "; ".join(c["koi_match"][:3])]
        return "matches a known KOI / planet", ["same period as " + "; ".join(c["koi_match"][:3])]
    if c["tce_match"]:
        return "known Kepler TCE signal nearby (contamination)", ["same period as " + "; ".join(c["tce_match"][:3])]
    if c["eb_match"]:
        return "known eclipsing binary nearby (contamination)", ["same period as " + "; ".join(c["eb_match"][:3])]
    if c["aligned"] > 0:
        return "systematic (same period and phase in other stars)", ["aligned with " + ", ".join(c["aligned_with"][:4])]
    rp = c["rp_earth"]
    if c["depth_ppm"] > 50000 or (finite(rp) and rp > 22):
        return "eclipsing-binary-like (too deep / too large)", ["depth %.1f%% -> ~%s R_earth" % (c["depth_ppm"] / 1e4, rp)]
    if c.get("sap_only"):
        why.append("SAP-only light curve (no PSF flux): contamination by neighbours likely")
    if c["bright_nb"]:
        why.append("contaminating Gaia neighbour: " + c["bright_nb"])
    if finite(c["season_ratio"]) and c["season_ratio"] >= 3:
        why.append("depth changes x%.1f between seasons (blend?)" % c["season_ratio"])
    if finite(rp) and rp > 8:
        why.append("giant-planet size ~%.0f R_earth: EB/blend likely" % rp)
    if c["mes"] < 8 and c["score"] < 10:
        why.append("MES %.1f near threshold: noise level" % c["mes"])
    if c["pile"] and c["pile"] > c["pile_expected"] + 2:
        why.append("period shared by %d stars (%.1f expected)" % (c["pile"], c["pile_expected"]))
    if why:
        return "weak / doubtful lead", why
    return "lead - worth a closer look", ["passes all automated checks (still needs pixel-level and follow-up tests)"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--offline", action="store_true", help="no network, caches only")
    ap.add_argument("--no-gaia", action="store_true")
    ap.add_argument("--top", type=int, default=10, help="candidates in the JSON summary")
    ap.add_argument("--gaia-budget", type=float, default=240, help="seconds for all Gaia neighbour queries")
    a = ap.parse_args()
    socket.setdefaulttimeout(120)

    src_csv = os.path.abspath(a.csv)
    m = re.search(r"hunt-(\d+)-(\d+)\.csv$", os.path.basename(src_csv))
    start, end = (int(m.group(1)), int(m.group(2))) if m else (None, None)
    tagname = "%d-%d" % (start, end) if m else os.path.splitext(os.path.basename(src_csv))[0].replace("hunt-", "")
    base = os.path.join(os.path.dirname(src_csv), "vet-" + tagname)

    rows = list(csv.DictReader(open(src_csv, newline="", encoding="utf-8")))
    searched = [r for r in rows if fnum(r.get("real_period")) > 0]
    real, inv = survivors(rows, "real"), survivors(rows, "inv")
    piles = pile_info(rows, "real")
    print("range %s: %d rows, %d searched, %d real vs %d control survivors" % (tagname, len(rows), len(searched), len(real), len(inv)), flush=True)

    pos = load_positions(a.offline)
    koi, koi_src = load_koi(a.offline)
    tce, tce_src = load_tce(a.offline)
    eb, eb_src = load_eb(a.offline)
    if eb_src == "unavailable":
        note("Kepler EB catalog unreachable (VizieR); EB cross-match skipped")

    def arr(tab, pk):
        return (np.array([fnum(t.get("ra")) for t in tab]), np.array([fnum(t.get("dec")) for t in tab]),
                np.array([fnum(t.get(pk)) for t in tab]))
    cats = ((arr(koi, "koi_period"), koi, "koi"), (arr(tce, "tce_period"), tce, "tce"), (arr(eb, "period"), eb, "eb"))

    gids = [pos[r["source"]][2] for r in real if r["source"] in pos and pos[r["source"]][2]]
    gaia, gaia_src = ({}, "skipped") if a.no_gaia else gaia_params(gids, a.offline, a.gaia_budget)
    t_gaia = time.time()

    cands = []
    for r in sorted(real, key=lambda r: (-fnum(r["real_score"], 0), -fnum(r["real_mes"], 0))):
        s = r["source"]
        P = fnum(r["real_period"])
        ra, de, gid = pos.get(s, (float("nan"), float("nan"), ""))
        c = {"source": s, "period_d": P, "t0_bkjd": fnum(r["real_t0"]), "dur_h": fnum(r["real_dur_h"]),
             "depth_ppm": fnum(r["real_depth_ppm"], 0), "mes": fnum(r["real_mes"], 0), "score": int(fnum(r["real_score"], 0)),
             "n_transits": int(fnum(r["real_n_transits"], 0)), "odd_even_sigma": fnum(r["real_odd_even_sigma"]),
             "secondary_sigma": fnum(r["real_secondary_sigma"]), "season_ratio": fnum(r["real_season_ratio"]),
             "ra": ra, "dec": de, "gaia_dr3": gid, "sap_only": (r.get("sap_only") or "") == "1"}
        pl = piles.get(s, (0, 0, 0, []))
        c.update({"pile": pl[0], "aligned": pl[1], "pile_expected": round(pl[2], 1), "aligned_with": pl[3]})
        c["koi_match"], c["tce_match"], c["eb_match"] = [], [], []
        if ra == ra:
            for (tra, tde, tp), tab, kind in cats:
                if not len(tab):
                    continue
                sp = sep_arcsec(ra, de, tra, tde)
                for i in np.flatnonzero(sp < 600):
                    h = harmonic(P, tp[i])
                    if h is None:
                        continue
                    t = tab[i]
                    if kind == "koi":
                        lab = "%s %s%s (KIC %s, P=%.4f, %.0f\")" % (t.get("kepoi_name"), t.get("koi_disposition"),
                              (" " + t["kepler_name"]) if t.get("kepler_name") else "", t.get("kepid"), tp[i], sp[i])
                    elif kind == "tce":
                        lab = "TCE KIC %s-%s (P=%.4f, %.0f\")" % (t["kepid"], t["tce_plnt_num"], tp[i], sp[i])
                    else:
                        lab = "KEBC KIC %s (P=%.4f, %.0f\")" % (t["kic"], tp[i], sp[i])
                    lab += "" if h == 1 else " x%.2f" % h
                    if lab not in c[kind + "_match"]:
                        c[kind + "_match"].append(lab)
        g = gaia.get(gid)
        R, how = stellar_radius(g) if g else (float("nan"), "")
        c["rstar_rsun"], c["rstar_note"] = (round(R, 2) if R == R else None), how
        c["rp_earth"] = round(math.sqrt(max(c["depth_ppm"], 0) / 1e6) * R * 109.1, 1) if R == R else float("nan")
        if g:
            c["gaia_G"], c["gaia_bp_rp"] = fnum(g.get("phot_g_mean_mag")), fnum(g.get("bp_rp"))
        c["bright_nb"] = ""
        if gid and gaia_src == "online" and time.time() - t_gaia < a.gaia_budget:
            try:
                G0 = c.get("gaia_G", 99)
                # within 4" (one Kepler pixel) anything up to 2 mag fainter matters; out to 8" only brighter stars
                br = [n for n in gaia_neighbours(ra, de, gid, 45)
                      if (fnum(n["sep"]) < 4 and fnum(n["phot_g_mean_mag"], 99) < G0 + 2)
                      or fnum(n["phot_g_mean_mag"], 99) < G0]
                c["bright_nb"] = "; ".join("G=%.1f at %.1f\"" % (fnum(n["phot_g_mean_mag"]), fnum(n["sep"])) for n in br)
            except Exception as e:  # noqa: BLE001
                note("Gaia neighbours for %s failed (%s)" % (s, str(e)[:60]))
        c["verdict"], c["why"] = verdict(c)
        kic = s[4:].lstrip("0") if s.startswith("kic-") else ""
        c["exoplanet_archive"] = "https://exoplanetarchive.ipac.caltech.edu/overview/KIC%20" + kic if kic else ""
        c["exofop"] = "https://exofop.ipac.caltech.edu/kepler/edit_target.php?id=" + kic if kic else ""
        cands.append(c)

    rules = rule_table(rows)
    leads = [c for c in cands if c["verdict"].startswith("lead")]
    ratio = len(real) / max(len(inv), 1)
    overall = ("real survivors (%d) are at the level of the inverted-flux control (%d): as a population they are "
               "consistent with noise" % (len(real), len(inv))) if ratio < 1.5 else \
              ("real survivors (%d) exceed the control (%d) by x%.1f" % (len(real), len(inv), ratio))

    def clean(v):
        if isinstance(v, float) and not finite(v):
            return None
        return v

    cols = ["source", "verdict", "period_d", "t0_bkjd", "dur_h", "depth_ppm", "mes", "score", "n_transits", "odd_even_sigma",
            "secondary_sigma", "season_ratio", "sap_only", "pile", "pile_expected", "aligned", "rstar_rsun", "rp_earth", "bright_nb",
            "koi_match", "tce_match", "eb_match", "ra", "dec", "gaia_dr3", "exoplanet_archive", "why"]
    with open(base + ".csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for c in cands:
            w.writerow([("; ".join(c[k]) if isinstance(c.get(k), list) else ("" if clean(c.get(k)) is None else c.get(k))) for k in cols])

    summary = {"range": tagname, "start": start, "end": end, "generated": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
               "rows": len(rows), "stars_searched": len(searched), "real_survivors": len(real), "control_survivors": len(inv),
               "overall": overall, "leads": len(leads),
               "sources": {"koi": koi_src, "tce": tce_src, "eb": eb_src, "gaia": gaia_src},
               "top": [{"source": c["source"], "verdict": c["verdict"], "period_d": c["period_d"], "depth_ppm": c["depth_ppm"],
                        "mes": c["mes"], "score": c["score"], "rp_earth": clean(c["rp_earth"]), "sap_only": c["sap_only"], "link": c["exoplanet_archive"]}
                       for c in cands[:a.top]],
               "rules": rules, "notes": NOTES}
    with open(base + ".json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=1)

    L = ["# kbonus vetting, range %s" % tagname, "",
         "Generated %s by vet_range.py (automatic checks only, no pixel-level analysis)." % summary["generated"], "",
         "* stars searched: %d (rows %d)" % (len(searched), len(rows)),
         "* survivors: **%d real vs %d control** (inverted flux)" % (len(real), len(inv)),
         "* overall: %s" % overall,
         "* leads passing every automated check: %d" % len(leads),
         "* catalogs: KOI %s, TCE %s, Kepler EB %s, Gaia %s" % (koi_src, tce_src, eb_src, gaia_src), "",
         "## Candidates", "",
         "| source | P (d) | depth ppm | MES | score | Rp (R_E) | shared P: N (aligned / expected) | verdict | why |",
         "|---|---|---|---|---|---|---|---|---|"]
    for c in cands:
        rp = "%.1f" % c["rp_earth"] if finite(c["rp_earth"]) else "?"
        link = "[%s](%s)" % (c["source"], c["exoplanet_archive"]) if c["exoplanet_archive"] else c["source"]
        L.append("| %s | %.4f | %.0f | %.1f | %d | %s | %d (%d / %.1f) | %s | %s |" % (
            link, c["period_d"], c["depth_ppm"], c["mes"], c["score"], rp, c["pile"], c["aligned"], c["pile_expected"],
            c["verdict"], "; ".join(c["why"]).replace("|", "/")))
    L += ["", "## Filter rules (survivors left: real vs control)", "", "| rule | real | control |", "|---|---|---|"]
    L += ["| %s | %d | %d |" % (r["rule"], r["real"], r["control"]) for r in rules]
    L += ["", "A rule only helps if it removes control survivors faster than real ones; with counts this small, "
          "differences of a few are not significant.", ""]
    if NOTES:
        L += ["## Notes", ""] + ["* " + n for n in NOTES]
    with open(base + ".md", "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    print("wrote %s.md / .csv / .json  (%d candidates, %d leads)" % (base, len(cands), len(leads)), flush=True)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as e:  # noqa: BLE001  never crash the runner
        print("vet_range.py failed: %s" % e, file=sys.stderr)
        sys.exit(1)
