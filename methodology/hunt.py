#!/usr/bin/env python3
"""Hunt: Kepler Bonus background M dwarfs, searched and vetted like the Kepler pipeline, then judged by the Kepler
model of the chain. Every star is also run with its flux inverted (a control: what noise alone lets through).

    python hunt.py --start 300 --n 2000 [--chunk 250] [--workers 8]

Stars are taken in a fixed random order (seed 2026, ranks start .. start+n). Light curves are downloaded by chunks and
deleted after use, except for the stars that pass every test with a model score of at least 4. Results are appended
to results/hunt.csv (a rerun skips the stars already there). A survivor is a lead for astronomers, not a planet:
no pixel-level test (centroids, Gaia neighbours) is done here.
"""
import argparse
import concurrent.futures as cf
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kb_common as K  # noqa: E402
import vet  # noqa: E402

OUT = os.path.join(K.RESULTS, "hunt.csv")
SCORE_MIN = 4
VETTED = ("n_transits", "depth_ppm", "mes", "odd_even_sigma", "secondary_sigma", "season_sigma", "season_ratio", "shape_dchi2",
          "fail")
FIELDS = ["source", "points"] + ["%s_%s" % (tag, k) for tag in ("real", "inv") for k in (
    "period", "t0", "dur_h") + VETTED + ("answer", "score")] + ["sap_only"]

# --- filter v2 (Mikromatrix, 2026-12-10) -----------------------------------------------------------------------------
# Applied only by a main() that passes job[3] = True (i.e. ranges started with this file). A worker that gets a plain
# 3-tuple (an older main() still running in memory) behaves exactly like the original code.
DEPTH_MAX_PPM = 30000        # deeper than 3 % cannot be a planet around an M dwarf (eclipsing binary / blend)
SECONDARY_MAX_SIGMA = 2.0    # |secondary| at phase 0.5 must stay below this
HARMONICS = (1.0, 2.0, 0.5, 3.0, 1 / 3, 1.5, 2 / 3)
FAIL_ALIGNED = "phase-aligned shared period"
FAIL_DEPTH = "too deep for a planet (>30000 ppm)"
FAIL_SECONDARY = "secondary signal (|sigma| >= 2)"
FAIL_KNOWN = "known Kepler signal nearby (KOI/TCE/EB)"


def sap_only(path):
    """1 when the Kepler Bonus file has no PSF flux (read_lc then falls back to aperture flux: contamination-prone)"""
    try:
        from astropy.io import fits
        with fits.open(path, memmap=False) as h:
            f = np.asarray(h["LIGHTCURVE_STITCHED"].data["FLUX"], float)
        return int(np.isfinite(f).mean() < 0.5)
    except Exception:
        return ""


def one(job):
    src, path, model_path = job[:3]
    v2 = len(job) > 3 and bool(job[3])
    try:
        t, f, q = K.read_lc(path, quarters=True)
    except Exception as e:
        return {"source": src, "points": -1, "real_fail": "unreadable: %s" % str(e)[:60]}
    if len(t) < 3000:
        return {"source": src, "points": len(t), "real_fail": "too few points"}
    w1, w2, _, _ = K.load_model(model_path)
    row = {"source": src, "points": len(t)}
    if v2:
        row["sap_only"] = sap_only(path)
    for tag, flux in (("real", f), ("inv", -f)):
        keep = vet.clean_mask(t, flux)
        if v2 and tag == "inv":
            # control: the real light curve loses its flares (points above 4 sigma); inverted, those flares would
            # become deep "dips" that the real search never sees. Clip them before inverting.
            keep &= vet.clean_mask(t, f)
        tc, fc, qc = t[keep], flux[keep], q[keep]
        p, t0, dur = vet.search(tc, fc)
        v = vet.vet(tc, fc, p, t0, dur, quarter=qc)
        o = K.outputs(w1, w2, K.kepler_views(tc, fc, p, t0, dur * 24)[None])[0]
        row.update({tag + "_period": round(p, 5), tag + "_t0": round(t0, 4), tag + "_dur_h": round(dur * 24, 2),
                    tag + "_answer": int(o.argmax()), tag + "_score": int(o[1] - o[0])})
        row.update({tag + "_" + k: v.get(k, "") for k in VETTED})
    return row


def survivor(r, tag):
    return r.get(tag + "_fail", "x") == "" and int(r.get(tag + "_score") or -99) >= SCORE_MIN


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--start", type=int, default=300)
    p.add_argument("--n", type=int, default=2000)
    p.add_argument("--chunk", type=int, default=250)
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--model", default=K.MODEL)
    a = p.parse_args()

    bg, _, _ = K.background_mdwarfs()
    order = np.random.default_rng(2026).permutation(len(bg))
    batch = [bg[i] for i in order[a.start:a.start + a.n]]
    done = {r["source"] for r in csv.DictReader(open(OUT))} if os.path.exists(OUT) else set()
    todo = [b for b in batch if b[1] not in done]
    print("ranks %d..%d: %d stars, %d already done" % (a.start, a.start + a.n, len(batch), len(batch) - len(todo)), flush=True)
    new = not os.path.exists(OUT) or os.path.getsize(OUT) == 0   # an empty csv (no header) counts as new
    # a table written by an older version keeps its own columns, so appended rows stay aligned with its header
    fields = FIELDS if new else next(csv.reader(open(OUT)))
    with open(OUT, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        if new:
            w.writeheader()
        for c in range(0, len(todo), a.chunk):
            part = todo[c:c + a.chunk]
            paths = K.fetch_many(part, workers=8)
            jobs = [(s, paths[s], a.model, True) for _, s in part if paths.get(s)]
            with cf.ProcessPoolExecutor(a.workers) as ex:
                rows = list(ex.map(one, jobs))
            for r in rows:
                w.writerow(r)
                if not survivor(r, "real"):
                    try:
                        os.remove(paths[r["source"]])
                    except OSError:
                        pass
            fh.flush()
            print("chunk %d: %d stars done, %d real survivors so far" % (c // a.chunk + 1, min(c + a.chunk, len(todo)),
                  sum(survivor(r, "real") for r in rows)), flush=True)
    try:
        postfilter()
    except Exception as e:  # never lose a finished range to the post-filter
        print("postfilter failed (%s: %s); csv left unchanged" % (type(e).__name__, e), flush=True)
    summary()


def _vet_range_module():
    """vet_range.py (next to the data folder) provides cached, offline-safe KOI/TCE/EB loaders"""
    import importlib.util
    for root in (os.path.dirname(K.DATA), os.environ.get("NEB_KBONUS_ROOT", "")):
        p = os.path.join(root, "vet_range.py") if root else ""
        if p and os.path.exists(p):
            spec = importlib.util.spec_from_file_location("vet_range", p)
            m = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(m)
            return m
    return None


def postfilter(path=None):
    """Whole-range vetting that needs the other stars; rewrites the csv (atomically), marking more rows as failed:
    phase-aligned shared period, depth > 30000 ppm, |secondary| >= 2 sigma, period of a known KOI/TCE/EB nearby.
    Idempotent. Applies to the real and the inverted (control) search alike."""
    path = path or OUT
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh)
        fields = list(rd.fieldnames or [])
        rows = list(rd)
    if not rows:
        return
    vr = None
    try:
        vr = _vet_range_module()
    except Exception as e:
        print("postfilter: vet_range.py not usable (%s); known-signal check skipped" % e, flush=True)
    cats = []
    pos = {}
    if vr is not None:
        try:
            pos = vr.load_positions(True)
            for tab, pk in ((vr.load_koi(True)[0], "koi_period"), (vr.load_tce(True)[0], "tce_period"), (vr.load_eb(True)[0], "period")):
                if tab:
                    cats.append((np.array([vr.fnum(t.get("ra")) for t in tab]), np.array([vr.fnum(t.get("dec")) for t in tab]),
                                 np.array([vr.fnum(t.get(pk)) for t in tab])))
        except Exception as e:
            print("postfilter: catalogs not usable (%s); known-signal check skipped" % e, flush=True)
            cats = []
    if vr is not None and not cats:
        print("postfilter: no cached KOI/TCE/EB tables found; known-signal check skipped (vet_range.py still does it)", flush=True)

    def num(r, k, d=np.nan):
        try:
            return float(r.get(k, ""))
        except (TypeError, ValueError):
            return d

    summary_line = {}
    for tag in ("real", "inv"):
        ok = [r for r in rows if num(r, tag + "_period") > 0]
        P = np.array([num(r, tag + "_period") for r in ok])
        T = np.array([num(r, tag + "_t0") for r in ok])
        src = np.array([r["source"] for r in ok])
        before = sum(1 for r in ok if survivor(r, tag))
        hit = {FAIL_ALIGNED: 0, FAIL_DEPTH: 0, FAIL_SECONDARY: 0, FAIL_KNOWN: 0}
        for r in ok:
            if r.get(tag + "_fail", "x") != "":
                continue
            p, t0, d = num(r, tag + "_period"), num(r, tag + "_t0"), num(r, tag + "_dur_h") / 24
            reason = ""
            if num(r, tag + "_depth_ppm", 0) > DEPTH_MAX_PPM:
                reason = FAIL_DEPTH
            elif abs(num(r, tag + "_secondary_sigma", 0)) >= SECONDARY_MAX_SIGMA:
                reason = FAIL_SECONDARY
            else:
                m = (np.abs(P / p - 1) < 0.0005) & (src != r["source"])
                if m.any() and ((np.abs(((T[m] - t0) / p + 0.5) % 1 - 0.5) * p) < d).any():
                    reason = FAIL_ALIGNED
                elif cats and r["source"] in pos:
                    ra, de = pos[r["source"]][:2]
                    for kra, kde, kp in cats:
                        sp = 3600 * np.hypot((kra - ra) * np.cos(np.radians(de)), kde - de)
                        if any(vr.harmonic(p, kp[i]) is not None for i in np.flatnonzero(sp < 600)):
                            reason = FAIL_KNOWN
                            break
            if reason:
                r[tag + "_fail"] = reason
                hit[reason] += 1
        after = sum(1 for r in ok if survivor(r, tag))
        summary_line[tag] = (before, after, hit)
    tmp = path + ".post.tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    for attempt in range(5):
        try:
            os.replace(tmp, path)
            break
        except OSError:
            import time
            time.sleep(3)
    else:
        print("postfilter: could not replace the csv (in use); filtered copy left at %s" % tmp, flush=True)
        return
    for tag, (b, a_, hit) in summary_line.items():
        print("postfilter %s: survivors %d -> %d  (%s)" % (tag, b, a_, ", ".join("%s: %d" % kv for kv in hit.items())), flush=True)


def summary():
    rows = list(csv.DictReader(open(OUT)))
    ok = [r for r in rows if r.get("real_period")]
    print("\nstars searched: %d (%d skipped)" % (len(ok), len(rows) - len(ok)))
    for tag in ("real", "inv"):
        fails = {}
        for r in ok:
            fails[r[tag + "_fail"] or "PASS"] = fails.get(r[tag + "_fail"] or "PASS", 0) + 1
        surv = [r for r in ok if survivor(r, tag)]
        print("%s: vetting %s; pass + model score >= %d: %d" % (tag, dict(sorted(fails.items(), key=lambda x: -x[1])), SCORE_MIN, len(surv)))
    pos = K.mstar_positions()
    koi = [k for k in csv.DictReader(open(K.cached(K.KOI_URL, "koi-cumulative-radec.csv"))) if k["koi_period"]]
    kp = np.array([float(k["koi_period"]) for k in koi])
    kra, kde = np.array([float(k["ra"]) for k in koi]), np.array([float(k["dec"]) for k in koi])
    allp = np.array([float(r["real_period"]) for r in ok])
    print("\nreal survivors (leads, not planets):")
    for r in sorted((r for r in ok if survivor(r, "real")), key=lambda r: -float(r["real_mes"] or 0)):
        P = float(r["real_period"])
        ra, de = pos.get(r["source"], (np.nan, np.nan))
        sep = 3600 * np.hypot((kra - ra) * np.cos(np.radians(de)), kde - de)
        match = [koi[i]["kepoi_name"] + " " + koi[i]["koi_disposition"] for i in np.flatnonzero(sep < 100)
                 if any(abs(P / kp[i] - k) < 0.001 * k for k in (1, 0.5, 2, 1 / 3, 3))]
        pile = int((np.abs(allp / P - 1) < 0.0005).sum()) - 1
        print("  %-30s P=%8.4f d dur=%4.1f h depth=%6s ppm MES=%5s n=%3s odd/even=%4s sec=%5s score=%3s  %s%s" % (
            r["source"], P, float(r["real_dur_h"]), r["real_depth_ppm"], r["real_mes"], r["real_n_transits"],
            r["real_odd_even_sigma"], r["real_secondary_sigma"], r["real_score"],
            ("NEAR KOI SAME PERIOD: " + ", ".join(match)) if match else "",
            ("  same period in %d other stars" % pile) if pile > 0 else ""))


if __name__ == "__main__":
    main()
