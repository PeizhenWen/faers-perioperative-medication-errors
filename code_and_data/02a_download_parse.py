#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Stage 2a: stream the quarterly FAERS ASCII releases and parse each quarter into superset shards.

Design points:
  (1) DEMO covariates (occp_cod / age / sex / wt / rept_cod / reporter country) plus init_fda_dt,
      the full OUTC outcome codes and the INDI indications are all captured.
  (2) Every matched row carries caseid, so 02b can collapse on caseid and no match is lost when a
      resubmitted case changes primaryid across versions.
  (3) route and dose_form are captured but not filtered here; 02b applies the perioperative definition.
  (4) A combo flag marks rows where one drug row matches several panel drugs, so combination products
      cannot inflate counts or create spurious co-reporting.
  (5) A per-quarter manifest records download/parse counts and status, alongside a dump of unmatched
      candidate error PTs for the MedDRA reconciliation (Supplementary Table S5).
  (6) Per-quarter shards written atomically (.tmp then os.replace), so a truncated gzip cannot survive
      an interruption and resuming is correct by construction.

Outputs (WORK/parts/): {qtr}_demo.csv.gz  {qtr}_drug.csv.gz  {qtr}_reac.csv.gz
                    {qtr}_outc.csv.gz  {qtr}_indi.csv.gz   {qtr}_deleted.txt
       WORK/manifest.csv  WORK/unmatched_error_pts.csv  WORK/done_quarters.txt

Usage: python 02a_download_parse.py           # all quarters 2012Q4-2026Q1 (missing quarters skipped)
       python 02a_download_parse.py 2024q3    # a single quarter (smoke test; ignores the done log)
"""
import os, sys, subprocess, zipfile, io, csv, gzip, re, time
from collections import Counter
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from config import DRUG_PANEL, SYN, BROAD_ERROR_PTS, prov_cat, CANDIDATE_ERROR_RE

WORK  = os.environ.get("FAERS_WORK", os.path.expanduser("~/faers_work"))   # persistent working dir; override with FAERS_WORK
PARTS = os.path.join(WORK, "parts")
TMP   = os.path.join(WORK, "tmp")
DONE  = os.path.join(WORK, "done_quarters.txt")
MANIFEST  = os.path.join(WORK, "manifest.csv")
UNMATCHED = os.path.join(WORK, "unmatched_error_pts.csv")

DRUG_RE = {d: re.compile(r"\b(?:" + "|".join(re.escape(s) for s in syns) + r")\b")
           for d, syns in SYN.items()}

DEMO_COLS = ["primaryid","caseid","caseversion","event_dt","init_fda_dt","fda_dt","rept_cod",
             "age","age_cod","age_grp","sex","wt","wt_cod","occp_cod","occr_country","reporter_country"]


def quarters(start=(2012, 4), end=(2026, 1)):
    y, q = start; out = []
    while (y, q) <= end:
        out.append(f"{y}q{q}"); q += 1
        if q > 4: q = 1; y += 1
    return out


def download(qtr, tries=3):
    url = f"https://fis.fda.gov/content/Exports/faers_ascii_{qtr}.zip"
    dst = os.path.join(TMP, f"{qtr}.zip")
    for _ in range(tries):
        subprocess.run(["curl", "-sL", "--max-time", "600", "-o", dst, url])
        if os.path.exists(dst) and os.path.getsize(dst) > 1_000_000 and zipfile.is_zipfile(dst):
            return dst, "ok"
        sz = os.path.getsize(dst) if os.path.exists(dst) else 0
        if os.path.exists(dst): os.remove(dst)
        if 0 < sz < 100_000:                      # implausibly small -> quarter not yet released
            return None, "unavailable"
        time.sleep(3)
    return None, "download_fail"


def _member(zf, prefix):
    for n in zf.namelist():
        b = os.path.basename(n).upper()
        if b.startswith(prefix) and b.endswith(".TXT"):
            return n
    return None


def _read(zf, prefix, usecols):
    m = _member(zf, prefix)
    if not m:
        return None
    with zf.open(m) as fh:
        df = pd.read_csv(io.TextIOWrapper(fh, encoding="latin-1"), sep="$", dtype=str,
                         on_bad_lines="skip", quoting=csv.QUOTE_NONE, engine="c")
    df.columns = [c.strip().lower() for c in df.columns]
    for c in usecols:
        if c not in df.columns:
            df[c] = ""                            # older quarters lack some columns
    return df[usecols].copy()


def parse_quarter(qtr, zpath):
    stat = {"qtr": qtr}
    with zipfile.ZipFile(zpath) as zf:
        demo = _read(zf, "DEMO", DEMO_COLS)
        if demo is None:
            raise RuntimeError("no DEMO table")
        stat["demo_rows"] = len(demo)
        demo_map = dict(zip(demo["primaryid"], demo["caseid"]))   # this quarter: primaryid -> caseid

        # DRUG: primary + secondary suspect, panel regex match; combo flags multi-match rows
        drug = _read(zf, "DRUG", ["primaryid","caseid","role_cod","drugname","prod_ai","route","dose_form"])
        drug_rows = []; panel_pids = set()
        if drug is not None:
            drug = drug[drug["role_cod"].isin(["PS", "SS"])]
            txt = (drug["prod_ai"].fillna("") + " " + drug["drugname"].fillna("")).str.upper()
            hit = pd.DataFrame({d: txt.str.contains(rex, regex=True) for d, rex in DRUG_RE.items()})
            nmatch = hit.sum(axis=1); anyh = nmatch > 0
            sub = drug[anyh]; subhit = hit[anyh]; subn = nmatch[anyh]
            cid = sub["primaryid"].map(demo_map).fillna(sub["caseid"])
            for d in DRUG_RE:
                mk = subhit[d]
                if mk.any():
                    part = sub[mk]; pc = cid[mk]; cf = (subn[mk] > 1).astype(int)
                    for pid, c, role, rt, dfm, f in zip(part["primaryid"], pc, part["role_cod"],
                                                        part["route"].fillna(""), part["dose_form"].fillna(""), cf):
                        drug_rows.append([pid, c, d, role, rt, dfm, int(f)]); panel_pids.add(pid)
        stat["drug_hits"] = len(drug_rows)

        # REAC: broad error-PT match + raw PT + extraction-stage category; unmatched candidates dumped
        reac = _read(zf, "REAC", ["primaryid", "caseid", "pt"])
        reac_rows = []; unmatched = Counter()
        if reac is not None:
            ptu = reac["pt"].fillna("").str.upper()
            mask = ptu.isin(BROAD_ERROR_PTS)
            sub = reac[mask]; pc = sub["primaryid"].map(demo_map).fillna(sub["caseid"])
            for pid, c, pt in zip(sub["primaryid"], pc, ptu[mask]):
                reac_rows.append([pid, c, pt, prov_cat(pt)])
            cand = ptu[(~mask) & ptu.str.contains(CANDIDATE_ERROR_RE, regex=True)]
            unmatched.update(cand.tolist())
        stat["reac_hits"] = len(reac_rows)

        # OUTC: all outcome codes
        outc = _read(zf, "OUTC", ["primaryid", "caseid", "outc_cod"])
        outc_rows = []
        if outc is not None:
            pc = outc["primaryid"].map(demo_map).fillna(outc["caseid"])
            for pid, c, o in zip(outc["primaryid"], pc, outc["outc_cod"].fillna("")):
                if o:
                    outc_rows.append([pid, c, o])
        stat["outc_rows"] = len(outc_rows)

        # INDI: panel-drug cases only, to bound file size
        indi = _read(zf, "INDI", ["primaryid", "caseid", "indi_pt"])
        indi_rows = []
        if indi is not None and panel_pids:
            sub = indi[indi["primaryid"].isin(panel_pids)]
            pc = sub["primaryid"].map(demo_map).fillna(sub["caseid"])
            for pid, c, ip in zip(sub["primaryid"], pc, sub["indi_pt"].fillna("")):
                indi_rows.append([pid, c, ip])
        stat["indi_rows"] = len(indi_rows)

        # DELETED: one caseid per line (the first line is often blank)
        del_rows = []
        for n in zf.namelist():
            if "DELETE" in os.path.basename(n).upper() and n.upper().endswith(".TXT"):
                with zf.open(n) as fh:
                    for line in io.TextIOWrapper(fh, encoding="latin-1"):
                        s = line.strip().split("$")[0].strip()
                        if s.isdigit():
                            del_rows.append(s)
        stat["deleted"] = len(del_rows)

    return demo, drug_rows, reac_rows, outc_rows, indi_rows, del_rows, unmatched, stat


def _wgz(path, header, rows):
    tmp = path + ".tmp"
    with gzip.open(tmp, "wt", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(header); w.writerows(rows)
    os.replace(tmp, path)


def write_parts(qtr, demo, drug_rows, reac_rows, outc_rows, indi_rows, del_rows):
    dtmp = os.path.join(PARTS, f"{qtr}_demo.csv.gz.tmp")
    demo.to_csv(dtmp, index=False, compression="gzip")
    os.replace(dtmp, os.path.join(PARTS, f"{qtr}_demo.csv.gz"))
    _wgz(os.path.join(PARTS, f"{qtr}_drug.csv.gz"),
         ["primaryid","caseid","drug","role_cod","route","dose_form","combo"], drug_rows)
    _wgz(os.path.join(PARTS, f"{qtr}_reac.csv.gz"),
         ["primaryid","caseid","pt","prov_cat"], reac_rows)
    _wgz(os.path.join(PARTS, f"{qtr}_outc.csv.gz"),
         ["primaryid","caseid","outc_cod"], outc_rows)
    _wgz(os.path.join(PARTS, f"{qtr}_indi.csv.gz"),
         ["primaryid","caseid","indi_pt"], indi_rows)
    dt = os.path.join(PARTS, f"{qtr}_deleted.txt.tmp")
    with open(dt, "w") as f:
        f.write("\n".join(del_rows))
    os.replace(dt, os.path.join(PARTS, f"{qtr}_deleted.txt"))


def append_manifest(stat):
    cols = ["qtr","status","bytes","demo_rows","drug_hits","reac_hits","outc_rows","indi_rows","deleted"]
    new = not os.path.exists(MANIFEST)
    with open(MANIFEST, "a", newline="") as f:
        w = csv.writer(f)
        if new: w.writerow(cols)
        w.writerow([stat.get(c, "") for c in cols])


def main():
    for d in (WORK, PARTS, TMP):
        os.makedirs(d, exist_ok=True)
    done = set(open(DONE).read().split()) if os.path.exists(DONE) else set()
    qs = sys.argv[1:] if len(sys.argv) > 1 else [q for q in quarters() if q not in done]
    print(f"quarters to process: {len(qs)} (already done: {len(done)})", flush=True)
    unm_total = Counter()
    for i, qtr in enumerate(qs, 1):
        t0 = time.time(); z, status = download(qtr)
        if z is None:
            append_manifest({"qtr": qtr, "status": status})
            print(f"[{i}/{len(qs)}] {qtr}: {status}, skipped", flush=True)
            if status == "unavailable":            # not yet released -> record as done to avoid retrying
                with open(DONE, "a") as d: d.write(qtr + "\n")
            continue
        try:
            demo, dr, rr, orw, ir, delr, unm, stat = parse_quarter(qtr, z)
            stat["status"] = "ok"; stat["bytes"] = os.path.getsize(z)
            write_parts(qtr, demo, dr, rr, orw, ir, delr)
            append_manifest(stat); unm_total.update(unm)
            with open(DONE, "a") as d: d.write(qtr + "\n")
            print(f"[{i}/{len(qs)}] {qtr}: demo={stat['demo_rows']} drug={stat['drug_hits']} "
                  f"reac={stat['reac_hits']} outc={stat['outc_rows']} indi={stat['indi_rows']} "
                  f"del={stat['deleted']} ({time.time()-t0:.0f}s)", flush=True)
        except Exception as e:
            append_manifest({"qtr": qtr, "status": f"parse_fail:{e}"})
            print(f"[{i}/{len(qs)}] {qtr}: parse failed {e}", flush=True)
        finally:
            if os.path.exists(z): os.remove(z)
    if unm_total:                                  # unmatched candidate error PTs, for MedDRA reconciliation
        with open(UNMATCHED, "w", newline="") as f:
            w = csv.writer(f); w.writerow(["pt", "count"])
            for pt, c in unm_total.most_common():
                w.writerow([pt, c])
    print("stage 2a complete", flush=True)


if __name__ == "__main__":
    main()
