#!/usr/bin/env python3
"""Build data/justRatios/ from data/reported/ and data/curation.tsv.

Run from the repository root:  python3 scripts/build_just_ratios.py
Needs pandas and numpy only. Python 3.9 compatible.

Curation rules (CURATED, DATATYPE, SPECIES_MAP, _load_quant, load_recalculated)
come from paper_figures/fig3_expected_vs_observed.ipynb. The sampleRatios parser
comes from paper_figures/supp_reported_sample_ratios.ipynb.
Rows of data/curation.tsv with status other than "included" are skipped with a
printed warning. A missing input file also gives a warning, never an error.
"""
import gzip
import hashlib
import io
import os
import re
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPORTED = os.path.join(ROOT, "data", "reported")
CURATION = os.path.join(ROOT, "data", "curation.tsv")
MANIFEST = os.path.join(REPORTED, "MANIFEST.tsv")
EXPECTED = os.path.join(ROOT, "design", "expected_ratios.tsv")
OUT = os.path.join(ROOT, "data", "justRatios")

SPECIES_MAP = {"cow": "Bovine", "bovin": "Bovine", "bovine": "Bovine", "bos taurus": "Bovine",
               "human": "Human", "homo sapiens": "Human",
               "trout": "Trout", "salvelinus namaycush": "Trout", "salnm": "Trout"}
SPECIES_ORDER = ["Bovine", "Human", "Trout"]
COMPARISONS = ["A/B", "B/C", "A/C"]
PEPTIDE_COLUMNS = ["Peptide", "Pepide", "Sequence", "EG.PrecursorId"]
FMT = "{:.10g}"


def warn(msg):
    print("WARNING: " + msg)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def num(x):
    """Fixed float format. Empty text for a missing value."""
    if x is None or pd.isna(x):
        return ""
    return FMT.format(float(x))


def read_table(path):
    """Same reader as fig3 _read."""
    if path.lower().endswith((".xlsx", ".xls")):
        return pd.read_excel(path)
    sep = "," if path.lower().endswith(".csv") else "\t"
    return pd.read_csv(path, sep=sep, engine="python", on_bad_lines="skip")


def load_quant(label, path):
    """Same as fig3 _load_quant, plus the peptide column.
    Returns (peptide, original species text, species, qA, qB, qC)."""
    df = read_table(path)
    df.columns = [str(c).strip() for c in df.columns]
    if "Sample B Quantity.1" in df.columns and "Sample C Quantity" not in df.columns:
        df = df.rename(columns={"Sample B Quantity.1": "Sample C Quantity"})
    scol = "Species" if "Species" in df.columns else \
        ("PG.Organisms" if "PG.Organisms" in df.columns else None)
    if scol is None:
        raise ValueError("%s: no species column (%s)" % (label, list(df.columns)))
    pcol = next((c for c in PEPTIDE_COLUMNS if c in df.columns), None)
    if pcol is None:
        raise ValueError("%s: no peptide column (%s)" % (label, list(df.columns)))
    orig = df[scol].map(lambda x: "" if pd.isna(x) else str(x).strip())
    species = df[scol].map(lambda x: SPECIES_MAP.get(str(x).strip().lower()))
    peptide = df[pcol].map(lambda x: "" if pd.isna(x) else str(x).strip())
    q = {}
    for L in ("A", "B", "C"):
        cols = [c for c in df.columns if re.search(r"Sample %s(_R\d+)? Quantity" % L, c)]
        if not cols:
            raise ValueError("%s: no 'Sample %s Quantity' column in %s" % (label, L, path))
        q[L] = df[cols].apply(pd.to_numeric, errors="coerce").mean(axis=1)
    return peptide, orig, species, q["A"], q["B"], q["C"]


def log2_ratio(dt, n, d):
    """Datatype-aware log2 ratio, as fig3 load_recalculated. NaN when not valid."""
    if dt in ("raw", "scaled"):
        m = (n > 0) & (d > 0)
        out = pd.Series(np.nan, index=n.index)
        out[m] = np.log2(n[m] / d[m])
    elif dt == "log2":
        out = n - d
    elif dt == "counts":
        out = np.log2((n + 1) / (d + 1))
    else:
        raise ValueError("unknown datatype %r" % dt)
    return out.replace([np.inf, -np.inf], np.nan)


def read_ratio_file(path):
    """Same as supp _read_ratios, but also returns free-text note rows."""
    if path.lower().endswith((".xlsx", ".xls")):
        df = pd.read_excel(path).iloc[:, :4]
        df.columns = ["Sample", "A/B", "B/C", "A/C"]
        return df, []
    with open(path, encoding="utf-8", errors="ignore") as fh:
        lines = [ln.rstrip("\n") for ln in fh if ln.strip()]
    recs = [(ln.split("\t") + ["", "", "", ""])[:4] for ln in lines[1:]]
    notes = []
    for ln in lines[1:]:
        cells = [c.strip().strip('"').strip() for c in ln.rstrip("\r").split("\t")]
        if cells and cells[0].lower().startswith("note"):
            text = " ".join(c for c in cells[1:] if c)
            notes.append(text)
    return pd.DataFrame(recs, columns=["Sample", "A/B", "B/C", "A/C"]), notes


def write_text(path, text):
    with open(path, "w", newline="") as fh:
        fh.write(text)


def write_gz(path, text):
    """Gzip with no timestamp and no name, so the bytes are reproducible."""
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=9) as gz:
            gz.write(text.encode("utf-8"))


def check_manifest():
    if not os.path.exists(MANIFEST):
        warn("no MANIFEST.tsv, checksums not checked")
        return
    man = pd.read_csv(MANIFEST, sep="\t", dtype=str)
    for _, r in man.iterrows():
        p = os.path.join(ROOT, r["repo_path"])
        if not os.path.exists(p):
            warn("manifest file missing: " + r["repo_path"])
        elif sha256_file(p) != r["sha256"]:
            warn("sha256 differs from MANIFEST.tsv: " + r["repo_path"])


def main():
    os.makedirs(OUT, exist_ok=True)
    check_manifest()
    cur = pd.read_csv(CURATION, sep="\t", dtype=str, keep_default_na=False)
    exp = pd.read_csv(EXPECTED, sep="\t")
    exp["species"] = exp["species"].str.strip().str.capitalize()
    expected = {(r["species"], r["comparison"]): float(r["expected_ratio"]) for _, r in exp.iterrows()}

    reported_rows, note_rows, pep_frames, rec_rows = [], [], [], []
    for _, row in cur.sort_values("label").iterrows():
        label = row["label"]
        if row["status"] != "included":
            warn("%s skipped (status: %s). %s" % (label, row["status"], row["reason"]))
            continue
        sr_path = os.path.join(REPORTED, row["sampleratios_file"])
        pq_path = os.path.join(REPORTED, row["pepquant_file"])

        if row["sampleratios_file"] and os.path.exists(sr_path):
            df, notes = read_ratio_file(sr_path)
            for t in notes:
                note_rows.append((label, t, row["sampleratios_file"]))
            df["species"] = df["Sample"].map(lambda x: SPECIES_MAP.get(str(x).strip().lower()))
            df = df.dropna(subset=["species"])
            for comp in COMPARISONS:
                for _, r in df.iterrows():
                    val = pd.to_numeric(r[comp], errors="coerce")
                    if pd.notna(val):
                        reported_rows.append((label, r["species"], comp, float(val), row["sampleratios_file"]))
        else:
            warn("%s: sampleRatios file not found: %s" % (label, row["sampleratios_file"]))

        if not (row["pepquant_file"] and os.path.exists(pq_path)):
            warn("%s: pepQuant file not found: %s" % (label, row["pepquant_file"]))
            continue
        dt = row["datatype"]
        peptide, orig, species, qA, qB, qC = load_quant(label, pq_path)
        q = {"A": qA, "B": qB, "C": qC}
        frame = pd.DataFrame({
            "label": label, "datatype": dt, "peptide": peptide,
            "reported_species": species.fillna(""), "species_original": orig,
            "qA": qA, "qB": qB, "qC": qC})
        for comp in COMPARISONS:
            frame["log2_" + comp.replace("/", "")] = log2_ratio(dt, q[comp[0]], q[comp[-1]])
        pep_frames.append(frame)
        for comp in COMPARISONS:
            lr_all = frame["log2_" + comp.replace("/", "")]
            for sp in SPECIES_ORDER:
                lr = lr_all[frame["reported_species"] == sp].dropna()
                if len(lr):
                    med = float(np.median(lr.values))
                    rec_rows.append((label, sp, comp, len(lr), 2 ** med, med,
                                     expected[(sp, comp)]))

    # reported_sample_ratios.tsv
    reported_rows.sort(key=lambda r: (r[0], r[1], COMPARISONS.index(r[2])))
    text = "label\tspecies\tcomparison\treported_ratio\tsource_file\n" + "".join(
        "%s\t%s\t%s\t%s\t%s\n" % (r[0], r[1], r[2], num(r[3]), r[4]) for r in reported_rows)
    write_text(os.path.join(OUT, "reported_sample_ratios.tsv"), text)

    # reported_notes.tsv
    note_rows.sort()
    text = "label\tnote\tsource_file\n" + "".join(
        "%s\t%s\t%s\n" % (r[0], r[1].replace("\t", " "), r[2]) for r in note_rows)
    write_text(os.path.join(OUT, "reported_notes.tsv"), text)

    # peptide_ratios.tsv.gz
    cols = ["label", "datatype", "peptide", "reported_species", "species_original",
            "qA", "qB", "qC", "log2_AB", "log2_BC", "log2_AC"]
    if pep_frames:
        pep = pd.concat(pep_frames, ignore_index=True)
        pep = pep.sort_values(["label", "peptide"], kind="mergesort")
    else:
        pep = pd.DataFrame(columns=cols)
    buf = io.StringIO()
    buf.write("\t".join(cols) + "\n")
    for r in pep[cols].itertuples(index=False):
        buf.write("\t".join([r[0], r[1], r[2].replace("\t", " "), r[3], r[4].replace("\t", " "),
                             num(r[5]), num(r[6]), num(r[7]), num(r[8]), num(r[9]), num(r[10])]) + "\n")
    write_gz(os.path.join(OUT, "peptide_ratios.tsv.gz"), buf.getvalue())

    # recalculated_ratios.tsv
    rec_rows.sort(key=lambda r: (r[0], r[1], COMPARISONS.index(r[2])))
    text = ("label\tspecies\tcomparison\tn_peptides\trecalculated_ratio\trecalculated_log2"
            "\texpected_ratio\n") + "".join(
        "%s\t%s\t%s\t%d\t%s\t%s\t%s\n" % (r[0], r[1], r[2], r[3], num(r[4]), num(r[5]), num(r[6]))
        for r in rec_rows)
    write_text(os.path.join(OUT, "recalculated_ratios.tsv"), text)

    for name in ["reported_sample_ratios.tsv", "reported_notes.tsv",
                 "peptide_ratios.tsv.gz", "recalculated_ratios.tsv"]:
        p = os.path.join(OUT, name)
        print("%s  %s" % (sha256_file(p), os.path.relpath(p, ROOT)))
    print("labels built: " + ",".join(sorted(set(r[0] for r in rec_rows))))


if __name__ == "__main__":
    sys.exit(main())
