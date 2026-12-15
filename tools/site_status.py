"""Build the per-site status table (internal working table, not for the paper).

One row per site ID. Each cell is read from a file; the source of each column is below.
- raw_on_massive: raw runs on public MassIVE (a .raw file or a .d folder counts as one run),
  from a MassIVE listing (path<TAB>size). Site-to-prefix map: PREFIX below.
- questionnaire: "filled", "blank template" or "none", from data/reported/<site>/ or, if absent,
  the private originals (sources/generalQuestion/) or the account listing (679 bytes = template).
- pepquant / reported_ratios / in_figures: data/curation.tsv (status) and data/reported/.
- table1: a row in tables/Table1_participant_methods.tsv (data-processing software cell).
- supp_appendix: the participant methods supplement (docx): "full", "no data analysis",
  "coming" or "none".
- methods_doc: a filled methods document in the private repo (blank template = 20,393 bytes).
With --private-out, also writes a Markdown copy with the proposed authorship status from the
private crosscheck (section 8). That copy names no one but stays in the private repo.

    python3 tools/site_status.py data/site_status.tsv \
        --listing ignoreSprgData/manifest/massive_manifest_now.tsv \
        --priv ignoreSprgData/confidential \
        --private-out ignoreSprgData/confidential/authorship/site_status.md
"""
import argparse
import csv
import glob
import os
import re
import zipfile

# Raw-file name prefixes per site (file names on MassIVE; FINDINGS.md "Data provenance").
PREFIX = {
    "01": ("01_",), "02": ("02_",), "03": ("03_",), "04": ("04_",), "05": ("05_",),
    "06": ("006_",), "07": ("007_",), "08": ("20260626_",), "09": ("09_",), "10": ("010_",),
    "11": ("011_",), "12": ("12_",), "13": (), "14": ("14_",), "41": ("041_",),
    "42": ("230109_", "42_"),
}
TEMPLATE_DOCX = 20393
TEMPLATE_GQ = 679


def raw_runs(listing, prefixes):
    runs = set()
    for line in open(listing):
        path = line.split("\t")[0]
        if "/raw/" not in path:
            continue
        first = path.split("/raw/", 1)[1].split("/")[0]
        if first.startswith(prefixes) and (first.endswith(".raw") or first.endswith(".d")):
            runs.add(first)
    return len(runs)


def gq_state(path):
    text = open(path, encoding="utf-8", errors="replace").read()
    return "blank template" if "[yes or no]" in text.split("\n")[1] else "filled"


def docx_text(path):
    xml = zipfile.ZipFile(path).read("word/document.xml").decode("utf-8")
    paras = re.split(r"</w:p>", xml)
    return [re.sub(r"<[^>]+>", "", p).strip() for p in paras]


def appendices(path):
    out, cur = {}, None
    for p in docx_text(path):
        m = re.fullmatch(r"Appendix (\d+)", p)
        if m:
            cur = m.group(1).zfill(2)
            out[cur] = []
        elif cur and p:
            out[cur].append(p)
    state = {}
    for k, lines in out.items():
        body = " ".join(lines).lower()
        if body.startswith("coming"):
            state[k] = "coming"
        elif "Data Analysis" in lines:
            state[k] = "full"
        else:
            state[k] = "no data analysis"
    return state


def site_of(path):
    parent = os.path.basename(os.path.dirname(path))
    if re.fullmatch(r"\d\d", parent):
        return parent
    m = re.match(r"0*(\d+)", os.path.basename(path))
    return m.group(1).zfill(2) if m else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--listing", required=True)
    ap.add_argument("--priv", required=True)
    ap.add_argument("--account", default="ignoreSprgData/manifest/sprg_account_study.tsv")
    ap.add_argument("--private-out")
    a = ap.parse_args()

    cur = list(csv.DictReader(open("data/curation.tsv"), delimiter="\t"))
    t1 = {r["Site"]: r for r in csv.DictReader(
        open("tables/Table1_participant_methods.tsv"), delimiter="\t")}
    supp = glob.glob(os.path.join(a.priv, "sources/**/Supplemental File - Participant Methods.docx"),
                     recursive=True)
    app = appendices(supp[0]) if supp else {}

    filled_docs = {}
    for p in glob.glob(os.path.join(a.priv, "sources/**/*"), recursive=True):
        if p.endswith((".docx", "_Method.txt")) and "Supplemental" not in p and "/methods/" in p \
                or re.search(r"drive_2021_sPRG_Material/\d\d/", p):
            if p.endswith((".docx", ".txt")) and "readme" not in p and \
                    os.path.getsize(p) != TEMPLATE_DOCX:
                s = site_of(p)
                if s:
                    filled_docs.setdefault(s, os.path.basename(p))

    account_gq = {}
    if os.path.exists(a.account):
        for line in open(a.account):
            parts = line.rstrip("\n").split("\t")
            m = re.search(r"/(\d\d)/(?:\d\d-)?generalQuestion\.tsv$", parts[0])
            if m and len(parts) > 1 and parts[1].isdigit():
                account_gq[m.group(1)] = "blank template" if int(parts[1]) == TEMPLATE_GQ else "filled"

    rows = []
    for site in PREFIX:
        labels = [r for r in cur if r["site"] == site]
        rep = f"data/reported/{site}"
        gqs = glob.glob(f"{rep}/*generalQuestion*")
        if gqs:
            gq = gq_state(sorted(gqs)[0])
        else:
            priv_gq = glob.glob(os.path.join(a.priv, f"sources/generalQuestion/{site}-*"))
            gq = gq_state(priv_gq[0]) if priv_gq else account_gq.get(site, "none")
        inc = [r["label"] for r in labels if r["status"] == "included"]
        pq = "yes" if inc else "no data (see data/curation.tsv)"
        rows.append({
            "site": site,
            "raw_on_massive": raw_runs(a.listing, PREFIX[site]) if PREFIX[site] else 0,
            "questionnaire": gq,
            "pepquant": pq,
            "reported_ratios": "yes" if inc else "no",
            "in_figures": ",".join(inc) if inc else ("excluded" if labels else "not listed"),
            "table1": ("yes; software: " + t1[site]["Data-processing software"]) if site in t1 else "no row",
            "supp_appendix": app.get(site, "none"),
            "methods_doc": "filled" if site in filled_docs else "none or blank",
        })

    cols = list(rows[0])
    with open(a.out, "w") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    if a.private_out:
        prop = {}
        cc = os.path.join(a.priv, "authorship/site_crosscheck.md")
        sec = open(cc).read().split("## 8.", 1)[1]
        for line in sec.splitlines():
            c = [x.strip() for x in line.strip("|").split("|")]
            if len(c) >= 5 and re.fullmatch(r"\d\d", c[0]):
                prop[c[0]] = c[4]
        with open(a.private_out, "w") as f:
            f.write("# Site status with proposed authorship (generated by tools/site_status.py)\n\n")
            f.write("Do not edit by hand. Authorship column: `site_crosscheck.md` section 8 "
                    "(PROPOSAL; Ben decides).\n\n")
            hdr = cols + ["proposed_authorship"]
            f.write("| " + " | ".join(hdr) + " |\n|" + "---|" * len(hdr) + "\n")
            for r in rows:
                f.write("| " + " | ".join(str(r[c]) for c in cols) +
                        f" | {prop.get(r['site'], 'not in section 8')} |\n")


if __name__ == "__main__":
    main()
