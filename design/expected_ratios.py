"""Compute expected species ratios from the mixture design.

Source of design/mixture_design.tsv: outline Google Doc, Methods, quote:
"A, 50% trout, 45% human, 5% cow; B, 50% trout, 20% human, 30% cow;
C, 50% trout, 3% human, 47% cow". The ASMS 2024 poster table agrees.
Usage: python design/expected_ratios.py > design/expected_ratios.tsv
"""
import csv
import math
import sys
from pathlib import Path

rows = list(csv.DictReader(open(Path(__file__).with_name("mixture_design.tsv")), delimiter="\t"))
mix = {r["sample"]: r for r in rows}
out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
out.writerow(["species", "comparison", "expected_ratio", "expected_log2"])
for sp in ["human", "bovine", "trout"]:
    for a, b in [("A", "B"), ("B", "C"), ("A", "C")]:
        r = float(mix[a][f"{sp}_pct"]) / float(mix[b][f"{sp}_pct"])
        out.writerow([sp, f"{a}/{b}", f"{r:.4f}", f"{math.log2(r):.3f}"])
