"""Inventory a local folder and match each file to local copies and a MassIVE listing.

Writes one TSV row per file: path, size_bytes, sha256, sha256_nocr, local_match, massive_size_match.
- sha256 is computed for files under --max-hash bytes (default 200 MB); larger files get size only.
- sha256_nocr is the hash after removing every CR byte (files under 20 MB). It catches copies
  that differ only in line endings.
- local_match: the first file under a --compare folder with the same sha256 or sha256_nocr.
- massive_size_match: the paths in the --listing TSV (path, size) with the same byte size.
  A size match is not a content match.

    python3 tools/drive_inventory.py "/Volumes/<drive>/2021 sPRG Material" \
        ignoreSprgData/manifest/drive_2021_sPRG_Material.tsv \
        --compare data tables poster ignoreSprgData/confidential/sources ignoreSprgData/fasta \
        --listing ignoreSprgData/manifest/massive_manifest_now.tsv
"""
import argparse
import collections
import hashlib
import os

NOCR_MAX = 20_000_000


def hashes(path, size, max_hash):
    if size >= max_hash:
        return "", ""
    h = hashlib.sha256()
    hn = hashlib.sha256() if size < NOCR_MAX else None
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
            if hn:
                hn.update(block.replace(b"\r", b""))
    return h.hexdigest(), (hn.hexdigest() if hn else "")


def walk(root):
    for dp, ds, fs in os.walk(root):
        ds.sort()
        for f in sorted(fs):
            yield os.path.join(dp, f)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder")
    ap.add_argument("out")
    ap.add_argument("--compare", nargs="*", default=[])
    ap.add_argument("--listing", help="TSV of path<TAB>size (header optional)")
    ap.add_argument("--max-hash", type=int, default=200_000_000)
    a = ap.parse_args()

    local = {}
    for base in a.compare:
        for p in walk(base):
            s = os.path.getsize(p)
            for h in hashes(p, s, a.max_hash):
                if h:
                    local.setdefault(h, p)

    by_size = collections.defaultdict(list)
    if a.listing:
        for line in open(a.listing):
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[1].isdigit():
                by_size[int(parts[1])].append(parts[0])

    with open(a.out, "w") as out:
        out.write("path\tsize_bytes\tsha256\tsha256_nocr\tlocal_match\tmassive_size_match\n")
        for p in walk(a.folder):
            s = os.path.getsize(p)
            h, hn = hashes(p, s, a.max_hash)
            lm = local.get(h) or local.get(hn) or ""
            mv = ";".join(by_size.get(s, [])[:3])
            out.write(f"{os.path.relpath(p, a.folder)}\t{s}\t{h}\t{hn}\t{lm}\t{mv}\n")


if __name__ == "__main__":
    main()
