"""Download the study FASTA files from public MassIVE and check them against design/fasta_sha256.txt.

Anonymous FTPS (the dataset is public). Writes to ignoreSprgData/fasta/ (git-ignored).
Stops on any checksum mismatch.

    python3 tools/fetch_fasta.py            # the combined search FASTA only
    python3 tools/fetch_fasta.py --all      # all five FASTA files
"""
import argparse
import hashlib
import os
from ftplib import FTP_TLS

HOST = "massive-ftp.ucsd.edu"
REMOTE = "/v09/MSV000097233/search"
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEST = os.path.join(REPO, "ignoreSprgData", "fasta")
MAIN = "LakeTrout-Human-Cow-Contaminants-sPRG2022.fasta"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--all", action="store_true")
    a = ap.parse_args()
    pinned = {}
    with open(os.path.join(REPO, "design", "fasta_sha256.txt")) as fh:
        for line in fh:
            digest, name = line.split(None, 1)
            pinned[name.strip()] = digest
    names = sorted(pinned) if a.all else [MAIN]
    os.makedirs(DEST, exist_ok=True)
    ftp = None
    for name in names:
        local = os.path.join(DEST, name)
        if not (os.path.exists(local) and sha256(local) == pinned[name]):
            if ftp is None:
                ftp = FTP_TLS(HOST, timeout=300)
                ftp.login()
                ftp.prot_p()
            with open(local + ".part", "wb") as out:
                ftp.retrbinary(f"RETR {REMOTE}/{name}", out.write, blocksize=1 << 20)
            os.replace(local + ".part", local)
        got = sha256(local)
        if got != pinned[name]:
            raise SystemExit(f"CHECKSUM MISMATCH {name}: expected {pinned[name]}, got {got}")
        print(f"ok  {got}  {local}")
    if ftp is not None:
        ftp.quit()


if __name__ == "__main__":
    main()
