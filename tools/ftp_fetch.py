"""Download the files named in a manifest TSV (path, size_bytes) from MassIVE FTP.

Keeps the folder layout under DEST. Skips a file that already exists with the same size.
Prompts for a password only when a user is given; it never stores it.

    python3 tools/ftp_fetch.py LIST.tsv ignoreSprgData/sprg_account --user sprg \
        --strip "/2022 Multi-Species Standard Study"
"""
import argparse
import csv
import getpass
import os
from ftplib import FTP_TLS

HOST = "massive-ftp.ucsd.edu"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest")
    ap.add_argument("dest")
    ap.add_argument("--user", default="anonymous")
    ap.add_argument("--strip", default="", help="remote path prefix to drop locally")
    a = ap.parse_args()
    rows = list(csv.DictReader(open(a.manifest), delimiter="\t"))
    pw = getpass.getpass(f"Password for {a.user}: ") if a.user != "anonymous" else ""
    ftp = FTP_TLS(HOST, timeout=300)
    ftp.login(a.user, pw)
    ftp.prot_p()
    total = sum(int(r["size_bytes"]) for r in rows)
    done = 0
    for r in rows:
        remote, size = r["path"], int(r["size_bytes"])
        rel = remote[len(a.strip):].lstrip("/") if remote.startswith(a.strip) else remote.lstrip("/")
        local = os.path.join(a.dest, rel)
        os.makedirs(os.path.dirname(local), exist_ok=True)
        if os.path.exists(local) and os.path.getsize(local) == size:
            done += size
            continue
        with open(local + ".part", "wb") as fh:
            ftp.retrbinary(f"RETR {remote}", fh.write, blocksize=1 << 20)
        got = os.path.getsize(local + ".part")
        if got != size:
            raise SystemExit(f"size mismatch {remote}: expected {size}, got {got}")
        os.replace(local + ".part", local)
        done += size
        print(f"{done / 1e9:7.2f}/{total / 1e9:.2f} GB  {rel}")
    ftp.quit()
    print(f"done: {len(rows)} files")


if __name__ == "__main__":
    main()
