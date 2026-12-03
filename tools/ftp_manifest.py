"""Recursively list a MassIVE FTP folder to a TSV (path, size_bytes). Downloads nothing.

Anonymous (public dataset):
    python3 tools/ftp_manifest.py /v09/MSV000097233 out.tsv
With an account (prompts for the password; it is never stored):
    python3 tools/ftp_manifest.py "/2022 Multi-Species Standard Study" out.tsv --user sprg
"""
import argparse
import getpass
import sys
from ftplib import FTP_TLS, error_perm

HOST = "massive-ftp.ucsd.edu"


def walk(ftp, path, out, depth=0, max_depth=12):
    try:
        entries = list(ftp.mlsd(path))
    except error_perm as e:
        print(f"skip {path}: {e}", file=sys.stderr)
        return
    for name, facts in entries:
        if name in (".", ".."):
            continue
        full = f"{path.rstrip('/')}/{name}"
        kind = facts.get("type", "")
        if kind == "dir" and depth < max_depth:
            walk(ftp, full, out, depth + 1, max_depth)
        elif kind == "file":
            out.write(f"{full}\t{facts.get('size', '')}\n")
        else:
            out.write(f"{full}\t[{kind}]\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder")
    ap.add_argument("out")
    ap.add_argument("--user", default="anonymous")
    a = ap.parse_args()
    pw = getpass.getpass(f"Password for {a.user}: ") if a.user != "anonymous" else ""
    ftp = FTP_TLS(HOST, timeout=120)
    ftp.login(a.user, pw)
    ftp.prot_p()
    with open(a.out, "w") as out:
        out.write("path\tsize_bytes\n")
        walk(ftp, a.folder, out)
    ftp.quit()
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
