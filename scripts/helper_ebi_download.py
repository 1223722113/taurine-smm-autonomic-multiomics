#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Resilient dual-protocol (Anonymous FTP port 21 + HTTPS Range resume) downloader for EBI GWAS Catalog archives,
with gzip integrity verification and diagnostic stdout logging.
"""

import argparse
import ftplib
import os
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request


def valid_gzip(path, min_bytes):
    if not os.path.exists(path):
        return False
    sz = os.path.getsize(path)
    if sz < min_bytes:
        return False
    if shutil.which("gzip"):
        rc = subprocess.call(["gzip", "-t", path], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        return rc == 0
    return True


def try_ftp_download(ftp_host, remote_path, part_path, min_bytes):
    offset = os.path.getsize(part_path) if os.path.exists(part_path) else 0
    ftp = ftplib.FTP()
    ftp.connect(ftp_host, 21, timeout=30)
    ftp.login()
    ftp.set_pasv(True)
    ftp.voidcmd("TYPE I")
    remote_sz = ftp.size(remote_path)
    if remote_sz and offset >= remote_sz:
        offset = 0
        if os.path.exists(part_path):
            os.remove(part_path)
    mode = "ab" if offset > 0 else "wb"
    sock = ftp.transfercmd(f"RETR {remote_path}", rest=offset if offset > 0 else None)
    sock.settimeout(60)
    got = offset
    with open(part_path, mode) as fh:
        while True:
            buf = sock.recv(1024 * 256)
            if not buf:
                break
            fh.write(buf)
            got += len(buf)
    sock.close()
    try:
        ftp.voidresp()
        ftp.quit()
    except Exception:
        pass
    print(f"[helper_ebi_download] FTP finished {os.path.basename(part_path)}: {got / 1e6:.1f} MB", flush=True)
    return got >= min_bytes


def try_https_download(url, part_path, min_bytes):
    offset = os.path.getsize(part_path) if os.path.exists(part_path) else 0
    headers = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) GWAS-Pipeline/2.0"}
    if offset > 0:
        headers["Range"] = f"bytes={offset}-"
    req = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(req, timeout=60) as resp:
        code = getattr(resp, "status", 200)
        if offset > 0 and code == 200:
            offset = 0
        mode = "ab" if (offset > 0 and code == 206) else "wb"
        got = offset
        with open(part_path, mode) as fh:
            while True:
                buf = resp.read(1024 * 256)
                if not buf:
                    break
                fh.write(buf)
                got += len(buf)
    print(f"[helper_ebi_download] HTTPS finished {os.path.basename(part_path)}: {got / 1e6:.1f} MB", flush=True)
    return got >= min_bytes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--url", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--min-bytes", type=int, default=40000000)
    args = ap.parse_args()

    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
    if valid_gzip(args.output, args.min_bytes):
        return

    if os.path.exists(args.output):
        os.remove(args.output)

    part_path = args.output + ".part"
    parsed = urllib.parse.urlparse(args.url)
    is_ebi = parsed.hostname == "ftp.ebi.ac.uk"

    for attempt in range(1, 9):
        try:
            if is_ebi and attempt % 2 == 1:
                print(f"[helper_ebi_download] Attempt {attempt} (FTP) -> {os.path.basename(args.output)}", flush=True)
                try_ftp_download("ftp.ebi.ac.uk", parsed.path, part_path, args.min_bytes)
            else:
                print(f"[helper_ebi_download] Attempt {attempt} (HTTPS) -> {os.path.basename(args.output)}", flush=True)
                try_https_download(args.url, part_path, args.min_bytes)

            if valid_gzip(part_path, args.min_bytes):
                os.replace(part_path, args.output)
                print(f"[GWAS Verified OK] {os.path.basename(args.output)} ({os.path.getsize(args.output) / 1e6:.1f} MB)", flush=True)
                return
            else:
                sz_now = os.path.getsize(part_path) if os.path.exists(part_path) else 0
                print(f"[helper_ebi_download] Incomplete/invalid gzip after attempt {attempt} (size={sz_now})", flush=True)
                if sz_now >= args.min_bytes:
                    os.remove(part_path)
        except urllib.error.HTTPError as he:
            print(f"[helper_ebi_download] HTTPError {he.code} on attempt {attempt}: {he}", flush=True)
            if he.code == 416 and os.path.exists(part_path):
                os.remove(part_path)
        except Exception as exc:
            print(f"[helper_ebi_download] Error on attempt {attempt}: {type(exc).__name__}: {exc}", flush=True)

        time.sleep(min(20, 3 * attempt))

    sz_final = os.path.getsize(part_path) if os.path.exists(part_path) else 0
    print(f"[helper_ebi_download] FATAL after 8 attempts (part_size={sz_final}): {args.url}", flush=True)
    sys.exit(1)


if __name__ == "__main__":
    main()
