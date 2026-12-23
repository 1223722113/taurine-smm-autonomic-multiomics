#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Low-memory (<20 MB RAM) streaming filter for compressed GWAS summary statistics (.tsv.gz / .txt.gz).
Supports three modes:
  --mode pval   --max-p 1e-5
  --mode snps   --snps path/to/snps.txt
  --mode window --regions 3:14302564:14589349,12:120621:364195
"""

import argparse
from contextlib import contextmanager
import gzip
import os
import shutil
import subprocess
import sys

SNP_CANDS = ["hm_rsid", "rs_id", "rsid", "RSID", "SNP", "variant_id", "MarkerName"]
PVAL_CANDS = ["p_value", "pval", "P", "P-value", "P_value", "p"]
CHR_CANDS = ["hm_chrom", "chromosome", "chr", "CHR", "Chr"]
POS_CANDS = ["hm_pos", "base_pair_location", "pos", "BP", "POS", "Pos_b37"]


def pick_idx(cols, cands):
    col_map = {c: i for i, c in enumerate(cols)}
    for cand in cands:
        if cand in col_map:
            return col_map[cand]
    lower_map = {c.lower(): i for i, c in enumerate(cols)}
    for cand in cands:
        if cand.lower() in lower_map:
            return lower_map[cand.lower()]
    return -1


@contextmanager
def open_maybe_gz(path):
    if path.endswith(".gz") and shutil.which("gzip"):
        proc = subprocess.Popen(
            ["gzip", "-dc", path],
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
            encoding="utf-8",
            errors="replace",
            bufsize=1024 * 1024,
        )
        try:
            yield proc.stdout
        finally:
            if proc.stdout:
                proc.stdout.close()
            proc.terminate()
            proc.wait()
    elif path.endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            yield fh
    else:
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            yield fh


def detect_delim(header_line):
    if "\t" in header_line:
        return "\t"
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=["pval", "snps", "window"])
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--max-p", type=float, default=1e-5)
    ap.add_argument("--snps", default="")
    ap.add_argument("--regions", default="")
    args = ap.parse_args()

    if not os.path.exists(args.input):
        sys.exit(2)

    target_snps = set()
    if args.mode == "snps":
        with open(args.snps, "r", encoding="utf-8") as sf:
            for line in sf:
                s = line.strip()
                if s:
                    target_snps.add(s)

    windows = []
    if args.mode == "window":
        for part in args.regions.split(","):
            part = part.strip()
            if not part:
                continue
            c, st, en = part.split(":")
            windows.append((c.lower().replace("chr", ""), int(st), int(en)))

    with open_maybe_gz(args.input) as fin, open(args.output, "w", encoding="utf-8") as fout:
        header = fin.readline()
        if not header:
            return
        delim = detect_delim(header)
        cols = [c.strip() for c in (header.rstrip("\r\n").split("\t") if delim == "\t" else header.strip().split())]
        fout.write("\t".join(cols) + "\n")

        snp_idx = pick_idx(cols, SNP_CANDS)
        alt_snp_idx = cols.index("rsid") if ("rsid" in cols and snp_idx != cols.index("rsid")) else -1
        pval_idx = pick_idx(cols, PVAL_CANDS)
        chr_idx = pick_idx(cols, CHR_CANDS)
        pos_idx = pick_idx(cols, POS_CANDS)

        for line in fin:
            parts = line.rstrip("\r\n").split("\t") if delim == "\t" else line.strip().split()
            if len(parts) < len(cols):
                continue

            if args.mode == "pval":
                if pval_idx < 0:
                    continue
                try:
                    pv = float(parts[pval_idx])
                except ValueError:
                    continue
                if pv <= args.max_p:
                    fout.write("\t".join(parts[: len(cols)]) + "\n")

            elif args.mode == "snps":
                if snp_idx < 0:
                    continue
                rs = parts[snp_idx].strip()
                if (not rs or rs == "NA") and alt_snp_idx >= 0:
                    rs = parts[alt_snp_idx].strip()
                if rs in target_snps:
                    fout.write("\t".join(parts[: len(cols)]) + "\n")

            elif args.mode == "window":
                if chr_idx < 0 or pos_idx < 0:
                    continue
                ch = parts[chr_idx].strip().lower().replace("chr", "")
                try:
                    ps = int(float(parts[pos_idx]))
                except ValueError:
                    continue
                for wc, wst, wen in windows:
                    if ch == wc and wst <= ps <= wen:
                        fout.write("\t".join(parts[: len(cols)]) + "\n")
                        break


if __name__ == "__main__":
    main()
