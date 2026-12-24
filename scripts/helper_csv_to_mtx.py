#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Low-memory (<40 MB RAM) streaming converter from dense gzipped CSV/TSV UMI matrix
(genes x cells) to MatrixMarket (.mtx) + genes.txt + barcodes.txt for Seurat.
"""

import argparse
import gzip
import os


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--max-cells", type=int, default=8500)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    mtx_body = os.path.join(args.outdir, "triplets.tmp")
    mtx_out = os.path.join(args.outdir, "matrix.mtx")
    genes_out = os.path.join(args.outdir, "genes.txt")
    bars_out = os.path.join(args.outdir, "barcodes.txt")

    if os.path.exists(mtx_out) and os.path.getsize(mtx_out) > 1000:
        return

    seen_genes = set()
    genes = []
    nnz = 0

    with gzip.open(args.input, "rt", encoding="utf-8", errors="replace") as fin, open(mtx_body, "w", encoding="utf-8") as fbody:
        hdr = fin.readline().rstrip("\r\n")
        sep = "," if hdr.count(",") > hdr.count("\t") else "\t"
        parts = [p.strip('"') for p in hdr.split(sep)]
        barcodes = parts[1 : 1 + args.max_cells]
        ncols = len(barcodes)

        for line in fin:
            arr = line.rstrip("\r\n").split(sep)
            if len(arr) < 2:
                continue
            g = arr[0].strip('"').strip()
            if not g or g in seen_genes:
                continue
            seen_genes.add(g)
            genes.append(g)
            r_idx = len(genes)
            lim = min(len(arr) - 1, ncols)
            for c_idx in range(1, lim + 1):
                v = arr[c_idx]
                if v and v != "0" and v != "0.0":
                    try:
                        iv = int(float(v))
                    except ValueError:
                        continue
                    if iv != 0:
                        fbody.write(f"{r_idx} {c_idx} {iv}\n")
                        nnz += 1

    with open(genes_out, "w", encoding="utf-8") as fg:
        fg.write("\n".join(genes) + "\n")
    with open(bars_out, "w", encoding="utf-8") as fb:
        fb.write("\n".join(barcodes) + "\n")

    with open(mtx_out, "w", encoding="utf-8") as fm, open(mtx_body, "r", encoding="utf-8") as fbody:
        fm.write("%%MatrixMarket matrix coordinate integer general\n")
        fm.write(f"{len(genes)} {len(barcodes)} {nnz}\n")
        while True:
            chunk = fbody.read(1024 * 1024)
            if not chunk:
                break
            fm.write(chunk)

    os.remove(mtx_body)
    print(f"[helper_csv_to_mtx] Converted {len(genes)} genes x {len(barcodes)} cells ({nnz} nonzeros)")


if __name__ == "__main__":
    main()
