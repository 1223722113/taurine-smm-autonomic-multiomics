#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Stream eQTLGen Phase I cis-eQTLs (Vosa et al., 2021, Nat Genet; N=31,684 Whole Blood)
and official Allele Frequencies for a target Ensembl gene (default ENSG00000131389, SLC6A6),
then compute exact Zhu et al. (2016, Nat Genet) Z-to-Beta and SE estimates.
Runs in ~10-15s on datacenter connections using <30 MB RAM without storing 550 MB raw files.
"""

import argparse
import gzip
import math
import os
import sys
import urllib.request

CIS_URL = (
    "https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/"
    "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"
)
AF_URL = (
    "https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/"
    "2018-07-18_SNP_AF_for_AlleleB_combined_allele_counts_and_MAF_pos_added.txt.gz"
)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gene-id", default="ENSG00000131389")
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    out_dir = os.path.dirname(os.path.abspath(args.output))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    target_bytes = args.gene_id.encode("ascii")
    print(f"[eQTLGen] Streaming cis-eQTLs (N=31,684) for {args.gene_id}...", flush=True)
    req = urllib.request.Request(CIS_URL, headers={"User-Agent": "Mozilla/5.0"})
    cis_rows = []
    with urllib.request.urlopen(req, timeout=600) as resp:
        with gzip.GzipFile(fileobj=resp) as gz:
            hdr = gz.readline().decode("utf-8").strip().split("\t")
            g_idx = hdr.index("Gene")
            for raw_line in gz:
                if target_bytes in raw_line:
                    cols = raw_line.decode("utf-8").strip().split("\t")
                    if len(cols) == len(hdr) and cols[g_idx] == args.gene_id:
                        cis_rows.append(dict(zip(hdr, cols)))

    print(f"[eQTLGen] Extracted {len(cis_rows)} FDR<0.05 cis-eQTL rows for {args.gene_id}.", flush=True)
    if not cis_rows:
        sys.exit(1)

    snp_set = {r["SNP"] for r in cis_rows}
    print(f"[eQTLGen] Streaming Allele Frequencies for {len(snp_set)} SNPs...", flush=True)
    req2 = urllib.request.Request(AF_URL, headers={"User-Agent": "Mozilla/5.0"})
    af_map = {}
    with urllib.request.urlopen(req2, timeout=600) as resp2:
        with gzip.GzipFile(fileobj=resp2) as gz2:
            af_hdr = gz2.readline().decode("utf-8").strip().split("\t")
            idx_a = af_hdr.index("AlleleA")
            idx_b = af_hdr.index("AlleleB")
            idx_f = af_hdr.index("AlleleB_all")
            for raw_line in gz2:
                tab = raw_line.find(b"\t")
                if tab > 0:
                    s_id = raw_line[:tab].decode("ascii", errors="ignore")
                    if s_id in snp_set:
                        parts = raw_line.decode("utf-8").strip().split("\t")
                        if len(parts) > max(idx_a, idx_b, idx_f):
                            af_map[s_id] = (parts[idx_a], parts[idx_b], parts[idx_f])

    print(f"[eQTLGen] Matched {len(af_map)} SNPs in Allele Frequency table.", flush=True)
    out_cols = [
        "SNP", "SNPChr", "SNPPos_b37", "AssessedAllele", "OtherAllele",
        "EAF", "Zscore", "Beta", "SE", "Pvalue", "FDR", "NrSamples", "F_stat",
    ]
    parsed = []
    for r in cis_rows:
        s_id = r["SNP"]
        if s_id not in af_map:
            continue
        a_al, b_al, b_freq_str = af_map[s_id]
        try:
            b_freq = float(b_freq_str)
            z = float(r["Zscore"])
            n = float(r["NrSamples"])
            pv = float(r["Pvalue"])
            fdr = float(r["FDR"])
        except ValueError:
            continue
        if r["AssessedAllele"] == b_al:
            eaf = b_freq
        elif r["AssessedAllele"] == a_al:
            eaf = 1.0 - b_freq
        else:
            continue
        if not (0.005 < eaf < 0.995) or n <= 0:
            continue
        denom = math.sqrt(2.0 * eaf * (1.0 - eaf) * (n + z * z))
        if denom <= 0:
            continue
        beta = z / denom
        se = 1.0 / denom
        f_stat = (beta / se) ** 2
        parsed.append((
            pv,
            [
                s_id, r["SNPChr"], r["SNPPos"], r["AssessedAllele"], r["OtherAllele"],
                f"{eaf:.6f}", f"{z:.6f}", f"{beta:.8f}", f"{se:.8f}",
                f"{pv:.6e}", f"{fdr:.6e}", f"{int(round(n))}", f"{f_stat:.3f}",
            ],
        ))

    parsed.sort(key=lambda x: x[0])
    with open(args.output, "w", encoding="utf-8") as fout:
        fout.write("\t".join(out_cols) + "\n")
        for _, row in parsed:
            fout.write("\t".join(row) + "\n")

    print(f"[eQTLGen] Saved {len(parsed)} harmonized SLC6A6 cis-eQTL SNPs to {args.output}", flush=True)


if __name__ == "__main__":
    main()
