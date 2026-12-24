#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Pure-Python remote Tabix (.tbi) + BGZF range slicer (ZERO external dependencies).
Supports dual-protocol Anonymous FTP (port 21 RETR + REST) and HTTPS/HTTP Range
requests so it works reliably on Colab Ubuntu even when system `tabix` lacks libcurl
or EBI resets TLS/HTTP connections.
"""

import argparse
import ftplib
import gzip
import io
import os
import struct
import sys
import time
import urllib.parse
import urllib.request
import zlib


def ftp_get_bytes(ftp_host, remote_path, byte_range=None, timeout=30):
    ftp = ftplib.FTP()
    ftp.connect(ftp_host, 21, timeout=timeout)
    ftp.login()
    ftp.set_pasv(True)
    ftp.voidcmd("TYPE I")
    rest_off = byte_range[0] if (byte_range is not None and byte_range[0] > 0) else None
    need_len = (byte_range[1] - byte_range[0] + 1) if byte_range is not None else None
    sock = ftp.transfercmd(f"RETR {remote_path}", rest=rest_off)
    sock.settimeout(timeout)
    chunks = []
    got = 0
    while True:
        to_read = 65536 if need_len is None else min(65536, need_len - got)
        if to_read <= 0:
            break
        buf = sock.recv(to_read)
        if not buf:
            break
        chunks.append(buf)
        got += len(buf)
    sock.close()
    try:
        ftp.quit()
    except Exception:
        try:
            ftp.close()
        except Exception:
            pass
    return b"".join(chunks)


def http_get_bytes(url, byte_range=None, timeout=30):
    headers = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) GWAS-eQTL-Slicer/3.1"}
    if byte_range is not None:
        headers["Range"] = f"bytes={byte_range[0]}-{byte_range[1]}"
    req = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = resp.read()
        if byte_range is not None and getattr(resp, "status", 200) == 200:
            return data[byte_range[0] : byte_range[1] + 1]
        return data


def fetch_bytes_resilient(url, byte_range=None, timeout=35):
    parsed = urllib.parse.urlparse(url)
    is_ebi = parsed.hostname == "ftp.ebi.ac.uk"
    http_alt = url.replace("https://", "http://", 1) if url.startswith("https://") else url
    last_err = None
    for attempt in range(1, 7):
        try:
            if is_ebi and attempt % 3 == 1:
                return ftp_get_bytes("ftp.ebi.ac.uk", parsed.path, byte_range=byte_range, timeout=timeout)
            elif attempt % 3 == 2:
                return http_get_bytes(url, byte_range=byte_range, timeout=timeout)
            else:
                return http_get_bytes(http_alt, byte_range=byte_range, timeout=timeout)
        except Exception as exc:
            last_err = exc
            time.sleep(min(10, 2 * attempt))
    raise RuntimeError(f"Failed to fetch {url} (range={byte_range}) after 6 attempts: {last_err}")


def iter_bgzf_blocks(raw_bytes):
    pos = 0
    n = len(raw_bytes)
    while pos + 18 <= n:
        if raw_bytes[pos : pos + 2] != b"\x1f\x8b":
            nxt = raw_bytes.find(b"\x1f\x8b\x08\x04", pos + 1)
            if nxt < 0:
                break
            pos = nxt
            continue
        flg = raw_bytes[pos + 3]
        bsize = None
        hdr_end = pos + 10
        if flg & 4:
            if hdr_end + 2 > n:
                break
            xlen = struct.unpack("<H", raw_bytes[hdr_end : hdr_end + 2])[0]
            sub = raw_bytes[hdr_end + 2 : hdr_end + 2 + xlen]
            hdr_end += 2 + xlen
            sp = 0
            while sp + 4 <= len(sub):
                si1, si2, slen = struct.unpack("<BBH", sub[sp : sp + 4])
                if si1 == 66 and si2 == 67 and slen == 2:
                    bsize = struct.unpack("<H", sub[sp + 4 : sp + 6])[0] + 1
                sp += 4 + slen
        if bsize is None or pos + bsize > n:
            break
        cdata = raw_bytes[hdr_end : pos + bsize - 8]
        try:
            yield pos, zlib.decompress(cdata, -15)
        except zlib.error:
            pass
        pos += bsize


def reg2bins(beg, end):
    end = max(beg, end - 1)
    bins = [0]
    for shift, offset in [(26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)]:
        for k in range(offset + (beg >> shift), offset + (end >> shift) + 1):
            bins.append(k)
    return set(bins)


def parse_tbi_and_range(tbi_raw, target_chrom, start_pos, end_pos):
    data = gzip.decompress(tbi_raw)
    buf = io.BytesIO(data)
    magic = buf.read(4)
    if magic != b"TBI\x01":
        raise ValueError(f"Invalid TBI magic: {magic!r}")
    n_ref, fmt, col_seq, col_beg, col_end, meta_char, skip_lines, l_nm = struct.unpack("<iiiiiiii", buf.read(32))
    names_raw = buf.read(l_nm)
    seq_names = [s.decode("utf-8") for s in names_raw.split(b"\x00") if s]

    norm_map = {nm.lower().replace("chr", ""): idx for idx, nm in enumerate(seq_names)}
    t_idx = norm_map.get(target_chrom.lower().replace("chr", ""), -1)
    if t_idx < 0:
        raise ValueError(f"Chromosome {target_chrom} not in TBI sequences: {seq_names}")

    wanted_bins = reg2bins(max(0, start_pos - 1), max(start_pos, end_pos))
    cand_chunks = []
    lin_offsets = []

    for ref_i in range(n_ref):
        n_bin = struct.unpack("<i", buf.read(4))[0]
        for _ in range(n_bin):
            bin_id, n_chunk = struct.unpack("<Ii", buf.read(8))
            chunks_raw = buf.read(16 * n_chunk)
            if ref_i == t_idx and bin_id in wanted_bins:
                for ck_i in range(n_chunk):
                    cnk_beg, cnk_end = struct.unpack("<QQ", chunks_raw[16 * ck_i : 16 * (ck_i + 1)])
                    cand_chunks.append((cnk_beg, cnk_end))
        n_intv = struct.unpack("<i", buf.read(4))[0]
        lin_raw = buf.read(8 * n_intv)
        if ref_i == t_idx and n_intv > 0:
            lin_offsets = list(struct.unpack(f"<{n_intv}Q", lin_raw))

    if not cand_chunks:
        return None

    min_voff = 0
    if lin_offsets:
        beg_idx = min(len(lin_offsets) - 1, max(0, (start_pos - 1) >> 14))
        for j in range(beg_idx, -1, -1):
            if lin_offsets[j] > 0:
                min_voff = lin_offsets[j]
                break

    filtered = [(cb, ce) for (cb, ce) in cand_chunks if ce > min_voff]
    if not filtered:
        return None

    min_coffset = min(cb >> 16 for (cb, _) in filtered)
    if (min_voff >> 16) > min_coffset:
        min_coffset = min_voff >> 16

    max_coffset = max(ce >> 16 for (_, ce) in filtered)
    # Trim upper bound via linear index for position-sorted tabix archives (parent bins 0/1 can span entire chr)
    if lin_offsets:
        end_idx = (end_pos >> 14) + 3
        for j in range(end_idx, len(lin_offsets)):
            if lin_offsets[j] > 0:
                upper_coff = lin_offsets[j] >> 16
                if upper_coff >= min_coffset and upper_coff < max_coffset:
                    max_coffset = upper_coff
                break

    # Include +196 KB (3 full 64 KB BGZF blocks) safety margin past max_coffset
    return (min_coffset, max_coffset + 196608)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--url", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--start", type=int, required=True)
    ap.add_argument("--end", type=int, required=True)
    ap.add_argument("--gene-id", default="")
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)

    tbi_raw = fetch_bytes_resilient(args.url + ".tbi")
    br = parse_tbi_and_range(tbi_raw, args.chrom, args.start, args.end)

    # Fetch first 64 KB for header line
    hdr_raw = fetch_bytes_resilient(args.url, (0, 65535))
    hdr_text = b"".join(blk for _, blk in iter_bgzf_blocks(hdr_raw)).decode("utf-8", errors="replace")
    header_line = hdr_text.splitlines()[0]
    cols = header_line.split("\t")
    chr_col = cols.index("chromosome") if "chromosome" in cols else 1
    pos_col = cols.index("position") if "position" in cols else 2
    gid_col = cols.index("gene_id") if "gene_id" in cols else -1
    mti_col = cols.index("molecular_trait_id") if "molecular_trait_id" in cols else -1

    kept_lines = [header_line]
    if br is not None:
        slice_raw = fetch_bytes_resilient(args.url, br)
        full_txt = b"".join(blk for _, blk in iter_bgzf_blocks(slice_raw)).decode("utf-8", errors="replace")
        ncols = len(cols)
        t_chr = args.chrom.lower().replace("chr", "")
        for ln in full_txt.splitlines():
            parts = ln.split("\t")
            if len(parts) != ncols:
                continue
            if parts[chr_col].lower().replace("chr", "") != t_chr:
                continue
            try:
                ps = int(parts[pos_col])
            except ValueError:
                continue
            if args.start <= ps <= args.end:
                if not args.gene_id:
                    kept_lines.append(ln)
                else:
                    g_ok = (gid_col >= 0 and parts[gid_col] == args.gene_id) or (mti_col >= 0 and parts[mti_col] == args.gene_id)
                    if g_ok:
                        kept_lines.append(ln)

    with open(args.output, "w", encoding="utf-8", newline="\n") as fout:
        fout.write("\n".join(kept_lines) + "\n")
    range_kb = ((br[1] - br[0] + 1) / 1024.0) if br is not None else 0.0
    print(f"[helper_remote_tabix] {args.url.split('/')[-1]} (slice={range_kb:.1f} KB) -> {len(kept_lines) - 1} rows matched", flush=True)


if __name__ == "__main__":
    main()
