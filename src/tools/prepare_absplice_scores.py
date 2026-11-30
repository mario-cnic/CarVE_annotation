#!/usr/bin/env python3
"""Build a coordinate-sorted, tabix-indexed GRCh38 lookup directory from the
Zenodo AbSplice-DNA high-scores zip (`AbSplice_DNA_hg38_snvs_high_scores.zip`).

Reads `AbSplice_DNA_hg38_snvs_high_scores/score_cutoff=0.01/ENSG*.tsv.gz`
directly from the zip without unpacking all 59,143 entries, extracts the 7
columns needed by Module 2 (`chrom`, `pos`, `ref`, `alt`, `gene_id`,
`AbSplice_DNA_Heart_Left_Ventricle`, `AbSplice_DNA_max`), sorts each chromosome
by `(pos, ref, alt, gene_id)`, bgzip-compresses and tabix-indexes (`-S 1 -s 1 -b 2 -e 2`),
and writes `covered_genes.tsv` (all 19,713 protein-coding ENSG IDs with a flag
for whether the gene has Heart_Left_Ventricle coverage) plus `manifest.json`.
"""

import argparse
import datetime
import gzip
import hashlib
import json
import os
import tempfile
import zipfile
from collections import defaultdict

import pysam

LV_COL = "AbSplice_DNA_Heart_Left_Ventricle"
MAX_COL = "AbSplice_DNA_max"
OUT_HEADER = "chrom\tpos\tref\talt\tgene_id\tAbSplice_DNA_Heart_Left_Ventricle\tAbSplice_DNA_max\n"


def file_md5(path: str) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build_absplice_index(zip_path: str, out_dir: str, cutoff: str = "0.01", compute_md5: bool = True) -> dict:
    if os.path.exists(out_dir) and os.listdir(out_dir):
        raise FileExistsError(f"Output directory already exists and is non-empty: {out_dir}")
    os.makedirs(out_dir, exist_ok=True)

    prefix = f"AbSplice_DNA_hg38_snvs_high_scores/score_cutoff={cutoff}/"
    genes_info = []
    chrom_rows = defaultdict(list)
    total_rows = 0
    genes_with_lv = 0
    genes_without_lv = 0

    with zipfile.ZipFile(zip_path, "r") as zf:
        members = sorted(
            n for n in zf.namelist()
            if n.startswith(prefix) and n.endswith(".tsv.gz")
        )
        if not members:
            raise ValueError(f"No gene TSVs found under {prefix} in {zip_path}")

        for idx, member in enumerate(members, 1):
            fname = os.path.basename(member)
            ensg_from_name = fname[:-len(".tsv.gz")].split(".")[0]
            with zf.open(member) as raw, gzip.open(raw, "rt") as fh:
                hdr_line = fh.readline().rstrip("\n")
                if not hdr_line:
                    genes_without_lv += 1
                    genes_info.append((ensg_from_name, 0, 0))
                    continue
                header = hdr_line.split("\t")
                col_idx = {c: i for i, c in enumerate(header)}
                for req in ("chrom", "pos", "ref", "alt", "gene_id", MAX_COL):
                    if req not in col_idx:
                        raise ValueError(f"{member}: missing required column {req}")
                c_chrom = col_idx["chrom"]
                c_pos = col_idx["pos"]
                c_ref = col_idx["ref"]
                c_alt = col_idx["alt"]
                c_gene = col_idx["gene_id"]
                c_lv = col_idx.get(LV_COL)
                c_max = col_idx[MAX_COL]

                has_lv = 1 if c_lv is not None else 0
                if has_lv:
                    genes_with_lv += 1
                else:
                    genes_without_lv += 1

                n_gene_rows = 0
                for line in fh:
                    if not line.strip():
                        continue
                    parts = line.rstrip("\n").split("\t")
                    chrom = parts[c_chrom]
                    pos = int(parts[c_pos])
                    ref = parts[c_ref].upper()
                    alt = parts[c_alt].upper()
                    gene_id = parts[c_gene].split(".")[0]
                    lv_val = parts[c_lv] if c_lv is not None else ""
                    if lv_val in ("NA", "nan", "NaN"):
                        lv_val = ""
                    max_val = parts[c_max]
                    if max_val in ("NA", "nan", "NaN"):
                        max_val = ""
                    chrom_rows[chrom].append((pos, ref, alt, gene_id, lv_val, max_val))
                    n_gene_rows += 1
                    total_rows += 1

                genes_info.append((ensg_from_name, has_lv, n_gene_rows))

            if idx % 5000 == 0:
                print(f"Processed {idx}/{len(members)} gene files ({total_rows:,} rows)...", flush=True)

    print(f"Finished reading {len(members)} gene files: {total_rows:,} rows across {len(chrom_rows)} contigs.", flush=True)

    # Write covered_genes.tsv
    genes_path = os.path.join(out_dir, "covered_genes.tsv")
    genes_info.sort(key=lambda x: x[0])
    with open(genes_path, "w") as gfh:
        gfh.write("gene_id\thas_lv_column\tn_variants\n")
        for gid, has_lv, nvar in genes_info:
            gfh.write(f"{gid}\t{has_lv}\t{nvar}\n")

    # Write sorted, bgzip-compressed, tabix-indexed per-chromosome TSVs
    chrom_counts = {}
    with tempfile.TemporaryDirectory(prefix="absplice_sort_") as tmpdir:
        for chrom in sorted(chrom_rows.keys()):
            rows = chrom_rows[chrom]
            rows.sort(key=lambda r: (r[0], r[1], r[2], r[3]))
            plain_path = os.path.join(tmpdir, f"{chrom}.tsv")
            with open(plain_path, "w") as out:
                out.write(OUT_HEADER)
                for pos, ref, alt, gid, lv_val, max_val in rows:
                    out.write(f"{chrom}\t{pos}\t{ref}\t{alt}\t{gid}\t{lv_val}\t{max_val}\n")
            gz_path = os.path.join(out_dir, f"{chrom}.tsv.gz")
            pysam.tabix_compress(plain_path, gz_path, force=True)
            pysam.tabix_index(gz_path, seq_col=0, start_col=1, end_col=1, line_skip=1, force=True)
            chrom_counts[chrom] = len(rows)
            print(f"  Indexed {chrom}: {len(rows):,} rows -> {os.path.basename(gz_path)}", flush=True)

    manifest = {
        "source_zip": os.path.abspath(zip_path),
        "source_zip_md5": file_md5(zip_path) if compute_md5 else None,
        "score_cutoff": cutoff,
        "assembly": "GRCh38",
        "coordinates": "1-based",
        "contig_prefix": "chr",
        "total_genes": len(genes_info),
        "genes_with_lv_column": genes_with_lv,
        "genes_without_lv_column": genes_without_lv,
        "total_rows": total_rows,
        "contigs": chrom_counts,
        "built_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }
    manifest_path = os.path.join(out_dir, "manifest.json")
    with open(manifest_path, "w") as mfh:
        json.dump(manifest, mfh, indent=2)
        mfh.write("\n")

    print(f"Done. Wrote manifest to {manifest_path}", flush=True)
    return manifest


def main():
    parser = argparse.ArgumentParser(description="Build tabix-indexed GRCh38 AbSplice lookup from Zenodo high-scores zip")
    parser.add_argument("--zip", required=True, help="Path to AbSplice_DNA_hg38_snvs_high_scores.zip")
    parser.add_argument("--out-dir", required=True, help="New output directory for per-chrom TSV.gz + .tbi + covered_genes.tsv")
    parser.add_argument("--cutoff", default="0.01", help="Score cutoff subfolder inside zip (default: 0.01)")
    parser.add_argument("--skip-md5", action="store_true", help="Skip computing source zip MD5")
    args = parser.parse_args()
    build_absplice_index(args.zip, args.out_dir, cutoff=args.cutoff, compute_md5=not args.skip_md5)


if __name__ == "__main__":
    main()
