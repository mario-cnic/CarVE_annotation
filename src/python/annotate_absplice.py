#!/usr/bin/env python3
"""AbSplice-DNA precomputed-score lookup (GRCh38, Heart Left Ventricle primary + max sensitivity).

Reads the tabix-indexed per-chromosome TSVs built from Zenodo record 6408331 v4
(`AbSplice_DNA_hg38_snvs_high_scores.zip`, `score_cutoff=0.01`, 19,713 Ensembl protein-coding genes,
1-based GRCh38 `chr`-prefixed coordinates) by `src/tools/prepare_absplice_scores.py`.

Exact-allele lookup for biallelic SNVs only (indels and multiallelic records get no INFO tag and are
reported as `not_covered` at table parse time, never 0). Because VCF records are gene-agnostic and
overlapping genes can each score the same SNV, every matching `(gene_id, Heart_Left_Ventricle, max)`
entry is preserved in a single INFO tag:

    AbSplice=ENSG00000155657|0.25|0.289[,ENSG...|lv|max,...]

A missing `Heart_Left_Ventricle` value (e.g. a gene in the 19,713 set with no LV SpliceMap column)
is encoded as `.`, never 0. The table parser (`parse_absplice`) matches each VEP transcript row
strictly on its own unversioned `Gene` ENSG.
"""

import argparse
import gzip
import os

import pysam

INFO_TAG = "AbSplice"
INFO_DESC = (
    "AbSplice-DNA v4 (GRCh38, high-scores cutoff 0.01) precomputed SNV scores as "
    "comma-separated ENSG|Heart_Left_Ventricle|max entries; missing LV encoded as '.'"
)
REQUIRED_COLS = (
    "chrom",
    "pos",
    "ref",
    "alt",
    "gene_id",
    "AbSplice_DNA_Heart_Left_Ventricle",
    "AbSplice_DNA_max",
)


def _format_score(raw: str) -> str:
    val = raw.strip()
    if not val or val in (".", "NA", "nan", "NaN"):
        return "."
    float(val)  # validate numeric
    return val


class AbSpliceLookup:
    """Opens `<scores_dir>/<chrom>.tsv.gz` on first use; a missing contig file means no scores."""

    def __init__(self, scores_dir: str):
        if not os.path.isdir(scores_dir):
            raise FileNotFoundError(f"AbSplice scores directory not found: {scores_dir}")
        self.scores_dir = scores_dir
        self._open = {}
        self._columns = None

    def _tabix(self, chrom: str):
        name = chrom if chrom.startswith("chr") else f"chr{chrom}"
        if name == "chrMT":
            name = "chrM"
        if name not in self._open:
            path = os.path.join(self.scores_dir, f"{name}.tsv.gz")
            tbx = pysam.TabixFile(path) if os.path.exists(path) else None
            if tbx is not None and self._columns is None:
                with gzip.open(path, "rt") as fh:
                    header = fh.readline().rstrip("\n").split("\t")
                self._columns = {c: i for i, c in enumerate(header)}
                missing = [c for c in REQUIRED_COLS if c not in self._columns]
                if missing:
                    raise ValueError(f"{path}: header lacks AbSplice columns {missing}")
            self._open[name] = (tbx, name)
        return self._open[name]

    def lookup(self, chrom: str, pos: int, ref: str, alt: str):
        """Return sorted list of `(gene_id, lv_str, max_str)` for an exact SNV match, or None."""
        if len(ref) != 1 or len(alt) != 1:
            return None
        tbx, name = self._tabix(chrom)
        if tbx is None or name not in tbx.contigs:
            return None
        ref_u, alt_u = ref.upper(), alt.upper()
        c_pos = self._columns["pos"]
        c_ref = self._columns["ref"]
        c_alt = self._columns["alt"]
        c_gene = self._columns["gene_id"]
        c_lv = self._columns["AbSplice_DNA_Heart_Left_Ventricle"]
        c_max = self._columns["AbSplice_DNA_max"]

        by_gene = {}
        for row in tbx.fetch(name, pos - 1, pos):
            f = row.split("\t")
            if int(f[c_pos]) != pos or f[c_ref].upper() != ref_u or f[c_alt].upper() != alt_u:
                continue
            gid = f[c_gene].strip().split(".")[0]
            lv_s = _format_score(f[c_lv])
            mx_s = _format_score(f[c_max])
            if gid not in by_gene:
                by_gene[gid] = (lv_s, mx_s)
            else:
                prev_lv, prev_mx = by_gene[gid]
                prev_key = (
                    float(prev_lv) if prev_lv != "." else -1.0,
                    float(prev_mx) if prev_mx != "." else -1.0,
                )
                cur_key = (
                    float(lv_s) if lv_s != "." else -1.0,
                    float(mx_s) if mx_s != "." else -1.0,
                )
                if cur_key > prev_key:
                    by_gene[gid] = (lv_s, mx_s)

        if not by_gene:
            return None
        return [(gid, by_gene[gid][0], by_gene[gid][1]) for gid in sorted(by_gene)]

    def close(self):
        for tbx, _ in self._open.values():
            if tbx is not None:
                tbx.close()


def annotate_absplice_vcf(in_vcf: str, out_vcf: str, scores_dir: str):
    lookup = AbSpliceLookup(scores_dir)
    in_v = pysam.VariantFile(in_vcf)
    header = in_v.header
    if INFO_TAG not in header.info:
        header.info.add(INFO_TAG, ".", "String", INFO_DESC)
    out_v = pysam.VariantFile(out_vcf, "w", header=header)
    total = scored = 0
    for rec in in_v:
        total += 1
        if rec.alts and len(rec.alts) == 1:
            entries = lookup.lookup(rec.chrom, rec.pos, rec.ref, rec.alts[0])
            if entries is not None:
                rec.info[INFO_TAG] = [f"{gid}|{lv}|{mx}" for gid, lv, mx in entries]
                scored += 1
        out_v.write(rec)
    in_v.close()
    out_v.close()
    lookup.close()
    print(f"AbSplice lookup completed. Total: {total}, matched SNVs: {scored}")


def main():
    parser = argparse.ArgumentParser(
        description="AbSplice-DNA v4 precomputed-score lookup (GRCh38, Heart Left Ventricle + max)"
    )
    parser.add_argument("input_vcf")
    parser.add_argument("output_vcf")
    parser.add_argument(
        "--scores-dir",
        required=True,
        help="Directory holding per-chrom AbSplice chrN.tsv.gz + .tbi (from prepare_absplice_scores.py)",
    )
    args = parser.parse_args()
    annotate_absplice_vcf(args.input_vcf, args.output_vcf, args.scores_dir)


if __name__ == "__main__":
    main()
