#!/usr/bin/env python3
"""Per-transcript splice-site coordinates (genomic), for masking SpliceAI scores in parse_spliceai_custom.

Input: a GENCODE GTF (GENCODE 45 = the gene models of the VEP 111 cache). Every transcript with exons is kept,
coding or not, because VEP reports lncRNA, NMD and retained-intron transcripts as the row's Feature.

Output TSV, one row per transcript:
  transcript_id        ENST without version (VEP's Feature)
  transcript_version   GENCODE version
  gene_id              ENSG without version
  chrom, strand
  n_exons              exons in the transcript
  acceptors            1-based genomic position of the first base of exons 2..n (transcript order), ascending, comma-separated
  donors               1-based genomic position of the last base of exons 1..n-1 (transcript order), ascending, comma-separated
The first-exon start (TSS) and last-exon end (TES) are not splice sites and are excluded. A single-exon transcript
has empty acceptors and donors. A manifest (<out>.manifest.json) records the GTF path and sha256, counts and the
output sha256. Read-only on the input.
"""
import argparse, gzip, io, json, re, sys
from datetime import datetime, timezone

from build_transcript_exon_table import sha256

COLUMNS = ["transcript_id", "transcript_version", "gene_id", "chrom", "strand", "n_exons", "acceptors", "donors"]
_TX, _GENE = re.compile(r'transcript_id "([^"]+)"'), re.compile(r'gene_id "([^"]+)"')


def read_exons(path):
    """{transcript_id: {chrom, strand, gene, exons[(start, end)]}} from the exon lines (1-based inclusive)."""
    tx = {}
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t", 8)
            if len(f) < 9 or f[2] != "exon":
                continue
            mt, mg = _TX.search(f[8]), _GENE.search(f[8])
            if not mt or not mg:
                continue
            r = tx.setdefault(mt.group(1), {"chrom": f[0], "strand": f[6], "gene": mg.group(1), "exons": []})
            r["exons"].append((int(f[3]), int(f[4])))
    return tx


def splice_sites(exons, strand):
    """(acceptors, donors) as sorted lists of genomic positions."""
    ex = sorted(exons)
    if len(ex) < 2:
        return [], []
    if strand == "+":
        return sorted(s for s, _ in ex[1:]), sorted(e for _, e in ex[:-1])
    return sorted(e for _, e in ex[:-1]), sorted(s for s, _ in ex[1:])


def build_row(tid, r):
    acc, don = splice_sites(r["exons"], r["strand"])
    base, _, version = tid.partition(".")
    return {"transcript_id": base, "transcript_version": version, "gene_id": r["gene"].partition(".")[0],
            "chrom": r["chrom"], "strand": r["strand"], "n_exons": len(r["exons"]),
            "acceptors": ",".join(map(str, acc)), "donors": ",".join(map(str, don))}


def write_table(out, rows):
    out.write("\t".join(COLUMNS) + "\n")
    for x in rows:
        out.write("\t".join(str(x[c]) for c in COLUMNS) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gtf", required=True, help="GENCODE GTF (gzipped or plain)")
    ap.add_argument("--out", required=True, help="output TSV (gzipped, reproducibly, when it ends in .gz)")
    args = ap.parse_args(argv)

    tx = read_exons(args.gtf)
    rows = sorted((build_row(t, r) for t, r in tx.items()), key=lambda x: x["transcript_id"])
    ids = [x["transcript_id"] for x in rows]
    if len(ids) != len(set(ids)):
        sys.exit("duplicate unversioned transcript IDs (PAR_Y copies?); refusing to write an ambiguous table")
    with open(args.out, "wb") as sink:
        raw = gzip.GzipFile(filename="", fileobj=sink, mode="wb", mtime=0) if args.out.endswith(".gz") else sink
        with io.TextIOWrapper(raw, encoding="utf-8", newline="\n") as out:
            write_table(out, rows)

    manifest = {
        "built": datetime.now(timezone.utc).astimezone().isoformat(timespec="seconds"),
        "gtf": args.gtf,
        "gtf_sha256": sha256(args.gtf),
        "transcripts": len(rows),
        "single_exon": sum(x["n_exons"] == 1 for x in rows),
        "out_sha256": sha256(args.out),
        "argv": sys.argv,
    }
    with open(args.out + ".manifest.json", "w") as fh:
        json.dump(manifest, fh, indent=1)
    print(f"{len(rows)} transcripts ({manifest['single_exon']} single-exon) -> {args.out}")


if __name__ == "__main__":
    main()
