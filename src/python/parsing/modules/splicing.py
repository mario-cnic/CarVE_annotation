"""
Deep Splicing Predictors, Intron Offset Calculation, and RNA-Seq Cohort Annotations.
"""
import re
import numpy as np
import pandas as pd
from . import logger
from .io_qc import apply_rows
from .gene_identity import (
    GeneIdentity, pick_gene_entry, split_entries, strip_version, is_missing, alt_from_locus,
    MATCHED, ALIAS_RESOLVED, NO_ENTRY, NO_ROW_GENE, NOT_APPLICABLE_TRANSCRIPT, AMBIGUOUS, UNRESOLVED,
    NO_PREDICTION, PREDICTOR_ERROR, MATCHED_STRUCTURE,
)

SPLICING_COLUMNS = [
    "SpliceAI_pred_DS_AL",
    "SpliceAI_pred_DS_AG",
    "SpliceAI_pred_DS_DL",
    "SpliceAI_pred_DS_DG",
    "SpliceAI_DS_AL",
    "SpliceAI_DS_AG",
    "SpliceAI_DS_DL",
    "SpliceAI_DS_DG",
]

NEW_SPIP_COLUMNS = {
    "interpretation": "SPiP_interpretation",
    "ci": "SPiP_ci",
    "prediction": "SPiP_prediction",
    "confidence": "SPiP_confidence",
    "score": "SPiP_score",
    "mechanism": "SPiP_mechanism",
    "mut_in_pb": "SPiP_mutInPBarea",
    "delta_esr": "SPiP_deltaESRscore",
    "proba_crypt": "SPiP_probaCryptMut",
    "status": "SPiP_status"
}

NEW_PANGOLIN_COLUMNS = {
    "max_score": "Pangolin_max_score",
    "status": "Pangolin_status"
}

NEW_BRANCHPOINT_COLUMNS = {
    "labranchor_score": "LaBranchoR_score",
    "labranchor_acc_dist": "LaBranchoR_acc_dist",
    "labranchor_status": "LaBranchoR_status",
}
# SpliceAI2 precomputed scores (allele-aware lookup, GENCODE v48 protein-coding genes; informational).
SPLICEAI2_NUMERIC_COLUMNS = ["SpliceAI2_score", "SpliceAI2_DS_AG", "SpliceAI2_DS_AL", "SpliceAI2_DS_DG",
                             "SpliceAI2_DS_DL", "SpliceAI2_DP_AG", "SpliceAI2_DP_AL", "SpliceAI2_DP_DG",
                             "SpliceAI2_DP_DL"]
SPLICEAI2_COLUMNS = SPLICEAI2_NUMERIC_COLUMNS + ["SpliceAI2_strand", "SpliceAI2_status"]
# AbSplice-DNA v4 precomputed SNV high-scores (Heart Left Ventricle primary + max-across-tissues sensitivity).
ABSPLICE_COLUMNS = ["AbSplice_LV", "AbSplice_max", "AbSplice_status"]
# LaBranchoR in silico mutagenesis (allele-aware, SNVs only; informational).
LABRANCHOR_ISM_COLUMNS = ["LaBranchoR_ISM_d_best", "LaBranchoR_ISM_d_max", "LaBranchoR_ISM_dist",
                          "LaBranchoR_ISM_n_3pss", "LaBranchoR_ISM_status"]

# Informational only: normalized MaxEntScan decrease and disruption flag, derived from VEP's
# MaxEntScan_ref/_alt/_diff; both informational.
NEW_MAXENTSCAN_COLUMNS = {
    "pct_decrease": "MaxEntScan_pct_decrease",
    "disrupted": "MaxEntScan_disrupted",
    "status": "MaxEntScan_status",
}
MAXENTSCAN_DISRUPTION_THRESHOLD = 0.15  # >=15% relative decrease from ref to alt


# Field order of the SPiP v2.1 INFO entry, as its VCF header declares it ("Format: 'Alt|varID|...'").
# SPIP_ANNOTATE fails when the header differs (params.spip_info_format, kept equal by a test), and
# parse_spip fails on an entry with another number of fields.
SPIP_FIELDS = (
    "Alt", "varID", "Interpretation", "InterConfident", "SPiPscore", "strand", "gNomen", "varType", "ntChange",
    "ExonInfo", "exonSize", "transcript", "gene", "NearestSS", "DistSS", "RegType", "SPiCEproba", "SPiCEinter_2thr",
    "deltaMES", "BP", "mutInPBarea", "deltaESRscore", "posCryptMut", "sstypeCryptMut", "probaCryptMut",
    "classProbaCryptMut", "nearestSStoCrypt", "nearestPosSStoCrypt", "nearestDistSStoCrypt", "posCryptWT",
    "probaCryptWT", "classProbaCryptWT", "posSSPhysio", "probaSSPhysio", "classProbaSSPhysio", "probaSSPhysioMut",
    "classProbaSSPhysioMut",
)
SPIP_INDEX = {name: i for i, name in enumerate(SPIP_FIELDS)}


def _spip_entries(raw) -> list[list[str]]:
    """Split a SPiP value into entries of SPIP_FIELDS; raises on an entry with another field count."""
    entries = [e.split("|") for e in split_entries(raw)]
    bad = next((f for f in entries if len(f) != len(SPIP_FIELDS)), None)
    if bad is not None:
        raise ValueError(f"SPiP entry has {len(bad)} fields, expected {len(SPIP_FIELDS)} (SPiP v2.1 header): "
                         f"{'|'.join(bad)[:200]}")
    return entries


def _spip_fields(f):
    """Unpack one SPiP entry into the NEW_SPIP_COLUMNS order."""
    interpretation = f[SPIP_INDEX["Interpretation"]]
    ci = f[SPIP_INDEX["InterConfident"]]

    def _num(name):
        try:
            return float(f[SPIP_INDEX[name]]) if f[SPIP_INDEX[name]].strip() != "." else np.nan
        except ValueError:
            return np.nan

    prediction = _num("SPiPscore")
    score, confidence = prediction, ci
    mut_in_pb = f[SPIP_INDEX["mutInPBarea"]]
    delta_esr = _num("deltaESRscore")
    proba_crypt = _num("probaCryptMut")
    class_crypt = f[SPIP_INDEX["classProbaCryptMut"]]

    mechanism = "none"
    if not pd.isna(proba_crypt) and proba_crypt >= 0.20 or class_crypt in ("Cryptic", "High Risk", "Medium Risk"):
        mechanism = "cryptic_site"
    elif str(mut_in_pb).lower() in ("1", "true", "yes"):
        mechanism = "bp_disruption"
    elif not pd.isna(delta_esr) and abs(delta_esr) > 0.05:
        mechanism = "esr_alteration"
    elif not pd.isna(prediction) and prediction >= 0.20:
        mechanism = "complex_splicing"

    status = "scored" if not pd.isna(prediction) else "not_covered"
    return [interpretation, ci, prediction, confidence, score, mechanism, mut_in_pb, delta_esr, proba_crypt, status]


_SPIP_EMPTY = [np.nan, np.nan, np.nan, np.nan, np.nan, "none", np.nan, np.nan, np.nan, "not_covered"]


def parse_spip(data: pd.DataFrame, spip_col: str = "SPiP", identity: GeneIdentity = None):
    """Attach SPiP results to each row by RefSeq transcript.

    SPiP is transcript-level: every entry is keyed by an `NM_` accession. A row (variant x Ensembl
    transcript) receives the entry whose NM equals the row's own RefSeq accession (MANE Select / MANE Plus
    Clinical; status `matched`) or, failing that, the SPiP-database transcript with the same chromosome, strand
    and intron chain (`matched_by_exon_structure`; SPiP's RefSeq snapshot is older than current MANE accessions).
    Rows with no RefSeq counterpart get `not_applicable_transcript`; no other transcript's or gene's entry is used.
    Adds `SPiP_match` and `SPiP_anygene_max_prediction` (variant-level maximum, any transcript), and
    labelled same-gene columns for rows whose own transcript has no SPiP entry: `SPiP_samegene_prediction`
    (maximum over the row's gene's SPiP transcripts), `SPiP_samegene_transcript` (the `NM_` it comes from),
    `SPiP_samegene_n_transcripts`. These describe the GENE, not the row's transcript.
    """
    if spip_col not in data.columns:
        logger.warning(f"Column {spip_col} not found in data")
        return data
    if identity is None:
        raise ValueError("parse_spip requires a GeneIdentity (no silent fallback to unmatched scores)")
    logger.info("Building expanded SPiP columns with mechanism classification (transcript-matched)")

    def col(name):
        return data[name].tolist() if name in data.columns else [None] * len(data)

    parsed_cache, row_cache = {}, {}
    out, matches, anymax, samegene = [], [], [], []
    no_samegene = (np.nan, None, 0)
    for raw, feature, mane, mane_pc, locus, symbol, gene in zip(
            col(spip_col), col("Feature"), col("MANE_SELECT"), col("MANE_PLUS_CLINICAL"), col("Locus"),
            col("SYMBOL"), col("Gene")):
        key = (raw, feature, mane, mane_pc, locus, symbol, gene)
        if key in row_cache:
            res = row_cache[key]
        else:
            if is_missing(raw):
                res = (_SPIP_EMPTY, NO_PREDICTION, np.nan, no_samegene)
            elif "caused an error in SPiP execution" in str(raw):
                res = (["Error", np.nan, np.nan, np.nan, np.nan, "error", np.nan, np.nan, np.nan, "error"],
                       PREDICTOR_ERROR, np.nan, no_samegene)
            else:
                if raw not in parsed_cache:
                    parsed_cache[raw] = _spip_entries(raw)
                alt = alt_from_locus(locus)
                entries = [f for f in parsed_cache[raw] if alt is None or f[SPIP_INDEX["Alt"]].strip() == alt]
                preds = []
                for f in entries:
                    try:
                        preds.append(float(f[SPIP_INDEX["SPiPscore"]]))
                    except ValueError:
                        pass
                any_max = max(preds) if preds else np.nan
                # same gene, any transcript (labelled; never mixed into the transcript-matched columns)
                sg = []
                for f in entries:
                    if identity.symbol_is_row_gene(f[SPIP_INDEX["gene"]].strip(), symbol, gene):
                        try:
                            sg.append((float(f[SPIP_INDEX["SPiPscore"]]), strip_version(f[SPIP_INDEX["transcript"]])))
                        except ValueError:
                            pass
                same = (max(sg)[0], max(sg)[1], len({t for _, t in sg})) if sg else no_samegene
                acc_nms, struct_nms = identity.row_refseq_transcripts(feature, mane, mane_pc)
                if not acc_nms and not struct_nms:
                    res = (_SPIP_EMPTY, NOT_APPLICABLE_TRANSCRIPT, any_max, same)
                else:
                    hit = next((f for f in entries if strip_version(f[SPIP_INDEX["transcript"]]) in acc_nms), None)     # same accession
                    if hit:
                        res = (_spip_fields(hit), MATCHED, any_max, same)
                    else:
                        hit = next((f for f in entries if strip_version(f[SPIP_INDEX["transcript"]]) in struct_nms), None)  # same exon structure
                        res = ((_spip_fields(hit), MATCHED_STRUCTURE, any_max, same) if hit
                               else (_SPIP_EMPTY, NO_ENTRY, any_max, same))
            row_cache[key] = res
        out.append(res[0]); matches.append(res[1]); anymax.append(res[2]); samegene.append(res[3])

    frame = pd.DataFrame(out, index=data.index, columns=list(NEW_SPIP_COLUMNS.values()))
    for c in frame.columns:
        data[c] = frame[c]
    data["SPiP_match"] = matches
    data["SPiP_anygene_max_prediction"] = anymax
    data["SPiP_samegene_prediction"] = [x[0] for x in samegene]
    data["SPiP_samegene_transcript"] = [x[1] for x in samegene]
    data["SPiP_samegene_n_transcripts"] = [x[2] for x in samegene]
    logger.info("SPiP columns extracted, categorized, and status contract applied")
    return data


def decode_splicevault_prediction(pred_str: str, site_pos: int | None, strand: str = '+') -> str:
    """Parses `rank:type:transcript_impact:percent:frame` events into human-readable details.

    For CD/CA the impact is the distance from the annotated splice site that SpliceAI predicts lost
    (`SpliceVault_site_pos`) to the cryptic site, along the transcript (VEP SpliceVault plugin docs:
    "Cryptic positions are relative to this genomic coordinate"; negative-strand distances are 5'->3').
    So up/downstream are transcript-relative, and the genomic position is site_pos + offset on '+',
    site_pos - offset on '-'. Without site_pos no position is given (PRED-7).
    """
    if not pred_str or pd.isna(pred_str) or pred_str in ("N/A", "nan", "."):
        return "No prediction"
    
    events = []
    for event in re.split(r'[,&]', str(pred_str)):
        event = event.strip()
        if not event or event == ".":
            continue
        parts = event.split(':')
        if len(parts) < 3:
            events.append(event)
            continue
        
        rank = parts[0]
        ev_type = parts[1]
        impact = parts[2]
        pct = parts[3] if len(parts) > 3 else None
        frame = parts[4] if len(parts) > 4 else None
        
        type_map = {
            "CD": "Cryptic Donor",
            "CA": "Cryptic Acceptor",
            "ES": "Exon Skipping",
            "IR": "Intron Retention"
        }
        full_type = type_map.get(ev_type, ev_type)
        
        if ev_type == "ES":
            impact_desc = f"Exon {impact} skipping"
        else:
            try:
                offset = int(impact)
                direction = "downstream" if offset > 0 else "upstream"
                if offset == 0:
                    rel_desc = "the annotated splice site"
                elif site_pos is None:
                    rel_desc = f"{abs(offset)} bp {direction} of the annotated splice site"
                else:
                    predicted_site = site_pos - offset if strand == '-' else site_pos + offset
                    rel_desc = f"{abs(offset)} bp {direction} of the annotated splice site (pos:{predicted_site})"
                impact_desc = f"Cryptic Site at {rel_desc}"
            except ValueError:
                impact_desc = f"Offset {impact} bp"
        
        ev_desc = f"Rank {rank}: {full_type} ({impact_desc})"
        if pct:
            ev_desc += f", {pct}% support"
        if frame:
            ev_desc += f", {frame.replace('_', ' ')}"
        events.append(ev_desc)
        
    return "; ".join(events) if events else "No prediction"


def parse_splicevault(data: pd.DataFrame):
    """Decodes SpliceVault predictions and assigns status contract semantics."""
    if "SpliceVault_top_events" not in data.columns:
        logger.info("SpliceVault_top_events not found in data, skipping SpliceVault decoding")
        return data

    logger.info("Parsing SpliceVault predictions and building status contract...")
    
    def process_row(row):
        pred_str = row.get("SpliceVault_top_events")
        site_cnt = row.get("SpliceVault_site_sample_count")
        site_pos = row.get("SpliceVault_site_pos")
        
        has_pred = not pd.isna(pred_str) and str(pred_str) not in ("", ".", "nan", "N/A", "None")
        has_coverage = not pd.isna(site_cnt) and str(site_cnt) not in ("", ".", "nan", "N/A", "None") or \
                       not pd.isna(site_pos) and str(site_pos) not in ("", ".", "nan", "N/A", "None")
        
        if not has_pred:
            if has_coverage:
                return ("No aberrant events detected in RNA-seq cohort", "no_events_found")
            else:
                return ("Not covered", "not_covered")
        
        try:
            site = int(float(site_pos))
        except (ValueError, TypeError):
            site = None
            
        strand_val = row.get("STRAND")
        if pd.isna(strand_val) or str(strand_val) in ("", ".", "N/A"):
            strand_val = row.get("strand", "+")
            
        strand_str = str(strand_val).strip()
        strand = '-' if strand_str in ("-1", "-", "negative") else '+'
        
        decoded = decode_splicevault_prediction(str(pred_str), site, strand)
        if decoded and decoded != "No prediction":
            status = "aberrant_event_detected"
        elif has_coverage:
            decoded = "No aberrant events detected in RNA-seq cohort"
            status = "no_events_found"
        else:
            decoded = "Not covered"
            status = "not_covered"
            
        return (decoded, status)

    res = apply_rows(data, process_row,
                     ["SpliceVault_top_events", "SpliceVault_site_sample_count", "SpliceVault_site_pos",
                      "STRAND", "strand"],
                     ["SpliceVault_Predictions_Decoded", "SpliceVault_status"])
    data["SpliceVault_Predictions_Decoded"] = res["SpliceVault_Predictions_Decoded"]
    data["SpliceVault_status"] = res["SpliceVault_status"]
    logger.info("SpliceVault predictions decoded and status contract applied successfully")
    return data


def _pangolin_entries(raw):
    """[(ensg_unversioned, max_abs_score | nan)] per gene block of a Pangolin value."""
    out = []
    for block in split_entries(raw):
        parts = block.split("|")
        scores = []
        for p in parts[1:]:
            if ":" in p:
                sub = p.split(":")
                if len(sub) == 2:
                    try:
                        val = abs(float(sub[1]))
                    except ValueError:
                        continue
                    if 0.0 <= val <= 1.0:
                        scores.append(val)
        out.append((strip_version(parts[0]), max(scores) if scores else np.nan))
    return out


def parse_pangolin(data: pd.DataFrame, pangolin_col: str = "Pangolin"):
    """Parses Pangolin splicing scores, gene-matched.

    Pangolin entries are keyed by Ensembl gene ID (GENCODE 45 = VEP 111 gene models), so a row takes
    the entry whose gene equals the row's own `Gene`; no other gene's score is used. Adds
    `Pangolin_match` and `Pangolin_anygene_max` (variant-level maximum over all genes).
    """
    if pangolin_col not in data.columns and "Pangolin_max_score" not in data.columns:
        logger.info("Pangolin column not found in data, skipping Pangolin parsing")
        return data

    logger.info("Parsing Pangolin predictions (gene-matched) and status contract...")

    def col(name):
        return data[name].tolist() if name in data.columns else [None] * len(data)

    cache, parsed = {}, {}
    maxs, statuses, matches, anymax = [], [], [], []
    for raw, gene, pre in zip(col(pangolin_col), col("Gene"), col("Pangolin_max_score")):
        key = (raw, gene)
        if key not in cache:
            if is_missing(raw):
                if not is_missing(pre):          # already-parsed table with no raw string
                    try:
                        cache[key] = (float(pre), "scored", "preparsed", float(pre))
                    except ValueError:
                        cache[key] = (np.nan, "not_covered", NO_PREDICTION, np.nan)
                else:
                    cache[key] = (np.nan, "not_covered", NO_PREDICTION, np.nan)
            else:
                if raw not in parsed:
                    parsed[raw] = _pangolin_entries(raw)
                entries = parsed[raw]
                scores = [sc for _, sc in entries if not pd.isna(sc)]
                any_max = max(scores) if scores else np.nan
                hit, st = pick_gene_entry(entries, gene, None, None, entry_gene_id=lambda e: e[0])
                if hit is not None and not pd.isna(hit[1]):
                    cache[key] = (hit[1], "scored", st, any_max)
                else:
                    cache[key] = (np.nan, "not_covered", st, any_max)
        v = cache[key]
        maxs.append(v[0]); statuses.append(v[1]); matches.append(v[2]); anymax.append(v[3])

    res = pd.DataFrame({
        NEW_PANGOLIN_COLUMNS["max_score"]: maxs,
        NEW_PANGOLIN_COLUMNS["status"]: statuses,
    }, index=data.index)
    for c in res.columns:
        data[c] = res[c]
    data["Pangolin_match"] = matches
    data["Pangolin_anygene_max"] = anymax
    logger.info("Pangolin columns parsed and status contract applied successfully")
    return data


def _ref_alt(row):
    ref, alt = row.get("REF"), row.get("ALT")
    if is_missing(ref) or is_missing(alt):
        locus = row.get("Locus")
        parts = str(locus).rsplit("-", 2) if not is_missing(locus) else []
        ref, alt = (parts[1], parts[2]) if len(parts) == 3 else (None, None)
    return ref, alt


def parse_branchpointer(data: pd.DataFrame):
    """LaBranchoR columns, informational only.

    Positional lookup (PRED-18): `LaBranchoR_score` / `LaBranchoR_acc_dist` as numbers and `LaBranchoR_status`
    (`scored` near a predicted branchpoint, else `not_covered`); the score belongs to the site.
    In silico mutagenesis, allele-aware: `LaBranchoR_ISM_*` as numbers and `LaBranchoR_ISM_status`:
    `scored`; `not_covered` (an SNV outside the 70-base windows of GENCODE v19 3' splice sites);
    `not_applicable` (not an SNV: the table holds SNVs only)."""
    if "LaBranchoR_score" in data.columns:
        def process_row(row):
            score, dist = row.get("LaBranchoR_score"), row.get("LaBranchoR_acc_dist")
            has_score = not is_missing(score)
            return (float(score) if has_score else np.nan,
                    int(float(dist)) if not is_missing(dist) else np.nan,
                    "scored" if has_score else "not_covered")

        res = apply_rows(data, process_row, ["LaBranchoR_score", "LaBranchoR_acc_dist"],
                         list(NEW_BRANCHPOINT_COLUMNS.values()))
        for col_name in res.columns:
            data[col_name] = res[col_name]
    else:
        logger.info("LaBranchoR columns not found in data, skipping LaBranchoR parsing")

    if "LaBranchoR_ISM_d_best" in data.columns:
        def process_ism(row):
            values = [row.get(c) for c in LABRANCHOR_ISM_COLUMNS[:4]]
            if not is_missing(values[0]):
                return (float(values[0]), float(values[1]), int(float(values[2])), int(float(values[3])), "scored")
            ref, alt = _ref_alt(row)
            snv = ref is not None and len(str(ref)) == 1 and len(str(alt)) == 1
            return (np.nan, np.nan, np.nan, np.nan, "not_covered" if snv else "not_applicable")

        res = apply_rows(data, process_ism, LABRANCHOR_ISM_COLUMNS[:4] + ["REF", "ALT", "Locus"], LABRANCHOR_ISM_COLUMNS)
        for col_name in res.columns:
            data[col_name] = res[col_name]
    return data


def parse_spliceai2(data: pd.DataFrame):
    """SpliceAI2 columns as numbers plus `SpliceAI2_status`, informational only: `scored` when the precomputed data hold the exact allele, else `not_covered`
    (outside GENCODE v48 protein-coding genes, an indel not in the population-observed set, or a
    multiallelic record). A not_covered row has no score; it is never 0."""
    if "SpliceAI2_score" not in data.columns:
        logger.info("SpliceAI2 columns not found in data, skipping SpliceAI2 parsing")
        return data
    for col in SPLICEAI2_NUMERIC_COLUMNS:
        if col in data.columns:
            values = data[col].replace({".": None, "": None})
            data[col] = pd.to_numeric(values, errors="raise").astype("float64")
    data["SpliceAI2_status"] = np.where(data["SpliceAI2_score"].notna(), "scored", "not_covered")
    logger.info(f"New column `SpliceAI2_status` created with value counts: {dict(data['SpliceAI2_status'].value_counts())}")
    return data


def load_absplice_genes(path: str) -> dict[str, bool]:
    """Load AbSplice `covered_genes.tsv` (`gene_id`, `has_lv_column`, `n_variants`).

    Returns `{unversioned_ensg: has_lv_column}` for the 19,713 protein-coding genes in Zenodo v4.
    """
    table = pd.read_csv(path, sep="\t", dtype=str)
    for req in ("gene_id", "has_lv_column"):
        if req not in table.columns:
            raise ValueError(f"AbSplice covered_genes table {path} lacks required column {req}")
    genes: dict[str, bool] = {}
    for gid, has_lv in zip(table["gene_id"], table["has_lv_column"]):
        clean_gid = str(gid).strip().split(".")[0]
        genes[clean_gid] = str(has_lv).strip() in ("1", "true", "True")
    return genes


def _parse_absplice_entries(raw) -> dict[str, tuple[float, float]]:
    """Parse `ENSG|lv|max` entries separated by `,` (VCF) or `&` (vcf_parser_pysam TSV) into `{unversioned_ensg: (lv, max)}`."""
    entries: dict[str, tuple[float, float]] = {}
    for item in re.split(r"[,&]", str(raw)):
        item = item.strip()
        if not item:
            continue
        parts = item.split("|")
        if len(parts) != 3:
            raise ValueError(f"Malformed AbSplice INFO entry: {item!r}")
        gid = parts[0].strip().split(".")[0]
        lv_s, mx_s = parts[1].strip(), parts[2].strip()
        lv = np.nan if lv_s in ("", ".", "NA", "nan", "NaN") else float(lv_s)
        mx = np.nan if mx_s in ("", ".", "NA", "nan", "NaN") else float(mx_s)
        entries[gid] = (lv, mx)
    return entries


def parse_absplice(data: pd.DataFrame, covered_genes: dict[str, bool] | None = None):
    """Parse AbSplice-DNA v4 INFO tag (`ENSG|lv|max,...`) onto each VEP transcript row by its own unversioned `Gene` ENSG.

    Produces:
    - `AbSplice_LV`: Heart_Left_Ventricle AbSplice-DNA score (primary; NaN when missing, never 0).
    - `AbSplice_max`: max AbSplice-DNA score across GTEx tissues (sensitivity; NaN when missing, never 0).
    - `AbSplice_status`:
      - `scored`: biallelic SNV matched on the row's own unversioned ENSG with a non-missing LV score (including 0.0).
      - `below_cutoff_or_absent`: biallelic SNV in a covered gene with LV SpliceMap coverage, absent from `score_cutoff=0.01`.
      - `not_covered`: indel, multiallelic, gene outside the 19,713 covered genes, or covered gene lacking LV SpliceMap coverage.
      - `gene_mismatch`: biallelic SNV present in AbSplice, but scored only against a different ENSG than the row's `Gene`.
    """
    if "AbSplice" not in data.columns:
        logger.info("AbSplice column not found in data, skipping AbSplice parsing")
        return data

    def process_row(row):
        ref, alt = _ref_alt(row)
        is_snv = (
            ref is not None
            and alt is not None
            and len(str(ref)) == 1
            and len(str(alt)) == 1
            and "," not in str(alt)
            and str(ref).upper() in "ACGT"
            and str(alt).upper() in "ACGT"
        )
        if not is_snv:
            return (np.nan, np.nan, "not_covered")

        raw_gene = row.get("Gene")
        row_gene = "" if is_missing(raw_gene) else str(raw_gene).strip().split(".")[0]
        raw_info = row.get("AbSplice")

        if not is_missing(raw_info):
            entries = _parse_absplice_entries(raw_info)
            if row_gene and row_gene in entries:
                lv_val, max_val = entries[row_gene]
                if not np.isnan(lv_val):
                    return (lv_val, max_val, "scored")
                return (np.nan, max_val, "not_covered")
            return (np.nan, np.nan, "gene_mismatch")

        if covered_genes is not None:
            has_lv = covered_genes.get(row_gene)
            if has_lv is True:
                return (np.nan, np.nan, "below_cutoff_or_absent")
            return (np.nan, np.nan, "not_covered")

        if row_gene.startswith("ENSG"):
            return (np.nan, np.nan, "below_cutoff_or_absent")
        return (np.nan, np.nan, "not_covered")

    res = apply_rows(data, process_row, ["AbSplice", "Gene", "REF", "ALT", "Locus"], ABSPLICE_COLUMNS)
    data["AbSplice_LV"] = pd.to_numeric(res["AbSplice_LV"], errors="raise").astype("float64")
    data["AbSplice_max"] = pd.to_numeric(res["AbSplice_max"], errors="raise").astype("float64")
    data["AbSplice_status"] = res["AbSplice_status"]
    logger.info(f"New column `AbSplice_status` created with value counts: {dict(data['AbSplice_status'].value_counts())}")
    return data


def parse_maxentscan(data: pd.DataFrame):
    """Parses VEP's MaxEntScan_ref/_alt scores into a normalized decrease and a disruption
    flag, plus a scored/not_covered status contract (a non-positive reference score is a
    real, meaningful outcome -- not a predictor error).

    Informational only (see NEW_MAXENTSCAN_COLUMNS comment above). MAXENTSCAN_DISRUPTION_THRESHOLD (0.15)
    flags a weakened splice site only (ref > alt); a newly created/strengthened cryptic
    site (alt > ref) is not flagged by this metric.
    """
    check_cols = ["MaxEntScan_ref", "MaxEntScan_alt"]
    if not all(c in data.columns for c in check_cols):
        logger.info("MaxEntScan columns not found in data, skipping MaxEntScan parsing")
        return data

    logger.info("Parsing MaxEntScan scores and status contract...")

    def _to_float(val):
        if pd.isna(val) or str(val).strip() in (".", "nan", ""):
            return np.nan
        try:
            return float(val)
        except (TypeError, ValueError):
            return np.nan

    def process_row(row):
        ref_val = _to_float(row.get("MaxEntScan_ref"))
        alt_val = _to_float(row.get("MaxEntScan_alt"))

        if pd.isna(ref_val) or pd.isna(alt_val):
            return (np.nan, "NO", "not_covered")

        if ref_val <= 0:
            # A non-positive reference score is a normal, meaningful result (the reference
            # sequence isn't recognized as a splice-site consensus at all -- exactly the
            # situation for a variant creating a cryptic site), not a predictor failure.
            # The relative-decrease metric is undefined here, so this is not_covered, not error.
            return (np.nan, "NO", "not_covered")

        pct_decrease = (ref_val - alt_val) / ref_val
        disrupted = "YES" if pct_decrease >= MAXENTSCAN_DISRUPTION_THRESHOLD else "NO"
        return (pct_decrease, disrupted, "scored")

    res = apply_rows(data, process_row, ["MaxEntScan_ref", "MaxEntScan_alt"], list(NEW_MAXENTSCAN_COLUMNS.values()))
    for col_name in res.columns:
        data[col_name] = res[col_name]
    logger.info("MaxEntScan columns parsed and status contract applied successfully")
    return data


# First intronic position of an HGVS c./n. description: coding (100+5), 5'UTR (-45+3), 3'UTR (*12-2),
# non-coding n. (123+5); in a range, the first intronic end (c.99_100+2del -> +2).
_HGVS_INTRONIC = re.compile(r"(?<![\d*])[-*]?\d+([+-])(\d+)")


def _hgvs_intron_offset(hgvs: str):
    """(signed offset, 'donor'/'acceptor') from an HGVS c./n. string, or None if no intronic position."""
    m = re.search(r"(?:^|[:\s])[cn]\.(\S+)", hgvs)
    if not m:
        return None
    hit = _HGVS_INTRONIC.search(m.group(1))
    if not hit:
        return None
    sign, n = hit.group(1), int(hit.group(2))
    return (n, "donor") if sign == "+" else (-n, "acceptor")


def build_signed_intron_offset(data: pd.DataFrame):
    """Creates `intron_offset_signed` (Integer) and `splice_side` ('donor', 'acceptor', 'exonic')."""
    if "intron_offset_signed" in data.columns and "splice_side" in data.columns:
        logger.info("Columns `intron_offset_signed` and `splice_side` already exist")
        return data

    logger.info("Building signed intron offset and splice_side columns...")
    
    def process_row(row):
        if "INTRON_OFFSET_SIGNED" in row and not pd.isna(row["INTRON_OFFSET_SIGNED"]):
            try:
                val = int(row["INTRON_OFFSET_SIGNED"])
                side = str(row.get("SPLICE_SIDE", "donor" if val > 0 else ("acceptor" if val < 0 else "exonic")))
                return (val, side)
            except ValueError:
                pass

        hgvsc = row.get("HGVSc")
        if is_missing(hgvsc):
            hgvsc = row.get("CDNA_NAME")

        intronic = None if is_missing(hgvsc) else _hgvs_intron_offset(str(hgvsc))
        if intronic is not None:
            return intronic
        # HGVS_OFFSET is VEP's 3'-shift of the HGVS notation, not an intron offset (PRED-8): not used.
        return (0, "exonic")

    res = apply_rows(data, process_row, ["INTRON_OFFSET_SIGNED", "SPLICE_SIDE", "HGVSc", "CDNA_NAME"],
                     ["intron_offset_signed", "splice_side"])
    data["intron_offset_signed"] = res["intron_offset_signed"]
    data["splice_side"] = res["splice_side"]
    return data


_SPLICEAI_CUSTOM_COLS = [
    "spliceai_custom_SYMBOL", "spliceai_custom_DS_AG", "spliceai_custom_DS_AL", "spliceai_custom_DS_DG",
    "spliceai_custom_DS_DL", "spliceai_custom_DP_AG", "spliceai_custom_DP_AL", "spliceai_custom_DP_DG",
    "spliceai_custom_DP_DL", "spliceai_custom_MAX",
]


def _spliceai_entries(raw):
    """[(allele, symbol, ds_ag, ds_al, ds_dg, ds_dl, dp_ag, dp_al, dp_dg, dp_dl, max_ds)] per gene entry."""
    out = []
    for e in split_entries(raw):
        p = e.split("|")
        if len(p) < 10:
            continue

        def num(x):
            try:
                return float(x) if x != "." else np.nan
            except ValueError:
                return np.nan

        ds = [num(p[2]), num(p[3]), num(p[4]), num(p[5])]
        valid = [x for x in ds if not np.isnan(x)]
        out.append((p[0], p[1], *ds, num(p[6]), num(p[7]), num(p[8]), num(p[9]), max(valid) if valid else np.nan))
    return out


SPLICEAI_MASKED_COLS = [
    "spliceai_custom_masked_DS_AG", "spliceai_custom_masked_DS_AL", "spliceai_custom_masked_DS_DG",
    "spliceai_custom_masked_DS_DL", "spliceai_custom_masked_MAX",
]
MASK_MASKED, MASK_NO_TRANSCRIPT, MASK_NOT_COVERED, MASK_NOT_ANNOTATED = (
    "masked", "no_transcript_exons", "not_covered", "not_annotated")
_LOCUS_CHROM_POS = re.compile(r"^([^:]+):(\d+)")


def _contig(name: str) -> str:
    """Contig name without the `chr` prefix (`MT` = `M`), so `1` and `chr1` compare equal."""
    name = name[3:] if name.lower().startswith("chr") else name
    return "M" if name == "MT" else name


class SpliceBoundaries:
    """Per-transcript splice sites (build_splice_boundary_table.py): {ENST: (chrom, acceptors, donors)}.
    Site sets are parsed on first use, so only the transcripts present in the data cost anything."""

    def __init__(self, path: str):
        table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        missing = [c for c in ["transcript_id", "chrom", "acceptors", "donors"] if c not in table.columns]
        if missing:
            raise ValueError(f"Splice boundary table {path} lacks columns {missing}")
        if table.transcript_id.duplicated().any():
            raise ValueError(f"Splice boundary table {path} repeats {table.transcript_id[table.transcript_id.duplicated()].iloc[0]}")
        self._raw = dict(zip(table.transcript_id, zip(table.chrom.map(_contig), table.acceptors, table.donors)))
        self._parsed = {}

    def get(self, transcript: str):
        """(chrom, acceptor set, donor set) for an unversioned ENST, or None."""
        hit = self._parsed.get(transcript)
        if hit is None:
            raw = self._raw.get(transcript)
            if raw is None:
                return None
            hit = self._parsed[transcript] = (
                raw[0], frozenset(int(x) for x in raw[1].split(",") if x), frozenset(int(x) for x in raw[2].split(",") if x))
        return hit


def load_splice_boundaries(path: str) -> SpliceBoundaries:
    return SpliceBoundaries(path)


def mask_spliceai_custom(data: pd.DataFrame, boundaries: SpliceBoundaries = None) -> pd.DataFrame:
    """Add `spliceai_custom_masked_{DS_AG,DS_AL,DS_DG,DS_DL,MAX}` and `spliceai_custom_masked_status`.

    SpliceAI's masking rule applied to every annotated splice site of the row transcript's own GENCODE 45 model
    (not SpliceAI's single-nearest-boundary `-M 1`): a gain (DS_AG/DS_DG) lands on an annotated acceptor/donor -> 0.0;
    a loss (DS_AL/DS_DL) NOT on one -> 0.0. Sites are the
    acceptors of exons 2..n and the donors of exons 1..n-1 (strand-aware); TSS/TES are not splice sites. Position
    of a site = POS + DP. The raw `spliceai_custom_*` columns are not touched.
    status: `masked` (scores present), `not_covered` (no raw score for the row), `no_transcript_exons` (row
    transcript missing from the table or on another chromosome), `not_annotated` (no table given).
    Contig names compare without the `chr` prefix.
    """
    n = len(data)
    out = {c: np.full(n, np.nan) for c in SPLICEAI_MASKED_COLS}
    status = np.full(n, MASK_NOT_ANNOTATED, dtype=object)
    if boundaries is not None and "spliceai_custom_MAX" in data.columns:
        def col(name):
            return pd.to_numeric(data[name], errors="coerce").to_numpy(dtype=float)

        ds = [col(f"spliceai_custom_DS_{k}") for k in ("AG", "AL", "DG", "DL")]
        dp = [col(f"spliceai_custom_DP_{k}") for k in ("AG", "AL", "DG", "DL")]
        raw_max = col("spliceai_custom_MAX")
        features = data["Feature"].tolist() if "Feature" in data.columns else [None] * n
        loci = data["Locus"].tolist() if "Locus" in data.columns else [None] * n
        status[:] = MASK_NOT_COVERED
        for i in np.flatnonzero(~np.isnan(raw_max)):
            m = _LOCUS_CHROM_POS.match(str(loci[i]))
            feat = features[i]
            site = None if m is None or is_missing(feat) else boundaries.get(strip_version(str(feat)))
            if site is None or site[0] != _contig(m.group(1)):
                status[i] = MASK_NO_TRANSCRIPT
                continue
            pos, (_, acc, don) = int(m.group(2)), site
            vals = []
            for k, (sites, gain) in enumerate(((acc, True), (acc, False), (don, True), (don, False))):
                d, p = ds[k][i], dp[k][i]
                if np.isnan(d) or np.isnan(p):
                    v = np.nan
                else:
                    on_site = (pos + int(p)) in sites
                    v = (0.0 if on_site else d) if gain else (d if on_site else 0.0)
                out[SPLICEAI_MASKED_COLS[k]][i] = v
                vals.append(v)
            valid = [v for v in vals if not np.isnan(v)]
            out["spliceai_custom_masked_MAX"][i] = max(valid) if valid else np.nan
            status[i] = MASK_MASKED if valid else MASK_NOT_COVERED
    for c in SPLICEAI_MASKED_COLS:
        data[c] = out[c]
    data["spliceai_custom_masked_status"] = status
    return data


def parse_spliceai_custom(data: pd.DataFrame, identity: GeneIdentity = None, boundaries: SpliceBoundaries = None) -> pd.DataFrame:
    """Unpack custom SpliceAI (-D 4999 / ~10kb window) predictions, gene-matched and allele-matched.

    The value holds one entry per gene the variant touches (joined by '&' in the table). A row takes
    the entry for its own gene -- resolved from SpliceAI's symbol to an Ensembl gene ID by coordinates
    AND HGNC (see gene_identity.GeneIdentity) -- for the row's ALT allele. No other gene's score is
    used. Adds `spliceai_custom_match`, `spliceai_custom_anygene_MAX` and, from `boundaries`, the
    `spliceai_custom_masked_*` columns (mask_spliceai_custom).
    """
    col = "SpliceAI"
    if col not in data.columns:
        logger.info(f"Column `{col}` not found in data, skipping custom SpliceAI unpacking")
        return data
    if identity is None:
        raise ValueError("parse_spliceai_custom requires a GeneIdentity (no silent fallback to unmatched scores)")

    logger.info("Unpacking custom SpliceAI (-D 4999) predictions (gene-matched) into `spliceai_custom_*` columns...")

    def column(name):
        return data[name].tolist() if name in data.columns else [None] * len(data)

    nan10 = [np.nan] * 10
    parsed, cache = {}, {}
    rows, matches, anymax = [], [], []
    for raw, gene, symbol, locus in zip(column(col), column("Gene"), column("SYMBOL"), column("Locus")):
        key = (raw, gene, symbol, locus)
        if key not in cache:
            if is_missing(raw):
                cache[key] = (nan10, NO_PREDICTION, np.nan)
            else:
                if raw not in parsed:
                    parsed[raw] = _spliceai_entries(raw)
                alt = alt_from_locus(locus)
                entries = [e for e in parsed[raw] if alt is None or e[0] == alt]
                vals = [e[10] for e in entries if not np.isnan(e[10])]
                any_max = max(vals) if vals else np.nan
                hit, st = pick_gene_entry(entries, gene, symbol, identity, entry_symbol=lambda e: e[1])
                if hit is None:
                    cache[key] = (nan10, st, any_max)
                else:
                    cache[key] = ([hit[1], *hit[2:6], *hit[6:10], hit[10]], st, any_max)
        v = cache[key]
        rows.append(v[0]); matches.append(v[1]); anymax.append(v[2])

    extracted = pd.DataFrame(rows, index=data.index, columns=_SPLICEAI_CUSTOM_COLS)
    for c in extracted.columns:
        data[c] = extracted[c]
    data["spliceai_custom_match"] = matches
    data["spliceai_custom_anygene_MAX"] = anymax
    data = mask_spliceai_custom(data, boundaries)
    logger.info("Custom SpliceAI unpacking completed successfully")
    return data


def _valid_spliceai_score(values: pd.Series) -> pd.Series:
    """Keep finite delta scores in [0, 1]; preserve genuine zero."""
    numeric = pd.to_numeric(values, errors="coerce")
    return numeric.where(numeric.between(0, 1)).astype(float)


def build_spliceMAX(splicemax: pd.DataFrame, splice_cols: list = SPLICING_COLUMNS):
    """Build the VEP-only maximum without imputing uncovered predictions."""
    avail_cols = [c for c in splice_cols if c in splicemax.columns and not c.startswith("spliceai_custom_")]
    if avail_cols:
        scores = pd.DataFrame({c: _valid_spliceai_score(splicemax[c]) for c in avail_cols}, index=splicemax.index)
        maximum = scores.max(axis=1)
    elif "spliceAI_MAX" in splicemax.columns:
        maximum = _valid_spliceai_score(splicemax["spliceAI_MAX"])
        if "SpliceAI_status" in splicemax.columns:
            maximum = maximum.mask(splicemax["SpliceAI_status"].isin(["not_covered", "error"]))
    else:
        maximum = pd.Series(np.nan, index=splicemax.index, dtype=float)
    errors = splicemax.get("SpliceAI_status", pd.Series("", index=splicemax.index)).eq("error")
    splicemax["spliceAI_MAX"] = maximum
    splicemax["SpliceAI_status"] = np.where(maximum.notna(), "scored", np.where(errors, "error", "not_covered"))
    return splicemax


def _extract_spliceai_details(df: pd.DataFrame) -> tuple[pd.Series, pd.Series]:
    """Prefer a valid custom score, then VEP; neither available remains unknown."""
    def score(column):
        if column not in df.columns:
            return pd.Series(np.nan, index=df.index, dtype=float)
        return _valid_spliceai_score(df[column])

    custom = score("spliceai_custom_MAX")
    vep = score("spliceAI_MAX")
    if "SpliceAI_status" in df.columns:
        vep = vep.mask(df["SpliceAI_status"].isin(["not_covered", "error"]))
    selected = custom.combine_first(vep)
    methods = pd.Series("Not Covered", index=df.index, dtype=object)
    methods.loc[custom.notna()] = "Custom Window (-D 4999 / ~10kb)"
    methods.loc[custom.isna() & vep.notna()] = "VEP Standard (~50bp)"
    return selected, methods


def _extract_spliceai_score(df: pd.DataFrame) -> pd.Series:
    scores, _ = _extract_spliceai_details(df)
    return scores
