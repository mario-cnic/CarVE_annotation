#!/bin/bash
# Launches annotate_vcf.nf and writes the run-provenance manifest before and after it. Every argument
# is passed to `nextflow` unchanged, except that --run_id is always resolved here and forwarded, so
# the manifest location and Nextflow's output folder use the same value.
#
# Usage (same arguments you'd already pass to `nextflow run annotate_vcf.nf` directly):
#   ./run_annotate_vcf.sh -profile standard --input_vcf sample.vcf.gz [--run_id label] \
#     [--spip_tier restricted] [--output_format pq] [-resume]
set -uo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MANIFEST_PY="$REPO_ROOT/src/python/write_run_manifest.py"
MAIN_NF="$REPO_ROOT/annotate_vcf.nf"
CONFIG="$REPO_ROOT/nextflow.config"

# `nextflow` is not guaranteed to be on PATH on this cluster (confirmed by hitting
# "nextflow: command not found" on a real run) — it lives at /opt/nextflow/nextflow. Resolve once
# here and use this everywhere a bare `nextflow` call would otherwise silently fail or (worse,
# since this script has no `set -e`) silently produce empty provenance values instead of erroring.
NEXTFLOW_BIN="$(command -v nextflow || true)"
if [[ -z "$NEXTFLOW_BIN" && -x /opt/nextflow/nextflow ]]; then
	NEXTFLOW_BIN=/opt/nextflow/nextflow
fi
if [[ -z "$NEXTFLOW_BIN" ]]; then
	echo "error: nextflow not found on PATH or at /opt/nextflow/nextflow — set NEXTFLOW_BIN or add it to PATH" >&2
	exit 2
fi

ARGS=("$@")
INPUT="" RUN_ID="" PROFILE="standard" SPIP_TIER="" OUTPUT_FORMAT="" RESUME=0 CACHE_DIR="" NF_OUTDIR=""
FORWARD_ARGS=()
i=0
while [[ $i -lt ${#ARGS[@]} ]]; do
	case "${ARGS[$i]}" in
	# --input_vcf and --outdir are forwarded after the loop as absolute paths: nextflow is launched from $REPO_ROOT.
	--input_vcf) INPUT="${ARGS[$((i + 1))]}"; i=$((i + 1)) ;;
	--outdir) NF_OUTDIR="${ARGS[$((i + 1))]}"; i=$((i + 1)) ;;
	# --run_id is deliberately dropped from FORWARD_ARGS here, not forwarded as-typed: it's
	# re-added once, below, from $RUN_ID — the one place this script computes it — so Nextflow
	# never derives its own value in parallel (see the note below this loop for why that matters).
	--run_id) RUN_ID="${ARGS[$((i + 1))]}"; i=$((i + 1)) ;;
	-profile) PROFILE="${ARGS[$((i + 1))]}"; FORWARD_ARGS+=("${ARGS[$i]}" "${ARGS[$((i + 1))]}"); i=$((i + 1)) ;;
	--spip_tier) SPIP_TIER="${ARGS[$((i + 1))]}"; FORWARD_ARGS+=("${ARGS[$i]}" "${ARGS[$((i + 1))]}"); i=$((i + 1)) ;;
	--output_format) OUTPUT_FORMAT="${ARGS[$((i + 1))]}"; FORWARD_ARGS+=("${ARGS[$i]}" "${ARGS[$((i + 1))]}"); i=$((i + 1)) ;;
	--annotation_cache_dir) CACHE_DIR="${ARGS[$((i + 1))]}"; FORWARD_ARGS+=("${ARGS[$i]}" "${ARGS[$((i + 1))]}"); i=$((i + 1)) ;;
	-resume) RESUME=1; FORWARD_ARGS+=("${ARGS[$i]}") ;;
	*) FORWARD_ARGS+=("${ARGS[$i]}") ;;
	esac
	i=$((i + 1))
done

if [[ -z "$INPUT" ]]; then
	echo "error: --input_vcf is required (same as annotate_vcf.nf itself needs it)" >&2
	exit 2
fi
# The documented default profile is passed explicitly, so the run uses the profile the manifest records.
[[ " ${FORWARD_ARGS[*]} " == *" -profile "* ]] || FORWARD_ARGS=(-profile "$PROFILE" "${FORWARD_ARGS[@]}")

# nextflow is launched from $REPO_ROOT: a relative path given here (a --param value naming an existing
# file or directory, a -c / -params-file file) is made absolute from the caller's directory (MISC-42).
# PARAM_ARGS are the arguments that decide the params (-profile, -c, -params-file, --name [value]).
abs_if_path() { if [[ -n "$1" && "$1" != /* && -e "$PWD/$1" ]]; then printf '%s\n' "$PWD/$1"; else printf '%s\n' "$1"; fi; }
ABS_ARGS=() PARAM_ARGS=()
j=0
while [[ $j -lt ${#FORWARD_ARGS[@]} ]]; do
	a="${FORWARD_ARGS[$j]}" next="${FORWARD_ARGS[$((j + 1))]:-}"
	case "$a" in
	-profile | -c | -config | -params-file)
		v="$(abs_if_path "$next")"; ABS_ARGS+=("$a" "$v"); PARAM_ARGS+=("$a" "$v"); j=$((j + 1)) ;;
	--*=*)
		v="${a#*=}"; a="${a%%=*}=$(abs_if_path "$v")"; ABS_ARGS+=("$a"); PARAM_ARGS+=("$a") ;;
	--*)
		if [[ -n "$next" && "$next" != -* ]]; then
			v="$(abs_if_path "$next")"; ABS_ARGS+=("$a" "$v"); PARAM_ARGS+=("$a" "$v"); j=$((j + 1))
		else
			ABS_ARGS+=("$a"); PARAM_ARGS+=("$a")
		fi ;;
	*) ABS_ARGS+=("$a") ;;
	esac
	j=$((j + 1))
done
FORWARD_ARGS=("${ABS_ARGS[@]}")
# Relative paths are resolved from the caller's directory here and from $REPO_ROOT by nextflow.
[[ "$INPUT" = /* ]] || INPUT="$PWD/$INPUT"
FORWARD_ARGS+=(--input_vcf "$INPUT")

# run_id defaults to the input file name without .gz/.vcf; passed to Nextflow explicitly below.
if [[ -z "$RUN_ID" ]]; then
	RUN_ID="$(basename "$INPUT")"
	RUN_ID="${RUN_ID%.gz}"
	RUN_ID="${RUN_ID%.vcf}"
fi
FORWARD_ARGS+=(--run_id "$RUN_ID")

# The params this run will use, resolved by Nextflow itself from the same profile, -c files, -params-file
# and --param values (and the config values derived from them), not from `nextflow config`, which sees
# neither command-line params nor what they change (MISC-42). annotate_vcf.nf --dump_params writes them
# and stops; it runs in a scratch directory, without reports, so the real run's -resume history and
# pipeline_info are untouched.
DUMP_DIR="$(mktemp -d)"
trap 'rm -rf "$DUMP_DIR"' EXIT
printf 'trace.enabled = false\ntimeline.enabled = false\nreport.enabled = false\n' > "$DUMP_DIR/quiet.config"
if ! (cd "$DUMP_DIR" && "$NEXTFLOW_BIN" -q -log "$DUMP_DIR/nextflow.log" run "$MAIN_NF" "${PARAM_ARGS[@]}" \
		-c "$DUMP_DIR/quiet.config" --dump_params "$DUMP_DIR/params.json" >/dev/null 2>&1) || [[ ! -s "$DUMP_DIR/params.json" ]]; then
	echo "error: could not resolve the run's params (nextflow log: $DUMP_DIR/nextflow.log)" >&2
	trap - EXIT
	exit 2
fi
PARAMS_TSV="$(python3 -c 'import json, sys
for k, v in json.load(open(sys.argv[1])).items():
    if v is not None and not isinstance(v, (dict, list)):
        print(f"{k}\t{str(v).lower() if isinstance(v, bool) else v}")' "$DUMP_DIR/params.json")"
resolve_param() {
	printf '%s\n' "$PARAMS_TSV" | awk -F'\t' -v k="$1" '$1 == k { print $2; exit }'
}
BCFTOOLS="$(resolve_param bcftools)"
VEP_SIF="$(resolve_param vep_sif)"
VEP_CACHE_VERSION="$(resolve_param vep_cache_version)"
SPLICEAI_DISTANCE="$(resolve_param spliceai_distance)"
PANGOLIN_DISTANCE="$(resolve_param pangolin_distance)"

# Identity of everything outside this repo that shapes the output (reference FASTA, Pangolin db,
# SPiP script, LaBranchoR BED, VEP cache dir; the shared/utils code repo; each predictor's conda
# env). Names come from nextflow.config params, so the manifest records what THIS run resolved.
# A param that resolves to nothing is omitted, not recorded as an empty path.
EXTERNAL_ARGS=()
add_external() { # kind (--resource|--code-repo|--env) label param
	local v; v="$(resolve_param "$3")"
	[[ -n "$v" ]] && EXTERNAL_ARGS+=("$1" "$2=$v")
}
for p in fasta pangolin_db spip_script labranchor_bed labranchor_ism spliceai2_scores_dir absplice_scores_dir absplice_genes vep_dir clinvar_vcf gnomad_vcf splicevardb_vcf splicevault_file vep_cadd vep_utrannotator vep_spliceai_snv vep_spliceai_indel vep_revel vep_mastermind vep_loftool vep_dbnsfp vep_dbnsfp_fields vep_alphamissense vep_maxentscan_dir vep_remm vep_avi gnomad_an_exomes_bed gnomad_an_genomes_bed gene_restriction_bed hgnc_table spliceai_symbol_map enst_spip_map dbnsfp_aligned_columns gene_constraint_table transcript_exon_table splice_boundary_table; do
	add_external --resource "$p" "$p"
done
add_external --code-repo shared_utils shared_utils
for p in python_spliceai pangolin_python spip_rscript bcftools vcf_parser_python datasci_python; do
	add_external --env "$p" "$p"
done

# The folder Nextflow publishes into: --outdir (relative to the caller's directory), else the config default.
if [[ -n "$NF_OUTDIR" ]]; then
	[[ "$NF_OUTDIR" = /* ]] || NF_OUTDIR="$PWD/$NF_OUTDIR"
	FORWARD_ARGS+=(--outdir "$NF_OUTDIR")
else
	NF_OUTDIR="$REPO_ROOT/nf_work/annotation_out"
fi
OUTDIR="$NF_OUTDIR/$RUN_ID"
INFO_DIR="$OUTDIR/pipeline_info"
FORWARD_ARGS+=(--provenance_stamp "$INFO_DIR/TABLE_STAMP.json")
NF_LOG="$INFO_DIR/nextflow_$(date +%Y-%m-%d_%H-%M-%S).log"

RESUME_FLAG=()
[[ $RESUME -eq 1 ]] && RESUME_FLAG=(-resume)

echo "[run_annotate_vcf.sh] writing launch manifest to $INFO_DIR/RUN_MANIFEST.json"
python3 "$MANIFEST_PY" launch \
	--outdir "$OUTDIR" \
	--command-line "$NEXTFLOW_BIN -log $NF_LOG run annotate_vcf.nf ${FORWARD_ARGS[*]}" \
	--nextflow-main "$MAIN_NF" \
	--nextflow-binary "$NEXTFLOW_BIN" \
	--config "$CONFIG" \
	--input "$INPUT" \
	--run-id "$RUN_ID" \
	--profile "$PROFILE" \
	--spip-tier "$SPIP_TIER" \
	--output-format "$OUTPUT_FORMAT" \
	--bcftools "$BCFTOOLS" \
	--vep-sif "$VEP_SIF" \
	--vep-cache-version "$VEP_CACHE_VERSION" \
	--spliceai-distance "$SPLICEAI_DISTANCE" \
	--pangolin-distance "$PANGOLIN_DISTANCE" \
	${EXTERNAL_ARGS[@]+"${EXTERNAL_ARGS[@]}"} \
	"${RESUME_FLAG[@]:+--resume}" || {
	echo "error: failed to write launch manifest — aborting before launching nextflow" >&2
	exit 1
}

# Score cache: one version id per predictor, derived from the manifest just written (creates the
# version folder on first use), and the list of segments the run reads. A -resume keeps the list of
# the original launch, so the run's own new segments do not invalidate its cached tasks.
# A run whose provenance is incomplete is not started.
[[ -z "$CACHE_DIR" ]] && CACHE_DIR="$(resolve_param annotation_cache_dir)"
if [[ -n "$CACHE_DIR" && "$CACHE_DIR" != "null" && "$CACHE_DIR" != "false" ]]; then
	for p in spliceai pangolin; do
		VID="$(python3 "$REPO_ROOT/src/python/annotation_cache.py" version-id --predictor "$p" \
			--manifest "$INFO_DIR/RUN_MANIFEST.json" --cache-dir "$CACHE_DIR")" || {
			echo "error: no $p cache version for this run — aborting before launching nextflow" >&2
			exit 1
		}
		# Named after the version: a -resume with other scoring code lists that version's segments.
		SEG_LIST="$INFO_DIR/annotation_cache_segments.$p.$VID.txt"
		if [[ $RESUME -eq 0 || ! -f "$SEG_LIST" ]]; then
			python3 "$REPO_ROOT/src/python/annotation_cache.py" list-segments \
				--version-dir "$CACHE_DIR/$p/$VID" --output "$SEG_LIST" >/dev/null || {
				echo "error: could not list the $p cache segments — aborting before launching nextflow" >&2
				exit 1
			}
		fi
		echo "[run_annotate_vcf.sh] $p cache: $CACHE_DIR/$p/$VID ($(grep -c '\.vcf\.gz$' "$SEG_LIST") segments)"
		FORWARD_ARGS+=("--annotation_cache_version_$p" "$VID" "--annotation_cache_segments_$p" "$SEG_LIST")
	done
fi

echo "[run_annotate_vcf.sh] launching: $NEXTFLOW_BIN -log $NF_LOG run annotate_vcf.nf ${FORWARD_ARGS[*]}"
cd "$REPO_ROOT" && "$NEXTFLOW_BIN" -log "$NF_LOG" run annotate_vcf.nf "${FORWARD_ARGS[@]}"
EXIT_CODE=$?

echo "[run_annotate_vcf.sh] nextflow exited $EXIT_CODE — writing completion manifest"
python3 "$MANIFEST_PY" completed \
	--outdir "$OUTDIR" \
	--exit-code "$EXIT_CODE" \
	--nextflow-log "$NF_LOG"

# Run QC report (record counts, time and memory per process, failed attempts) into <run>/reports/.
# A failure here is reported but does not change the run's exit code.
DATASCI_PY="$(resolve_param datasci_python)"
"${DATASCI_PY:-python3}" "$REPO_ROOT/src/python/build_run_qc_report.py" \
	--run-dir "$OUTDIR" --nextflow-log "$NF_LOG" --bcftools "$BCFTOOLS" ||
	echo "warning: run QC report failed; the run itself is unaffected" >&2

# The manifest, any RUN_DIRTY patch and the Nextflow log/trace/timeline/report stay in the run's
# pipeline_info folder; run records are not added to this repository.
echo "[run_annotate_vcf.sh] done. Manifest: $INFO_DIR/RUN_MANIFEST.json"

exit $EXIT_CODE
