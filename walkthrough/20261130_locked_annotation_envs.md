# Rebuildable environments for SpliceAI, Pangolin and VCF tools (RP-01)

## Deployment

The Linux x86-64 locks in [`resources/conda/`](../resources/conda/) capture the artifact URLs and SHA-256 sums for Conda builds and pip wheels. The Conda locks were captured from the deployed `conda-meta` records. The pip locks select the public PyPI wheel by installed version and `WHEEL` tags. Pangolin itself runs the code and weights in [`src/external/Pangolin-main`](../src/external/Pangolin-main/) through `PYTHONPATH`. The `genomics` lock covers the installed build of `bcftools` and its runtime closure, including `tabix` and `bgzip` from `htslib`.

| Environment | Conda builds | pip wheels | Main versions |
| --- | ---: | ---: | --- |
| `spliceai_env` | 39 | 47 | Python 3.10.20, SpliceAI 1.3.1, TensorFlow 2.15.1 |
| `pangolin_env` | 47 | 41 | Python 3.12.13, PyTorch 2.13.0+cu130, NumPy 2.5.2, SciPy 1.18.0 |
| `genomics` | 36 | 0 | bcftools 1.21, htslib 1.21 |

With mamba on `PATH`, run `bash resources/conda/install_locked_envs.sh`. It installs at `/data_lab_PGP/resources/annotation/conda_envs/<name>/<digest>/` by default. The digest is the SHA-256 of the Conda lock followed by the pip lock when present. A successful build publishes a symlink to its original installation prefix and writes `annotation-env-lock.sha256` there. Keep published prefixes available for earlier runs. When a lock changes, run the installer again to build under the new digest.

Select `-profile standard,locked_envs` through [`run_annotate_vcf.sh`](../run_annotate_vcf.sh) to use the locked environments. The locked profile requires the expected digest markers and executable paths before starting tasks. Run manifests and table provenance record `lock_sha256` for each pinned environment. The executable paths enter the Nextflow task hashes, and the score cache includes the lock digest in its version identity. Keep SPiP, table processing and VEP on their existing configurations for this comparison.

## Local verification

Verified at 2026-11-30T15:59:30+01:00 on `aae87e4ccb607734be2418ff72db3a00a37f0da1` with the RP-01 working-tree changes. All three environments were published from the locks using mamba 2.5.0. Conda metadata matched the locked artifact hashes, and the 88 installed wheels matched their locked hashes and the shared environments' `RECORD` payload hashes. A repeat of the final installer recognized all three existing prefixes and exited successfully.

The retained Python suite passed 475 tests with zero skips. Nextflow 24.04.2 completed all 21 tasks in each local stub run. The assembly report and all nine merged VCF records matched, and the manifest writer recorded all three lock digests from the paths resolved by Nextflow.

A separate CPU check selected the two synthetic alleles at `chr14:23415600` using `bcftools view --no-version -r chr14:23415600 -Ov`. It ran [`annotate_spliceai.py`](../src/python/annotate_spliceai.py) and `python -m pangolin.pangolin` with `-d 4999`, using the published model code and the same reference in each environment. Both alleles received scores from both predictors. The complete VCF records, including `SpliceAI`, `Pangolin` and `PangolinTissue`, matched byte-for-byte between the shared and locked environments. `bgzip -c`, `tabix -p vcf` and the indexed `bcftools view` query also produced identical files and records.

Local reference and fixture identities are recorded below. The FASTA is the local mapping of the GATK GRCh38 bundle. Its `.fai` digest matches the cluster manifest for the original synthetic fixture run. Pangolin uses the GENCODE 45 Ensembl_canonical database.

| Input | SHA-256 |
| --- | --- |
| GRCh38 `Homo_sapiens_assembly38.fasta` | `93157a161863464c9435062fd67c173fdaf99cb8b32f1455018361387ffa5564` |
| `Homo_sapiens_assembly38.fasta.fai` | `edefd93c489dc1baefad312f40388089f8db5cf6dcc3ba0955669ead274e8b6b` |
| `gencode.v45.ensembl_canonical.grch38.db` | `55831b7679132a7dd868f8aa65a5e6cdfa298993a29460c846f276b3d5eeb8c` |
| `an_spliceai2_fixture.vcf.gz` | `57c82c7db7abff9777c444a3e58d82c6ea965f46f812a98b43b4e0312f9e13af` |

## Cluster verification

Verified at 2026-11-30T16:37:24+01:00 from `/mnt/scratch/mruizp/rp01-fixture.H3Z4ieiR`. Mario ran both profiles on SGE. The two manifests report the same input SHA-256 and exit code 0, and both traces show 21 completed tasks. The four SpliceAI records, four Pangolin records, nine merged VCF records and the final TSV with 174 data rows matched byte-for-byte. The `locked` manifest records the three expected `lock_sha256` values.

Run the existing nine-record synthetic GRCh38 fixture twice on a cluster launch host. Use fresh output and work directories, disable the score cache, select CPU inference and write TSV to compare the final table contents directly. Both runs use the same fixture, reference and current code. Verify that both exit successfully before comparing the outputs.

```bash
set -euo pipefail
fixture=test_data/raw_vcfs/an_spliceai2_fixture.vcf.gz
run_dir=$(mktemp -d /mnt/scratch/mruizp/rp01-fixture.XXXXXXXX)
printf "env.CUDA_VISIBLE_DEVICES = '-1'\n" > "$run_dir/cpu.config"
bash run_annotate_vcf.sh -profile standard -c "$run_dir/cpu.config" \
  --input_vcf "$fixture" --run_id shared --outdir "$run_dir" -work-dir "$run_dir/work.shared" \
  --output_format tsv --annotation_cache_dir false
bash run_annotate_vcf.sh -profile standard,locked_envs -c "$run_dir/cpu.config" \
  --input_vcf "$fixture" --run_id locked --outdir "$run_dir" -work-dir "$run_dir/work.locked" \
  --output_format tsv --annotation_cache_dir false

bcftools=/data_lab_PGP/shared/utils/conda_envs/genomics/bin/bcftools
for predictor in SpliceAI Pangolin; do
  for run in shared locked; do
    "$bcftools" view --no-version -H "$run_dir/$run/predictors/$run.ann$predictor.vcf.gz" \
      > "$run_dir/$run.$predictor.records"
  done
  cmp "$run_dir/shared.$predictor.records" "$run_dir/locked.$predictor.records"
done
grep -q 'SpliceAI=' "$run_dir/locked.SpliceAI.records"
grep -q 'PangolinTissue=' "$run_dir/locked.Pangolin.records"
for run in shared locked; do
  "$bcftools" view --no-version -H "$run_dir/$run/annotation/$run.annotated.vcf.gz" \
    > "$run_dir/$run.annotated.records"
done
cmp "$run_dir/shared.annotated.records" "$run_dir/locked.annotated.records"
cmp "$run_dir/shared/tables/shared.parsed.clean.tsv" "$run_dir/locked/tables/locked.parsed.clean.tsv"
python3 - "$run_dir/locked/pipeline_info/RUN_MANIFEST.json" <<'PY'
import json
import sys

with open(sys.argv[1]) as stream:
    envs = json.load(stream)['launch']['external_provenance']['envs']
for name in ('python_spliceai', 'pangolin_python', 'bcftools'):
    env = envs[name]
    assert env['lock_sha256'] in env['binary'], name
    print(name, env['lock_sha256'])
PY
printf 'Matching fixture outputs in %s\n' "$run_dir"
```
