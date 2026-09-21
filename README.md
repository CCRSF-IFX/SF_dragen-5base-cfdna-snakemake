# DRAGEN 5-base cfDNA WGS workflow

[![Unit tests](https://github.com/CCRSF-IFX/SF_dragen-5base-cfdna-snakemake/actions/workflows/unit-tests.yml/badge.svg)](https://github.com/CCRSF-IFX/SF_dragen-5base-cfdna-snakemake/actions/workflows/unit-tests.yml)

A fail-closed Snakemake workflow for non-UMI Illumina 5-base whole-genome
cfDNA on human GRCh38. The core path runs one DRAGEN 4.5.4 tumor-only job per
sample and produces alignment, methylation, small-variant, CNV, and SV outputs.
Optional branches add fragmentomics, UXM tissue-of-origin deconvolution,
QC/annotation/reporting, and explicitly gated institutional delivery.

> **Development status:** command construction, configuration validation, and
> 36 pure-Python unit tests are verified on the target Linux host. The first
> real DRAGEN sample run has not yet been verified as complete, and optional
> branches still require module-specific real-data validation. This workflow is
> not clinically validated. DRAGEN execution is disabled by default.

## Scope

The core workflow deliberately supports one narrow assay:

- human GRCh38 whole-genome sequencing;
- paired-end cfDNA generated with Illumina 5-base chemistry;
- tumor-only processing because the development cohort has no true matched
  normal samples;
- non-UMI processing with ordinary duplicate marking;
- DRAGEN 4.5.4 methylation, small-variant, CNV, and SV calling.

It does **not** infer tumor/normal relationships from contrast labels, support
WES or non-human references, run Sequenza, or turn tumor-only variants into
validated somatic or clinical findings.

## Workflow overview

```text
DRAGEN-format FASTQ manifest
        |
        +-- input and scope validation
        |
        +-- one-sample FASTQ list
                |
                +-- DRAGEN 5-base (one wildcard job per sample)
                        +-- coordinate-sorted BAM + BAI
                        +-- methylation calls and metrics
                        +-- SNV/indel, CNV, and SV calls
                        |
                        +-- optional fragmentomics
                        +-- optional UXM deconvolution
                        +-- optional QC, annotation, and reports
                                |
                                +-- separately gated delivery actions
```

The `dragen=1` global Snakemake resource serializes access to one DRAGEN
appliance without introducing artificial dependencies between samples.

## Requirements

- Linux or an HPC environment with a supported SLURM installation;
- Python 3.11;
- Snakemake 9.26.1 and `snakemake-executor-plugin-slurm` 2.8.0, pinned in
  [`environment/snakemake.lock.txt`](environment/snakemake.lock.txt);
- licensed DRAGEN 4.5.4 software;
- a compatible linear GRCh38 5-base hash table and the configured GRCh38
  reference/variant resources;
- paired-end FASTQs described by a DRAGEN-format manifest.

DRAGEN, large reference files, FASTQs, and production configuration are not
distributed in this repository.

## Quick start

### 1. Create the orchestration environment

The project filesystem at the development site is mounted `noexec`, so the
example installs the locked environment in an executable user-owned location:

```bash
uv venv "$HOME/.venvs/dragen-5base-cfdna-snakemake" --python 3.11
uv pip install \
  --python "$HOME/.venvs/dragen-5base-cfdna-snakemake/bin/python" \
  -r environment/snakemake.lock.txt
env -u PYTHONPATH \
  "$HOME/.venvs/dragen-5base-cfdna-snakemake/bin/python" -m pip check
```

No shell-profile or shared-software changes are required.

### 2. Configure the workflow

```bash
cp config/config.example.yaml config/config.yaml
cp profiles/slurm/config.example.yaml profiles/slurm/config.yaml  # for SLURM
```

Both destination files are ignored by Git. In `config/config.yaml`:

1. point `samples.fastq_list` to the real manifest;
2. replace reference, executable, and scratch placeholders;
3. set `testing.sample` to exactly one manifest sample;
4. leave `execution.enable_dragen: false` while validating the DAG and command;
5. leave optional modules and delivery disabled until each is deliberately
   configured and reviewed.

The manifest format is shown in
[`config/samples.example.csv`](config/samples.example.csv):

```csv
RGID,RGSM,RGLB,RGPL,Lane,Read1File,Read2File
example_rg1,example_sample,WGS,Illumina,1,/path/to/R1.fastq.gz,/path/to/R2.fastq.gz
```

`RGSM` is the sample wildcard. Multiple rows per `RGSM` are supported for
multiple lanes/read groups. The manifest—not a contrast or pair file—is the
authoritative sample list.

### 3. Test and inspect

Use the environment's Python explicitly when it is not active:

```bash
PYTHON="$HOME/.venvs/dragen-5base-cfdna-snakemake/bin/python"

PYTHONDONTWRITEBYTECODE=1 env -u PYTHONPATH \
  "$PYTHON" -m unittest discover -s tests -v

# The default target validates inputs only.
env -u PYTHONPATH "$PYTHON" -m snakemake \
  --snakefile workflow/Snakefile --profile profiles/local --dry-run

# Expand exactly testing.sample and print the proposed DRAGEN command.
env -u PYTHONPATH "$PYTHON" -m snakemake \
  --snakefile workflow/Snakefile --profile profiles/local \
  --dry-run --printshellcmds dragen_test
```

Do not enable DRAGEN merely to test syntax. Before a real one-sample run,
inspect every path and option printed by the dry-run, verify the scratch root
is writable on the DRAGEN node, set `execution.enable_dragen: true`, and request
the explicit one-sample target through the reviewed SLURM profile:

```bash
env -u PYTHONPATH "$PYTHON" -m snakemake \
  --snakefile workflow/Snakefile --profile profiles/slurm \
  --resources dragen=1 dragen_test
```

Scale beyond one sample only after the declared BAM, index, methylation,
variant, CNV, SV, metrics, logs, and benchmark outputs have all been checked.

## Main targets

| Target | Purpose | Default safety state |
|---|---|---|
| `all` | Validate scope, manifest, files, and enabled-module configuration | Validation only when optional modules are disabled |
| `dragen_test` | Expand `testing.sample` into one DRAGEN job | Fails unless `execution.enable_dragen: true` for execution |
| `fragmentomics_test` | Run/inspect fragmentomics for `testing.sample` | `fragmentomics.enabled: false` |
| `postprocessing_test` | Run/inspect downstream QC, annotation, and reporting for `testing.sample` | `postprocessing.enabled: false` |
| `uxm_deconvolution` | Convert selected methylation BAMs to PAT and run UXM | `uxm.enabled: false` |
| `production_delivery` | Institutional reports, DME registration, archive copy, and email | Requires both delivery gates and an explicit target |

The delivery chain can change external systems. It requires both
`delivery.enabled: true` and `delivery.allow_external_side_effects: true`; it is
never part of the ordinary default DAG.

## Outputs

Selected output roots are:

```text
results/
  validation/inputs.ok.json
  dragen/{sample}/                 # BAM, BAI, methylation, variants, metrics
  fragmentomics/{sample}/          # length, DELFI, end motifs, WPS, provenance
  uxm/                             # PAT files, proportions, validation report
  qc/{sample}/                     # FastQC, DRAGEN metrics, MultiQC, damage
  annotation/{sample}/             # annotated/PASS variants and summaries
  reports/{sample}/                # sample reports
  reports/cfdna_pipeline.all_samples.*
  delivery/                        # only when explicitly enabled/requested

logs/
  dragen/{sample}.stdout.log
  dragen/{sample}.stderr.log
  benchmarks/
```

`results/`, `logs/`, `work/`, and `.snakemake/` are runtime state and are not
committed.

## Optional modules

- **Fragmentomics:** fragment-length distributions, DELFI regional ratios,
  reference-derived 4-mer end motifs and MDS, and TSS WPS using FinaleToolkit
  1.1.0. See [`docs/FRAGMENTOMICS.md`](docs/FRAGMENTOMICS.md).
- **UXM:** DRAGEN XM/XG-aware BAM-to-PAT conversion followed by reference-based
  tissue/cell-type deconvolution. See
  [`docs/UXM_DECONVOLUTION.md`](docs/UXM_DECONVOLUTION.md).
- **QC, annotation, and reporting:** FastQC, normalized DRAGEN metrics, offline
  VEP 98, tumor-only MAF, DNA-damage estimates, MultiQC, and deterministic
  sample/cohort reports. See
  [`docs/LEGACY_QC_ANNOT_REPORT.md`](docs/LEGACY_QC_ANNOT_REPORT.md).
- **Institutional delivery:** external reporting, DME registration, archive
  copy, and notification behind explicit side-effect gates. See
  [`docs/PRODUCTION_POSTPROCESSING.md`](docs/PRODUCTION_POSTPROCESSING.md).

## Testing and reproducibility

The repository includes pure-Python unit tests for:

- manifest parsing and scope validation;
- deterministic DRAGEN command construction, including the non-UMI duplicate
  marking policy;
- fragmentomics configuration and summary metrics;
- tumor-only postprocessing and delivery gates;
- DRAGEN methylation BAM-to-PAT conversion and UXM output validation.

Run them with:

```bash
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -v
python -m compileall -q workflow scripts tests
```

GitHub Actions runs the same checks with Python 3.11. The locked orchestration
environment is separate from module-specific Conda environments under
`workflow/envs/`; use `--software-deployment-method conda` when executing
rules that declare a Conda environment.

## Scientific and operational boundaries

- Tumor-only variant records are not proof of acquired somatic variation,
  cancer status, or clinical significance.
- The development data contain no true matched normal samples. Synthetic pair
  labels must never drive biological interpretation.
- Fragmentomic measurements from 5-base BAMs require assay-specific controls
  and calibration; they are not automatically interchangeable with ordinary
  WGS baselines.
- Reference-derived end motifs describe reference sequence at aligned fragment
  endpoints. Methylation calls remain a separate DRAGEN output layer.
- UXM proportion-sum checks establish file structure, not biological validity.
- A generated DAG, printed command, or partial output directory is not a
  completed production run. Confirm scheduler records, logs, every declared
  output/index, and a no-op dry-run before calling a sample complete.

## Repository layout

```text
config/                 Generic configuration and manifest examples
docs/                   Architecture and module documentation
environment/            Locked Snakemake orchestration environment
profiles/               Local profile and generic SLURM template
resources/fragmentomics Small deterministic GRCh38-derived resources
scripts/                Standalone converters used by the workflow
tests/                  Pure-Python unit tests
workflow/Snakefile      Complete DAG
workflow/lib/           Validated command/configuration helpers
workflow/scripts/       Deterministic workflow scripts
workflow/envs/          Optional-module software environments
```

See [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md) for design details and
[`CONTRIBUTING.md`](CONTRIBUTING.md) before changing workflow behavior.

## Data and licensing

Never commit FASTQs, BAMs, VCFs, sample identifiers, production configuration,
credentials, or institution-specific paths. Site-local configuration and the
authoritative production manifest belong only in ignored files.

DRAGEN is commercial software and is not distributed here. External tools and
reference resources retain their own licenses and citation requirements. This
repository currently has no open-source license; do not redistribute it until
institutional ownership and licensing have been confirmed.
