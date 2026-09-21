# Legacy QC, annotation, and report integration

## Scope

The compatible parts of the legacy production workflow are now connected to
the human GRCh38 WGS cfDNA pipeline. They remain optional under
`postprocessing.enabled: false` and live in the single `workflow/Snakefile`.
Every primary operation is wildcarded by biological sample; only the final
cohort report concatenates per-sample summaries.

## Retained or replaced

| Legacy function | New implementation | Decision |
|---|---|---|
| `fastqc_raw` | `fastqc_raw` | Retained per sample. Each manifest FASTQ is read directly; the old large concatenated FASTQ copies are eliminated. |
| DRAGEN mapping/coverage/methylation/variant metrics | `summarize_dragen_qc` | Added explicit tidy normalization of all emitted DRAGEN metric rows. |
| `bcftools` PASS selection | `select_annotated_pass_variants` | Retained with bgzip output and tabix index as declared outputs. |
| VEP annotation | `vep98_annotate`, `compress_vep98_vcf` | Retained offline with explicit Homo sapiens GRCh38 cache release 98 and matching FASTA. |
| Tumor-only MAF | `vcf2maf_tumor_only` | Retained per sample with vcf2maf 1.6.18 and no normal identifier. |
| DNA damage | Three per-sample DNA-damage rules plus cohort plot | Retained with the legacy 5-million-read method and explicit tools/reference. |
| `multiqc` | `multiqc_sample` | Retained as a per-sample report over FastQC plus DRAGEN metrics. |
| spreadsheet/DRAGEN/Word reports | Local reports plus gated institutional delivery rules | Both deterministic local reports and legacy institutional reports are retained. |

The detailed production and delivery rules are documented in
`docs/PRODUCTION_POSTPROCESSING.md`.

## Deliberately not carried forward

- Paired somatic, Conpair, joint germline, and any sample grouping from
  `contrast.csv`: the current data contain no biological matched normals.
- Combined MAF, CRAVAT, and SigProfiler remain excluded cohort-level analyses.
- FastQ Screen, Kraken/Krona, ancestry, and Somalier are useful
  possible extensions, but they require separately verified databases,
  marker resources, or assay-specific interpretation. They are not silently
  pointed at legacy shared paths.
- Email, DME registration, and archive copying are explicit, fail-closed rules
  under the separately requested `production_delivery` target. They are never
  part of the normal/default analysis DAG and do not accept `contrast.csv`.
- WES, non-human, Sequenza, and mandatory tumor-normal branches.

## Outputs

```text
results/qc/{sample}/
  fastqc/                         # FastQC HTML/ZIP files
  fastqc.outputs.tsv              # exact FASTQ-to-output manifest
  dragen.metrics.tsv              # all normalized DRAGEN metric rows
  multiqc.html
  multiqc_data/

results/annotation/{sample}/
  {sample}.hard-filtered.pass.vcf.gz
  {sample}.hard-filtered.pass.vcf.gz.tbi
  {sample}.pass.summary.tsv

results/reports/{sample}/
  cfdna_pipeline.summary.tsv
  cfdna_pipeline.report.html

results/reports/
  cfdna_pipeline.all_samples.tsv
  cfdna_pipeline.all_samples.html
```

The annotation summary counts VCF records as PASS, SNV-shaped, indel-shaped,
or multiallelic. These are file-content summaries, not proof of acquired
somatic mutations, cancer status, or tumor fraction. The sample report selects
a small named set of DRAGEN mapping/coverage/methylation fields and, when the
fragmentomics module is enabled, appends its documented metric rows. The
cohort report only concatenates samples.

## Configuration and execution

The pinned environment is `workflow/envs/postprocessing.yaml` with Python
3.11, FastQC 0.12.1, bcftools/htslib 1.21, and MultiQC 1.30. Important toggles
and executable names are under `postprocessing` in the YAML configuration.

The default DAG remains validation-only while both optional modules are
disabled. Inspect exactly one configured manifest sample with:

```bash
snakemake --snakefile workflow/Snakefile --profile profiles/local \
  --dry-run --printshellcmds postprocessing_test
```

For a real run, both `execution.enable_dragen` and
`postprocessing.enabled` must reflect the intended boundary. If valid DRAGEN
outputs already exist, request the downstream target directly; never enable a
cohort target merely to test syntax.
