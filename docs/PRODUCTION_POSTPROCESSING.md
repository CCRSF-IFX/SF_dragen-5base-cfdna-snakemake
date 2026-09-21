# Production postprocessing and delivery

The workflow retains the legacy production stages in the single
`workflow/Snakefile`, while preserving one independently schedulable job per
biological sample. These stages are optional in configuration and do not run in
the default validation-only DAG.

## Per-sample computation

`vep98_annotate` annotates each DRAGEN tumor-only hard-filtered VCF offline with
the institutional Homo sapiens GRCh38 cache release 98. The indexed
chr-prefixed institutional GRCh38 FASTA matches DRAGEN output contigs. The
local configuration pins the available VEP engine 109.3; the
scientific annotation release is fixed by `--cache_version 98`. The complete VEP
VCF is retained, compressed, indexed, and used for PASS-record summaries.

`vcf2maf_tumor_only` uses vcf2maf 1.6.18 with `--inhibit-vep`. It sets only
`--tumor-id` and `--vcf-tumor-id`. No normal identifier is supplied, and no
pairing or biological interpretation is derived from the legacy contrast file.

The DNA-damage chain reproduces the legacy method: BBTools selects 5,000,000
reads from each final BAM; `split_mapped_reads2.pl`, `estimate_damage.pl`, and
`plot_damage.R` produce a table and plot. Intermediate sampled BAM, FASTQs, and
mpileups are temporary. The table and PNG are retained under
`results/qc/{sample}/`. A cohort plot only concatenates estimate tables for the
legacy plotting tool.

Legacy thresholds are explicit: split-read base quality 0, mapping quality 10,
estimator quality 30, coverage 1-100, and soft-masked reference handling on.

## Institutional delivery

The delivery chain is explicit rather than attached to a global success hook:

1. `stage_legacy_delivery_sample` creates a zero-copy hard-link view named
   `Sample_{sample}` for tools requiring the old layout.
2. `institutional_sequencing_report` runs `run_GenerateAllReports.pl`.
3. `institutional_dragen_reports` creates the DRAGEN Excel and Word reports.
4. `dme_register_analysis` invokes `run_meta2json_dragen.py` without
   `--skipDME`, so it performs DME registration. No contrast is supplied, and
   the rule requires the generated DME-check report to be non-empty before it
   records completion.
5. `archive_delivery_reports` copies declared reports and run XML files,
   refuses to overwrite existing archive files, and records every copy.
6. `send_delivery_email` sends the legacy success notification only after both
   archive copy and DME registration complete.

Request `production_delivery` only after populating all `delivery.metadata`
fields. Every state-changing rule requires both `delivery.enabled: true` and
`delivery.allow_external_side_effects: true`. The second switch is an operator
gate because DME, email, and the archive are external production systems.

## Boundaries

- Human GRCh38 WGS cfDNA only.
- No matched-normal analysis and no normal IDs in vcf2maf.
- No use of synthetic contrast metadata by postprocessing or delivery.
- No Sequenza, combined cohort MAF, cancer classifier, or biological inference.
- Delivery staging uses hard links and fails across filesystems rather than
  silently staging symlinks unsuitable for archival registration.
