# Repository guidance for coding agents

## Project scope

This repository contains a Snakemake workflow for human GRCh38 whole-genome
cfDNA generated with Illumina 5-base chemistry and processed with DRAGEN 4.5.4.
The production policy is tumor-only, non-UMI processing with ordinary duplicate
marking.

Do not broaden the core workflow to WES, non-human references, Sequenza, or
inferred matched-normal analysis without an explicit design decision and
biologically valid metadata.

## Source of truth

- The configured DRAGEN-format FASTQ manifest defines the sample set.
- A pair or contrast file must never create samples or imply biological pairing.
- The development cohort has no true matched normal samples.
- Treat any local legacy implementation as reference material, not as the
  active specification.
- Scheduler records, logs, declared outputs and indexes, and a no-op dry-run
  outrank old task notes when assessing execution state.

## Repository layout

- `workflow/Snakefile`: active DAG.
- `workflow/lib/`: pure command/configuration helpers.
- `workflow/scripts/`: deterministic scripts called by rules.
- `workflow/envs/`: optional-module software environments.
- `config/`: generic examples only; `config/config.yaml` is site-local.
- `profiles/`: local profile and generic SLURM template; the active SLURM
  `config.yaml` is site-local.
- `tests/`: pure-Python unit tests.
- `docs/`: stable architecture and module documentation.

Do not commit local legacy snapshots, execution transcripts, production
manifests, job scripts, slide decks, caches, or runtime output.

## Workflow design rules

1. One biological sample is one wildcarded DRAGEN Snakemake job.
2. Never loop over a cohort inside a single DRAGEN rule.
3. Serialize appliance access with the global `dragen` resource rather than
   fake DAG dependencies.
4. Keep account, partition, node, and project paths in ignored site-local
   configuration.
5. Keep the default target lightweight and fail-closed.
6. Declare meaningful outputs and indexes rather than generic success markers.
7. Treat source FASTQs and reference data as read-only.
8. Keep external side effects outside ordinary analysis targets.
9. Preserve tumor-only semantics in variant annotation and MAF generation.
10. Keep methylation calls separate from coordinate/reference-based
    fragmentomic measurements.

## Testing policy

Progress from the least invasive checks:

1. static inspection and unit tests;
2. configuration validation and Python compilation;
3. Snakemake DAG construction and `--dry-run --printshellcmds`;
4. exactly one authorized real sample;
5. declared-output, log, scheduler, and no-op dry-run verification;
6. only then, deliberate scale-out.

Run the pure-Python suite before proposing a change:

```bash
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -v
python -m compileall -q workflow scripts tests
```

Do not launch DRAGEN merely to test syntax or DAG construction. A dry-run,
generated job, or partial output directory is not production completion.

## Safety and data policy

- Never copy sequencing data into Git.
- Never commit sample identifiers or real FASTQ paths.
- Never modify, move, delete, or overwrite source FASTQs or references.
- Keep `execution.enable_dragen: false` until a reviewed run is authorized.
- Keep optional modules disabled until their inputs and resources are verified.
- Delivery requires both explicit delivery gates and an explicit target because
  it can register data, copy archives, and send email.
- Before cleanup code is added, prove that its targets cannot resolve to input,
  reference, repository, or shared archive directories.

## Documentation expectations

Update the README and relevant stable module document whenever behavior,
configuration, outputs, or safety gates change. Do not describe synthetic
contrasts as true tumor/normal pairs, tumor-only variants as validated somatic
events, structural output checks as biological validation, or incomplete runs
as successful.
