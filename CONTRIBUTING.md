# Contributing

This workflow processes sensitive genomic data and controls licensed DRAGEN
hardware. Keep changes small, reviewable, and fail-closed.

## Before changing code

- Read `README.md`, `AGENTS.md`, and `docs/ARCHITECTURE.md`.
- Preserve the fixed core scope: human GRCh38 WGS cfDNA, Illumina 5-base,
  tumor-only, and non-UMI duplicate marking.
- Use generic examples. Never commit real sample identifiers, FASTQ paths,
  production configuration, credentials, run logs, or result files.
- Keep site account, partition, node, executable, and reference paths in ignored
  local configuration.

## Development checks

Run the pure-Python checks first:

```bash
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -v
python -m compileall -q workflow scripts tests
```

Then build the DAG without executing jobs:

```bash
snakemake --snakefile workflow/Snakefile --profile profiles/local --dry-run
snakemake --snakefile workflow/Snakefile --profile profiles/local \
  --dry-run --printshellcmds dragen_test
```

The second command requires `testing.sample` to name one sample in the local
manifest. A dry-run must keep `execution.enable_dragen: false`.

## Pull requests

A change that affects commands, inputs, outputs, resource requests, or safety
gates should include:

- a focused test where practical;
- the relevant README/module documentation update;
- the exact dry-run or unit-test evidence;
- a clear statement of what was not executed or validated.

Do not include production data in an issue, pull request, screenshot, artifact,
or CI log. Do not claim production completion from a generated DAG, submitted
job, partial directory, or a success marker alone.

## Real-data execution

Real DRAGEN or delivery execution requires an explicit operational review
outside an ordinary code-only change. Begin with one sample. Delivery actions
must remain behind both configuration gates and the explicit
`production_delivery` target.
