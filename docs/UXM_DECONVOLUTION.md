# UXM tissue-of-origin deconvolution

## Scope

This optional module estimates reference-based tissue/cell-type proportions
from DRAGEN 5-base cfDNA methylation BAMs. It has exactly two computational
rules in `workflow/Snakefile`:

1. `bam_to_uxm_pat` converts one sample BAM per wildcard job to a bgzipped,
   CSI-indexed wgbs_tools PAT file.
2. `uxm_deconvolution` runs UXM jointly over the explicitly configured PAT
   cohort and writes a cell-type-by-sample proportion matrix plus a validation
   report.

The module never reads `contrast.csv` and makes no matched-normal assumption.
It is disabled by default.

## Why the custom converter is required

The standard wgbs_tools `bam2pat` path assumes Bismark alignment and its exact
strand/orientation conventions. The supplied `scripts/dragen_bam2pat.py`
instead reads DRAGEN's XM and XG tags, maps CpG calls through the DRAGEN-specific
hg38 CpG dictionary, merges mate calls, and writes the PAT representation UXM
expects. The supplied converter is byte-identical to the tested
wgbs_tools-compatible site copy as of this integration.

## Configuration

Set `uxm.enabled: true` only for a deliberate execution. `uxm.samples` controls
the cohort independently of synthetic contrast metadata. During development,
use one manifest sample. A complete indexed BAM can be supplied through
`uxm.bam_inputs.overrides`; otherwise the module consumes the corresponding
`results/dragen/{sample}/{sample}_tumor.bam` and `.bai`.

The required hg38 resources are:

- the DRAGEN-specific `CpG.bed.gz` and its `.csi` or `.tbi` index;
- a matching indexed GRCh38 FASTA, used to verify CpG coordinate convention;
- `Atlas.U250.l4.hg38.full.tsv` for four-CpG UXM deconvolution.

The deconvolution rule prepends the configured wgbs_tools directory to `PATH`
because UXM calls `wgbstools homog` internally. Memoization is isolated under
the configured project work directory; it does not write beside source BAMs or
reference resources.

## Outputs

For each configured sample:

```text
results/uxm/pat/{sample}.pat.gz
results/uxm/pat/{sample}.pat.gz.csi
```

The cohort rule writes:

```text
results/uxm/uxm_deconvolution.csv
results/uxm/uxm_deconvolution.validation.json
```

The validation report requires finite non-negative proportions and verifies
that every sample column sums to 1 within `1e-5`. These are structural checks,
not biological validation of tissue-of-origin estimates.

## Safe validation and execution

With the local configuration still disabled, inspect the one-sample DAG by
temporarily enabling UXM only in a disposable config copy and setting
`uxm.samples` to a single authoritative manifest sample:

```bash
snakemake --snakefile workflow/Snakefile --profile profiles/local \
  --configfile /path/to/disposable.one-sample.yaml \
  --software-deployment-method conda \
  --dry-run --printshellcmds uxm_deconvolution
```

Do not use the interrupted Step-5 BAM. Validate one complete BAM-to-PAT and UXM
run before increasing `uxm.samples` to the cohort. No real UXM execution is part
of this integration.
