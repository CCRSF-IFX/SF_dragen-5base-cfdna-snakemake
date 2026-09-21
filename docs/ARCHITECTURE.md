# DRAGEN 5-base cfDNA Snakemake architecture

## Scope

The new core workflow is intentionally narrow:

- human only
- GRCh38
- whole-genome sequencing only
- Illumina 5-base chemistry
- cfDNA as the primary specimen type
- non-UMI DRAGEN processing with duplicate marking enabled
- no WES code
- no non-human references
- no Sequenza

The current development dataset contains cfDNA samples only and has no true matched normals.

## Source of truth

The DRAGEN-format manifest selected by `samples.fastq_list` is the authoritative
source of samples. Production manifests are site-local and are never committed.

A contrast/pair file must never determine which samples exist. Synthetic
tumor/normal labels may exercise a code path only; they must not be interpreted
biologically.

## Core DAG

```text
FASTQ manifest
    |
    +--> input validation
    |
    +--> per-sample DRAGEN FASTQ list
            |
            +--> DRAGEN 5-base, one wildcard job per sample
                    |
                    +--> BAM + mapping metrics
                    +--> methylation outputs + methylation metrics
                    +--> small variants
                    +--> CNV
                    +--> SV
                    |
                    +--> optional per-sample fragmentomics
                    |       +--> fragment length
                    |       +--> DELFI
                    |       +--> end motifs --> MDS
                    |       +--> TSS WPS
                    |       +--> sample summary + provenance
                    |
                    +--> optional downstream annotation/QC
                            +--> raw FastQC
                            +--> DRAGEN metric normalization
                            +--> annotated PASS VCF + record summary
                            +--> per-sample MultiQC
                            +--> sample report --> cohort report
```

True matched-normal analysis, if added later, is a separate optional branch with explicit metadata. It is not inferred from a testing contrast file.

## Snakemake design rules

1. One sample = one DRAGEN Snakemake job.
2. Do not loop over all samples inside one `run:` block.
3. Do not serialize hardware by introducing fake biological dependencies.
4. Serialize the DRAGEN node/device with the global Snakemake resource `dragen=1` (or a higher verified appliance count).
5. Keep SLURM partition/account/node settings in the SLURM profile rather than biological rules.
6. Declare meaningful DRAGEN output files rather than relying on generic completion sentinel files wherever practical.
7. Input FASTQs are read-only.
8. Large sequencing data and output directories are never committed to Git.
9. The default `all` target remains lightweight while fragmentomics is disabled;
   `dragen_test` and `fragmentomics_test` each explicitly select one configured
   manifest sample.
10. Fragmentomics consumes a coordinate-sorted BAM plus index through a
    per-sample configuration abstraction and never uses a contrast file.

## DRAGEN mode

The initial production implementation targets DRAGEN 4.5.4 5-base somatic tumor-only WGS because there are no true matched normals in the development cohort. Each job receives a generated one-sample FASTQ list; the global 48-sample manifest is never passed directly to DRAGEN.

The selected command uses a verified linear GRCh38 5-base hash table, ordinary duplicate marking, methylation conversion and cytosine report, small-variant systematic noise, CNV self-normalization with population B-alleles, SV systematic noise, Nirvana annotation, and germline tagging. UMI processing is intentionally not enabled. Legacy options remain reference material rather than the specification.

## Implementation and validation status

The wildcarded core DAG, optional modules, configuration validators, and
pure-Python unit suite are implemented. The core and explicit one-sample DAGs
construct on the target Linux host, and DRAGEN command construction is covered
by tests.

No complete end-to-end production sample has yet passed all declared-output,
index, log, scheduler, and no-op dry-run checks. Optional fragmentomics, UXM,
postprocessing, and delivery branches are implemented but still require their
own controlled real-data validation. They must not be described as
production-validated until that evidence exists.
