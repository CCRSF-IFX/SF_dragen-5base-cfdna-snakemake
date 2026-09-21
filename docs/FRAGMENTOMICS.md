# cfDNA fragmentomics v1

## Purpose and boundaries

This optional branch describes physical cfDNA fragment patterns in a human
GRCh38 paired-end WGS BAM. It is a per-sample analysis: no case/control model,
matched normal, tumor-fraction estimate, cancer classifier, or biological use
of contrast metadata is present.

The implementation uses FinaleToolkit 1.1.0. The pinned environment is
`workflow/envs/fragmentomics.yaml`. Set `fragmentomics.enabled: true` only for a
deliberately selected run; it is `false` in the example and local development
configurations.

## Input and DAG

Each `{sample}` independently requires a readable coordinate-sorted BAM, its
BAI, and GRCh38-compatible primary-contig lengths. BAM paths come from
`fragmentomics.bam_inputs.overrides`, optional `{sample}` templates, or the
natural DRAGEN output `results/dragen/{sample}/{sample}_tumor.bam[.bai]`.

```text
coordinate-sorted BAM + BAI
    +-- fragment length histogram -- derived length summary
    +-- autosomal DELFI regions --- derived regional summary
    +-- reference-derived 4-mers -- FinaleToolkit MDS -- motif summary
    +-- TSS WPS bigWig
    +-- tidy per-sample summary + JSON provenance
```

`fragmentomics_test` expands only `testing.sample`, which must occur in the
authoritative FASTQ manifest. The cohort rule only concatenates per-sample
metric rows.

## Modules and parameters

### Fragment length

`frag-length-bins` retains the full 1-bp histogram from 30 through 500 bp,
uses midpoint intersection, and requires MAPQ 30. Output is
`fragment_length/fragment_length.tsv.gz`; the deterministic derived summary is
`fragment_length/fragment_length.summary.tsv`.

### DELFI

`delfi` uses chr1-22, 100-kb initial bins, 5-Mb merged regions, MAPQ 30,
GC correction, the official hg38 v2 blacklist, and FinaleToolkit's GRCh38 gap
identifier. FinaleToolkit 1.1.0 internally defines short as 100-150 bp and long
as 151-220 bp. The workflow explicitly passes `--no-remove-nocov`: the
toolkit's optional no-coverage removals are two hg19-specific positions and
must not be applied to GRCh38. Full output is `delfi/delfi.bed.gz`; `.bed.gz`
is used because it is a compression suffix accepted by the 1.1.0 CLI.

### End motifs and MDS

`end-motifs` retains all 256 4-mers, uses both strands, MAPQ 20, a 50-bp
minimum, and the global 500-bp maximum. Source inspection of FinaleToolkit
1.1.0 verifies that motifs are fetched from the configured reference at
fragment coordinates; they are not inferred from the methylation-converted
read sequence. `mds` is run by FinaleToolkit itself, avoiding an independently
reimplemented diversity algorithm.

### WPS

`wps` computes a bigWig around the configured GENCODE v29 gene-TSS BED using
120-180-bp fragments, MAPQ 30, a 120-bp protection window, and 5,000-bp site
intervals. V1 retains `wps/tss.wps.bw`. Adjusted WPS is not mandatory, and no
headline scalar is reported because this project has not adopted a validated
central-versus-flank or aggregate-TSS definition.

FinaleToolkit applies its own paired-fragment eligibility logic in addition to
the explicit length, MAPQ, reference, strand, interval, and blacklist settings
above. Important analysis thresholds are configuration values rather than
implicit changing CLI defaults.

## Reference resources

- FASTA: verified local GRCh38 FASTA and `.fai`; FinaleToolkit 1.1.0 accepts
  FASTA, so `.2bit` is explicitly configurable but not required here.
- Chromosome sizes: deterministic chr1-22/X/Y and chr1-22 subsets derived from
  that FASTA index.
- DELFI bins: deterministic non-overlapping 100-kb chr1-22 bins.
- Blacklist: local file byte-identical to Boyle-Lab
  `hg38-blacklist.v2.bed.gz` (checksum documented in the resource README).
- TSS: 58,684 GENCODE v29 primary-contig gene features converted to strand-aware
  one-base BED intervals. This is a gene TSS resource, not invented coordinates.

Small generated resources and exact provenance are documented in
`resources/fragmentomics/README.md`. Large references remain external and are
never committed.

## Output schema

Per sample:

```text
results/fragmentomics/{sample}/
  validation/bam.ok.json
  fragment_length/fragment_length.tsv.gz
  fragment_length/fragment_length.summary.tsv
  delfi/delfi.bed.gz
  delfi/delfi.summary.tsv
  end_motifs/end_motifs.4mer.tsv
  end_motifs/motif_diversity.tsv
  end_motifs/end_motifs.summary.tsv
  wps/tss.wps.bw
  fragmentomics.summary.tsv
  fragmentomics.provenance.json
```

The unified summary is tidy TSV with columns `sample`, `module`, `metric`,
`value`, `unit`, and `definition`. The cohort file has the same schema and is a
row concatenation only. Provenance records BAM/BAI paths, sizes and mtimes,
validation results, GRCh38, declared FinaleToolkit version, parameters,
resource identifiers/paths, pipeline Git commit, timestamp, and metric count;
large BAM contents are not hashed.

## Headline metrics

FinaleToolkit-native: `motif_diversity_score`, the normalized Shannon-entropy
MDS printed by its `mds` command. WPS is retained as the native positional
bigWig. All remaining headline values below are deterministic pipeline-derived
summaries of native detailed outputs.

| Module | Metrics and exact definition |
|---|---|
| Fragment length | `total_usable_fragments`: histogram count sum. `mean_fragment_length_bp`: count-weighted mean. `median_fragment_length_bp`, `fragment_length_q1_bp`, `fragment_length_q3_bp`: empirical percentiles with linear interpolation. `mode_fragment_length_bp`: most frequent length, smallest on a tie. `fragment_length_sd_bp`: population SD. `fragment_length_iqr_bp`: Q3-Q1. `fraction_lt_100bp`, `fraction_lt_120bp`, `fraction_lt_150bp`: strict upper-bound fractions. `fraction_90_150bp` and `fraction_151_220bp`: inclusive fractions. `short_long_ratio_90_150_over_151_220`: those two counts divided. `dominant_mono_nucleosome_peak_bp`: most frequent length in the predefined 120-220-bp search interval, smallest on a tie. |
| DELFI | `delfi_mean_short_long_ratio`, `delfi_median_short_long_ratio`, `delfi_ratio_sd`, `delfi_ratio_q1`, `delfi_ratio_q3`, `delfi_ratio_iqr`: statistics over finite GC-corrected regional ratios with positive `num_frags`. `delfi_total_fragments_represented`: raw regional `num_frags` sum. `delfi_usable_windows`: positive-count finite-ratio rows. `delfi_total_windows`: all retained rows. `delfi_fraction_usable_windows`: usable/total rows. None is called a DELFI cancer score. |
| End motifs | `motif_diversity_score`: FinaleToolkit MDS. `top_end_motif`: largest-frequency motif, lexicographically first on a tie. `top_end_motif_frequency`: its frequency. `ccca_end_motif_frequency`: CCCA lookup. The other 252 motifs remain in the detailed table. |

There are 29 headline metric rows when all three summarised modules are enabled.

## Resource use and limitations

FinaleToolkit rules request ordinary CPU, memory, and runtime resources and do
not claim the `dragen` resource. Conservative initial requests are 1 CPU/8 GB
for fragment length, 4 CPU/32 GB for DELFI, and 4 CPU/24 GB for end motifs and
WPS. Whole-genome benchmarking is still required before scaling.

The environment specification has not yet been materialized on this HPC
because package-channel DNS was unavailable during implementation. Thus the
production FinaleToolkit CLI and complete real-sample outputs remain to be
verified. V1 also deliberately omits adjusted WPS, breakpoint motifs, cleavage
profiles, preferred ends, jagged ends, tissue-of-origin models, and cancer
classifiers.

Upstream references: [FinaleToolkit documentation](https://epifluidlab.github.io/FinaleToolkit/),
[CLI reference](https://epifluidlab.github.io/FinaleToolkit/documentation/cli_reference/index.html),
and [Boyle-Lab blacklist](https://github.com/Boyle-Lab/Blacklist).
