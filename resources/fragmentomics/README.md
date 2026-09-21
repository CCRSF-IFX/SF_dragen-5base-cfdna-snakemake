# GRCh38 fragmentomics resources

These small text resources were deterministically generated with
`workflow/scripts/build_fragmentomics_resources.py` on 2026-09-03.

- `grch38.primary.chrom.sizes`: chr1-22, chrX, and chrY lengths from the
  site's indexed GRCh38 FASTA.
- `grch38.autosomes.chrom.sizes`: chr1-22 lengths from the same FASTA index.
- `grch38.autosomes.100kb.bed`: non-overlapping 100-kb bins over chr1-22;
  the final bin of each chromosome is truncated to its chromosome length.
- `gencode.v29.primary_gene_tss.bed`: one-base, zero-based TSS intervals for
  every GENCODE v29 `gene` feature on chr1-22, chrX, and chrY. Plus-strand TSS
  is GTF start minus one; minus-strand TSS is GTF end minus one. Names are
  `gene_name|gene_id`, and BED strand is retained.

The GTF declares GRCh38, GENCODE release 29 / Ensembl 94, dated 2018-08-30.
The source annotation is available from the
[GENCODE human release 29 archive](https://www.gencodegenes.org/human/release_29.html).
The configured blacklist is not copied here; the local file was verified to
have SHA-256
`c92e763af17271446194991e71917ac220593a5a3d40a06667be24178ef08cf2`,
identical to Boyle-Lab's official `hg38-blacklist.v2.bed.gz`.
