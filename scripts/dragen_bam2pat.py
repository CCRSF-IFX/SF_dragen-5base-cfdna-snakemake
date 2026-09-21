#!/usr/bin/env python3
"""
Convert a DRAGEN 5-base BAM into a wgbs_tools-compatible .pat.gz file.

Output format (tab-separated, sorted by CpG index, bgzipped, tabix-indexed):
    chrom    cpg_index_1based    pattern    count

`pattern` uses C/T/. characters across consecutive CpG indices spanned by the
fragment, where:
    C = methylated      (uppercase letter in DRAGEN XM)
    T = unmethylated    (lowercase letter in DRAGEN XM)
    . = no info         (CpG covered by neither mate, or call was ambiguous)

Differences from a generic bam2pat:
  * Uses DRAGEN XM tag conventions (`.` = non-C, lowercase = unmeth,
    uppercase = meth, only Z/z bases are CpG context).
  * Honors the XG tag: XG:Z:CT reads call the cytosine at the reference
    position; XG:Z:GA (OB-strand) reads call the G of CpG, so the actual
    CpG cytosine sits one base upstream on the reference.
  * Maps genomic CpG positions to CpG indices using a wgbs_tools-style
    CpG dictionary BED (chrom, 0-based start of each CpG cytosine).
"""

import argparse
import bisect
import gzip
import logging
import os
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Tuple

import pysam

logger = logging.getLogger("dragen_bam2pat")


# ---------------------------------------------------------------------------
# CpG dictionary
# ---------------------------------------------------------------------------

class CpGIndex:
    """
    Maps (chrom, 0-based cytosine position) -> 1-based global CpG index.

    Reads a wgbs_tools-style CpG.bed(.gz) file. Each line is:
        chrom    start_0based    end_0based    [CpG_index_1based]

    The 4th column (CpG index) is optional. If absent, indices are assigned
    by row order across the whole file (matching wgbs_tools' generation).

    Memory model: CpG dictionaries are large (~29M sites for hg38,
    ~700 MB if loaded eagerly). This class loads ONE chromosome at a time
    using tabix random access if a CSI/TBI index is present next to the
    bed.gz; otherwise it falls back to a single linear streaming pass and
    pre-tallies running indices per chromosome.

    Once loaded for a chrom, lookups within that chrom use a monotonic
    cursor (advance_to / current_match) so an O(L) walk along a read's
    reference positions touches each CpG at most once instead of doing
    O(L log N) bisects.
    """

    def __init__(self, path: str, fasta_path: Optional[str] = None):
        self.path = path
        self.index_path = self._find_index(path)
        self.has_tabix = self.index_path is not None
        # Schema autodetection. wgbs_tools' CpG.bed.gz comes in two flavors
        # in the wild:
        #   3-col, 1-based: chrom \t pos1 \t cpg_idx
        #     Here pos1 is the 1-based position of the CpG cytosine on the
        #     + strand. To map a 0-based pysam rpos -> bed: lookup rpos + 1.
        #   4-col, 0-based: chrom \t start0 \t end0 \t cpg_idx
        #     Standard BED. Lookup uses rpos directly.
        # We probe the first few rows + (if a fasta is provided) cross-check
        # against the actual reference so the calling code never has to know.
        self._idx_col: int = 3       # 1-based column number of the cpg_idx
        self._coord_offset: int = 0  # added to pysam rpos before lookup
        # If we don't have tabix, do one linear pass to record per-chrom
        # index bases for the 3-col case where indices may be implicit.
        self._chrom_index_base: Dict[str, int] = {}
        self.n_sites: int = 0

        # active per-chrom buffer
        self._cur_chrom: Optional[str] = None
        self._cur_positions: List[int] = []
        self._cur_indices: List[int] = []
        self._cursor: int = 0  # next index in _cur_positions to consider
        # cached pysam.TabixFile handle (re-opening per-chrom is expensive)
        self._tbx: Optional["pysam.TabixFile"] = None

        # Run schema detection now so the rest of the code is straight-line.
        self._detect_schema(fasta_path)

    @staticmethod
    def _find_index(path: str) -> Optional[str]:
        """Return the path to the .csi or .tbi index, or None."""
        if not path.endswith(".gz"):
            return None
        for ext in (".csi", ".tbi"):
            if os.path.exists(path + ext):
                return path + ext
        return None

    def _detect_schema(self, fasta_path: Optional[str]) -> None:
        """
        Inspect the first several rows of the bed to determine:
          - which column holds the CpG index (col 3 for 3-col beds, col 4 for
            4-col beds)
          - whether positions are 0-based or 1-based, by cross-checking the
            stored position against the reference fasta (the position must
            land on a 'C' followed by a 'G').
        """
        # Read up to 20 sample rows from the first chromosome present.
        sample = []
        opener = gzip.open if self.path.endswith(".gz") else open
        with opener(self.path, "rt") as fh:
            for line in fh:
                if not line or line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 3:
                    continue
                sample.append(fields)
                if len(sample) >= 20:
                    break
        if not sample:
            raise RuntimeError(f"CpG bed {self.path} appears empty")

        # Determine index column. wgbs_tools' canonical 3-col format puts
        # the cpg_idx in col 3 (the "end" slot of a normal BED). 4-col beds
        # have it in col 4.
        n_cols = len(sample[0])
        if n_cols >= 4 and all(r[3].strip().isdigit() for r in sample):
            self._idx_col = 4
        elif n_cols == 3 and all(r[2].strip().isdigit() for r in sample):
            self._idx_col = 3
        elif n_cols >= 4 and all(r[2].strip().isdigit() for r in sample):
            # 4 columns but col4 isn't an integer -> treat col 3 as idx
            self._idx_col = 3
        else:
            raise RuntimeError(
                f"Cannot identify CpG-index column in {self.path}; first row: {sample[0]}")

        # Sanity-check that the chosen index column looks like a monotonic
        # global counter (catches col2 being mistaken for an index).
        idx_vals = [int(r[self._idx_col - 1]) for r in sample]
        if any(idx_vals[i + 1] - idx_vals[i] not in (1, 0) for i in range(len(idx_vals) - 1)):
            # Could happen if the bed isn't sorted by index, which is
            # legal but unusual. Just warn.
            logger.debug("CpG indices in sample rows aren't strictly +1; "
                         "assuming non-contiguous but valid global indices.")

        # Determine coordinate base by checking the FASTA, if provided.
        # For wgbs_tools' 3-col format positions are 1-based; for standard
        # BED they are 0-based. Both place the CpG cytosine at that pos.
        if fasta_path is not None:
            try:
                fa = pysam.FastaFile(fasta_path)
                hits_0 = 0
                hits_1 = 0
                checked = 0
                for r in sample[:10]:
                    chrom = r[0]
                    pos = int(r[1])
                    if chrom not in fa.references:
                        continue
                    # Try both bases.
                    try:
                        di0 = fa.fetch(chrom, pos, pos + 2).upper()
                        di1 = fa.fetch(chrom, pos - 1, pos + 1).upper()
                    except Exception:
                        continue
                    if di0 == "CG":
                        hits_0 += 1
                    if di1 == "CG":
                        hits_1 += 1
                    checked += 1
                fa.close()
                if checked == 0:
                    logger.warning("Could not check CpG bed coord base against fasta "
                                   "(no overlapping chroms). Defaulting to 1-based.")
                    self._coord_offset = 1
                elif hits_1 > hits_0:
                    self._coord_offset = 1
                    logger.info("CpG bed positions detected as 1-based "
                                "(matched fasta in %d/%d sample rows).", hits_1, checked)
                elif hits_0 > 0:
                    self._coord_offset = 0
                    logger.info("CpG bed positions detected as 0-based "
                                "(matched fasta in %d/%d sample rows).", hits_0, checked)
                else:
                    raise RuntimeError(
                        f"CpG bed positions don't match fasta as either 0- or 1-based. "
                        f"Sample row: {sample[0]}. Is the fasta the same reference "
                        f"the BAM was aligned to?"
                    )
            except FileNotFoundError:
                logger.warning("Fasta %s not found; defaulting to 1-based coords "
                               "(wgbs_tools convention).", fasta_path)
                self._coord_offset = 1
        else:
            # No fasta provided. Use the wgbs_tools default.
            self._coord_offset = 1
            logger.info("No fasta provided for schema detection; assuming 1-based "
                        "CpG bed (wgbs_tools convention).")

        logger.info("CpG bed schema: %d cols, idx in col %d, coord_offset=%d",
                    n_cols, self._idx_col, self._coord_offset)

    def _get_tbx(self) -> "pysam.TabixFile":
        if self._tbx is None:
            self._tbx = pysam.TabixFile(self.path, index=self.index_path)
        return self._tbx

    def close(self) -> None:
        if self._tbx is not None:
            self._tbx.close()
            self._tbx = None

    def _scan_chrom_bases(self) -> None:
        """
        Stream the bed once to record the running CpG index at the start of
        each chromosome. Cheap (~30s for 29M lines) and lets us assign CpG
        indices on the fly when col4 is absent.
        """
        opener = gzip.open if self.path.endswith(".gz") else open
        running = 0
        last_chrom = None
        chroms_seen = 0
        with opener(self.path, "rt") as fh:
            for line in fh:
                if not line or line.startswith("#"):
                    continue
                tab1 = line.find("\t")
                if tab1 < 0:
                    continue
                chrom = line[:tab1]
                if chrom != last_chrom:
                    self._chrom_index_base[chrom] = running
                    last_chrom = chrom
                    chroms_seen += 1
                running += 1
        self.n_sites = running
        logger.info("Scanned %d CpG sites across %d chromosomes (linear pass)",
                    running, chroms_seen)

    def _load_chrom(self, chrom: str) -> None:
        """
        Populate self._cur_positions / _cur_indices for `chrom`.
        Positions are stored as 0-based internally regardless of bed
        coordinate convention.
        """
        if self._cur_chrom == chrom:
            return

        self._cur_chrom = chrom
        self._cur_positions = []
        self._cur_indices = []
        self._cursor = 0

        idx_col_0based = self._idx_col - 1  # column index (0-based) of cpg_idx
        # Internal representation: 0-based cytosine position. Subtract the
        # detected coord_offset from the bed's stored position.
        coff = self._coord_offset

        if self.has_tabix:
            tbx = self._get_tbx()
            if chrom not in tbx.contigs:
                logger.warning("Chrom %s not in CpG dict", chrom)
                return
            for row in tbx.fetch(chrom):
                f = row.split("\t")
                if len(f) <= idx_col_0based:
                    continue
                self._cur_positions.append(int(f[1]) - coff)
                self._cur_indices.append(int(f[idx_col_0based]))
            logger.info("Loaded %d CpG sites for %s (tabix)",
                        len(self._cur_positions), chrom)
            return

        # Streaming fallback.
        opener = gzip.open if self.path.endswith(".gz") else open
        with opener(self.path, "rt") as fh:
            in_chrom = False
            for line in fh:
                if not line or line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 3:
                    continue
                if f[0] != chrom:
                    if in_chrom:
                        break
                    continue
                in_chrom = True
                if len(f) <= idx_col_0based:
                    continue
                self._cur_positions.append(int(f[1]) - coff)
                self._cur_indices.append(int(f[idx_col_0based]))

        logger.info("Loaded %d CpG sites for %s (streaming)",
                    len(self._cur_positions), chrom)

    def reset_cursor(self, chrom: str, ref_start0: int) -> None:
        """
        Position the internal cursor at the first CpG with pos >= ref_start0
        on `chrom`. Call once at the start of each read.
        """
        self._load_chrom(chrom)
        if not self._cur_positions:
            self._cursor = 0
            return
        self._cursor = bisect.bisect_left(self._cur_positions, ref_start0)

    def lookup_monotonic(self, pos0: int) -> Optional[int]:
        """
        Lookup a CpG index for the cytosine at pos0, assuming pos0 is
        non-decreasing across calls within a single read. Advances the
        internal cursor.
        """
        plist = self._cur_positions
        n = len(plist)
        c = self._cursor
        # advance past anything strictly less than pos0
        while c < n and plist[c] < pos0:
            c += 1
        self._cursor = c
        if c < n and plist[c] == pos0:
            return self._cur_indices[c]
        return None

    def lookup(self, chrom: str, pos0: int) -> Optional[int]:
        """Random-access lookup (used in tests; slower than monotonic)."""
        self._load_chrom(chrom)
        plist = self._cur_positions
        i = bisect.bisect_left(plist, pos0)
        if i < len(plist) and plist[i] == pos0:
            return self._cur_indices[i]
        return None


# ---------------------------------------------------------------------------
# DRAGEN XM helpers
# ---------------------------------------------------------------------------

def xm_to_state(xm_char: str) -> Optional[str]:
    """
    DRAGEN/Bismark-style XM tag at a CpG context base:
        Z = methylated CpG     -> 'C'
        z = unmethylated CpG   -> 'T'
        . = non-cytosine / not informative
        H/h, X/x, U/u = non-CpG cytosine contexts (ignore for CpG-only pat)
    """
    if xm_char == "Z":
        return "C"
    if xm_char == "z":
        return "T"
    return None


def get_strand(read) -> str:
    """
    Return 'OT' (original top) or 'OB' (original bottom) using the XG tag.
    DRAGEN sets XG:Z:CT for OT reads, XG:Z:GA for OB reads.
    Falls back to OT if tag missing.
    """
    if read.has_tag("XG"):
        xg = read.get_tag("XG")
        if xg == "GA":
            return "OB"
    return "OT"


# ---------------------------------------------------------------------------
# Per-read CpG calling
# ---------------------------------------------------------------------------

def calls_from_read(read, cpg_idx: CpGIndex) -> List[Tuple[int, str]]:
    """
    Return a list of (cpg_index_1based, state) for one read.

    Uses only the XM tag; never re-fetches reference because XM already encodes
    methylation context. We map XM[qpos] -> reference cytosine position, then
    look up that cytosine in the CpG dictionary.

    For OT reads (XG:Z:CT): the C of CpG is at reference position rpos.
    For OB reads (XG:Z:GA): XM marks the G of CpG (read-side), so the
    cytosine of the CpG sits at rpos - 1 on the + strand reference.
    """
    if not read.has_tag("XM"):
        return []
    xm = read.get_tag("XM")

    # XM length is the read length including soft-clipped bases.
    # query_length is post-hard-clip read length. They should match.
    if read.query_length is not None and len(xm) != read.query_length:
        logger.debug("XM length (%d) != query_length (%d) for %s; skipping",
                     len(xm), read.query_length, read.query_name)
        return []

    chrom = read.reference_name
    strand = get_strand(read)
    cyt_offset = -1 if strand == "OB" else 0

    # Position the CpG-dict cursor at this read's start. After reset,
    # lookup_monotonic walks forward in O(span) total per read.
    cpg_idx.reset_cursor(chrom, read.reference_start + cyt_offset)

    calls: Dict[int, str] = {}

    # Track minimum cytosine pos to detect rare non-monotonic walks
    # (shouldn't happen for matches_only=True, but be safe).
    last_cyt = -1

    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if qpos is None or rpos is None:
            continue
        if not (0 <= qpos < len(xm)):
            continue

        state = xm_to_state(xm[qpos])
        if state is None:
            continue

        cyt_pos0 = rpos + cyt_offset
        if cyt_pos0 < 0:
            continue

        if cyt_pos0 < last_cyt:
            # Defensive: monotonic assumption broken, fall back to random.
            ci = cpg_idx.lookup(chrom, cyt_pos0)
        else:
            ci = cpg_idx.lookup_monotonic(cyt_pos0)
            last_cyt = cyt_pos0

        if ci is None:
            continue

        prev = calls.get(ci)
        if prev is None:
            calls[ci] = state
        elif prev != state:
            calls[ci] = "?"

    return [(ci, st) for ci, st in calls.items() if st in ("C", "T")]


# ---------------------------------------------------------------------------
# Fragment assembly
# ---------------------------------------------------------------------------

def merge_mate_calls(calls_a, calls_b) -> List[Tuple[int, str]]:
    """Merge two mates' CpG calls. Conflicts at the same CpG index are dropped."""
    merged: Dict[int, str] = {}
    for calls in (calls_a, calls_b):
        for ci, st in calls:
            prev = merged.get(ci)
            if prev is None:
                merged[ci] = st
            elif prev != st:
                merged[ci] = "?"
    return [(ci, st) for ci, st in merged.items() if st in ("C", "T")]


def calls_to_pattern(calls: List[Tuple[int, str]]) -> Optional[Tuple[int, str]]:
    """
    Given a list of (cpg_index, state), return (start_index, pattern_string).
    Pattern fills internal gaps with '.', e.g. CpGs 100, 102 -> start=100,
    pattern='C.T'. Returns None if calls is empty.
    """
    if not calls:
        return None
    calls_sorted = sorted(calls)
    start = calls_sorted[0][0]
    end = calls_sorted[-1][0]
    span = end - start + 1
    pattern = ["."] * span
    for ci, st in calls_sorted:
        pattern[ci - start] = st
    return start, "".join(pattern)


def pattern_n_informative(pattern: str) -> int:
    return sum(1 for ch in pattern if ch != ".")


# ---------------------------------------------------------------------------
# BAM iteration
# ---------------------------------------------------------------------------

def passing_filters(read, mapq_min: int, exclude_flags: int) -> bool:
    if read.is_unmapped:
        return False
    if read.mapping_quality < mapq_min:
        return False
    if read.flag & exclude_flags:
        return False
    return True


def iter_fragments(bam_path: str,
                   cpg_idx: CpGIndex,
                   mapq_min: int,
                   exclude_flags: int,
                   region: Optional[str],
                   single_end: bool,
                   pending_flush_distance: int = 1_000_000):
    """
    Yield (chrom, calls) per fragment. Mates are merged on coordinate-sorted
    BAMs by buffering R1/R2 by qname and joining when the mate arrives.

    `pending_flush_distance` evicts qnames whose mate never appears within
    that many reference bases; those reads are emitted as singletons. This
    keeps memory bounded on coordinate-sorted BAMs.
    """
    bam = pysam.AlignmentFile(bam_path, "rb")
    try:
        if region:
            iterator = bam.fetch(region=region)
        else:
            iterator = bam.fetch(until_eof=True)

        # qname -> (read, calls)
        pending: Dict[str, Tuple[object, List[Tuple[int, str]]]] = {}
        last_flush_pos = -1

        n_reads = 0
        n_singleton = 0
        n_paired_merged = 0
        n_orphans = 0

        for read in iterator:
            n_reads += 1
            if n_reads % 1_000_000 == 0:
                logger.info("Processed %d reads (pending=%d)", n_reads, len(pending))

            if not passing_filters(read, mapq_min, exclude_flags):
                continue
            if not read.has_tag("XM"):
                continue

            chrom = read.reference_name

            if single_end or not read.is_paired:
                calls = calls_from_read(read, cpg_idx)
                if calls:
                    n_singleton += 1
                    yield chrom, calls
                continue

            qname = read.query_name
            mate_entry = pending.pop(qname, None)
            if mate_entry is not None:
                mate_read, mate_calls = mate_entry
                if mate_read.reference_name != chrom:
                    # discordant chromosomes — emit each mate independently
                    if mate_calls:
                        yield mate_read.reference_name, mate_calls
                        n_orphans += 1
                    own_calls = calls_from_read(read, cpg_idx)
                    if own_calls:
                        yield chrom, own_calls
                        n_orphans += 1
                    continue

                own_calls = calls_from_read(read, cpg_idx)
                merged = merge_mate_calls(mate_calls, own_calls)
                if merged:
                    n_paired_merged += 1
                    yield chrom, merged
            else:
                # Buffer this read until its mate arrives.
                pending[qname] = (read, calls_from_read(read, cpg_idx))

            # Periodically flush stale entries whose mate never showed up.
            ref_pos = read.reference_start
            if ref_pos - last_flush_pos > pending_flush_distance:
                last_flush_pos = ref_pos
                stale_keys = []
                for qn, (r, _c) in pending.items():
                    # Different chromosome OR very far behind = stale.
                    if (r.reference_name != chrom or
                            ref_pos - r.reference_start > pending_flush_distance):
                        stale_keys.append(qn)
                for qn in stale_keys:
                    r, c = pending.pop(qn)
                    if c:
                        yield r.reference_name, c
                        n_orphans += 1

        # End of file: flush whatever's left.
        for qn, (r, c) in pending.items():
            if c:
                yield r.reference_name, c
                n_orphans += 1

        logger.info("Reads scanned: %d", n_reads)
        logger.info("Fragments emitted -- merged pairs: %d, singletons: %d, orphans: %d",
                    n_paired_merged, n_singleton, n_orphans)
    finally:
        bam.close()


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

def write_pat(records: Counter,
              output_path: str,
              bgzip: bool,
              tabix_index: bool,
              chrom_order: List[str]):
    """
    Write sorted records to output_path.

    PAT sort order (per wgbs_tools): by CpG index globally. Because indices
    are unique across the genome and our chromosome traversal is contiguous
    in the BED, sorting by (cpg_index, pattern) reproduces wgbs_tools' order.
    """
    chrom_rank = {c: i for i, c in enumerate(chrom_order)}

    def sort_key(item):
        (chrom, ci, patt), _n = item
        return (ci, chrom_rank.get(chrom, 1 << 30), patt)

    items = sorted(records.items(), key=sort_key)

    if bgzip:
        # Write uncompressed, then bgzip.
        tmp_path = output_path
        if tmp_path.endswith(".gz"):
            tmp_path = output_path[:-3]
        with open(tmp_path, "w") as out:
            for (chrom, ci, patt), n in items:
                out.write(f"{chrom}\t{ci}\t{patt}\t{n}\n")
        # bgzip in-place -> tmp_path.gz
        subprocess.run(["bgzip", "-f", tmp_path], check=True)
        produced = tmp_path + ".gz"
        if produced != output_path:
            shutil.move(produced, output_path)
        if tabix_index:
            # PAT is sorted by CpG index, NOT genomic coord, so a regular
            # tabix bed/vcf preset won't work. wgbs_tools uses a CSI index
            # built with -s 1 -b 2 -e 2 over the (chrom, idx) columns.
            # That works fine because tabix only requires monotonic order
            # *within* the chosen interval columns; here it's monotonic
            # within the file overall, which is the relevant guarantee.
            subprocess.run(
                ["tabix", "-f", "--csi", "-s", "1", "-b", "2", "-e", "2",
                 output_path],
                check=True,
            )
    else:
        opener = gzip.open if output_path.endswith(".gz") else open
        mode = "wt" if output_path.endswith(".gz") else "w"
        with opener(output_path, mode) as out:
            for (chrom, ci, patt), n in items:
                out.write(f"{chrom}\t{ci}\t{patt}\t{n}\n")


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def parse_args(argv=None):
    ap = argparse.ArgumentParser(
        description=("Convert a DRAGEN 5-base BAM to wgbs_tools-compatible "
                     ".pat.gz for UXM deconv."),
    )
    ap.add_argument("-i", "--input-bam", required=True,
                    help="Coordinate-sorted, indexed DRAGEN methylation BAM.")
    ap.add_argument("-c", "--cpg-bed", required=True,
                    help=("CpG dictionary BED (e.g. wgbs_tools' CpG.bed.gz). "
                          "wgbs_tools format: chrom \\t pos1 \\t cpg_idx (3 col, 1-based). "
                          "Standard BED: chrom \\t start0 \\t end0 \\t cpg_idx (4 col). "
                          "Schema is auto-detected."))
    ap.add_argument("-r", "--reference-fasta", default=None,
                    help=("Reference FASTA. Optional but RECOMMENDED — used to "
                          "auto-detect whether the CpG bed is 0- or 1-based. "
                          "Without it, defaults to wgbs_tools 1-based convention."))
    ap.add_argument("-o", "--output-pat", required=True,
                    help="Output path; should end in .pat.gz.")
    ap.add_argument("--region", default=None,
                    help="Optional samtools-style region (e.g. chr1:1-1000000).")
    ap.add_argument("--mapq", type=int, default=10,
                    help="Min MAPQ (default 10).")
    ap.add_argument("--exclude-flags", type=int, default=3844,
                    help=("SAM flags to exclude (default 3844: unmapped, "
                          "secondary, QC-fail, duplicate, supplementary)."))
    ap.add_argument("--min-cpg", type=int, default=1,
                    help="Min number of informative CpG calls per fragment (default 1).")
    ap.add_argument("--single-end", action="store_true",
                    help="Treat reads as single-end (no mate merging).")
    ap.add_argument("--no-bgzip", action="store_true",
                    help="Write plain gzip instead of bgzip and skip tabix index.")
    ap.add_argument("--no-tabix", action="store_true",
                    help="Write bgzip but skip tabix CSI indexing.")
    ap.add_argument("-v", "--verbose", action="store_true")
    return ap.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="[%(asctime)s] %(levelname)s %(name)s: %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )

    if not args.output_pat.endswith(".pat.gz") and not args.no_bgzip:
        logger.warning("Output path does not end with .pat.gz: %s", args.output_pat)

    cpg_idx = CpGIndex(args.cpg_bed, fasta_path=args.reference_fasta)

    # Get the chromosome order from the BAM header so the output sort matches
    # the alignment reference. (For pat sort it's only a tiebreaker.)
    bam = pysam.AlignmentFile(args.input_bam, "rb")
    chrom_order = list(bam.references)
    bam.close()

    counts: Counter = Counter()
    n_too_few_cpg = 0

    for chrom, calls in iter_fragments(
        bam_path=args.input_bam,
        cpg_idx=cpg_idx,
        mapq_min=args.mapq,
        exclude_flags=args.exclude_flags,
        region=args.region,
        single_end=args.single_end,
    ):
        result = calls_to_pattern(calls)
        if result is None:
            continue
        start_ci, pattern = result
        if pattern_n_informative(pattern) < args.min_cpg:
            n_too_few_cpg += 1
            continue
        counts[(chrom, start_ci, pattern)] += 1

    logger.info("Unique pat lines: %d (fragments dropped for <%d CpG: %d)",
                len(counts), args.min_cpg, n_too_few_cpg)

    write_pat(
        records=counts,
        output_path=args.output_pat,
        bgzip=not args.no_bgzip,
        tabix_index=not args.no_bgzip and not args.no_tabix,
        chrom_order=chrom_order,
    )
    cpg_idx.close()
    logger.info("Wrote %s", args.output_pat)


if __name__ == "__main__":
    main()
