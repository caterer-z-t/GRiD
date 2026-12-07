# In[0]: Imports
"""
Realign read pairs at the LPA KIV-2 repeat copies (exon 1A / exon 1B classes).

Python port of Mukamel et al. 2021 ``genotyping_opt/LPA/realign.cpp`` (plus
``extract_KIV2_sequence.sh``). For every proper read pair (flags 99/147/83/163)
in ``chr6:160611000-160647000`` the pair is scored against the 7 hg38 copies of
the ~5.5 kb KIV repeat unit and assigned to one of four classes:

    1B_KIV3   best match is repeat copy 0 (the KIV-3 exon 1B copy)
    1B_KIV2   best match is repeat copy 4 (a KIV-2 exon 1B copy)
    1B_tied   copies 0 and 4 tie and beat all others (exon 1B, KIV type undecided)
    1A        best match is any other copy (exon 1A)

The score of a pair against copy ``r`` is the summed base-quality weight of the
bases that mismatch the reference sequence of ``r`` (lower is better).

The hg38 repeat-copy start positions are hard-coded (as in the original), so this
only works on GRCh38 alignments.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from threading import Lock
from functools import partial

import numpy as np

from .utils import find_file, get_samples, log, progress_bar

# In[1]: Constants (GRCh38; 1-based coordinates as in the original realign.cpp)
REGION_START = 160_611_000  # first base of ref_hg38.fasta (1-based, inclusive)
REGION_END = 160_647_000  # last base (inclusive)
REGION_LEN = REGION_END - REGION_START + 1  # 36001
REPEAT_STARTS = (
    160_611_561,
    160_617_116,
    160_622_662,
    160_628_206,
    160_633_752,
    160_639_299,
    160_644_846,
)
START_WINDOW = 500  # a read is assigned to the repeat whose start is within +/- this
BAD_SCORE = 9999
PROPER_PAIR_FLAGS = frozenset({99, 147, 83, 163})
# Mukamel's thresholds, expressed as Phred values (the C++ compares ASCII Phred+33):
#   MIN_QUAL = ':' (25) ; bases with ':' or 'F' (25, 37) get full weight, others half.
MIN_BASE_QUAL = 25
FULL_WEIGHT_QUALS = (25, 37)

COUNT_COLUMNS = ("1B_KIV3", "1B_KIV2", "1B_tied", "1A")

# CIGAR operation codes (pysam / BAM)
_M, _I, _D, _S = 0, 1, 2, 4


# In[2]: Reference sequence (extract_KIV2_sequence.sh)
def _contig_candidates(chrom: str) -> list[str]:
    c = str(chrom)
    bare = c[3:] if c.lower().startswith("chr") else c
    return [c, bare, f"chr{bare}"]


def extract_kiv2_sequence(ref_fasta, chrom: str = "chr6", out_path=None) -> str:
    """
    Return the upper-case reference sequence of ``chr6:160611000-160647000``.

    Replaces ``extract_KIV2_sequence.sh`` (bedtools getfasta). The sequence is
    forced to upper case because scores compare it with read bases; a
    soft-masked reference would otherwise count every lower-case base as a
    mismatch. If ``out_path`` is given the two-line FASTA the original C++ read
    (header, then the sequence on one line) is also written there.
    """
    import pysam

    with pysam.FastaFile(str(ref_fasta)) as fa:
        contig = next((c for c in _contig_candidates(chrom) if c in fa.references), None)
        if contig is None:
            raise ValueError(f"Contig {chrom!r} not found in reference {ref_fasta}")
        seq = fa.fetch(contig, REGION_START - 1, REGION_END).upper()

    if len(seq) != REGION_LEN:
        raise ValueError(
            f"Extracted {len(seq)} bases from {ref_fasta} {contig}:{REGION_START}-{REGION_END}; "
            f"expected {REGION_LEN}. LPA realignment needs a GRCh38 reference."
        )
    if out_path is not None:
        out_path = Path(out_path)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(f">{contig}:{REGION_START - 1}-{REGION_END}\n{seq}\n")
    return seq


# In[3]: Scoring one read against the 7 repeat copies
def compute_scores(
    pos: int,
    cigar,
    seq: str,
    qual,
    ref: np.ndarray,
    min_qual: int = MIN_BASE_QUAL,
    full_weight_quals=FULL_WEIGHT_QUALS,
) -> np.ndarray:
    """
    Port of ``compute_scores`` in realign.cpp.

    Args:
        pos: SAM POS (1-based leftmost aligned base).
        cigar: list of ``(op, length)`` in BAM op codes.
        seq: read bases (soft-clipped bases included, as in SAM).
        qual: Phred base qualities (ints), same length as ``seq``.
        ref: uint8 array of the upper-case reference region (``REGION_LEN``).

    Returns:
        int array of 7 mismatch-weight sums, or ``BAD_SCORE`` for all 7 if the
        read does not start within +/- 500 bp of a repeat start.

    Like the original, an unsupported CIGAR operation (H, N, P, =, X) stops
    parsing but keeps the partial scores.
    """
    for rep_bwa, bwa_start in enumerate(REPEAT_STARTS):
        if not (bwa_start - START_WINDOW < pos < bwa_start + START_WINDOW):
            continue
        scores = np.zeros(7, dtype=np.int64)
        seq_arr = np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)
        qual_arr = np.asarray(qual, dtype=np.int64)
        offsets = np.array([s - bwa_start for s in REPEAT_STARTS], dtype=np.int64)
        seq_at = 0
        ref_at = pos - REGION_START
        for op, length in cigar:
            if op in (_S, _I):
                seq_at += length
            elif op == _D:
                ref_at += length
            elif op == _M:
                stop = min(seq_at + length, len(seq_arr), len(qual_arr))
                if stop > seq_at:
                    s = seq_arr[seq_at:stop]
                    q = qual_arr[seq_at:stop]
                    ok = q >= min_qual
                    conf = np.where(np.isin(q, full_weight_quals), q, q // 2)
                    conf = np.where(ok, conf, 0)
                    base_idx = ref_at + np.arange(stop - seq_at)
                    for rep in range(7):
                        idx = base_idx + offsets[rep]
                        inside = (idx >= 0) & (idx < len(ref))
                        mism = np.zeros(len(idx), dtype=bool)
                        mism[inside] = s[inside] != ref[idx[inside]]
                        scores[rep] += int((conf * mism).sum())
                seq_at += length
                ref_at += length
            else:
                break  # unsupported CIGAR op
        return scores
    return np.full(7, BAD_SCORE, dtype=np.int64)


# In[4]: Pair classification
def classify_pair(s: np.ndarray) -> str | None:
    """
    Assign a pair (sum of both mates' score vectors, clipped at ``BAD_SCORE``)
    to ``'1B_KIV3'``, ``'1B_KIV2'``, ``'1B_tied'``, ``'1A'`` or ``None`` (not counted).
    """
    others = lambda i: [s[j] for j in range(7) if j != i]  # noqa: E731
    if s[0] < min(others(0)):
        return "1B_KIV3"
    if s[4] < min(others(4)):
        return "1B_KIV2"
    if s[4] == s[0] and s[4] < min(s[j] for j in (1, 2, 3, 5, 6)):
        return "1B_tied"
    min_1a = min(s[j] for j in (1, 2, 3, 5, 6))
    if min_1a < s[0] and min_1a < s[4]:
        return "1A"
    return None


def iter_pairs(records):
    """
    Yield ``(record_a, record_b)`` mate pairs from records sorted by read name.

    Mirrors the two-slot state machine in realign.cpp: a pair is two consecutive
    records with the same name; unpaired reads are skipped.
    """
    slots = [None, None]
    for r, rec in enumerate(records):
        slots[r & 1] = rec
        if slots[0] is not None and slots[1] is not None and slots[0][0] == slots[1][0]:
            yield slots[0], slots[1]
            slots = [None, None]


def count_pairs(
    records,
    ref: np.ndarray,
    min_qual: int = MIN_BASE_QUAL,
    full_weight_quals=FULL_WEIGHT_QUALS,
) -> dict[str, int]:
    """
    Count read pairs per exon class.

    Args:
        records: iterable of ``(qname, pos, cigar, seq, qual)`` for the proper-pair
            reads of one sample. Sorted by ``(qname, pos)`` here.
    """
    counts = {k: 0 for k in COUNT_COLUMNS}
    ordered = sorted(records, key=lambda t: (t[0], t[1]))
    for a, b in iter_pairs(ordered):
        sa = compute_scores(a[1], a[2], a[3], a[4], ref, min_qual, full_weight_quals)
        sb = compute_scores(b[1], b[2], b[3], b[4], ref, min_qual, full_weight_quals)
        s = np.minimum(BAD_SCORE, sa + sb)
        label = classify_pair(s)
        if label is not None:
            counts[label] += 1
    return counts


# In[5]: Per-sample realignment from a CRAM/BAM
def realign_sample(
    path: str,
    ref_fasta: str,
    chrom: str,
    ref: np.ndarray,
    min_qual: int = MIN_BASE_QUAL,
    full_weight_quals=FULL_WEIGHT_QUALS,
    console=None,
) -> dict[str, int] | str:
    """Realign one sample. Returns the count dict, or ``"Error"``."""
    import pysam

    try:
        records = []
        with pysam.AlignmentFile(
            path, "rc" if str(path).endswith(".cram") else "rb", reference_filename=ref_fasta
        ) as bam:
            contig = next((c for c in _contig_candidates(chrom) if c in bam.references), chrom)
            for read in bam.fetch(contig, REGION_START - 1, REGION_END):
                if read.flag not in PROPER_PAIR_FLAGS:
                    continue
                quals = read.query_qualities
                if quals is None:  # '*' qualities: nothing to weight, cannot score
                    continue
                records.append(
                    (
                        read.query_name,
                        read.reference_start + 1,
                        read.cigartuples or [],
                        read.query_sequence or "",
                        list(quals),
                    )
                )
        return count_pairs(records, ref, min_qual, full_weight_quals)
    except Exception as e:  # noqa: BLE001
        log(console, f"Failed to realign {Path(path).name}: {e}", style="danger")
        return "Error"


# In[6]: Main step
def realign_lpa(config: dict, console=None) -> Path | None:
    """
    Run the realignment for every sample and write the per-sample class counts.

    Output (``<output_dir>/<lpa_realign.output_file_prefix>.<ext>``) has a header
    and one tab-separated line per sample: ``Sample 1B_KIV3 1B_KIV2 1B_tied 1A``.
    """
    try:
        directory_loc = config["directory_loc"]
        samples = get_samples(config["samples_file"])
        chrom = config.get("chrom", "chr6")
        ref_fasta = config["reference_genome"]
        threads = int(config.get("threads", 1))
        step = config.get("lpa_realign") or {}
        prefix = step.get("output_file_prefix", "lpa_realign_counts")
        min_qual = int(step.get("min_base_qual", MIN_BASE_QUAL))
        full_quals = tuple(int(q) for q in step.get("full_weight_quals", FULL_WEIGHT_QUALS))
        output_dir = Path(config.get("output_dir", "."))
        output_file = output_dir / f"{prefix}.{config.get('output_file_type', 'txt')}"
        ref_out = output_dir / "ref_hg38.fasta"
    except Exception as e:  # noqa: BLE001
        log(console, f"Config error: {e}", style="danger")
        return None

    output_dir.mkdir(parents=True, exist_ok=True)
    try:
        seq = extract_kiv2_sequence(ref_fasta, chrom, ref_out)
    except Exception as e:  # noqa: BLE001
        log(console, f"Could not extract the KIV-2 reference sequence: {e}", style="danger")
        return None
    ref = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    n_bases = seq.count("N")
    log(
        console,
        f"KIV-2 reference sequence: {len(seq)} bases ({n_bases} N) → {ref_out}",
        style="info",
    )

    files = {
        s: p
        for s in samples
        if (p := find_file(directory_loc, s, config.get("file_type"))) is not None
    }
    if not files:
        log(console, "No alignment files found for the samples listed.", style="danger")
        return None

    with open(output_file, "w") as f:
        f.write("Sample\t" + "\t".join(COUNT_COLUMNS) + "\n")

    work = partial(
        realign_sample,
        ref_fasta=ref_fasta,
        chrom=chrom,
        ref=ref,
        min_qual=min_qual,
        full_weight_quals=full_quals,
        console=console,
    )
    lock = Lock()
    with progress_bar(console, total=len(files), description="Realigning KIV-2 reads") as (
        progress,
        task,
    ):
        with ThreadPoolExecutor(max_workers=threads) as ex:
            futures = {ex.submit(work, p): s for s, p in files.items()}
            for fut in as_completed(futures):
                sample = futures[fut]
                res = fut.result()
                with lock, open(output_file, "a") as f:
                    if res == "Error":
                        f.write(f"{sample}\tError\n")
                    else:
                        f.write(
                            sample + "\t" + "\t".join(str(res[k]) for k in COUNT_COLUMNS) + "\n"
                        )
                progress.advance(task)

    log(console, f"Realignment completed. Results written to {output_file}", style="success")
    return output_file


# In[7]: Reading the counts back
def load_realign_counts(path) -> dict[str, tuple[int, int, int, int]]:
    """``{sample: (1B_KIV3, 1B_KIV2, 1B_tied, 1A)}``; header and ``Error`` rows are skipped."""
    out: dict[str, tuple[int, int, int, int]] = {}
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) != 5:
                continue
            try:
                out[parts[0]] = tuple(int(float(x)) for x in parts[1:])  # type: ignore[assignment]
            except ValueError:
                continue
    return out
