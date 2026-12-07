"""
Tests for the LPA exon 1A / 1B path: realign_lpa, lpa_exon_dipcn and their wiring
into ``grid wes``.

pysam is stubbed in test/conftest.py, so the alignment-file layer is exercised
with a small fake ``pysam`` module.
"""

import gzip
import math
import sys
import types
from unittest.mock import patch

import numpy as np
import pytest
import yaml

from grid.cli import console as themed_console
from grid.pipeline_wes import (
    _paths,
    _report_realign,
    run_wes_pipeline,
    summarize_realign_counts,
)
from grid.utils import realign_lpa as rl
from grid.utils.lpa_exon_dipcn import (
    combine_exon1,
    compute_lpa_exon_dipcn,
    normalize_exon_counts,
    summarize_values,
)

M = 0  # BAM op code for 'M'
S = 4  # soft clip
H = 5  # hard clip
QUAL = 40


# ── synthetic reference ────────────────────────────────────────────────────


def make_ref(seed=0):
    """Random reference where the 7 repeat copies are unrelated sequences."""
    rng = np.random.default_rng(seed)
    return rng.choice(np.frombuffer(b"ACGT", dtype=np.uint8), size=rl.REGION_LEN)


def read_from(ref, rep, offset=0, length=100, mismatches=()):
    """A read copied from repeat ``rep``; POS is where it would align (1-based)."""
    pos = rl.REPEAT_STARTS[rep] + offset
    i = pos - rl.REGION_START
    seq = bytearray(ref[i : i + length].tobytes())
    for m in mismatches:
        seq[m] = ord("A") if seq[m] != ord("A") else ord("C")
    return pos, [(M, length)], seq.decode(), [QUAL] * length


def pair(ref, name, rep, offset=0):
    """Both mates copied from repeat ``rep`` (second mate 150 bp downstream)."""
    return [
        (name,) + read_from(ref, rep, offset=offset),
        (name,) + read_from(ref, rep, offset=offset + 150),
    ]


# ── scoring ────────────────────────────────────────────────────────────────


def test_perfect_read_scores_zero_against_its_own_copy():
    ref = make_ref()
    pos, cig, seq, qual = read_from(ref, 4)
    s = rl.compute_scores(pos, cig, seq, qual, ref)
    assert s[4] == 0
    assert all(s[r] > 0 for r in (0, 1, 2, 3, 5, 6))


def test_read_far_from_a_repeat_start_is_bad():
    ref = make_ref()
    pos, cig, seq, qual = read_from(ref, 4)
    s = rl.compute_scores(rl.REPEAT_STARTS[4] + 2000, cig, seq, qual, ref)
    assert (s == rl.BAD_SCORE).all()


def test_window_is_exclusive_at_500():
    ref = make_ref()
    _, cig, seq, qual = read_from(ref, 0)
    inside = rl.compute_scores(rl.REPEAT_STARTS[0] + 499, cig, seq, qual, ref)
    edge = rl.compute_scores(rl.REPEAT_STARTS[0] + 500, cig, seq, qual, ref)
    assert (inside != rl.BAD_SCORE).any()
    assert (edge == rl.BAD_SCORE).all()


def test_mismatch_weight_follows_quality_rules():
    """qual 25 / 37 count fully; other qualities count half (integer division); <25 ignored."""
    ref = make_ref()
    pos, cig, seq, _ = read_from(ref, 4, length=4)
    for qual, expected in [(25, 25), (37, 37), (40, 20), (30, 15), (24, 0)]:
        # mismatch at base 0 only; bases 1-3 match rep 4
        s = bytearray(seq.encode())
        s[0] = ord("A") if s[0] != ord("A") else ord("C")
        scores = rl.compute_scores(pos, cig, s.decode(), [qual, 0, 0, 0], ref)
        assert scores[4] == expected, (qual, scores[4])


def test_min_base_qual_is_configurable():
    ref = make_ref()
    pos, cig, seq, _ = read_from(ref, 4, length=4)
    s = bytearray(seq.encode())
    s[0] = ord("A") if s[0] != ord("A") else ord("C")
    low = rl.compute_scores(pos, cig, s.decode(), [20, 0, 0, 0], ref, min_qual=10)
    assert low[4] == 10  # 20 // 2


def test_cigar_soft_clip_deletion_and_insertion():
    ref = make_ref()
    pos = rl.REPEAT_STARTS[4] + 20
    i = pos - rl.REGION_START
    # 5S 30M 3D 20M : read has 5 clipped bases then ref[i:i+30] then ref[i+33:i+53]
    body = ref[i : i + 30].tobytes() + ref[i + 33 : i + 53].tobytes()
    seq = "N" * 5 + body.decode()
    cig = [(S, 5), (M, 30), (2, 3), (M, 20)]
    s = rl.compute_scores(pos, cig, seq, [QUAL] * len(seq), ref)
    assert s[4] == 0

    # 10M 2I 20M : two inserted bases are skipped
    body = ref[i : i + 10].tobytes() + b"TT" + ref[i + 10 : i + 30].tobytes()
    s = rl.compute_scores(pos, [(M, 10), (1, 2), (M, 20)], body.decode(), [QUAL] * 32, ref)
    assert s[4] == 0


def test_unsupported_cigar_op_stops_parsing_but_keeps_scores():
    ref = make_ref()
    pos, _, seq, qual = read_from(ref, 4, length=50)
    s = rl.compute_scores(pos, [(M, 20), (H, 10), (M, 30)], seq, qual, ref)
    assert s[4] == 0 and s[0] > 0  # only the first 20 bases were scored


# ── classification ─────────────────────────────────────────────────────────


@pytest.mark.parametrize(
    "scores,label",
    [
        ([0, 90, 90, 90, 50, 90, 90], "1B_KIV3"),
        ([50, 90, 90, 90, 0, 90, 90], "1B_KIV2"),
        ([0, 90, 90, 90, 0, 90, 90], "1B_tied"),
        ([50, 90, 10, 90, 50, 90, 90], "1A"),
        (
            [0, 0, 90, 90, 90, 90, 90],
            None,
        ),  # copy 0 must be strictly best; a tie with 1A is uncounted
    ],
)
def test_classify_pair(scores, label):
    assert rl.classify_pair(np.array(scores)) == label


def test_classify_all_equal_is_uncounted():
    assert rl.classify_pair(np.full(7, 100)) is None


def test_all_bad_pairs_are_uncounted():
    assert rl.classify_pair(np.full(7, rl.BAD_SCORE)) is None


def test_count_pairs_assigns_each_class():
    ref = make_ref()
    # make copy 0 and copy 4 identical over the read area so the pair is "tied"
    tied_ref = ref.copy()
    a0 = rl.REPEAT_STARTS[0] - rl.REGION_START
    a4 = rl.REPEAT_STARTS[4] - rl.REGION_START
    tied_ref[a4 : a4 + 320] = tied_ref[a0 : a0 + 320]

    records = (
        pair(
            tied_ref, "p_kiv3", 0, offset=330
        )  # beyond the 320 identical bases; both mates < 500 bp
        + pair(tied_ref, "p_kiv2", 4, offset=330)
        + pair(tied_ref, "p_tied", 0, offset=10)
        + pair(tied_ref, "p_1a", 2)
    )
    counts = rl.count_pairs(records, tied_ref)
    assert counts == {"1B_KIV3": 1, "1B_KIV2": 1, "1B_tied": 1, "1A": 1}


def test_pair_with_a_mate_beyond_the_500bp_window_is_uncounted():
    ref = make_ref()
    assert sum(rl.count_pairs(pair(ref, "far", 4, offset=450), ref).values()) == 0


def test_unpaired_reads_are_ignored():
    ref = make_ref()
    lone = ("lone",) + read_from(ref, 4)
    records = [lone] + pair(ref, "pair1", 4) + [("zzz",) + read_from(ref, 2)]
    counts = rl.count_pairs(records, ref)
    assert counts["1B_KIV2"] == 1 and sum(counts.values()) == 1


def test_iter_pairs_matches_mates_even_after_a_singleton():
    recs = [("a", 1), ("b", 2), ("b", 3), ("c", 4), ("d", 5), ("d", 6)]
    got = [(x[0], y[0]) for x, y in rl.iter_pairs(recs)]
    assert got == [("b", "b"), ("d", "d")]


def test_pair_sums_are_clipped_at_bad_score():
    ref = make_ref()
    a = ("x",) + read_from(ref, 4)
    far = ("x", rl.REPEAT_STARTS[4] + 5000, [(M, 10)], "A" * 10, [QUAL] * 10)
    counts = rl.count_pairs([a, far], ref)
    assert sum(counts.values()) == 0  # second mate is BAD -> every sum is 9999


# ── reference extraction ───────────────────────────────────────────────────


class FakeFasta:
    def __init__(self, seq, name="chr6"):
        self.seq, self.references = seq, [name]

    def fetch(self, contig, start, end):
        assert contig == self.references[0]
        return self.seq[start:end]

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


def fake_pysam(**attrs):
    mod = types.ModuleType("pysam")
    for k, v in attrs.items():
        setattr(mod, k, v)
    return mod


def test_extract_kiv2_sequence_uppercases_and_writes_two_line_fasta(tmp_path):
    # only the region is ever fetched, so the fake never builds a whole chromosome
    region = ("acgtn" * 8000)[: rl.REGION_LEN]

    class Lazy(FakeFasta):
        def fetch(self, contig, start, end):
            assert (start, end) == (rl.REGION_START - 1, rl.REGION_END)
            return region

    with patch.dict(sys.modules, {"pysam": fake_pysam(FastaFile=lambda p: Lazy(None))}):
        out = tmp_path / "ref_hg38.fasta"
        seq = rl.extract_kiv2_sequence("ref.fa", "chr6", out)
    assert seq == region.upper() and len(seq) == rl.REGION_LEN
    lines = out.read_text().splitlines()
    assert len(lines) == 2 and lines[1] == seq and lines[0].startswith(">chr6:160610999-160647000")


def test_extract_kiv2_sequence_rejects_short_sequence():
    class Short(FakeFasta):
        def fetch(self, contig, start, end):
            return "ACGT" * 10

    with patch.dict(sys.modules, {"pysam": fake_pysam(FastaFile=lambda p: Short(None))}):
        with pytest.raises(ValueError, match="GRCh38"):
            rl.extract_kiv2_sequence("ref.fa")


def test_extract_kiv2_sequence_unknown_contig():
    class Other(FakeFasta):
        pass

    with patch.dict(sys.modules, {"pysam": fake_pysam(FastaFile=lambda p: Other("", "chr1"))}):
        with pytest.raises(ValueError, match="not found"):
            rl.extract_kiv2_sequence("ref.fa", "chr6")


# ── alignment-file layer ───────────────────────────────────────────────────


class FakeRead:
    def __init__(self, name, pos1, seq, flag=99, qual=QUAL, cigar=None):
        self.query_name = name
        self.reference_start = pos1 - 1
        self.query_sequence = seq
        self.query_qualities = None if qual is None else [qual] * len(seq)
        self.cigartuples = cigar if cigar is not None else [(M, len(seq))]
        self.flag = flag


def fake_alignment_file(reads):
    class AF:
        references = ["chr6"]

        def __init__(self, path, mode, reference_filename=None):
            self.mode = mode

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def fetch(self, contig, start, end):
            assert contig == "chr6"
            assert (start, end) == (rl.REGION_START - 1, rl.REGION_END)
            return iter(reads)

    return AF


def test_realign_sample_filters_flags_and_counts_pairs():
    ref = make_ref()
    pos_a, _, seq_a, _ = read_from(ref, 4)
    pos_b, _, seq_b, _ = read_from(ref, 4, offset=150)
    reads = [
        FakeRead("p", pos_a, seq_a, flag=99),
        FakeRead("p", pos_b, seq_b, flag=147),
        # duplicate-flagged copy of the same pair must be ignored (flag 1123 / 1171)
        FakeRead("d", pos_a, seq_a, flag=1123),
        FakeRead("d", pos_b, seq_b, flag=1171),
        # no qualities: skipped
        FakeRead("q", pos_a, seq_a, flag=83, qual=None),
    ]
    with patch.dict(sys.modules, {"pysam": fake_pysam(AlignmentFile=fake_alignment_file(reads))}):
        res = rl.realign_sample("x.cram", "ref.fa", "chr6", ref)
    assert res == {"1B_KIV3": 0, "1B_KIV2": 1, "1B_tied": 0, "1A": 0}


def test_realign_sample_returns_error_on_failure():
    def boom(*a, **k):
        raise OSError("cannot open")

    with patch.dict(sys.modules, {"pysam": fake_pysam(AlignmentFile=boom)}):
        assert rl.realign_sample("x.cram", "ref.fa", "chr6", make_ref()) == "Error"


def test_realign_lpa_writes_counts_for_all_samples(tmp_path):
    ref = make_ref()
    seq = ref.tobytes().decode()
    (tmp_path / "samples.txt").write_text("S1\nS2\n")
    for s in ("S1", "S2"):
        (tmp_path / f"{s}.cram").write_text("")
    pos_a, _, seq_a, _ = read_from(ref, 2)
    pos_b, _, seq_b, _ = read_from(ref, 2, offset=150)
    reads = [FakeRead("p", pos_a, seq_a, 99), FakeRead("p", pos_b, seq_b, 147)]
    cfg = {
        "samples_file": str(tmp_path / "samples.txt"),
        "directory_loc": str(tmp_path),
        "reference_genome": "ref.fa",
        "output_dir": str(tmp_path / "out"),
        "file_type": "cram",
        "chrom": "chr6",
        "threads": 2,
        "output_file_type": "txt",
        "lpa_realign": {"run": True},
    }
    with patch.object(rl, "extract_kiv2_sequence", return_value=seq):
        with patch.dict(
            sys.modules, {"pysam": fake_pysam(AlignmentFile=fake_alignment_file(reads))}
        ):
            out = rl.realign_lpa(cfg, themed_console)
    lines = out.read_text().splitlines()
    assert lines[0] == "Sample\t1B_KIV3\t1B_KIV2\t1B_tied\t1A"
    rows = sorted(l.split("\t") for l in lines[1:])
    assert rows == [["S1", "0", "0", "0", "1"], ["S2", "0", "0", "0", "1"]]
    assert rl.load_realign_counts(out) == {"S1": (0, 0, 0, 1), "S2": (0, 0, 0, 1)}


def test_load_realign_counts_skips_header_and_errors(tmp_path):
    f = tmp_path / "c.txt"
    f.write_text("Sample\t1B_KIV3\t1B_KIV2\t1B_tied\t1A\nA\t1\t2\t3\t4\nB\tError\nC\t0\t0\t0\t0\n")
    assert rl.load_realign_counts(f) == {"A": (1, 2, 3, 4), "C": (0, 0, 0, 0)}


# ── exon dipCN ─────────────────────────────────────────────────────────────


def write_neighbors(path, rows):
    """rows: {sample: (scale, [(nbr, nbr_scale), ...])}"""
    with gzip.open(path, "wt") as f:
        for sid, (scale, nbrs) in rows.items():
            fields = [sid, str(scale)]
            for k, (nid, nsc) in enumerate(nbrs):
                fields += [nid, str(nsc), str(0.1 * (k + 1))]
            f.write("\t".join(fields) + "\n")


def test_normalize_exon_counts_hand_checked(tmp_path):
    # counts: (1B_KIV3, 1B_KIV2, 1B_tied, 1A)
    counts = {"A": (2, 4, 2, 10), "B": (1, 2, 1, 5), "C": (4, 8, 4, 20)}
    nb = tmp_path / "nbrs.txt.gz"
    write_neighbors(nb, {"A": (2.0, [("B", 1.0), ("C", 4.0)])})
    res = normalize_exon_counts(counts, nb, n_nbr=2)
    # 1A: A=10/2=5 ; neighbors 5/1=5 and 20/4=5 -> mean 5 -> 1.0
    assert res["1A"]["A"] == pytest.approx(1.0)
    # 1B (=8 for A): 8/2=4 ; neighbors 4/1=4, 16/4=4 -> 1.0
    assert res["1B"]["A"] == pytest.approx(1.0)
    # 1B_KIV3 A=2: 1 ; neighbors 1/1=1, 4/4=1 -> 1.0 ; 1B_notKIV3: A=6 -> 3; nbrs 3, 3
    assert res["1B_KIV3"]["A"] == pytest.approx(1.0)
    assert res["1B_notKIV3"]["A"] == pytest.approx(1.0)
    assert set(res["1A"]) == {"A"}  # B and C have no neighbor rows


def test_normalize_exon_counts_scales_with_copy_number(tmp_path):
    counts = {"A": (0, 0, 0, 20), "B": (0, 0, 0, 10), "C": (0, 0, 0, 10)}
    nb = tmp_path / "nbrs.txt.gz"
    write_neighbors(nb, {"A": (1.0, [("B", 1.0), ("C", 1.0)])})
    assert normalize_exon_counts(counts, nb, 2)["1A"]["A"] == pytest.approx(2.0)


def test_normalize_exon_counts_only_uses_first_n_nbr_slots(tmp_path):
    counts = {"A": (0, 0, 0, 10), "B": (0, 0, 0, 10), "C": (0, 0, 0, 1000)}
    nb = tmp_path / "nbrs.txt.gz"
    write_neighbors(nb, {"A": (1.0, [("B", 1.0), ("C", 1.0)])})
    assert normalize_exon_counts(counts, nb, 1)["1A"]["A"] == pytest.approx(1.0)


def test_normalize_exon_counts_skips_unusable_neighbors_without_replacing_them(tmp_path):
    counts = {"A": (0, 0, 0, 10), "B": (0, 0, 0, 20)}
    nb = tmp_path / "nbrs.txt.gz"
    # slot 1: unknown id; slot 2: scale 0 -> both skipped; slot 3 is beyond n_nbr=2
    write_neighbors(nb, {"A": (1.0, [("ZZ", 1.0), ("B", 0.0), ("B", 1.0)])})
    assert math.isnan(normalize_exon_counts(counts, nb, 2)["1A"]["A"])
    assert normalize_exon_counts(counts, nb, 3)["1A"]["A"] == pytest.approx(0.5)


def test_normalize_exon_counts_nan_when_neighbors_have_no_reads(tmp_path):
    counts = {"A": (1, 1, 1, 5), "B": (0, 0, 0, 0)}
    nb = tmp_path / "nbrs.txt.gz"
    write_neighbors(nb, {"A": (1.0, [("B", 1.0)])})
    res = normalize_exon_counts(counts, nb, 1)
    assert all(math.isnan(res[e]["A"]) for e in res)


def test_normalize_exon_counts_nan_for_nonpositive_sample_scale(tmp_path):
    counts = {"A": (1, 1, 1, 5), "B": (1, 1, 1, 5)}
    nb = tmp_path / "nbrs.txt.gz"
    write_neighbors(nb, {"A": (0.0, [("B", 1.0)])})
    assert math.isnan(normalize_exon_counts(counts, nb, 1)["1A"]["A"])


def test_summarize_values():
    s = summarize_values([1.0, 2.0, 4.0, float("nan")])
    assert s["n"] == 3 and s["n_na"] == 1 and s["n_gt3"] == 1
    assert s["mean"] == pytest.approx(7 / 3)
    assert summarize_values([float("nan")])["n"] == 0


# ── step wrappers ──────────────────────────────────────────────────────────


def lpa_config(tmp_path):
    return {
        "output_dir": str(tmp_path),
        "output_file_type": "txt",
        "mosdepth": {"neighbors": {"zmax": 2.0, "output_file_prefix": "ID_scale_neighbors"}},
        "lpa_realign": {"output_file_prefix": "lpa_realign_counts"},
        "lpa_exon_dipcn": {"n_nbr": 2},
        "lpa_combine_exon1": {},
    }


def write_lpa_inputs(tmp_path):
    (tmp_path / "lpa_realign_counts.txt").write_text(
        "Sample\t1B_KIV3\t1B_KIV2\t1B_tied\t1A\n" "A\t2\t4\t2\t10\nB\t1\t2\t1\t5\nC\t4\t8\t4\t20\n"
    )
    write_neighbors(
        tmp_path / "ID_scale_neighbors.zMax2.txt.gz",
        {"A": (2.0, [("B", 1.0), ("C", 4.0)]), "B": (1.0, [("A", 2.0), ("C", 4.0)])},
    )


def test_compute_lpa_exon_dipcn_writes_four_files(tmp_path):
    write_lpa_inputs(tmp_path)
    summaries = compute_lpa_exon_dipcn(lpa_config(tmp_path), themed_console)
    assert set(summaries) == {"1B_KIV3", "1B_notKIV3", "1B", "1A"}
    for exon in summaries:
        lines = (tmp_path / f"LPA.exon{exon}.dipCN.txt").read_text().splitlines()
        assert lines[0] == "ID dipCN"
        assert [l.split()[0] for l in lines[1:]] == ["A", "B"]
        assert float(lines[1].split()[1]) == pytest.approx(1.0)


def test_compute_lpa_exon_dipcn_missing_inputs(tmp_path):
    assert compute_lpa_exon_dipcn(lpa_config(tmp_path), themed_console) is None


def test_combine_exon1_formula_and_na(tmp_path):
    (tmp_path / "LPA.exon1A.dipCN.txt").write_text("ID dipCN\nA 1.0\nB 2.0\nC NA\nD 1.0\n")
    (tmp_path / "LPA.exon1B.dipCN.txt").write_text("ID dipCN\nA 1.0\nB 0.5\nC 1.0\n")
    stats = combine_exon1(lpa_config(tmp_path), themed_console)
    rows = [l.split() for l in (tmp_path / "LPA.diploid_KIV2.txt").read_text().splitlines()]
    assert rows[0] == ["ID", "dip1A", "dip1B", "dipKIV2"]
    by_id = {r[0]: r for r in rows[1:]}
    assert float(by_id["A"][3]) == pytest.approx(34.9 + 5.2 - 2)
    assert float(by_id["B"][3]) == pytest.approx(34.9 * 2 + 5.2 * 0.5 - 2)
    assert by_id["C"][1:] == ["NA", "1", "NA"]
    assert by_id["D"][2:] == ["NA", "NA"]  # sample missing from the 1B file
    assert stats["n"] == 2 and stats["n_na"] == 2


def test_combine_exon1_custom_coefficients(tmp_path):
    (tmp_path / "LPA.exon1A.dipCN.txt").write_text("ID dipCN\nA 1.0\n")
    (tmp_path / "LPA.exon1B.dipCN.txt").write_text("ID dipCN\nA 1.0\n")
    cfg = lpa_config(tmp_path)
    cfg["lpa_combine_exon1"] = {
        "coef_1a": 10,
        "coef_1b": 1,
        "offset": 0,
        "output_file_prefix": "custom",
    }
    combine_exon1(cfg, themed_console)
    assert (tmp_path / "custom.txt").read_text().splitlines()[1].split()[3] == "11"


def test_combine_exon1_missing_inputs(tmp_path):
    assert combine_exon1(lpa_config(tmp_path), themed_console) is None


# ── QA ─────────────────────────────────────────────────────────────────────


def test_summarize_realign_counts(tmp_path):
    f = tmp_path / "c.txt"
    f.write_text("Sample\t1B_KIV3\t1B_KIV2\t1B_tied\t1A\nA\t1\t1\t0\t10\nB\t0\t0\t0\t0\nC\tError\n")
    s = summarize_realign_counts(f)
    assert s["n"] == 2 and s["n_error"] == 1
    assert s["frac_zero_1A"] == pytest.approx(0.5)
    assert summarize_realign_counts(tmp_path / "nope") is None


def test_report_realign_flags_missing_exon_classes():
    ok = {
        "n": 10,
        "n_error": 0,
        "frac_zero_1A": 0.0,
        "frac_zero_1B": 0.0,
        "median_1A": 20,
        "median_1B": 10,
    }
    assert _report_realign(ok, None) is True
    bad = dict(ok, frac_zero_1A=0.9)
    assert _report_realign(bad, None) is False
    assert _report_realign(dict(ok, n_error=5), None) is False
    assert _report_realign(None, None) is False


# ── pipeline wiring ────────────────────────────────────────────────────────


def pipeline_config(tmp_path, **lpa):
    (tmp_path / "samples.txt").write_text("A\nB\n")
    cfg = {
        "samples_file": str(tmp_path / "samples.txt"),
        "directory_loc": str(tmp_path),
        "reference_genome": str(tmp_path / "ref.fa"),
        "output_dir": str(tmp_path),
        "file_type": "cram",
        "chrom": "chr6",
        "start_bp": 160_605_062,
        "end_bp": 160_647_661,
        "output_file_type": "txt",
        "index": {"run": False},
        "count_reads": {"run": False},
        "mosdepth": {"run": False, "normalize": {"run": False}, "neighbors": {"run": False}},
        "compute_diploid_genotypes": {"run": False},
        "compute_haploid_genotypes": {"run": False},
    }
    cfg.update(lpa)
    p = tmp_path / "config.yaml"
    p.write_text(yaml.dump(cfg))
    return str(p)


@pytest.fixture(autouse=True)
def _no_index_check():
    with patch("grid.utils.utils.check_index"):
        yield


def test_pipeline_runs_lpa_steps_in_order(tmp_path):
    write_lpa_inputs(tmp_path)
    (tmp_path / "lpa_realign_counts.txt").unlink()  # produced by the (mocked) realign step
    order = []

    def fake_realign(cfg, console=None):
        order.append("realign")
        (tmp_path / "lpa_realign_counts.txt").write_text(
            "Sample\t1B_KIV3\t1B_KIV2\t1B_tied\t1A\nA\t2\t4\t2\t10\nB\t1\t2\t1\t5\nC\t4\t8\t4\t20\n"
        )

    from grid.utils import lpa_exon_dipcn as ed

    real_dip, real_comb = ed.compute_lpa_exon_dipcn, ed.combine_exon1

    def wrap_dip(cfg, console=None):
        order.append("dipcn")
        return real_dip(cfg, console)

    def wrap_comb(cfg, console=None):
        order.append("combine")
        return real_comb(cfg, console)

    cfg = pipeline_config(
        tmp_path,
        lpa_realign={"run": True},
        lpa_exon_dipcn={"run": True, "n_nbr": 2},
        lpa_combine_exon1={"run": True},
    )
    with (
        patch("grid.utils.realign_lpa.realign_lpa", side_effect=fake_realign),
        patch.object(ed, "compute_lpa_exon_dipcn", side_effect=wrap_dip),
        patch.object(ed, "combine_exon1", side_effect=wrap_comb),
    ):
        run_wes_pipeline(console=None, config=cfg)

    assert order == ["realign", "dipcn", "combine"]
    rows = (tmp_path / "LPA.diploid_KIV2.txt").read_text().splitlines()
    assert rows[0] == "ID dip1A dip1B dipKIV2" and len(rows) == 3
    assert float(rows[1].split()[3]) == pytest.approx(34.9 + 5.2 - 2)


def test_pipeline_fails_if_realign_writes_nothing(tmp_path):
    cfg = pipeline_config(tmp_path, lpa_realign={"run": True})
    with patch("grid.utils.realign_lpa.realign_lpa"):
        with pytest.raises(RuntimeError, match="lpa_realign"):
            run_wes_pipeline(console=None, config=cfg)


def test_pipeline_fails_if_exon_dipcn_inputs_missing(tmp_path):
    cfg = pipeline_config(tmp_path, lpa_exon_dipcn={"run": True})
    with pytest.raises(RuntimeError, match="lpa_exon_dipcn"):
        run_wes_pipeline(console=None, config=cfg)


def test_pipeline_lpa_steps_do_not_run_unless_enabled(tmp_path):
    with patch("grid.utils.realign_lpa.realign_lpa") as m:
        run_wes_pipeline(console=None, config=pipeline_config(tmp_path))
    m.assert_not_called()


def test_pipeline_lpa_steps_survive_generic_diploid_qa_failure(tmp_path):
    """The exon path runs before the generic diploid step, so a failed generic QA cannot skip it."""
    write_lpa_inputs(tmp_path)
    cfg = pipeline_config(
        tmp_path,
        lpa_exon_dipcn={"run": True, "n_nbr": 2},
        lpa_combine_exon1={"run": True},
        compute_diploid_genotypes={"run": True},
    )

    def fake_generic(config, console=None):
        (tmp_path / "diploid_genotypes.txt").write_text("A 1.0\nB 1.0\n")  # CV 0 -> QA failure

    with patch("grid.pipeline_wes.compute_diploid_genotypes_wes", side_effect=fake_generic):
        with pytest.raises(RuntimeError, match="QA failed"):
            run_wes_pipeline(console=None, config=cfg)
    assert (tmp_path / "LPA.diploid_KIV2.txt").exists()


def test_check_only_reports_lpa_outputs(tmp_path, capsys):
    write_lpa_inputs(tmp_path)
    compute_lpa_exon_dipcn(lpa_config(tmp_path), themed_console)
    run_wes_pipeline(console=None, config=pipeline_config(tmp_path), check_only=True)
    out = capsys.readouterr().out
    assert "LPA QA: realigned 3 samples" in out
    assert "LPA QA: exon 1A" in out


def test_paths_include_lpa_outputs(tmp_path):
    cfg = {
        "output_dir": str(tmp_path),
        "lpa_realign": {"output_file_prefix": "r"},
        "lpa_exon_dipcn": {"output_file_prefix": "E."},
        "lpa_combine_exon1": {"output_file_prefix": "C"},
    }
    p = _paths(cfg)
    assert p["lpa_counts"].name == "r.txt"
    assert p["lpa_exon_prefix"].name == "E."
    assert p["lpa_combined"].name == "C.txt"
