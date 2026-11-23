"""
Tests for the WES pipeline (grid.pipeline_wes) and the `grid wes` command.

Compute steps are mocked; the diagnostics are exercised on small synthetic
mosdepth matrices.
"""

import gzip

import numpy as np
import pytest
import yaml
from click.testing import CliRunner
from unittest.mock import patch

from grid.cli import cli
from grid.pipeline_wes import (
    build_wes_mask,
    diagnose_control_bins,
    run_wes_pipeline,
    summarize_diploid,
)

T_START, T_END = 160_605_062, 160_647_661

# ── helpers ────────────────────────────────────────────────────────────────


@pytest.fixture(autouse=True)
def _no_index_check():
    """The index step needs the themed CLI console for its progress bar."""
    with patch("grid.utils.utils.check_index"):
        yield


def make_bins():
    """Autosomal 1 kb bins: 44 covering the target (chr6) and 200 on chr22."""
    bins = []
    for i in range(44):
        s = 160_605_000 + i * 1000
        bins.append(("chr6", s, s + 1000))
    for i in range(200):
        bins.append(("chr22", i * 1000, (i + 1) * 1000))
    return bins


def write_mosdepth_inputs(tmp_path, target_depth, control_depth, n_samples=4):
    """Write example bed + combined mosdepth matrix (values are depth x100)."""
    bins = make_bins()
    work = tmp_path / "mosdepth_work"
    work.mkdir()
    example = work / "example.regions.bed.gz"
    with gzip.open(example, "wt") as f:
        for c, s, e in bins:
            f.write(f"{c}\t{s}\t{e}\t1.0\n")

    rng = np.random.default_rng(0)
    combined = tmp_path / "mosdepth_results.txt.gz"
    with gzip.open(combined, "wt") as f:
        for n in range(n_samples):
            vals = []
            for c, _, _ in bins:
                d = target_depth if c == "chr6" else control_depth
                vals.append(str(int(d * 100 * (1 + 0.05 * rng.standard_normal()))))
            f.write(f"S{n}\t" + "\t".join(vals) + "\n")
    return example, combined


def make_config(tmp_path, **overrides):
    mask = tmp_path / "repeat_mask.bed"
    mask.write_text("chr1 1000 5000 VNTR_A 4000\n")
    (tmp_path / "samples.txt").write_text("S0\nS1\nS2\nS3\n")
    cfg = {
        "samples_file": str(tmp_path / "samples.txt"),
        "directory_loc": str(tmp_path),
        "reference_genome": str(tmp_path / "ref.fa"),
        "output_dir": str(tmp_path),
        "threads": 1,
        "file_type": "cram",
        "chrom": "chr6",
        "start_bp": T_START,
        "end_bp": T_END,
        "output_file_type": "txt",
        "index": {"run": False},
        "count_reads": {"run": False},
        "mosdepth": {
            "run": False,
            "output_file_prefix": "mosdepth_results",
            "work_dir": str(tmp_path / "mosdepth_work"),
            "normalize": {
                "run": False,
                "min_depth": 1,
                "max_depth": 30,
                "repeat_mask_file": str(mask),
            },
            "neighbors": {"run": False, "num_neighbors": 200},
        },
        "compute_diploid_genotypes": {"run": False},
        "compute_haploid_genotypes": {"run": False},
        "wes": {"min_control_bins": 100},  # the synthetic data has 200 control bins
    }
    cfg.update(overrides)
    return cfg


def write_config(tmp_path, cfg):
    p = tmp_path / "config.yaml"
    p.write_text(yaml.dump(cfg))
    return str(p)


# ── mask ───────────────────────────────────────────────────────────────────


def test_wes_mask_puts_target_first_and_keeps_user_mask(tmp_path):
    cfg = make_config(tmp_path)
    out = build_wes_mask(cfg, tmp_path / "mask.bed", pad=1000)
    lines = out.read_text().splitlines()
    assert lines[0].split()[:4] == ["chr6", str(T_START - 1000), str(T_END + 1000), "WES_TARGET"]
    assert "chr1 1000 5000 VNTR_A 4000" in lines


def test_wes_mask_without_user_mask(tmp_path):
    cfg = make_config(tmp_path)
    del cfg["mosdepth"]["normalize"]["repeat_mask_file"]
    out = build_wes_mask(cfg, tmp_path / "mask.bed")
    assert len(out.read_text().splitlines()) == 1


# ── diagnostics ────────────────────────────────────────────────────────────


def test_diagnostics_flags_target_only_data(tmp_path):
    """The failure mode: only the target has depth, so the scale bins ARE the target."""
    write_mosdepth_inputs(tmp_path, target_depth=10, control_depth=0)
    stats = diagnose_control_bins(make_config(tmp_path))
    assert stats["extracted_as_configured"] == 44
    assert stats["extracted_as_configured_in_target"] == 44
    assert stats["control_bins"] == 0


def test_diagnostics_counts_control_bins(tmp_path):
    write_mosdepth_inputs(tmp_path, target_depth=10, control_depth=8)
    stats = diagnose_control_bins(make_config(tmp_path))
    assert stats["control_bins"] == 200
    assert stats["control_bins_per_chrom"] == {22: 200}
    assert stats["extracted_wes_in_target"] == 0


def test_diagnostics_missing_inputs_returns_none(tmp_path):
    assert diagnose_control_bins(make_config(tmp_path)) is None


def test_diagnostics_respects_depth_filter(tmp_path):
    write_mosdepth_inputs(tmp_path, target_depth=10, control_depth=80)
    stats = diagnose_control_bins(make_config(tmp_path))  # max_depth is 30
    assert stats["control_bins"] == 0


# ── diploid QA ─────────────────────────────────────────────────────────────


def test_summarize_diploid(tmp_path):
    f = tmp_path / "dip.txt"
    f.write_text("A 1.0\nB 2.0\nC NA\nD 3.0\n")
    s = summarize_diploid(f)
    assert s["n"] == 3 and s["n_na"] == 1
    assert s["mean"] == pytest.approx(2.0)
    assert s["cv"] == pytest.approx(0.5)


def test_summarize_diploid_missing(tmp_path):
    assert summarize_diploid(tmp_path / "nope.txt") is None


# ── pipeline ───────────────────────────────────────────────────────────────


def test_pipeline_raises_without_config():
    with pytest.raises(Exception):
        run_wes_pipeline(console=None, config=None)


def test_pipeline_all_steps_disabled(tmp_path):
    run_wes_pipeline(console=None, config=write_config(tmp_path, make_config(tmp_path)))


def test_pipeline_fails_fast_without_control_bins(tmp_path):
    write_mosdepth_inputs(tmp_path, target_depth=10, control_depth=0)
    cfg = make_config(tmp_path)
    cfg["mosdepth"]["normalize"]["run"] = True
    with patch("grid.utils.normalize_mosdepth.normalize_mosdepth") as mock_nm:
        with pytest.raises(RuntimeError, match="control bins"):
            run_wes_pipeline(console=None, config=write_config(tmp_path, cfg))
    mock_nm.assert_not_called()


def test_pipeline_non_strict_warns_and_continues(tmp_path):
    write_mosdepth_inputs(tmp_path, target_depth=10, control_depth=0)
    cfg = make_config(tmp_path, wes={"strict": False})
    cfg["mosdepth"]["normalize"]["run"] = True

    def fake_normalize(config, console=None):
        with gzip.open(tmp_path / "ID_scale_zdepths.txt.gz", "wt") as f:
            f.write("4\t100\t1.0\n")

    with patch("grid.utils.normalize_mosdepth.normalize_mosdepth", side_effect=fake_normalize):
        run_wes_pipeline(console=None, config=write_config(tmp_path, cfg))


def test_pipeline_normalize_uses_target_masked_file(tmp_path):
    write_mosdepth_inputs(tmp_path, target_depth=10, control_depth=8)
    cfg = make_config(tmp_path)
    cfg["mosdepth"]["normalize"]["run"] = True
    seen = {}

    def fake_normalize(config, console=None):
        mask = config["mosdepth"]["normalize"]["repeat_mask_file"]
        seen["mask"] = open(mask).read()
        with gzip.open(tmp_path / "ID_scale_zdepths.txt.gz", "wt") as f:
            f.write("4\t100\t1.0\n")

    with patch("grid.utils.normalize_mosdepth.normalize_mosdepth", side_effect=fake_normalize):
        run_wes_pipeline(console=None, config=write_config(tmp_path, cfg))
    assert "WES_TARGET" in seen["mask"]
    assert "VNTR_A" in seen["mask"]


def test_pipeline_errors_when_step_produces_no_output(tmp_path):
    write_mosdepth_inputs(tmp_path, target_depth=10, control_depth=8)
    cfg = make_config(tmp_path)
    cfg["mosdepth"]["normalize"]["run"] = True
    with patch("grid.utils.normalize_mosdepth.normalize_mosdepth"):  # writes nothing
        with pytest.raises(RuntimeError, match="normalize_mosdepth"):
            run_wes_pipeline(console=None, config=write_config(tmp_path, cfg))


def test_pipeline_discards_stale_outputs(tmp_path):
    """A stale neighbors file from an earlier run must not satisfy the step."""
    (tmp_path / "ID_scale_neighbors.zMax2.txt.gz").write_text("stale")
    cfg = make_config(tmp_path)
    cfg["mosdepth"]["neighbors"]["run"] = True
    with patch("grid.utils.find_neighbors.find_neighbors"):  # writes nothing
        with pytest.raises(RuntimeError, match="find_neighbors"):
            run_wes_pipeline(console=None, config=write_config(tmp_path, cfg))


def test_pipeline_blocks_haploid_when_diploid_collapsed(tmp_path):
    cfg = make_config(tmp_path)
    cfg["compute_diploid_genotypes"]["run"] = True
    cfg["compute_haploid_genotypes"]["run"] = True

    def fake_diploid(config, console):
        (tmp_path / "diploid_genotypes.txt").write_text("A 1.00\nB 1.01\nC 0.99\nD 1.00\n")

    with patch("grid.utils.compute_dipcn.compute_diploid_genotypes", side_effect=fake_diploid):
        with patch("grid.utils.hi_inference.hi_inference") as mock_hi:
            with pytest.raises(RuntimeError, match="QA failed"):
                run_wes_pipeline(console=None, config=write_config(tmp_path, cfg))
    mock_hi.assert_not_called()


def test_pipeline_runs_haploid_when_diploid_healthy(tmp_path):
    cfg = make_config(tmp_path)
    cfg["compute_diploid_genotypes"]["run"] = True
    cfg["compute_haploid_genotypes"]["run"] = True

    def fake_diploid(config, console):
        (tmp_path / "diploid_genotypes.txt").write_text("A 0.5\nB 1.0\nC 1.5\nD 1.0\n")

    def fake_hap(config, console):
        (tmp_path / "haploid_genotypes.txt").write_text("ID\n")

    with patch("grid.utils.compute_dipcn.compute_diploid_genotypes", side_effect=fake_diploid):
        with patch("grid.utils.hi_inference.hi_inference", side_effect=fake_hap) as mock_hi:
            run_wes_pipeline(console=None, config=write_config(tmp_path, cfg))
    mock_hi.assert_called_once()


def test_check_only_runs_no_compute_steps(tmp_path):
    write_mosdepth_inputs(tmp_path, target_depth=10, control_depth=0)
    cfg = make_config(tmp_path)
    for step in (cfg["count_reads"], cfg["mosdepth"], cfg["mosdepth"]["normalize"]):
        step["run"] = True
    with (
        patch("grid.utils.count_reads.count_reads") as cr,
        patch("grid.utils.mosdepth.compute_mosdepth") as md,
        patch("grid.utils.normalize_mosdepth.normalize_mosdepth") as nm,
    ):
        run_wes_pipeline(console=None, config=write_config(tmp_path, cfg), check_only=True)
    cr.assert_not_called()
    md.assert_not_called()
    nm.assert_not_called()


# ── CLI ────────────────────────────────────────────────────────────────────


def test_cli_wes_command_runs(tmp_path):
    config = write_config(tmp_path, make_config(tmp_path))
    with patch("grid.pipeline_wes.run_wes_pipeline") as mock_pipeline:
        result = CliRunner().invoke(cli, ["wes", config])
    assert result.exit_code == 0, result.output
    mock_pipeline.assert_called_once()
    assert mock_pipeline.call_args.kwargs["check_only"] is False


def test_cli_wes_check_only_flag(tmp_path):
    config = write_config(tmp_path, make_config(tmp_path))
    with patch("grid.pipeline_wes.run_wes_pipeline") as mock_pipeline:
        result = CliRunner().invoke(cli, ["wes", config, "--check-only"])
    assert result.exit_code == 0, result.output
    assert mock_pipeline.call_args.kwargs["check_only"] is True


def test_cli_wes_failure_exits_nonzero(tmp_path):
    config = write_config(tmp_path, make_config(tmp_path))
    with patch("grid.pipeline_wes.run_wes_pipeline", side_effect=RuntimeError("boom")):
        result = CliRunner().invoke(cli, ["wes", config])
    assert result.exit_code == 1


def test_cli_wes_missing_config():
    result = CliRunner().invoke(cli, ["wes", "/nonexistent/config.yaml"])
    assert result.exit_code != 0


def test_cli_wgs_is_still_registered():
    result = CliRunner().invoke(cli, ["wgs", "--help"])
    assert result.exit_code == 0
