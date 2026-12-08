# In[0]: Imports
"""
Whole-exome sequencing (WES) pipeline.

This orchestrator reuses the same compute steps as the WGS pipeline
(count_reads -> mosdepth -> normalize -> neighbors -> diploid -> haploid) but
adds the guard rails that exome data needs. ``grid.pipeline.run_wgs_pipeline``
is intentionally left untouched.

Why a separate pipeline
-----------------------
The depth scale of each sample and the nearest-neighbor search are both built
from the mosdepth 1 kb bins that survive the ``min_depth``/``max_depth`` filter
in ``normalize_mosdepth``. Those bins must be **independent of the copy number
being measured**:

* In WGS the flanking, single-copy bins inside the target window satisfy this,
  because the KIV-2 repeat bins sit far above ``max_depth`` and are filtered
  out.
* In WES, capture only covers exons, so there are no single-copy flanking
  bins. The bins that survive the filter are the target's own exon bins. The
  scale then equals the target read count, and the neighbors are matched on
  the target's own depth profile. The diploid estimate collapses to ~1 for
  every sample and carries no copy-number signal.

The WES pipeline therefore (1) always masks the target window out of the
normalization bins, (2) requires control bins from outside the target (e.g.
exome capture bins on other chromosomes), (3) verifies that every step really
produced its output instead of silently continuing on stale or missing files,
and (4) reports QA statistics so a collapsed result is flagged immediately.

It also runs Mukamel et al.'s LPA-specific exon path (``lpa_realign`` ->
``lpa_exon_dipcn`` -> ``lpa_combine_exon1``): read pairs at the KIV repeat are
realigned to the 7 reference repeat copies to separate exon 1A from exon 1B,
each exon class is neighbor-normalized, and the two are combined into a diploid
KIV-2 estimate (``dipKIV2``). These steps reuse the neighbors file from the
generic steps and do not depend on the generic diploid estimate.
"""

from __future__ import annotations

import copy
import warnings
from pathlib import Path

import numpy as np
import yaml

from .utils.utils import log, open_maybe_gz

# In[1]: Settings
WES_DEFAULTS = {
    # Always add the target window to the normalization mask (recommended).
    "exclude_target_from_normalization": True,
    # Bases added on each side of the target window when masking.
    "mask_padding_bp": 1000,
    # Run the control-bin diagnostics before normalization.
    "diagnostics": True,
    # Number of samples (first N rows of the mosdepth matrix) used by diagnostics.
    "diagnostics_samples": 25,
    # Minimum control bins (outside the target) that must survive the depth filter.
    "min_control_bins": 300,
    # Minimum high-variance bins that must remain after normalization.
    "min_variable_bins": 30,
    # Use the distance-aware diploid estimator instead of a fixed n_nbr mean.
    "adaptive_neighbors": True,
    # Keep neighbors closer than this multiple of the nearest neighbor distance.
    "neighbor_rel_cutoff": 2.0,
    # Hard ceiling on that cutoff, as a multiple of the cohort-median nearest
    # distance. Stops a sample that has no close match from admitting everyone.
    "neighbor_abs_cutoff_scale": 3.0,
    # Fewest neighbors the estimator will use. If the cutoff leaves fewer, the
    # nearest this many are used anyway and the sample is marked low confidence.
    "min_nbr": 10,
    # Most neighbors the estimator will use, however many pass the cutoff.
    "max_nbr": 300,
    # Warn if the neighbors file holds fewer candidates than min_nbr.
    "min_neighbors": 25,
    # Warn if the diploid estimates have a coefficient of variation outside
    # this band. KIV-2 diploid CN has a biological CV near 0.25.
    "min_expected_cv": 0.10,
    "max_expected_cv": 0.60,
    # Fail (instead of warn) when a hard check does not pass.
    "strict": True,
}

_TARGET_MASK_NAME = "WES_TARGET"


def _wes_settings(config: dict) -> dict:
    settings = dict(WES_DEFAULTS)
    settings.update(config.get("wes") or {})
    return settings


# In[2]: Paths used by each step (mirrors the defaults in grid.utils.*)
def _paths(config: dict) -> dict:
    output_dir = Path(config.get("output_dir", "."))
    file_type = config.get("output_file_type", "txt")
    mosdepth = config.get("mosdepth", {}) or {}
    norm = mosdepth.get("normalize", {}) or {}
    nbrs = mosdepth.get("neighbors", {}) or {}

    work_dir = Path(mosdepth.get("work_dir", output_dir / "mosdepth"))
    example_bed = mosdepth.get("example_bed")
    zmax = float(nbrs.get("zmax", 2.0))

    return {
        "output_dir": output_dir,
        "counts": output_dir
        / f"{(config.get('count_reads') or {}).get('output_file_prefix', 'read_counts')}.{file_type}",
        "mosdepth_gz": output_dir
        / f"{mosdepth.get('output_file_prefix', 'mosdepth_results')}.{file_type}.gz",
        "example_bed": Path(example_bed) if example_bed else work_dir / "example.regions.bed.gz",
        "normalized": output_dir / f"{norm.get('output_file_prefix', 'ID_scale_zdepths')}.txt.gz",
        "neighbors": output_dir
        / f"{nbrs.get('output_file_prefix', 'ID_scale_neighbors')}.zMax{zmax:g}.txt.gz",
        "diploid": output_dir
        / f"{(config.get('compute_diploid_genotypes') or {}).get('output_file_prefix', 'diploid_genotypes')}.txt",
        "haploid": output_dir
        / f"{(config.get('compute_haploid_genotypes') or {}).get('output_file_prefix', 'haploid_genotypes')}.{file_type}",
        "wes_mask": output_dir / "wes_normalization_mask.bed",
        "lpa_counts": output_dir
        / f"{(config.get('lpa_realign') or {}).get('output_file_prefix', 'lpa_realign_counts')}.{file_type}",
        "lpa_exon_prefix": output_dir
        / (config.get("lpa_exon_dipcn") or {}).get("output_file_prefix", "LPA.exon"),
        "lpa_combined": output_dir
        / f"{(config.get('lpa_combine_exon1') or {}).get('output_file_prefix', 'LPA.diploid_KIV2')}.txt",
    }


# In[3]: Target window mask
def build_wes_mask(config: dict, out_path: Path, pad: int = 1000) -> Path:
    """
    Write the repeat-mask file handed to ``normalize_mosdepth``.

    It is the user's repeat mask (if any) plus the target window. The target
    line is written **first**: the C++ mask reader stops parsing at a malformed
    chrX/chrY line, so anything appended at the end of a mask that contains sex
    chromosome entries could be silently dropped.
    """
    chrom = config["chrom"]
    start = int(config["start_bp"])
    end = int(config["end_bp"])
    lo = max(0, start - pad)
    hi = end + pad

    norm = (config.get("mosdepth", {}) or {}).get("normalize", {}) or {}
    user_mask = norm.get("repeat_mask_file")

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as out:
        out.write(f"{chrom} {lo} {hi} {_TARGET_MASK_NAME} {hi - lo}\n")
        if user_mask and Path(user_mask).exists():
            text = Path(user_mask).read_text()
            if text:
                out.write(text if text.endswith("\n") else text + "\n")
    return out_path


# In[4]: Control-bin diagnostics
def _chrom_to_int(name: str) -> int | None:
    c = name[3:] if name.startswith("chr") else name
    if len(c) <= 2:
        try:
            value = int(c)
        except ValueError:
            return None
        if 1 <= value <= 22:
            return value
    return None


def _read_bin_index(example_bed: Path):
    """Autosomal bin coordinates, in the column order ``mosdepth.py`` writes."""
    chroms, starts, ends = [], [], []
    with open_maybe_gz(example_bed) as f:
        for line in f:
            parts = line.split()
            if len(parts) < 4:
                continue
            chrom = _chrom_to_int(parts[0])
            if chrom is None:
                continue
            chroms.append(chrom)
            starts.append(int(parts[1]))
            ends.append(int(parts[2]))
    return (
        np.array(chroms, dtype=np.int16),
        np.array(starts, dtype=np.int64),
        np.array(ends, dtype=np.int64),
    )


def _read_mask_intervals(path) -> list[tuple[int, int, int]]:
    intervals = []
    if not path or not Path(path).exists():
        return intervals
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) < 3:
                continue
            chrom = _chrom_to_int(parts[0])
            if chrom is None:
                continue
            try:
                intervals.append((chrom, int(parts[1]), int(parts[2])))
            except ValueError:
                continue
    return intervals


def _mask_bins(chroms, starts, intervals) -> np.ndarray:
    """Boolean array: True where a bin is masked (same rule as the C++ code)."""
    masked = np.zeros(len(chroms), dtype=bool)
    if not intervals:
        return masked
    kb = starts // 1000
    for chrom in {c for c, _, _ in intervals}:
        in_chrom = chroms == chrom
        if not in_chrom.any():
            continue
        max_kb = max(int(kb[in_chrom].max()), max(e // 1000 for c, _, e in intervals if c == chrom))
        flag = np.zeros(max_kb + 2, dtype=bool)
        for c, s, e in intervals:
            if c == chrom:
                flag[s // 1000 : e // 1000 + 1] = True
        masked[in_chrom] = flag[kb[in_chrom]]
    return masked


def _read_mean_depths(combined_gz: Path, n_samples: int):
    """Mean bin depth (x0.01 undone) over the first ``n_samples`` rows."""
    total = None
    used = 0
    with open_maybe_gz(combined_gz) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split(None, 1)
            if len(parts) < 2:
                continue
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    row = np.fromstring(parts[1], dtype=np.int64, sep=" ")
                except Exception:
                    row = np.array(parts[1].split(), dtype=np.int64)
            if total is None:
                total = np.zeros(len(row), dtype=np.float64)
            if len(row) != len(total):
                continue
            total += row
            used += 1
            if used >= n_samples:
                break
    if total is None or used == 0:
        raise ValueError(f"No usable rows in {combined_gz}")
    return total / used * 0.01, used


_DEPTH_EDGES = [0.5, 1, 5, 10, 30, 100]


def diagnose_control_bins(config: dict, console=None) -> dict | None:
    """
    Report which mosdepth bins ``normalize_mosdepth`` will use for the depth
    scale and neighbor search, with and without the target window masked.

    Approximate: uses the first ``wes.diagnostics_samples`` rows of the
    combined mosdepth matrix rather than the full cohort mean.
    """
    settings = _wes_settings(config)
    paths = _paths(config)
    norm = (config.get("mosdepth", {}) or {}).get("normalize", {}) or {}
    min_depth = float(norm.get("min_depth", 20.0))
    max_depth = float(norm.get("max_depth", 100.0))
    pad = int(settings["mask_padding_bp"])

    for key in ("mosdepth_gz", "example_bed"):
        if not paths[key].exists():
            log(console, f"WES diagnostics skipped: {paths[key]} not found.", style="warning")
            return None

    chroms, starts, ends = _read_bin_index(paths["example_bed"])
    mean_depth, used = _read_mean_depths(paths["mosdepth_gz"], int(settings["diagnostics_samples"]))
    if len(mean_depth) != len(chroms):
        log(
            console,
            f"WES diagnostics: {len(mean_depth)} columns in {paths['mosdepth_gz'].name} but "
            f"{len(chroms)} bins in {paths['example_bed'].name}; cannot map bins to coordinates.",
            style="danger",
        )
        return None

    t_chrom = _chrom_to_int(str(config["chrom"]))
    t_start = int(config["start_bp"]) - pad
    t_end = int(config["end_bp"]) + pad
    in_target = (chroms == t_chrom) & (starts < t_end) & (ends > t_start)

    in_range = (mean_depth >= min_depth) & (mean_depth <= max_depth)
    user_mask_file = norm.get("repeat_mask_file")
    user_intervals = _read_mask_intervals(user_mask_file)
    masked_user = _mask_bins(chroms, starts, user_intervals)
    masked_wes = masked_user | in_target

    as_configured = in_range & ~masked_user
    wes = in_range & ~masked_wes

    outside = ~in_target
    hist = {}
    edges = [0.0] + _DEPTH_EDGES + [np.inf]
    for lo, hi in zip(edges[:-1], edges[1:]):
        label = f"[{lo:g}, {hi:g})" if np.isfinite(hi) else f">= {lo:g}"
        hist[label] = int(
            ((mean_depth >= lo) & (mean_depth < hi) & outside & (mean_depth > 0)).sum()
        )

    per_chrom = {int(c): int((wes & (chroms == c)).sum()) for c in np.unique(chroms[wes])}
    stats = {
        "samples_used": used,
        "n_bins": int(len(chroms)),
        "min_depth": min_depth,
        "max_depth": max_depth,
        "extracted_as_configured": int(as_configured.sum()),
        "extracted_as_configured_in_target": int((as_configured & in_target).sum()),
        "extracted_wes": int(wes.sum()),
        "extracted_wes_in_target": int((wes & in_target).sum()),
        "control_bins": int(wes.sum()),
        "control_bins_per_chrom": per_chrom,
        "depth_histogram_outside_target": hist,
    }
    _report_diagnostics(stats, config, console)
    return stats


def _report_diagnostics(stats: dict, config: dict, console=None) -> None:
    log(console, "── WES normalization-bin diagnostics ──", style="info")
    log(
        console,
        f"  Bins kept by min_depth={stats['min_depth']:g}/max_depth={stats['max_depth']:g} "
        f"(first {stats['samples_used']} samples, {stats['n_bins']:,} autosomal bins):",
        style="info",
    )
    conf = stats["extracted_as_configured"]
    conf_t = stats["extracted_as_configured_in_target"]
    log(
        console,
        f"    with the repeat mask as configured : {conf} bins, "
        f"{conf_t} inside the target window {config['chrom']}:{config['start_bp']}-{config['end_bp']}",
        style="info",
    )
    log(
        console,
        f"    with the target window also masked : {stats['control_bins']} control bins",
        style="info",
    )
    if conf and conf_t / conf > 0.5:
        log(
            console,
            f"  {conf_t}/{conf} bins used for the depth scale / neighbors lie INSIDE the target. "
            "The scale then tracks the very copy number being estimated and the diploid "
            "result collapses toward 1. This is the expected failure when exome data is run "
            "without control regions.",
            style="warning",
        )
    if stats["control_bins_per_chrom"]:
        parts = ", ".join(
            f"chr{c}: {n}" for c, n in sorted(stats["control_bins_per_chrom"].items())
        )
        log(console, f"    control bins per chromosome: {parts}", style="info")
    log(console, "    cohort-mean depth of bins outside the target window:", style="info")
    for label, count in stats["depth_histogram_outside_target"].items():
        log(console, f"      {label:>14}: {count}", style="info")


# In[5]: Output QA
def summarize_diploid(path: Path) -> dict | None:
    """Summary of the diploid output file ("ID value" per line, NA allowed)."""
    path = Path(path)
    if not path.exists():
        return None
    values, n_na = [], 0
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) < 2:
                continue
            try:
                values.append(float(parts[1]))
            except ValueError:
                n_na += 1
    arr = np.array(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return {"n": 0, "n_na": n_na, "mean": float("nan"), "sd": float("nan"), "cv": float("nan")}
    mean = float(arr.mean())
    sd = float(arr.std(ddof=1)) if arr.size > 1 else 0.0
    return {
        "n": int(arr.size),
        "n_na": n_na,
        "mean": mean,
        "sd": sd,
        "cv": sd / mean if mean else float("nan"),
    }


def _report_diploid(stats: dict | None, settings: dict, console=None) -> bool:
    """Log QA for the diploid estimates. Returns True if they look healthy."""
    if stats is None:
        log(console, "WES QA: diploid output not found.", style="warning")
        return False
    log(
        console,
        f"WES QA: diploid estimates n={stats['n']} NA={stats['n_na']} "
        f"mean={stats['mean']:.3f} sd={stats['sd']:.3f} CV={stats['cv']:.3f}",
        style="info",
    )
    healthy = True
    total = stats["n"] + stats["n_na"]
    if total and stats["n_na"] / total > 0.05:
        log(console, f"WES QA: {stats['n_na']}/{total} samples are NA.", style="warning")
        healthy = False
    if not (stats["cv"] >= settings["min_expected_cv"]):
        log(
            console,
            f"WES QA: diploid CV {stats['cv']:.3f} is below {settings['min_expected_cv']:g}. "
            "KIV-2 copy number varies by tens of percent across people, so near-constant "
            "estimates mean the normalization divided out the signal. Check the "
            "control-bin diagnostics above.",
            style="warning",
        )
        healthy = False
    elif stats["cv"] > settings["max_expected_cv"]:
        log(
            console,
            f"WES QA: diploid CV {stats['cv']:.3f} is above {settings['max_expected_cv']:g}. "
            "KIV-2 diploid copy number has a biological CV near 0.25, so estimates this "
            "dispersed carry more normalization error than signal. The usual cause in exome "
            "data is a denominator averaged over neighbors from more than one capture batch; "
            "see wes.adaptive_neighbors and the neighbor cutoff settings.",
            style="warning",
        )
        healthy = False
    return healthy


# In[5a]: LPA exon-path QA
def summarize_realign_counts(path: Path) -> dict | None:
    """Summary of the realign class counts (None if the file is missing)."""
    path = Path(path)
    if not path.exists():
        return None
    from .utils.realign_lpa import load_realign_counts

    counts = load_realign_counts(path)
    n_error = 0
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) == 2 and parts[1] == "Error":
                n_error += 1
    arr = np.array(list(counts.values()), dtype=float).reshape(-1, 4)
    n = len(arr)
    return {
        "n": n,
        "n_error": n_error,
        "frac_zero_1A": float((arr[:, 3] == 0).mean()) if n else float("nan"),
        "frac_zero_1B": float((arr[:, :3].sum(axis=1) == 0).mean()) if n else float("nan"),
        "median_1A": float(np.median(arr[:, 3])) if n else float("nan"),
        "median_1B": float(np.median(arr[:, :3].sum(axis=1))) if n else float("nan"),
    }


def _report_realign(stats: dict | None, console=None) -> bool:
    """Log QA for the realigned class counts. Returns True if they look usable."""
    if stats is None:
        log(console, "LPA QA: realign counts not found.", style="warning")
        return False
    log(
        console,
        f"LPA QA: realigned {stats['n']} samples ({stats['n_error']} failed); median pairs "
        f"1A={stats['median_1A']:.0f} 1B={stats['median_1B']:.0f}; "
        f"{stats['frac_zero_1A']:.1%} have no 1A pairs, {stats['frac_zero_1B']:.1%} no 1B pairs",
        style="info",
    )
    healthy = True
    total = stats["n"] + stats["n_error"]
    if total and stats["n_error"] / total > 0.05:
        log(
            console,
            f"LPA QA: {stats['n_error']}/{total} samples failed to realign.",
            style="warning",
        )
        healthy = False
    if stats["n"] and (stats["frac_zero_1A"] > 0.5 or stats["frac_zero_1B"] > 0.5):
        log(
            console,
            "LPA QA: most samples have no read pairs for one exon class. The capture kit may not "
            "target these exons, the CRAMs may not hold reads in chr6:160611000-160647000, or "
            "base qualities may fall below lpa_realign.min_base_qual.",
            style="warning",
        )
        healthy = False
    return healthy


def _report_lpa_exon(paths: dict, console=None) -> None:
    """Re-summarize existing exon dipCN outputs (used by ``--check-only``)."""
    from .utils.lpa_exon_dipcn import EXON_CLASSES, summarize_values

    for exon in EXON_CLASSES:
        f = Path(f"{paths['lpa_exon_prefix']}{exon}.dipCN.txt")
        if not f.exists():
            continue
        vals = []
        with open(f) as fh:
            for line in fh:
                parts = line.split()
                if len(parts) < 2 or parts[0] == "ID":
                    continue
                try:
                    vals.append(float(parts[1]))
                except ValueError:
                    vals.append(float("nan"))
        s = summarize_values(vals)
        if s["n"]:
            log(
                console,
                f"LPA QA: exon {exon}: n={s['n']} NA={s['n_na']} mean={s['mean']:.3f} "
                f"sd={s['sd']:.3f} max={s['max']:.3f} n(>3)={s['n_gt3']}",
                style="info",
            )


# In[5b]: Distance-aware diploid estimator (WES only)
def _load_read_counts(path: Path) -> dict[str, float]:
    """``count_reads`` writes a header line then ``ID<TAB>count``; rows whose
    second field will not parse (the header, and ``Error`` rows) are skipped,
    matching ``grid.utils.compute_dipcn``."""
    reads: dict[str, float] = {}
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) < 2:
                continue
            try:
                reads[parts[0]] = float(parts[1])
            except ValueError:
                continue
    return reads


def _iter_neighbors(path: Path):
    """Yield ``(sample_id, scale, ids, scales, dists)`` from the gzipped
    neighbors file. ``find_neighbors.cpp`` writes complete
    ``(id, scale, dist)`` triplets, nearest first."""
    with open_maybe_gz(path) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            try:
                scale = float(parts[1])
            except ValueError:
                continue
            ids, scales, dists = [], [], []
            i = 2
            while i + 2 < len(parts):
                ids.append(parts[i])
                for src, dest in ((parts[i + 1], scales), (parts[i + 2], dists)):
                    try:
                        dest.append(float(src))
                    except ValueError:
                        dest.append(float("nan"))
                i += 3
            yield parts[0], scale, ids, np.array(scales), np.array(dists)


def compute_diploid_genotypes_wes(config: dict, console=None) -> dict | None:
    """
    Diploid copy number with a distance-selected denominator.

    ``grid.utils.compute_dipcn`` averages the ``n_nbr`` nearest neighbors
    whatever their distance. On whole-genome data the cohort is homogeneous
    enough that the 300th neighbor still resembles the sample. Exome cohorts
    are not homogeneous: capture kit and sequencing centre split them into
    batches whose on-target read count at the target differs severalfold, and
    a fixed count large enough to be stable reaches past the sample's own
    batch. The denominator then averages ratios drawn from two populations and
    the estimate is biased by whatever mixture it happened to pick up.

    This estimator keeps neighbors inside a distance cutoff instead::

        cutoff_i = min(rel * d_i0, abs_scale * median_j(d_j0))

    where ``d_i0`` is the sample's nearest-neighbor distance. The first term
    adapts to local density; the second stops a sample with no close match
    from admitting the whole cohort. A sample left with fewer than ``min_nbr``
    neighbors falls back to its ``min_nbr`` nearest and is marked low
    confidence rather than dropped, so coverage is unchanged.

    Writes the same ``ID value`` format as the shared estimator (so
    ``hi_inference`` is unaffected) plus a sibling ``*.qc.tsv`` recording the
    cutoff, the neighbor count used and the low-confidence flag.
    """
    settings = _wes_settings(config)
    paths = _paths(config)
    rel = float(settings["neighbor_rel_cutoff"])
    abs_scale = float(settings["neighbor_abs_cutoff_scale"])
    min_nbr = int(settings["min_nbr"])
    max_nbr = int(settings["max_nbr"])

    for key in ("counts", "neighbors"):
        if not paths[key].exists():
            log(console, f"WES diploid: {paths[key]} not found.", style="danger")
            return None

    reads = _load_read_counts(paths["counts"])
    log(console, f"Loaded raw read counts for {len(reads)} samples", style="info")

    nearest = [
        float(d[0])
        for _, _, _, _, d in _iter_neighbors(paths["neighbors"])
        if len(d) and np.isfinite(d[0])
    ]
    if not nearest:
        log(console, "WES diploid: no usable neighbor distances.", style="danger")
        return None
    abs_cap = abs_scale * float(np.median(nearest))
    log(
        console,
        f"Neighbor cutoff: min({rel:g} x nearest, {abs_cap:.4g}) "
        f"[cohort-median nearest distance {np.median(nearest):.4g}]",
        style="info",
    )

    out_file = paths["diploid"]
    qc_file = out_file.with_suffix(".qc.tsv")
    out_file.parent.mkdir(parents=True, exist_ok=True)

    n_ok = n_na = n_low = 0
    used_counts: list[int] = []
    with open(out_file, "w") as out_f, open(qc_file, "w") as qc_f:
        qc_f.write("sample_id\tdist_nearest\tcutoff\tn_neighbors_used\tlow_confidence\n")
        for sid, scale, nbr_ids, nbr_scales, nbr_dists in _iter_neighbors(paths["neighbors"]):
            ratios = np.full(len(nbr_ids), np.nan)
            for j, (nid, nsc) in enumerate(zip(nbr_ids, nbr_scales)):
                if nid in reads and np.isfinite(nsc) and nsc > 0:
                    ratios[j] = reads[nid] / nsc
            finite = np.isfinite(ratios) & np.isfinite(nbr_dists)

            d0 = float(nbr_dists[0]) if len(nbr_dists) and np.isfinite(nbr_dists[0]) else np.nan
            cutoff = min(rel * d0, abs_cap) if np.isfinite(d0) else abs_cap
            keep = np.flatnonzero(finite & (nbr_dists <= cutoff))
            low = keep.size < min_nbr
            if low:  # too sparse here: fall back to the nearest min_nbr, flag it
                keep = np.flatnonzero(finite)[:min_nbr]
            keep = keep[:max_nbr]

            if keep.size and scale > 0 and sid in reads:
                denom = float(ratios[keep].mean())
                if denom > 0:
                    out_f.write(f"{sid} {(reads[sid] / scale) / denom}\n")
                    n_ok += 1
                    used_counts.append(int(keep.size))
                    n_low += int(low)
                else:
                    out_f.write(f"{sid} NA\n")
                    n_na += 1
            else:
                out_f.write(f"{sid} NA\n")
                n_na += 1
            qc_f.write(f"{sid}\t{d0:.6g}\t{cutoff:.6g}\t{keep.size}\t{int(low)}\n")

    counts = np.array(used_counts) if used_counts else np.array([0])
    stats = {
        "n": n_ok,
        "n_na": n_na,
        "n_low_confidence": n_low,
        "abs_cap": abs_cap,
        "neighbors_used_median": float(np.median(counts)),
        "neighbors_used_p5": float(np.percentile(counts, 5)),
        "neighbors_used_p95": float(np.percentile(counts, 95)),
    }
    log(
        console,
        f"Neighbors used per sample: p5={stats['neighbors_used_p5']:.0f} "
        f"median={stats['neighbors_used_median']:.0f} p95={stats['neighbors_used_p95']:.0f}; "
        f"{n_low} samples fell back to the {min_nbr} nearest (low confidence)",
        style="info",
    )
    log(console, f"Saved {n_ok} samples ({n_na} NA) → {out_file}", style="success")
    log(console, f"Per-sample neighbor QC → {qc_file}", style="info")
    return stats


# In[6]: Step helpers
def _discard(path: Path) -> None:
    Path(path).unlink(missing_ok=True)


def _require(path: Path, step: str) -> None:
    if not Path(path).exists():
        raise RuntimeError(
            f"WES step '{step}' did not produce {path}. See the messages above for the cause."
        )


def _read_normalized_header(path: Path) -> tuple[int, int]:
    """(n_samples, n_variable_bins) from the first line of the normalized file."""
    with open_maybe_gz(path) as f:
        first = f.readline().split("\t", 2)
    return int(first[0]), int(first[1])


def _load_config(config, console):
    if not config:
        raise ValueError("Config file is required for running the WES pipeline.")
    with open(config, "r") as f:
        return yaml.safe_load(f)


def _prepare_config(cfg: dict) -> dict:
    """Copy of the config with the WES wiring made explicit."""
    cfg = copy.deepcopy(cfg)
    cfg.setdefault("output_file_type", "txt")
    mosdepth = cfg.setdefault("mosdepth", {})
    mosdepth.setdefault("output_file_prefix", "mosdepth_results")
    mosdepth.setdefault("normalize", {})
    mosdepth.setdefault("neighbors", {})
    # grid.utils.count_reads has no default prefix (it would write "None.txt").
    if isinstance(cfg.get("count_reads"), dict):
        cfg["count_reads"].setdefault("output_file_prefix", "read_counts")
    mosdepth["gc_normalize"] = {"run": False}
    return cfg


# In[7]: WES Pipeline
def run_wes_pipeline(console=False, config=None, check_only: bool = False, **args):
    """
    Run the exome pipeline.

    Args:
        console: rich console (or falsy for plain print).
        config: path to the YAML config (same schema as the WGS config plus an
            optional ``wes:`` section, see ``WES_DEFAULTS``).
        check_only: do not run any compute step. Only run the control-bin
            diagnostics and the diploid QA on existing outputs.
    """
    raw = _load_config(config, console)
    if ((raw.get("mosdepth") or {}).get("gc_normalize") or {}).get("run"):
        log(console, "mosdepth.gc_normalize is ignored by the WES pipeline.", style="warning")

    cfg = _prepare_config(raw)
    settings = _wes_settings(cfg)
    paths = _paths(cfg)
    strict = bool(settings["strict"])

    # ── Check-only mode ───────────────────────────────────────────────────
    if check_only:
        diagnose_control_bins(cfg, console)
        _report_diploid(summarize_diploid(paths["diploid"]), settings, console)
        if paths["lpa_counts"].exists():
            _report_realign(summarize_realign_counts(paths["lpa_counts"]), console)
            _report_lpa_exon(paths, console)
        return

    paths["output_dir"].mkdir(parents=True, exist_ok=True)

    # ── Step 1/2: index ───────────────────────────────────────────────────
    index_cfg = cfg.get("index") or {}
    if index_cfg.get("run") is False:
        from .utils.utils import check_index

        check_index(cfg, console)
    elif index_cfg.get("run") is True:
        from .utils.utils import create_index

        create_index(cfg, console)

    # ── Step 3: read counts ───────────────────────────────────────────────
    if (cfg.get("count_reads") or {}).get("run") is True:
        from .utils.count_reads import count_reads

        count_reads(cfg, console)
        _require(paths["counts"], "count_reads")

    # ── Step 4: mosdepth ──────────────────────────────────────────────────
    if cfg["mosdepth"].get("run") is True:
        from .utils.mosdepth import compute_mosdepth

        compute_mosdepth(cfg, console)
        _require(paths["mosdepth_gz"], "mosdepth")

    # ── Step 5: control-bin diagnostics + normalization ───────────────────
    norm_cfg = cfg["mosdepth"]["normalize"]
    neighbors_n = int(cfg["mosdepth"]["neighbors"].get("num_neighbors", 500))
    n_nbr = int((cfg.get("compute_diploid_genotypes") or {}).get("n_nbr", 300))
    if neighbors_n < int(settings["min_neighbors"]):
        log(
            console,
            f"neighbors.num_neighbors={neighbors_n} leaves fewer candidates than the "
            f"estimator's min_nbr={settings['min_nbr']} floor. Use >= "
            f"{settings['min_neighbors']}.",
            style="warning",
        )
    if not settings["adaptive_neighbors"] and n_nbr > 100:
        log(
            console,
            f"compute_diploid_genotypes.n_nbr={n_nbr} with a fixed-count denominator. Exome "
            "cohorts separate into capture batches that differ severalfold in on-target read "
            "count, so a large fixed n_nbr reaches past the sample's own batch and biases the "
            "denominator toward a mixture of batches. Prefer wes.adaptive_neighbors: True, or "
            "n_nbr <= 50.",
            style="warning",
        )

    if norm_cfg.get("run") is True:
        if settings["exclude_target_from_normalization"]:
            mask = build_wes_mask(cfg, paths["wes_mask"], int(settings["mask_padding_bp"]))
            norm_cfg["repeat_mask_file"] = str(mask)
            log(console, f"WES mask (target window + repeat mask): {mask}", style="info")

        if settings["diagnostics"]:
            stats = diagnose_control_bins(cfg, console)
            if stats is not None and stats["control_bins"] < int(settings["min_control_bins"]):
                msg = (
                    f"Only {stats['control_bins']} control bins outside the target survive "
                    f"min_depth/max_depth (need >= {settings['min_control_bins']}). Exome depth "
                    "scaling and neighbor matching need reads from outside the target "
                    "window: include control regions in the CRAMs (see "
                    "examples/wes/01-prep-data-wes.sh) and/or adjust normalize.min_depth / "
                    "max_depth using the depth histogram above."
                )
                if strict:
                    raise RuntimeError(msg)
                log(console, msg, style="warning")

        _discard(paths["normalized"])
        from .utils.normalize_mosdepth import normalize_mosdepth

        normalize_mosdepth(cfg, console)
        _require(paths["normalized"], "normalize_mosdepth")
        n_samples, n_variable = _read_normalized_header(paths["normalized"])
        log(
            console, f"Normalized {n_samples} samples over {n_variable} variable bins", style="info"
        )
        if n_variable < int(settings["min_variable_bins"]):
            msg = (
                f"Only {n_variable} high-variance bins remain for the neighbor search "
                f"(need >= {settings['min_variable_bins']})."
            )
            if strict:
                raise RuntimeError(msg)
            log(console, msg, style="warning")

    # ── Step 6: neighbors ─────────────────────────────────────────────────
    if cfg["mosdepth"]["neighbors"].get("run") is True:
        _discard(paths["neighbors"])
        from .utils.find_neighbors import find_neighbors

        find_neighbors(cfg, console)
        _require(paths["neighbors"], "find_neighbors")

    # ── Step 6b: LPA exon 1A / 1B path (Mukamel genotyping_opt/LPA) ───────
    if (cfg.get("lpa_realign") or {}).get("run") is True:
        _discard(paths["lpa_counts"])
        from .utils.realign_lpa import realign_lpa

        realign_lpa(cfg, console)
        _require(paths["lpa_counts"], "lpa_realign")
        _report_realign(summarize_realign_counts(paths["lpa_counts"]), console)

    if (cfg.get("lpa_exon_dipcn") or {}).get("run") is True:
        exon_files = [Path(f"{paths['lpa_exon_prefix']}{e}.dipCN.txt") for e in ("1A", "1B")]
        for f in exon_files:
            _discard(f)
        from .utils.lpa_exon_dipcn import compute_lpa_exon_dipcn

        compute_lpa_exon_dipcn(cfg, console)
        for f in exon_files:
            _require(f, "lpa_exon_dipcn")

    if (cfg.get("lpa_combine_exon1") or {}).get("run") is True:
        _discard(paths["lpa_combined"])
        from .utils.lpa_exon_dipcn import combine_exon1

        combine_exon1(cfg, console)
        _require(paths["lpa_combined"], "lpa_combine_exon1")

    # ── Step 7: diploid ───────────────────────────────────────────────────
    if (cfg.get("compute_diploid_genotypes") or {}).get("run") is True:
        _discard(paths["diploid"])
        if settings["adaptive_neighbors"]:
            compute_diploid_genotypes_wes(cfg, console)
        else:
            from .utils.compute_dipcn import compute_diploid_genotypes

            compute_diploid_genotypes(cfg, console)
        _require(paths["diploid"], "compute_diploid_genotypes")
        healthy = _report_diploid(summarize_diploid(paths["diploid"]), settings, console)
        if not healthy and strict:
            log(
                console,
                "Diploid estimates failed QA; skipping haploid inference. Set wes.strict: false "
                "to continue anyway.",
                style="danger",
            )
            raise RuntimeError("WES diploid QA failed")

    # ── Step 8: haploid ───────────────────────────────────────────────────
    if (cfg.get("compute_haploid_genotypes") or {}).get("run") is True:
        _discard(paths["haploid"])
        from .utils.hi_inference import hi_inference

        hi_inference(cfg, console)
        _require(paths["haploid"], "hi_inference")
