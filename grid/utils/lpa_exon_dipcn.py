# In[0]: Imports
"""
Neighbor-normalized diploid copy number per LPA exon class, and the combined
exon 1A + exon 1B KIV-2 estimate.

Ports of Mukamel et al. 2021 ``genotyping_opt/LPA/run_compute_dipCN.sh`` and a
diploid version of ``combine_exon1_subtypes.sh``.

For each exon class the reads from ``realign_lpa`` are normalized exactly like
the generic dipCN::

    dipCN_i = (reads_i / scale_i) / mean_j( reads_j / scale_j )   over the first n_nbr neighbors

Exon classes (columns of the realign counts: 1B_KIV3, 1B_KIV2, 1B_tied, 1A):

    1A          = 1A
    1B          = 1B_KIV3 + 1B_KIV2 + 1B_tied
    1B_KIV3     = 1B_KIV3
    1B_notKIV3  = 1B_KIV2 + 1B_tied

Combination. Mukamel's ``combine_exon1_subtypes.sh`` works per haplotype on phased,
imputed counts::

    hapKIV2 = 34.9 * 0.5 * (1A + 1A1 + 1A2) + 5.2 * 1B - 1

with 1A1 + 1A2 = 1A, so 0.5 * (1A + 1A1 + 1A2) = 1A. Summing the two haplotypes
gives the diploid form used here::

    dipKIV2 = 34.9 * dip1A + 5.2 * dip1B - 2

The coefficients were fit on UK Biobank data; they are configurable.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .realign_lpa import load_realign_counts
from .utils import log, open_maybe_gz

# In[1]: Constants
EXON_CLASSES = ("1B_KIV3", "1B_notKIV3", "1B", "1A")
COEF_1A = 34.9
COEF_1B = 5.2
OFFSET = 2.0  # 2 x the per-haplotype "-1"


def _exon_reads(counts: tuple[int, int, int, int]) -> tuple[float, float, float, float]:
    """Counts (1B_KIV3, 1B_KIV2, 1B_tied, 1A) → reads for each of ``EXON_CLASSES``."""
    k3, k2, tied, a = counts
    return (float(k3), float(k2 + tied), float(k3 + k2 + tied), float(a))


# In[2]: dipCN for all exon classes in one pass over the neighbors file
def normalize_exon_counts(
    counts: dict[str, tuple[int, int, int, int]],
    neighbors_file,
    n_nbr: int = 200,
) -> dict[str, dict[str, float]]:
    """
    Compute dipCN for every exon class.

    Matches the awk in ``run_compute_dipCN.sh``: only the first ``n_nbr`` neighbor
    slots are used (a neighbor with no counts or scale <= 0 is skipped, not
    replaced); samples with no counts are not written; a sample is ``nan`` when no
    neighbor is usable, its scale is <= 0, or the neighbor mean is <= 0.

    Returns:
        ``{exon_class: {sample_id: dipCN}}`` in neighbors-file order.
    """
    reads = {sid: _exon_reads(c) for sid, c in counts.items()}
    result: dict[str, dict[str, float]] = {e: {} for e in EXON_CLASSES}

    with open_maybe_gz(neighbors_file) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            sid = parts[0]
            if sid not in reads:
                continue
            try:
                scale = float(parts[1])
            except ValueError:
                continue

            total = np.zeros(4)
            n = 0
            i = 2
            for _ in range(n_nbr):
                if i + 1 >= len(parts):
                    break
                nid = parts[i]
                try:
                    nscale = float(parts[i + 1])
                except ValueError:
                    nscale = 0.0
                if nid in reads and nscale > 0:
                    total += np.array(reads[nid]) / nscale
                    n += 1
                i += 3

            for k, exon in enumerate(EXON_CLASSES):
                mean = total[k] / n if n else 0.0
                if n > 0 and scale > 0 and mean > 0:
                    result[exon][sid] = reads[sid][k] / scale / mean
                else:
                    result[exon][sid] = float("nan")
    return result


# In[3]: Summary statistics
def summarize_values(values) -> dict:
    """n / NA / mean / sd / min / max / number above 3 (same fields as the sbatch summary)."""
    arr = np.array(list(values), dtype=float)
    finite = arr[np.isfinite(arr)]
    out = {"n": int(finite.size), "n_na": int(arr.size - finite.size)}
    if finite.size:
        out.update(
            mean=float(finite.mean()),
            sd=float(finite.std()),
            min=float(finite.min()),
            max=float(finite.max()),
            n_gt3=int((finite > 3).sum()),
        )
    else:
        out.update(mean=float("nan"), sd=float("nan"), min=float("nan"), max=float("nan"), n_gt3=0)
    return out


def _fmt(v: float) -> str:
    return "NA" if not np.isfinite(v) else f"{v:.10g}"


# In[4]: Step 3 — exon dipCN files
def compute_lpa_exon_dipcn(config: dict, console=None) -> dict | None:
    """
    Write ``<output_dir>/<prefix><exon>.dipCN.txt`` (``ID dipCN``, space separated,
    ``NA`` for failed samples) for each exon class and return their summaries.
    """
    try:
        output_dir = Path(config.get("output_dir", "."))
        file_type = config.get("output_file_type", "txt")
        realign = config.get("lpa_realign") or {}
        step = config.get("lpa_exon_dipcn") or {}
        counts_file = (
            output_dir / f"{realign.get('output_file_prefix', 'lpa_realign_counts')}.{file_type}"
        )
        prefix = step.get("output_file_prefix", "LPA.exon")
        n_nbr = int(step.get("n_nbr", 200))

        nbrs = (config.get("mosdepth") or {}).get("neighbors") or {}
        zmax = float(nbrs.get("zmax", 2.0))
        neighbors_file = (
            output_dir
            / f"{nbrs.get('output_file_prefix', 'ID_scale_neighbors')}.zMax{zmax:g}.txt.gz"
        )
    except Exception as e:  # noqa: BLE001
        log(console, f"Config error: {e}", style="danger")
        return None

    for p in (counts_file, neighbors_file):
        if not p.exists():
            log(console, f"LPA exon dipCN: input not found: {p}", style="danger")
            return None

    counts = load_realign_counts(counts_file)
    log(console, f"Loaded realign counts for {len(counts)} samples", style="info")
    log(
        console,
        f"Computing exon dipCN with {n_nbr} neighbors from {neighbors_file.name}",
        style="info",
    )

    dipcn = normalize_exon_counts(counts, neighbors_file, n_nbr)

    summaries = {}
    for exon in EXON_CLASSES:
        out = output_dir / f"{prefix}{exon}.dipCN.txt"
        with open(out, "w") as f:
            f.write("ID dipCN\n")
            for sid, v in dipcn[exon].items():
                f.write(f"{sid} {_fmt(v)}\n")
        s = summarize_values(dipcn[exon].values())
        summaries[exon] = s
        if s["n"]:
            log(
                console,
                f"  exon {exon}: n={s['n']} NA={s['n_na']} mean={s['mean']:.3f} sd={s['sd']:.3f} "
                f"min={s['min']:.3f} max={s['max']:.3f} n(>3)={s['n_gt3']} → {out.name}",
                style="info",
            )
        else:
            log(console, f"  exon {exon}: no valid samples → {out.name}", style="warning")
    log(console, f"Saved exon dipCN files to {output_dir}", style="success")
    return summaries


# In[5]: Step 4 — combine exon 1A and 1B
def combine_exon1(config: dict, console=None) -> dict | None:
    """
    Join the exon 1A and exon 1B dipCN files and write
    ``<output_dir>/<prefix>.txt`` with columns ``ID dip1A dip1B dipKIV2``.
    """
    try:
        output_dir = Path(config.get("output_dir", "."))
        dip = config.get("lpa_exon_dipcn") or {}
        step = config.get("lpa_combine_exon1") or {}
        prefix_in = dip.get("output_file_prefix", "LPA.exon")
        f1a = output_dir / f"{prefix_in}1A.dipCN.txt"
        f1b = output_dir / f"{prefix_in}1B.dipCN.txt"
        out = output_dir / f"{step.get('output_file_prefix', 'LPA.diploid_KIV2')}.txt"
        c1a = float(step.get("coef_1a", COEF_1A))
        c1b = float(step.get("coef_1b", COEF_1B))
        offset = float(step.get("offset", OFFSET))
    except Exception as e:  # noqa: BLE001
        log(console, f"Config error: {e}", style="danger")
        return None

    for p in (f1a, f1b):
        if not p.exists():
            log(console, f"combine_exon1: input not found: {p}", style="danger")
            return None

    def read(path: Path) -> dict[str, float]:
        d: dict[str, float] = {}
        with open(path) as f:
            for line in f:
                parts = line.split()
                if len(parts) < 2 or parts[0] == "ID":
                    continue
                try:
                    d[parts[0]] = float(parts[1])
                except ValueError:
                    d[parts[0]] = float("nan")
        return d

    d1a, d1b = read(f1a), read(f1b)
    values = []
    with open(out, "w") as f:
        f.write("ID dip1A dip1B dipKIV2\n")
        for sid, a in d1a.items():
            b = d1b.get(sid, float("nan"))
            kiv2 = c1a * a + c1b * b - offset if np.isfinite(a) and np.isfinite(b) else float("nan")
            values.append(kiv2)
            f.write(f"{sid} {_fmt(a)} {_fmt(b)} {_fmt(kiv2)}\n")

    s = summarize_values(values)
    if s["n"]:
        log(
            console,
            f"  dipKIV2 = {c1a:g}*dip1A + {c1b:g}*dip1B - {offset:g}: n={s['n']} NA={s['n_na']} "
            f"mean={s['mean']:.2f} sd={s['sd']:.2f} min={s['min']:.2f} max={s['max']:.2f}",
            style="info",
        )
    log(console, f"Saved combined LPA diploid KIV-2 estimates → {out}", style="success")
    return s
