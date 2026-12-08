# GRiD — Genomic Repeat inference from Depth

[![Python](https://img.shields.io/badge/python-3.8%2B-blue?logo=python&logoColor=white)](https://www.python.org/)
[![Code style: black](https://img.shields.io/badge/code%20style-black-000000.svg)](https://github.com/psf/black)
[![pytest](https://img.shields.io/badge/tested%20with-pytest-0A9EDC?logo=pytest&logoColor=white)](https://docs.pytest.org/)
[![Coverage](https://codecov.io/gh/caterer-z-t/GRiD/branch/main/graph/badge.svg)](https://codecov.io/gh/caterer-z-t/GRiD)
[![DOI](https://joss.theoj.org/papers/placeholder/status.svg)](https://joss.theoj.org)
[![GitHub issues](https://img.shields.io/github/issues/caterer-z-t/GRiD)](https://github.com/caterer-z-t/GRiD/issues)
[![GitHub stars](https://img.shields.io/github/stars/caterer-z-t/GRiD?style=social)](https://github.com/caterer-z-t/GRiD/stargazers)
[![Visits](https://visitor-badge.laobi.icu/badge?page_id=caterer-z-t.GRiD)](https://github.com/caterer-z-t/GRiD)

**GRiD** is a Python pipeline for haplotype-resolved VNTR copy number estimation from short-read whole-genome sequencing data. It was developed for and validated on the KIV-2 VNTR in the *LPA* gene, but the core depth-normalization framework is applicable to any large VNTR locus.

The *LPA* KIV-2 repeat is one of the largest and most structurally complex VNTRs in the human genome (spanning up to 200 kb) making standard STR and CNV tools inadequate. GRiD addresses this by combining read-depth normalization, ancestry-matched nearest-neighbor estimation, and IBD-based haplotype inference into a single, configurable pipeline.

---

## Installation

**Requirements:** Python ≥ 3.8, [`mosdepth`](https://github.com/brentp/mosdepth) on your `PATH`, and — for the two C++ helpers — a **C++14 compiler and zlib**.

### 1. Create the environment and install GRiD

```bash
git clone https://github.com/caterer-z-t/GRiD.git
cd GRiD

conda env create -f env.yaml -n grid-env   # includes mosdepth, a C++ compiler and zlib
conda activate grid-env

pip install -e .
```

### 2. Build the C++ helpers (required, once per machine)

GRiD's `normalize_mosdepth` and `find_neighbors` steps are C++ programs. **`pip install` does not build them, and no prebuilt binaries are shipped** (a binary compiled on one cluster usually fails on another). Compile them on the machine where you will run GRiD:

```bash
grid build
```

Run this on a login node *before* submitting jobs. It is safe to re-run. If you skip it, GRiD builds the helpers automatically the first time a pipeline reaches them, but doing it up front gives a clear error if something is missing and avoids many parallel jobs compiling at once.

**No compiler?** If `grid build` reports that no C++ compiler or `zlib.h` was found:

| Where | Fix |
|---|---|
| Inside the conda env | `conda install -c conda-forge cxx-compiler zlib` (already in `env.yaml`) |
| HPC cluster | `module load gcc` (then re-run `grid build`) |
| Ubuntu / Debian | `sudo apt install g++ zlib1g-dev` |
| macOS | `xcode-select --install` |

Equivalent manual build: `make -C grid/utils`.

**Advanced:** set `GRID_NORMALIZE_MOSDEPTH_BIN` / `GRID_FIND_NEIGHBORS_BIN` to use your own binaries, or `GRID_BIN_DIR` to choose where built binaries are stored (default: `grid/utils/`, falling back to `~/.cache/grid/bin` if that is read-only).

---

## Quick Start

GRiD is driven by a single YAML configuration file. Copy and edit the example config:

```bash
cp grid/example_config.yaml my_config.yaml
# edit my_config.yaml with your file paths and parameters
```

Run the full WGS pipeline:

```bash
grid wgs my_config.yaml
```

Run the whole-exome (WES) pipeline instead:

```bash
grid wes my_config.yaml
grid wes my_config.yaml --check-only   # diagnose existing outputs without recomputing
```

`grid wes` uses the same steps but masks the target window out of the depth-scale and neighbor bins, requires control bins from outside the target (exome capture bins on other chromosomes), checks that every step wrote its output, and QA-checks the diploid estimates before haplotype inference. It also runs Mukamel et al.'s LPA exon path, which gives a more specific diploid KIV-2 estimate than the generic window count: `lpa_realign` realigns read pairs at the 7 hg38 KIV repeat copies to separate exon 1A from exon 1B reads (a Python port of `realign.cpp`; it needs a GRCh38 `reference_genome`), `lpa_exon_dipcn` neighbor-normalizes each exon class, and `lpa_combine_exon1` writes `LPA.diploid_KIV2.txt` (`ID dip1A dip1B dipKIV2`, with `dipKIV2 = 34.9*dip1A + 5.2*dip1B - 2`). Each step has its own `run:` flag (see `grid/example_config.yaml`); the 34.9 / 5.2 weights and the base-quality thresholds were fit on UK Biobank and are configurable. An optional `wes:` section tunes the guard rails; see [`examples/wes/`](https://github.com/caterer-z-t/GRiD/tree/main/examples/wes) for the 1000 Genomes exome scripts.

See [`grid/example_config.yaml`](https://github.com/caterer-z-t/GRiD/tree/main/grid/example_config.yaml) for a fully annotated configuration reference.

---

## Pipeline

GRiD runs seven sequential steps, each controlled by a `run: True/False` flag in the config:

| Step | Module | Description | Locus-specific? |
|------|--------|-------------|-----------------|
| 1 | `ensure_crai` | Verify or create CRAM index files | No |
| 2 | `count_reads` | Count properly paired reads in the target VNTR region | No |
| 3 | `mosdepth` | Compute binned read depth across the genome | No |
| 4 | `normalize_mosdepth` | Normalize coverage within and across individuals | No |
| 5 | `find_neighbors` | Identify read depth-matched nearest neighbors | No |
| 6 | `compute_dipcn` | Estimate diploid copy number via neighbor normalization | No |
| 7 | `hi_inference` | Infer haplotype-specific copy numbers via IBS or IBD phasing | No* |

\* Step 7 requires a pre-computed haplotype neighbors file. Two sources are supported:
- **IBS** — from `computeIBSpbwt` (Hujoel et al. 2026 [Nature](https://doi.org/10.1038/s41586-025-09886-z))
- **IBD** — from [iLASH](https://github.com/roohy/iLASH)

Five phasing algorithms are available (`iterative`, `graph_prop`, `graph_prop_weighted`, `oneshot`, `rank_based`). See the [IBS/IBD page](https://caterer-z-t.github.io/GRiD/ibs_ibd.html) for how to generate the neighbors file and the [Algorithms page](https://caterer-z-t.github.io/GRiD/algorithms.html) for full method details.

---

## Configuration

All parameters are set in a YAML file. Top-level fields define global settings; each step has its own section with a `run` flag and step-specific options.

<div style="padding:10px; border-left:4px solid #FF7800;">
<strong>Note:</strong> Each step is controlled by a <code>run: True/False</code> flag. Setting a step to <code>False</code> skips it entirely — and because the pipeline is sequential, any downstream step that depends on its output will also fail to run correctly. Enable steps in order and ensure all prerequisite steps have been run at least once before skipping them.
</div>

```yaml
samples_file: "path/to/sample_ids.txt"
directory_loc: "path/to/crams/"
reference_genome: "path/to/hg38.fa"
output_dir: "path/to/output/"
threads: 8
file_type: "cram"
chrom: "chr6"
start_bp: 160605062
end_bp: 160647661

mosdepth:
  run: True
  bin_size: 1000
  ...

# IBS-based haplotype inference (original method)
compute_haploid_genotypes:
  run: True
  method: "ibs"
  phasing_method: "iterative"
  ibs_output: "path/to/ibs_neighbors_chr6.tsv.gz"
  min_neighbors: 1
  max_neighbors: 10
  n_iters: 20

# IBD-based haplotype inference (recommended)
compute_haploid_genotypes:
  run: True
  method: "ibd"
  phasing_method: "graph_prop"
  ibd_output: "path/to/output.match"
  alpha: 0.7
  n_iters: 20
  max_neighbors: 20
  min_length: 2.0
  min_match: 0.95
```

See [`grid/example_config.yaml`](https://github.com/caterer-z-t/GRiD/tree/main/grid/example_config.yaml) for all available options and their defaults.

For a full breakdown of every parameter, how to obtain required input files, and configuration tips see the [Getting Started page](https://caterer-z-t.github.io/GRiD/getting_started.html).

---

## HPC Usage

For large cohorts on SLURM-based clusters, see [`examples/1000G_example.sh`](https://caterer-z-t.github.io/GRiD/examples/1000G_example.html) for an example submission script used on the 1000 Genomes Project on the University of North Carolina's Longleaf computing cluster.

---

## Citation

If you use GRiD, please cite:

```bibtex
@software{caterer2026,
    author  = {Caterer, Zachary, Lin Meng, An Qiang, Lange Ethan, Gignoux Christopher, Graff Mariaelisa, Avery Christy, Stanislawski Maggie},
    title   = {GRiD: Genomic Repeat Inference from Depth},
    year    = {2026},
    url     = {https://github.com/caterer-z-t/GRiD},
    version = {1.0.0}
}
```

GRiD builds on methods from:
- Mukamel et al. (2021) [doi:10.1126/science.abg8289](https://doi.org/10.1126/science.abg8289)
- Hujoel et al. (2026) [doi:10.1038/s41586-025-09886-z](https://doi.org/10.1038/s41586-025-09886-z)

---

## License

Released under the [MIT License](https://github.com/caterer-z-t/GRiD/blob/main/LICENSE).

## Support

- [Issues](https://github.com/caterer-z-t/GRiD/issues)
- [Discussions](https://github.com/caterer-z-t/GRiD/discussions)
- [Contributing](https://caterer-z-t.github.io/GRiD/contributing.html)
- [Code of Conduct](https://caterer-z-t.github.io/GRiD/code_of_conduct.html)