#!/bin/bash
#SBATCH --job-name=grid_run_wes
#SBATCH --output=slurm/%x.out
#SBATCH --error=slurm/%x.err
#SBATCH --time=4-00:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G

# Stage 3 of 3 (EXOME) — generate config.yaml and run `grid wes`.
# Submit after 01-prep-data.sh (and, if you want haploid CN, 02-run-ibs.sh)
# have both completed.

set -euo pipefail

module load anaconda mosdepth samtools

WORK_DIR="$(pwd)"
CRAM_DIR="$WORK_DIR/crams"
LOG_DIR="$WORK_DIR/logs"
DATA_DIR="$WORK_DIR/data"
OUTPUT_DIR="$WORK_DIR/output"
MOSDEPTH_WORK="$WORK_DIR/mosdepth_work"
mkdir -p "$OUTPUT_DIR" "$MOSDEPTH_WORK" "$LOG_DIR" "$WORK_DIR/slurm"

THREADS="${SLURM_CPUS_PER_TASK:-$(nproc)}"

timestamp() { date '+%Y-%m-%d %H:%M:%S'; }
log() { echo "[$(timestamp)] $*" | tee -a "$LOG_DIR/pipeline.log"; }

# --- Load locus coordinates written by 01-prep-data.sh ---
VARS_FILE="$DATA_DIR/pipeline_vars.sh"
if [[ ! -f "$VARS_FILE" ]]; then
    echo "ERROR: $VARS_FILE not found — run 01-prep-data.sh first."
    exit 1
fi
source "$VARS_FILE"

REF_FA="$DATA_DIR/GRCh38_no_alt.fa"
REPEAT_MASK="$DATA_DIR/repeat_mask.bed"
GRID_SAMPLES_FILE="$DATA_DIR/grid_samples.txt"
NORM_REGIONS_FILE="$OUTPUT_DIR/norm_regions.gc.tsv"

for f in "$REF_FA" "$GRID_SAMPLES_FILE"; do
    if [[ ! -f "$f" ]]; then
        echo "ERROR: expected input $f not found — run 01-prep-data.sh first."
        exit 1
    fi
done

module load anaconda
eval "$(micromamba shell hook --shell bash)"
micromamba activate grid-env

if ! command -v grid &>/dev/null; then
    echo "ERROR: 'grid' command not found after activating grid-test."
    echo "Check that 'pip install -e .' completed successfully in that env."
    exit 1
fi

# Compile the C++ helpers (normalize_mosdepth, find_neighbors) for this cluster.
# Needs g++ + zlib: `module load gcc` here if your cluster does not provide one by default.
grid build || { echo "ERROR: could not build GRiD C++ helpers (need g++ and zlib)."; exit 1; }

# --- Check for IBS output from stage 2 (optional — diploid-only if absent) ---
IBS_OUTPUT="$DATA_DIR/ibs_neighbors_chr${CHR}.tsv.gz"
HAPLOID_RUN="False"
if [[ -f "$IBS_OUTPUT" ]]; then
    log "IBS neighbors file found: $IBS_OUTPUT"
    log "Haploid CN estimation will run."
    HAPLOID_RUN="True"
else
    log "IBS neighbors file not found at $IBS_OUTPUT."
    log "Run 02-run-ibs.sh first if you want haploid CN estimation."
    log "Proceeding with diploid-only for this run."
fi

# Exome: use the real repeat mask. The control regions streamed in stage 1 supply
# the depth-scale / neighbor bins, and `grid wes` adds the LPA window to the mask
# itself so the target can never feed its own normalization. (The WGS example
# uses an empty mask instead because it relies on the single-copy flanks inside
# the LPA window — those do not exist in exome data.)

CONFIG="$WORK_DIR/config.yaml"

cat > "$CONFIG" << YAML
# Auto-generated GRiD config — 1000 Genomes LPA KIV-2 exome example
samples_file: "$GRID_SAMPLES_FILE"
directory_loc: "$CRAM_DIR"
reference_genome: "$REF_FA"
output_dir: "$OUTPUT_DIR"
threads: $THREADS
file_type: "cram"
chrom: "chr${CHR}"
start_bp: $START
end_bp: $END
output_file_type: "txt"

index:
  run: True
  output_file_prefix: "index_file_results"

count_reads:
  run: True
  output_file_prefix: "read_counts"
  min_mapq: 1
  flags:
    - 83    # proper pair, read reverse strand
    - 147   # proper pair, mate reverse strand
    - 81    # read reverse strand
    - 145   # mate reverse strand

mosdepth:
  run: True
  output_file_prefix: "mosdepth_results"
  bin_size: 1000
  mode: "fast"
  region_name: "LPA"
  work_dir: "$MOSDEPTH_WORK"
  # Keep intermediate files; gc_normalize (phase 2) reads .regions.bed.gz.
  remove_intermediate: False

  normalize:
    run: True
    # Exome 1 kb bins: a captured exon fills only part of a bin, so cohort-mean bin
    # depth is far below the capture depth. Tune with the depth histogram printed by
    #   grid wes config.yaml --check-only
    min_depth: 5
    max_depth: 100
    top_frac: 0.9
    output_file_prefix: "mosdepth_normalized"
    repeat_mask_file: "$REPEAT_MASK"

  neighbors:
    run: True
    output_file_prefix: "neighbors"
    # Each neighbor adds noise to the diploid estimate; use hundreds, not 5.
    num_neighbors: 300
    zmax: 2.0
    sigma2_max: 1000

  gc_normalize:
    run: False

compute_diploid_genotypes:
  run: True
  output_file_prefix: "diploid_genotypes"
  n_nbr: 300

compute_haploid_genotypes:
  run: $HAPLOID_RUN
  output_file_prefix: "haploid_genotypes"
  ibs_output: "$IBS_OUTPUT"
  min_neighbors: 1
  max_neighbors: 10
  n_iters: 20
  method: "ibs"

# LPA exon 1A / 1B path (Mukamel genotyping_opt/LPA), exome only. Realigns read pairs at
# the 7 hg38 KIV repeat copies, neighbor-normalizes exon 1A and 1B separately and combines
# them:  dipKIV2 = coef_1a * dip1A + coef_1b * dip1B - offset.
# Outputs: lpa_realign_counts.txt, LPA.exon{1A,1B,1B_KIV3,1B_notKIV3}.dipCN.txt, LPA.diploid_KIV2.txt
lpa_realign:
  run: True
  output_file_prefix: "lpa_realign_counts"
  # Mukamel's base-quality rule (tuned to UK Biobank): bases below this Phred are ignored,
  # bases at full_weight_quals count fully, all others count half.
  min_base_qual: 25
  full_weight_quals: [25, 37]

lpa_exon_dipcn:
  run: True
  output_file_prefix: "LPA.exon"
  # Mukamel used 200 with ~50,000 samples; try smaller values for ~4,000 (e.g. 50).
  n_nbr: 200

lpa_combine_exon1:
  run: True
  output_file_prefix: "LPA.diploid_KIV2"
  # Fit on UK Biobank; compare dip1A / dip1B against your truth set separately.
  coef_1a: 34.9
  coef_1b: 5.2
  offset: 2.0

# Exome guard rails (all optional; values shown are the defaults)
wes:
  exclude_target_from_normalization: True
  mask_padding_bp: 1000
  min_control_bins: 300
  strict: True
YAML

log "Running GRiD pipeline"
grid wes "$CONFIG"
log "Pipeline complete."