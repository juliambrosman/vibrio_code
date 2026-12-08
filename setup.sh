#!/usr/bin/env bash
# One-time setup: pull Singularity images and download the Bakta database.
# Run on a LOGIN node (or any node with internet access) from the project folder:
#     bash setup.sh            # Bakta light DB (~2 GB, recommended to start)
#     bash setup.sh full       # Bakta full DB (~40 GB, slower, slightly better annotation)
set -eo pipefail

DB_TYPE="${1:-light}"
PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$PROJECT_DIR"

module load singularity

# Keep Singularity's layer cache out of $HOME (home quotas are usually small)
export SINGULARITY_CACHEDIR="${SINGULARITY_CACHEDIR:-$PROJECT_DIR/.singularity_cache}"
export APPTAINER_CACHEDIR="$SINGULARITY_CACHEDIR"
mkdir -p containers db "$SINGULARITY_CACHEDIR"

# ---- Container versions live here (and only here) ---------------------------
declare -A IMAGES=(
  [bakta]="quay.io/biocontainers/bakta:1.12.2--pyhdfd78af_0"
  [panaroo]="quay.io/biocontainers/panaroo:1.8.1--pyhdfd78af_0"
  [iqtree]="quay.io/biocontainers/iqtree:3.1.4--h8471819_0"
  [mash]="quay.io/biocontainers/mash:2.3--hf85e966_11"
  [gtotree]="quay.io/biocontainers/gtotree:1.8.19--h9ee0642_0"
)

for name in "${!IMAGES[@]}"; do
  sif="containers/${name}.sif"
  if [[ -s "$sif" ]]; then
    echo "[setup] $sif already present, skipping"
  else
    echo "[setup] pulling ${IMAGES[$name]} -> $sif"
    singularity pull "$sif" "docker://${IMAGES[$name]}"
  fi
done

# ---- Bakta database ---------------------------------------------------------
DB_DIR="db/bakta/db-${DB_TYPE}"
if [[ -d "$DB_DIR" ]]; then
  echo "[setup] Bakta DB already at $DB_DIR, skipping download"
else
  echo "[setup] downloading Bakta ${DB_TYPE} database"
  singularity exec -B "$PROJECT_DIR" containers/bakta.sif \
      bakta_db download --output db/bakta --type "$DB_TYPE"
fi

echo "[setup] updating AMRFinderPlus database inside the Bakta DB"
singularity exec -B "$PROJECT_DIR" containers/bakta.sif \
    amrfinder_update --force_update --database "$DB_DIR/amrfinderplus-db/" \
  || echo "[setup] WARNING: amrfinder_update failed; Bakta will still run with the bundled AMR DB"

echo "[setup] done. Bakta DB: $PROJECT_DIR/$DB_DIR"
