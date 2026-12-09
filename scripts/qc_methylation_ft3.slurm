#!/bin/bash -l
# Lanzador para el QC exploratorio de metilacion en FinisTerrae III.
# Uso: sbatch --time=02:00:00 --mem=4G scripts/qc_methylation_ft3.slurm \
#   carpeta_entrada carpeta_salida [registros_por_bloque]

#SBATCH --job-name=qc-methylation
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=qc-methylation-%j.log
#SBATCH --error=qc-methylation-%j.log

set -Eeuo pipefail

if [[ $# -lt 2 || $# -gt 3 ]]; then
    echo "Uso: sbatch --time=02:00:00 --mem=4G scripts/qc_methylation_ft3.slurm carpeta_entrada carpeta_salida [registros_por_bloque]" >&2
    exit 1
fi

cd "${SLURM_SUBMIT_DIR:-$PWD}"

[[ -f scripts/qc_methylation.R ]]
command -v Rscript
[[ -d "$1" ]]

if [[ -e "$2" ]]; then
    printf 'ERROR: la carpeta de salida ya existe; use una ruta nueva: %s\n' "$2" >&2
    exit 1
fi

block_size="${3:-100000}"
Rscript --version
Rscript --vanilla scripts/qc_methylation.R "$1" "$2" "$block_size"
printf 'QC de metilacion completado: %s\n' "$(date -Is)"
