#!/bin/bash -l
#SBATCH --job-name=validate-dnmtools
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=validate-dnmtools-%j.log
#SBATCH --error=validate-dnmtools-%j.log

set -Eeuo pipefail
if [[ $# -ne 2 ]]; then
    echo "Uso: sbatch --time=00:30:00 --mem=4G scripts/validate_dnmtools_ft3.slurm carpeta_entrada carpeta_salida" >&2
    exit 1
fi
cd "${SLURM_SUBMIT_DIR:-$PWD}"
command -v Rscript
[[ -d "$1" ]]
mkdir -p -- "$2"
Rscript --vanilla scripts/validate_dnmtools.R "$1" "$2/dnmtools_validation.tsv"
printf 'Validacion completada: %s\n' "$(date -Is)"
