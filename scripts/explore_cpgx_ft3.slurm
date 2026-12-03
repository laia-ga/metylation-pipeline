#!/bin/bash -l
#SBATCH --job-name=explore-cpgx
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=explore-cpgx-%j.log
#SBATCH --error=explore-cpgx-%j.log

set -Eeuo pipefail
if [[ $# -ne 2 ]]; then
    echo "Uso: sbatch --time=02:00:00 --mem=4G scripts/explore_cpgx_ft3.slurm carpeta_entrada carpeta_salida" >&2
    exit 1
fi
cd "${SLURM_SUBMIT_DIR:-$PWD}"
[[ -f scripts/explore_cpgx.R ]]
command -v Rscript
[[ -d "$1" ]]
if [[ -e "$2" ]]; then
    printf 'ERROR: la carpeta de salida ya existe; use una ruta nueva: %s\n' "$2" >&2
    exit 1
fi
Rscript --vanilla scripts/explore_cpgx.R "$1" "$2" 100000
printf 'Analisis CpGx completado: %s\n' "$(date -Is)"
