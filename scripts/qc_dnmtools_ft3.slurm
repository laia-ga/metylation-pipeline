#!/bin/bash -l
#SBATCH --job-name=qc-dnmtools
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=qc-dnmtools-%j.log
#SBATCH --error=qc-dnmtools-%j.log

# Enviar desde la raiz del clon con --time y --mem; se hereda el entorno R.
set -Eeuo pipefail
actual="preparacion"
trap 'estado=$?; printf "ERROR archivo=%s estado=%s linea=%s comando=%s\n" "$actual" "$estado" "$LINENO" "$BASH_COMMAND" >&2; exit "$estado"' ERR

if [[ $# -ne 2 ]]; then
    echo "Uso: sbatch --time=HH:MM:SS --mem=4G scripts/qc_dnmtools_ft3.slurm carpeta_entrada carpeta_salida" >&2
    exit 1
fi
cd "${SLURM_SUBMIT_DIR:-$PWD}"
[[ -f scripts/run_qc_dnmtools.R ]]
command -v Rscript
entrada=$1
salida=$2
[[ -d "$entrada" ]]
mkdir -p -- "$salida"
shopt -s nullglob
archivos=("$entrada"/*_sym_CpG.meth.gz)
if [[ ${#archivos[@]} -eq 0 ]]; then
    printf 'ERROR: no hay archivos *_sym_CpG.meth.gz en %s\n' "$entrada" >&2
    exit 1
fi
printf 'Inicio: %s; archivos=%s\n' "$(date -Is)" "${#archivos[@]}"
# Primer archivo y luego los restantes, siempre secuencialmente. Cada TSV
# se valida antes de iniciar el siguiente. El primero actua como comprobacion.
for i in "${!archivos[@]}"; do
    actual=${archivos[$i]}
    nombre=${actual##*/}
    tsv="$salida/${nombre%.meth.gz}.qc.tsv"
    printf 'Procesando [%s/%s]: %s\n' "$((i + 1))" "${#archivos[@]}" "$actual"
    Rscript --vanilla scripts/run_qc_dnmtools.R "$actual" "$tsv"
    [[ -s "$tsv" ]]
    Rscript --vanilla scripts/run_qc_dnmtools.R --verificar "$tsv"
    if [[ $i -eq 0 ]]; then
        printf 'Primer TSV comprobado: %s; continuando con los restantes.\n' "$tsv"
    fi
done
printf 'Completado: %s\n' "$(date -Is)"
