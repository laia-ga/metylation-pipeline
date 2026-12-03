# metylation-pipeline

Pipeline en R para preparar datos de metilación por bisulfito de la European
Myeloma Network (EMN), revisar su calidad y relacionarlos con seguimiento clínico.

## Estado actual

Ya hay pruebas de lectura con methylKit, QC por muestra, agregación por regiones,
exportación TSV y unión clínica. El [importador EMN](scripts/01_import_methylkit.R)
continúa como borrador; todavía no realiza una importación real.

Las pruebas usan datos sintéticos y el umbral de cobertura 10 es solo un ejemplo.
El formato, el desenlace y la unidad de análisis de la EMN siguen pendientes de
confirmar.

## Preparar el entorno

Instala R (versión registrada: 4.6.2) y asegúrate de que `Rscript` esté disponible
en la terminal. Abre PowerShell en la raíz del repositorio y restaura las
versiones de paquetes registradas en [renv.lock](renv.lock):

```powershell
Rscript -e "renv::restore()"
```

El perfil del proyecto activa `renv`; la primera ejecución puede solicitar su
instalación. La restauración necesita acceso a los repositorios de paquetes.
Ejecuta los comandos siguientes desde la raíz, sin `--vanilla`.

## Probarlo

Ejecutar la demo completa (lectura methylKit → QC → regiones → seguimiento):

```powershell
Rscript scripts/run_demo.R
```

La demo crea `results/demo/` y genera `qc.tsv`, `region_methylation.tsv` y
`clinical.tsv`. Relee las tres salidas y comprueba coordenadas, conteos,
cobertura, los valores `0` y `NA` y la asociación muestra-paciente, incluidas
dos muestras del mismo paciente. Una comprobación fallida termina con error.
Las ejecuciones posteriores reemplazan esas tres salidas; `results/` está
excluida de Git. Los detalles de los fixtures, las tablas esperadas y
los comandos de todas las pruebas están en [docs/pruebas.md](docs/pruebas.md).

Para inspeccionar `.meth.gz` de DNMTools 1.5.1, el
[lector en R base](scripts/read_dnmtools.R) permite limitar filas y conserva
contextos, fracción, cobertura y posición original de base 0. Puede añadir
una posición de base 1 sumando 1. Prueba con un gzip sintético:

```powershell
Rscript --vanilla scripts/10_test_dnmtools.R
```

## QC de DNMTools por bloques

El [comando QC](scripts/run_qc_dnmtools.R) procesa un gzip completo por bloques,
con una fila por contexto (`CpG` y `CpGx` separados). Informa registros,
coberturas cero, mediana exacta por frecuencias y porcentajes con cobertura
≥5, ≥10 y ≥20. Estos umbrales son exploratorios. Solo usa R base.

Desde la raíz, probar los resultados calculados a mano y varios bloques:

```powershell
Rscript --vanilla scripts/11_test_qc_dnmtools.R
```

Para generar un TSV local con el fixture (bloques de dos líneas):

```powershell
Rscript -e "dir.create('results', showWarnings = FALSE)"
Rscript --vanilla scripts/run_qc_dnmtools.R tests/fixtures/dnmtools_1.5.1.meth.gz results/dnmtools_example.qc.tsv 2
```

En FinisTerrae III, después de actualizar el clon, sitúate en su raíz y carga
el mismo entorno que ya usaste para leer el archivo real, con `Rscript` en
`PATH`. Envía el [script Slurm](scripts/qc_dnmtools_ft3.slurm), sustituyendo
las dos carpetas por las tuyas:

```bash
sbatch --time=02:00:00 --mem=4G scripts/qc_dnmtools_ft3.slurm "/ruta/a/entrada" "/ruta/a/salida"
```

`--time` y `--mem` son valores iniciales ajustables, no estimaciones verificadas
con los archivos reales. Ambos son obligatorios en
[FinisTerrae III](https://cesga-docs.gitlab.io/ft3-user-guide/batch_memory.html).
El trabajo usa una CPU, procesa secuencialmente `*_sym_CpG.meth.gz` de la carpeta
de entrada y crea la de salida si falta. Comprueba el primer TSV antes de
continuar y repite la verificación para cada archivo. Cualquier error detiene
el trabajo; el log `qc-dnmtools-<jobid>.log` contiene la ruta del archivo y el
error. Los detalles de las métricas y las salidas están en
[docs/pruebas.md](docs/pruebas.md#qc-dnmtools-por-bloques-prueba-11).

Para resumir todos los `*.qc.tsv` de una carpeta, con una fila por archivo:

```powershell
Rscript --vanilla scripts/summarize_qc_dnmtools.R results results/dnmtools_qc_summary.tsv
```

La salida incluye los conteos de `CpG` y `CpGx`, el porcentaje de `CpGx` y,
para ambos contextos, mediana de cobertura y porcentajes retenidos con
`coverage >= 5`, `>= 10` y `>= 20`. Si falta un contexto, su conteo es `0` y
sus métricas son `NA`. El comando informa cuántos TSV resumió. La prueba con
dos TSV sintéticos (uno sin `CpGx`) se ejecuta con
`Rscript --vanilla scripts/12_test_summarize_qc_dnmtools.R`.

## Validar archivos DNMTools simetrizados

La validación de los `.meth.gz` se ejecuta por bloques y compara las claves
`cromosoma + posición base 0 + hebra`, sin incluir `CpG/CpGx`. Comprueba
cabeceras cromosómicas, coordenadas en el mismo orden, duplicados, orden por
cromosoma, límites de la cabecera y hebra positiva. Para nueve archivos en
FinisTerrae III:

```bash
sbatch --time=00:30:00 --mem=4G scripts/validate_dnmtools_ft3.slurm "/ruta/a/entrada" "/ruta/a/salida"
```

El informe queda en `dnmtools_validation.tsv`; la prueba sintética se ejecuta
con `Rscript --vanilla scripts/13_test_validate_dnmtools.R`. La validación es
compatible con R 4.0.4, cuenta bloques por registros de datos y deja explícita
la limitación de duplicados no demostrables en archivos desordenados.
## Caracterización exploratoria de CpGx

El [análisis exploratorio](scripts/explore_cpgx.R) procesa exactamente nueve
archivos `*_sym_CpG.meth.gz` sincronizadamente por bloques y genera TSV de
concordancia, referencia de independencia, cobertura, cromosoma y la tabla
cruzada cromosoma × intervalo de cobertura × contexto. Usa únicamente R base,
no filtra ni reclasifica registros y no reconstruye conteos de metilación.
`CpGx` se mantiene como etiqueta de DNMTools y no como mutación confirmada.

```powershell
Rscript --vanilla scripts/14_test_explore_cpgx.R
```

En FinisTerrae III, desde la raíz del clon y con R 4.0.4 disponible:

```bash
sbatch --time=02:00:00 --mem=4G scripts/explore_cpgx_ft3.slurm "/ruta/a/entrada" "/ruta/a/salida_nueva"
```

La carpeta de salida debe ser nueva. Los detalles de salidas, invariantes,
pruebas y recursos están en [docs/pruebas.md](docs/pruebas.md).
