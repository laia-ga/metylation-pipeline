# Revisión estática del pipeline WGBS

**Alcance:** revisé el Snakefile WGBS, su lanzador y los YAML relacionados. No modifiqué archivos, ejecuté comandos ni trabajos, ni leí datos de pacientes. La imagen llamada `bismark_v3.0.0.sif` aparece como ruta de configuración, pero no inspeccioné su contenido; por eso separo lo que el código declara de lo que depende del comportamiento de esa imagen.

## 1. Etapas, comandos, parámetros y formatos

| Etapa | Comando y parámetros explícitos | Entradas → salidas declaradas |
|---|---|---|
| Preparación del genoma para bisulfito | `bismark_genome_preparation --parallel 4 --verbose {input.genome}`, dentro de Singularity (`Snakefile:74–98`). | Directorio `resources/references/genome` → FASTA convertidas CT y GA, bajo `Bisulfite_Genome/` (`Snakefile:75–80`). El contenido exacto del directorio de entrada no está especificado en el Snakefile. |
| Preparación de islas CpG | `awk` extrae `$2,$3,$4`; `sort -k1,1 -k2,2n`; `bgzip -f`; `tabix -p bed` (`Snakefile:100–116`). | `cpgIslandExt.txt` → BED, BED ordenado y comprimido, índice `.tbi`. El código presupone que las columnas 2–4 son cromosoma, inicio y fin; no valida el esquema ni cambia las coordenadas aquí. |
| QC inicial | `fastqc -o <directorio> R1 R2`; luego `multiqc <directorio> -o <multiqc>` (`Snakefile:118–142`). | FASTQ pareados → informe MultiQC HTML declarado. No se declaran umbrales de aceptación. |
| Trimming | `trim_galore --paired --fastqc --cores 8 -o <directorio> R1 R2` (`Snakefile:144–164`). | FASTQ pareados → `<muestra>_1_val_1.fq.gz` y `<muestra>_2_val_2.fq.gz`. El YAML fija Trim Galore `2.3.0` (`trim_galore.yaml:1–11`). No hay otros parámetros de trimming explícitos en el comando. |
| QC posterior | `multiqc` sobre el directorio de trimming (`Snakefile:165–185`). | FASTQ recortados y ficheros de QC que encuentre MultiQC → HTML declarado. |
| Alineamiento | `bismark --genome ... --basename <muestra> -1 R1 -2 R2 -o <directorio> --multicore 1`, dentro de Singularity (`Snakefile:187–219`). | FASTQ recortados y genoma preparado → BAM declarado como `<muestra>_pe.bam`. El ejecutable procede de la imagen indicada en `snakeconfig-methylation_wgbs.yaml:1–2`. |
| Deduplicación y ordenación | `deduplicate_bismark --paired ... --output_dir ...`, dentro de Singularity; después `samtools sort -@8 -o ...` y `samtools index ...` (`Snakefile:220–253`). | BAM de Bismark → BAM deduplicado, BAM ordenado e índice BAI declarados. `samtools` se invoca fuera del comando `singularity exec`; el Snakefile no especifica de dónde se obtiene ese ejecutable. |
| Extracción de metilación | `bismark_methylation_extractor --paired-end --cytosine_report --bedGraph --genome_folder ... --gzip --comprehensive -o ... BAM`, dentro de Singularity (`Snakefile:254–296`). | BAM deduplicado y directorio del genoma → ficheros declarados de contexto CpG/CHG/CHH, splitting report, M-bias, BEDGraph, cobertura, CpG report y resumen de contexto. |
| Conversión a BigWig y BEDmethyl | `zcat`, `awk`, `sort`, `bedGraphToBigWig`, `bgzip` y `tabix -p bed` (`Snakefile:297–340`). | Cobertura `.cov.gz` y `chrom_sizes` → BigWig, BEDmethyl comprimido e índice `.tbi`. El YAML del entorno BigWig declara `ucsc-bedgraphtobigwig` (`bigwig.yaml:1–24`); no declara ahí `bgzip` ni `tabix`. |

Los FASTQ se forman por convención de nombre bajo `storage/data/<tipo>/`; el lanzador también genera un CSV por muestra, pero el Snakefile no lo lee (`lanzador:33–50`). La lista completa de productos requeridos está en la regla `all` (`Snakefile:45–70`).

### Parámetros y ejecución en el lanzador

El lanzador solicita 24 horas, 12 CPUs y 64 GB a SLURM (`methylation_wgbs_analysis.sh:1–4`). Carga módulos de CESGA, Miniconda y Singularity; llama a Snakemake con `-c 12`, `-j 16`, `--ri`, `-k` y `--latency-wait 60` (`methylation_wgbs_analysis.sh:53–89`).

Las reglas asignan `cpus_per_task`, memoria, tiempo y cuenta como recursos Snakemake (`Snakefile:81–85`), pero eso no demuestra que las reglas se envíen como trabajos SLURM separados: el lanzador no muestra configuración de executor SLURM. Además, `--cores 8` en Trim Galore y `samtools sort -@8` no coinciden con los recursos de CPU declarados para sus reglas.

## 2. Coordenadas, cobertura y metilación

### Coordenadas

**Lo que hace el código:** en la creación de BEDGraph y BEDmethyl resta uno a la segunda columna de la cobertura (`$2-1`) y deja la tercera igual (`Snakefile:314–318`, `Snakefile:329–340`). Esto presupone una coordenada de entrada cuyo inicio necesita ese desplazamiento. No hay validación de coordenadas en el pipeline.

**Comportamiento documentado por Bismark:** su documentación upstream describe el fichero de cobertura con coordenadas 1-based y BEDGraph con inicio 0-based/final 1-based. También indica que la cobertura contiene porcentaje, recuento metilado y recuento no metilado. Es consistente con el desplazamiento del código, pero la documentación consultada no demuestra que la imagen local implemente exactamente esa versión o comportamiento: [documentación upstream de extracción](https://github.com/FelixKrueger/Bismark/blob/master/docs/src/content/docs/usage/methylation-extraction.md).

Para las islas CpG, el código extrae las columnas 2–4 y las pasa a `tabix -p bed`, sin conversión de coordenadas (`Snakefile:100–116`). Asume, pero no comprueba, que el archivo de entrada tiene cromosoma/inicio/final en el orden esperado y coordenadas compatibles con BED.

### Representación de las cifras

La etapa de conversión usa estas columnas de la cobertura:

- **BEDGraph para BigWig:** emite cromosoma, inicio ajustado, final y `$5 + $6` (`Snakefile:314–327`). Si el fichero fuente sigue el esquema de cobertura documentado por Bismark, `$5 + $6` es el **total de lecturas/cobertura** por sitio, no el porcentaje de metilación. El BigWig no contiene el porcentaje ni los dos recuentos por separado.
- **BEDmethyl:** emite 11 campos: cromosoma, inicio ajustado, final, `m`, `$5`, `.`, inicio ajustado, final, `0`, `$5+$6`, `$4` (`Snakefile:329–340`). Bajo el esquema de Bismark, eso coloca el recuento metilado en el campo 5, la cobertura total en el 10 y el porcentaje en el 11. No escribe el recuento no metilado como columna independiente, aunque sería derivable como cobertura total menos recuento metilado si los campos fuente tienen el significado esperado.
- **Posible pérdida/ambigüedad en BEDmethyl:** el script no valida el esquema BEDmethyl ni que cada campo tenga la semántica que espera el consumidor. En particular, el campo 5 recibe un recuento, y la hebra se fija como `.`; hace falta contrastarlo con el lector concreto que vaya a consumirlo. El proceso tampoco conserva en estas salidas una columna explícita de contexto ni una hebra por llamada.

El nombre `cpg_coverage.bedgraph` no demuestra por sí solo el contexto de la cobertura. La documentación upstream consultada indica que la salida de cobertura/bedGraph de Bismark es CpG por defecto y que `--CX` solicita otros contextos. En el comando local **no aparece `--CX`** (`Snakefile:287–295`); aun así, confirmar el comportamiento exacto exige cotejar la versión de Bismark dentro de la imagen.

## 3. Contextos, hebras y CpG simétricos

- El comando solicita `--comprehensive`, `--cytosine_report` y `--bedGraph`; el Snakefile declara salidas de texto para `CpG`, `CHG` y `CHH` (`Snakefile:260–269`, `Snakefile:287–295`).
- La documentación upstream describe `--comprehensive` como salida por contexto que agrupa la información de las hebras en lugar de producir las salidas strand-specific. **En este Snakefile no hay un paso posterior que reubique, agrupe o consolide explícitamente las dos posiciones de una dyada CpG.** Por tanto, el código permite afirmar que se pide el modo `--comprehensive`, pero no basta para afirmar que cada artefacto resultante tenga una sola fila por CpG simétrico. Eso debe verificarse contra la versión exacta de Bismark y el formato de cada salida.
- El pipeline no proporciona `--CX`, ni flags de exclusión de posiciones M-bias, ni parámetros explícitos de ajuste por extremo en la llamada al extractor. No infiero sus valores por defecto.
- Se declara un fichero M-bias, pero no veo una regla que lo use para filtrar, recortar o recalcular las llamadas.

Los resultados CpG/CHG/CHH de la regla son productos delegados al extractor. El Snakefile no comprueba que las salidas correspondan a esos contextos más allá de esperar esos nombres.

## 4. Controles y validaciones que faltan

**Controles implementados:** FastQC antes y después del trimming y agregación MultiQC (`Snakefile:118–185`); deduplicación; generación de reportes de splitting y M-bias como productos esperados.

**No veo en el código:**

- Umbrales de aceptación/rechazo para FastQC, tasa de trimming, mapeo, conversión, duplicación, cobertura o metilación.
- Un paso que aplique filtros basados en M-bias.
- Validación del emparejamiento, existencia, tamaño o checksum de los FASTQ y referencias antes de procesar.
- Validación explícita de build genómico, nombres de cromosomas y correspondencia entre la FASTA y `GRCh38.primary_assembly.genome.chrom.sizes` (`YAML:6–8`).
- Comprobación del esquema, número de columnas o rango de valores de la cobertura antes de aplicar `awk`.
- Una validación semántica del BEDmethyl ni una prueba de concordancia entre BigWig, BEDmethyl y los reportes de Bismark.
- Gestión explícita de que los ejecutables `samtools`, `bgzip` y `tabix` estén disponibles en el entorno de ejecución.

También hay un problema de logs: la invocación activa redirige stdout dos veces (`> >(tee ...)`), por lo que la segunda redirección reemplaza a la primera y no se captura stderr como sugiere el nombre `err_file` (`methylation_wgbs_analysis.sh:79–89`).

## 5. Qué haría falta para evaluar compatibilidad con DNMTools

Con este código no se puede determinar la compatibilidad de un archivo de metilación de DNMTools. El pipeline visible empieza con FASTQ pareados, genera un BAM con Bismark y pasa ese BAM a `bismark_methylation_extractor`; no tiene una regla de entrada para archivos de llamadas de otro programa (`Snakefile:187–219`, `Snakefile:287–295`).

Para evaluar una sustitución o conversión necesitaría:

1. Versión y comando de DNMTools que produjo el archivo.
2. Esquema completo, encabezado y definición de cada columna.
3. Si contiene recuentos metilados/no metilados, cobertura total, porcentaje o solo una fracción/valor estimado.
4. Si las llamadas son por citosina, CpG dyada o región; si se incluyen CHG/CHH.
5. Convención de coordenadas (0/1-based, extremo final inclusivo o exclusivo), nombres de cromosomas y build.
6. Representación de hebra y si las hebras CpG se mantienen separadas o se colapsan.
7. Si se trata de una tabla de llamadas, un BED/BEDmethyl, un `.cov`, o un BAM/SAM y, en este último caso, qué etiquetas/campos de metilación contiene.

Una tabla solo sería candidata a alimentar `coverage2bigwig` si se puede confirmar que su orden, coordenadas y semántica coinciden con lo que esa regla consume como cobertura Bismark. Un BAM requeriría, además, confirmar compatibilidad con el extractor y las etiquetas que espera. No asumiría ninguna de esas equivalencias sin el esquema y la documentación/versionado de DNMTools.