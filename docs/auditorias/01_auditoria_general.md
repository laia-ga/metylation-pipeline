# Auditoría estática de los pipelines de metilación

## Alcance

Revisé los scripts R, Bash, Snakefiles y YAML ubicados directamente en la carpeta de trabajo, sin ejecutarlos ni modificar archivos. No leí archivos binarios, referencias genómicas ni datos de muestras. **Dejé sin revisar el contenido de `methylseq-4.2.0`, según lo solicitado**; su carpeta está presente en el proyecto.

En adelante distingo entre **implementado** —visible directamente en el código— e **inferencia** —lo que parece pretender el diseño, pero no queda garantizado por el código.

## 1. Pipelines y relación entre archivos

### A. Metilación EPIC por arrays

**Implementado:** el flujo pretende conectar tres scripts:

1. `01_preprocess.R:51` recibe un ID de muestra, busca sus datos bajo `storage/data/met/<ID>` y llama a SeSAMe.
2. `02_annotate.R:42` carga los beta-values y los cruza por `probeID` con un archivo de anotación EPIC.
3. `03_report.R:26` lee la anotación y calcula resúmenes por gen.

El `snakefile.methylation:23` define dependencias para esos tres pasos. El lanzador asociado es `methylation_analysis.sh:51`.

**Inferencia / problema:** el Snakefile y el lanzador esperan un `snakeconfig-methylation.yaml` y un `meth_config.yaml`, pero no veo el primero entre los YAML de nivel superior examinados; el segundo lo crea el lanzador. En consecuencia, el flujo EPIC, tal como está en esta carpeta, parece incompleto y sus rutas de ejecución apuntan además a un árbol `app/multi_omic_data/...` que no coincide con la ubicación actual.

### B. WGBS por secuenciación

**Implementado:** `snakefile.methylation.wgbs:45` define un flujo de FASTQ pareados: QC inicial, trimming, QC posterior, preparación del genoma para bisulfito, alineamiento, deduplicación, extracción de metilación y generación de BigWig/BEDmethyl. El lanzador es `methylation_wgbs_analysis.sh:79`.

El lanzador genera `meth_wgbs_config.yaml` con las muestras y FASTQ. El Snakefile la lee para obtener esos datos y después carga `snakeconfig-methylation_wgbs.yaml:1` para obtener imágenes, referencias y entornos.

**Inferencia:** el YAML incluye rutas a `methylseq-4.2.0` y Nextflow, pero el Snakefile visible implementa sus propias reglas Snakemake; no veo que invoque esas entradas. No revisé el pipeline interno de esa carpeta.

## 2. Entradas, herramientas y métodos

### EPIC

- **Entradas implementadas:** directorio con IDAT de una muestra; el ID se pasa con `--input`. Archivo de anotación EPIC por sonda, pasado a `02_annotate.R` con `--annotate`. Los argumentos se definen en `01_preprocess.R:33` y `02_annotate.R:24`.
- **Herramientas/paquetes:** R, `argparse`, `sesame`, `data.table`, `dplyr` y `tidyr`. El preprocesamiento llama a `openSesame(..., prep="QCDPB", func=getBetas)` (`01_preprocess.R:17`, `01_preprocess.R:51`).
- **Filtros y normalización:** lo explícito es delegar el preprocesamiento al preset QCDPB de SeSAMe. No hay umbrales propios visibles para detección, cobertura o exclusión de sondas en ese script. La anotación conserva sondas cuyo beta no sea `NA` (`02_annotate.R:81`).
- **Resultados:** RDS de beta-values; RDS y TSV anotados; TSV de resumen por gen. Los resultados del flujo se declaran en `snakefile.methylation:24`.

### WGBS

- **Entradas implementadas:** FASTQ pareados comprimidos, nombrados `<muestra>_1.fastq.gz` y `<muestra>_2.fastq.gz`, bajo `storage/data/<tipo>/` (`methylation_wgbs_analysis.sh:37`). El tipo aceptado no está restringido más allá del mensaje; se habla de `RNA`, `DNA` o `Meth`.
- **Herramientas/métodos explícitos:** FastQC y MultiQC para QC; Trim Galore para trimming pareado; Bismark para alineamiento y extracción de metilación; `deduplicate_bismark`; `samtools`; y herramientas UCSC, `bgzip` y `tabix` para crear BigWig/BEDmethyl. El entorno de trimming fija Trim Galore 2.3.0 (`trim_galore.yaml:1`); el lanzador especifica una imagen Bismark 3.0.0 (`snakeconfig-methylation_wgbs.yaml:1`).
- **QC/filtros:** FastQC antes y después del trimming y MultiQC para agregar informes (`snakefile.methylation.wgbs:118`, `snakefile.methylation.wgbs:144`). Se deduplican lecturas (`snakefile.methylation.wgbs:220`). No veo umbrales explícitos de calidad o cobertura ni una regla que use el informe M-bias para recortar extremos o excluir posiciones.
- **Resultados:** FASTQ recortados, informes de QC, BAM alineado y BAM deduplicado/ordenado, varios reportes de metilación de Bismark, BigWig de cobertura y BEDmethyl comprimido e indexado (`snakefile.methylation.wgbs:46`, `snakefile.methylation.wgbs:254`, `snakefile.methylation.wgbs:297`).

## 3. Referencias genómicas

- La anotación EPIC se describe como hg38 en `02_annotate.R:20`. Existe un archivo llamado `EPIC.hg38.annotated_manifest.tsv`, pero no leí su contenido.
- WGBS configura `GRCh38.primary_assembly.genome.chrom.sizes` y `cpgIslandExt.txt` como entradas de referencia en `snakeconfig-methylation_wgbs.yaml:6`. Los nombres sugieren hg38/GRCh38; no verifiqué los contenidos ni que coincidan entre sí.
- La preparación del índice de bisulfito opera sobre `resources/references/genome` (`snakefile.methylation.wgbs:74`); no queda declarada en el YAML la FASTA concreta ni una verificación de build.

## 4. Problemas y reproducibilidad

### Hallazgos prioritarios

1. **EPIC: configuración y rutas inconsistentes.** El Snakefile abre `snakeconfig-methylation.yaml` (`snakefile.methylation:11`), mientras que el archivo disponible tiene otro nombre: `snakeconfig-methylation_wgbs.yaml`. No son intercambiables por contenido: el YAML disponible configura WGBS.
2. **EPIC: múltiples muestras probablemente procesan solo la última.** El lanzador escribe `type` y `sample` repetidamente dentro de una única clave `samples` (`methylation_analysis.sh:36`). El Snakefile lee un solo `config['samples']['sample']` (`snakefile.methylation:7`); además, el argumento `--config sample=...` del bucle no parece usarse para determinar esa muestra.
3. **WGBS: bucle de muestras redundante o engañoso.** El Snakefile toma todas las muestras de `meth_wgbs_config.yaml` (`snakefile.methylation.wgbs:7`); el lanzador invoca Snakemake dentro de un bucle y pasa `--config sample=...` (`methylation_wgbs_analysis.sh:59`), pero el Snakefile no usa ese parámetro para limitar `SAMPLES`. Por tanto, cada invocación parece abarcar la lista completa.
4. **WGBS: redirección de logs incorrecta.** Las dos redirecciones de la invocación activa envían stdout; la segunda sustituye a la primera y stderr no se redirige (`methylation_wgbs_analysis.sh:88`). La forma comentada justo antes sí separaba stdout y stderr.
5. **WGBS: asignación de recursos poco coherente.** El lanzador solicita 12 CPUs a SLURM, pero ejecuta Snakemake con `-c 12` y `-j 16` (`methylation_wgbs_analysis.sh:2`, `methylation_wgbs_analysis.sh:79`). Las reglas declaran `cpus_per_task` como recurso Snakemake, no como `threads` (`snakefile.methylation.wgbs:81`); no veo en el lanzador un executor/configuración que envíe cada regla como trabajo independiente a SLURM.
6. **Dependencias sin declaración uniforme.** El entorno Conda de BigWig declara herramientas UCSC (`bigwig.yaml:1`), pero las reglas también llaman a `samtools`, `bgzip` y `tabix`; su disponibilidad fuera del contenedor o del entorno no queda asegurada en el código. En el preprocesamiento R, `data.table` está cargado pero no se usa (`01_preprocess.R:19`).
7. **No se verifica la concordancia de referencias.** Los nombres sugieren GRCh38, pero no hay una comprobación explícita de que FASTA, tamaños cromosómicos, islas CpG y anotación usen el mismo build ni la misma convención de cromosomas (`chr1` frente a `1`).

### Limitaciones adicionales

- El CSV de muestras WGBS se genera (`methylation_wgbs_analysis.sh:35`), pero no veo que el Snakefile lo consuma.
- Las rutas `image` y `references` del YAML WGBS no se normalizan junto con las de `configs`; el Snakefile solo resuelve esa última sección (`snakefile.methylation.wgbs:29`). Su resolución dependerá del directorio desde el que se lance.
- `03_report.R` exige `--sample`, pero no usa `args$sample`; produce solo un resumen por gen, pese a que la descripción también menciona informes por región (`03_report.R:11`, `03_report.R:65`).
- Los beta-values se promedian por gen sin modelado de diferencias, diseño experimental ni ajuste estadístico; esto es un resumen descriptivo, no un análisis diferencial (`03_report.R:65`).
- Los RDS se guardan con extensión `.rsd` en las reglas EPIC, aunque `saveRDS` genera un RDS estándar (`snakefile.methylation:37`, `01_preprocess.R:61`). Es confuso, aunque no necesariamente impide la lectura.
- No se ven versiones fijadas para los paquetes R ni un lockfile de ese entorno. La imagen local `bioconductor.sif` existe, pero no revisé su contenido ni hay aquí una referencia visible a digest o checksum.

## 5. Rutas que revisar al mover el proyecto a Lustre

No encontré rutas absolutas explícitas de `/home/usuario/...` en los scripts de nivel superior revisados. Sí hay varias rutas que dependen del directorio actual, la profundidad del árbol o una ubicación anterior:

- Ambos Snakefiles calculan `PROJECT_ROOT` con `Path(workflow.basedir).parents[3]` (`snakefile.methylation:5`, `snakefile.methylation.wgbs:5`). Desde la ubicación actual, esa expresión sube tres niveles por encima de la carpeta del proyecto; si el proyecto se reubica o aplana, `storage` y `resources` pueden terminar apuntando fuera de él.
- Los lanzadores usan `${PWD}` para logs, temporales y `storage/`, y construyen rutas bajo `app/multi_omic_data/...` (`methylation_analysis.sh:19`, `methylation_analysis.sh:51`, `methylation_wgbs_analysis.sh:8`, `methylation_wgbs_analysis.sh:57`). Hay que comprobar que el `PWD` al enviar el trabajo sea la raíz correcta del proyecto.
- El preprocesamiento EPIC busca IDAT en `storage/data/met/<ID>` relativo al `PWD` (`01_preprocess.R:51`).
- WGBS espera FASTQ en `storage/data/<tipo>/` y temporales bajo `PWD` (`methylation_wgbs_analysis.sh:11`, `methylation_wgbs_analysis.sh:37`).
- El YAML WGBS referencia `resources/configs/...`, `resources/references/...` e `infrastructure/containers/...` (`snakeconfig-methylation_wgbs.yaml:1`). Los archivos con nombres correspondientes que vi están en la raíz de la carpeta; no confirmé que exista el árbol `resources/` esperado.
- Los scripts R anteponen paquetes desde `$STORE/Rlib/4.6` (`01_preprocess.R:17`). Tras la migración hay que confirmar que `STORE` siga definido y que esa biblioteca corresponda al entorno R disponible.

## 6. Componentes reutilizables

- **EPIC:** la separación preprocesamiento → anotación → resumen es modular; se puede reutilizar la llamada SeSAMe, el cruce por identificador de sonda y la agregación descriptiva, tras corregir configuración, rutas y validaciones de sondas.
- **WGBS:** la estructura de reglas Snakemake y los productos intermedios están claramente expresados. FastQC/MultiQC, trimming, alineamiento/deduplicación y exportación BigWig/BEDmethyl son bloques potencialmente reutilizables.
- **Prácticas a conservar/mejorar:** definir entradas y salidas por muestra, separar configuración de datos de la del pipeline y publicar productos de QC. Antes de reutilizar, conviene fijar las referencias y versiones, validar los formatos y builds, declarar todas las dependencias y aclarar los recursos SLURM.

**Conclusión:** hay dos diseños distintos —EPIC con SeSAMe y WGBS con Bismark—, pero los scripts presentan señales de rutas heredadas y discrepancias de configuración que pueden impedir su ejecución correcta o procesar muestras distintas de las esperadas. La auditoría fue estática; no validé ejecución ni disponibilidad de dependencias.