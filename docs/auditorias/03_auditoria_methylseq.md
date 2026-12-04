# Auditoría estática de `methylseq-4.2.0`

**Alcance:** revisé documentación, manifiestos, configuración, workflow principal y módulos relacionados. No ejecuté el pipeline ni leí datos de pacientes. No hice una comparación exhaustiva de cada archivo con una copia oficial.

## 1. Identidad, versión y procedencia

**Conclusión:** el árbol corresponde, por su contenido y metadatos, a una distribución de **nf-core/methylseq 4.2.0**. El manifiesto de Nextflow declara nombre, URL oficial, versión `4.2.0`, DOI y Nextflow mínimo `>=25.04.0` (`nextflow.config:316–419`). El README también identifica nf-core/methylseq, sus workflows y la plantilla nf-core 3.5.1 (`README.md:8–18`, `README.md:24–40`). El `modules.json` registra revisiones Git de módulos importados (`modules.json:1–11`).

Además, la etiqueta `4.2.0` existe en el repositorio oficial y apunta al commit `5aa56467a85a5e2d6795ea72dfa5a5f0c9babc23` ([referencia Git de GitHub](https://api.github.com/repos/nf-core/methylseq/git/ref/tags/4.2.0)).

**Lo que no puedo certificar:** la carpeta local no es un repositorio Git accesible, así que no hay `remote`, historial ni `git diff` con que demostrar que todos sus archivos son idénticos a esa etiqueta oficial. Los metadatos y la estructura son evidencia de origen, **no una prueba de integridad del árbol local**. Para verificarlo rigurosamente, compararía los hashes o el árbol completo de la carpeta con un checkout limpio de ese commit.

## 2. Modificaciones locales o personalización

No encontré indicios evidentes de configuración específica de un laboratorio en los archivos revisados. README, manifiesto, documentación, esquema y módulos siguen la organización nf-core. Tampoco aparecen referencias a CESGA ni a DNMTools o MethPipe en las búsquedas del código, configuraciones y documentación examinados.

**No se puede descartar que haya cambios locales:** sin metadatos Git y sin comparación archivo por archivo con el commit oficial, no es posible diferenciar una modificación local de una modificación incluida en la versión publicada.

La configuración institucional no está embebida para un centro concreto: `nextflow.config` puede descargar perfiles de nf-core/configs y, por defecto, apunta a la rama `master` (`nextflow.config:121–128`, `nextflow.config:254–262`). Esa dependencia remota puede hacer que perfiles institucionales cambien entre ejecuciones si no se fija una revisión.

## 3. Herramientas y alternativas disponibles

La disponibilidad no significa que todas las opciones se ejecuten en una misma corrida: el workflow selecciona rutas según parámetros, principalmente `--aligner` y `--taps` (`workflows/methylseq/main.nf:111–202`).

- **Bismark** con Bowtie2 por defecto o HISAT2 con `--aligner bismark_hisat`. Incluye deduplicación, extracción de metilación e informes de Bismark (`README.md:36–53`, `workflows/methylseq/main.nf:118–143`).
- **BWA-Meth + MethylDackel** con `--aligner bwameth`; admite BWA-MEM2 y una ruta Parabricks/GPU configurada con perfil `gpu` (`README.md:38–40`, `workflows/methylseq/main.nf:145–170`).
- **BWA-MEM + Rastair** para TAPS; la ruta Rastair también se conecta a BWA-Meth si se activa `--taps` (`workflows/methylseq/main.nf:173–229`, `subworkflows/nf-core/bam_taps_conversion/main.nf:7–10`).
- **Parabricks** tiene módulos para acelerar alineamientos en GPU; README indica que requiere perfil `gpu` y runtime de contenedor (`README.md:38–40`).
- Incluye también FastQC, Trim Galore, MultiQC, samtools, Picard, Qualimap y Preseq (`README.md:42–55`).

No encontré referencias a **DNMTools** ni **MethPipe** en los archivos de código, configuración o documentación buscados. **MethylKit sí aparece**, pero como formato de salida para análisis posterior, no como análisis diferencial integrado.

## 4. Formatos de metilación que genera

Los resultados dependen del alineador y de las opciones:

- **Bismark:** llamadas comprimidas por contexto, cobertura `.cov.gz`, BEDGraph `.bedGraph.gz`, splitting report, M-bias y, si se solicita, informe de citosinas. Los outputs se declaran en el módulo (`bismark/methylationextractor/main.nf:14–20`) y se describen en la documentación (`docs/output.md:261–289`).
- **MethylDackel:** BEDGraph o `.methylKit` opcional (`methyldackel/extract/main.nf:16–30`).
- **Rastair/TAPS:** llamadas Rastair, reportes M-bias y conversión a tabla compatible con MethylKit (`rastair/call/main.nf:17–40`, `rastair/methylkit/main.nf:12–28`).

El pipeline también genera BAM/BAI, informes de alineamiento y QC, archivos de versiones y reportes de ejecución de Nextflow (`docs/output.md:382–399`).

## 5. CpG, CHG, CHH, hebras y simetrización

### Bismark

La configuración base deja `comprehensive=false`, `nomeseq=false` y `cytosine_report=false`; además define `no_overlap=true`, `ignore_r2=2` e `ignore_3prime_r2=2` (`nextflow.config:58–78`). El módulo activa `--comprehensive` solo si se establece ese parámetro, pasa los ignores y controla el solapamiento de pares con `--no_overlap` o `--include_overlap` (`conf/modules/bismark_methylationextractor.config:1–12`).

- El README/documentación identifica las orientaciones Bismark `OT`, `OB`, `CTOT` y `CTOB` (`docs/output.md:261–272`).
- `--comprehensive` es una opción disponible, pero no está activada por defecto. El código local no implementa por sí mismo el colapso de posiciones CpG complementarias.
- `nomeseq=true` pasa `--CX` al extractor y activa la etapa de conversión de cobertura a informe de citosinas (`conf/modules/bismark_methylationextractor.config:4–7`, `workflows/methylseq/main.nf:132–138`).
- La semántica exacta de “comprehensive” respecto a fusionar información por contexto no equivale automáticamente a demostrar una única fila por dyada CpG en todos los formatos. Para esa afirmación se debe revisar el formato específico y la versión exacta de Bismark usada.

### MethylDackel

Por configuración base, `all_contexts=false`, `merge_context=false`, `min_depth=0` y `methyl_kit=false` (`nextflow.config:80–85`). Si se activa `all_contexts`, se añaden `--CHG --CHH`; si se activa `merge_context`, `--mergeContext`; y `methyl_kit`, `--methylKit` (`conf/modules/methyldackel_extract.config:1–9`). La configuración documenta que el modo de salida base es por citosina, pero el efecto biológico exacto de fusionar contextos debe interpretarse según la versión de MethylDackel que se ejecute (`nextflow_schema.json:403–410`).

## 6. QC y filtros

**Disponible:** FastQC, trimming con Trim Galore, MultiQC, métricas de alineamiento opcionales con Qualimap, estimación de complejidad opcional con Preseq, reportes de Bismark y M-bias. Qualimap y Preseq están desactivados por defecto (`workflows/methylseq/main.nf:261–306`). FastQC, trimming y MultiQC se pueden omitir mediante parámetros, que por defecto están desactivados (`nextflow.config:88–97`).

**Filtros configurables:** bases a ignorar en extremos de lecturas, tratamiento de solapamiento de pares, corte de metilación, umbral mínimo de profundidad y flags ignorados. Los valores base de Bismark incluyen ignorar dos bases de R2 en ambos extremos y activar `no_overlap`; la configuración de MethylDackel deja el mínimo de profundidad en cero (`nextflow.config:67–85`).

El esquema valida parámetros y estructura del samplesheet; el JSON requiere `sample` y `fastq_1`, permite `fastq_2` y `genome`, y valida rutas/extensiones (`assets/schema_input.json:6–39`). No se define en el código un umbral general de QC que haga fallar automáticamente una muestra por mala calidad, baja conversión o poco mapeo.

## 7. ¿Análisis diferencial?

**No parece implementarlo.** El flujo termina en llamadas, reportes y exportaciones; no encontré modelos estadísticos ni etapas para DMR/DML. La conversión a formato MethylKit solo prepara los archivos para su uso posterior (`rastair/methylkit/main.nf:19–28`). La documentación menciona análisis diferencial como contexto biológico, no como una etapa ejecutada por este pipeline (`docs/usage/bs-seq-primer.md:131–133`).

## 8. CESGA, SLURM y contenedores

- **CESGA:** no veo una configuración local específica para CESGA.
- **SLURM:** no encontré una configuración local que fije el executor a SLURM. La documentación explica que perfiles institucionales de nf-core pueden cargar configuraciones remotas, pero eso depende del perfil elegido al ejecutar (`docs/usage.md:340–345`).
- **Singularity:** sí hay perfil genérico local, con `singularity.enabled=true` y auto-mounts (`nextflow.config:188–197`). También hay perfiles genéricos para Docker, Apptainer, Podman, Conda y otros motores (`nextflow.config:144–245`).
- **Rastreabilidad:** el pipeline genera informes de ejecución, trace, DAG y versiones de software (`nextflow.config:299–313`, `workflows/methylseq/main.nf:310–335`).

## 9. Diferencias frente al Snakefile WGBS revisado

| Aspecto | nf-core/methylseq 4.2.0 | Snakefile WGBS local |
|---|---|---|
| Orquestación | Nextflow DSL2, subworkflows y módulos reutilizables. | Snakemake con reglas escritas en un único Snakefile. |
| Alineadores/llamadores | Bismark, BWA-Meth/MethylDackel y BWA-MEM/Rastair para TAPS, además de opciones HISAT2 y Parabricks. | Bismark fijo en el flujo visible. |
| Entrada | Samplesheet validado; admite single/paired-end y múltiples FASTQ por muestra. | FASTQ pareados construidos con nombres fijos desde el lanzador. |
| QC | FastQC, Trim Galore y MultiQC; Qualimap y Preseq opcionales. Registro de versiones y trazas Nextflow. | FastQC/MultiQC; no se ve un sistema equivalente de versiones ni trazas del workflow. |
| Productos de metilación | Bismark `.cov`, BEDGraph, llamadas por contexto y reportes; MethylDackel BEDGraph/MethylKit; Rastair para TAPS. | Bismark coverage y reportes, más generación propia de BigWig y BEDmethyl mediante `awk`, `bedGraphToBigWig`, `bgzip` y `tabix` (`Snakefile WGBS:297–340`). |
| Ejecución HPC | Soporte configurable mediante perfiles; no viene con perfil CESGA/SLURM local identificado. | Lanzador con directivas `#SBATCH`, aunque la invocación Snakemake no muestra configuración de executor SLURM. |

**Ventajas principales de nf-core:** más alternativas metodológicas, validación de samplesheet, módulos/subworkflows mantenibles y mejor registro reproducible de parámetros, versiones y ejecución. **Diferencia importante:** la salida BEDmethyl del Snakefile es una transformación personalizada, por lo que su esquema y semántica deben validarse independientemente; no asumiría equivalencia directa con los productos estándar publicados por nf-core.