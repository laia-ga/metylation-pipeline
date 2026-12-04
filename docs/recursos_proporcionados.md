# Recursos de metilación proporcionados

## 1. Contexto, objetivo y alcance de la auditoría

Los recursos proceden de la carpeta externa `methylation_resources/` y fueron
objeto de una auditoría estática realizada mediante GitHub Copilot conectado
por Remote SSH al CESGA. Este documento consolida los tres informes de esa
auditoría —[auditoría general](auditorias/01_auditoria_general.md),
[auditoría WGBS](auditorias/02_auditoria_wgbs.md) y [auditoría de
MethylSeq](auditorias/03_auditoria_methylseq.md)— y los relaciona con la
documentación y las pruebas del presente repositorio.

El objetivo es describir qué flujos, herramientas, entradas, salidas y
controles de calidad parecen estar disponibles, valorar su posible relación con
el pipeline epigenómico en R y con el módulo de QC de DNMTools, e identificar
qué debe verificarse antes de reutilizar cualquier componente.

El alcance es deliberadamente limitado. Los informes revisan scripts, Snakefiles,
YAML, documentación y configuración visibles, pero no ejecutaron los recursos,
no inspeccionaron datos de pacientes, no leyeron el contenido de las
referencias genómicas ni comprobaron el contenido de imágenes o binarios. En el
caso de `methylseq-4.2.0`, tampoco se hizo una comparación exhaustiva con un
checkout oficial. Por tanto, las afirmaciones sobre los recursos son hallazgos
de la auditoría estática, no una certificación de ejecución o procedencia.

En lo que sigue se distinguen cinco niveles:

- **Hallazgo estático:** comportamiento o ruta visible en el código o la
  configuración descrita por los informes.
- **Inferencia:** interpretación plausible que requiere una prueba o inspección
  adicional.
- **Prueba sintética ejecutada:** prueba del repositorio con fixtures o datos
  construidos para comprobar una función concreta.
- **Validación con datos reales:** ejecución documentada sobre archivos reales
  del proyecto en FinisTerrae III; no equivale a una prueba de procedencia o
  compatibilidad metodológica.
- **Propuesta futura:** actuación recomendada, no implementada ni validada.

## 2. Inventario de los recursos proporcionados

Según la auditoría general, el conjunto contiene al menos los siguientes
componentes funcionales y de soporte:

| Recurso | Función descrita | Evidencia y cautelas |
| --- | --- | --- |
| Flujo EPIC | Preprocesamiento de arrays con SeSAMe, anotación por sonda y resumen por gen | `01_preprocess.R:51`, `02_annotate.R:42`, `03_report.R:26` y `snakefile.methylation:23`; no se ejecutó |
| Flujo WGBS | Snakemake para FASTQ pareados, QC, trimming, Bismark, deduplicación, extracción y exportación | `snakefile.methylation.wgbs:45` y `methylation_wgbs_analysis.sh:79`; no se ejecutó |
| `01_preprocess.R`, `02_annotate.R`, `03_report.R` | Scripts R del flujo EPIC: preprocesamiento, anotación y resumen | `01_preprocess.R:51`, `02_annotate.R:42`, `03_report.R:26`; descritos estáticamente, no ejecutados |
| `methylation_analysis.sh`, `methylation_wgbs_analysis.sh` | Lanzadores Bash de los flujos EPIC y WGBS | `methylation_analysis.sh:51`, `methylation_wgbs_analysis.sh:79`; no ejecutados |
| `snakefile.methylation`, `snakefile.methylation.wgbs` | Snakefiles de EPIC y WGBS | `snakefile.methylation:23`, `snakefile.methylation.wgbs:45`; no ejecutados |
| Archivos YAML | `snakeconfig-methylation.yaml` (esperado por EPIC), `snakeconfig-methylation_wgbs.yaml`, `meth_wgbs_config.yaml`, `meth_config.yaml`, `trim_galore.yaml` y `bigwig.yaml` | Algunos son referenciados o generados por los lanzadores; no se verificó la presencia, contenido o instalación de todos |
| `bioconductor.sif` | Imagen local mencionada para el entorno R/Bioconductor | Su contenido, versión y digest no se inspeccionaron |
| `EPIC.hg38.annotated_manifest.tsv` | Manifest/anotación EPIC descrito como hg38 | No se leyó su contenido |
| `GRCh38.primary_assembly.genome.chrom.sizes` | Tamaños cromosómicos usados en la conversión WGBS | No se verificó su contenido ni su concordancia con la FASTA |
| `cpgIslandExt.txt` | Anotación de islas CpG usada en la preparación WGBS | No se verificó su esquema ni sus coordenadas |
| Configuración y entornos | Imagen Bismark, referencias y herramientas UCSC declaradas en YAML | Los nombres y rutas fueron leídos estáticamente; no se verificó la instalación ni el contenido de las imágenes |
| `methylseq-4.2.0` | Distribución local identificada como nf-core/methylseq 4.2.0 | Los metadatos apuntan a esa versión; no se certificó que el árbol local sea idéntico al tag oficial |

Los informes mencionan también rutas heredadas o esperadas bajo `resources/`,
`infrastructure/containers/`, `storage/` y `app/multi_omic_data/`. La existencia,
contenido y correspondencia entre esos árboles no queda establecida por esta
auditoría documental.

## 3. Pipeline EPIC basado en SeSAMe

### Hallazgos estáticos

El diseño visible separa tres etapas: (i) recepción de un identificador de
muestra y búsqueda de IDAT bajo `storage/data/met/<ID>`, con una llamada a
SeSAMe mediante `openSesame(..., prep="QCDPB", func=getBetas)`
(`01_preprocess.R:17`, `01_preprocess.R:51`); (ii) cruce de beta-values con una
anotación EPIC por `probeID` (`02_annotate.R:42`, `02_annotate.R:81`); y (iii)
resumen descriptivo por gen (`03_report.R:65`). Se declaran RDS, tablas TSV y
un resumen por gen como productos.

El preset `QCDPB` delega en SeSAMe el preprocesamiento indicado. No se observan
en el script umbrales propios de detección, cobertura o exclusión de sondas; la
anotación conserva las sondas cuyo beta no sea `NA`. La anotación se describe
como hg38 (`02_annotate.R:20`), pero el contenido del manifest no fue leído.

### Inferencias y limitaciones

El flujo parece incompleto tal como fue revisado: el Snakefile solicita
`snakeconfig-methylation.yaml`, mientras que el YAML visible con nombre similar
es el de WGBS. El lanzador también construye rutas bajo un árbol
`app/multi_omic_data/...` que no coincide necesariamente con la distribución
actual. Además, el lanzador escribe repetidamente una única clave `samples` y
el Snakefile lee un solo `config['samples']['sample']`; esto podría hacer que un
bucle de varias muestras procese solo la última, pero requiere una ejecución
controlada para confirmarlo.

El resumen por gen no constituye análisis diferencial: no se observan diseño
experimental, contraste ni ajuste estadístico. La extensión `.rsd` usada para
algunos RDS es confusa, aunque no prueba por sí sola un fallo de lectura.

### Propuestas futuras

Antes de reutilizar este bloque habría que reconstruir una configuración mínima,
resolver las rutas desde una raíz única, comprobar el contrato de entrada IDAT y
manifest, fijar versiones de R/SeSAMe y añadir validaciones de sondas y build.
Estas acciones son propuestas; no se han realizado en este repositorio.

## 4. Pipeline WGBS basado en Bismark y Snakemake

### Hallazgos estáticos

El flujo visible acepta FASTQ pareados con nombres del tipo
`<muestra>_1.fastq.gz` y `<muestra>_2.fastq.gz` bajo `storage/data/<tipo>`.
La secuencia declarada es:

1. preparación del genoma de bisulfito con `bismark_genome_preparation`;
2. preparación de islas CpG mediante `awk`, `sort`, `bgzip` y `tabix`;
3. FastQC/MultiQC iniciales;
4. trimming pareado con Trim Galore 2.3.0 y QC posterior;
5. alineamiento Bismark;
6. deduplicación, ordenación e indexación;
7. extracción con `bismark_methylation_extractor`;
8. conversión de cobertura a BigWig y BEDmethyl.

Se declaran FASTQ recortados, informes QC, BAM/BAM deduplicado y ordenado,
informes de Bismark, M-bias, cobertura, BigWig y BEDmethyl comprimido/indexado.
El lanzador solicita recursos SLURM y ejecuta Snakemake con `-c 12` y `-j 16`;
las reglas declaran recursos como `cpus_per_task`, memoria y tiempo.

### Inferencias y problemas detectados

La configuración referencia GRCh38/`chrom.sizes`, `cpgIslandExt.txt` y una
FASTA bajo `resources/references/genome`, pero no se verificó que los contenidos
sean del mismo build ni que usen la misma convención cromosómica. Tampoco se
validan esquema de cobertura, coordenadas o semántica BEDmethyl antes de
aplicar `awk`. En la conversión, `$5+$6` se interpreta, bajo el esquema
documentado de Bismark, como cobertura total para el BigWig; el BEDmethyl
personalizado no conserva explícitamente todos los recuentos, contexto y hebra.
La semántica exacta debe verificarse contra las versiones reales de Bismark y
del consumidor.

Los informes señalan discrepancias que pueden impedir la ejecución o alterar el
alcance de las muestras: el bucle del lanzador parece redundante porque el
Snakefile obtiene todas las muestras; stdout se redirige dos veces y stderr no
queda capturado como se pretende; y se combinan recursos declarados con un
`-j 16` para un trabajo que solicita 12 CPUs sin un executor SLURM visible.
`samtools`, `bgzip` y `tabix` tampoco quedan asegurados uniformemente por los
entornos descritos.

No se ven umbrales automáticos de aceptación, filtrado por M-bias, validación de
FASTQ/referencias, comprobación de mapeo o concordancia entre BigWig, BEDmethyl
y los reportes. La presencia de `--comprehensive` no permite afirmar, sin
prueba, que todas las salidas tengan una única fila por dyada CpG.

## 5. Distribución local de nf-core/methylseq 4.2.0

### Hallazgos estáticos

El árbol local se identifica como nf-core/methylseq 4.2.0 por el manifiesto,
README, `modules.json` y la configuración (`nextflow.config:316–419`). El
workflow ofrece Bismark con Bowtie2 o HISAT2, BWA-Meth/MethylDackel, y una ruta
TAPS con Rastair; incluye FastQC, Trim Galore, MultiQC, samtools, Picard,
Qualimap y Preseq. Los outputs pueden incluir cobertura `.cov.gz`, BEDGraph,
llamadas por contexto, M-bias, BAM/BAI, informes de alineamiento, versiones y
trazas (`docs/output.md:261–289`, `docs/output.md:382–399`).

La entrada se basa en un samplesheet validado. Para la ruta **Bismark**, la
configuración base incluye `no_overlap=true`, `ignore_r2=2` e
`ignore_3prime_r2=2`; también controla parámetros de Bismark como
`--comprehensive` y `--CX`. Para la ruta **MethylDackel**, los parámetros
correspondientes son `all_contexts`, `merge_context`, `min_depth` y
`methyl_kit`; sus valores base descritos son, respectivamente, `false`,
`false`, `0` y `false`. No deben interpretarse como parámetros intercambiables
entre ambos llamadores. FastQC, trimming, MultiQC, Qualimap y Preseq son
configurables y no constituyen por sí mismos un umbral general de rechazo.

### Inferencias y cautelas de procedencia

Los metadatos son compatibles con la versión declarada, pero la carpeta no se
revisó como repositorio Git accesible. No puede certificarse que sea idéntica al
tag oficial ni descartarse personalización local. Tampoco se identificaron en
la auditoría referencias a DNMTools, MethPipe o una configuración específica de
CESGA/SLURM. Los perfiles remotos de nf-core/configs pueden introducir cambios
si no se fija una revisión.

## 6. Comparación de herramientas, metodologías, entradas, salidas y QC

| Dimensión | EPIC/SeSAMe | WGBS local/Bismark-Snakemake | nf-core/methylseq 4.2.0 |
| --- | --- | --- | --- |
| Medición | Array EPIC, beta por sonda | Secuenciación bisulfito, llamadas por citosina/contexto | WGBS y alternativas BWA-Meth/MethylDackel/TAPS |
| Entrada | IDAT + manifest EPIC | FASTQ pareados por convención de nombre | Samplesheet validado; single/paired-end y múltiples FASTQ |
| Orquestación | R + Snakemake | Snakemake | Nextflow DSL2, módulos y subworkflows |
| QC | SeSAMe `QCDPB`; sin umbrales locales visibles | FastQC/MultiQC antes y después; M-bias como producto | FastQC/Trim Galore/MultiQC; Qualimap/Preseq opcionales |
| Salidas | RDS, TSV anotado, resumen por gen | BAM, reportes Bismark, cobertura, BigWig, BEDmethyl | BAM/BAI, cobertura/BEDGraph, llamadas, reportes y trazas |
| Diferencial | No visible | No visible | No visible; MethylKit es formato de salida/postproceso |
| Reproducibilidad | Versiones R no fijadas en el bloque revisado | Imágenes/YAML, pero dependencias y rutas incompletas | Manifiesto, versiones, perfiles y reportes; procedencia local pendiente |

La tabla compara diseños declarados, no resultados. En particular, el BEDmethyl
personalizado de Snakemake no debe considerarse equivalente automáticamente al
de nf-core ni a la entrada de DNMTools.

## 7. Problemas técnicos y limitaciones metodológicas detectados

Los problemas transversales son: rutas relativas dependientes de `PWD` y de
`workflow.basedir`, configuraciones con nombres o árboles no concordantes,
dependencias no declaradas uniformemente, discrepancia entre recursos y
paralelismo, logs potencialmente incompletos y ausencia de validación de
referencias, coordenadas y esquemas.

Metodológicamente, los flujos producen llamadas o resúmenes descriptivos, pero
no implementan por sí mismos un análisis diferencial. La auditoría tampoco
permite confirmar procedencia de datos, build genómico, contenido de las
imágenes, versión efectiva de Bismark ni compatibilidad entre formatos.

## 8. Relación con nuestro pipeline epigenómico y el módulo de QC de DNMTools

El repositorio actual prepara y revisa datos de metilación por bisulfito en R,
con lectura por bloques de `.meth.gz`, QC por muestra, agregación y relación
con seguimiento clínico. El lector conserva las seis columnas de DNMTools,
incluidos `CpG` y `CpGx`, fracción, cobertura y posición original base 0; el QC
mantiene los contextos separados y calcula cobertura cero, mediana y porcentajes
con cobertura `>=5`, `>=10` y `>=20` ([docs/pruebas.md](pruebas.md)).

### Validación con datos reales de nuestro repositorio

La documentación registra una ejecución satisfactoria en FinisTerrae III sobre
nueve archivos reales: 251.991.927 registros, estado `COMPLETED`, código `0:0`
y todas las comprobaciones estructurales principales en `TRUE`. También se
documenta una validación con datos reales del formato DNMTools. Esta validación
comprueba la estructura y consistencia de esos archivos; **no verifica que
procedan de Bismark ni que un output
de Bismark sea aceptado por DNMTools**.

### Pruebas sintéticas ejecutadas

`docs/pruebas.md` documenta además pruebas sintéticas del lector, QC,
validación y exploración de `CpGx`, realizadas con fixtures y datos construidos.
Comprueban funciones y casos límite del código propio, pero no certifican la
procedencia, el build genómico ni la compatibilidad de los recursos externos.

### Inferencias y límite de compatibilidad

El WGBS auditado comienza en FASTQ y no tiene una regla de entrada para
`.meth.gz` de DNMTools. Una tabla Bismark solo sería candidata a integración
tras confirmar columnas, coordenadas, build, hebras, contexto, cobertura y
recuentos. No debe reconstruirse cobertura o conteo a partir de una fracción
sin una especificación explícita. La compatibilidad DNMTools--Bismark queda,
por tanto, pendiente.

## 9. Componentes potencialmente reutilizables

Son candidatos, sujetos a validación:

- la separación modular EPIC de preprocesamiento, anotación y resumen;
- FastQC/MultiQC, trimming y productos de alineamiento/deduplicación del flujo
  WGBS;
- la estructura de reglas y el inventario de artefactos, una vez corregidas
  rutas, dependencias y recursos;
- el uso de samplesheet validado, manifiesto de versiones, trace y DAG de
  nf-core;
- la exportación de resultados intermedios para una futura capa de QC.

No se propone importar directamente el BEDmethyl personalizado ni adaptar
automáticamente sus columnas a `read_dnmtools.R` o `qc_dnmtools.R`.

## 10. Decisiones provisionales y cuestiones pendientes de confirmar

### Decisiones documentales provisionales

1. Mantener los tres informes de auditoría como fuente de hallazgos estáticos y
   no presentarlos como inspección directa actual de los scripts originales.
2. Tratar SeSAMe, Bismark, Snakemake y nf-core/methylseq como diseños o recursos
   candidatos, no como componentes integrados del pipeline de este repositorio.
3. Considerar verificadas únicamente las pruebas propias descritas en
   `docs/pruebas.md`; no extender sus resultados a la procedencia, build o
   compatibilidad de los recursos externos.
4. Mantener separados los conceptos `CpG`, `CpGx`, citosina, dyada, cobertura y
   fracción hasta disponer de una especificación común.

### Cuestiones pendientes

- ¿La carpeta local coincide byte a byte con nf-core/methylseq 4.2.0 y qué
  modificaciones locales contiene?
- ¿Qué FASTA, build, nombres cromosómicos, `chrom.sizes` y anotación se usaron?
- ¿Qué versiones efectivas contienen las imágenes Bismark y Bioconductor?
- ¿Son válidos y reproducibles los paths Lustre, contenedores, módulos y
  perfiles SLURM?
- ¿Qué esquema exacto tienen los `.cov`, BEDGraph, BEDmethyl y `.meth.gz`, y
  cuáles son sus coordenadas, hebras y unidades?
- ¿Existe una correspondencia demostrable entre las llamadas de Bismark y el
  formato DNMTools, incluidos `CpGx` y la simetrización?
- ¿Qué umbrales de QC y qué unidad de análisis clínica deben adoptarse?

No se han ejecutado análisis, no se han instalado dependencias y no se han
modificado los informes originales, scripts ni pruebas. Este documento no
resuelve las cuestiones anteriores; las deja explícitamente como trabajo de
verificación posterior.
