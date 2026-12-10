# Fixtures y pruebas

Esta guía amplía el [README](../README.md). Todos los comandos se ejecutan desde
la **raíz del repositorio**, aunque este documento esté en `docs/`. Las rutas
de los enlaces son relativas a este documento. Prepara primero el entorno como
indica el README; las pruebas terminan con error si una comprobación falla.

## Archivos de entrada y resultados

Los [fixtures](../tests/fixtures/) se versionan para repetir las pruebas.
Las salidas que se quieran conservar van en `results/`, excluida de Git.
Las pruebas de exportación escriben archivos temporales, los releen y los borran.

| Fixture | Contenido |
| --- | --- |
| [muestra_a.tsv](../tests/fixtures/muestra_a.tsv) | Tres CpG: chr1:100, chr1:200 y chr1:300 |
| [muestra_b.tsv](../tests/fixtures/muestra_b.tsv) | Dos CpG: chr1:100 y chr1:300; chr1:200 está ausente |
| [methylkit_cytosine_report.tsv](../tests/fixtures/methylkit_cytosine_report.tsv) | Cuatro registros en formato `bismarkCytosineReport` |
| [methylkit_cytosine_report_b.tsv](../tests/fixtures/methylkit_cytosine_report_b.tsv) | Informe B para la demo: chr1:100 (2/8), chr1:300 (8/2), chr1:400 (0/9), conteos metilados/no metilados |
| [qc_samples.tsv](../tests/fixtures/qc_samples.tsv) | Manifiesto QC con columnas `sample_id` y `path` |
| [clinical_samples.tsv](../tests/fixtures/clinical_samples.tsv) | Correspondencia de tres muestras con dos pacientes |
| [clinical_followup.tsv](../tests/fixtures/clinical_followup.tsv) | Seguimiento por paciente con `time` y `event` |

## Demo integrada

[run_demo.R](../scripts/run_demo.R) conecta las funciones existentes de lectura,
QC, agregación regional, exportación y unión clínica. Se ejecuta con el comando
único del README. Crea y relee tres TSV en `results/demo/`; no usa salidas previas.
Cada ejecución reemplaza los tres archivos de esa carpeta.

[exportar_conteos_methylkit()](../scripts/methylkit_counts.R) adapta cada objeto
`methylRaw` a las columnas `chr`, `position`, `methylated`, `unmethylated` y
`coverage` que ya acepta el agregador. Usa `start` como posición, `numCs` y
`numTs` como conteos, sin cambiar coordenadas ni filtrar. Requiere `start=end`
y coordenadas únicas por cromosoma; rechaza posiciones repetidas entre hebras
en lugar de fusionarlas implícitamente. Los TSV intermedios son temporales.
La demo compara la conversión directamente con las columnas de los informes
originales y comprueba la suma de conteos frente a la cobertura.

Se usa umbral 10 tanto en QC como en regiones. La lectura inicial conserva
chr1:400 con cobertura 9, que se excluye después. A y A_2 reutilizan el informe
original; B tiene tres registros y carece de chr1:200. Los pacientes se asignan
con los fixtures clínicos existentes.

| Archivo | Muestra | Antes | Después | Excluidos | Mediana antes | Mediana después |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| qc.tsv | muestra_a | 4 | 3 | 1 | 11 | 12 |
| qc.tsv | muestra_b | 3 | 2 | 1 | 10 | 10 |
| qc.tsv | muestra_a_2 | 4 | 3 | 1 | 11 | 12 |

`region_methylation.tsv` y `clinical.tsv` contienen las tres filas regionales y
clínicas de la tabla de la prueba 08. La demo verifica todos los valores y el
orden de las columnas, el `0` de A en r_100, el `NA` de B en r_200_299 y el
`patient_id` correcto de cada muestra. `muestra_a_2` conserva `patient_01`.

## Conteos por CpG (prueba 02)

El [lector existente](../scripts/02_test_synthetic.R) espera las columnas `chr`,
`position`, `methylated`, `unmethylated` y `coverage`. Las posiciones son de
base 1; los conteos son enteros no negativos y deben sumar la cobertura.
El porcentaje es `100 * methylated / coverage`; con cobertura cero es `NA`.

| Posición | A: metiladas / cobertura | A: % | B: metiladas / cobertura | B: % |
| --- | --- | ---: | --- | ---: |
| chr1:100 | 0 / 10 | 0 | 2 / 10 | 20 |
| chr1:200 | 10 / 20 | 50 | Sin observación | NA |
| chr1:300 | 10 / 10 | 100 | 8 / 10 | 80 |

| Muestra | Posiciones | Cobertura total | Media | Mínimo | Máximo |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 3 | 40 | 13,3333 | 10 | 20 |
| B | 2 | 20 | 10 | 10 | 10 |

La media de cobertura usa solo posiciones presentes. Esta prueba usa únicamente
R base y puede ejecutarse sin activar `renv`:

```powershell
Rscript --vanilla scripts/02_test_synthetic.R
```

## Lectura con methylKit (prueba 03)

El fixture de methylKit no tiene cabecera. Sus siete columnas son cromosoma,
posición de base 1, hebra (`+`/`-`), lecturas metiladas, lecturas no metiladas,
contexto (`CG`) y contexto trinucleótido. Sigue `bismarkCytosineReport`,
documentado en la ayuda local de methylKit 1.38.0:
`help("methRead", package = "methylKit")`.

La [prueba de lectura](../scripts/03_test_methylkit.R) reutiliza
[leer_llamadas_methylkit()](../scripts/qc_methylkit.R), con `context = "CpG"`
y `mincov = 10` explícitos.

| Posición | Hebra | Metiladas | No metiladas | Cobertura | Resultado |
| --- | --- | ---: | ---: | ---: | --- |
| chr1:100 | + | 0 | 10 | 10 | Se conserva, 0 % |
| chr1:200 | + | 10 | 10 | 20 | Se conserva, 50 % |
| chr1:300 | - | 12 | 0 | 12 | Se conserva, 100 % |
| chr1:400 | + | 0 | 9 | 9 | Se excluye |

Comprueba cromosoma, coordenadas `start = end = position`, hebras, cobertura,
`numCs`, `numTs`, porcentajes y exclusión de chr1:400.

```powershell
Rscript scripts/03_test_methylkit.R
```

## QC por muestra y comando completo (pruebas 04 y 06)

[resumir_qc_methylkit()](../scripts/qc_methylkit.R) lee con **`mincov = 0`**
para conservar la cobertura 9 en el total previo al filtro. Después aplica
`coverage >= umbral_cobertura`. Cuenta registros CpG por hebra, sin fusionarlas.
Las medianas usan los registros presentes; si no quedan registros, son `NA`.

| sample | coverage_threshold | n_cpg_before | n_cpg_after | n_cpg_excluded | median_coverage_before | median_coverage_after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| synthetic_cpg | 10 | 4 | 3 | 1 | 11 | 12 |

Las coberturas antes son 10, 20, 12 y 9; después, 10, 20 y 12. La prueba 04
también comprueba los umbrales 9 y 21 y una fila por muestra.

```powershell
Rscript scripts/04_test_qc_methylkit.R
Rscript scripts/06_test_run_qc.R
```

El [comando QC](../scripts/run_qc.R) recibe tres argumentos: manifiesto TSV,
umbral entero no negativo y TSV de salida. El directorio de salida debe existir.
El manifiesto tiene exactamente las columnas `sample_id` y `path`, en ese orden,
y al menos una muestra. Sus rutas son absolutas o relativas al directorio del
manifiesto; la salida es relativa al directorio de ejecución. `sample` en la
salida conserva el `sample_id` de entrada. Se rechazan identificadores repetidos,
valores vacíos y archivos ausentes antes de procesar.

La [prueba 06](../scripts/06_test_run_qc.R) ejecuta el comando completo, relee
el TSV y verifica la tabla anterior, además de los errores por duplicados y
archivos ausentes. Para conservar un resultado individual:

```powershell
Rscript -e "dir.create('results', showWarnings = FALSE)"
Rscript scripts/run_qc.R tests/fixtures/qc_samples.tsv 10 results/qc_example.tsv
```

## Exploración con bsseq (prueba 05)

La [prueba de bsseq](../scripts/05_test_bsseq.R) crea un objeto `BSseq` de tres
posiciones por dos muestras usando la unión de coordenadas de A y B. `M`
contiene lecturas metiladas y `Cov` la cobertura total, sin filtro ni suavizado.

| Posición | M de A | Cov de A | M de B | Cov de B |
| --- | ---: | ---: | ---: | ---: |
| chr1:100 | 0 | 10 | 2 | 10 |
| chr1:200 | 10 | 20 | 0 | 0 |
| chr1:300 | 10 | 10 | 8 | 10 |

En A, chr1:100 tiene 0 % observado. En B, chr1:200 se representa sin lecturas
(`M = 0, Cov = 0`); `getMeth(type = "raw")` produce un valor no definido
(`NA`/`NaN`, reconocido con `is.na()`), sin imputar un porcentaje.
Se comprueban identificadores, coordenadas, matrices y totales por muestra.
La exploración se probó con bsseq 1.48.0, informa su versión y ruta y no instala
paquetes ni guarda el objeto en disco.

```powershell
Rscript scripts/05_test_bsseq.R
```

## Agregación regional y exportación (prueba 07)

[matriz_metilacion_regiones()](../scripts/region_methylation.R) recibe rutas
con nombres de muestra, regiones (`region_id`, `chr`, `start`, `end`) y un umbral.
Las regiones usan coordenadas de **base 1 con ambos límites incluidos** y pueden
solaparse. La matriz conserva los identificadores y su orden: muestras en filas,
regiones en columnas, porcentajes de 0 a 100.

| Región | Cromosoma | Inicio | Final |
| --- | --- | ---: | ---: |
| r_100_200 | chr1 | 100 | 200 |
| r_100 | chr1 | 100 | 100 |
| r_200_299 | chr1 | 200 | 299 |

Cada CpG con cobertura positiva y mayor o igual que el umbral tiene el mismo
peso. En A, para chr1:100–200, `(0 + 50) / 2 = 25 %`; sumar conteos daría
33,33 % y no es el cálculo utilizado. Un 0 % observado se conserva como `0`;
sin CpG válidos se devuelve `NA`, incluso con cobertura nula y umbral 0.

| sample_id | r_100_200 | r_100 | r_200_299 |
| --- | ---: | ---: | ---: |
| muestra_a | 25 | 0 | 50 |
| muestra_b | 20 | 20 | NA |

`exportar_metilacion_regiones()` reutiliza la agregación y escribe UTF-8, con
`sample_id` primero y las regiones en el orden de la matriz. Escribe los ausentes
como `NA`, sin columna extra de números de fila. `sample_id` está reservado y
no puede ser nombre de región en la exportación.

```powershell
Rscript scripts/07_test_region_methylation.R
```

La prueba comprueba la tabla completa, media no ponderada, cero observado,
ausencias, umbrales 15 y 21 y cobertura nula. Exporta a un TSV temporal y lo
relee para verificar IDs, nombres, orden, valores y representación de `0`/`NA`.
Para conservar un ejemplo, desde R abierto en la raíz:

```r
source("scripts/region_methylation.R")
archivos <- c(muestra_a = "tests/fixtures/muestra_a.tsv",
              muestra_b = "tests/fixtures/muestra_b.tsv")
regiones <- data.frame(
  region_id = c("r_100_200", "r_100", "r_200_299"),
  chr = rep("chr1", 3), start = c(100, 100, 200), end = c(200, 100, 299)
)
dir.create("results", showWarnings = FALSE)
exportar_metilacion_regiones(archivos, regiones, umbral_cobertura = 10,
                            salida = "results/region_methylation.tsv")
```

## Unión con seguimiento clínico (prueba 08)

[unir_metilacion_clinica()](../scripts/join_clinical.R) recibe el TSV regional,
la tabla de muestras y la de seguimiento. Une por `sample_id` y después por
`patient_id`, conservando una fila por muestra, el orden y toda la metilación.
La prueba genera el TSV mediante la exportación existente; los fixtures clínicos
tienen otro orden para comprobar que la unión usa identificadores.

| sample_id | patient_id | time | event | r_100_200 | r_100 | r_200_299 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| muestra_a | patient_01 | 12 | 1 | 25 | 0 | 50 |
| muestra_b | patient_02 | 24 | 0 | 20 | 20 | NA |
| muestra_a_2 | patient_01 | 12 | 1 | 25 | 0 | 50 |

`event = 1` indica evento y `event = 0`, censura. `time` no tiene unidad clínica
asignada en estos fixtures. A_2 reutiliza los conteos de A como segunda muestra
del mismo paciente. Conservar `patient_id` permite agruparlas en una futura
validación sin considerarlas pacientes independientes.

Se rechazan `sample_id` duplicados en metilación o muestras, `patient_id`
duplicados en seguimiento y muestras sin paciente o sin seguimiento. Repetir
`patient_id` en la tabla de muestras sí es válido. Las filas clínicas adicionales
no añaden muestras a la salida. La prueba comprueba todos esos casos y la
conservación de `0` y `NA`:

```powershell
Rscript scripts/08_test_join_clinical.R
```

## Borrador de importación

[01_import_methylkit.R](../scripts/01_import_methylkit.R) solo comprueba que
el archivo indicado existe. Para probarlo con un archivo disponible:

```powershell
Rscript scripts/01_import_methylkit.R tests/fixtures/methylkit_cytosine_report.tsv
```

Este comando no importa datos ni produce una tabla de resultados.

## Inventario de archivos (prueba 09)

[inventory_inputs.R](../scripts/inventory_inputs.R) recibe una carpeta y un TSV
de salida. Recorre las subcarpetas e incluye archivos ocultos. No abre archivos
de datos ni comprueba su integridad. Para inventariar los fixtures desde la raíz:

```powershell
Rscript -e "dir.create('results', showWarnings = FALSE)"
Rscript scripts/inventory_inputs.R tests/fixtures results/inventory.tsv
```

La salida contiene `relative_path` (relativa a la carpeta inventariada),
`size_bytes`, `apparent_type`, `type_is_tentative` y `classification_basis`.
El directorio de salida debe existir. Se excluye el propio TSV de salida si
está dentro de la carpeta de entrada, también al repetir una ejecución.
Una carpeta vacía produce solo la cabecera; una carpeta inexistente da error.

La clasificación usa únicamente el nombre del archivo, sin distinguir mayúsculas:

| Tipo aparente | Regla orientativa |
| --- | --- |
| `FASTQ` | Extensión `.fastq` o `.fq` |
| `BAM/CRAM` | Extensión `.bam` o `.cram`; los índices quedan como desconocidos |
| `informe_metilacion` | `.cov` o nombres como `cytosine_report`, `methylation_report`, `methylkit`, `myCpG` o Bismark con `coverage`/`report` |
| `tabla_metadatos` | `.tsv`, `.csv` o `.txt` con palabras como `sample`, `patient`, `clinical`, `metadata`, `manifest`, `followup`, `phenotype`, `cohort`, `metadatos`, `muestra`, `paciente` o `seguimiento` |
| `desconocido` | Sin coincidencia; incluye tablas de nombre genérico |

Se permite un sufijo de compresión `.gz`, `.bz2` o `.xz`. Las coincidencias
se evalúan en el orden de la tabla. Todo tipo deducido se marca con
`type_is_tentative = TRUE` y `classification_basis = "nombre/extension"`;
para desconocidos se indica `FALSE` y `"sin coincidencia"`. Ninguna etiqueta
confirma que el contenido sea válido ni establece el formato de importación EMN.

La prueba crea archivos ficticios con tamaños conocidos, ejecuta el comando
completo y relee el TSV. Comprueba rutas y tamaños, las cuatro categorías,
desconocidos, extensión en mayúsculas, compresión, subcarpetas con espacios,
archivos ocultos, repetición sin incluir la salida y carpeta vacía:

```powershell
Rscript scripts/09_test_inventory_inputs.R
```

## Lectura DNMTools 1.5.1 (prueba 10)

[leer_meth_dnmtools()](../scripts/read_dnmtools.R) lee directamente un
`.meth.gz` mediante `gzfile()`, sin descomprimirlo a disco y usando solo R base.
Omite las líneas de cabecera `#` y lee seis columnas separadas por espacios o
tabuladores: `chr`, `position0`, `strand`, `context`, `methylation_fraction` y
`coverage`. `position0` conserva la coordenada original de base 0.

Conserva todos los contextos, incluidos `CpG` y `CpGx` sin normalizarlos, ambas
hebras, la fracción numérica original (0 a 1) y la cobertura original, incluso
cero. No filtra por cobertura, no calcula porcentajes ni reconstruye conteos
metilados a partir de fracciones que pueden estar redondeadas.

Desde R abierto en la raíz:

```r
source("scripts/read_dnmtools.R")
ruta <- "tests/fixtures/dnmtools_1.5.1.meth.gz"
vista <- leer_meth_dnmtools(ruta, n_filas = 2)
datos <- leer_meth_dnmtools(ruta, posicion_base1 = TRUE)
```

`n_filas` limita los registros de datos, sin contar comentarios; por defecto
`Inf` lee todos, y `0` devuelve una tabla vacía con las columnas tipadas.
La lectura limitada solo valida las filas leídas. No carga todo el gzip para
seleccionar las primeras filas. `posicion_base1 = TRUE` añade `position` como
`position0 + 1`, conservando las seis columnas originales. Esta coordenada
sirve para comparar con regiones de base 1 y límites inclusivos. El lector
no conecta automáticamente los `.meth.gz` al agregador existente, que espera
tablas de conteos; no se deben inventar conteos a partir de estas fracciones.

El [fixture comprimido](../tests/fixtures/dnmtools_1.5.1.meth.gz) es sintético:
tiene dos cabeceras `#` y los cinco registros siguientes, sin datos reales.

| chr | position0 | strand | context | methylation_fraction | coverage | position opcional |
| --- | ---: | --- | --- | ---: | ---: | ---: |
| chr1 | 0 | + | CpG | 0 | 10 | 1 |
| chr1 | 99 | - | CpGx | 0.333333 | 7 | 100 |
| chr1 | 100 | + | CHH | 0.125 | 8 | 101 |
| chr2 | 199 | - | CpG | 1 | 12 | 200 |
| chr2 | 299 | + | CpGx | 0 | 0 | 300 |

La [prueba 10](../scripts/10_test_dnmtools.R) comprueba la firma gzip, las
cabeceras, todas las columnas y valores, límites de 0, 1, 2 y 100 filas y el
rechazo de límites inválidos. Verifica que la coordenada de base 1 es la
original más 1 para ambas hebras: la región chr1:100–100 incluye únicamente
el registro original chr1:99. Se ejecuta desde la raíz sin dependencias:

```powershell
Rscript --vanilla scripts/10_test_dnmtools.R
```

## QC DNMTools por bloques (prueba 11)

### Resumen de los TSV de QC

[summarize_qc_dnmtools.R](../scripts/summarize_qc_dnmtools.R) recibe la carpeta
con resultados y la ruta de un TSV de salida. Lee los archivos `*.qc.tsv` del
primer nivel y escribe una fila por archivo. Usa las columnas generadas por
`run_qc_dnmtools.R`: cuenta `CpG` y `CpGx`, calcula el porcentaje de `CpGx`
sobre ambos y conserva, para cada contexto, la mediana de cobertura y los
porcentajes con cobertura `>=5`, `>=10` y `>=20`. Un contexto ausente tiene
recuento `0` y métricas `NA`. El mensaje final contiene `TSV resumidos: N` para
hacer visible si el lote está incompleto.

Comando de producción:

```powershell
Rscript --vanilla scripts/summarize_qc_dnmtools.R results results/dnmtools_qc_summary.tsv
```

La prueba usa dos TSV sintéticos, uno con `CpG` y otro sin `CpGx`, y comprueba
los `NA` del contexto ausente, los conteos, la mediana, los porcentajes y el
recuento de dos archivos:

```powershell
Rscript --vanilla scripts/12_test_summarize_qc_dnmtools.R
```

[run_qc_dnmtools.R](../scripts/run_qc_dnmtools.R) recibe un `.meth.gz`, un TSV
de salida y, opcionalmente, las líneas por bloque (por defecto 100000).
La carpeta de salida debe existir. Solo requiere R base; usar `--vanilla`
evita activar `renv`, también en el CESGA.

```powershell
Rscript --vanilla scripts/11_test_qc_dnmtools.R
Rscript -e "dir.create('results', showWarnings = FALSE)"
Rscript --vanilla scripts/run_qc_dnmtools.R tests/fixtures/dnmtools_1.5.1.meth.gz results/dnmtools_example.qc.tsv 2
```

[qc_meth_dnmtools()](../scripts/qc_dnmtools.R) mantiene abierta una conexión
`gzfile()` y lee bloques de líneas físicas con `readLines()`. Las cabeceras
`#` y líneas vacías no cuentan como registros; un bloque solo de comentarios
no termina la lectura. Cada bloque usa la misma interpretación y validación
de seis columnas del [lector existente](../scripts/read_dnmtools.R).
No modifica coordenadas, fracciones, coberturas ni contextos. Cuenta registros
por hebra sin fusionarlos, sin eliminar duplicados y sin filtrar coberturas.
Todos los contextos presentes tienen una fila, ordenada por nombre; `CpG` y
`CpGx` siguen siendo distintos. Un archivo sin registros produce error.

Por contexto se acumula un histograma disperso `cobertura -> frecuencia`.
La memoria depende de las líneas por bloque y de la cantidad de coberturas
distintas por contexto, no del número total de registros ni del valor máximo
de cobertura. No se concatenan bloques ni se expanden frecuencias a registros.
Ordenando las coberturas y sumando frecuencias se localizan los rangos
`floor((n + 1) / 2)` y `floor(n / 2) + 1`. Su media es la mediana exacta:
un valor central para n impar o la media de los dos centrales para n par.
No es una media de medianas de bloques.

Las columnas del TSV son:

| Columna | Definición |
| --- | --- |
| `context` | Etiqueta original del contexto |
| `n_records` | Número de registros de ese contexto |
| `n_zero_coverage` | Número con cobertura igual a cero |
| `median_coverage` | Mediana exacta, incluidos los ceros |
| `pct_coverage_ge5` | `100 * n(coverage >= 5) / n_records` |
| `pct_coverage_ge10` | `100 * n(coverage >= 10) / n_records` |
| `pct_coverage_ge20` | `100 * n(coverage >= 20) / n_records` |

Los tres umbrales son exploratorios. El denominador incluye los registros con
cobertura cero. El fichero de salida se escribe sin números de fila y solo
después de completar la lectura y validar las métricas. Se relee para verificar
columnas y valores; un TSV previo se reemplaza tras un cálculo correcto.
Una entrada inválida no reemplaza el TSV anterior. El modo de comprobación
independiente valida estructura, contextos únicos, conteos y rangos numéricos:

```powershell
Rscript --vanilla scripts/run_qc_dnmtools.R --verificar results/dnmtools_example.qc.tsv
```

La [prueba 11](../scripts/11_test_qc_dnmtools.R) usa el fixture existente:

| context | Coberturas a mano | n_records | n_zero_coverage | median_coverage | pct_coverage_ge5 | pct_coverage_ge10 | pct_coverage_ge20 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CHH | 8 | 1 | 0 | 8 | 100 | 0 | 0 |
| CpG | 10, 12 | 2 | 0 | 11 | 100 | 100 | 0 |
| CpGx | 7, 0 | 2 | 1 | 3.5 | 50 | 0 | 0 |

Prueba bloques de 1, 2, 3 y 100 líneas y comprueba la misma tabla releída.
Incluye un bloque solo de cabeceras, contextos repartidos entre bloques y un
último bloque incompleto. Casos complementarios comprueban frecuencias
repetidas, mediana impar, coberturas exactamente 5, 10 y 20, porcentajes no
enteros, tamaño de bloque inválido, error en un bloque posterior, archivo sin
registros y TSV inválido. Ejecuta el comando real y verifica su código de
salida, el nombre del archivo y el error registrado.

### Envío a FinisTerrae III

## Validación de archivos DNMTools simetrizados

[validate_dnmtools.R](../scripts/validate_dnmtools.R) reutiliza el lector base
existente para validar los seis campos de cada registro, pero conserva y
compara las cabeceras cromosómicas. Lee todos los archivos sincronizadamente
por bloques, de modo que no carga simultáneamente ningún archivo completo.
Compara `chr`, `position0` y `strand` en el mismo orden e ignora `context`,
porque `CpG/CpGx` puede variar. También comprueba duplicados, orden de
posiciones dentro de cada cromosoma, límites base 0 (`0 <= position0 < length`)
y que todos los registros estén en `+`. No filtra cobertura ni elimina
registros.

### Ejecucion real del validador DNMTools en FinisTerrae III

El validador se ejecuto satisfactoriamente sobre los nueve archivos reales del
proyecto EMN en FinisTerrae III:

| Campo | Resultado |
| --- | --- |
| Job ID | `12299959` |
| Fecha | `03/12/2026` |
| R | `4.0.4` |
| Estado | `COMPLETED` |
| ExitCode | `0:0` |
| Tiempo | `00:23:41` |
| RAM solicitada | `1 GB` |
| MaxRSS | `454564 K` (aprox. `444 MiB`) |
| Muestras | `9` |
| Registros por muestra | `27.999.103` |
| Registros procesados | `251.991.927` |

El informe generado fue
`results/validation_dnmtools_primera_pasada/dnmtools_validation.tsv`. Las
nueve muestras presentan `TRUE` en `chromosome_headers_identical`,
`coordinates_identical`, `positions_ordered`, `positions_in_bounds`,
`all_positive_strand` y `overall_ok`; `duplicate_coordinates` es `FALSE`,
`duplicate_check_complete` es `TRUE`, y `error` y `limitation` estan vacios en
todos los registros.

La primera ejecucion, el job `12299559`, fallo por el reconocimiento incorrecto
de cabeceras cromosomicas sin prefijo `chr`. El problema se resolvio con la
aceptacion de cabeceras como `#1 longitud`, el orden cromosomico definido por
la cabecera y las pruebas de regresion posteriores, que reproducen el formato
real y la transicion de cromosomas `9` a `10`.

Esta validacion demuestra la compatibilidad estructural de las muestras: sus
cabeceras, coordenadas, orden, limites y hebras son consistentes. No confirma
por si sola la identidad exacta del genoma de referencia ni la interpretacion
biologica de `CpGx`.

La implementacion acepta las cabeceras reales `#1 longitud` y tambien
`#chr1 longitud`. El orden cromosomico se toma de la cabecera, por lo que la
transicion `9` a `10` no se compara lexicograficamente. Los bloques contienen
exactamente el numero pedido de registros de datos; comentarios y lineas vacias
no consumen el limite y los excedentes pasan al bloque siguiente.

Si el archivo esta desordenado o tiene un fallo de lectura, el informe usa
`duplicate_coordinates=NA`, `duplicate_check_complete=FALSE` y explica la
limitacion en `limitation`; no certifica una ausencia de duplicados que no
pueda demostrarse. Los errores se conservan en `error` cuando es posible
generar el informe.

```powershell
Rscript --vanilla scripts/13_test_validate_dnmtools.R
Rscript --vanilla scripts/validate_dnmtools.R carpeta_con_meth salida.tsv 100000
```

La prueba cubre un caso positivo y casos negativos de duplicado, hebra negativa,
límite cromosómico y cabecera discordante. El lanzador para FinisTerrae III es
[validate_dnmtools_ft3.slurm](../scripts/validate_dnmtools_ft3.slurm):

```bash
sbatch --time=00:30:00 --mem=4G scripts/validate_dnmtools_ft3.slurm "/ruta/a/entrada" "/ruta/a/salida"
```

Busca `*_sym_CpG.meth.gz` en el primer nivel y escribe
`dnmtools_validation.tsv` en la carpeta de salida. El trabajo termina con
código no cero si alguna comprobación falla.

Desde la raíz del clon actualizado, con el entorno R ya cargado y `Rscript`
en `PATH` (el mismo entorno que se usó en la inspección real):

```bash
sbatch --time=02:00:00 --mem=4G scripts/qc_dnmtools_ft3.slurm "/ruta/a/entrada" "/ruta/a/salida"
```

Las rutas entre comillas son marcadores que debes sustituir, no rutas del
CESGA. Tiempo y memoria se ajustan mediante las opciones de `sbatch`, antes
del nombre del script; son obligatorios según la
[documentación de CESGA](https://cesga-docs.gitlab.io/ft3-user-guide/batch_memory.html).
El script no fija usuario, rutas del CESGA, módulos/versiones de R, partición
ni QOS. Si necesitas localizar el módulo disponible, consulta `module spider R`
y carga el que corresponda antes del envío, como explica la
[guía de módulos](https://cesga-docs.gitlab.io/ft3-user-guide/FAQ.html).

[qc_dnmtools_ft3.slurm](../scripts/qc_dnmtools_ft3.slurm) solicita un nodo,
una tarea y una CPU. Busca solo en la carpeta indicada, sin recursión, los
archivos `*_sym_CpG.meth.gz`, en orden de expansión del shell. Procesa uno,
comprueba que su TSV existe, no está vacío y supera la verificación de QC;
solo entonces sigue con los demás, aplicando la misma comprobación a todos.
Genera `<nombre_sin_.meth.gz>.qc.tsv` por archivo. Crea la carpeta de salida,
acepta espacios en las rutas y falla si no hay entradas coincidentes.

El log `qc-dnmtools-<jobid>.log`, en la raíz desde la que se envía, combina
stdout y stderr e incluye cada archivo procesado, confirmación del primero,
recuento de registros/contextos/bloques y el error con nombre del archivo si
algo falla. El trabajo termina con código no cero ante el primer fallo;
los TSV ya completados se conservan y no se inician los archivos restantes.
La verificación no permite continuar por la mera existencia de un TSV antiguo:
debe terminar correctamente el comando QC actual. Si se agota el tiempo o
Slurm cancela el trabajo, revisa además el estado del planificador.
Tras una primera ejecución real se puede consultar `seff <jobid>` para orientar
los siguientes valores de tiempo y memoria. La ejecución en Slurm requiere
el CESGA; la prueba local verifica el cálculo y el comando de R. También se
comprobó el script con Bash y R locales: tres archivos en secuencia, rutas
con espacios y parada en el segundo archivo inválido sin procesar el tercero.
## Caracterización exploratoria de CpGx

[explore_cpgx.R](../scripts/explore_cpgx.R) procesa exactamente nueve archivos
`*_sym_CpG.meth.gz` en una única pasada sincronizada por bloques. En cada bloque
comprueba `chr`, `position0` y `strand` frente al primer archivo y actualiza
contadores vectorizados, matrices de contingencia, histogramas dispersos de
cobertura y tablas cromosómicas. No conserva registros individuales en memoria,
no filtra coberturas, no reclasifica `CpGx` y no reconstruye conteos de
metilación.

Las categorías de contexto son `CpG` exacto, `CpGx` y otros contextos. Los
contextos inesperados se escriben en `unexpected_contexts.tsv`. Las salidas
principales son `run_metadata.tsv`, `coordinate_audit.tsv`,
`sample_marginals.tsv`, `presence_distribution.tsv`,
`pairwise_concordance.tsv`, `independence_reference_k.tsv`,
`coverage_context.tsv`, `chromosome_context.tsv`,
`chromosome_coverage_context.tsv`, `sample_summary.tsv`, `unexpected_contexts.tsv`
y `invariants.tsv`.

En `coverage_context.tsv`, `pct_cpgx_of_cpg_total` y
`pct_cpg_exact_of_cpg_total` usan como denominador `CpG + CpGx` dentro de la
muestra y el intervalo. `pct_context_of_all` usa todos los contextos presentes.
En `chromosome_context.tsv`, los porcentajes análogos usan `CpG + CpGx` dentro
de la muestra y el cromosoma. Denominadores nulos se representan como `NA`.

La columna `jaccard_independence_reference` es una referencia calculada a partir
de las proporciones marginales, no una esperanza exacta del Jaccard observado.
El acuerdo total de referencia se calcula como
`p_i*p_j + (1-p_i)*(1-p_j)`. La distribución de 0–9 muestras usa una
Poisson-binomial y se verifica que sus probabilidades suman uno con tolerancia
`1e-10`.

La publicación es transaccional: la carpeta de salida debe ser nueva, todos los
TSV se calculan en una carpeta temporal y solo se renombra al final si las
invariantes pasan. Un fallo no deja resultados analíticos publicados.

La prueba sintética cubre bloques pequeños, límites de cobertura, presencia,
Jaccard e independencia, la tabla cruzada cromosoma-cobertura-contexto,
contextos inesperados, denominadores nulos y el rechazo de una salida existente:

```powershell
Rscript --vanilla scripts/14_test_explore_cpgx.R
```

### Corrección de porcentajes y regresiones

En la primera ejecución real del módulo exploratorio sobre nueve muestras de
FinisTerrae III se observó que `pct_cpg` y `pct_cpgx` de
`sample_marginals.tsv` repetían el porcentaje de la primera muestra, y que
`pct_loci` de `presence_distribution.tsv` repetía el porcentaje de la primera
fila de cada `context_set`. Los recuentos eran distintos y las siete
invariantes existentes seguían siendo `TRUE` porque comprobaban recuentos,
contingencias y normalizaciones, pero no la reconstrucción fila a fila de los
porcentajes.

La causa era `percent_or_na()`: `ifelse(den == 0, ...)` recibía una condición
escalar cuando el denominador era escalar, por lo que `ifelse()` devolvía un
único elemento y el `data.frame` lo reciclaba. La función se corrigió para
reciclar explícitamente numerador y denominador solo cuando sus longitudes son
compatibles, devolver `NA` para denominadores cero o `NA`, conservar vectores
vacíos compatibles y rechazar longitudes incompatibles.

Las salidas directamente afectadas son `sample_marginals.tsv` y
`presence_distribution.tsv`. Los cálculos de `coverage_context.tsv` y
`chromosome_context.tsv` también quedaron cubiertos por invariantes fila a
fila. `pairwise_concordance.tsv` e `independence_reference_k.tsv` no usan el
helper, pero ahora se comprueban sus fórmulas, rangos y normalización.

Las regresiones unitarias se ejecutan con:

```powershell
Rscript --vanilla scripts/15_test_percent_or_na.R
```

Cubren numeradores y denominadores escalares o vectoriales, ceros y `NA`
intercalados, vectores vacíos y longitudes incompatibles. Incluyen además una
comprobación mutante de la implementación original para demostrar que el caso
vectorial habría fallado antes de la corrección. La prueba de integración de
[`14_test_explore_cpgx.R`](../scripts/14_test_explore_cpgx.R) ahora exige
porcentajes diferentes entre muestras y filas y verifica sus valores esperados.

Estado de validación de esta corrección:

- Superados con R 4.6.2: `15_test_percent_or_na.R`, `14_test_explore_cpgx.R`
  y los tests sintéticos 02, 03, 04, 05, 07, 08, 10, 11, 12 y 13.
- Los tests 06 y 09 no se completaron en el entorno local por problemas al
  lanzar subprocesos R y por permisos del caché global de `renv`.
- Sigue pendiente validar con R 4.0.4 en CESGA/FinisTerrae III.
- Los resultados reales de la primera pasada no se modificaron y deben
  regenerarse después de revisar esta corrección.

Las nuevas invariantes de `invariants.tsv` comprueban coherencia porcentual
fila a fila, límites `[0, 100]`, acuerdo observado y esperado, Jaccard e
intervalos de probabilidad, usando tolerancia `1e-10` para valores decimales.
No se modifican los datos originales ni los resultados de la ejecución real;
la validación sobre esos datos queda pendiente de una nueva ejecución
explícita.

El lanzador para FinisTerrae III solicita una CPU y los recursos iniciales
aprobados:

```bash
sbatch --time=02:00:00 --mem=4G scripts/explore_cpgx_ft3.slurm "/ruta/a/entrada" "/ruta/a/salida_nueva"
```

Los logs `explore-cpgx-<jobid>.log` están excluidos por `.gitignore`. La
ejecución real del validador con job `12299959`, incluidos sus recursos, MaxRSS
y resultados, está documentada en esta sección de `docs/pruebas.md`; la
auditoría metodológica correspondiente se mantiene en
[auditoria_dnmtools_CpGx.md](auditoria_dnmtools_CpGx.md).

## QC exploratorio de valores de metilación

[`qc_methylation.R`](../scripts/qc_methylation.R) procesa cada archivo
`*_sym_CpG.meth.gz` independientemente y por bloques. No exige nueve muestras ni
sincroniza coordenadas entre archivos. Reutiliza el lector y validador de
DNMTools por bloques de [`validate_dnmtools.R`](../scripts/validate_dnmtools.R),
los intervalos de cobertura y los acumuladores auxiliares de
[`explore_cpgx.R`](../scripts/explore_cpgx.R). Solo usa R base.

Para cada muestra se generan tres conjuntos de contexto: `CpG`, `CpGx` y
`both` (`CpG + CpGx`). `CpGx` conserva su etiqueta original y no se interpreta
como mutación confirmada. Los contextos distintos de esos dos se excluyen de
las estadísticas principales y se notifican en `unexpected_contexts.tsv`.

La cobertura cero se cuenta, pero se excluye de todas las estadísticas de
metilación. En particular, no se interpreta como valor de metilación cero.
Las proporciones de valores exactos `0`, intermedios (`0 < fraction < 1`) y
exactos `1` usan como denominador los registros con cobertura positiva. El
porcentaje de cobertura cero usa como denominador todos los registros del
contexto. Si un grupo no tiene cobertura positiva, sus medias y porcentajes de
categorías son `NA`.

La media por locus es la media aritmética de `methylation_fraction` entre
loci cubiertos. La media ponderada es
`sum(methylation_fraction * coverage) / sum(coverage)` y representa el peso de
las lecturas; se documenta como aproximación cuando las fracciones de entrada
están redondeadas. Los histogramas usan intervalos fijos de anchura `0.01`,
con `exact_0` y `exact_1` separados explícitamente. No se calculan medianas de
metilación ni estadísticas por cromosoma en este módulo.

Las salidas son:

- `sample_methylation_summary.tsv`: una fila por muestra y contexto, con
  conteos, cobertura, medias y categorías;
- `methylation_distribution.tsv`: histograma por muestra y contexto;
- `methylation_by_coverage.tsv`: las mismas estadísticas por intervalo de
  cobertura (`0`, `1_4`, `5_9`, `10_19`, `20_49`, `50_99`, `ge100`);
- `methylation_distribution_by_coverage.tsv`: histograma estratificado por
  contexto e intervalo de cobertura;
- `unexpected_contexts.tsv`: contextos no pertenecientes a `CpG` o `CpGx`;
- `run_metadata.tsv`: versión de R, tamaño de bloque, definición de bins y
  denominadores;
- `invariants.tsv`: comprobaciones independientes de particiones, sumas,
  porcentajes y coherencia `both = CpG + CpGx`.

La prueba sintética [`16_test_qc_methylation.R`](../scripts/16_test_qc_methylation.R)
comprueba medias ponderadas y no ponderadas con valores calculados
independientemente, cobertura cero, grupos sin cobertura positiva, categorías,
lÃ­mites de bins, coherencia entre contextos, contextos inesperados, una y
varias muestras, varios tamaños de bloque, porcentajes vectoriales, entradas
inválidas y publicación transaccional:

```powershell
Rscript --vanilla scripts/16_test_qc_methylation.R
```

### RevisiÃ³n crÃ­tica previa al commit

Se revisaron [`qc_methylation.R`](../scripts/qc_methylation.R) y
[`16_test_qc_methylation.R`](../scripts/16_test_qc_methylation.R), y se
ejecutaron las pruebas sintÃ©ticas relacionadas con R 4.6.2 local:

| Prueba | Resultado |
| --- | --- |
| `10_test_dnmtools.R` | OK |
| `11_test_qc_dnmtools.R` | OK |
| `12_test_summarize_qc_dnmtools.R` | OK |
| `13_test_validate_dnmtools.R` | OK |
| `14_test_explore_cpgx.R` | OK |
| `15_test_percent_or_na.R` | OK |
| `16_test_qc_methylation.R` | OK |

### Estado final de la correcciÃ³n

Las dos correcciones aprobadas quedan aplicadas: las invariantes usan una
referencia independiente y el contrato estructural de entradas simetrizadas se
comprueba antes de publicar resultados. Las pruebas negativas de medias,
porcentajes, histogramas y estructura pasan. Este estado sustituye cualquier
nota anterior de puntos pendientes en esta secciÃ³n.
| `git diff --check` | OK; solo aviso de conversiÃ³n LF/CRLF de Git en este entorno |

La correcciÃ³n posterior a esta revisiÃ³n aÃ±adiÃ³ una referencia independiente
por bloque para medias, denominadores, categorÃ­as e histogramas, y comprobÃ³
las mismas estadÃ­sticas por intervalo de cobertura. TambiÃ©n aÃ±adiÃ³ pruebas
negativas que alteran deliberadamente una media, un porcentaje o un recuento
histogramado; las tres son rechazadas por las invariantes.

El mÃ³dulo ahora rechaza archivos simetrizados desordenados, fuera de rango o
con hebra negativa antes de publicar resultados. La hebra positiva es un
requisito explÃ­cito del contrato `*_sym_CpG.meth.gz`; no se presenta como una
regla para cualquier formato DNMTools genÃ©rico.

La prueba nueva comprueba medias independientes por locus y ponderada,
cobertura cero, grupos sin cobertura positiva, extremos y bins, coherencia de
`CpG`, `CpGx` y `both`, contextos inesperados, una y varias muestras,
varios tamaÃ±os de bloque, porcentajes vectoriales, entradas invÃ¡lidas y
publicaciÃ³n transaccional.

La revisiÃ³n inicial detectÃ³ dos puntos pendientes antes del commit; ambos se
resolvieron posteriormente y se volvieron a probar:
del mÃ³dulo comparan principalmente tablas derivadas con los mismos
acumuladores internos y no verifican de forma independiente las fÃ³rmulas de
las medias; ademÃ¡s, el mÃ³dulo actualiza el estado estructural del lector, pero
no falla al finalizar si ese estado marca archivo desordenado, coordenadas
fuera de rango o hebra negativa. Estos puntos no se modificaron durante la
revisiÃ³n; deben resolverse y probarse antes de considerar definitivo el
mÃ³dulo.

No se ejecutaron datos reales ni se creÃ³ el lanzador SLURM propuesto. La
certificaciÃ³n efectiva con R 4.0.4 en CESGA queda pendiente.

Resultado local real: **superado** con `R 4.6.2` (`Rscript.exe`), sin paquetes

Estado final de la revisiÃƒÂ³n: las dos correcciones aprobadas quedan aplicadas
en el cÃƒÂ³digo y verificadas por las pruebas negativas de medias, porcentajes,
histogramas y estructura. No se ejecutaron datos reales ni se realizÃƒÂ³ commit
o push.
adicionales. La prueba procesó bloques de 1 y 100 registros y verificó las
salidas de una entrada con dos muestras, además de casos de cobertura cero y
entrada inválida. R 4.0.4 no está instalado en este entorno; la ejecución en
CESGA queda pendiente para certificar la compatibilidad efectiva con esa
versión.

## Ejecucion real del QC en FinisTerrae III

Esta ejecucion fue realizada por el usuario sobre las nueve muestras reales;
no se repitio localmente. Commit `a6aefae`, job `12465915`, R `4.0.4`, estado
`COMPLETED` con exit code `0`, tiempo `01:46:32`, memoria solicitada/utilizada
`1 GB`/`245,05 MB`, CPU `99,53 %`, bloque `100.000`, y `153/153` invariantes
superadas. Se procesaron nueve muestras de `27.999.103` registros cada una,
sin contextos inesperados. Resultados: `results/qc_methylation_primera_pasada`.

## Pruebas del modulo de visualizacion del QC

Se creo [`plot_qc_methylation.R`](../scripts/plot_qc_methylation.R), que lee
unicamente las cuatro tablas resumidas del QC, usa R base y no relee archivos
`.meth.gz`. Normaliza por loci con cobertura positiva de cada grupo y deja NA
los grupos sin observaciones. Las etiquetas genericas (`sample_01`, etc.) se
asignan por orden lexicografico reproducible de las muestras.

La prueba sintetica [`17_test_plot_qc_methylation.R`](../scripts/17_test_plot_qc_methylation.R)
se ejecuto localmente con R 4.6.2:

```powershell
Rscript --vanilla scripts/17_test_plot_qc_methylation.R
```

Resultado real: **OK**. Genero las 12 figuras esperadas en PDF y PNG,
comprobo normalizacion global y estratificada, orden de intervalos, cobertura
cero, grupos vacios, NA, claves repetidas, columnas ausentes y rechazo de
sobrescritura. Solo aparecieron avisos de locale de R; no hubo errores ni
dependencias adicionales.

No se ejecutaron datos reales durante esta implementacion ni se creo un script
SLURM de visualizacion. La compatibilidad efectiva con R 4.0.4 debe
confirmarse en CESGA; el codigo usa exclusivamente funciones de R base.

## Revision visual del modulo de figuras

Se generaron figuras con datos sinteticos y se inspeccionaron visualmente los
seis PNG principales: distribucion global, comparacion CpG/CpGx, medias,
medias por cobertura, extremos y mapa de calor. La primera inspeccion detecto
ejes duplicados en los histogramas; se corrigio suprimiendo los ejes por
defecto cuando se dibujan los ejes numericos personalizados. La segunda
inspeccion confirmo titulos, leyendas, escalas, orden de cobertura, ausencia de
recortes y orientacion cobertura-fraccion correcta en los mapas de calor.

El entorno no tenia `pdftoppm` ni `pdfinfo`, y el visor integrado no permitio
abrir el PDF temporal por restricciones de carpeta confiable. Por ello, no se
afirma una inspeccion directa de paginas PDF; los PDF de figuras simples usan
el mismo codigo de dibujo que los PNG y el PDF multipagina de mapas usa la
misma funcion que el PNG-resumen.

En Unix, la generacion PNG usa `cairo-png` y requiere que
`capabilities("cairo")` sea verdadera. PDF no requiere interfaz grafica ni
servidor X.

## Revision grafica posterior

Se actualizaron unicamente las representaciones de
[`plot_qc_methylation.R`](../scripts/plot_qc_methylation.R); no se modificaron
`qc_methylation.R`, las tablas ni los calculos numericos. Las distribuciones
ahora conectan bins consecutivos sin suavizado y marcan `exact_0` y `exact_1`
con simbolos distintos. Se sustituyo `rainbow` por una paleta HCL
determinista, se adaptaron los limites de la figura de medias al rango
observado y se mejoraron las etiquetas de cobertura.

Los mapas de calor mantienen una escala comun cuyo limite superior es el
maximo porcentaje observado en todas las combinaciones muestra-contexto-
cobertura. Aplican unicamente a la representacion la transformacion
monotona `log1p(p)/log1p(max)`, donde `p` es el porcentaje original y `max`
es ese maximo comun. La leyenda sigue mostrando porcentajes originales,
indica la transformacion y explicita que el gris representa frecuencia cero
y el blanco representa grupos sin observaciones. No se recortan ni saturan
porcentajes; si los extremos dominan la escala, los valores interiores
pueden seguir siendo visualmente pequenos, por lo que su lectura debe
complementarse con las tablas resumidas.

La prueba [`17_test_plot_qc_methylation.R`](../scripts/17_test_plot_qc_methylation.R)
se ejecuto con R 4.6.2 y resulto **OK**. Ademas de las comprobaciones
anteriores, verifico que las frecuencias no cambian, que colores y etiquetas
son deterministas, que el rango de medias se amplia dinamicamente y que la
transformacion cromatica es monotona. Se generaron e inspeccionaron los seis
PNG sinteticos. No se ejecutaron datos reales.

Limitaciones pendientes: R 4.0.4 no esta instalado localmente, la inspeccion
directa de paginas PDF sigue limitada por las herramientas disponibles y en
CESGA la generacion PNG requiere una compilacion de R con
`capabilities("cairo") == TRUE`.

En la revision final se añadió un escenario sintetico de nueve muestras con
frecuencias interiores bajas y extremos frecuentes en coberturas bajas. Los
tests 16 y 17 se volvieron a ejecutar con R 4.6.2 y terminaron **OK**. El
test 17 genero las figuras PNG y PDF sinteticas y comprobo la escala cromatica
comun, la transformacion, los ceros, los grupos ausentes y la ausencia de
avisos graficos; las unicas advertencias observadas fueron las de locale al
arrancar R en Windows. La inspeccion visual de los PNG confirmo margenes,
leyendas comunes, orientacion y legibilidad. La inspeccion directa de paginas
PDF continua pendiente por la limitacion indicada arriba.

La figura `methylation_mean_by_coverage` incorpora ahora una leyenda comun
debajo de los paneles para identificar las lineas CpG y CpGx, con el mismo
diseño que la comparacion de distribuciones. No se modifican valores,
escalas ni tablas de QC.

## Incidencia de caracteres en CESGA

Durante la generacion real con R 4.0.4 aparecieron avisos
`conversion failure in 'mbcsToSbcs': dot substituted` asociados a los
caracteres no ASCII de las etiquetas de cobertura. La correccion minima fue
sustituir unicamente esas etiquetas por `1-4`, `5-9`, `10-19`, `20-49`,
`50-99` y `>=100`. Se conservaron las tildes de los titulos y ejes porque no
produjeron avisos en la prueba sintetica y forman parte de la legibilidad del
texto. No se uso `suppressWarnings()` y no se modificaron calculos ni escalas.
