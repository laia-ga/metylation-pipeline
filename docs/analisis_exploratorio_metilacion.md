# Análisis exploratorio de los valores de metilación en DNMTools

**Estado:** análisis exploratorio documentado a partir de las tablas y figuras
generadas en FinisTerrae III. Este documento describe resultados de control de
calidad y no establece criterios definitivos de filtrado ni interpretaciones
biológicas causales.

## 1. Objetivos y datos de entrada

El objetivo es caracterizar la distribución de los valores de metilación de
los archivos DNMTools, separando las etiquetas originales `CpG` y `CpGx` y
manteniendo además el conjunto `both`. Se estudian la cobertura, los valores
extremos, las medias por locus, las medias ponderadas por cobertura y su
variación descriptiva entre intervalos de cobertura.

La ejecución real comprendió nueve muestras y 27.999.103 registros por
muestra, es decir, 251.991.927 registros en total. Los archivos siguieron el
patrón `*_sym_CpG.meth.gz`. En las figuras definitivas asociadas al análisis las muestras se
representan únicamente con las etiquetas genéricas `sample_01` a
`sample_09`, en el orden reproducible utilizado por el módulo, para no
publicar identificadores originales.

La referencia genómica, su versión, los BAM/SAM de origen, los parámetros
exactos del procesamiento original y los metadatos clínicos y experimentales
no forman parte de las tablas de QC. Por ello, las conclusiones se limitan a lo que puede
verificarse en los archivos de salida.

### Formato de entrada DNMTools

El lector [`scripts/read_dnmtools.R`](../scripts/read_dnmtools.R) verifica seis
columnas sin nombres, separadas por espacios o tabuladores:

1. `chr`: identificador del cromosoma.
2. `position0`: posición genómica entera, con coordenada basada en cero.
3. `strand`: hebra (`+` o `-`).
4. `context`: etiqueta de contexto, como `CpG` o `CpGx`.
5. `methylation_fraction`: fracción de metilación en el intervalo `[0, 1]`.
6. `coverage`: cobertura entera no negativa del sitio.

Las cabeceras cromosómicas que comienzan por `#` se excluyen de la tabla de
registros y se utilizan para comprobar los límites de coordenadas. El lector
no reconstruye conteos de bases, no fusiona hebras y no normaliza `CpGx`.

## 2. Metodología

### Lectura y validación

La implementación está en [`scripts/qc_methylation.R`](../scripts/qc_methylation.R)
y reutiliza el lector y el validador de
[`scripts/explore_cpgx.R`](../scripts/explore_cpgx.R). El procesamiento se
realiza por bloques, con 100.000 registros por defecto. Los resultados reales
registran ese tamaño en `run_metadata.tsv`. Los registros del bloque actual no
se conservan después de actualizar los acumuladores; la memoria depende del
tamaño de bloque, las estructuras dispersas y los acumuladores, no del tamaño
completo de los archivos.

Cada archivo se procesa independientemente. No se exige sincronizar
coordenadas entre muestras para este análisis descriptivo. Al finalizar cada
archivo se comprueban los indicadores estructurales disponibles: existencia
de registros, orden de coordenadas, coordenadas dentro de rango y, para el
contrato explícito de entradas simetrizadas `*_sym_CpG.meth.gz`, presencia de
hebra positiva. La hebra negativa no se considera inválida en cualquier
archivo DNMTools genérico; el requisito de hebra positiva pertenece aquí al
contrato de archivos simetrizados.

Si una comprobación obligatoria falla, no se publican resultados finales. Las
tablas se escriben en una carpeta temporal y se renombran a la salida final
solo después de superar las invariantes. Los contextos distintos de `CpG` y
`CpGx` se conservan y se contabilizan en `unexpected_contexts.tsv`; no se
interpretan como mutaciones confirmadas.

### Cobertura y valores de metilación

La cobertura cero se contabiliza, pero se excluye de todas las estadísticas de
metilación. Los intervalos son:

| Código | Intervalo |
| --- | --- |
| `0` | cobertura exactamente 0 |
| `1_4` | 1--4 |
| `5_9` | 5--9 |
| `10_19` | 10--19 |
| `20_49` | 20--49 |
| `50_99` | 50--99 |
| `ge100` | 100 o más |

La media por locus cubierto se calcula como:

$$
\bar m_{locus} = \frac{\sum_{i:c_i>0} m_i}{n_{c>0}}.
$$

Cada locus cubierto tiene el mismo peso. La media ponderada por cobertura se
calcula como:

$$
\bar m_{pond} = \frac{\sum_{i:c_i>0} m_i c_i}{\sum_{i:c_i>0} c_i}.
$$

La primera describe el locus cubierto típico; la segunda describe la fracción
media de metilación de las observaciones, dando mayor peso a loci con más
lecturas. La media ponderada es una aproximación cuando las fracciones de
entrada están redondeadas, porque no se recuperan necesariamente los conteos
originales de bases metiladas y no metiladas.

Si un grupo no tiene cobertura positiva, ambas medias son `NA`. Los
porcentajes de cobertura cero usan `n_records` como denominador. Los
porcentajes de `exact_0`, valores intermedios y `exact_1` usan solamente
`n_positive_coverage`.

Los histogramas separan `exact_0` y `exact_1` de los intervalos interiores de
anchura 0,01. Los intervalos interiores son `(0, 0,01)`, `[0,01, 0,02)`, ...,
`[0,99, 1)`. No hay solapamientos ni huecos; los extremos exactos no se
incluyen en los intervalos interiores.

Para cada muestra, `both` se obtiene sumando recuentos de `CpG` y `CpGx`.
Las medias conjuntas se derivan de sumas y denominadores conjuntos, no de la
media simple de las dos medias contextuales. La misma regla se aplica a los
histogramas y a los intervalos de cobertura.

## 3. Tablas de resultados

Las siete tablas reales se revisaron en solo lectura.

1. **`sample_methylation_summary.tsv`**: una fila por muestra y contexto
   (`CpG`, `CpGx`, `both`). Contiene registros totales, cobertura cero,
   registros cubiertos, cobertura acumulada, las dos medias y los recuentos y
   porcentajes de las tres categorías de metilación.
2. **`methylation_distribution.tsv`**: recuentos de loci por muestra,
   contexto y bin de metilación. Su suma por grupo es el número de loci con
   cobertura positiva.
3. **`methylation_by_coverage.tsv`**: las estadísticas resumidas anteriores
   separadas por los siete intervalos de cobertura, incluido `0`. En el grupo
   `0` las medias de metilación son `NA` y el número de loci cubiertos es cero.
4. **`methylation_distribution_by_coverage.tsv`**: histogramas de metilación
   dentro de cada combinación muestra--contexto--intervalo de cobertura. Es
   la tabla usada para la escala y los mapas de calor.
5. **`unexpected_contexts.tsv`**: contextos fuera de `CpG` y `CpGx`. La
   tabla real no contiene filas, por lo que no se detectaron contextos
   inesperados.
6. **`run_metadata.tsv`**: versión de R, tamaño de bloque, número de muestras,
   patrón de entrada, contextos, anchura de bins, intervalos y políticas de
   cobertura cero y media ponderada.
7. **`invariants.tsv`**: comprobaciones de recuentos, particiones,
   histogramas, coherencia entre contextos y validación estructural. La tabla
   contiene 153 invariantes satisfactorias.

## 4. Figuras

Se revisaron las seis figuras definitivas de la **versión v5**, cada una disponible en PNG y PDF.
Las etiquetas visibles son genéricas y consistentes entre figuras.

- **`global_methylation_distribution_both`**: conecta las frecuencias de los
  bins globales de `both` por muestra. Se observan distribuciones dominadas
  por valores intermedios, con variación entre muestras y sin una bimodalidad
  clásica claramente definida.
- **`methylation_distribution_CpG_vs_CpGx`**: compara, en nueve paneles,
  las frecuencias normalizadas de `CpG` y `CpGx`. Los extremos exactos se
  representan separadamente y la leyenda contextual es común.
- **`methylation_means_locus_vs_coverage_weighted`**: compara las dos medias
  globales por muestra. El eje Y está ampliado y se identifica explícitamente
  que no comienza necesariamente en cero.
- **`methylation_mean_by_coverage`**: muestra la media por locus en cada
  intervalo de cobertura, con escalas comunes y leyenda común para `CpG` y
  `CpGx`. La cobertura cero no se representa como una media de metilación.
- **`methylation_extremes_by_coverage`**: muestra por cobertura los
  porcentajes de `exact_0`, `exact_1` y su suma. Los colores identifican la
  categoría y los tipos de línea el contexto.
- **`methylation_heatmaps_by_coverage`**: presenta los histogramas
  estratificados por cobertura para las dos etiquetas y las nueve muestras.
  La escala cromática es común y su límite superior es el máximo porcentaje
  observado en todas las combinaciones. La transformación
  `log1p(p)/log1p(max)` se aplica exclusivamente al color; no cambia
  recuentos, porcentajes ni denominadores. El gris representa frecuencia
  exactamente cero y el blanco representa grupos sin observaciones. La
  leyenda muestra los porcentajes originales.

## 5. Validación computacional y reproducibilidad

La ejecución real comunicada corresponde al job `12465915` de CESGA, con R
4.0.4, un núcleo, estado `COMPLETED` y código de salida 0. Duró 1 h 46 min
32 s, solicitó 1 GB y utilizó 245,05 MB. Los datos de tablas confirman nueve
muestras, el tamaño de bloque de 100.000, 153 invariantes satisfactorias y
ningún contexto inesperado. Los tiempos, memoria y estado del job se
documentan como información de ejecución comunicada por la investigadora.

Las pruebas locales [`scripts/16_test_qc_methylation.R`](../scripts/16_test_qc_methylation.R)
y [`scripts/17_test_plot_qc_methylation.R`](../scripts/17_test_plot_qc_methylation.R)
se ejecutaron con R 4.6.2. Cubren lectura por bloques, validación, medias,
ceros, bins, coherencia `CpG`/`CpGx`/`both`, publicación transaccional,
validación de tablas y generación de PDF/PNG. El escenario gráfico de nueve
muestras incluye frecuencias interiores pequeñas y extremos frecuentes a
baja cobertura. Las pruebas locales terminaron correctamente; las únicas
advertencias observadas fueron de locale al iniciar R en Windows, no de los
dispositivos gráficos.

No se volvió a procesar ningún archivo real desde este entorno. Se verificaron
las tablas y se inspeccionaron visualmente los seis PNG reales proporcionados.
Los PDF están presentes, pero las herramientas disponibles no incluyen
`pdfinfo` ni `pdftoppm`; por tanto, la revisión visual directa se realizó
sobre los PNG y no se afirma una inspección renderizada página a página de los
PDF.

### Ejecución reproducible

Desde la raíz del repositorio, con rutas nuevas para no sobrescribir
resultados existentes, la interfaz de CESGA es:

```bash
sbatch --time=02:00:00 --mem=1G scripts/qc_methylation_ft3.slurm \
  <carpeta_entrada> <carpeta_salida_qc> 100000
```

El script SLURM trabaja desde la raíz de envío, usa un núcleo y ejecuta
`Rscript --vanilla scripts/qc_methylation.R`. Una vez publicada la carpeta de
QC, la generación de las seis figuras se realiza con:

```bash
Rscript --vanilla scripts/plot_qc_methylation.R \
  <carpeta_salida_qc> <carpeta_salida_figuras_v5>
```

El primer comando y sus métricas de job corresponden a la ejecución de CESGA
comunicada por la investigadora. La existencia y contenido de las tablas
resultantes, la versión R 4.0.4, el tamaño de bloque y las invariantes se
confirmaron leyendo las salidas. El job no se repitió desde este entorno. El
segundo comando se verificó mediante las pruebas sintéticas locales, no sobre
los datos reales.

## 6. Resultados cuantitativos

### Resumen global

En `both`, la media por locus cubierto varía entre **54,88 % y 62,43 %**.
La media ponderada correspondiente varía entre **55,62 % y 62,83 %**. La
diferencia ponderada menos locus es inferior a un punto porcentual en las
nueve muestras: aproximadamente 0,33--0,75 puntos porcentuales. En este
conjunto, la ponderación aumenta la media conjunta en las nueve muestras.

En el total de las muestras, `CpG` suma 383.676 registros y `CpGx` suma
251.608.251. `both` es la unión de ambas etiquetas para cada muestra; no es
un tercer contexto. Por eso sus recuentos suman los de `CpG` y `CpGx`, y su
distribución se construye sumando los histogramas correspondientes. En
términos del total de registros, `CpG` representa aproximadamente 0,1523 % y
`CpGx` 99,8477 %.

### Extremos y valores intermedios

La proporción de valores intermedios de `CpGx`, calculada con el número de
loci `CpGx` con cobertura positiva de cada muestra como denominador, varía
entre **99,84 % y 99,92 %**. Por tanto, los extremos de `CpGx` son muy poco
frecuentes en comparación con sus valores intermedios.

En `CpG`, la proporción de extremos por muestra es aproximadamente
12,97--16,65 %, mientras que en `CpGx` es aproximadamente 0,084--0,164 %.
La mayor presencia de extremos en `CpG` es una observación descriptiva de
estas tablas; no identifica por sí misma una causa biológica.

### Medias por contexto y efecto de la ponderación

La ponderación disminuye la media en `CpG` en las nueve muestras, con
diferencias de aproximadamente -1,78 a -5,90 puntos porcentuales. En
`CpGx`, la aumenta en las nueve, con diferencias de aproximadamente +0,32 a
+0,76 puntos porcentuales. Estas diferencias contextuales son mayores que la
diferencia conjunta en algunos casos porque `CpGx` domina el denominador de
`both`.

### Cobertura

Promediando descriptivamente las nueve muestras dentro de cada intervalo, la
media por locus de `CpG` es aproximadamente 59,35 %, 60,33 %, 55,24 %,
49,26 %, 50,73 % y 46,27 % para `1-4`, `5-9`, `10-19`, `20-49`, `50-99` y
`>=100`, respectivamente. Para `CpGx` es aproximadamente 54,93 %, 55,79 %,
54,71 %, 56,49 %, 58,90 % y 61,54 %.

El orden de los intervalos muestra una tendencia generalmente descendente
para `CpG` y ascendente para `CpGx`: la correlación descriptiva entre el orden
de intervalo y la media es negativa en las nueve muestras para `CpG` y
positiva en las nueve para `CpGx`. Esto no es un ajuste causal ni elimina la
heterogeneidad dentro de cada intervalo amplio.

Los extremos disminuyen al aumentar la cobertura. Promediando por muestra,
la proporción extrema de `CpG` pasa aproximadamente de 70,57 % en `1-4` a
0,19 % en `>=100`; en `CpGx` pasa de 55,00 % a 0,004 %. Los valores bajos de
cobertura presentan patrones discretos, mientras que los intervalos altos
acumulan más fracciones y distribuciones visualmente continuas. En las
coberturas altas se observa una mayor concentración de valores intermedios en
`CpGx`, coherente con sus porcentajes extremos muy bajos.

## 7. Interpretación científica y limitaciones

### Observaciones

- `CpGx` domina numéricamente los registros de estas salidas.
- `CpGx` presenta una proporción muy alta de valores intermedios y pocos
  extremos.
- `CpG` presenta más extremos y una media por cobertura que disminuye en el
  orden de los intervalos; `CpGx` presenta la tendencia descriptiva opuesta.
- La cobertura cero es poco frecuente globalmente en `both` (aproximadamente
  0,030--0,049 % de los registros), pero es considerablemente más frecuente en
  `CpG` (aproximadamente 17,08--30,10 %) que en `CpGx` (aproximadamente
  0,0031--0,0062 %). En todos los casos se contabiliza por separado y se
  excluye de las estadísticas de metilación.
- No aparece una bimodalidad clásica claramente definida en la distribución
  global observada.

### Posibles explicaciones e hipótesis

La relación entre cobertura y distribución podría reflejar la composición de
las lecturas, la selección de loci, la calidad del alineamiento, la
composición genómica u otros factores técnicos compartidos. La diferencia
entre medias ponderadas y no ponderadas indica que la cobertura no está
distribuida de forma neutra respecto a la fracción de metilación. Estas son
hipótesis compatibles con los datos, no demostraciones de causalidad.

La etiqueta `CpGx` debe conservarse como etiqueta de salida de DNMTools. La
auditoría [`auditoria_dnmtools_CpGx.md`](auditorias/auditoria_dnmtools_CpGx.md)
describe que el sufijo se genera a partir de una regla de bases de la hebra
opuesta y que la cobertura de metilación y la cobertura opuesta usada para esa
regla son cantidades distintas. Por tanto, `CpGx` no debe interpretarse como
una variante genética confirmada ni como un contexto biológico independiente.

La ausencia de bimodalidad no demuestra mala calidad. Del mismo modo,
comparar intervalos amplios de cobertura no equivale a controlar por completo
el efecto de cobertura ni sus posibles confusores.

Persisten incertidumbres sobre la procedencia de los archivos, el
procesamiento original, la referencia genómica y su versión, la composición
genómica de los loci, el redondeo de las fracciones y los metadatos de lote.
La validación computacional confirma consistencia interna, lectura y
reproducibilidad del procesamiento; no confirma por sí sola la validez
biológica de las etiquetas o de las estimaciones.

## 8. Implicaciones para el futuro filtrado

El siguiente análisis debe evaluar como escenarios, no como decisiones
definitivas, coberturas mínimas de **1, 5, 10 y 20**. Cada escenario debe
examinarse por separado para `CpG`, `CpGx` y `both`.

Para cada umbral será necesario cuantificar:

- retención de loci por muestra y por contexto;
- loci compartidos entre muestras;
- cambios en medias, extremos e histogramas;
- sensibilidad de las conclusiones a la inclusión de `CpGx`;
- diferencias entre exigir cobertura en una muestra o en todas las muestras.

No se recomienda todavía un umbral único, excluir automáticamente `CpGx` ni
reclasificarlo como mutación. El filtrado debe preservar la trazabilidad,
mantener las etiquetas originales y comparar explícitamente los escenarios.

## 9. Trazabilidad

Se consultaron [`docs/analisis_exploratorio_cpgx.md`](analisis_exploratorio_cpgx.md),
[`docs/pruebas.md`](pruebas.md),
[`docs/auditorias/auditoria_dnmtools_CpGx.md`](auditorias/auditoria_dnmtools_CpGx.md),
[`scripts/qc_methylation.R`](../scripts/qc_methylation.R),
[`scripts/plot_qc_methylation.R`](../scripts/plot_qc_methylation.R),
[`scripts/16_test_qc_methylation.R`](../scripts/16_test_qc_methylation.R) y
[`scripts/17_test_plot_qc_methylation.R`](../scripts/17_test_plot_qc_methylation.R).
También se revisaron en solo lectura las siete tablas reales y las seis
figuras definitivas proporcionadas fuera del repositorio.

No se han copiado tablas ni figuras reales al repositorio, ni se incluyen
identificadores originales, rutas personales, credenciales o datos
individuales. Este documento es el único archivo nuevo de esta revisión; no
se modificaron scripts, pruebas ni tablas existentes.
