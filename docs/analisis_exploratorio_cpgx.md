# Análisis exploratorio de CpGx en DNMTools

**Estado:** análisis documentado con resultados de ejecuciones en FinisTerrae III (CESGA) proporcionados por la investigadora. No se han ejecutado análisis sobre los datos reales desde este entorno.

El análisis se implementa en [`scripts/explore_cpgx.R`](../scripts/explore_cpgx.R) y se apoya en el lector/validador de DNMTools existente. La estructura y terminología siguen la documentación de pruebas y la auditoría de DNMTools del repositorio.

## 1. Objetivo del análisis

El objetivo es caracterizar la elevada proporción de registros etiquetados como `CpGx`, observada durante el control de calidad inicial de los archivos DNMTools, y evaluar las implicaciones de excluirlos potencialmente.

El análisis no pretende confirmar mutaciones, resolver el origen de la anomalía ni establecer por sí solo la validez biológica de las estimaciones de metilación.

## 2. Datos analizados

Según los resultados comunicados para la ejecución en FinisTerrae III:

- 9 muestras.
- 27.999.103 loci por muestra.
- 251.991.927 registros totales.
- Archivos de entrada con patrón `*_sym_CpG.meth.gz`.
- Coordenadas idénticas entre muestras, ordenadas y dentro de los límites comprobados.
- No se observaron contextos inesperados.

La referencia genómica, su versión y los parámetros del procesamiento original están pendientes de confirmar. Actualmente no se dispone del procesamiento original ni de acceso a los datos en este entorno.

## 3. Metodología

### Lectura y validación estructural

[`explore_cpgx.R`](../scripts/explore_cpgx.R) exige exactamente nueve archivos y los procesa en orden sincronizado. Mantiene abiertas las conexiones gzip y lee bloques de 100.000 registros por defecto; el tamaño puede parametrizarse. No concatena todos los registros en memoria ni filtra por cobertura.

En cada bloque:

1. Comprueba que los nueve archivos avanzan sincronizadamente.
2. Usa el primer archivo como referencia y compara `chr`, `position0` y `strand` con los otros ocho.
3. Comprueba coordenadas duplicadas en el bloque y actualiza la validación de orden, límites cromosómicos y hebra.
4. Conserva separadas las categorías `CpG`, `CpGx` y cualquier otro contexto; los contextos inesperados se contabilizan explícitamente.

La salida se publica de forma transaccional: las tablas se escriben en una carpeta temporal y solo se renombran a la salida final si pasan las invariantes.

### Métricas calculadas

El script calcula:

- **Marginales por muestra:** número y porcentaje de `CpG` y `CpGx`, sobre los loci totales.
- **Distribución de presencia:** para cada contexto, número de loci presentes en 0, 1, ..., 9 muestras.
- **Distribución cromosómica:** recuentos por cromosoma y contexto; también la combinación cromosoma–cobertura–contexto.
- **Cobertura:** intervalos `0`, `1–4`, `5–9`, `10–19`, `20–49`, `50–99` y `≥100`. Se calculan recuentos y porcentajes tanto sobre todos los contextos como sobre `CpG + CpGx` dentro del intervalo.
- **Histogramas y mediana:** histogramas dispersos de cobertura por contexto y mediana por contexto y muestra.
- **Concordancia por pares:** tablas de contingencia `n11`, `n10`, `n01`, `n00`, acuerdo observado, acuerdo esperado bajo independencia y Jaccard observado.

### Recurrencia entre muestras e independencia

Para cada locus se cuenta en cuántas de las nueve muestras aparece cada contexto. La distribución esperada bajo independencia se calcula mediante una Poisson-binomial usando las proporciones marginales de presencia de cada muestra. Esta referencia responde a una hipótesis simplificada: las presencias de las muestras son independientes, manteniendo sus probabilidades marginales.

Para cada par, la referencia de Jaccard bajo independencia se calcula a partir de las proporciones marginales:

$$
J_{ind} = \frac{p_i p_j}{p_i + p_j - p_i p_j}.
$$

No es una esperanza exacta del estadístico Jaccard y no controla covariables genómicas, profundidad, alineamiento, lote ni otras características técnicas compartidas.

## 4. Corrección del error de vectorización

La implementación original de `percent_or_na()` usaba una expresión equivalente a `ifelse(den == 0, NA_real_, 100 * num / den)`. Cuando `den` era escalar y `num` era vectorial, la condición era escalar y `ifelse()` devolvía un único valor. El `data.frame` podía reciclar ese valor, haciendo que porcentajes de filas o muestras distintas repitieran el primer porcentaje.

Las consecuencias observadas fueron:

- `pct_cpg` y `pct_cpgx` de `sample_marginals.tsv` podían repetir el porcentaje de la primera muestra.
- `pct_loci` de `presence_distribution.tsv` podía repetir el porcentaje de la primera fila de cada conjunto de contexto.
- Los recuentos subyacentes podían seguir siendo correctos, por lo que las invariantes antiguas no detectaban necesariamente el problema.

El commit `ddcd609` corrigió la función para:

- validar longitudes compatibles;
- reciclar explícitamente numerador y denominador hasta la longitud de salida;
- devolver `NA` para denominadores cero o `NA`;
- conservar vectores vacíos compatibles;
- rechazar longitudes incompatibles.

El mismo cambio añadió invariantes fila a fila para porcentajes, límites `[0, 100]`, acuerdo observado y esperado, Jaccard y probabilidades de independencia.

La prueba unitaria [`scripts/15_test_percent_or_na.R`](../scripts/15_test_percent_or_na.R) cubre escalares, vectores, reciclado explícito, ceros, `NA`, vectores vacíos y longitudes incompatibles; también incluye una comprobación de regresión contra el comportamiento original. La prueba de integración [`scripts/14_test_explore_cpgx.R`](../scripts/14_test_explore_cpgx.R) verifica las salidas sintéticas, porcentajes diferenciados, presencia, cobertura, cromosomas, contextos inesperados, Jaccard, independencia e invariantes.

Los tests 14 y 15 se ejecutaron satisfactoriamente en CESGA con R 4.0.4, según la información proporcionada por la investigadora.

## 5. Validación con datos reales

Los siguientes datos de ejecución fueron proporcionados por la investigadora y no se han verificado directamente desde este entorno.

### Primera ejecución

- Job SLURM: `12304593`.
- Versión: `b2caabc`.
- Tiempo: 32 min 5 s.
- Memoria solicitada: 4 GB.
- Memoria máxima utilizada: aproximadamente 525 MiB.

### Segunda ejecución

Esta segunda ejecución, basada en `ddcd609`, es la versión de referencia para interpretar los resultados. La primera ejecución se conserva por trazabilidad.

- Job SLURM: `12336559`.
- Fecha: 4 de diciembre de 2026.
- Versión: `ddcd609`.
- R 4.0.4.
- Tiempo: 31 min 4 s.
- Memoria solicitada: 1 GB.
- Memoria utilizada: 491,83 MB según `seff`.
- Estado `COMPLETED`, código de salida 0.
- Las 16 invariantes resultaron `TRUE`.

La comparación mediante `diff -qr` confirmó, según la información proporcionada, que únicamente cambiaron los cuatro archivos esperados:

- `invariants.tsv`;
- `presence_distribution.tsv`;
- `run_metadata.tsv`;
- `sample_marginals.tsv`.

Las otras ocho tablas permanecieron idénticas.

## 6. Resultados principales

Los siguientes valores corresponden a los resultados comunicados de las ejecuciones reales:

- Proporción de `CpGx` por muestra: **99,8144–99,8972 %**.
- **27.774.335 loci (99,1972 %)** etiquetados como `CpGx` en las nueve muestras.
- **1.505 loci** etiquetados como `CpG` en las nueve muestras.
- Si se exigiera que un locus estuviera etiquetado como `CpG` sin `x` en las nueve muestras, solo se conservarían esos **1.505 de los 27.999.103 loci originales (aproximadamente 0,0054 %)**, antes de aplicar cualquier filtro adicional de cobertura.
- **223.263 loci** con clasificación variable entre muestras.
- Proporción esperada de `CpGx` compartidos por las nueve muestras bajo independencia: **98,6380 %**.
- El solapamiento de `CpG` es superior al esperado bajo independencia. Como ejemplo, una comparación entre dos muestras presenta Jaccard observado **0,139215** frente a referencia **0,0007465**.
- El fenómeno afecta a todos los cromosomas representados: **1–22 y X**.
- Proporción acumulada de `CpGx` por cromosoma: **99,6642–99,9093 %**.
- Medianas de cobertura por muestra: **14–23** para `CpG` y **50–75** para `CpGx`; la mediana de las nueve medianas individuales es **20** para `CpG` y **61** para `CpGx`. En todas las muestras, la mediana de cobertura de `CpGx` es superior a la de `CpG`.

### Resultados acumulados por cobertura

| Cobertura | Registros totales | CpGx | % CpGx |
| --- | ---: | ---: | ---: |
| 0 | 98.481 | 10.601 | 10,764513 |
| 1–4 | 157.397 | 121.557 | 77,229553 |
| 5–9 | 303.152 | 276.624 | 91,249274 |
| 10–19 | 2.040.114 | 1.998.063 | 97,938792 |
| 20–49 | 74.029.443 | 73.927.216 | 99,861910 |
| 50–99 | 158.556.730 | 158.501.400 | 99,965104 |
| ≥100 | 16.806.610 | 16.772.790 | 99,798770 |

La tabla muestra una asociación descriptiva entre cobertura y proporción de `CpGx`; no demuestra causalidad.

## 7. Interpretación y limitaciones

### Qué significa `CpGx`

La documentación oficial de DNMTools describe `counts` como un comando que estima el nivel de metilación por citosina y etiqueta el contexto de cada sitio. El sufijo `x` identifica una **posible mutación** que podría confundir mutación y ausencia de metilación; no es una confirmación de mutación ni un contexto biológico independiente.

En concreto, la documentación indica que la inferencia usa evidencia de la hebra opuesta: para una C de referencia se espera observar una G en la hebra opuesta, mientras que una mutación C→T puede producir evidencia compatible con A. La propia documentación advierte que el criterio estadístico usado es actualmente muy débil y recomienda ignorar esta señal salvo que se comprenda bien.

Fuente oficial consultada: [DNMTools `counts`: compute single-site methylation](https://dnmtools.readthedocs.io/en/latest/counts/), especialmente la descripción de la cuarta columna y la sección “Estimated mutations in the sample”. La auditoría local de DNMTools v1.5.1 documenta además la implementación concreta revisada en esa versión.

### Resultados, hipótesis e interpretaciones

- **Observado:** la proporción de `CpGx` es muy alta en las nueve muestras; la etiqueta aparece en todos los cromosomas representados y el solapamiento de `CpG` del ejemplo supera la referencia de independencia.
- **Observado:** los resultados comunicados muestran una asociación entre intervalos de cobertura y proporción de `CpGx`.
- **Hipótesis:** la cobertura, la composición de las lecturas u otros factores compartidos podrían contribuir a la distribución observada.
- **No demostrado:** la asociación con cobertura no demuestra que la cobertura cause `CpGx` ni identifica el mecanismo que originó la anomalía.
- **Limitación estadística:** el modelo de independencia no controla características genómicas ni técnicas compartidas, por lo que sirve como referencia descriptiva, no como prueba causal.

No conocemos el procesamiento original y actualmente no tenemos acceso a él. Por tanto, no podemos confirmar el origen de la anomalía ni la fiabilidad biológica de todas las estimaciones de metilación. También siguen pendientes la referencia genómica, su versión y los parámetros originales.

## 8. Decisión metodológica provisional

Mientras no haya evidencia adicional:

- conservar los archivos originales y sus etiquetas;
- no excluir automáticamente los `CpGx`;
- permitir su inclusión configurable en análisis exploratorios;
- conservar la distinción entre `CpG` y `CpGx`;
- evaluar posteriormente la sensibilidad de los resultados a su inclusión;
- no considerar resuelta la anomalía ni garantizar la validez biológica de los `CpGx`.

## 9. Siguientes pasos

- Explorar la distribución de los valores de metilación según contexto y cobertura.
- Evaluar diferentes umbrales de cobertura.
- Desarrollar un módulo de filtrado configurable.
- Preparar matrices de metilación.
- Continuar con los análisis posteriores.

## Trazabilidad y límites de esta documentación

Se ha revisado el código y la documentación existentes del repositorio, incluidos [`docs/pruebas.md`](pruebas.md), [`docs/auditorias/auditoria_dnmtools_CpGx.md`](auditorias/auditoria_dnmtools_CpGx.md), [`scripts/explore_cpgx.R`](../scripts/explore_cpgx.R), [`scripts/14_test_explore_cpgx.R`](../scripts/14_test_explore_cpgx.R) y [`scripts/15_test_percent_or_na.R`](../scripts/15_test_percent_or_na.R). También se ha consultado la documentación oficial de DNMTools enlazada arriba.

No se han modificado scripts ni resultados existentes, no se han ejecutado análisis sobre los datos reales y no se han incluido identificadores individuales, credenciales ni rutas personales. Los valores de CESGA, la comparación `diff -qr`, los estados SLURM y la ejecución de los tests en R 4.0.4 se documentan como información proporcionada por la investigadora, no como verificaciones directas realizadas aquí.
