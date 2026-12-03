# Auditoría de `CpGx` en DNMTools v1.5.1

## Alcance y trazabilidad

Esta auditoría es exclusivamente metodológica y de código fuente. No se modificaron scripts ni datos de `metylation-pipeline`, y no se accedió a datos de pacientes.

Se revisó el repositorio oficial de DNMTools en dos commits exactos:

- v1.5.1: [`9e95a43490f22894ffd7c08db83ac4bb942e5e69`](https://github.com/smithlabcode/dnmtools/tree/9e95a43490f22894ffd7c08db83ac4bb942e5e69).
- v1.5.0: [`54daa40e2f68a3b54955b4a95f91f2c3dc7ab02d`](https://github.com/smithlabcode/dnmtools/tree/54daa40e2f68a3b54955b4a95f2c3dc7ab02d).

La copia de v1.5.1 se obtuvo fuera del repositorio de trabajo, en una carpeta temporal independiente.

## Resumen ejecutivo

En v1.5.1, `counts` asigna el sufijo `x` mediante `has_mutated()`. La condición no es un test estadístico ni usa un umbral mínimo de cobertura: comprueba si el número de `G` en la orientación opuesta es inferior a la mitad del total de bases observadas en esa orientación.

Es esencial separar dos conceptos:

1. **Cobertura de metilación:** la cobertura usada para la fracción de metilación del sitio, formada por las bases `C` y `T` de la hebra que se está emitiendo.
2. **Cobertura opuesta de mutación:** el total de `A+C+G+T` de la hebra opuesta que usa `has_mutated()` para decidir si el sitio recibe `x`.

Por ello, una cobertura de metilación cero no demuestra por sí sola que no pueda aparecer `x`: la decisión de `has_mutated()` depende de la cobertura y composición de la orientación opuesta. El cálculo `0 < 0` solo demuestra que **la ausencia de observaciones en la hebra evaluada para mutaciones** no activa `x` en esa evaluación concreta.

La causa del predominio de `CpGx` en los nueve archivos del proyecto sigue sin resolverse. El código auditado no permite atribuirlo únicamente a cobertura alta, cobertura baja, una frecuencia de mutación concreta ni a `sym`. Tampoco se ha establecido todavía ningún criterio de exclusión o reclasificación de esos registros.

## 1. Generación inicial del sufijo `x`

### Archivo y función

La generación inicial está en [`src/analysis/methcounts.cpp`](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/src/analysis/methcounts.cpp#L218-L282), función `has_mutated()` (líneas 222--228).

```cpp
static bool
has_mutated(const char base, const CountSet &cs) {
  static const double MUTATION_DEFINING_FRACTION = 0.5;
  return is_cytosine(base)
           ? (cs.nG < MUTATION_DEFINING_FRACTION * (cs.neg_total()))
           : (cs.pG < MUTATION_DEFINING_FRACTION * (cs.pos_total()));
}
```

La tabla de etiquetas y la adición del desplazamiento para contextos mutados están en las líneas 230--246:

```cpp
"CpG",   // 0
...
"CpGx",  // 5 <---- MUT_OFFSET
...
static inline uint32_t
tag_with_mut(const uint32_t tag, const bool mut) {
  return tag + (mut ? MUT_OFFSET : 0);
}
```

La escritura del contexto resultante ocurre en las líneas 265--282:

```cpp
const bool mut = has_mutated(base, counts[i]);
...
<< tag_values[tag_with_mut(the_tag, mut)] << '\t'
```

## 2. Condición lógica y matemática

`CountSet` mantiene conteos separados por orientación: `pA,pC,pG,pT` y `nA,nC,nG,nT`; véanse las líneas 122--162 de [`methcounts.cpp`](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/src/analysis/methcounts.cpp#L122-L162).

Para una posición cuyo genoma contiene `C`:

```cpp
cs.nG < 0.5 * cs.neg_total()
```

es decir:

\[
CpGx \iff nG < 0.5\,(nA+nC+nG+nT).
\]

Para una posición cuyo genoma contiene `G`:

```cpp
cs.pG < 0.5 * cs.pos_total()
```

es decir:

\[
CpGx \iff pG < 0.5\,(pA+pC+pG+pT).
\]

La desigualdad es estricta. Una proporción de `G` exactamente igual al 50 % no activa la etiqueta.

## 3. Bases, orientación SAM/BAM y coberturas

Las lecturas se acumulan en conteos `pos` o `neg` según `bam_is_rev(aln)`:

- [`count_states_pos()`](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/src/analysis/methcounts.cpp#L289-L319).
- [`count_states_neg()`](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/src/analysis/methcounts.cpp#L322-L343).
- Selección por orientación en [`process_reads()`](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/src/analysis/methcounts.cpp#L447-L492).

La cobertura de metilación se calcula como:

```cpp
unconverted + converted
```

que corresponde a `C+T` en la orientación del sitio. Se usa para la fracción de metilación y para la columna de lecturas emitida por `counts`, en las líneas 265--282.

La cobertura de mutación es distinta: `has_mutated()` usa `neg_total()` para una referencia `C` y `pos_total()` para una referencia `G`. Esas cantidades incluyen `A`, `C`, `G` y `T` de la orientación opuesta.

### Discrepancia con la documentación

La documentación describe la inferencia como una orientación hacia `A` en la hebra opuesta ([`docs/content/counts.md`, líneas 120--128](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/docs/content/counts.md#L120-L128)). La implementación no comprueba `A` directamente: comprueba si `G` es minoritario frente al total. `A`, `C` y `T` pueden contribuir indirectamente a que se cumpla la desigualdad.

## 4. Umbrales y cobertura cero

No hay un umbral mínimo de cobertura en `has_mutated()`, ni un número mínimo de lecturas, ni un umbral de frecuencia de mutación independiente. El único umbral explícito es la fracción `0.5`.

La salida de `counts` evita la división por cero para la metilación:

```cpp
(n_reads > 0 ? unconverted / n_reads : 0.0)
```

en [`methcounts.cpp`, líneas 270--282](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/src/analysis/methcounts.cpp#L270-L282).

Si el total opuesto usado por `has_mutated()` es cero, la comparación correspondiente es `0 < 0`, que es falsa. Esto solo establece que **esa ausencia de observaciones en la orientación de mutación no activa `x`**. No autoriza a concluir que una cobertura de metilación cero —que es otra cantidad— implique necesariamente ausencia de `x` en todos los casos.

La opción `-r`/`--require-covered` elimina sitios no cubiertos de la salida, pero no cambia el criterio de `has_mutated()`; véanse [`methcounts.cpp`, líneas 537--575](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/src/analysis/methcounts.cpp#L537-L575).

## 5. Propagación en `sym`

La combinación de las dos hebras usa [`MSite::add()`](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/src/common/MSite.hpp#L72-L84):

```cpp
if (!is_mutated() && other.is_mutated())
  context += 'x';
```

La etiqueta se conserva si cualquiera de los dos objetos está mutado. La identificación del par requiere posición adyacente, hebra `+` seguida de hebra `-`, en [`symmetric-cpgs.cpp`, líneas 46--50](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/src/utils/symmetric-cpgs.cpp#L46-L50). La combinación se ejecuta en [`process_sites()`](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/src/utils/symmetric-cpgs.cpp#L81-L126).

## 6. Opción `-m` de `sym`

La documentación afirma que `sym -m` conserva sitios mutados:

- [`docs/content/sym.md`, líneas 22--29](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/docs/content/sym.md#L22-L29).
- [`docs/content/sym.md`, líneas 76--88](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/docs/content/sym.md#L76-L88).

Sin embargo, el parser de `main_symmetric_cpgs()` en v1.5.1 no registra `-m` ni `--muts`; las opciones registradas aparecen en [`symmetric-cpgs.cpp`, líneas 130--177](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/src/utils/symmetric-cpgs.cpp#L130-L177).

Además, el flujo observado no contiene una eliminación por defecto de pares mutados. Fusiona los sitios CpG y conserva `x` mediante `MSite::add()`.

**Hecho comprobado:** la documentación de `sym` no coincide con la implementación v1.5.1 respecto a `-m` y al supuesto descarte por defecto.

## 7. Otras operaciones relacionadas

### `merge-methcounts -m`

Es una opción distinta de la documentada para `sym`. `merge-methcounts` registra `-m` como `--mut` y puede marcar el resultado si cualquiera de los sitios fusionados ya está mutado:

- Parser: [`merge-methcounts.cpp`, líneas 360--383](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/src/utils/merge-methcounts.cpp#L360-L383).
- Aplicación: [`merge-methcounts.cpp`, líneas 146--200](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/src/utils/merge-methcounts.cpp#L146-L200).

### `counts-nano`

La documentación indica que `counts-nano` no estima información de mutación ([`docs/content/counts-nano.md`, líneas 10--23](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/docs/content/counts-nano.md#L10-L23)). La salida se escribe con contexto `CpG` fijo en [`nanopore.cpp`, líneas 890--947](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/src/analysis/nanopore.cpp#L890-L947). No se observó generación de `CpGx`.

### `xcounts` y `unxcounts`

`xcounts` elimina el contexto al comprimir el formato ([`xcounts.cpp`, líneas 87--101](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/src/utils/xcounts.cpp#L87-L101)). `unxcounts` reconstruye contextos a partir del genoma con una tabla sin variantes `x` ([`unxcounts.cpp`, líneas 101--153](https://github.com/smithlabcode/dnmtools/blob/9e95a43490f22894ffd7c08db83ac4bb942e5e69/src/utils/unxcounts.cpp#L101-L153)). Un ciclo por esas utilidades puede perder la información de mutación.

## 8. Comparación v1.5.0--v1.5.1

La comparación de las dos copias mostró:

- sin cambio funcional relevante en `methcounts.cpp`, `MSite.hpp` o `symmetric-cpgs.cpp`;
- una eliminación de una variable global no relacionada con mutaciones en `nanopore.cpp`;
- refactorizaciones de estilo, tipos y E/S en `merge-methcounts.cpp` y `unxcounts.cpp`, sin cambio relevante de la lógica de propagación de `x`;
- cambios auxiliares en `bam_record_utils.cpp`, sin cambio de la condición de `has_mutated()`.

No se encontró, por tanto, un cambio entre v1.5.0 y v1.5.1 que explique el predominio observado de `CpGx`.

## 9. Hechos, hipótesis y limitaciones

### Hechos comprobados en el código

- `counts` genera el sufijo `x` mediante una comparación de `G` contra el 50 % del total opuesto.
- No existe un umbral mínimo de cobertura en `has_mutated()`.
- La cobertura de metilación y la cobertura opuesta de mutación son cantidades distintas.
- `sym` propaga `x` al combinar hebras mediante `MSite::add()`.
- `sym` v1.5.1 no registra la opción `-m` descrita en su documentación.
- `counts-nano` no genera información de mutación.

### Hipótesis sobre los archivos del proyecto

Sin inspeccionar los nueve archivos ni sus BAM/SAM de origen, solo pueden plantearse hipótesis:

- que la composición de bases en la orientación opuesta produzca `G < 50 %` en la mayoría de los sitios;
- que el predominio se origine antes de `sym`, durante `counts`;
- que la cobertura mediana superior de `CpGx` sea una consecuencia del proceso de selección o de la disponibilidad de lecturas, no un umbral impuesto por DNMTools.

Estas hipótesis no están demostradas por esta auditoría.

### Limitaciones

- No se analizaron los nueve archivos `*_sym_CpG.meth.gz`.
- No se revisaron sus BAM/SAM, flags de orientación, referencias FASTA ni comandos exactos de generación.
- No se ejecutó una reconstrucción sobre datos reales.
- No se ha establecido un criterio de exclusión, filtrado o reclasificación de `CpGx`.
- La causa del predominio de `CpGx` sigue abierta.

## Conclusión

El origen determinista de la etiqueta está identificado, pero la explicación del predominio observado en los archivos del proyecto no lo está. La evidencia disponible permite afirmar cómo se calcula y propaga `x`, pero no permite todavía inferir por qué aparece en entre el 99,81 % y el 99,90 % de los registros ni justificar la exclusión o reclasificación de esos sitios.
Los recursos y resultados de la ejecución real del validador (`12299959`) se
documentan en [docs/pruebas.md](pruebas.md), que es la referencia operativa del
job y de su informe TSV.
