# TaludesFEM v0.4 — Estabilidad de taludes por equilibrio límite

Programa de escritorio (Windows, un solo `.exe`) para calcular el factor de seguridad de taludes con
**9 métodos de equilibrio límite en dovelas**, varios estratos y nivel freático o coeficiente ru.
Interfaz en español, unidades kPa / t/m² / kg/cm², ayudas (ⓘ) en cada parámetro y pestaña **Info**.

> Nota sobre el nombre: la versión 0.4 es *solo equilibrio límite*. Se conserva «FEM» por coherencia con
> ZapataFEM y PilotesFEM; la reducción de resistencia por elementos finitos (SRM) queda para una versión futura.

## Métodos
| Método | Superficies | Equilibrio que cumple |
|---|---|---|
| Fellenius (ordinario) | circular | momentos (sin fuerzas entre dovelas) |
| Bishop simplificado | circular | momentos |
| Janbu simplificado | cualquiera | fuerzas horizontales |
| Janbu corregido (f0) | cualquiera | fuerzas horizontales |
| Lowe–Karafiath | cualquiera | fuerzas |
| Cuerpo de Ingenieros 1 y 2 | cualquiera | fuerzas |
| Spencer | cualquiera | fuerzas y momentos |
| Morgenstern–Price (semiseno, constante, trapezoidal) | cualquiera | fuerzas y momentos |

Todos salen de una formulación general (Fredlund–Krahn), con X = λ·f(x)·E entre dovelas.

## Funciones
- Terreno por puntos (con bermas) y generador de talud simple. Estratos horizontales con c', φ', γ, γsat.
- Agua: sin agua, línea freática (presión hidrostática vertical) o ru.
- Superficie: búsqueda circular automática, búsqueda no circular optimizada, círculo manual o poligonal manual.
- Resultados: superficie crítica, comparación de los 9 métodos, malla de búsqueda, tabla de fuerzas por dovela, resumen.
- Exporta png, resumen.txt, factores_seguridad.csv y proyecto `.tfem` (Archivo → Exportar resultados).
- **Informe técnico** en PDF o Word (Archivo → Informe en PDF / Informe en Word): encabezado con proyecto, cliente y
  responsable, datos, figuras, FS por método, veredicto contra el FS requerido, metodología, limitaciones y anexo con las dovelas.
- **Exportación de datos a Excel** (Archivo → Exportar datos a Excel): resumen, terreno, estratos, freática, superficie,
  dovelas, una hoja de fuerzas por método (N', S, E, X) y la malla de búsqueda.

## Sismo pseudo-estático según AGIES (nuevo en v0.4)
Panel «Sismo pseudo-estático según AGIES» (izquierda). Al marcarlo se calculan **dos condiciones**, cada una con su propia
superficie crítica: la **estática** (FS requerido 1.5 permanente o 1.35 temporal) y la **sísmica** (FS requerido 1.10).
- Sobre cada dovela actúa, en su centroide, una fuerza horizontal **kh·W** hacia el lado del deslizamiento y una vertical
  **kv·W** (positiva hacia arriba). Entra en el equilibrio de fuerzas y de momentos de los 9 métodos.
- Parámetros de AGIES NSE 2 que calcula el programa: Scs = Scr·Fa·Na; Scd = Kd·Scs con Kd = 0.66 (sismo ordinario),
  0.80 (severo), 1.00 (extremo) y 0.55 (mínimo); **AMSd = 0.40·Scd** (equivalente al PGA). Para taludes bajo edificación,
  NSE 2 (10.3.2) pide FS ≥ 1.1 con sismo ordinario (obra categoría II), severo (III) o extremo (IV); NSE 2.1 (7.4):
  FS ≥ 1.50 permanente, ≥ 1.35 temporal en estático y ≥ 1.10 con sismo. Se puede dar Scr, la AMS o kh directamente.
- **AGIES no define el coeficiente kh del método pseudo-estático.** Aquí kh = f·AMSd con f elegido por el ingeniero
  (por defecto 0.5, práctica usual: Hynes-Griffin y Franklin 1984, FHWA). Con f = 1.0 se obtiene el caso más conservador.
  Documente el valor elegido; el informe lo declara. Scr, Fa y Na deben tomarse de la edición vigente de NSE 2 para el sitio.
- No se aumenta la presión de poros ni se reduce la resistencia del suelo por el sismo.
- **Anclajes con sismo**: el diseño automático dimensiona para ambas condiciones (estática y sísmica) y toma la más exigente.
- Resultados: gráficos y resumen con las dos condiciones, tabla estático vs. sísmico por método en el informe, hoja «Sismo»
  en el Excel y columna de fuerza sísmica por dovela. Ejemplos: `ejemplos/talud_con_sismo.tfem` y
  `ejemplos/talud_con_anclajes_y_sismo.tfem`.

## Anclajes pretensados (v0.3)
Panel «Anclajes pretensados» (izquierda) y pestaña **Anclajes** (resultados).
- **Diseño automático** (botón ⚓): reparte filas de anclajes en la cara del talud y calcula la carga de diseño Td mínima
  para alcanzar el FS requerido, buscando de nuevo la superficie crítica con los anclajes puestos. Entrega, por anclaje:
  cota y posición de la cabeza, inclinación, **longitud libre** (hasta pasar la superficie de falla más un margen),
  **longitud del bulbo** (Lb = Td·FSb/(π·D·qs)), longitud total, **carga de diseño, de tensado (bloqueo) y de prueba (1.33·Td)**,
  **tendón** (n.º de torones 0.6'' o diámetro de barra), diámetro de perforación, separación, FS de adherencia y uso del acero.
  Si la carga por anclaje resulta excesiva, densifica la malla de anclajes (menor separación).
- **Modo manual**: edite la tabla de anclajes y marque «Incluir los anclajes…».
- Los anclajes entran en el equilibrio de fuerzas y de momentos de los 9 métodos. Cada anclaje aplica Td/separación
  (kN por metro de talud) en el punto donde su tendón corta la superficie de falla; si cae dentro del bulbo solo cuenta la
  adherencia restante, y si cae después del extremo no aporta. El gráfico muestra los anclajes y la superficie crítica sin ellos.
- Criterios de referencia (PTI DC35.1 / FHWA GEC-4): Td ≤ 0.60·GUTS, prueba ≤ 0.80·GUTS, bloqueo ≤ 0.70·GUTS,
  libre ≥ 4.5 m (torón) o 3 m (barra), FS de adherencia ≥ 2. **Es un prediseño**: la adherencia qs debe confirmarse con ensayos
  de arrancamiento; no se diseñan la placa de apoyo, la protección contra corrosión ni la estabilidad del grupo de anclajes.
- Los anclajes aparecen en el informe (PDF/Word) y en el Excel (hoja «Anclajes»).

## Novedades de la v0.4
- Sismo pseudo-estático con los parámetros de AGIES NSE 2 / NSE 2.1, condición estática y sísmica a la vez, diseño de anclajes para ambas.
- Fellenius con cargas externas usa el equilibrio de momentos (brazo real de la fuerza sísmica).

## Novedades de la v0.3
- Diseño y verificación de anclajes pretensados (ver arriba), con ejemplo `ejemplos/talud_con_anclajes.tfem`.

## Novedades de la v0.2
- Informe PDF/Word y exportación a Excel.
- Corregido el gráfico de la malla de búsqueda: los centros muy desfavorables ya no aplastan la escala de colores.

## Validación (`python validar_taludes.py`)
- ACADS EX1(a) frente a Slide2: Bishop 0.985, Spencer 0.984, M-P 0.984, Janbu corregido 0.988 (error ≤ 0.26 %).
  Frente al FS de referencia del ACADS (1.00) el error es 1.6 %.
- φ = 0, números de estabilidad de Taylor (β = 90°, 75°, 60°): error ≤ 0.34 %.
- Coherencia interna: Bishop general = forma cerrada, invariancia al espejo, M-P con f constante = Spencer,
  residuos de equilibrio de Spencer ≈ 0.
- Anclajes: T = 0 equivale a no tener anclajes; Bishop en forma cerrada = formulación general con anclajes; invariancia al
  espejo; equilibrio global (ΣFx, ΣFy, ΣM ≈ 1e-17); FS crece con la carga; caso φ = 0 contra una expresión independiente
  (error 0.01 %); aporte lineal dentro del bulbo; el diseño automático cumple el FS y deja el bulbo más allá de la superficie.
- Sismo: coincide con la cuña plana de Culmann (kh y kv, error 0 %), con el equilibrio de momentos en arcilla φ = 0, es invariante al espejo, cumple el equilibrio global (≈ 1e-17), el FS baja al subir kh y el diseño de anclajes con sismo cumple el FS sísmico.
- Orden esperado de métodos; FS decrece al subir la freática; superficie no circular ≤ circular en un estrato débil.

## Limitaciones de la v0.4
- Sismo solo pseudo-estático (sin análisis dinámico ni desplazamientos de Newmark). Sin sobrecargas, otros refuerzos (geomallas, clavos) ni grietas de tracción. Sin SRM-FEM ni Janbu GPS.
- Presión de poros hidrostática vertical (algo conservadora si hay flujo en el talud).
- La búsqueda no circular es una optimización local desde el círculo crítico: puede quedar en un mínimo local
  y su FS varía ~1 % con el número de dovelas. Para decisiones de diseño, compruebe con una poligonal manual.
- Spencer / M-P pueden avisar de empuje interdovela con tracción; revise esos casos.
- Es una herramienta de apoyo: los resultados deben ser verificados por un ingeniero responsable.

## Obtener el .exe sin instalar Python (GitHub Actions)
1. Cree un repositorio en GitHub (nombre sin punto al final, p. ej. `TaludesFEM`).
2. Suba **el contenido** de esta carpeta (no la carpeta misma), incluida `.github/workflows/construir-taludes.yml`.
3. Pestaña **Actions** → «Construir TaludesFEM.exe» → **Run workflow**.
4. Al terminar (unos 5–10 min), abra la ejecución y descargue **TaludesFEM-windows** en *Artifacts*.

Alternativa con Python 3.11+: ejecute `construir_windows.bat` → `dist\TaludesFEM.exe`.

Prueba sin interfaz: `TaludesFEM.exe --autotest carpeta [proyecto.tfem]`.
