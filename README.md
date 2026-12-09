# TaludesFEM v0.3 — Estabilidad de taludes por equilibrio límite

Programa de escritorio (Windows, un solo `.exe`) para calcular el factor de seguridad de taludes con
**9 métodos de equilibrio límite en dovelas**, varios estratos y nivel freático o coeficiente ru.
Interfaz en español, unidades kPa / t/m² / kg/cm², ayudas (ⓘ) en cada parámetro y pestaña **Info**.

> Nota sobre el nombre: la versión 0.3 es *solo equilibrio límite*. Se conserva «FEM» por coherencia con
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

## Anclajes pretensados (nuevo en v0.3)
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
- Orden esperado de métodos; FS decrece al subir la freática; superficie no circular ≤ circular en un estrato débil.

## Limitaciones de la v0.3
- Sin sismo, sobrecargas, otros refuerzos (geomallas, clavos) ni grietas de tracción. Sin SRM-FEM ni Janbu GPS.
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
