# TaludesFEM v0.1 — Estabilidad de taludes por equilibrio límite

Programa de escritorio (Windows, un solo `.exe`) para calcular el factor de seguridad de taludes con
**9 métodos de equilibrio límite en dovelas**, varios estratos y nivel freático o coeficiente ru.
Interfaz en español, unidades kPa / t/m² / kg/cm², ayudas (ⓘ) en cada parámetro y pestaña **Info**.

> Nota sobre el nombre: la versión 0.1 es *solo equilibrio límite*. Se conserva «FEM» por coherencia con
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
- Exporta png, resumen.txt, factores_seguridad.csv y proyecto `.tfem`.

## Validación (`python validar_taludes.py`)
- ACADS EX1(a) frente a Slide2: Bishop 0.985, Spencer 0.984, M-P 0.984, Janbu corregido 0.988 (error ≤ 0.26 %).
  Frente al FS de referencia del ACADS (1.00) el error es 1.6 %.
- φ = 0, números de estabilidad de Taylor (β = 90°, 75°, 60°): error ≤ 0.34 %.
- Coherencia interna: Bishop general = forma cerrada, invariancia al espejo, M-P con f constante = Spencer,
  residuos de equilibrio de Spencer ≈ 0.
- Orden esperado de métodos; FS decrece al subir la freática; superficie no circular ≤ circular en un estrato débil.

## Limitaciones de la v0.1
- Sin sismo, sobrecargas, refuerzos ni grietas de tracción. Sin SRM-FEM ni Janbu GPS.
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
