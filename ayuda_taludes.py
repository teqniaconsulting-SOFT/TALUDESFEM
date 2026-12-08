"""Textos de ayuda de TaludesFEM (tooltips y pestaña Info). Usa las unidades de ayuda_suelos."""
from __future__ import annotations

import ayuda_suelos as AY

PARAMS = {
    "unid": dict(nombre="Unidades", simbolo="", unidad="",
                 que="Cambia cómo se muestran y se escriben presiones (c') y pesos unitarios (γ). Internamente todo "
                     "se calcula en kPa y kN/m³ sin pérdida de precisión.", ensayo="—", tipico=None),
    "H": dict(nombre="Altura del talud", simbolo="H", unidad="m",
              que="Diferencia de cota entre la corona y el pie del talud. Define la geometría del «talud simple».",
              ensayo="Del levantamiento topográfico o del diseño del corte/terraplén.", tipico=None),
    "cot": dict(nombre="Inclinación del talud", simbolo="H:V", unidad="",
                que="Relación horizontal : vertical. 2 significa 2H:1V (26.6°); 1.5 significa 1.5H:1V (33.7°). "
                    "Cuanto más empinado, menor el factor de seguridad.",
                ensayo="Topografía o diseño.", tipico=None),
    "Lc": dict(nombre="Longitud de corona y de pie", simbolo="", unidad="m",
               que="Largo del terreno horizontal sobre la corona y bajo el pie que se incluye en el modelo. "
                   "Conviene que sea ≥ 1.5·H para que las superficies profundas no se salgan del modelo.",
               ensayo="—", tipico=None),
    "pts": dict(nombre="Puntos del terreno", simbolo="x, y", unidad="m",
                que="Perfil de la superficie del terreno como polilínea, de izquierda a derecha (x creciente). "
                    "Puede incluir bermas y quiebres. La cota y es absoluta; los fondos de los estratos usan las mismas cotas.",
                ensayo="Levantamiento topográfico (secciones transversales).", tipico=None),
    "fondo": dict(nombre="Cota del fondo del estrato", simbolo="y", unidad="m",
                  que="Cota (la misma referencia que el terreno) del límite inferior del estrato, horizontal. "
                      "El último estrato se extiende hacia abajo sin límite (∞).",
                  ensayo="Sondeos y perfil estratigráfico.", tipico=None),
    "cohesion": dict(nombre="Cohesión efectiva del estrato", simbolo="c'", unidad="p",
                     que="Resistencia al corte a esfuerzo normal efectivo nulo. En suelos granulares y en largo plazo es "
                         "pequeña o cero; en arcillas preconsolidadas o suelos residuales cementados puede ser apreciable. "
                         "Para arcilla en condición NO drenada (corto plazo) use c = su y φ = 0.",
                     ensayo="Triaxial CU con medición de presión de poros o CD (c', φ'); corte directo consolidado-drenado. "
                            "Para su: triaxial UU, compresión simple o veleta de campo.",
                     tipico=[("Arcilla blanda (su)", 10, 40, "p"), ("Arcilla firme (c')", 10, 30, "p"),
                             ("Suelo residual", 5, 30, "p"), ("Arena / grava", 0, 5, "p")]),
    "phi": dict(nombre="Ángulo de fricción efectivo", simbolo="φ'", unidad="°",
                que="Define cuánta resistencia gana el suelo al aumentar el esfuerzo normal efectivo. Es el parámetro "
                    "que más influye en suelos friccionantes. Use φ = 0 solo para arcillas no drenadas (con c = su).",
                ensayo="Triaxial CU/CD, corte directo; correlaciones con SPT/CPT para arenas (valores orientativos).",
                tipico=[("Arcilla", 18, 28, "-"), ("Limo", 25, 32, "-"), ("Arena", 28, 38, "-"), ("Grava", 34, 45, "-")]),
    "gamma": dict(nombre="Peso unitario sobre la freática", simbolo="γ", unidad="g",
                  que="Peso unitario total (natural o húmedo) del suelo no saturado. Define el peso de las dovelas "
                      "sobre el nivel freático.",
                  ensayo="Muestras inalteradas: peso/volumen (ASTM D2937) o cono de arena en campo.",
                  tipico=[("Suelos finos", 16, 20, "g"), ("Arena y grava", 18, 22, "g")]),
    "gamma_sat": dict(nombre="Peso unitario saturado", simbolo="γsat", unidad="g",
                      que="Peso unitario con todos los vacíos llenos de agua; se usa bajo la superficie freática "
                          "(las presiones de poros se calculan aparte). Debe ser ≥ γ.",
                      ensayo="Del peso unitario y la gravedad específica (Gs) y la humedad de saturación.",
                      tipico=[("Suelos finos", 17, 21, "g"), ("Arena y grava", 19, 23, "g")]),
    "agua": dict(nombre="Presión de poros", simbolo="u", unidad="",
                 que="Sin agua: u = 0. Superficie freática: u = γw·(profundidad vertical bajo la freática) en la base "
                     "de cada dovela (hipótesis hidrostática vertical, algo conservadora con flujo). ru: u = ru·γ·h, "
                     "coeficiente global de presión de poros (Bishop–Morgenstern).",
                 ensayo="Piezómetros y pozos de observación; medir en época lluviosa (caso crítico).", tipico=None),
    "ru": dict(nombre="Coeficiente de presión de poros", simbolo="ru", unidad="-",
               que="Relación u/(γ·h). Valores usuales 0 a 0.5. Solo se usa si no hay superficie freática.",
               ensayo="Piezómetros (u medida) y peso de tierras sobre el punto.", tipico=None),
    "sup": dict(nombre="Tipo de superficie de falla", simbolo="", unidad="",
                que="Búsqueda circular: prueba miles de círculos y afina el crítico. Búsqueda no circular: parte del "
                    "círculo crítico y optimiza una polilínea (útil con estratos débiles delgados). Manual: usted "
                    "define el círculo o la polilínea y el programa calcula todos los métodos.",
                ensayo="Criterio del ingeniero; las fallas reales con estratos débiles suelen ser no circulares.",
                tipico=None),
    "metodo": dict(nombre="Método de la búsqueda", simbolo="", unidad="",
                   que="Método con que se afina la superficie crítica (la malla inicial siempre usa Bishop). Spencer o "
                       "Morgenstern–Price son los más completos (cumplen equilibrio de fuerzas y de momentos).",
                   ensayo="—", tipico=None),
    "ndov": dict(nombre="Número de dovelas", simbolo="n", unidad="",
                 que="La masa deslizante se divide en dovelas verticales. Con 30–50 el resultado ya no cambia "
                     "(< 0.5 %). Además se añaden bordes en los quiebres del terreno y de la superficie.",
                 ensayo="—", tipico=None),
    "fint": dict(nombre="Función de interdovela (Morgenstern–Price)", simbolo="f(x)", unidad="",
                 que="Forma de la relación entre fuerza cortante y normal entre dovelas: X = λ·f(x)·E. Semiseno es "
                     "la usual; constante equivale a Spencer; trapezoidal es intermedia. El FS casi no cambia con f(x).",
                 ensayo="—", tipico=None),
    "busq": dict(nombre="Precisión de la búsqueda", simbolo="", unidad="",
                 que="Rápida (~2 s): malla gruesa de centros. Normal (~5 s). Fina (~20 s): malla densa; úsela para "
                     "el cálculo final. En la no circular suma varios segundos más.",
                 ensayo="—", tipico=None),
    "fsreq": dict(nombre="Factor de seguridad requerido", simbolo="FSreq", unidad="-",
                  que="Valor mínimo que debe cumplir el talud. Orientativo: 1.5 largo plazo (estático), 1.3 condición "
                      "temporal o de construcción, ~1.1 con sismo. Debe tomarse de la norma o criterio del proyecto.",
                  ensayo="Norma aplicable / criterio del proyecto.", tipico=None),
}

# ensayo -> qué entrega (se reutiliza la tabla de ayuda_suelos y se añade lo propio de taludes)
ENSAYOS_TALUD = [
    ("Triaxial CU con presión de poros / CD", "c', φ' (análisis de esfuerzos efectivos, largo plazo)"),
    ("Corte directo consolidado-drenado; corte residual", "c', φ'; φ residual para deslizamientos antiguos o superficies preexistentes"),
    ("Triaxial UU, compresión simple, veleta de campo", "su (c = su, φ = 0) para arcillas en corto plazo / construcción"),
    ("Peso unitario (ASTM D2937), densidad en sitio", "γ y γsat"),
    ("Piezómetros / pozos de observación", "Posición de la freática y presiones de poros"),
    ("Topografía y sondeos", "Perfil del terreno, espesores y cotas de los estratos"),
]

METODOS_INFO = [
    ("Fellenius (ordinario)", "momentos", "No (resultante paralela a la base)", "Circular",
     "Es el más simple y conservador (5–20 % bajo los rigurosos, más con presión de poros alta). Útil como verificación."),
    ("Bishop simplificado", "momentos", "Fuerzas horizontales entre dovelas, sin cortante (X = 0)", "Circular",
     "Muy usado; en círculos suele diferir menos de 5 % de los métodos rigurosos."),
    ("Janbu simplificado", "fuerzas", "Horizontales (X = 0)", "Cualquiera",
     "Sin corrección tiende a ser conservador (5–15 %)."),
    ("Janbu corregido", "fuerzas", "Horizontales + factor f0", "Cualquiera",
     "Janbu simplificado × f0 (depende de la forma de la superficie y de c/φ) para compensar el cortante omitido."),
    ("Lowe–Karafiath", "fuerzas", "Inclinación = promedio de pendiente del terreno y de la base", "Cualquiera",
     "Tiende a dar valores algo mayores que Bishop/Spencer."),
    ("Cuerpo de Ingenieros 1 y 2", "fuerzas", "Inclinación = recta corona–pie (1) o pendiente local del terreno (2)", "Cualquiera",
     "Método histórico de USACE; el 2 suele dar los valores más altos."),
    ("Spencer", "fuerzas y momentos", "Inclinación constante θ (se calcula)", "Cualquiera",
     "Riguroso. Recomendado para el cálculo final."),
    ("Morgenstern–Price", "fuerzas y momentos", "X = λ·f(x)·E con f(x) elegida", "Cualquiera",
     "Riguroso. Con f = constante coincide con Spencer."),
]


def tooltip(k, U):
    d = PARAMS[k]
    sim = f" ({d['simbolo']})" if d["simbolo"] else ""
    un = d["unidad"]
    un = U["p"] if un == "p" else U["g"] if un == "g" else un
    un = f" [{un}]" if un and un != "-" else ""
    h = [f"<b>{d['nombre']}{sim}{un}</b><br>{d['que']}", f"<br><br><b>¿De dónde se obtiene?</b><br>{d['ensayo']}"]
    if d["tipico"]:
        h.append("<br><br><b>Valores orientativos:</b><br>" + "<br>".join(AY.rango(d["tipico"], U)))
    return "<table width='420'><tr><td>" + "".join(h) + "</td></tr></table>"


def html_info(U):
    f = ["<h2>Guía de parámetros, métodos y resultados — estabilidad de taludes</h2>",
         "<p>Pase el ratón sobre cualquier campo para ver una descripción corta. Aquí se resume todo. Los valores "
         "orientativos sirven para ubicar el orden de magnitud; <b>no sustituyen al estudio de suelos</b>.</p>",
         f"<p><b>Unidades en uso:</b> c' en <b>{U['p']}</b>, γ en <b>{U['g']}</b>, fuerzas por metro de ancho en "
         f"<b>{U['f']}</b>, longitudes en m. Equivalencia: 1 t/m² = 9.807 kPa = 0.1 kg/cm².</p>",
         "<h3>1. Parámetros de entrada</h3>",
         "<table border='1' cellspacing='0' cellpadding='5' width='100%'><tr bgcolor='#d9d9d9'><th>Parámetro</th>"
         "<th>Qué es</th><th>Ensayo / de dónde sale</th><th>Valores orientativos</th></tr>"]
    for k in ("H", "cot", "Lc", "pts", "fondo", "cohesion", "phi", "gamma", "gamma_sat", "agua", "ru", "sup", "metodo",
              "ndov", "fint", "busq", "fsreq"):
        d = PARAMS[k]
        sim = f" ({d['simbolo']})" if d["simbolo"] else ""
        un = d["unidad"]
        un = U["p"] if un == "p" else U["g"] if un == "g" else un
        un = f"<br><i>[{un}]</i>" if un and un != "-" else ""
        tip = "<br>".join(AY.rango(d["tipico"], U)) if d["tipico"] else "—"
        f.append(f"<tr valign='top'><td><b>{d['nombre']}</b>{sim}{un}</td><td>{d['que']}</td><td>{d['ensayo']}</td><td>{tip}</td></tr>")
    f.append("</table><h3>2. Ensayos y qué parámetros entregan</h3>"
             "<table border='1' cellspacing='0' cellpadding='5' width='100%'><tr bgcolor='#d9d9d9'><th>Ensayo</th><th>Entrega</th></tr>")
    for a, b in ENSAYOS_TALUD:
        f.append(f"<tr valign='top'><td>{a}</td><td>{b}</td></tr>")
    f.append("</table><h3>3. Métodos de equilibrio límite incluidos</h3>"
             "<p>Todos dividen la masa deslizante en dovelas verticales y comparan la resistencia al corte disponible con "
             "la necesaria para el equilibrio: <b>FS = resistencia disponible / resistencia movilizada</b> (misma "
             "reducción de c' y tanφ' en toda la superficie). Se diferencian en qué ecuaciones de equilibrio cumplen y en "
             "la hipótesis sobre las fuerzas entre dovelas.</p>"
             "<table border='1' cellspacing='0' cellpadding='5' width='100%'><tr bgcolor='#d9d9d9'><th>Método</th>"
             "<th>Equilibrio global</th><th>Fuerzas entre dovelas</th><th>Superficie</th><th>Comentario</th></tr>")
    for r in METODOS_INFO:
        f.append("<tr valign='top'>" + "".join(f"<td>{x}</td>" for x in r) + "</tr>")
    f.append("</table>")
    f.append("<h3>4. Cómo leer los resultados</h3><ul>"
             "<li><b>FS crítico:</b> el menor factor de seguridad encontrado. FS &lt; 1 indica inestabilidad; debe superar el "
             "FS requerido.</li>"
             "<li>Los métodos <b>rigurosos</b> (Spencer, Morgenstern–Price) cumplen todo el equilibrio y son la referencia; "
             "los otros se muestran para contrastar. Si Fellenius o Janbu simplificado dan mucho menos, es normal.</li>"
             "<li><b>Avisos:</b> «fuerza normal negativa» o «empuje interdovela negativo» indican posible tracción "
             "(grieta de tracción cerca de la corona) o una superficie poco realista; revise la superficie.</li>"
             "<li><b>Malla de búsqueda:</b> mapa del FS mínimo por centro de círculo; el crítico debe quedar "
             "dentro de la malla y no en su borde (si queda en el borde, amplíe el talud o use «Fina»).</li>"
             "<li>Con superficie <b>no circular</b> compare con el círculo: una diferencia grande indica control por un "
             "estrato débil.</li></ul>")
    f.append("<h3>5. Alcance</h3><p>Equilibrio límite 2D en deformación plana, esfuerzos efectivos, estratos horizontales, "
             "superficie freática o ru, superficies circulares y poligonales. <b>No incluye (v0.1):</b> sismo "
             "pseudoestático, sobrecargas, refuerzos (anclajes, geotextiles, clavos), grietas de tracción, flujo "
             "transitorio ni reducción de resistencia por elementos finitos. La presión de poros se supone hidrostática "
             "vertical bajo la freática (algo conservadora con flujo paralelo al talud).</p>")
    return "".join(f)
