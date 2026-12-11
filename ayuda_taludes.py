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
    "sis_usar": dict(nombre="Incluir análisis sísmico pseudo-estático", simbolo="", unidad="",
                     que="Si está marcado se calculan DOS condiciones: la estática (FS requerido arriba) y la sísmica, "
                         "con una fuerza horizontal kh·W (y vertical kv·W) en el centroide de cada dovela. Cada una "
                         "busca su propia superficie crítica y se compara con su FS requerido (AGIES NSE 2.1: 1.5 estático, "
                         "1.10 con sismo).", ensayo="AGIES NSE 2 y NSE 2.1 (sección 7.4).", tipico=None),
    "sis_modo": dict(nombre="Cómo definir el sismo", simbolo="", unidad="",
                     que="«Desde Scr»: se calcula Scs = Scr·Fa·Na, Scd = Kd·Scs y AMSd = 0.40·Scd (NSE 2). «Desde la "
                         "aceleración máxima»: se da directamente AMSd en g (por ejemplo de un estudio de sitio). "
                         "«Directo»: se escribe kh.", ensayo="NSE 2 (4.5, 4.5.6) y estudio de amenaza del sitio.", tipico=None),
    "sis_sismo": dict(nombre="Sismo de diseño (Kd)", simbolo="Kd", unidad="",
                      que="Factor de escala del sismo: ordinario 0.66 (10 % en 50 años), severo 0.80 (5 %), extremo 1.00 "
                          "(2 %), mínimo 0.55 (excepción).", ensayo="NSE 2, tabla 4.5.3-1.", tipico=None),
    "sis_cat": dict(nombre="Categoría de obra", simbolo="", unidad="",
                    que="Para un talud que soporta una edificación, NSE 2 (10.3.2) pide FS ≥ 1.1 aplicando el sismo "
                        "ordinario (categoría II), severo (III) o extremo (IV). Al elegirla se ajusta el sismo de diseño.",
                    ensayo="NSE 1 (categoría de ocupación) y NSE 2, 10.3.2.", tipico=None),
    "sis_Scr": dict(nombre="Ordenada espectral del sitio Scr", simbolo="Scr", unidad="g",
                    que="Ordenada espectral de periodo corto del sismo de referencia en el sitio (roca, 5 % de "
                        "amortiguamiento). Es un dato por municipio o sitio de AGIES NSE 2.",
                    ensayo="NSE 2: tabla/mapa de zonificación sísmica del municipio o estudio de sitio.", tipico=None),
    "sis_Fa": dict(nombre="Coeficiente de sitio Fa", simbolo="Fa", unidad="",
                   que="Amplificación por clase de sitio para periodos cortos. 1.0 equivale a roca firme; suelos más "
                       "blandos dan valores distintos de 1.", ensayo="NSE 2, tablas de Fa según clase de sitio e índice de sismicidad.",
                   tipico=None),
    "sis_Na": dict(nombre="Factor de cercanía a fallas Na", simbolo="Na", unidad="",
                   que="Amplificación por cercanía a fallas activas (NSE 2, 4.6.2). 1.0 si no aplica.",
                   ensayo="NSE 2, 4.6.2 (tablas por tipo de fuente y distancia).", tipico=None),
    "sis_AMS": dict(nombre="Aceleración máxima del suelo AMSd", simbolo="AMSd", unidad="g",
                    que="Equivalente a la aceleración pico del suelo (PGA) del sismo de diseño. NSE 2 la define como "
                        "AMSd = 0.40·Scd y la señala como base para licuación y estabilidad de taludes.",
                    ensayo="NSE 2, 4.5.6, o estudio de amenaza sísmica del sitio.", tipico=None),
    "sis_fkh": dict(nombre="Fracción f de la AMS que se usa como kh", simbolo="f", unidad="",
                    que="kh = f·AMSd. <b>AGIES no fija este valor</b>: es criterio del ingeniero. La práctica usual toma "
                        "f = 0.5 (Hynes-Griffin y Franklin 1984; FHWA) porque el pico de la aceleración dura muy poco y "
                        "el talud tolera desplazamientos pequeños; f = 1.0 es el caso más conservador.",
                    ensayo="Criterio del proyecto / práctica geotécnica; documéntelo en el informe.", tipico=None),
    "sis_kh": dict(nombre="Coeficiente sísmico horizontal kh", simbolo="kh", unidad="",
                   que="Fuerza horizontal = kh·W aplicada en el centroide de cada dovela hacia el lado del "
                       "deslizamiento. Valores usuales 0.05 a 0.30.", ensayo="Se calcula de la AMS, o se escribe directo.",
                   tipico=None),
    "sis_kv": dict(nombre="Coeficiente sísmico vertical (fracción de kh)", simbolo="kv/kh", unidad="",
                   que="kv = (kv/kh)·kh. Positivo = fuerza hacia arriba (reduce el peso, caso más desfavorable). Es "
                       "usual despreciarlo (0) o tomar 0.5·kh.", ensayo="Criterio del proyecto.", tipico=None),
    "sis_fs": dict(nombre="Factor de seguridad sísmico requerido", simbolo="FSsis", unidad="-",
                   que="AGIES NSE 2.1 (7.4) y NSE 2 (10.3.2): FS ≥ 1.10 para condiciones sísmicas en todos los casos. "
                       "El estático se fija en «Factor de seguridad requerido» (1.5 permanente, 1.35 temporal).",
                   ensayo="NSE 2.1, 7.4; NSE 2, 10.3.2.", tipico=None),
    "anc_usar": dict(nombre="Incluir anclajes", simbolo="", unidad="",
                     que="Si está marcado, los anclajes de la tabla actúan en el análisis: cada uno aplica a la masa "
                         "deslizante una fuerza Td/separación (por metro de talud) en el punto donde su tendón corta la "
                         "superficie de falla, dirigida hacia el interior del talud. Si el corte cae en el bulbo solo "
                         "cuenta la adherencia que queda más allá; si cae después del extremo, el anclaje no ayuda.",
                     ensayo="—", tipico=None),
    "anc_inc": dict(nombre="Inclinación del anclaje", simbolo="i", unidad="°",
                    que="Ángulo del tendón bajo la horizontal. Entre 10° y 25° es lo usual: menos de 10° dificulta la "
                        "inyección (aire atrapado), y más de 30° desperdicia fuerza horizontal.",
                    ensayo="Criterio de diseño y de la maquinaria de perforación.", tipico=None),
    "anc_sv": dict(nombre="Separación vertical entre filas", simbolo="sv", unidad="m",
                   que="Distancia en altura entre filas de anclajes. Usual 2 a 4 m. Si la carga por anclaje resulta "
                       "excesiva, el programa reduce sv y sh automáticamente.",
                   ensayo="Criterio de diseño.", tipico=None),
    "anc_dcresta": dict(nombre="Primera fila bajo la corona", simbolo="", unidad="m",
                        que="Profundidad de la primera fila de cabezas respecto a la corona del talud.",
                        ensayo="Criterio de diseño.", tipico=None),
    "anc_dpie": dict(nombre="Última fila sobre el pie", simbolo="", unidad="m",
                     que="Altura de la última fila de cabezas sobre el pie del talud.",
                     ensayo="Criterio de diseño.", tipico=None),
    "anc_sh": dict(nombre="Separación horizontal", simbolo="sh", unidad="m",
                   que="Distancia entre anclajes de una misma fila, perpendicular al plano de la sección. La carga por "
                       "metro de talud es Td/sh. Usual 2 a 4 m.",
                   ensayo="Criterio de diseño.", tipico=None),
    "anc_D": dict(nombre="Diámetro de perforación", simbolo="D", unidad="mm",
                  que="Diámetro del barreno del bulbo. Con la adherencia última define la longitud de bulbo: "
                      "Lb = Td·FSb / (π·D·qs).",
                  ensayo="Equipo de perforación disponible.", tipico=[("Anclajes en suelo", 100, 200, "-")]),
    "anc_qs": dict(nombre="Adherencia última lechada–suelo", simbolo="qs", unidad="p",
                   que="Esfuerzo cortante último que el suelo (o roca) puede transmitir a la lechada del bulbo. Es el "
                       "dato más sensible del diseño: debe confirmarse con ensayos de arrancamiento (pruebas de carga).",
                   ensayo="Ensayos de arrancamiento en campo; correlaciones con SPT/CPT (FHWA GEC-4, PTI) para prediseño.",
                   tipico=[("Arcilla firme", 30, 100, "p"), ("Arena media a densa", 100, 250, "p"),
                           ("Grava densa", 200, 400, "p"), ("Roca meteorizada", 500, 1000, "p")]),
    "anc_FSb": dict(nombre="FS de adherencia", simbolo="FSb", unidad="-",
                    que="Factor de seguridad aplicado a la adherencia última para obtener la longitud de bulbo. "
                        "Usual 2.0 (PTI).", ensayo="Norma de diseño del proyecto.", tipico=None),
    "anc_acero": dict(nombre="Tipo de acero", simbolo="", unidad="",
                      que="Torón de 0.6'' (15.2 mm, fpu 1860 MPa, 140 mm², 260 kN de rotura por torón) o barra pretensada "
                          "(1080/1230 MPa). La carga de diseño no debe pasar de 0.60·GUTS.",
                      ensayo="Catálogo del proveedor.", tipico=None),
    "anc_margen": dict(nombre="Margen del bulbo", simbolo="", unidad="m",
                       que="Distancia mínima entre la superficie de falla crítica y el inicio del bulbo. La longitud libre "
                           "se calcula hasta pasar la superficie crítica (con los anclajes puestos) más este margen. "
                           "Mínimo usual 1.5 m.", ensayo="Criterio de diseño.", tipico=None),
    "anc_bloqueo": dict(nombre="Carga de tensado (bloqueo) / Td", simbolo="", unidad="-",
                        que="Fracción de la carga de diseño con que se bloquea el anclaje después de tensar. 1.0 = se "
                            "tensa a la carga de diseño. La carga de prueba es 1.33·Td (PTI).",
                        ensayo="Especificación del proyecto.", tipico=None),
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
              "ndov", "fint", "busq", "fsreq", "sis_usar", "sis_modo", "sis_sismo", "sis_cat", "sis_Scr", "sis_Fa", "sis_Na", "sis_AMS", "sis_fkh", "sis_kh", "sis_kv", "sis_fs", "anc_usar", "anc_inc", "anc_sv", "anc_dcresta", "anc_dpie",
              "anc_sh", "anc_D", "anc_qs", "anc_FSb", "anc_acero", "anc_margen", "anc_bloqueo"):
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
    f.append("<h3>3b. Anclajes pretensados</h3>"
             "<p><b>Modelo:</b> cada anclaje aporta a la masa deslizante una fuerza Td/sh (por metro de talud) en el "
             "punto donde su tendón corta la superficie de falla, dirigida hacia el interior del talud (la componente "
             "vertical aumenta además la fuerza normal en la base). Se incluye en el equilibrio de fuerzas y de momentos "
             "de todos los métodos.</p>"
             "<p><b>Diseño automático:</b> reparte filas de anclajes en la cara del talud y halla la carga de diseño Td "
             "mínima con la que el FS —buscando de nuevo la superficie crítica con los anclajes puestos— llega al FS "
             "requerido. La <b>longitud libre</b> llega hasta pasar la superficie crítica más un margen; la <b>longitud "
             "del bulbo</b> sale de Lb = Td·FSb/(π·D·qs); el <b>acero</b> se elige para que Td ≤ 0.60·GUTS; la carga "
             "de <b>tensado (bloqueo)</b> es la fracción indicada de Td y la de <b>prueba</b> es 1.33·Td. Si la carga "
             "por anclaje resulta mayor a lo práctico (bulbo máximo o 12 torones), densifica la malla de anclajes.</p>"
             "<p><b>Criterios (resumen de PTI DC35.1 y FHWA GEC-4):</b> Td ≤ 0.60 GUTS; prueba ≤ 0.80 GUTS; bloqueo ≤ "
             "0.70 GUTS; longitud libre ≥ 4.5 m (torón) o 3 m (barra); bulbo ≥ 3 m; FS de adherencia ≥ 2.</p>"
             "<p><b>Es un prediseño.</b> La adherencia qs debe confirmarse con ensayos de arrancamiento; el programa no "
             "diseña la placa de apoyo, la protección contra corrosión ni verifica la estabilidad del grupo de anclajes "
             "ni la capacidad del suelo bajo la cabeza.</p>")
    f.append("<h3>3c. Sismo pseudo-estático (AGIES)</h3>"
             "<p><b>Método:</b> sobre cada dovela se aplica en su centroide una fuerza horizontal kh·W hacia el lado del "
             "deslizamiento y una vertical kv·W (positiva hacia arriba). Entra en el equilibrio de fuerzas y de momentos de "
             "todos los métodos. No se aumenta la presión de poros ni se reduce la resistencia del suelo (para suelos "
             "licuables o sensibles use un estudio específico).</p>"
             "<p><b>Lo que fija AGIES:</b> Scd = Kd·Scs con Kd = 0.66 (sismo ordinario), 0.80 (severo), 1.00 (extremo) y "
             "0.55 (mínimo); AMSd = 0.40·Scd, equivalente al PGA y base para licuación y estabilidad de taludes (NSE 2, "
             "4.5.3 y 4.5.6). Para taludes bajo edificación, FS ≥ 1.1 con el sismo ordinario (obra categoría II), severo "
             "(III) o extremo (IV) (NSE 2, 10.3.2). NSE 2.1 (7.4): FS ≥ 1.50 permanente y ≥ 1.35 temporal en estático; "
             "≥ 1.10 con sismo.</p>"
             "<p><b>Lo que AGIES no fija:</b> el coeficiente kh del método pseudo-estático. Aquí kh = f·AMSd con f a "
             "elección del ingeniero (por defecto 0.5, práctica usual). Documente el valor elegido en el informe.</p>"
             "<p><b>Resultado:</b> el programa calcula la condición estática y la sísmica, cada una con su propia "
             "superficie crítica, y las compara con sus FS requeridos. Los valores de la norma deben verificarse contra "
             "la edición vigente.</p>")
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
             "superficie freática o ru, superficies circulares y poligonales. <b>No incluye (v0.4):</b> "
             "sobrecargas, otros refuerzos (geotextiles, clavos), grietas de tracción, flujo "
             "transitorio, análisis dinámico ni de desplazamientos permanentes (Newmark), ni reducción de resistencia por elementos finitos. La presión de poros se supone hidrostática "
             "vertical bajo la freática (algo conservadora con flujo paralelo al talud).</p>")
    return "".join(f)
