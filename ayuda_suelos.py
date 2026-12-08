"""
Textos de ayuda de ZapataFEM 2D: qué es cada parámetro, de qué ensayo se obtiene y valores
orientativos. Se usan en los tooltips (al pasar el ratón) y en la pestaña "Info".
Los valores típicos son órdenes de magnitud de la literatura; NO sustituyen al estudio de suelos.
"""
from __future__ import annotations

G_KGF = 9.80665   # 1 t (fuerza) = 9.80665 kN

# unidad: (nombre presión, nombre peso unitario, nombre fuerza/m, f_presión, f_peso unit., f_fuerza)
UNIDADES = {
    "kPa, kN/m³": dict(p="kPa", g="kN/m³", f="kN/m", fp=1.0, fg=1.0, ff=1.0, dp=1),
    "t/m², t/m³": dict(p="t/m²", g="t/m³", f="t/m", fp=1 / G_KGF, fg=1 / G_KGF, ff=1 / G_KGF, dp=2),
    "kg/cm², t/m³": dict(p="kg/cm²", g="t/m³", f="t/m", fp=1 / (10 * G_KGF), fg=1 / G_KGF, ff=1 / G_KGF, dp=3),
}

# cada parámetro: nombre, símbolo/unidad (texto), qué es, ensayos, tipico (None | lista de (etiqueta, lo, hi, tipo))
# tipo: "p" presión (se convierte), "g" peso unitario (se convierte), "-" sin conversión
PARAMS = {
    "B": dict(
        nombre="Ancho de la zapata", simbolo="B", unidad="m",
        que="Ancho de la base de la zapata corrida. Es la dimensión que más influye en la capacidad "
            "en suelos friccionantes (el término ½·γ·B·Nγ crece con B).",
        ensayo="No se mide en el suelo: viene del diseño estructural (carga de la columna ÷ q admisible).",
        tipico=None),
    "Df": dict(
        nombre="Profundidad de desplante", simbolo="Df", unidad="m",
        que="Profundidad de la base de la zapata medida desde la superficie del terreno. El suelo "
            "sobre la base actúa como sobrecarga q = γ·Df, que aumenta la capacidad (término q·Nq).",
        ensayo="Se define en el proyecto con base en el perfil estratigráfico (sondeos, calicatas): "
               "la base debe apoyar sobre un estrato competente, bajo la capa orgánica o de relleno.",
        tipico=None),
    "hz": dict(
        nombre="Espesor (peralte) de la zapata", simbolo="h", unidad="m",
        que="Altura de la losa de concreto de la zapata. En este programa solo sirve para dibujarla "
            "(la zapata se modela rígida): no cambia q_ult. Debe ser h ≤ Df para que quede enterrada.",
        ensayo="Del diseño estructural (cortante por punzonamiento y flexión del concreto).",
        tipico=None),
    "bc": dict(
        nombre="Ancho de columna / muro", simbolo="b_c", unidad="m",
        que="Ancho del elemento que transmite la carga a la zapata. Solo para el dibujo.",
        ensayo="Del diseño estructural.",
        tipico=None),
    "zw": dict(
        nombre="Profundidad del nivel freático", simbolo="zw", unidad="m",
        que="Profundidad del agua subterránea desde la superficie. Bajo el nivel freático el peso "
            "unitario efectivo baja a γ' = γsat − γw (≈ γsat − 1 t/m³) y la capacidad disminuye.",
        ensayo="Se mide en los sondeos o pozos de observación (piezómetros); conviene medir en época "
               "lluviosa porque es el caso crítico.",
        tipico=None),
    "rug": dict(
        nombre="Base lisa / rugosa", simbolo="", unidad="",
        que="Rugosa: hay fricción total entre la zapata y el suelo (zapata de concreto vaciada contra "
            "el terreno; es el caso usual y el que suponen las fórmulas clásicas). Lisa: sin fricción "
            "en la base (caso conservador).",
        ensayo="Criterio de ingeniería según el tipo de contacto (concreto colado en sitio → rugosa).",
        tipico=None),
    "h": dict(
        nombre="Espesor del estrato", simbolo="h", unidad="m",
        que="Espesor de cada capa de suelo. El último estrato se considera semi-infinito (∞).",
        ensayo="Perfil estratigráfico: sondeos con SPT (ASTM D1586), calicatas, CPT.",
        tipico=None),
    "E": dict(
        nombre="Módulo de deformación (Young)", simbolo="E", unidad="p",
        que="Rigidez del suelo: cuánto se deforma por unidad de esfuerzo. Controla los asentamientos "
            "(la rigidez), pero NO la carga última q_ult.",
        ensayo="Triaxial CD/CU con medición de deformaciones (E50, ASTM D4767 / D7181); consolidación "
               "unidimensional (módulo edométrico, ASTM D2435); placa de carga (ASTM D1194); "
               "correlaciones con SPT/CPT o con la velocidad de onda Vs (E = 2·ρ·Vs²·(1+ν), "
               "reducida a 1/5–1/10 para deformaciones de servicio).",
        tipico=[("Arcilla blanda", 2000, 5000, "p"), ("Arcilla firme", 5000, 20000, "p"),
                ("Arena suelta", 10000, 25000, "p"), ("Arena media–densa", 25000, 80000, "p"),
                ("Grava densa", 80000, 200000, "p")]),
    "nu": dict(
        nombre="Relación de Poisson", simbolo="ν", unidad="-",
        que="Relación entre la deformación lateral y la axial. Influye poco en la capacidad última. "
            "Debe ser < 0.5 (0.5 = incompresible).",
        ensayo="Rara vez se mide; se asume: arenas 0.25–0.35; arcillas 0.3–0.4 (drenado) y cercano a "
               "0.5 (no drenado); también sale de ondas de corte y compresión (Vp, Vs).",
        tipico=[("Arenas", 0.25, 0.35, "-"), ("Arcillas (drenado)", 0.30, 0.40, "-")]),
    "c": dict(
        nombre="Cohesión", simbolo="c", unidad="p",
        que="Parte de la resistencia al corte que no depende del esfuerzo normal. En arcillas "
            "saturadas no drenadas es la resistencia no drenada cu (con φ = 0). En arenas limpias "
            "c ≈ 0 (en el programa use ≥ 0.1 kPa ≈ 0.01 t/m² por estabilidad numérica).",
        ensayo="Arcilla no drenada (cu): triaxial UU (ASTM D2850), compresión inconfinada (ASTM D2166), "
               "veleta de campo (ASTM D2573), CPT. Parámetros efectivos (c', φ'): triaxial CU con "
               "presión de poros (ASTM D4767) o corte directo (ASTM D3080).",
        tipico=[("Arcilla blanda (cu)", 12, 25, "p"), ("Arcilla media (cu)", 25, 50, "p"),
                ("Arcilla firme (cu)", 50, 100, "p"), ("Arcilla rígida (cu)", 100, 200, "p"),
                ("Arena limpia (c')", 0, 5, "p")]),
    "phi": dict(
        nombre="Ángulo de fricción interna", simbolo="φ", unidad="°",
        que="Mide la resistencia por fricción entre partículas: es el parámetro que más influye en la "
            "capacidad de carga de suelos granulares (los factores Nc, Nq, Nγ dependen de φ). "
            "Arcilla saturada en condición no drenada: φ = 0.",
        ensayo="Corte directo (ASTM D3080); triaxial CD o CU (ASTM D4767 / D7181); en arenas se estima "
               "con el SPT (N60, ASTM D1586: correlaciones de Peck, Hatanaka–Uchida, etc.) o con CPT.",
        tipico=[("Arena suelta", 28, 32, "-"), ("Arena densa", 36, 42, "-"), ("Grava", 35, 45, "-"),
                ("Limo", 25, 32, "-"), ("Arcilla (efectivo)", 20, 30, "-")]),
    "psi": dict(
        nombre="Ángulo de dilatancia", simbolo="ψ", unidad="°",
        que="Cuánto aumenta de volumen el suelo al cortarse. Debe cumplir ψ ≤ φ. Si ψ < φ el programa "
            "usa la aproximación de Davis (1968) para que el cálculo sea estable; la capacidad baja "
            "respecto de ψ = φ.",
        ensayo="Se obtiene de la pendiente de deformación volumétrica en triaxial o corte directo. En "
               "la práctica se estima: ψ ≈ φ − 30° en arenas (mínimo 0) y ψ ≈ 0 en arcillas y arenas sueltas.",
        tipico=[("Arena densa", 5, 12, "-"), ("Arena suelta, arcilla", 0, 0, "-")]),
    "gamma": dict(
        nombre="Peso unitario húmedo (sobre el nivel freático)", simbolo="γ", unidad="g",
        que="Peso por unidad de volumen del suelo natural. Genera el esfuerzo geostático y la "
            "sobrecarga q = γ·Df.",
        ensayo="Muestras inalteradas de tubo Shelby (ASTM D1587) pesadas y medidas; cono de arena "
               "(ASTM D1556) o densímetro nuclear (ASTM D6938) en sitio; relaciones de fase con "
               "gravedad específica Gs (ASTM D854) y humedad.",
        tipico=[("Suelos naturales", 15, 21, "g")]),
    "gamma_sat": dict(
        nombre="Peso unitario saturado (bajo el nivel freático)", simbolo="γsat", unidad="g",
        que="Peso por unidad de volumen con todos los vacíos llenos de agua. Bajo el nivel freático "
            "el programa usa γ' = γsat − γw (peso efectivo, sumergido).",
        ensayo="Igual que γ pero con la muestra saturada; o calculado: γsat = (Gs + e)·γw / (1 + e), "
               "con Gs (ASTM D854) y relación de vacíos e.",
        tipico=[("Suelos naturales", 17, 22, "g")]),
    "flujo": dict(
        nombre="Flujo plástico", simbolo="", unidad="",
        que="Davis: parámetros equivalentes de Davis (1968) cuando ψ < φ; evita la inestabilidad "
            "numérica del flujo no asociado y da una buena estimación del colapso. Asociado: usa "
            "ψ = φ (más alta capacidad, menos realista en arenas con ψ bajo).",
        ensayo="Criterio del analista. Recomendado: Davis.", tipico=None),
    "prec": dict(
        nombre="Precisión de la malla", simbolo="", unidad="",
        que="Rápido/Normal: elementos de 6 nodos, malla gruesa (segundos; error de ~2–3 % en q_ult). "
            "Preciso: elementos de 15 nodos (2–5 min; error ~1 % en las validaciones).",
        ensayo="—", tipico=None),
    "smax": dict(
        nombre="Asentamiento máximo del cálculo", simbolo="", unidad="% de B",
        que="Hasta qué asentamiento se empuja la zapata. Debe ser suficiente para llegar a la meseta "
            "de la curva q–s (la carga última). 10–15 % de B suele bastar.",
        ensayo="—", tipico=None),
    "tol": dict(
        nombre="Tolerancia del solver", simbolo="", unidad="",
        que="Residuo relativo admitido en cada paso de Newton–Raphson. 1e-3 es suficiente (con 1e-6 "
            "el resultado cambia < 0.1 % y tarda mucho más).",
        ensayo="—", tipico=None),
    "fs": dict(
        nombre="Factor de seguridad", simbolo="FS", unidad="-",
        que="q admisible = q_ult / FS. Para cimentaciones superficiales se usa FS ≥ 3 (Terzaghi y Peck) "
            "con las cargas de servicio; algunos códigos admiten un FS menor en combinaciones con sismo.",
        ensayo="Lo fija el código o norma aplicable y el criterio del ingeniero geotecnista.", tipico=None),
    "unid": dict(
        nombre="Sistema de unidades", simbolo="", unidad="",
        que="Cambia cómo se muestran y se introducen presiones, módulos y pesos unitarios. "
            "Internamente el cálculo siempre es en kPa y kN/m³. 1 t/m² = 9.807 kPa; 1 kg/cm² = 10 t/m² = 98.07 kPa.",
        ensayo="—", tipico=None),
}

ENSAYOS = [
    ("SPT — Penetración estándar (ASTM D1586)", "N60 → φ en arenas, E, consistencia de arcillas, "
     "γ aproximado; identifica estratos."),
    ("Triaxial UU (ASTM D2850)", "Resistencia no drenada cu de arcillas (φ = 0). Condición de corto plazo."),
    ("Compresión inconfinada (ASTM D2166)", "cu de arcillas cohesivas, rápido y económico."),
    ("Triaxial CU con presión de poros (ASTM D4767) y CD (ASTM D7181)", "c', φ' efectivos, E50, ψ."),
    ("Corte directo (ASTM D3080)", "c', φ' (picos y residuales); ψ aproximado."),
    ("Consolidación unidimensional (ASTM D2435)", "Compresibilidad y asentamientos de arcillas; módulo edométrico."),
    ("Veleta de campo (ASTM D2573)", "cu in situ de arcillas blandas."),
    ("CPT — Cono (ASTM D5778)", "Perfil continuo: φ, cu, E por correlación."),
    ("Placa de carga (ASTM D1194)", "Módulo de reacción / módulo E en sitio."),
    ("Densidad en sitio (ASTM D1556, D6938) y Tubo Shelby (ASTM D1587)", "Peso unitario γ."),
    ("Gravedad específica (ASTM D854) y humedad (ASTM D2216)", "Relaciones de fase → γsat."),
    ("Ondas de corte (MASW, down-hole)", "Vs → módulo de corte máximo G0 → E de pequeñas deformaciones."),
]


def _fmt(v, f):
    x = v * f
    return f"{x:.3g}" if x < 100 else f"{x:.0f}"


def rango(items, U):
    """Texto de valores típicos con conversión de unidades."""
    out = []
    for et, lo, hi, tipo in items:
        f = U["fp"] if tipo == "p" else U["fg"] if tipo == "g" else 1.0
        un = U["p"] if tipo == "p" else U["g"] if tipo == "g" else ""
        a, b = _fmt(lo, f), _fmt(hi, f)
        out.append(f"{et}: {a}–{b} {un}".strip() if lo != hi else f"{et}: {a} {un}".strip())
    return out


def unidad_texto(k, U):
    u = PARAMS[k]["unidad"]
    return U["p"] if u == "p" else U["g"] if u == "g" else u


def tooltip(k, U):
    """HTML (tooltip rico) del parámetro k en las unidades U."""
    d = PARAMS[k]
    sim = f" ({d['simbolo']})" if d["simbolo"] else ""
    un = unidad_texto(k, U)
    un = f" [{un}]" if un and un != "-" else ""
    h = [f"<b>{d['nombre']}{sim}{un}</b><br>{d['que']}"]
    h.append(f"<br><br><b>¿De dónde se obtiene?</b><br>{d['ensayo']}")
    if d["tipico"]:
        h.append("<br><br><b>Valores orientativos:</b><br>" + "<br>".join(rango(d["tipico"], U)))
    return "<table width='420'><tr><td>" + "".join(h) + "</td></tr></table>"


def html_info(U):
    """Contenido de la pestaña Info."""
    f = []
    f.append("<h2>Guía de parámetros y resultados</h2>")
    f.append("<p>Pase el ratón sobre cualquier campo para ver una descripción corta. Aquí se resume todo. "
             "Los valores orientativos sirven para ubicar el orden de magnitud; <b>no sustituyen al "
             "estudio de suelos</b>.</p>")
    f.append(f"<p><b>Unidades en uso:</b> presiones y módulos en <b>{U['p']}</b>; pesos unitarios en "
             f"<b>{U['g']}</b>; cargas por metro de zapata en <b>{U['f']}</b>. "
             "Equivalencias: 1 t/m² = 9.807 kPa = 0.1 kg/cm²; 1 kg/cm² = 10 t/m² = 98.07 kPa.</p>")
    f.append("<h3>1. Parámetros de entrada</h3>")
    f.append("<table border='1' cellspacing='0' cellpadding='5' width='100%'>"
             "<tr bgcolor='#d9d9d9'><th>Parámetro</th><th>Qué es</th><th>Ensayo / de dónde sale</th>"
             "<th>Valores orientativos</th></tr>")
    for k in ("B", "Df", "hz", "bc", "zw", "rug", "h", "E", "nu", "c", "phi", "psi", "gamma", "gamma_sat",
              "flujo", "prec", "smax", "tol", "fs"):
        d = PARAMS[k]
        sim = f" ({d['simbolo']})" if d["simbolo"] else ""
        un = unidad_texto(k, U)
        un = f"<br><i>[{un}]</i>" if un and un != "-" else ""
        tip = "<br>".join(rango(d["tipico"], U)) if d["tipico"] else "—"
        f.append(f"<tr valign='top'><td><b>{d['nombre']}</b>{sim}{un}</td><td>{d['que']}</td>"
                 f"<td>{d['ensayo']}</td><td>{tip}</td></tr>")
    f.append("</table>")
    f.append("<h3>2. Ensayos de suelos y qué parámetros entregan</h3>")
    f.append("<table border='1' cellspacing='0' cellpadding='5' width='100%'>"
             "<tr bgcolor='#d9d9d9'><th>Ensayo</th><th>Entrega</th></tr>")
    for a, b in ENSAYOS:
        f.append(f"<tr valign='top'><td>{a}</td><td>{b}</td></tr>")
    f.append("</table>")
    f.append("<h3>3. Cómo leer los resultados</h3><ul>"
             "<li><b>q_ult (capacidad última):</b> presión media en la base con la que el suelo falla "
             "(se forma el mecanismo de colapso). Es la meseta de la curva presión–asentamiento.</li>"
             "<li><b>q_adm (admisible) = q_ult / FS:</b> presión máxima que puede transmitirse al suelo "
             "con seguridad. Debe verificarse además que el asentamiento sea tolerable.</li>"
             "<li><b>Nc, Nq, Nγ:</b> factores de capacidad de carga; dependen solo de φ. "
             "Nc pesa la cohesión, Nq la sobrecarga del suelo sobre la base (γ·Df) y Nγ el peso del "
             "suelo bajo la base (crece con B).</li>"
             "<li><b>Terzaghi / Meyerhof / Hansen / Vesic:</b> fórmulas clásicas de la forma "
             "c·Nc + q·Nq + ½γB·Nγ. Difieren sobre todo en Nγ. Suponen un solo estrato bajo la base.</li>"
             "<li><b>MEF:</b> resuelve el suelo como continuo con el criterio de Mohr–Coulomb; considera "
             "estratos, nivel freático y empotramiento sin fórmulas empíricas. Si el MEF y las fórmulas "
             "difieren mucho, revise los datos (estratos, φ, c) antes de decidir.</li>"
             "<li><b>Falla general vs. local (Terzaghi):</b> general para suelos densos o firmes; local "
             "(c y tanφ reducidos a 2/3) para suelos sueltos o blandos, donde la falla no llega a "
             "desarrollarse por completo.</li></ul>")
    f.append("<h3>4. Alcance</h3><p>Zapata corrida (deformación plana), carga vertical centrada, "
             "suelo elástico–perfectamente plástico (Drucker–Prager ajustado a Mohr–Coulomb), análisis "
             "drenado en esfuerzos efectivos. El espesor y el ancho de columna se usan solo para el "
             "dibujo. q_ult es la presión bruta en la base: incluye el peso de la zapata y del relleno "
             "sobre ella, así que debe compararse con (P + W<sub>zapata</sub> + W<sub>relleno</sub>) / B. "
             "El suelo al lado de la zapata actúa como sobrecarga.</p>")
    return "".join(f)
