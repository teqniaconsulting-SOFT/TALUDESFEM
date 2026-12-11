"""Informe técnico (PDF y Word) y exportación de datos (Excel) de TaludesFEM.

No depende de Qt: recibe el diccionario de resultados `r` que produce `app_talud.ejecutar`,
el dict de unidades `U` (ver ayuda_suelos.UNIDADES), el FS requerido, el método de referencia
y un dict `meta` con los datos del encabezado.
"""
from __future__ import annotations

import datetime as _dt
import os

import numpy as np

from taludes_le import METODOS, SOLO_CIRCULAR
import taludes_sismo as SIS

TXT_METODOS = (
    "Se emplea el método de equilibrio límite en dovelas con esfuerzos efectivos (criterio de Mohr–Coulomb). "
    "Todos los métodos parten de una formulación general (Fredlund–Krahn) en la que la fuerza cortante entre "
    "dovelas se relaciona con la normal como X = λ·f(x)·E. Fellenius y Bishop simplificado (solo superficies "
    "circulares) no consideran fuerzas cortantes entre dovelas; Janbu (simplificado y corregido), Lowe–Karafiath y "
    "Cuerpo de Ingenieros 1 y 2 cumplen equilibrio de fuerzas con hipótesis distintas sobre la inclinación de las "
    "fuerzas entre dovelas; Spencer y Morgenstern–Price cumplen equilibrio de fuerzas y de momentos."
)
TXT_LIMITES = (
    "Análisis 2D (deformación plana) con estratos horizontales. La presión de poros se calcula como hidrostática "
    "vertical bajo la superficie freática (algo conservadora si existe flujo en el talud) o mediante el coeficiente ru. "
    "Esta versión no incluye sobrecargas, otros refuerzos, grietas de tracción, análisis dinámico ni de "
    "desplazamientos permanentes (Newmark), ni reducción de resistencia por elementos finitos; el sismo se "
    "representa solo mediante el método pseudo-estático cuando se activa. La búsqueda no circular es una optimización "
    "local desde el círculo crítico y su resultado puede variar alrededor de 1 % con la discretización. Los "
    "resultados deben ser verificados por el ingeniero responsable del proyecto."
)
TXT_SISMO = (
    "Análisis pseudo-estático: sobre cada dovela actúa, en su centroide, una fuerza horizontal kh·W hacia el lado del "
    "deslizamiento y una fuerza vertical kv·W (positiva hacia arriba), sin aumento de presión de poros ni pérdida de "
    "resistencia del suelo. La aceleración máxima del suelo se toma de AGIES NSE 2: AMSd = 0.40·Scd, con Scd = Kd·Scs "
    "(Kd = 0.66 sismo ordinario, 0.80 severo, 1.00 extremo, 0.55 mínimo). AGIES NSE 2 (10.3.2) pide FS ≥ 1.10 con sismo "
    "(ordinario para obra categoría II, severo para III y extremo para IV) y NSE 2.1 (7.4) pide FS ≥ 1.50 en condición "
    "estática permanente (1.35 temporal). Las normas AGIES no definen el coeficiente kh del método pseudo-estático: "
    "aquí se toma kh = f·AMSd, con f elegido por el ingeniero responsable. Los valores de la norma deben "
    "verificarse contra la edición vigente."
)


# ------------------------------------------------------------------------------------ datos comunes
def _num(v, nd=3):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "—"
    return f"{v:.{nd}f}"


def descripcion_agua(p):
    if p["agua_modo"] == "freatica":
        return "Superficie freática (presión hidrostática vertical)"
    if p["agua_modo"] == "ru":
        return f"Coeficiente de presión de poros ru = {p['ru']:g}"
    return "Sin agua"


def descripcion_superficie(r):
    d, sup = r["d"], r["sup"]
    x_in = -d.x1 if d.espejo else d.x0
    x_out = -d.x0 if d.espejo else d.x1
    if sup.tipo == "circulo":
        return (f"Circular: centro ({sup.xc:.2f}, {sup.yc:.2f}) m, radio R = {sup.R:.2f} m; entra en x = {x_in:.2f} m "
                f"y sale en x = {x_out:.2f} m")
    return (f"No circular (poligonal de {len(sup.xs)} vértices); entra en x = {x_in:.2f} m y sale en x = {x_out:.2f} m")


def filas_dovelas(r, U, metodo):
    """Cabecera y filas (numéricas) de la tabla de dovelas para un método, en las unidades U."""
    d = r["d"]
    det = r["res"][metodo].get("det")
    sg = -1.0 if d.espejo else 1.0
    ff, fp = U["ff"], U["fp"]
    cab = ["N.º", "x medio (m)", "Ancho (m)", "α base (°)", "Long. base (m)", f"Peso W ({U['f']})", f"c' ({U['p']})",
           "φ' (°)", f"u base ({U['p']})", f"N' ({U['f']})", f"S resist. ({U['f']})", f"E interdovela ({U['f']})",
           f"X interdovela ({U['f']})"]
    bw = np.diff(d.xint)
    filas = []
    for j in range(d.n):
        fila = [j + 1, sg * d.xm[j], bw[j], float(np.degrees(d.alpha[j])), d.l[j], d.W[j] * ff, d.c[j] * fp, d.phi[j],
                d.ul[j] / d.l[j] * fp]
        if det is not None:
            fila += [det["Np"][j] * ff, det["S"][j] * ff]
            fila += [det["E"][j + 1] * ff, det["X"][j + 1] * ff] if "E" in det else [None, None]
        else:
            fila += [None] * 4
        filas.append(fila)
    return cab, filas


def tabla_fs(r):
    filas = []
    for m in METODOS:
        rs = r["res"][m]
        filas.append([m, rs["F"], rs.get("lam"), (rs.get("aviso") or "").strip()])
    return filas


def _estratos_filas(p, U):
    filas = []
    for i, e in enumerate(p["estratos"]):
        filas.append([i + 1, e["nombre"], "∞" if e["fondo"] is None else f"{e['fondo']:.2f}",
                      f"{e['c'] * U['fp']:.{U['dp']}f}", f"{e['phi']:g}", f"{e['gamma'] * U['fg']:.3g}",
                      f"{e['gamma_sat'] * U['fg']:.3g}"])
    return filas


def _cab_estratos(U):
    return ["N.º", "Estrato", "Cota del fondo (m)", f"c' ({U['p']})", "φ' (°)", f"γ ({U['g']})", f"γsat ({U['g']})"]


def _uf(U):
    return U["f"].split("/")[0]


def texto_diseno(r, U):
    d = r.get("diseno")
    if not d:
        return ""
    uf, ff = _uf(U), U["ff"]
    if d.get("msg") and d.get("F") is None:
        return d["msg"]
    f0 = r.get("F_sin") if r.get("F_sin") is not None else d["F0"]
    if d.get("fs_sis"):
        t = [f"Diseño automático para FS estático requerido = {d['fsreq']:g} y FS sísmico requerido = {d['fs_sis']:g}: "
             f"FS sísmico sin anclajes = {f0:.3f}; con {d['n']} anclajes de carga de diseño Td = {d['T'] * ff:.4g} {uf}, "
             f"FS sísmico ({d['m']}) = {d['F']:.3f}" + (f" y FS estático = {d['F_e']:.3f}." if d.get("F_e") is not None else ".")]
    else:
        t = [f"Diseño automático para FS requerido = {d['fsreq']:g}: FS sin anclajes = {f0:.3f}; con {d['n']} anclajes "
             f"de carga de diseño Td = {d['T'] * ff:.4g} {uf}, FS ({d['m']}) = {d['F']:.3f}."]
    if d.get("dens"):
        t.append(f"Se densificó la distribución (separación horizontal {d['dens']['sh']:.1f} m, vertical "
                 f"{d['dens']['sv']:.1f} m) para que la carga por anclaje no pase de {d['dens']['Tmax'] * ff:.4g} {uf}.")
    if not d["ok"]:
        t.append("ATENCIÓN: el diseño no alcanzó el FS requerido con el método de referencia.")
    return " ".join(t)


def cab_anclajes(U):
    uf = _uf(U)
    return ["N.º", "Cota cabeza (m)", "x cabeza (m)", "Incl. (°)", "L libre (m)", "L bulbo (m)", "L total (m)",
            f"Td diseño ({uf})", f"Tensado ({uf})", f"Prueba 1.33·Td ({uf})", "Tendón", "Ø perf. (mm)",
            "Sep. horiz. (m)", f"Carga por m ({U['f']})", "FS adherencia", "Uso del acero (%)"]


def fila_anclaje(f, U):
    ff = U["ff"]
    return [f["n"], f["yh"], f["xh"], f["inc"], f["Lf"], f["Lb"], f["L"], f["Td"] * ff, f["P0"] * ff, f["Pt"] * ff,
            f["acero"], f["D"] * 1000.0, f["sh"], f["T_m"] * ff, f["fsb"], f["util"] * 100.0]



def info_sismo(r):
    """dict de parámetros sísmicos si el análisis incluye sismo, si no None."""
    sc = (r["p"].get("sismo") or {})
    if not (sc.get("usar") and r.get("estatico")):
        return None
    return dict(cfg={**SIS.SISMO_PROYECTO, **sc}, q=SIS.calcular(sc))


def ref_estatico(r):
    """(método, FS) de referencia de la condición estática (cuando hay sismo)."""
    e = r.get("estatico")
    if not e:
        return None, None
    m = r["p"]["metodo"]
    if m not in e["res"] or e["res"][m]["F"] is None or (e["sup"].tipo == "poligonal" and m in SOLO_CIRCULAR):
        m = "Spencer"
    return m, e["res"].get(m, {}).get("F")


def conclusion_sismo(r, ref, fsreq):
    me, Fe = ref_estatico(r)
    fe_req = r["p"]["fsreq"]
    m, F = ref
    if F is None or Fe is None:
        return "No se obtuvo un factor de seguridad de referencia."
    ok_e, ok_s = Fe >= fe_req, F >= fsreq
    return (f"Condición estática ({me}): FS = {Fe:.3f}, {'mayor o igual' if ok_e else 'menor'} que el requerido "
            f"{fe_req:g} ({'CUMPLE' if ok_e else 'NO CUMPLE'}). Condición sísmica pseudo-estática ({m}): FS = {F:.3f}, "
            f"{'mayor o igual' if ok_s else 'menor'} que el requerido {fsreq:g} ({'CUMPLE' if ok_s else 'NO CUMPLE'}). "
            f"Resultado global: {'CUMPLE' if ok_e and ok_s else 'NO CUMPLE'}.")


def bloques_sismo(r, U, fsreq, ref, n):
    """Sección del informe sobre el análisis sísmico (lista de bloques)."""
    si = info_sismo(r)
    cfg, q = si["cfg"], si["q"]
    me, Fe = ref_estatico(r)
    m, F = ref
    fe_req = r["p"]["fsreq"]
    B = [("h1", f"{n}. Análisis sísmico pseudo-estático (AGIES)")]
    kv = []
    if cfg["modo"] == SIS.MODOS[0]:
        kv += [("Sismo de diseño", cfg["sismo"]), ("Scr (ordenada espectral del sitio)", f"{cfg['Scr']:g} g"),
               ("Fa · Na", f"{cfg['Fa']:g} · {cfg['Na']:g}"), ("Scs = Scr·Fa·Na", f"{q['Scs']:.3f} g"),
               ("Kd", f"{q['Kd']:g}"), ("Scd = Kd·Scs", f"{q['Scd']:.3f} g")]
    if q["AMS"] is not None:
        kv += [("AMSd (aceleración máxima del suelo)", f"{q['AMS']:.3f} g"),
               ("f (kh = f·AMSd)", f"{q['f']:g}")]
    kv += [("Coeficiente sísmico horizontal kh", f"{q['kh']:.3f}"),
           ("Coeficiente sísmico vertical kv (+ hacia arriba)", f"{q['kv']:.3f}")]
    B.append(("kv", kv))
    filas = [["Estática", me, _num(Fe), f"{fe_req:g}", "CUMPLE" if Fe is not None and Fe >= fe_req else "NO CUMPLE"],
             ["Sísmica pseudo-estática", m, _num(F), f"{fsreq:g}", "CUMPLE" if F is not None and F >= fsreq else "NO CUMPLE"]]
    B.append(("h2", "Comparación de condiciones"))
    B.append(("tabla", ["Condición", "Método de referencia", "FS mínimo", "FS requerido", "Veredicto"], filas,
              [4.4, 3.8, 2.4, 2.8, 3.0]))
    e = r["estatico"]
    filas = []
    for mt in METODOS:
        fe, fs_ = e["res"][mt]["F"], r["res"][mt]["F"]
        filas.append([mt, _num(fe), _num(fs_), "—" if fe is None or fs_ is None else f"{(1 - fs_ / fe) * 100:.1f} %"])
    B.append(("h2", "FS por método en cada condición (cada una con su superficie crítica)"))
    B.append(("tabla", ["Método", "FS estático", "FS sísmico", "Reducción"], filas, [5.0, 3.2, 3.2, 3.2]))
    B.append(("p", TXT_SISMO))
    return B


def conclusion(r, ref, fsreq):
    m, F = ref
    if F is None:
        return "No se obtuvo un factor de seguridad de referencia."
    ok = F >= fsreq
    return (f"Con el método de {m}, el factor de seguridad mínimo encontrado es FS = {F:.3f}, "
            f"{'mayor o igual' if ok else 'menor'} que el factor de seguridad requerido FS = {fsreq:g}. "
            f"Resultado: {'CUMPLE' if ok else 'NO CUMPLE'}.")


# ------------------------------------------------------------------------------------ modelo de bloques
def construir_bloques(r, U, fsreq, ref, meta, imgs, app, version):
    """Lista de bloques: ('titulo',txt) ('h1',txt) ('p',txt) ('kv',[(k,v)]) ('tabla',cab,filas,anchos)
    ('img',ruta,ancho_cm,pie) ('salto',)"""
    p, d = r["p"], r["d"]
    g = np.array(p["terreno"], float)
    H = g[:, 1].max() - g[:, 1].min()
    m, F = ref
    B = []
    B.append(("titulo", "Informe de análisis de estabilidad de talud"))
    kv = [("Proyecto", meta.get("proyecto") or "—"), ("Ubicación", meta.get("ubicacion") or "—"),
          ("Cliente", meta.get("cliente") or "—"), ("Elaborado por", meta.get("elaboro") or "—"),
          ("Fecha", meta.get("fecha") or _dt.date.today().strftime("%d/%m/%Y")),
          ("Programa", f"{app} {version} (equilibrio límite en dovelas)")]
    B.append(("kv", kv))
    B.append(("h1", "1. Resultado principal"))
    si = info_sismo(r)
    if si:
        me, Fe = ref_estatico(r)
        B.append(("p", conclusion_sismo(r, ref, fsreq)))
        B.append(("kv", [("FS estático (" + str(me) + ")", _num(Fe) + f"  (requerido {p['fsreq']:g})"),
                         ("FS sísmico (" + m + ")", _num(F) + f"  (requerido {fsreq:g})"),
                         ("kh / kv", f"{si['q']['kh']:.3f} / {si['q']['kv']:.3f}"),
                         ("Veredicto", "CUMPLE" if Fe is not None and F is not None and Fe >= p["fsreq"] and F >= fsreq
                          else "NO CUMPLE")]))
    else:
        B.append(("p", conclusion(r, ref, fsreq)))
        B.append(("kv", [("Método de referencia", m), ("FS mínimo", _num(F)), ("FS requerido", f"{fsreq:g}"),
                         ("Veredicto", "CUMPLE" if F is not None and F >= fsreq else "NO CUMPLE")]))
    if r.get("aviso"):
        B.append(("p", "Nota: " + r["aviso"]))
    B.append(("h1", "2. Datos del análisis"))
    B.append(("kv", [("Altura del talud", f"{H:.2f} m"), ("Puntos del terreno", str(len(g))),
                     ("Agua", descripcion_agua(p)), ("Unidades", f"{U['p']}, {U['g']}, {U['f']}"),
                     ("Tipo de superficie", p["superficie"]), ("Dovelas", str(d.n)),
                     ("Sentido del deslizamiento", "hacia la izquierda" if d.espejo else "hacia la derecha")]))
    B.append(("h2", "Terreno (de izquierda a derecha)"))
    B.append(("tabla", ["N.º", "x (m)", "y (m)"], [[i + 1, f"{a:.2f}", f"{b:.2f}"] for i, (a, b) in enumerate(g)], None))
    B.append(("h2", "Estratos (de arriba hacia abajo)"))
    B.append(("tabla", _cab_estratos(U), _estratos_filas(p, U), [1.2, 4.2, 2.6, 2.2, 1.6, 2.2, 2.4]))
    if p["agua_modo"] == "freatica":
        w = np.array(p["agua"], float)
        B.append(("h2", "Superficie freática"))
        B.append(("tabla", ["N.º", "x (m)", "y (m)"], [[i + 1, f"{a:.2f}", f"{b:.2f}"] for i, (a, b) in enumerate(w)], None))
    if "geometria" in imgs:
        B.append(("img", imgs["geometria"], 14.5, "Figura 1. Geometría del problema."))
    B.append(("h1", "3. Resultados"))
    B.append(("p", ("Superficie crítica (condición sísmica): " if si else "Superficie crítica: ") + descripcion_superficie(r) + "."))
    if "critica" in imgs:
        B.append(("img", imgs["critica"], 14.5, "Figura 2. Superficie crítica y dovelas."))
    B.append(("h2", "Factor de seguridad por método"))
    filas = [[mt, _num(f), _num(l), av] for mt, f, l, av in tabla_fs(r)]
    B.append(("tabla", ["Método", "FS", "λ", "Observación"], filas, [4.6, 1.8, 1.8, 8.6]))
    if r.get("F_circ") is not None and r.get("F_poli") is not None:
        B.append(("p", f"Círculo crítico: FS = {r['F_circ']:.3f}; superficie no circular optimizada: "
                       f"FS = {r['F_poli']:.3f} ({(1 - r['F_poli'] / r['F_circ']) * 100:.1f} % menor)."))
    if "metodos" in imgs:
        B.append(("img", imgs["metodos"], 14.0, "Figura 3. Comparación de los métodos en la superficie crítica."))
    if "malla" in imgs and r.get("malla") is not None:
        B.append(("img", imgs["malla"], 14.0, "Figura 4. Malla de búsqueda: FS mínimo por centro de círculo."))
    ns = 4
    if si:
        B += bloques_sismo(r, U, fsreq, ref, ns)
        ns += 1
    if r.get("anc_filas"):
        filas_a = r["anc_filas"]
        dp = r.get("dp", {})
        uf, ff = _uf(U), U["ff"]
        B.append(("h1", f"{ns}. Anclajes pretensados"))
        ns += 1
        if r.get("diseno"):
            B.append(("p", texto_diseno(r, U)))
        B.append(("p", "Modelo: cada anclaje aplica a la masa deslizante una fuerza igual a la carga de diseño dividida por "
                       "la separación horizontal (por metro de talud), en el punto donde su tendón corta la superficie de "
                       "falla y dirigida hacia el interior del talud. Si el corte cae dentro del bulbo solo cuenta la "
                       "adherencia restante; si cae después del extremo del anclaje, no aporta."))
        kv = []
        if r.get("F_sin") is not None:
            kv.append(("FS sin anclajes (" + r["m_sin"] + ")", _num(r["F_sin"])))
        kv.append((f"FS con anclajes ({m})", _num(F)))
        kv += [("Número de anclajes en la sección", str(len(filas_a))),
               ("Carga de diseño por anclaje Td", f"{filas_a[0]['Td'] * ff:.4g} {uf}"),
               ("Carga de tensado (bloqueo)", f"{filas_a[0]['P0'] * ff:.4g} {uf}"),
               ("Carga de prueba (1.33·Td)", f"{filas_a[0]['Pt'] * ff:.4g} {uf}"),
               ("Tendón", filas_a[0]["acero"]),
               ("Perforación / adherencia", f"Ø {filas_a[0]['D'] * 1000:.0f} mm; qs = {dp.get('qs', 0) * U['fp']:.4g} {U['p']}; "
                                            f"FS adherencia {dp.get('FSb', 0):g}"),
               ("Separación horizontal / inclinación", f"{filas_a[0]['sh']:.2f} m / {filas_a[0]['inc']:.1f}°"),
               ("Fuerza total aportada por metro de talud", f"{sum(f['T_m'] for f in filas_a) * ff:.4g} {U['f']}")]
        B.append(("kv", kv))
        cab_a = cab_anclajes(U)
        idx = [0, 1, 2, 4, 5, 6, 7, 8, 9]
        B.append(("h2", "Dimensiones y cargas por anclaje"))
        B.append(("tabla", [cab_a[i] for i in idx],
                  [[(v if i == 0 else (f"{v:.2f}" if isinstance(v, float) and i < 7 else
                                       f"{v:.4g}" if isinstance(v, float) else v))
                    for i in idx for v in [fila_anclaje(f, U)[i]]] for f in filas_a], None))
        avisos = list((r.get("diseno") or {}).get("avisos", [])) or list(r.get("anc_avisos", []))
        if avisos:
            B.append(("h2", "Avisos"))
            for a in avisos:
                B.append(("p", "• " + a))
        B.append(("p", "Criterios de referencia (PTI DC35.1 / FHWA GEC-4): carga de diseño ≤ 0.60·GUTS, carga de prueba "
                       "≤ 0.80·GUTS, bloqueo ≤ 0.70·GUTS, longitud libre ≥ 4.5 m (torón) o 3 m (barra), FS de adherencia ≥ 2. "
                       "Es un prediseño: la adherencia lechada–suelo debe confirmarse con ensayos de arrancamiento, y no se "
                       "diseñan la placa de apoyo, la protección contra corrosión ni la estabilidad del grupo de anclajes."))
    B.append(("h1", f"{ns}. Metodología y alcance"))
    B.append(("p", TXT_METODOS))
    B.append(("p", TXT_LIMITES))
    if meta.get("observaciones"):
        B.append(("h2", "Observaciones del autor"))
        B.append(("p", meta["observaciones"]))
    B.append(("salto",))
    B.append(("h1", f"Anexo A. Dovelas ({m})"))
    cab, filas = filas_dovelas(r, U, m if r["res"][m].get("det") is not None else "Spencer")
    idx = [0, 1, 2, 3, 5, 9, 10, 11]
    B.append(("tabla", [cab[i] for i in idx],
              [[(j if i == 0 else _num(v, 3)) for i in idx for v in [f[i]]] for j, f in enumerate(filas, 1)], None))
    B.append(("p", "Los datos completos de cada método (c', φ', u, X) están en el archivo Excel de exportación."))
    return B


# ------------------------------------------------------------------------------------ PDF
def _registrar_fuentes():
    import matplotlib
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    base = os.path.join(matplotlib.get_data_path(), "fonts", "ttf")
    for nombre, arch in (("DV", "DejaVuSans.ttf"), ("DV-B", "DejaVuSans-Bold.ttf"), ("DV-I", "DejaVuSans-Oblique.ttf")):
        if nombre not in pdfmetrics.getRegisteredFontNames():
            pdfmetrics.registerFont(TTFont(nombre, os.path.join(base, arch)))
    pdfmetrics.registerFontFamily("DV", normal="DV", bold="DV-B", italic="DV-I", boldItalic="DV-B")


def informe_pdf(ruta, bloques, app="TaludesFEM", version=""):
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.units import cm
    from reportlab.platypus import (Image, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle,
                                    KeepTogether)
    _registrar_fuentes()
    st = dict(
        t=ParagraphStyle("t", fontName="DV-B", fontSize=17, leading=21, spaceAfter=10, textColor=colors.HexColor("#1f4e79")),
        h1=ParagraphStyle("h1", fontName="DV-B", fontSize=12.5, leading=16, spaceBefore=12, spaceAfter=5,
                          textColor=colors.HexColor("#1f4e79")),
        h2=ParagraphStyle("h2", fontName="DV-B", fontSize=10, leading=13, spaceBefore=8, spaceAfter=3),
        p=ParagraphStyle("p", fontName="DV", fontSize=9, leading=12.5, spaceAfter=4),
        c=ParagraphStyle("c", fontName="DV-I", fontSize=8, leading=10, spaceAfter=8, alignment=1),
        td=ParagraphStyle("td", fontName="DV", fontSize=7.5, leading=9.5),
        th=ParagraphStyle("th", fontName="DV-B", fontSize=7.5, leading=9.5, textColor=colors.white),
    )

    def pie(canvas, doc):
        canvas.saveState()
        canvas.setFont("DV", 7.5)
        canvas.setFillColor(colors.grey)
        canvas.drawString(2 * cm, 1.1 * cm, f"{app} {version} — informe de estabilidad de talud")
        canvas.drawRightString(A4[0] - 2 * cm, 1.1 * cm, f"Página {doc.page}")
        canvas.restoreState()

    doc = SimpleDocTemplate(ruta, pagesize=A4, leftMargin=2 * cm, rightMargin=2 * cm, topMargin=1.8 * cm,
                            bottomMargin=1.8 * cm, title="Informe de estabilidad de talud", author=app)
    W = A4[0] - 4 * cm
    story = []
    for b in bloques:
        k = b[0]
        if k == "titulo":
            story.append(Paragraph(b[1], st["t"]))
        elif k in ("h1", "h2"):
            story.append(Paragraph(b[1], st[k]))
        elif k == "p":
            story.append(Paragraph(str(b[1]).replace("&", "&amp;").replace("<", "&lt;"), st["p"]))
        elif k == "kv":
            data = [[Paragraph(f"<b>{a}</b>", st["td"]), Paragraph(str(v).replace("&", "&amp;"), st["td"])] for a, v in b[1]]
            t = Table(data, colWidths=[4.5 * cm, W - 4.5 * cm])
            t.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#bbbbbb")),
                                   ("BACKGROUND", (0, 0), (0, -1), colors.HexColor("#eef3f8")),
                                   ("VALIGN", (0, 0), (-1, -1), "MIDDLE")]))
            story += [t, Spacer(1, 5)]
        elif k == "tabla":
            cab, filas, anchos = b[1], b[2], b[3]
            data = [[Paragraph(str(c), st["th"]) for c in cab]]
            data += [[Paragraph(str(c), st["td"]) for c in f] for f in filas]
            if anchos:
                tot = sum(anchos)
                cw = [a / tot * W for a in anchos]
            else:
                cw = [W / len(cab)] * len(cab)
            t = Table(data, colWidths=cw, repeatRows=1)
            t.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1f4e79")),
                                   ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#bbbbbb")),
                                   ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f4f7fa")]),
                                   ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                                   ("TOPPADDING", (0, 0), (-1, -1), 2), ("BOTTOMPADDING", (0, 0), (-1, -1), 2)]))
            story += [t, Spacer(1, 6)]
        elif k == "img":
            from PIL import Image as _PI
            with _PI.open(b[1]) as im:
                w0, h0 = im.size
            ancho = min(b[2] * cm, W)
            story.append(KeepTogether([Image(b[1], width=ancho, height=ancho * h0 / w0), Paragraph(b[3], st["c"])]))
        elif k == "salto":
            story.append(PageBreak())
    doc.build(story, onFirstPage=pie, onLaterPages=pie)


# ------------------------------------------------------------------------------------ Word
def informe_docx(ruta, bloques, app="TaludesFEM", version=""):
    from docx import Document
    from docx.enum.table import WD_TABLE_ALIGNMENT
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Cm, Pt, RGBColor

    doc = Document()
    sec = doc.sections[0]
    sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
    sec.left_margin = sec.right_margin = Cm(2.0)
    sec.top_margin = sec.bottom_margin = Cm(1.8)
    nst = doc.styles["Normal"]
    nst.font.name = "Calibri"
    nst.font.size = Pt(10)
    azul = RGBColor(0x1F, 0x4E, 0x79)

    def sombrear(celda, hex_):
        tcPr = celda._tc.get_or_add_tcPr()
        sh = OxmlElement("w:shd")
        sh.set(qn("w:val"), "clear")
        sh.set(qn("w:color"), "auto")
        sh.set(qn("w:fill"), hex_)
        tcPr.append(sh)

    def celda_txt(celda, txt, negrita=False, tam=8, color=None):
        celda.text = ""
        par = celda.paragraphs[0]
        run = par.add_run(str(txt))
        run.bold = negrita
        run.font.size = Pt(tam)
        if color is not None:
            run.font.color.rgb = color
        par.paragraph_format.space_after = Pt(0)

    for b in bloques:
        k = b[0]
        if k == "titulo":
            par = doc.add_paragraph()
            run = par.add_run(b[1])
            run.bold, run.font.size, run.font.color.rgb = True, Pt(18), azul
        elif k in ("h1", "h2"):
            par = doc.add_paragraph()
            run = par.add_run(b[1])
            run.bold = True
            run.font.size = Pt(13 if k == "h1" else 10.5)
            if k == "h1":
                run.font.color.rgb = azul
            par.paragraph_format.space_before = Pt(10)
            par.paragraph_format.space_after = Pt(3)
            par.paragraph_format.keep_with_next = True
        elif k == "p":
            par = doc.add_paragraph(str(b[1]))
            par.paragraph_format.space_after = Pt(4)
            par.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        elif k == "kv":
            t = doc.add_table(rows=0, cols=2)
            t.style = "Table Grid"
            for a, v in b[1]:
                c = t.add_row().cells
                celda_txt(c[0], a, True)
                sombrear(c[0], "EEF3F8")
                celda_txt(c[1], v)
                c[0].width, c[1].width = Cm(4.5), Cm(12.5)
            doc.add_paragraph().paragraph_format.space_after = Pt(2)
        elif k == "tabla":
            cab, filas, anchos = b[1], b[2], b[3]
            t = doc.add_table(rows=1, cols=len(cab))
            t.style = "Table Grid"
            t.alignment = WD_TABLE_ALIGNMENT.CENTER
            for i, c in enumerate(cab):
                celda_txt(t.rows[0].cells[i], c, True, 8, RGBColor(255, 255, 255))
                sombrear(t.rows[0].cells[i], "1F4E79")
            trPr = t.rows[0]._tr.get_or_add_trPr()
            th = OxmlElement("w:tblHeader")
            th.set(qn("w:val"), "true")
            trPr.append(th)
            for f in filas:
                cs = t.add_row().cells
                for i, v in enumerate(f):
                    celda_txt(cs[i], v)
            if anchos:
                tot = sum(anchos)
                for row in t.rows:
                    for i, a in enumerate(anchos):
                        row.cells[i].width = Cm(17.0 * a / tot)
            doc.add_paragraph().paragraph_format.space_after = Pt(2)
        elif k == "img":
            par = doc.add_paragraph()
            par.alignment = WD_ALIGN_PARAGRAPH.CENTER
            par.add_run().add_picture(b[1], width=Cm(min(b[2], 17.0)))
            par.paragraph_format.keep_with_next = True
            cp = doc.add_paragraph()
            cp.alignment = WD_ALIGN_PARAGRAPH.CENTER
            run = cp.add_run(b[3])
            run.italic, run.font.size = True, Pt(8.5)
        elif k == "salto":
            doc.add_page_break()
    pie = sec.footer.paragraphs[0]
    pie.text = f"{app} {version} — informe de estabilidad de talud"
    pie.runs[0].font.size = Pt(8)
    doc.save(ruta)


# ------------------------------------------------------------------------------------ Excel
def exportar_excel(ruta, r, U, fsreq, ref, meta=None, app="TaludesFEM", version=""):
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter

    meta = meta or {}
    p, d = r["p"], r["d"]
    wb = Workbook()
    cab_fill = PatternFill("solid", fgColor="1F4E79")
    cab_font = Font(bold=True, color="FFFFFF")

    def hoja(nombre, primera=False):
        ws = wb.active if primera else wb.create_sheet()
        ws.title = nombre[:31]
        return ws

    def tabla(ws, fila0, cab, filas, fmt="0.000"):
        for j, c in enumerate(cab, 1):
            cel = ws.cell(row=fila0, column=j, value=c)
            cel.font, cel.fill = cab_font, cab_fill
            cel.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        for i, f in enumerate(filas, 1):
            for j, v in enumerate(f, 1):
                if isinstance(v, (float, np.floating)):
                    v = None if not np.isfinite(v) else float(v)
                elif isinstance(v, np.integer):
                    v = int(v)
                cel = ws.cell(row=fila0 + i, column=j, value=v)
                if isinstance(v, float):
                    cel.number_format = fmt
        for j, c in enumerate(cab, 1):
            ancho = max([len(str(c))] + [len(f"{f[j - 1]:.3f}") if isinstance(f[j - 1], float) else len(str(f[j - 1]))
                                         for f in filas] + [6])
            ws.column_dimensions[get_column_letter(j)].width = min(ancho + 3, 42)

    # --- Resumen
    ws = hoja("Resumen", True)
    m, F = ref
    ws["A1"] = f"{app} {version} — resultados del análisis de estabilidad"
    ws["A1"].font = Font(bold=True, size=14, color="1F4E79")
    datos = [("Proyecto", meta.get("proyecto") or ""), ("Ubicación", meta.get("ubicacion") or ""),
             ("Cliente", meta.get("cliente") or ""), ("Elaborado por", meta.get("elaboro") or ""),
             ("Fecha", meta.get("fecha") or _dt.date.today().strftime("%d/%m/%Y")),
             ("Unidades", f"{U['p']}, {U['g']}, {U['f']}"), ("Agua", descripcion_agua(p)),
             ("Superficie", descripcion_superficie(r)), ("Dovelas", d.n),
             ("Método de referencia", m), ("FS mínimo (referencia)", F), ("FS requerido", fsreq),
             ("Veredicto", "CUMPLE" if F is not None and F >= fsreq else "NO CUMPLE")]
    si = info_sismo(r)
    if si:
        me_, Fe_ = ref_estatico(r)
        datos[-4:] = [("Método de referencia", m), ("FS sísmico (referencia)", F), ("FS sísmico requerido", fsreq),
                      ("FS estático (referencia)", Fe_), ("FS estático requerido", p["fsreq"]),
                      ("kh / kv", f"{si['q']['kh']:.3f} / {si['q']['kv']:.3f}"),
                      ("Veredicto global", "CUMPLE" if Fe_ is not None and F is not None and Fe_ >= p["fsreq"] and F >= fsreq
                       else "NO CUMPLE")]
    for i, (a, v) in enumerate(datos, 3):
        ws.cell(row=i, column=1, value=a).font = Font(bold=True)
        ws.cell(row=i, column=2, value=v)
    f0 = len(datos) + 5
    tabla(ws, f0, ["Método", "FS", "λ", "Observación"], [[mt, f, l, av] for mt, f, l, av in tabla_fs(r)])
    ws.column_dimensions["A"].width = 26
    ws.column_dimensions["B"].width = 44
    ws.column_dimensions["D"].width = 70

    if si:
        ws = hoja("Sismo")
        cfg, q = si["cfg"], si["q"]
        filas_s = [["Modo", cfg["modo"]], ["Sismo de diseño", cfg["sismo"] if q["Kd"] is not None else ""],
                   ["Scr (g)", cfg["Scr"] if q["Kd"] is not None else None], ["Fa", cfg["Fa"] if q["Kd"] is not None else None],
                   ["Na", cfg["Na"] if q["Kd"] is not None else None], ["Kd", q["Kd"]], ["Scs (g)", q["Scs"]],
                   ["Scd (g)", q["Scd"]], ["AMSd (g)", q["AMS"]], ["f (kh = f·AMSd)", q["f"]], ["kh", q["kh"]],
                   ["kv (+ arriba)", q["kv"]], ["FS sísmico requerido", fsreq], ["FS estático requerido", p["fsreq"]]]
        tabla(ws, 1, ["Parámetro", "Valor"], filas_s, "0.000")
        e = r["estatico"]
        tabla(ws, len(filas_s) + 4, ["Método", "FS estático", "FS sísmico"],
              [[mt, e["res"][mt]["F"], r["res"][mt]["F"]] for mt in METODOS])
        ws.cell(row=len(filas_s) + 3, column=1, value="FS por método en cada condición").font = Font(bold=True)
        ws.column_dimensions["A"].width = 30
        ws.column_dimensions["B"].width = 34

    # --- Entrada
    g = np.array(p["terreno"], float)
    ws = hoja("Terreno")
    tabla(ws, 1, ["N.º", "x (m)", "y (m)"], [[i + 1, a, b] for i, (a, b) in enumerate(g)], "0.00")
    ws = hoja("Estratos")
    tabla(ws, 1, _cab_estratos(U), [[e[0], e[1], e[2], float(e[3]), float(e[4]), float(e[5]), float(e[6])]
                                    for e in _estratos_filas(p, U)], "0.000")
    if p["agua_modo"] == "freatica":
        w = np.array(p["agua"], float)
        ws = hoja("Freática")
        tabla(ws, 1, ["N.º", "x (m)", "y (m)"], [[i + 1, a, b] for i, (a, b) in enumerate(w)], "0.00")
    sup = r["sup"]
    ws = hoja("Superficie")
    if sup.tipo == "circulo":
        tabla(ws, 1, ["Parámetro", "Valor"], [["Centro xc (m)", sup.xc], ["Centro yc (m)", sup.yc], ["Radio R (m)", sup.R]], "0.000")
    else:
        tabla(ws, 1, ["N.º", "x (m)", "y (m)"], [[i + 1, float(a), float(b)] for i, (a, b) in enumerate(zip(sup.xs, sup.ys))], "0.000")

    if r.get("anc_filas"):
        ws = hoja("Anclajes")
        ws["A1"] = texto_diseno(r, U) if r.get("diseno") else "Anclajes pretensados"
        ws["A1"].font = Font(bold=True)
        tabla(ws, 3, cab_anclajes(U), [fila_anclaje(f, U) for f in r["anc_filas"]])
        ws.freeze_panes = "A4"
        fila = 5 + len(r["anc_filas"])
        ws.cell(row=fila, column=1, value="Datos de diseño").font = Font(bold=True)
        dp = r.get("dp", {})
        for k, (a_, v_) in enumerate([("Inclinación (°)", dp.get("inc")), ("Separación vertical (m)", dp.get("sv")),
                                      ("Separación horizontal (m)", dp.get("sh")), ("Ø perforación (m)", dp.get("D")),
                                      (f"Adherencia qs ({U['p']})", (dp.get("qs") or 0) * U["fp"]),
                                      ("FS de adherencia", dp.get("FSb")), ("Acero", dp.get("acero")),
                                      ("Margen del bulbo (m)", dp.get("margen")), ("Tensado / Td", dp.get("bloqueo"))], 1):
            ws.cell(row=fila + k, column=1, value=a_)
            ws.cell(row=fila + k, column=2, value=v_)
        if r.get("F_sin") is not None:
            ws.cell(row=fila + 11, column=1, value=f"FS sin anclajes ({r['m_sin']})")
            ws.cell(row=fila + 11, column=2, value=float(r["F_sin"]))
        ws.cell(row=fila + 12, column=1, value=f"FS con anclajes ({m})")
        ws.cell(row=fila + 12, column=2, value=F)

    # --- Resultados por dovela y método
    cab, filas = filas_dovelas(r, U, "Spencer" if r["res"]["Spencer"].get("det") is not None else m)
    ws = hoja("Dovelas (geometría)")
    if si:
        cab_g = cab[:9] + [f"Fh sísmica kh·W ({U['f']})"]
        filas_g = [f[:9] + [float(d.Qs[j] * U["ff"])] for j, f in enumerate(filas)]
        tabla(ws, 1, cab_g, filas_g)
    else:
        tabla(ws, 1, cab[:9], [f[:9] for f in filas])
    ws.freeze_panes = "A2"
    for mt in METODOS:
        if r["res"][mt].get("det") is None:
            continue
        cab, filas = filas_dovelas(r, U, mt)
        ws = hoja(f"Fuerzas {mt}"[:31])
        ws["A1"] = f"{mt}: FS = {_num(r['res'][mt]['F'])}" + (f"   λ = {_num(r['res'][mt].get('lam'))}"
                                                              if r["res"][mt].get("lam") is not None else "")
        ws["A1"].font = Font(bold=True)
        tabla(ws, 3, cab, filas)
        ws.freeze_panes = "A4"

    # --- Malla de búsqueda
    if r.get("malla") is not None:
        xs, ys, Fm = r["malla"]
        ws = hoja("Malla de búsqueda")
        ws["A1"] = "FS mínimo (Bishop) por centro de círculo; filas = yc (m), columnas = xc (m)"
        ws["A1"].font = Font(bold=True)
        ws.cell(row=3, column=1, value="yc \\ xc").font = Font(bold=True)
        for j, x in enumerate(xs):
            ws.cell(row=3, column=2 + j, value=float(x)).font = Font(bold=True)
        Fm = np.asarray(Fm, float)
        for i, y in enumerate(ys):
            ws.cell(row=4 + i, column=1, value=float(y)).font = Font(bold=True)
            for j in range(len(xs)):
                v = Fm[i, j]
                if np.isfinite(v):
                    c = ws.cell(row=4 + i, column=2 + j, value=float(v))
                    c.number_format = "0.000"
    wb.save(ruta)
