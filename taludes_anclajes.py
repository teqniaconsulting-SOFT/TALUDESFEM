"""Diseño y verificación de anclajes pretensados para taludes (TaludesFEM).

Modelo: cada anclaje aplica a la masa deslizante una fuerza T/sh (kN por metro de talud) en el punto donde el
tendón corta la superficie de falla, dirigida a lo largo del tendón hacia el interior del talud. Si el corte cae en
la longitud libre, actúa la carga completa; si cae en el bulbo, actúa solo la parte de adherencia que queda más
allá de la superficie; si cae después del extremo, no actúa.

Diseño automático: se reparten filas de anclajes en la cara del talud y se busca la carga de diseño Td mínima
(igual en todos los anclajes) con la que el FS mínimo —buscando de nuevo la superficie crítica con los anclajes
puestos— alcanza el FS requerido. La longitud libre llega hasta pasar la superficie crítica más un margen y la longitud
del bulbo sale de la adherencia lechada-suelo. Criterios tomados de PTI DC35.1 / FHWA GEC-4 (resumen):
carga de diseño <= 0.60 GUTS, carga de prueba = 1.33 Td (<= 0.80 GUTS), bloqueo <= 0.70 GUTS,
longitud libre >= 4.5 m (torón) o 3.0 m (barra), bulbo >= 3 m, FS de adherencia >= 2.0.
Es un prediseño: debe verificarse con ensayos y por el ingeniero responsable.
"""
from __future__ import annotations

import math

import numpy as np

from taludes_busqueda import buscar_circular, zona_talud
from taludes_le import Anclaje, Circulo, Perfil, _tramo_dentro, interseccion_anclaje

# ------------------------------------------------------------------------------------------- acero
TORON = dict(nombre="Torón 0.6'' (15.2 mm, fpu 1860 MPa)", tipo="toron", guts1=140e-6 * 1860e3)   # 260.4 kN por torón
BARRAS = [(26.5, 551e-6), (32.0, 804e-6), (36.0, 1018e-6), (40.0, 1257e-6), (50.0, 1963e-6)]      # Ø mm, A m²
FPU_BARRA = 1230e3                                                                               # kPa (1080/1230 MPa)
ACEROS = ["Torón 0.6'' (1860 MPa)", "Barra pretensada (1080/1230 MPa)"]

DISENO_DEFECTO = dict(
    inc=15.0,        # inclinación bajo la horizontal (°)
    sv=3.0,          # separación vertical entre filas (m)
    d_cresta=1.5,    # cota de la primera fila: m bajo la corona
    d_pie=1.5,       # cota de la última fila: m sobre el pie
    sh=2.5,          # separación horizontal entre anclajes (m)
    D=0.15,          # diámetro de perforación (m)
    qs=150.0,        # adherencia última lechada-suelo (kPa)
    FSb=2.0,         # factor de seguridad de la adherencia
    acero=ACEROS[0],
    margen=1.5,      # el bulbo empieza este tanto después de la superficie crítica (m)
    bloqueo=1.0,     # carga de bloqueo (tensado) / carga de diseño
    Lb_min=4.0, Lb_max=12.0,
)


def guts_de(acero, Td):
    """Elige el tendón: devuelve dict(desc, n, A, guts, util) con utilización de Td respecto a 0.60·GUTS."""
    if acero.startswith("Torón"):
        n = max(1, math.ceil(Td / (0.60 * TORON["guts1"]) - 1e-9))
        return dict(desc=f"{n} torones 0.6''", n=n, A=n * 140.0, guts=n * TORON["guts1"],
                    Lf_min=4.5, util=Td / (0.60 * n * TORON["guts1"]))
    for d_mm, A in BARRAS:
        guts = A * FPU_BARRA
        if Td <= 0.60 * guts + 1e-9:
            return dict(desc=f"barra Ø{d_mm:g} mm", n=1, A=A * 1e6, guts=guts, Lf_min=3.0, util=Td / (0.60 * guts))
    d_mm, A = BARRAS[-1]
    guts = A * FPU_BARRA
    return dict(desc=f"barra Ø{d_mm:g} mm (insuficiente)", n=1, A=A * 1e6, guts=guts, Lf_min=3.0,
                util=Td / (0.60 * guts))


# ---------------------------------------------------------------------------------------- geometría
def _sentido(perfil):
    xa, xb, _, _ = zona_talud(perfil)
    return 1.0 if perfil.yg(xa) >= perfil.yg(xb) else -1.0


def x_en_cota(perfil, y):
    """x donde el terreno (en el tramo del talud) está a la cota y; None si no la cruza."""
    xa, xb, _, _ = zona_talud(perfil)
    g = perfil.ground
    for (x1, y1), (x2, y2) in zip(g[:-1], g[1:]):
        if x2 < xa - 1e-9 or x1 > xb + 1e-9 or abs(y2 - y1) < 1e-9:
            continue
        if (y1 - y) * (y2 - y) <= 0:
            return float(x1 + (y - y1) / (y2 - y1) * (x2 - x1))
    return None


def cabezas(perfil, dp):
    """Posiciones (x, y) de las cabezas: filas equiespaciadas en cota sobre la cara del talud."""
    _, _, ymin, ymax = zona_talud(perfil)
    H = ymax - ymin
    ys = []
    y = ymax - dp["d_cresta"]
    while y >= ymin + dp["d_pie"] - 1e-9:
        ys.append(y)
        y -= dp["sv"]
    if not ys:
        ys = [0.5 * (ymax + ymin)]
    out = []
    for y in ys:
        x = x_en_cota(perfil, y)
        if x is not None:
            out.append((x, float(y)))
    return out


def distancia_a_superficie(perfil, sup, xh, yh, inc, Lmax=80.0):
    """Distancia a lo largo del tendón desde la cabeza hasta la superficie; None si no la corta."""
    rng = _tramo_dentro(perfil, sup)
    if rng is None:
        return None
    a = Anclaje(xh, yh, inc, Lmax, 0.0, 1.0)
    return interseccion_anclaje(perfil, sup, a, rng[0], rng[1], _sentido(perfil))


def armar(perfil, cab, T, dp, Lf):
    """Lista de Anclaje con carga T (kN), bulbo por adherencia y longitudes libres Lf (una por cabeza)."""
    Lb = float(np.clip(T * dp["FSb"] / (math.pi * dp["D"] * dp["qs"]), dp["Lb_min"], 1e3))
    return [Anclaje(x, y, dp["inc"], float(lf), Lb, float(T), dp["sh"]) for (x, y), lf in zip(cab, Lf)]


def con_anclajes(perfil, anclajes):
    return Perfil(perfil.ground, perfil.capas, perfil.agua, perfil.ru, list(anclajes), kh=perfil.kh, kv=perfil.kv)


# ------------------------------------------------------------------------------------------ resumen
def resumen_anclajes(perfil, anclajes, dp, sup=None):
    """Filas de resultados (SI) y advertencias de una lista de anclajes."""
    filas = []
    grupos = {}                                     # texto -> lista de números de anclaje

    def av(txt, i_):
        grupos.setdefault(txt, []).append(i_)

    sgn = _sentido(perfil)
    for i, a in enumerate(anclajes):
        ac = guts_de(dp["acero"], a.T)
        L = a.Lf + a.Lb
        ci, si = math.cos(math.radians(a.inc)), math.sin(math.radians(a.inc))
        xe, ye = a.xh - sgn * ci * L, a.yh - si * L
        cap_b = math.pi * dp["D"] * a.Lb * dp["qs"]
        fsb = cap_b / a.T if a.T > 0 else float("inf")
        sc = distancia_a_superficie(perfil, sup, a.xh, a.yh, a.inc) if sup is not None else None
        f = dict(n=i + 1, xh=a.xh, yh=a.yh, inc=a.inc, Lf=a.Lf, Lb=a.Lb, L=L, xe=xe, ye=ye, Td=a.T,
                 P0=dp["bloqueo"] * a.T, Pt=1.33 * a.T, acero=ac["desc"], A=ac["A"], util=ac["util"],
                 guts=ac["guts"], D=dp["D"], sh=a.sh, fsb=fsb, T_m=a.T / a.sh, s_sup=sc)
        filas.append(f)
        if a.Lb > dp["Lb_max"] + 1e-6:
            av(f"bulbo mayor que {dp['Lb_max']:g} m: la adherencia no se aprovecha a lo largo de bulbos tan largos; "
               f"aumente el diámetro, reduzca la carga o la separación", i + 1)
        if a.Lf < ac["Lf_min"] - 1e-6:
            av(f"longitud libre menor que el mínimo ({ac['Lf_min']:g} m)", i + 1)
        if 1.33 * a.T > 0.80 * ac["guts"] + 1e-6:
            av("la carga de prueba 1.33·Td supera 0.80·GUTS del tendón", i + 1)
        if dp["bloqueo"] * a.T > 0.70 * ac["guts"] + 1e-6:
            av("la carga de bloqueo supera 0.70·GUTS", i + 1)
        if a.T > 0.60 * ac["guts"] + 1e-6:
            av("la carga de diseño supera 0.60·GUTS (tendón insuficiente)", i + 1)
        if fsb < dp["FSb"] - 1e-6:
            av(f"FS de adherencia menor que {dp['FSb']:g}", i + 1)
        if sc is not None and a.Lf < sc + dp["margen"] - 0.05:
            av(f"el bulbo no queda {dp['margen']:g} m más allá de la superficie crítica", i + 1)
    avisos = []
    for txt, idx in grupos.items():
        etq = f"Anclaje {idx[0]}" if len(idx) == 1 else ("Anclajes " + ", ".join(str(k) for k in idx)
                                                           if len(idx) <= 6 else f"Los {len(idx)} anclajes")
        avisos.append(f"{etq}: {txt}.")
    return filas, avisos


# -------------------------------------------------------------------------------------------- diseño
BUSQ_RAPIDA = dict(nx=14, ny=10, nR=10, n=25, n_final=40)


def _buscar(perfil, anclajes, cancelar=None):
    r = buscar_circular(con_anclajes(perfil, anclajes), "Bishop simplificado", cancelar=cancelar, **BUSQ_RAPIDA)
    return r["F"], r["circulo"]


def T_max_practico(dp):
    """Carga máxima de diseño por anclaje que respeta el bulbo máximo (adherencia) y 12 torones / barra Ø50."""
    por_bulbo = math.pi * dp["D"] * dp["Lb_max"] * dp["qs"] / dp["FSb"]
    if dp["acero"].startswith("Torón"):
        por_acero = 0.60 * 12 * TORON["guts1"]
    else:
        por_acero = 0.60 * BARRAS[-1][1] * FPU_BARRA
    return min(por_bulbo, por_acero)


def _resolver(perfil, dp, fsreq, circ0, avanzar, cancelar):
    """Busca la carga mínima Td para una distribución dada. Devuelve dict o dict(error=...)."""
    cab = cabezas(perfil, dp)
    if not cab:
        return dict(error="No se pudieron ubicar cabezas de anclaje en la cara del talud (revise separación y cotas).")
    Lf_min = guts_de(dp["acero"], 1.0)["Lf_min"]

    def longitudes(circ, previas=None):
        sc_ = [distancia_a_superficie(perfil, circ, x, y, dp["inc"]) for x, y in cab]
        lf = [Lf_min if sc is None else max(Lf_min, sc + dp["margen"]) for sc in sc_]
        if previas is not None:
            lf = [max(a, b) for a, b in zip(lf, previas)]
        con = [sc is not None for sc in sc_]
        if any(con) and not all(con):     # las filas que no cortan la superficie crítica toman la longitud mayor
            m = max(v for v, c_ in zip(lf, con) if c_)
            lf = [v if c_ else max(v, m) for v, c_ in zip(lf, con)]
        return lf

    Lf = longitudes(circ0)
    cache = {}

    def FS(T):
        if cancelar is not None and cancelar():
            raise RuntimeError("cancelado")
        clave = round(T, 3)
        if clave not in cache:
            cache[clave] = _buscar(perfil, armar(perfil, cab, T, dp, Lf), cancelar)
            avanzar(f"T = {T:.0f} kN")
        return cache[clave][0]

    T = 0.0
    for ronda in range(3):
        cache.clear()
        lo, hi = 0.0, 100.0 if T <= 0 else T * 1.6
        n_dbl = 0
        while (FS(hi) or 0) < fsreq and n_dbl < 7:
            lo, hi = hi, hi * 2.0
            n_dbl += 1
        if (FS(hi) or 0) < fsreq:
            return dict(error=("Con esta distribución no se alcanza el FS requerido ni con cargas muy altas "
                               "(probablemente falla una superficie más profunda que los anclajes). Aumente el "
                               "margen, añada filas o reduzca la separación."))
        for _ in range(9):
            mid = 0.5 * (lo + hi)
            if (FS(mid) or 0) >= fsreq:
                hi = mid
            else:
                lo = mid
            if hi - lo < 0.01 * hi:
                break
        T = hi
        circ = cache[round(T, 3)][1]
        Lf_nuevo = longitudes(circ, Lf)
        if all(abs(a - b) < 0.25 for a, b in zip(Lf_nuevo, Lf)):
            break
        Lf = Lf_nuevo
    return dict(T=T, cab=cab, Lf=Lf, circ=circ, longitudes=longitudes)


def disenar(perfil, dp, fsreq, callback=None, cancelar=None):
    """Diseña los anclajes. `perfil` sin anclajes. Devuelve dict(ok, anclajes, F0, F, T, circ0, circ, msg, avisos, dp).
    Si la carga necesaria supera lo práctico (bulbo máximo, 12 torones), densifica la malla de anclajes
    (menor separación horizontal y vertical) y repite."""
    dp = {**DISENO_DEFECTO, **dp}
    paso = [0]
    total = 60

    def avanzar(txt=""):
        paso[0] += 1
        if callback:
            callback(min(paso[0], total - 1), total, txt)

    F0, circ0 = _buscar(perfil, [], cancelar)
    avanzar("superficie crítica sin anclajes")
    out = dict(ok=False, anclajes=[], F0=F0, F=F0, T=0.0, circ0=circ0, circ=circ0, msg="", avisos=[], dp=dp)
    if F0 is None:
        out["msg"] = "No se pudo encontrar la superficie crítica sin anclajes."
        return out
    if F0 >= fsreq:
        out.update(ok=True, msg=f"El talud ya cumple sin anclajes (FS = {F0:.3f} ≥ {fsreq:g}).")
        return out
    Tmax = T_max_practico(dp)
    nota = ""
    for intento in range(4):
        r = _resolver(perfil, dp, fsreq, circ0, avanzar, cancelar)
        if "error" in r:
            out["msg"] = r["error"]
            out["dp"] = dp
            return out
        k = r["T"] / Tmax
        if k <= 1.0 or intento == 3:
            break
        sh_n, sv_n = max(1.5, dp["sh"] / math.sqrt(k)), max(1.5, dp["sv"] / math.sqrt(k))
        if sh_n >= dp["sh"] - 1e-6 and sv_n >= dp["sv"] - 1e-6:
            break
        nota = (f"Se densificó la distribución (separación horizontal {sh_n:.1f} m, vertical {sv_n:.1f} m) para que "
                f"la carga por anclaje no pase de {Tmax:.0f} kN. ")
        dp = {**dp, "sh": round(sh_n, 2), "sv": round(sv_n, 2)}
    cab, Lf, circ = r["cab"], r["Lf"], r["circ"]
    Td = math.ceil(r["T"] / 5.0) * 5.0
    F = None
    for _ in range(10):
        anc = armar(perfil, cab, Td, dp, Lf)
        F, circ = _buscar(perfil, anc, cancelar)
        avanzar("verificación")
        if F is None:
            Td *= 1.05
            continue
        req = r["longitudes"](circ, Lf)                  # el bulbo debe quedar más allá de la superficie final
        if any(a < b - 0.05 for a, b in zip(Lf, req)):
            Lf = req
            continue
        if F >= fsreq:
            break
        Td *= 1.05
    out.update(ok=(F is not None and F >= fsreq), anclajes=anc, F=F, T=Td, circ=circ, dp=dp,
               dens=(dict(sh=dp["sh"], sv=dp["sv"], Tmax=Tmax) if nota else None))
    filas, avisos = resumen_anclajes(perfil, anc, dp, circ)
    out["avisos"] = avisos
    out["msg"] = "" if F is not None else "No se pudo verificar el diseño."
    return out
