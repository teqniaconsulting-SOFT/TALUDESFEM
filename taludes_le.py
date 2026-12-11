"""
taludes_le.py - Estabilidad de taludes por equilibrio límite en dovelas (2D, deformación plana).

Métodos: Fellenius (ordinario), Bishop simplificado, Janbu simplificado y corregido, Lowe-Karafiath,
Cuerpo de Ingenieros (1 y 2), Spencer y Morgenstern-Price (semiseno / constante / trapezoidal).

Todos los métodos de dovelas se resuelven con una sola formulación general (GLE, Fredlund-Krahn):
  fuerza de interdovela  X = a_k · E   (a_k = λ·f(x) en Spencer/M-P; a_k = tanθ_k en los de inclinación fija)
  - equilibrio de fuerzas horizontal de toda la masa:  E_n(F, λ) = 0
  - equilibrio de momentos de toda la masa:             M(F, λ)  = 0
Con a_k = 0 el equilibrio de fuerzas da Janbu simplificado y el de momentos da Bishop simplificado.

Convención interna (SI: kPa, kN/m³, m): la masa se desliza hacia +x (talud que baja hacia la derecha);
si el deslizamiento es hacia la izquierda se espeja todo el problema. α > 0 cuando la base de la
dovela baja hacia +x. Presión de poros: superficie freática (u = γw·profundidad vertical bajo la
freática en la base) o coeficiente ru.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import brentq, minimize

GAMMA_W = 9.81

METODOS = ["Fellenius", "Bishop simplificado", "Janbu simplificado", "Janbu corregido", "Lowe-Karafiath",
           "Cuerpo de Ing. 1", "Cuerpo de Ing. 2", "Spencer", "Morgenstern-Price"]
SOLO_CIRCULAR = {"Fellenius", "Bishop simplificado"}


# ------------------------------------------------------------------------------------------ perfil
@dataclass
class Capa:
    nombre: str
    c: float            # cohesión efectiva (kPa)
    phi: float          # fricción efectiva (°)
    gamma: float        # peso unitario sobre la freática (kN/m³)
    gamma_sat: float    # peso unitario saturado (kN/m³)
    fondo: object = None  # cota (float) o (xs, ys) del fondo; None = semi-infinita (la última)


@dataclass
class Anclaje:
    """Anclaje pretensado. La cabeza está en el terreno (xh, yh); el tendón entra al talud con inclinación `inc`
    bajo la horizontal, alejándose de la cara. Longitud libre Lf y longitud de bulbo (adherencia) Lb."""
    xh: float
    yh: float
    inc: float            # ° bajo la horizontal
    Lf: float             # longitud libre (m)
    Lb: float             # longitud del bulbo (m)
    T: float              # carga de diseño por anclaje (kN)
    sh: float = 2.5       # separación horizontal entre anclajes, perpendicular al plano (m)


@dataclass
class Perfil:
    ground: np.ndarray                    # (n,2) x ascendente
    capas: list                           # de arriba hacia abajo
    agua: np.ndarray | None = None        # (k,2) superficie freática
    ru: float = 0.0                       # coeficiente de presión de poros (si no hay freática)
    anclajes: list = field(default_factory=list)   # lista de Anclaje (marco original, no espejado)
    kh: float = 0.0                       # coeficiente sísmico horizontal (pseudo-estático), hacia el lado del deslizamiento
    kv: float = 0.0                       # coeficiente sísmico vertical (+ hacia arriba: reduce el peso)

    def yg(self, x):
        return np.interp(x, self.ground[:, 0], self.ground[:, 1])

    def yw(self, x):
        if self.agua is None:
            return None
        return np.interp(x, self.agua[:, 0], self.agua[:, 1])

    def fondo(self, i, x):
        f = self.capas[i].fondo
        x = np.asarray(x, float)
        if f is None:
            return np.full_like(x, -1e9)
        if np.isscalar(f):
            return np.full_like(x, float(f))
        return np.interp(x, f[0], f[1])

    def espejo(self):
        g = self.ground.copy()
        g[:, 0] *= -1
        g = g[::-1]
        a = None
        if self.agua is not None:
            a = self.agua.copy()
            a[:, 0] *= -1
            a = a[::-1]
        cs = []
        for c in self.capas:
            f = c.fondo
            if f is not None and not np.isscalar(f):
                f = (-np.asarray(f[0])[::-1], np.asarray(f[1])[::-1])
            cs.append(Capa(c.nombre, c.c, c.phi, c.gamma, c.gamma_sat, f))
        return Perfil(g, cs, a, self.ru, kh=self.kh, kv=self.kv)


# ------------------------------------------------------------------------------------- superficies
class Circulo:
    tipo = "circulo"

    def __init__(self, xc, yc, R):
        self.xc, self.yc, self.R = float(xc), float(yc), float(R)

    def yb(self, x):
        x = np.asarray(x, float)
        d = np.sqrt(np.maximum(self.R ** 2 - (x - self.xc) ** 2, 1e-12))
        return self.yc - d

    def dydx(self, x):
        x = np.asarray(x, float)
        d = np.sqrt(np.maximum(self.R ** 2 - (x - self.xc) ** 2, 1e-12))
        return (x - self.xc) / d

    def xrango(self):
        return self.xc - self.R, self.xc + self.R

    def espejo(self):
        return Circulo(-self.xc, self.yc, self.R)


class Poligonal:
    tipo = "poligonal"

    def __init__(self, xs, ys):
        o = np.argsort(xs)
        self.xs, self.ys = np.asarray(xs, float)[o], np.asarray(ys, float)[o]

    def yb(self, x):
        return np.interp(x, self.xs, self.ys)

    def dydx(self, x):
        x = np.asarray(x, float)
        sl = np.diff(self.ys) / np.diff(self.xs)
        i = np.clip(np.searchsorted(self.xs, x) - 1, 0, len(sl) - 1)
        return sl[i]

    def xrango(self):
        return self.xs[0], self.xs[-1]

    def espejo(self):
        return Poligonal(-self.xs, self.ys)


def _tramo_dentro(perfil, sup):
    """Intervalo [x0,x1] donde la superficie está bajo el terreno (el más ancho). None si no hay."""
    a, b = sup.xrango()
    xg = perfil.ground[:, 0]
    a, b = max(a, xg[0]), min(b, xg[-1])
    if b <= a:
        return None
    xs = np.unique(np.concatenate([np.linspace(a, b, 241), xg[(xg > a) & (xg < b)]]))
    d = perfil.yg(xs) - sup.yb(xs)
    dentro = d > 1e-9
    if not dentro.any():
        return None
    best, i = None, 0
    while i < len(xs):
        if dentro[i]:
            j = i
            while j + 1 < len(xs) and dentro[j + 1]:
                j += 1
            if best is None or xs[j] - xs[i] > best[1] - best[0]:
                best = (i, j)
            i = j + 1
        else:
            i += 1
    i, j = best
    f = lambda x: float(perfil.yg(x) - sup.yb(x))

    def borde(xa, xb):          # xa fuera, xb dentro
        fa, fb = f(xa), f(xb)
        if fa * fb > 0:
            return xb
        return brentq(f, min(xa, xb), max(xa, xb), xtol=1e-9)

    x0 = xs[i] if i == 0 else borde(xs[i - 1], xs[i])
    x1 = xs[j] if j == len(xs) - 1 else borde(xs[j + 1], xs[j])
    # la superficie debe salir del terreno dentro del modelo (no quedar «dentro» en el borde)
    if i == 0 and f(xs[0]) > 1e-6:
        return None
    if j == len(xs) - 1 and f(xs[-1]) > 1e-6:
        return None
    return float(x0), float(x1)


# ------------------------------------------------------------------------------------------ dovelas
@dataclass
class Dovelas:
    n: int
    x0: float
    x1: float
    b: float
    xm: np.ndarray
    yb: np.ndarray
    yt: np.ndarray
    alpha: np.ndarray
    beta: np.ndarray       # pendiente del terreno en la dovela (descendente a +x positiva)
    l: np.ndarray
    W: np.ndarray
    c: np.ndarray
    tphi: np.ndarray
    phi: np.ndarray
    ul: np.ndarray
    capa: np.ndarray
    espejo: bool
    O: tuple               # centro de momentos
    sup: object
    perfil: object
    xint: np.ndarray = field(default=None)
    Qx: np.ndarray = field(default=None)      # fuerza externa por dovela (kN/m), componentes en el marco de cálculo
    Qy: np.ndarray = field(default=None)
    Mq: float = 0.0                           # momento de las fuerzas externas respecto a O
    anc: list = field(default_factory=list)   # información de cada anclaje (en el marco original)
    Qs: np.ndarray = field(default=None)      # fuerza horizontal sísmica por dovela, kh·W (kN/m)


def interseccion_anclaje(perfil, sup, a, x0, x1, sgn):
    """Distancia s (m, a lo largo del tendón desde la cabeza) a la que el tendón corta la superficie.
    None si no la corta dentro de la masa. Marco original; sgn=+1 si la masa se desliza hacia +x."""
    ci, si = np.cos(np.radians(a.inc)), np.sin(np.radians(a.inc))
    ux, uy = -sgn * ci, -si
    smax = a.Lf + a.Lb + 60.0
    ss = np.arange(0.0, smax, 0.1)
    xx, yy = a.xh + ux * ss, a.yh + uy * ss
    dentro = (xx >= x0 - 1e-9) & (xx <= x1 + 1e-9)
    if not dentro[0]:
        return None
    g = yy - sup.yb(np.clip(xx, x0, x1))
    k = np.where(~dentro)[0]
    kmax = k[0] if len(k) else len(ss)
    g = g[:kmax]
    idx = np.where(g <= 0)[0]
    if len(idx) == 0:
        return None
    i = idx[0]
    if i == 0:
        return 0.0
    f = lambda s_: float(a.yh + uy * s_ - sup.yb(np.clip(a.xh + ux * s_, x0, x1)))
    try:
        return float(brentq(f, ss[i - 1], ss[i], xtol=1e-9))
    except ValueError:
        return float(ss[i])


def fuerzas_anclajes(perfil, sup, x0, x1, sgn):
    """Fuerzas que los anclajes aplican a la masa deslizante, en el punto donde el tendón corta la superficie.
    Devuelve lista de dict(xq, yq, Qx, Qy, s, factor, T_ef) por metro de talud (kN/m)."""
    out = []
    for k, a in enumerate(perfil.anclajes):
        sc = interseccion_anclaje(perfil, sup, a, x0, x1, sgn)
        if sc is None:
            continue
        if sc <= a.Lf:
            fac = 1.0
        elif sc <= a.Lf + a.Lb:
            fac = (a.Lf + a.Lb - sc) / max(a.Lb, 1e-9)     # capacidad de adherencia que queda tras la superficie
        else:
            fac = 0.0
        if fac <= 0:
            continue
        ci, si = np.cos(np.radians(a.inc)), np.sin(np.radians(a.inc))
        ux, uy = -sgn * ci, -si
        Te = a.T * fac / a.sh                                  # kN por metro de talud
        out.append(dict(k=k, xq=a.xh + ux * sc, yq=a.yh + uy * sc, Qx=Te * ux, Qy=Te * uy, s=sc, factor=fac, T_ef=Te))
    return out


def crear_dovelas(perfil, sup, n=40):
    """Devuelve Dovelas o None si la superficie no es válida. Refleja el problema si el
    deslizamiento es hacia -x."""
    rng = _tramo_dentro(perfil, sup)
    if rng is None:
        return None
    x0, x1 = rng
    espejo = perfil.yg(x0) < perfil.yg(x1)
    perfil0, sup0, x0o, x1o = perfil, sup, x0, x1
    if espejo:
        perfil, sup = perfil.espejo(), sup.espejo()
        x0, x1 = -x1, -x0
    if x1 - x0 < 1e-3:
        return None
    # bordes de dovela: malla uniforme + vértices del terreno y de la superficie (bases y techos rectos)
    ed = [np.linspace(x0, x1, n + 1), perfil.ground[:, 0]]
    if sup.tipo == "poligonal":
        ed.append(sup.xs)
    # bordes donde la superficie cruza el fondo de un estrato (cada base queda en un solo material)
    xx = np.linspace(x0, x1, 301)
    for i in range(len(perfil.capas) - 1):
        h = sup.yb(xx) - perfil.fondo(i, xx)
        for k in np.where(h[:-1] * h[1:] < 0)[0]:
            try:
                ed.append(np.array([brentq(lambda x: float(sup.yb(x) - perfil.fondo(i, x)), xx[k], xx[k + 1],
                                           xtol=1e-9)]))
            except ValueError:
                pass
    ed = np.concatenate(ed)
    ed = np.unique(np.round(ed[(ed >= x0 - 1e-12) & (ed <= x1 + 1e-12)], 9))
    ed = ed[np.concatenate([[True], np.diff(ed) > 1e-4 * (x1 - x0)])]
    ed[0], ed[-1] = x0, x1
    n = len(ed) - 1
    bw = np.diff(ed)
    b = float(bw.mean())
    xm = 0.5 * (ed[:-1] + ed[1:])
    yb = sup.yb(xm)
    yt = perfil.yg(xm)
    if np.any(yt - yb < 1e-6):
        return None
    ds = sup.dydx(xm)
    alpha = np.arctan(-ds)
    if np.any(np.abs(alpha) > np.radians(85)):
        return None
    l = bw / np.cos(alpha)
    xi = ed
    yge = perfil.yg(ed)
    beta = np.arctan(-(yge[1:] - yge[:-1]) / bw)
    yw = perfil.yw(xm)
    # peso: integral vertical de γ por estrato, separando sobre/bajo la freática
    k = len(perfil.capas)
    W = np.zeros(n)
    top = np.full(n, 1e9)
    capa_base = np.zeros(n, int)
    for i in range(k):
        bot = perfil.fondo(i, xm)
        lo, hi = np.maximum(yb, bot), np.minimum(yt, top)
        h = np.maximum(hi - lo, 0.0)
        if yw is None:
            W += perfil.capas[i].gamma * h
        else:
            hb = np.clip(np.minimum(hi, yw) - lo, 0.0, None)      # bajo la freática
            W += perfil.capas[i].gamma_sat * hb + perfil.capas[i].gamma * (h - hb)
        top = bot
    for j in range(n):
        for i in range(k):
            if yb[j] - 1e-9 >= perfil.fondo(i, xm[j:j + 1])[0] or i == k - 1:
                capa_base[j] = i
                break
    if yw is not None:
        W += GAMMA_W * np.clip(yw - yt, 0.0, None)                # agua sobre el terreno (vertical)
    W = W * bw
    c = np.array([perfil.capas[i].c for i in capa_base])
    phi = np.array([perfil.capas[i].phi for i in capa_base])
    if yw is not None:
        u = GAMMA_W * np.clip(yw - yb, 0.0, None)
    else:
        u = perfil.ru * W / bw
    ul = u * l
    # centro de momentos: centro del círculo, o el del círculo que pasa por extremos y punto más bajo
    if sup.tipo == "circulo":
        O = (sup.xc, sup.yc)
    else:
        ya, yz = float(sup.yb(x0)), float(sup.yb(x1))
        imin = int(np.argmin(yb))
        P = np.array([[x0, ya], [xm[imin], yb[imin]], [x1, yz]])
        A = np.array([[2 * (P[1, 0] - P[0, 0]), 2 * (P[1, 1] - P[0, 1])],
                      [2 * (P[2, 0] - P[1, 0]), 2 * (P[2, 1] - P[1, 1])]])
        rhs = np.array([P[1] @ P[1] - P[0] @ P[0], P[2] @ P[2] - P[1] @ P[1]])
        try:
            O = tuple(np.linalg.solve(A, rhs))
        except np.linalg.LinAlgError:
            O = (0.5 * (x0 + x1), yt.max() + (x1 - x0))
    # anclajes: fuerza en el punto donde el tendón corta la superficie (marco de cálculo = espejado si corresponde)
    Qx, Qy, Mq = np.zeros(n), np.zeros(n), 0.0
    info = []
    if getattr(perfil0, "anclajes", None):
        for f in fuerzas_anclajes(perfil0, sup0, x0o, x1o, -1.0 if espejo else 1.0):
            xq, Fx = (-f["xq"], -f["Qx"]) if espejo else (f["xq"], f["Qx"])
            j = int(np.clip(np.searchsorted(ed, xq) - 1, 0, n - 1))
            Qx[j] += Fx
            Qy[j] += f["Qy"]
            Mq += (xq - O[0]) * f["Qy"] - (f["yq"] - O[1]) * Fx
            info.append(f)
    # sismo pseudo-estático: fuerza horizontal kh·W hacia el lado del deslizamiento (+x en el marco de cálculo)
    # y vertical kv·W (+ hacia arriba), ambas aplicadas en el centroide de la dovela
    Qs = np.zeros(n)
    kh, kv = float(getattr(perfil0, "kh", 0.0) or 0.0), float(getattr(perfil0, "kv", 0.0) or 0.0)
    if kh != 0.0 or kv != 0.0:
        yc = 0.5 * (yb + yt)
        Qs = kh * W
        Qv = kv * W
        Qx = Qx + Qs
        Qy = Qy + Qv
        Mq += float(np.sum((xm - O[0]) * Qv - (yc - O[1]) * Qs))
    return Dovelas(n, x0, x1, b, xm, yb, yt, alpha, beta, l, W, c, np.tan(np.radians(phi)), phi, ul,
                   capa_base, espejo, O, sup, perfil, xi, Qx, Qy, Mq, info, Qs)


# ---------------------------------------------------------------------------- formulación general
def _coef(F, a, d):
    """Coeficientes de la recurrencia E_{j+1} = p_j E_j + q_j y de N'_j = (g_j + h_j E_j)/den_j."""
    sa, ca = np.sin(d.alpha), np.cos(d.alpha)
    A = d.c * d.l / F
    B = d.tphi / F
    a0, a1 = a[:-1], a[1:]
    den = ca + B * sa + a1 * (sa - B * ca)
    g = d.W - a1 * (d.ul * sa - A * ca) - d.ul * ca - A * sa - a1 * d.Qx - d.Qy
    h = a0 - a1
    p = 1.0 + (sa - B * ca) * h / den
    q = (sa - B * ca) * g / den + d.ul * sa - A * ca + d.Qx
    return sa, ca, A, B, den, g, h, p, q


def barrido(F, a, d, detalle=False):
    """Para un F y las a_k dados devuelve (E_n, M) (y los vectores si detalle)."""
    sa, ca, A, B, den, g, h, p, q = _coef(F, a, d)
    if np.any(den <= 1e-6):
        return (np.nan, np.nan, None) if detalle else (np.nan, np.nan)
    n = d.n
    E = np.empty(n + 1)
    E[0] = 0.0
    e = 0.0
    pl, ql = p.tolist(), q.tolist()
    for j in range(n):
        e = pl[j] * e + ql[j]
        E[j + 1] = e
    Np = (g + h * E[:-1]) / den
    Nt = Np + d.ul
    S = A + B * Np
    Ox, Oy = d.O
    M = np.sum(d.W * (Ox - d.xm) + (d.xm - Ox) * Nt * ca - (d.yb - Oy) * Nt * sa
               + S * ((d.xm - Ox) * sa + (d.yb - Oy) * ca)) + d.Mq
    if detalle:
        return E[-1], M, dict(E=E, Np=Np, S=S, Nt=Nt, X=a * E)
    return E[-1], M


def _raiz(fun, F0, lo=0.05, hi=30.0, n=60):
    """Raíz de fun(F) buscando cambios de signo en una malla geométrica; elige la más cercana a F0."""
    Fs = np.geomspace(lo, hi, n)
    v = np.array([fun(F) for F in Fs])
    ok = np.isfinite(v)
    cand = []
    for i in range(n - 1):
        if ok[i] and ok[i + 1] and v[i] * v[i + 1] < 0:
            try:
                cand.append(brentq(fun, Fs[i], Fs[i + 1], xtol=1e-10, rtol=1e-10))
            except Exception:
                pass
    if not cand:
        return None
    cand = np.array(cand)
    return float(cand[np.argmin(np.abs(np.log(cand / max(F0, 1e-3))))])


def F_fuerzas(a, d, F0=1.0):
    return _raiz(lambda F: barrido(F, a, d)[0] / d.W.sum(), F0)


def F_momentos(a, d, F0=1.0):
    return _raiz(lambda F: barrido(F, a, d)[1] / (d.W.sum() * max(d.x1 - d.x0, 1.0)), F0)


def funcion_interdovela(nombre, xint, x0, x1):
    t = (xint - x0) / (x1 - x0)
    if nombre == "constante":
        f = np.ones_like(t)
    elif nombre == "semiseno":
        f = np.sin(np.pi * t)
    elif nombre == "trapezoidal":
        f = np.minimum(1.0, np.minimum(t, 1 - t) / 0.25)
    else:
        raise ValueError(nombre)
    f = f.copy()
    f[0] = f[-1] = 0.0
    return f


def resolver_gle(d, f, F0=1.0, lam0=0.3):
    """Spencer / M-P: resuelve (F, λ) con F_fuerzas(λ) = F_momentos(λ). Devuelve (F, λ) o None."""
    from scipy.optimize import root

    def res(v):
        F, lam = v
        if F <= 0.05:
            return [1e3, 1e3]
        e, m = barrido(F, lam * f, d)
        if not np.isfinite(e):
            return [1e3, 1e3]
        return [e / d.W.sum(), m / (d.W.sum() * max(d.x1 - d.x0, 1.0))]

    for l0 in (lam0, 0.0, 0.6, -0.2, 1.0):
        sol = root(res, [F0, l0], method="hybr", tol=1e-11)
        if sol.success and np.max(np.abs(res(sol.x))) < 1e-8 and sol.x[0] > 0.05:
            return float(sol.x[0]), float(sol.x[1])
    # respaldo robusto: diferencia Ff(λ) - Fm(λ)
    lams = np.linspace(-0.6, 1.8, 25)
    dif, par = [], []
    for lm in lams:
        ff, fm = F_fuerzas(lm * f, d, F0), F_momentos(lm * f, d, F0)
        dif.append(np.nan if ff is None or fm is None else ff - fm)
        par.append((ff, fm))
    for i in range(len(lams) - 1):
        if np.isfinite(dif[i]) and np.isfinite(dif[i + 1]) and dif[i] * dif[i + 1] <= 0:
            def dd(lm):
                ff, fm = F_fuerzas(lm * f, d, F0), F_momentos(lm * f, d, F0)
                return np.nan if ff is None or fm is None else ff - fm
            try:
                lm = brentq(dd, lams[i], lams[i + 1], xtol=1e-9)
                return F_momentos(lm * f, d, F0), float(lm)
            except Exception:
                continue
    return None


# --------------------------------------------------------------------------------- métodos
def _angulos_interdovela(d, metodo):
    """tanθ en cada interfaz (n+1 valores; extremos 0) para los métodos de inclinación fija."""
    n = d.n
    if metodo == "Lowe-Karafiath":
        th = 0.5 * (d.alpha + d.beta)
    elif metodo == "Cuerpo de Ing. 2":
        th = d.beta.copy()
    elif metodo == "Cuerpo de Ing. 1":
        th = np.full(n, np.arctan2(d.yt[0] - d.yt[-1], d.xm[-1] - d.xm[0]))
    else:
        raise ValueError(metodo)
    a = np.zeros(n + 1)
    a[1:-1] = np.tan(0.5 * (th[:-1] + th[1:]))
    return a


def fellenius(d):
    ca, sa = np.cos(d.alpha), np.sin(d.alpha)
    N = np.maximum(d.W * ca - d.ul - d.Qx * sa - d.Qy * ca, 0.0)
    if d.sup.tipo == "circulo":       # momentos respecto al centro: las cargas se toman con su brazo real (sismo en el centroide)
        act = np.sum(d.W * sa) + d.Mq / d.sup.R
    else:
        act = np.sum(d.W * sa + d.Qx * ca - d.Qy * sa)
    return float(np.sum(d.c * d.l + N * d.tphi) / act)


def _f0_janbu(d):
    P0 = np.array([d.x0, float(d.sup.yb(d.x0))])
    P1 = np.array([d.x1, float(d.sup.yb(d.x1))])
    L = np.linalg.norm(P1 - P0)
    v = (P1 - P0) / L
    nrm = np.array([-v[1], v[0]])
    dist = np.abs((np.column_stack([d.xm, d.yb]) - P0) @ nrm).max()
    r = dist / L
    todas_phi0 = np.all(d.phi < 1e-6)
    todas_c0 = np.all(d.c < 1e-9)
    b1 = 0.69 if todas_phi0 else 0.31 if todas_c0 else 0.50
    return 1.0 + b1 * (r - 1.4 * r ** 2)


def analizar_metodo(d, metodo, f_mp="semiseno", F0=None):
    """Resultado de un método sobre unas dovelas: dict(F, lam, aviso, det)."""
    n = d.n
    out = dict(metodo=metodo, F=None, lam=None, aviso="", det=None)
    if F0 is None:
        F0 = max(fellenius(d), 0.3) if np.sum(d.W * np.sin(d.alpha)) > 0 else 1.0
    a0 = np.zeros(n + 1)
    try:
        if metodo == "Fellenius":
            F = fellenius(d)
            out["F"] = F
        elif metodo == "Bishop simplificado":
            F = F_momentos(a0, d, F0)
            out["F"] = F
        elif metodo in ("Janbu simplificado", "Janbu corregido"):
            F = F_fuerzas(a0, d, F0)
            if F is not None and metodo == "Janbu corregido":
                out["f0"] = _f0_janbu(d)
                F = F * out["f0"]
                Fs = F / out["f0"]
            else:
                Fs = F
            out["F"] = F
            out["_Fdet"] = Fs
        elif metodo in ("Lowe-Karafiath", "Cuerpo de Ing. 1", "Cuerpo de Ing. 2"):
            a = _angulos_interdovela(d, metodo)
            F = F_fuerzas(a, d, F0)
            out["F"] = F
            out["_a"] = a
        elif metodo in ("Spencer", "Morgenstern-Price"):
            fn = "constante" if metodo == "Spencer" else f_mp
            f = funcion_interdovela(fn, d.xint, d.x0, d.x1)
            r = resolver_gle(d, f, F0)
            if r is None:
                out["aviso"] = "no convergió"
                return out
            out["F"], out["lam"] = r
            out["_a"] = r[1] * f
        else:
            raise ValueError(metodo)
    except Exception as ex:                     # noqa
        out["aviso"] = f"error: {ex}"
        return out
    if out["F"] is None or not np.isfinite(out["F"]):
        out["F"] = None
        out["aviso"] = out["aviso"] or "no hay solución (revise la superficie)"
        return out
    # detalle (fuerzas por dovela) y verificaciones
    a = out.get("_a", a0)
    Fd = out.get("_Fdet", out["F"])
    if metodo == "Fellenius":
        ca, sa = np.cos(d.alpha), np.sin(d.alpha)
        Np = np.maximum(d.W * ca - d.ul - d.Qx * sa - d.Qy * ca, 0.0)
        out["det"] = dict(Np=Np, S=(d.c * d.l + Np * d.tphi) / out["F"])
    else:
        _, _, det = barrido(Fd, a, d, detalle=True)
        out["det"] = det
        if det is not None:
            Np = det["Np"]
            neg = -Np[Np < 0].sum()
            if neg > 0.02 * Np[Np > 0].sum():
                out["aviso"] += "Fuerza normal efectiva negativa en varias dovelas (superficie poco realista). "
            if metodo in ("Spencer", "Morgenstern-Price"):
                E = det["E"]
                if E.min() < -0.03 * max(np.abs(E).max(), 1e-9):
                    out["aviso"] += "Empuje interdovela con tracción (posible grieta de tracción en la corona). "
    return out


def analizar(perfil, sup, metodos=None, n=40, f_mp="semiseno"):
    """Analiza una superficie con los métodos pedidos. Devuelve (dovelas, {metodo: resultado})."""
    d = crear_dovelas(perfil, sup, n)
    if d is None:
        return None, {}
    metodos = metodos or METODOS
    res = {}
    for m in metodos:
        if m in SOLO_CIRCULAR and sup.tipo != "circulo":
            res[m] = dict(metodo=m, F=None, lam=None, aviso="solo para superficies circulares", det=None)
            continue
        res[m] = analizar_metodo(d, m, f_mp)
    return d, res
