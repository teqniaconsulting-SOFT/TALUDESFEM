"""
TaludesFEM - estabilidad de taludes por equilibrio límite (interfaz gráfica).

Métodos: Fellenius, Bishop, Janbu (simplificado y corregido), Lowe-Karafiath, Cuerpo de Ingenieros 1 y 2,
Spencer y Morgenstern-Price. Búsqueda de la superficie crítica circular y no circular.

Ejecutar:  python app_talud.py
Prueba sin ventana:  python app_talud.py --autotest carpeta [proyecto.tfem]
"""
from __future__ import annotations

import json
import os
import sys
import time
import traceback
import warnings

import numpy as np

warnings.filterwarnings("ignore")

import matplotlib
matplotlib.use("QtAgg")
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure
from PySide6 import QtCore, QtGui, QtWidgets

import ayuda_taludes as AYT
from ayuda_suelos import UNIDADES
from taludes_busqueda import buscar_circular, buscar_poligonal
import informe_taludes as INF
import taludes_anclajes as TA
import taludes_sismo as SIS
from dataclasses import asdict
import tempfile
from taludes_le import (Anclaje, Capa, Circulo, Perfil, Poligonal, METODOS, SOLO_CIRCULAR, analizar, _tramo_dentro,
                        crear_dovelas)

APP = "TaludesFEM"
VERSION = "0.4"
G = 9.80665
UNID_DEFECTO = "t/m², t/m³"
ANC_KEYS = ["xh", "yh", "inc", "Lf", "Lb", "T", "sh"]
KEYS = ["nombre", "fondo", "c", "phi", "gamma", "gamma_sat"]
TIPO = {"c": "p", "gamma": "g", "gamma_sat": "g"}
COLORES = ["#E8D5A9", "#C9B48A", "#A8C5A0", "#B9C7D9", "#D9B9C9", "#C2B8A3"]
PRECISION = {"Rápida (≈ 2 s)": dict(nx=14, ny=10, nR=10, n=25, nf=40),
             "Normal (≈ 5 s)": dict(nx=22, ny=16, nR=14, n=30, nf=50),
             "Fina (≈ 20 s)": dict(nx=32, ny=24, nR=20, n=40, nf=60)}
SUPERFICIES = ["Búsqueda circular automática", "Búsqueda no circular (optimizada)", "Círculo manual",
               "Poligonal manual"]
FMP = ["semiseno", "constante", "trapezoidal"]


def columnas(U):
    return ["Estrato", "Cota del fondo (m)", f"c' ({U['p']})", "φ' (°)", f"γ ({U['g']})", f"γsat ({U['g']})"]


def talud_simple(H, cot, Lc, Lp):
    return [[0.0, H], [Lc, H], [Lc + cot * H, 0.0], [Lc + cot * H + Lp, 0.0]]


PROYECTO_DEFECTO = {
    "unidades": UNID_DEFECTO,
    "H": 10.0, "cot": 2.0, "Lc": 20.0, "Lp": 25.0,
    "terreno": talud_simple(10.0, 2.0, 20.0, 25.0),
    "estratos": [
        {"nombre": "Arcilla limosa", "fondo": -4.0, "c": 1.5 * G, "phi": 22.0, "gamma": 1.80 * G, "gamma_sat": 1.95 * G},
        {"nombre": "Suelo residual denso", "fondo": None, "c": 3.0 * G, "phi": 30.0, "gamma": 1.90 * G, "gamma_sat": 2.05 * G},
    ],
    "agua_modo": "freatica", "agua": [[0.0, 6.0], [20.0, 5.0], [60.0, 0.0], [90.0, 0.0]], "ru": 0.0,
    "superficie": SUPERFICIES[0], "metodo": "Spencer", "precision": "Normal (≈ 5 s)", "fmp": "semiseno",
    "circ": [30.0, 30.0, 30.0], "poli": [[15.0, 10.0], [30.0, 3.0], [45.0, 0.0], [60.0, 0.0]],
    "fsreq": 1.5, "sismo": dict(SIS.SISMO_PROYECTO),
    "anc_usar": False, "anc": [], "anc_dis": dict(TA.DISENO_DEFECTO),
}


def perfil_de(p):
    g = np.array(p["terreno"], float)
    capas = [Capa(e["nombre"], e["c"], e["phi"], e["gamma"], e["gamma_sat"], e["fondo"]) for e in p["estratos"]]
    agua, ru = None, 0.0
    if p["agua_modo"] == "freatica":
        agua = np.array(p["agua"], float)
    elif p["agua_modo"] == "ru":
        ru = float(p["ru"])
    per = Perfil(g, capas, agua, ru)
    sc = p.get("sismo") or {}
    if sc.get("usar"):
        q = SIS.calcular(sc)
        per.kh, per.kv = q["kh"], q["kv"]
    if p.get("anc_usar") and p.get("anc"):
        per.anclajes = [Anclaje(**{k: float(a[k]) for k in ANC_KEYS}) for a in p["anc"]]
    return per


def _ref_de(p, res, sup):
    m = p["metodo"]
    if m not in res or res[m]["F"] is None or (sup.tipo == "poligonal" and m in SOLO_CIRCULAR):
        m = "Spencer"
    return m, res.get(m, {}).get("F")


def ejecutar(p, callback=None, cancelar=None):
    """Con sismo activo calcula la condición estática y la sísmica (cada una con su superficie crítica) y devuelve
    la sísmica con la estática en r['estatico']; sin sismo, un solo análisis."""
    sc = p.get("sismo") or {}
    if not sc.get("usar"):
        return _ejecutar_cond(p, callback, cancelar)
    cb1 = (lambda i, n: callback(i, 2 * n)) if callback else None
    cb2 = (lambda i, n: callback(n + i, 2 * n)) if callback else None
    r_e = _ejecutar_cond({**p, "sismo": {**sc, "usar": False}}, cb1, cancelar)
    r_s = _ejecutar_cond(p, cb2, cancelar)
    r_s["estatico"] = r_e
    r_s["t"] = r_s["t"] + r_e["t"]
    return r_s


def _ejecutar_cond(p, callback=None, cancelar=None):
    """Búsqueda (si aplica) y análisis con todos los métodos para una condición de carga."""
    t0 = time.time()
    per = perfil_de(p)
    pr = PRECISION[p["precision"]]
    tipo = p["superficie"]
    metodo = p["metodo"]
    out = dict(perfil=per, p=p, malla=None, F_circ=None, circ=None, F_poli=None, aviso="")
    if tipo.startswith("Búsqueda"):
        r = buscar_circular(per, metodo if metodo not in ("Fellenius",) else "Bishop simplificado",
                            nx=pr["nx"], ny=pr["ny"], nR=pr["nR"], n=pr["n"], n_final=pr["nf"],
                            callback=callback, cancelar=cancelar)
        if r is None:
            raise RuntimeError("No se encontró ninguna superficie circular válida. Revise la geometría del talud "
                               "(¿hay terreno suficiente a ambos lados?) y los parámetros.")
        out["malla"], out["circ"], out["F_circ"] = r["malla"], r["circulo"], r["F"]
        sup = r["circulo"]
        if tipo.startswith("Búsqueda no circular"):
            mnc = metodo if metodo not in SOLO_CIRCULAR else "Spencer"
            rp = buscar_poligonal(per, r["circulo"], mnc, n=max(pr["n"], 40), n_final=max(pr["nf"], 100), cancelar=cancelar)
            if rp is not None and rp["F"] is not None and rp["F"] < r["F"] - 1e-6:
                sup, out["F_poli"] = rp["superficie"], rp["F"]
            else:
                out["aviso"] = "La optimización no circular no mejoró el círculo crítico; se muestra el círculo."
    elif tipo == "Círculo manual":
        xc, yc, R = p["circ"]
        sup = Circulo(xc, yc, R)
    else:
        pts = np.array(p["poli"], float)
        sup = Poligonal(pts[:, 0], pts[:, 1])
    d, res = analizar(per, sup, n=max(pr["nf"], 100) if tipo.startswith("Búsqueda no") else pr["nf"], f_mp=p["fmp"])
    if d is None:
        raise RuntimeError("La superficie indicada no es válida (debe cortar el terreno en dos puntos y quedar "
                           "completamente bajo él).")
    out.update(d=d, res=res, sup=sup)
    if per.anclajes:
        dp = {**TA.DISENO_DEFECTO, **p.get("anc_dis", {})}
        out["dp"] = dp
        out["anc_filas"], out["anc_avisos"] = TA.resumen_anclajes(per, per.anclajes, dp, sup)
        # línea base sin anclajes (misma búsqueda, o la misma superficie si es manual)
        per0 = TA.con_anclajes(per, [])
        mref, _ = _ref_de(p, res, sup)
        try:
            if tipo.startswith("Búsqueda"):
                r0 = buscar_circular(per0, metodo if metodo not in ("Fellenius",) else "Bishop simplificado",
                                     nx=pr["nx"], ny=pr["ny"], nR=pr["nR"], n=pr["n"], n_final=pr["nf"], cancelar=cancelar)
                sup0 = r0["circulo"] if r0 is not None else None
            else:
                sup0 = sup
            if sup0 is not None:
                _, res0 = analizar(per0, sup0, [mref], n=pr["nf"], f_mp=p["fmp"])
                out["F_sin"], out["m_sin"], out["sup_sin"] = res0[mref]["F"], mref, sup0
        except Exception:
            pass
    out["t"] = time.time() - t0
    return out


def ejecutar_diseno(p, callback=None, cancelar=None):
    """Diseña los anclajes para el FS requerido (y, con sismo activo, también para el FS sísmico requerido; se toma
    el caso más exigente) y devuelve el análisis completo con ellos puestos."""
    t0 = time.time()
    p0 = {**p, "anc_usar": False, "anc": []}
    per = perfil_de(p0)                                     # con kh/kv si el sismo está activo
    sc = p.get("sismo") or {}
    sis = bool(sc.get("usar"))
    fs_sis = float(sc.get("fs_sis", SIS.FS_SISMICO))
    dp = {**TA.DISENO_DEFECTO, **p.get("anc_dis", {})}
    fsreq = p["fsreq"]
    cb = (lambda i, n, s_: callback(i, n + 8)) if callback else None
    per_e = TA.con_anclajes(per, [])
    per_e.kh = per_e.kv = 0.0
    dis_e = TA.disenar(per_e, dp, fsreq, cb, cancelar)
    dis_s = TA.disenar(per, dp, fs_sis, cb, cancelar) if sis else None
    casos = [d for d in (dis_e, dis_s) if d is not None]
    for d in casos:
        if not d["anclajes"] and not d["ok"]:               # sin solución para una de las condiciones
            r = ejecutar(p0, None, cancelar)
            r["diseno"] = dict(msg=d["msg"], ok=False, avisos=[], F0=d["F0"])
            return r
    cand = [d for d in casos if d["anclajes"]]
    if not cand:                                            # ya cumple sin anclajes
        r = ejecutar(p0, None, cancelar)
        r["diseno"] = dict(msg=casos[0]["msg"], ok=True, avisos=[], F0=casos[0]["F0"])
        return r
    dis = max(cand, key=lambda d: len(d["anclajes"]) * d["T"] / d["dp"]["sh"])
    anc = dis["anclajes"]
    dp2 = dis["dp"]
    sup_tipo = p["superficie"] if p["superficie"].startswith("Búsqueda") else SUPERFICIES[0]
    r, F, m, F_e = None, None, "", None
    ok = False
    for k in range(8):
        p2 = {**p, "superficie": sup_tipo, "anc_usar": True, "anc_dis": dp2, "anc": [asdict(a) for a in anc]}
        if callback:
            callback(60 + k, 68)
        r = ejecutar(p2, None, cancelar)
        m, F = _ref_de(p2, r["res"], r["sup"])
        F_e = None
        if sis and r.get("estatico"):
            F_e = _ref_de(p2, r["estatico"]["res"], r["estatico"]["sup"])[1]
        ok_s = F is not None and F >= (fs_sis if sis else fsreq) - 1e-9
        ok_e = (not sis) or (F_e is not None and F_e >= fsreq - 1e-9)
        ok = ok_s and ok_e
        if ok:
            break
        T = anc[0].T * 1.04
        anc = TA.armar(per, [(a.xh, a.yh) for a in anc], T, dp2, [a.Lf for a in anc])
    filas, avisos = TA.resumen_anclajes(per, anc, dp2, r["sup"])
    r["diseno"] = dict(msg=dis["msg"], ok=ok, avisos=avisos, F0=dis["F0"], F=F, m=m, T=anc[0].T, n=len(anc),
                       dens=dis.get("dens"), fsreq=fsreq, fs_sis=fs_sis if sis else None, F_e=F_e)
    r["t"] = time.time() - t0
    return r


class Worker(QtCore.QObject):
    progreso = QtCore.Signal(int, int)
    terminado = QtCore.Signal(object)
    error = QtCore.Signal(str)

    def __init__(self, p, modo="calc"):
        super().__init__()
        self.p = p
        self.modo = modo
        self._c = False

    def cancelar(self):
        self._c = True

    @QtCore.Slot()
    def run(self):
        try:
            fn = ejecutar_diseno if self.modo == "diseno" else ejecutar
            r = fn(self.p, lambda i, n: self.progreso.emit(i, n), lambda: self._c)
            r["cancelado"] = self._c
            self.terminado.emit(r)
        except Exception as ex:
            self.error.emit(str(ex) if isinstance(ex, RuntimeError) else traceback.format_exc())


class Lienzo(FigureCanvasQTAgg):
    def __init__(self):
        self.fig = Figure(figsize=(6, 4), constrained_layout=True)
        super().__init__(self.fig)


class Ventana(QtWidgets.QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(f"{APP} {VERSION} — estabilidad de taludes")
        self.resize(1400, 860)
        self.r = None
        self.ruta = None
        self.hilo = None
        self._u_tabla = UNID_DEFECTO
        self._etiquetas = []
        self._construir()
        self.cargar(PROYECTO_DEFECTO)
        self.vista_previa()

    # ----------------------------------------------------------------------------- interfaz
    @property
    def U(self):
        return UNIDADES[self.unid.currentText()]

    def _lbl(self, texto, clave):
        l = QtWidgets.QLabel(texto + "  ⓘ")
        l.setToolTip(AYT.tooltip(clave, UNIDADES[UNID_DEFECTO]))
        l._clave = clave
        self._etiquetas.append(l)
        return l

    def _num(self, lo, hi, dec, step):
        w = QtWidgets.QDoubleSpinBox()
        w.setRange(lo, hi)
        w.setDecimals(dec)
        w.setSingleStep(step)
        return w

    def _tabla_pts(self, filas=0, alto=110):
        t = QtWidgets.QTableWidget(filas, 2)
        t.setHorizontalHeaderLabels(["x (m)", "y (m)"])
        t.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.Stretch)
        t.setMinimumHeight(alto)
        t.setMaximumHeight(alto + 60)
        t.itemChanged.connect(lambda *_: self.vista_previa())
        return t

    def _botones_pts(self, tabla):
        hb = QtWidgets.QHBoxLayout()
        a, b = QtWidgets.QPushButton("+ punto"), QtWidgets.QPushButton("− punto")
        a.clicked.connect(lambda: self._add_pt(tabla))
        b.clicked.connect(lambda: self._del_pt(tabla))
        hb.addWidget(a)
        hb.addWidget(b)
        hb.addStretch()
        return hb

    def _add_pt(self, t):
        r = t.rowCount()
        x, y = (0.0, 0.0)
        if r > 0:
            x, y = float(t.item(r - 1, 0).text()) + 5.0, float(t.item(r - 1, 1).text())
        t.blockSignals(True)
        t.insertRow(r)
        t.setItem(r, 0, QtWidgets.QTableWidgetItem(f"{x:g}"))
        t.setItem(r, 1, QtWidgets.QTableWidgetItem(f"{y:g}"))
        t.blockSignals(False)
        self.vista_previa()

    def _del_pt(self, t):
        if t.rowCount() > 2:
            t.removeRow(t.rowCount() - 1)
            self.vista_previa()

    def _llenar_pts(self, t, pts):
        t.blockSignals(True)
        t.setRowCount(0)
        for r, (x, y) in enumerate(pts):
            t.insertRow(r)
            t.setItem(r, 0, QtWidgets.QTableWidgetItem(f"{x:g}"))
            t.setItem(r, 1, QtWidgets.QTableWidgetItem(f"{y:g}"))
        t.blockSignals(False)

    def _leer_pts(self, t):
        return [[float(t.item(r, 0).text().replace(",", ".")), float(t.item(r, 1).text().replace(",", "."))]
                for r in range(t.rowCount())]

    def _construir(self):
        central = QtWidgets.QSplitter()
        self.setCentralWidget(central)
        izq = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(izq)

        g0 = QtWidgets.QGroupBox("Unidades")
        f0 = QtWidgets.QFormLayout(g0)
        self.unid = QtWidgets.QComboBox()
        self.unid.addItems(list(UNIDADES))
        f0.addRow(self._lbl("Presiones y pesos unitarios", "unid"), self.unid)
        lay.addWidget(g0)

        g1 = QtWidgets.QGroupBox("Geometría del talud")
        v1 = QtWidgets.QVBoxLayout(g1)
        f1 = QtWidgets.QFormLayout()
        self.H = self._num(1, 200, 1, 1)
        self.cot = self._num(0.1, 20, 2, 0.25)
        self.Lc = self._num(1, 500, 1, 5)
        self.Lp = self._num(1, 500, 1, 5)
        f1.addRow(self._lbl("Altura H (m)", "H"), self.H)
        f1.addRow(self._lbl("Inclinación (H : 1V)", "cot"), self.cot)
        f1.addRow(self._lbl("Largo de corona (m)", "Lc"), self.Lc)
        f1.addRow(self._lbl("Largo de pie (m)", "Lc"), self.Lp)
        v1.addLayout(f1)
        b_gen = QtWidgets.QPushButton("Generar talud simple →  tabla de puntos")
        b_gen.clicked.connect(self.generar_talud)
        v1.addWidget(b_gen)
        v1.addWidget(self._lbl("Puntos del terreno (de izquierda a derecha; pueden añadirse bermas)", "pts"))
        self.t_terreno = self._tabla_pts(4, 150)
        v1.addWidget(self.t_terreno)
        v1.addLayout(self._botones_pts(self.t_terreno))
        lay.addWidget(g1)

        g2 = QtWidgets.QGroupBox("Estratos (de arriba hacia abajo; el último es semi-infinito)")
        v2 = QtWidgets.QVBoxLayout(g2)
        self.tabla = QtWidgets.QTableWidget(0, len(KEYS))
        self.tabla.setHorizontalHeaderLabels(columnas(UNIDADES[UNID_DEFECTO]))
        self.tabla.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
        self.tabla.setMinimumHeight(140)
        self.tabla.itemChanged.connect(lambda *_: self.vista_previa())
        v2.addWidget(self.tabla)
        hb = QtWidgets.QHBoxLayout()
        a, b = QtWidgets.QPushButton("+ Estrato"), QtWidgets.QPushButton("− Estrato")
        a.clicked.connect(self.agregar_estrato)
        b.clicked.connect(self.quitar_estrato)
        hb.addWidget(a)
        hb.addWidget(b)
        hb.addStretch()
        v2.addLayout(hb)
        lay.addWidget(g2)

        g3 = QtWidgets.QGroupBox("Agua")
        v3 = QtWidgets.QVBoxLayout(g3)
        f3 = QtWidgets.QFormLayout()
        self.agua_modo = QtWidgets.QComboBox()
        self.agua_modo.addItems(["Sin agua", "Superficie freática", "Coeficiente ru"])
        self.ru = self._num(0, 0.9, 2, 0.05)
        f3.addRow(self._lbl("Presión de poros", "agua"), self.agua_modo)
        f3.addRow(self._lbl("ru", "ru"), self.ru)
        v3.addLayout(f3)
        self.t_agua = self._tabla_pts(3, 95)
        v3.addWidget(self.t_agua)
        self.bots_agua = self._botones_pts(self.t_agua)
        v3.addLayout(self.bots_agua)
        lay.addWidget(g3)

        g4 = QtWidgets.QGroupBox("Superficie de falla y búsqueda")
        v4 = QtWidgets.QVBoxLayout(g4)
        f4 = QtWidgets.QFormLayout()
        self.sup = QtWidgets.QComboBox()
        self.sup.addItems(SUPERFICIES)
        self.metodo = QtWidgets.QComboBox()
        self.metodo.addItems(METODOS)
        self.prec = QtWidgets.QComboBox()
        self.prec.addItems(list(PRECISION))
        f4.addRow(self._lbl("Tipo de superficie", "sup"), self.sup)
        f4.addRow(self._lbl("Método de la búsqueda", "metodo"), self.metodo)
        f4.addRow(self._lbl("Precisión de la búsqueda", "busq"), self.prec)
        v4.addLayout(f4)
        self.w_circ = QtWidgets.QWidget()
        fc = QtWidgets.QFormLayout(self.w_circ)
        self.xc, self.yc, self.Rc = self._num(-1e4, 1e4, 2, 1), self._num(-1e4, 1e4, 2, 1), self._num(0.1, 1e4, 2, 1)
        fc.addRow("Centro x (m)", self.xc)
        fc.addRow("Centro y (m)", self.yc)
        fc.addRow("Radio R (m)", self.Rc)
        v4.addWidget(self.w_circ)
        self.w_poli = QtWidgets.QWidget()
        vp = QtWidgets.QVBoxLayout(self.w_poli)
        vp.setContentsMargins(0, 0, 0, 0)
        vp.addWidget(QtWidgets.QLabel("Puntos de la superficie (extremos sobre o fuera del terreno):"))
        self.t_poli = self._tabla_pts(4, 100)
        vp.addWidget(self.t_poli)
        vp.addLayout(self._botones_pts(self.t_poli))
        v4.addWidget(self.w_poli)
        lay.addWidget(g4)

        g7 = QtWidgets.QGroupBox("Sismo pseudo-estático según AGIES (opcional)")
        v7 = QtWidgets.QVBoxLayout(g7)
        self.s_usar = QtWidgets.QCheckBox("Incluir análisis sísmico (calcula la condición estática y la sísmica)")
        self.s_usar.setToolTip(AYT.tooltip("sis_usar", UNIDADES[UNID_DEFECTO]))
        v7.addWidget(self.s_usar)
        f7 = QtWidgets.QFormLayout()
        self.s_modo = QtWidgets.QComboBox()
        self.s_modo.addItems(SIS.MODOS)
        self.s_cat = QtWidgets.QComboBox()
        self.s_cat.addItems(["— (elegir sismo abajo)", "II → sismo ordinario", "III → sismo severo", "IV → sismo extremo"])
        self.s_sismo = QtWidgets.QComboBox()
        self.s_sismo.addItems(list(SIS.KD))
        self.s_Scr = self._num(0.0, 5.0, 3, 0.05)
        self.s_Fa = self._num(0.3, 3.0, 2, 0.05)
        self.s_Na = self._num(0.3, 3.0, 2, 0.05)
        self.s_AMS = self._num(0.0, 2.0, 3, 0.05)
        self.s_fkh = self._num(0.0, 1.5, 2, 0.05)
        self.s_kh = self._num(0.0, 1.0, 3, 0.01)
        self.s_kv = self._num(-1.0, 1.0, 2, 0.1)
        self.s_fs = self._num(1.0, 2.0, 2, 0.05)
        for etq, clave, w in (("Cómo definir el sismo", "sis_modo", self.s_modo),
                              ("Categoría de obra (NSE 2, 10.3.2)", "sis_cat", self.s_cat),
                              ("Sismo de diseño (Kd)", "sis_sismo", self.s_sismo),
                              ("Scr del sitio (g)", "sis_Scr", self.s_Scr),
                              ("Fa (sitio)", "sis_Fa", self.s_Fa),
                              ("Na (cercanía a fallas)", "sis_Na", self.s_Na),
                              ("AMSd (g)", "sis_AMS", self.s_AMS),
                              ("f: kh = f·AMSd", "sis_fkh", self.s_fkh),
                              ("kh", "sis_kh", self.s_kh),
                              ("kv / kh (+ hacia arriba)", "sis_kv", self.s_kv),
                              ("FS sísmico requerido", "sis_fs", self.s_fs)):
            f7.addRow(self._lbl(etq, clave), w)
        v7.addLayout(f7)
        self.s_txt = QtWidgets.QLabel("")
        self.s_txt.setWordWrap(True)
        self.s_txt.setStyleSheet("color:#1f4e79;")
        v7.addWidget(self.s_txt)
        lay.addWidget(g7)

        g6 = QtWidgets.QGroupBox("Anclajes pretensados (opcional)")
        v6 = QtWidgets.QVBoxLayout(g6)
        self.anc_usar = QtWidgets.QCheckBox("Incluir los anclajes de la tabla en el análisis")
        self.anc_usar.setToolTip(AYT.tooltip("anc_usar", UNIDADES[UNID_DEFECTO]))
        v6.addWidget(self.anc_usar)
        f6 = QtWidgets.QFormLayout()
        d0 = TA.DISENO_DEFECTO
        self.a_inc = self._num(0, 60, 1, 1)
        self.a_sv = self._num(0.5, 20, 2, 0.5)
        self.a_dc = self._num(0, 50, 2, 0.5)
        self.a_dp = self._num(0, 50, 2, 0.5)
        self.a_sh = self._num(0.5, 20, 2, 0.5)
        self.a_D = self._num(50, 600, 0, 10)
        self.a_qs = self._num(0.01, 1e5, 2, 10)
        self.a_FSb = self._num(1.0, 5.0, 2, 0.1)
        self.a_acero = QtWidgets.QComboBox()
        self.a_acero.addItems(TA.ACEROS)
        self.a_margen = self._num(0, 20, 2, 0.5)
        self.a_bloq = self._num(0.3, 1.3, 2, 0.05)
        for etq, clave, w in (("Inclinación bajo la horizontal (°)", "anc_inc", self.a_inc),
                              ("Separación vertical entre filas (m)", "anc_sv", self.a_sv),
                              ("Primera fila bajo la corona (m)", "anc_dcresta", self.a_dc),
                              ("Última fila sobre el pie (m)", "anc_dpie", self.a_dp),
                              ("Separación horizontal (m)", "anc_sh", self.a_sh),
                              ("Diámetro de perforación (mm)", "anc_D", self.a_D),
                              ("Adherencia última lechada–suelo qs", "anc_qs", self.a_qs),
                              ("FS de adherencia", "anc_FSb", self.a_FSb),
                              ("Tipo de acero", "anc_acero", self.a_acero),
                              ("Margen del bulbo tras la superficie (m)", "anc_margen", self.a_margen),
                              ("Tensado (bloqueo) / carga de diseño", "anc_bloqueo", self.a_bloq)):
            f6.addRow(self._lbl(etq, clave), w)
        v6.addLayout(f6)
        self.b_dis = QtWidgets.QPushButton("⚓  Diseñar anclajes para el FS requerido")
        self.b_dis.setStyleSheet("font-weight:bold; padding:6px;")
        self.b_dis.clicked.connect(self.disenar_anclajes)
        v6.addWidget(self.b_dis)
        v6.addWidget(QtWidgets.QLabel("Anclajes (editables; el diseño automático rellena esta tabla):"))
        self.t_anc = QtWidgets.QTableWidget(0, len(ANC_KEYS))
        self.t_anc.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.Stretch)
        self.t_anc.setMinimumHeight(150)
        self.t_anc.itemChanged.connect(lambda *_: self.vista_previa())
        v6.addWidget(self.t_anc)
        hb6 = QtWidgets.QHBoxLayout()
        ba, bb_, bc = (QtWidgets.QPushButton("+ anclaje"), QtWidgets.QPushButton("− anclaje"),
                       QtWidgets.QPushButton("Borrar todos"))
        ba.clicked.connect(self.agregar_anclaje)
        bb_.clicked.connect(self.quitar_anclaje)
        bc.clicked.connect(lambda: (self._llenar_anc([]), self.vista_previa()))
        for b_ in (ba, bb_, bc):
            hb6.addWidget(b_)
        hb6.addStretch()
        v6.addLayout(hb6)
        lay.addWidget(g6)

        g5 = QtWidgets.QGroupBox("Cálculo")
        f5 = QtWidgets.QFormLayout(g5)
        self.fmp = QtWidgets.QComboBox()
        self.fmp.addItems(FMP)
        self.fsreq = self._num(1.0, 3.0, 2, 0.1)
        f5.addRow(self._lbl("Función de interdovela (M-P)", "fint"), self.fmp)
        f5.addRow(self._lbl("Factor de seguridad requerido", "fsreq"), self.fsreq)
        lay.addWidget(g5)

        hb2 = QtWidgets.QHBoxLayout()
        self.b_calc = QtWidgets.QPushButton("▶  Calcular")
        self.b_calc.setStyleSheet("font-weight:bold; padding:8px;")
        self.b_cancel = QtWidgets.QPushButton("Cancelar")
        self.b_cancel.setEnabled(False)
        self.b_calc.clicked.connect(self.calcular)
        self.b_cancel.clicked.connect(self.cancelar)
        hb2.addWidget(self.b_calc)
        hb2.addWidget(self.b_cancel)
        lay.addLayout(hb2)
        self.barra = QtWidgets.QProgressBar()
        lay.addWidget(self.barra)
        lay.addStretch()
        sc = QtWidgets.QScrollArea()
        sc.setWidget(izq)
        sc.setWidgetResizable(True)
        sc.setMinimumWidth(500)
        central.addWidget(sc)

        self.tabs = QtWidgets.QTabWidget()
        self.c_geo, self.c_res, self.c_met, self.c_malla = Lienzo(), Lienzo(), Lienzo(), Lienzo()
        for c, nombre in ((self.c_geo, "Geometría"), (self.c_res, "Superficie crítica"),
                          (self.c_met, "Comparación de métodos"), (self.c_malla, "Malla de búsqueda")):
            w = QtWidgets.QWidget()
            v = QtWidgets.QVBoxLayout(w)
            v.addWidget(NavigationToolbar2QT(c, w))
            v.addWidget(c)
            self.tabs.addTab(w, nombre)
        w = QtWidgets.QWidget()
        v = QtWidgets.QVBoxLayout(w)
        hh = QtWidgets.QHBoxLayout()
        hh.addWidget(QtWidgets.QLabel("Método:"))
        self.cb_dov = QtWidgets.QComboBox()
        self.cb_dov.currentIndexChanged.connect(self.llenar_dovelas)
        hh.addWidget(self.cb_dov)
        hh.addStretch()
        v.addLayout(hh)
        self.t_dov = QtWidgets.QTableWidget()
        self.t_dov.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        v.addWidget(self.t_dov)
        self.tabs.addTab(w, "Dovelas")
        w = QtWidgets.QWidget()
        v = QtWidgets.QVBoxLayout(w)
        self.t_ares = QtWidgets.QTableWidget()
        self.t_ares.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        v.addWidget(self.t_ares, 3)
        self.txt_anc = QtWidgets.QTextEdit()
        self.txt_anc.setReadOnly(True)
        v.addWidget(self.txt_anc, 2)
        self.tabs.addTab(w, "Anclajes")
        self.resumen = QtWidgets.QTextEdit()
        self.resumen.setReadOnly(True)
        self.resumen.setFont(QtGui.QFont("Consolas", 10))
        self.tabs.addTab(self.resumen, "Resumen")
        self.info = QtWidgets.QTextBrowser()
        self.tabs.addTab(self.info, "Info: parámetros y métodos")
        central.addWidget(self.tabs)
        central.setStretchFactor(1, 1)

        mb = self.menuBar()
        ma = mb.addMenu("&Archivo")
        for txt, fn, sc_ in (("Nuevo", self.nuevo, "Ctrl+N"), ("Abrir proyecto…", self.abrir, "Ctrl+O"),
                             ("Guardar proyecto…", self.guardar, "Ctrl+S"),
                             ("Exportar resultados…", self.exportar, "Ctrl+E"),
                             ("Exportar datos a Excel…", self.exportar_excel, "Ctrl+X"),
                             ("Informe en PDF…", lambda: self.informe("pdf"), "Ctrl+P"),
                             ("Informe en Word…", lambda: self.informe("docx"), "Ctrl+W"), (None, None, None),
                             ("Salir", self.close, "Ctrl+Q")):
            if txt is None:
                ma.addSeparator()
                continue
            a_ = ma.addAction(txt)
            a_.triggered.connect(fn)
            a_.setShortcut(sc_)
        mh = mb.addMenu("A&yuda")
        mh.addAction("Alcance y limitaciones").triggered.connect(self.limitaciones)
        mh.addAction("Acerca de").triggered.connect(lambda: QtWidgets.QMessageBox.about(
            self, APP, f"{APP} {VERSION}\nEstabilidad de taludes por equilibrio límite (9 métodos).\n"
                       "numpy + scipy + PySide6 + matplotlib."))
        self.statusBar().showMessage("Listo")
        self.unid.currentIndexChanged.connect(self.cambiar_unidades)
        self.sup.currentIndexChanged.connect(self._visibilidad)
        self.agua_modo.currentIndexChanged.connect(self._visibilidad)
        for w_ in (self.xc, self.yc, self.Rc, self.ru):
            w_.valueChanged.connect(self.vista_previa)
        self.fsreq.valueChanged.connect(self._reevaluar)
        self.s_fs.valueChanged.connect(self._reevaluar)
        self.anc_usar.toggled.connect(self.vista_previa)
        self.s_usar.toggled.connect(self._visibilidad)
        self.s_modo.currentIndexChanged.connect(self._visibilidad)
        self.s_cat.currentIndexChanged.connect(self._categoria_sismo)
        for w_ in (self.s_sismo,):
            w_.currentIndexChanged.connect(self._visibilidad)
        for w_ in (self.s_Scr, self.s_Fa, self.s_Na, self.s_AMS, self.s_fkh, self.s_kh, self.s_kv):
            w_.valueChanged.connect(self._visibilidad)

    def _visibilidad(self, *_):
        s = self.sup.currentText()
        self.w_circ.setVisible(s == "Círculo manual")
        self.w_poli.setVisible(s == "Poligonal manual")
        self.metodo.setEnabled(s.startswith("Búsqueda"))
        self.prec.setEnabled(s.startswith("Búsqueda"))
        m = self.agua_modo.currentIndex()
        self.t_agua.setVisible(m == 1)
        self.ru.setEnabled(m == 2)
        on = self.s_usar.isChecked()
        modo = self.s_modo.currentIndex()
        for w_, act in ((self.s_modo, True), (self.s_cat, modo == 0), (self.s_sismo, modo == 0),
                        (self.s_Scr, modo == 0), (self.s_Fa, modo == 0), (self.s_Na, modo == 0),
                        (self.s_AMS, modo == 1), (self.s_fkh, modo in (0, 1)), (self.s_kh, modo == 2),
                        (self.s_kv, True), (self.s_fs, True)):
            w_.setEnabled(on and act)
        try:
            q = SIS.calcular(self._leer_sismo())
            self.s_txt.setText((q["texto"] + f";  kv = {q['kv']:.3f}") if on else "")
        except Exception:
            self.s_txt.setText("")
        self.vista_previa()

    # ------------------------------------------------------------------------ unidades y tabla
    def _fp(self, k):
        t = TIPO.get(k)
        U = UNIDADES[self._u_tabla]
        return U["fp"] if t == "p" else U["fg"] if t == "g" else 1.0

    def _refrescar_ayuda(self):
        U = self.U
        for l in self._etiquetas:
            l.setToolTip(AYT.tooltip(l._clave, U))
        self.tabla.setHorizontalHeaderLabels(columnas(U))
        tips = {"fondo": "fondo", "c": "cohesion", "phi": "phi", "gamma": "gamma", "gamma_sat": "gamma_sat"}
        for j, k in enumerate(KEYS):
            it = self.tabla.horizontalHeaderItem(j)
            if it is not None and k in tips:
                it.setToolTip(AYT.tooltip(tips[k], U))
        self.info.setHtml(AYT.html_info(U))

    def cambiar_unidades(self, *_):
        try:
            pl = self.leer()
            est, anc, dis = pl["estratos"], pl["anc"], pl["anc_dis"]
        except Exception:
            est, anc, dis = None, None, None
        self._u_tabla = self.unid.currentText()
        if est is not None:
            self._llenar_tabla(est)
            self._llenar_anc(anc)
            self._poner_dis(dis)
        self._refrescar_ayuda()
        if self.r is not None:
            self._redibujar()

    def _poner_celda(self, r, j, v):
        k = KEYS[j]
        if k == "nombre":
            it = QtWidgets.QTableWidgetItem(str(v))
        else:
            txt = "∞" if v is None else f"{v * self._fp(k):.4g}"
            if "e" in txt:
                txt = f"{v * self._fp(k):.0f}"
            it = QtWidgets.QTableWidgetItem(txt)
            it.setData(QtCore.Qt.UserRole, v)
            it.setData(QtCore.Qt.UserRole + 1, txt)
        self.tabla.setItem(r, j, it)

    def _leer_celda(self, r, j):
        k = KEYS[j]
        it = self.tabla.item(r, j)
        if k == "nombre":
            return it.text()
        t = it.text().strip().replace(",", ".")
        if t in ("∞", ""):
            return None
        if it.data(QtCore.Qt.UserRole + 1) == it.text() and it.data(QtCore.Qt.UserRole) is not None:
            return float(it.data(QtCore.Qt.UserRole))
        return float(t) / self._fp(k)

    def _llenar_tabla(self, estratos):
        self.tabla.blockSignals(True)
        self.tabla.setRowCount(0)
        for r, e in enumerate(estratos):
            self.tabla.insertRow(r)
            for j, k in enumerate(KEYS):
                self._poner_celda(r, j, e.get(k))
        self.tabla.blockSignals(False)
        self._marcar_ultimo()

    def _marcar_ultimo(self):
        self.tabla.blockSignals(True)
        n = self.tabla.rowCount()
        for r in range(n):
            it = self.tabla.item(r, 1)
            if r == n - 1:
                it.setText("∞")
                it.setData(QtCore.Qt.UserRole, None)
                it.setFlags(it.flags() & ~QtCore.Qt.ItemIsEditable)
            else:
                it.setFlags(it.flags() | QtCore.Qt.ItemIsEditable)
        self.tabla.blockSignals(False)

    def agregar_estrato(self, *_):
        r = self.tabla.rowCount()
        ult = None
        if r > 0:
            ult = self._leer_celda(r - 1, 1)
        base = self._pie_y() - 4.0 * r
        d = {"nombre": f"Estrato {r + 1}", "fondo": None, "c": 2.0 * G, "phi": 28.0, "gamma": 1.85 * G,
             "gamma_sat": 2.0 * G}
        self.tabla.blockSignals(True)
        if r > 0:
            it = self.tabla.item(r - 1, 1)
            v = base
            it.setText(f"{v:.4g}")
            it.setData(QtCore.Qt.UserRole, v)
            it.setData(QtCore.Qt.UserRole + 1, it.text())
        self.tabla.insertRow(r)
        for j, k in enumerate(KEYS):
            self._poner_celda(r, j, d.get(k))
        self.tabla.blockSignals(False)
        self._marcar_ultimo()
        self.vista_previa()

    def quitar_estrato(self, *_):
        if self.tabla.rowCount() > 1:
            self.tabla.removeRow(self.tabla.rowCount() - 1)
            self._marcar_ultimo()
            self.vista_previa()

    def _pie_y(self):
        try:
            return min(p[1] for p in self._leer_pts(self.t_terreno))
        except Exception:
            return 0.0

    def generar_talud(self):
        pts = talud_simple(self.H.value(), self.cot.value(), self.Lc.value(), self.Lp.value())
        self._llenar_pts(self.t_terreno, pts)
        self.vista_previa()

    # ------------------------------------------------------------------------------------ anclajes
    def _uf(self, U=None):
        return (U or UNIDADES[self._u_tabla])["f"].split("/")[0]

    def _cols_anc(self, U):
        return ["x cabeza (m)", "Cota cabeza (m)", "Incl. (°)", "L libre (m)", "L bulbo (m)",
                f"Td ({self._uf(U)})", "Sep. horiz. (m)"]

    def _poner_celda_anc(self, r, j, v):
        k = ANC_KEYS[j]
        fac = UNIDADES[self._u_tabla]["ff"] if k == "T" else 1.0
        txt = f"{v * fac:.4g}"
        if "e" in txt:
            txt = f"{v * fac:.0f}"
        it = QtWidgets.QTableWidgetItem(txt)
        it.setData(QtCore.Qt.UserRole, float(v))
        it.setData(QtCore.Qt.UserRole + 1, txt)
        self.t_anc.setItem(r, j, it)

    def _llenar_anc(self, lista):
        t = self.t_anc
        t.blockSignals(True)
        t.setRowCount(0)
        for r, a in enumerate(lista):
            t.insertRow(r)
            for j, k in enumerate(ANC_KEYS):
                self._poner_celda_anc(r, j, a[k])
        t.setHorizontalHeaderLabels(self._cols_anc(UNIDADES[self._u_tabla]))
        t.blockSignals(False)

    def _leer_anc(self):
        out = []
        t = self.t_anc
        for r in range(t.rowCount()):
            a = {}
            for j, k in enumerate(ANC_KEYS):
                it = t.item(r, j)
                txt = it.text().strip().replace(",", ".")
                if it.data(QtCore.Qt.UserRole + 1) == it.text() and it.data(QtCore.Qt.UserRole) is not None:
                    a[k] = float(it.data(QtCore.Qt.UserRole))
                else:
                    a[k] = float(txt) / (UNIDADES[self._u_tabla]["ff"] if k == "T" else 1.0)
            out.append(a)
        return out

    def agregar_anclaje(self):
        try:
            p = self.leer()
        except Exception:
            return
        per = perfil_de({**p, "anc_usar": False})
        dp = p["anc_dis"]
        cab = TA.cabezas(per, dp)
        x, y = cab[len(p["anc"]) % len(cab)] if cab else (0.0, 0.0)
        ult = p["anc"][-1] if p["anc"] else None
        a = dict(xh=x, yh=y, inc=dp["inc"], Lf=ult["Lf"] if ult else 8.0, Lb=ult["Lb"] if ult else 6.0,
                 T=ult["T"] if ult else 200.0, sh=dp["sh"])
        self._llenar_anc(p["anc"] + [a])
        self.vista_previa()

    def quitar_anclaje(self):
        if self.t_anc.rowCount() > 0:
            self.t_anc.removeRow(self.t_anc.rowCount() - 1)
            self.vista_previa()

    def _leer_dis(self):
        return dict(inc=self.a_inc.value(), sv=self.a_sv.value(), d_cresta=self.a_dc.value(), d_pie=self.a_dp.value(),
                    sh=self.a_sh.value(), D=self.a_D.value() / 1000.0,
                    qs=self.a_qs.value() / UNIDADES[self._u_tabla]["fp"], FSb=self.a_FSb.value(),
                    acero=self.a_acero.currentText(), margen=self.a_margen.value(), bloqueo=self.a_bloq.value(),
                    Lb_min=TA.DISENO_DEFECTO["Lb_min"], Lb_max=TA.DISENO_DEFECTO["Lb_max"])

    def _poner_dis(self, d):
        d = {**TA.DISENO_DEFECTO, **d}
        fp = UNIDADES[self._u_tabla]["fp"]
        for w, v in ((self.a_inc, d["inc"]), (self.a_sv, d["sv"]), (self.a_dc, d["d_cresta"]), (self.a_dp, d["d_pie"]),
                     (self.a_sh, d["sh"]), (self.a_D, d["D"] * 1000.0), (self.a_qs, d["qs"] * fp),
                     (self.a_FSb, d["FSb"]), (self.a_margen, d["margen"]), (self.a_bloq, d["bloqueo"])):
            w.blockSignals(True)
            w.setValue(v)
            w.blockSignals(False)
        self.a_acero.setCurrentText(d["acero"])

    def _leer_sismo(self):
        return dict(usar=self.s_usar.isChecked(), modo=self.s_modo.currentText(), sismo=self.s_sismo.currentText(),
                    Scr=self.s_Scr.value(), Fa=self.s_Fa.value(), Na=self.s_Na.value(), AMS=self.s_AMS.value(),
                    fkh=self.s_fkh.value(), kh=self.s_kh.value(), kv_rel=self.s_kv.value(), fs_sis=self.s_fs.value())

    def _poner_sismo(self, d):
        d = {**SIS.SISMO_PROYECTO, **(d or {})}
        ws = (self.s_usar, self.s_modo, self.s_sismo, self.s_cat, self.s_Scr, self.s_Fa, self.s_Na, self.s_AMS,
              self.s_fkh, self.s_kh, self.s_kv, self.s_fs)
        for w in ws:
            w.blockSignals(True)
        self.s_usar.setChecked(bool(d["usar"]))
        self.s_modo.setCurrentText(d["modo"])
        self.s_sismo.setCurrentText(d["sismo"])
        self.s_cat.setCurrentIndex(0)
        for w, k in ((self.s_Scr, "Scr"), (self.s_Fa, "Fa"), (self.s_Na, "Na"), (self.s_AMS, "AMS"),
                     (self.s_fkh, "fkh"), (self.s_kh, "kh"), (self.s_kv, "kv_rel"), (self.s_fs, "fs_sis")):
            w.setValue(float(d[k]))
        for w in ws:
            w.blockSignals(False)

    def _categoria_sismo(self, i):
        if i <= 0:
            return
        self.s_sismo.setCurrentText(SIS.CATEGORIA_SISMO[["II", "III", "IV"][i - 1]])

    def disenar_anclajes(self):
        self.calcular(modo="diseno")

    # --------------------------------------------------------------------------- lectura/escritura
    def leer(self):
        est = []
        n = self.tabla.rowCount()
        for r in range(n):
            d = {k: self._leer_celda(r, j) for j, k in enumerate(KEYS)}
            if r == n - 1:
                d["fondo"] = None
            elif d["fondo"] is None:
                raise ValueError(f"Estrato {r + 1}: falta la cota del fondo")
            for k in ("c", "phi", "gamma", "gamma_sat"):
                if d[k] is None:
                    raise ValueError(f"Estrato {r + 1}: falta {k}")
            est.append(d)
        modo = ["ninguna", "freatica", "ru"][self.agua_modo.currentIndex()]
        return {"unidades": self.unid.currentText(), "H": self.H.value(), "cot": self.cot.value(),
                "Lc": self.Lc.value(), "Lp": self.Lp.value(), "terreno": self._leer_pts(self.t_terreno),
                "estratos": est, "agua_modo": modo, "agua": self._leer_pts(self.t_agua), "ru": self.ru.value(),
                "superficie": self.sup.currentText(), "metodo": self.metodo.currentText(),
                "precision": self.prec.currentText(), "fmp": self.fmp.currentText(),
                "circ": [self.xc.value(), self.yc.value(), self.Rc.value()], "poli": self._leer_pts(self.t_poli),
                "fsreq": self.fsreq.value(), "sismo": self._leer_sismo(),
                "anc_usar": self.anc_usar.isChecked(), "anc": self._leer_anc(), "anc_dis": self._leer_dis()}

    def cargar(self, p):
        for w in (self.unid, self.sup, self.metodo, self.prec, self.fmp, self.agua_modo):
            w.blockSignals(True)
        self.unid.setCurrentText(p.get("unidades", UNID_DEFECTO))
        self._u_tabla = self.unid.currentText()
        for w, k in ((self.H, "H"), (self.cot, "cot"), (self.Lc, "Lc"), (self.Lp, "Lp"), (self.ru, "ru"),
                     (self.fsreq, "fsreq")):
            w.blockSignals(True)
            w.setValue(p.get(k, 0))
            w.blockSignals(False)
        self._llenar_pts(self.t_terreno, p["terreno"])
        self._llenar_pts(self.t_agua, p["agua"])
        self._llenar_pts(self.t_poli, p["poli"])
        self._llenar_tabla(p["estratos"])
        self.agua_modo.setCurrentIndex({"ninguna": 0, "freatica": 1, "ru": 2}[p["agua_modo"]])
        self.sup.setCurrentText(p["superficie"])
        self.metodo.setCurrentText(p["metodo"])
        self.prec.setCurrentText(p["precision"])
        self.fmp.setCurrentText(p.get("fmp", "semiseno"))
        for w, v in zip((self.xc, self.yc, self.Rc), p["circ"]):
            w.blockSignals(True)
            w.setValue(v)
            w.blockSignals(False)
        for w in (self.unid, self.sup, self.metodo, self.prec, self.fmp, self.agua_modo):
            w.blockSignals(False)
        self._poner_dis(p.get("anc_dis", TA.DISENO_DEFECTO))
        self._poner_sismo(p.get("sismo"))
        self.anc_usar.blockSignals(True)
        self.anc_usar.setChecked(bool(p.get("anc_usar", False)))
        self.anc_usar.blockSignals(False)
        self._llenar_anc(p.get("anc", []))
        self._refrescar_ayuda()
        self._visibilidad()

    def validar(self, p):
        e = []
        g = np.array(p["terreno"], float)
        if len(g) < 2 or np.any(np.diff(g[:, 0]) <= 0):
            e.append("Los puntos del terreno deben tener x estrictamente creciente (al menos 2 puntos).")
        if len(g) >= 2 and np.ptp(g[:, 1]) < 1e-6:
            e.append("El terreno es horizontal: no hay talud que analizar.")
        prev = np.inf
        for i, s in enumerate(p["estratos"]):
            if s["c"] < 0 or s["phi"] < 0 or s["phi"] > 60:
                e.append(f"Estrato {i+1}: c' ≥ 0 y 0 ≤ φ' ≤ 60°.")
            if s["c"] <= 0 and s["phi"] <= 0:
                e.append(f"Estrato {i+1}: use c' > 0 o φ' > 0.")
            if s["gamma_sat"] < s["gamma"]:
                e.append(f"Estrato {i+1}: γsat debe ser ≥ γ.")
            if s["fondo"] is not None:
                if s["fondo"] >= prev:
                    e.append(f"Estrato {i+1}: la cota del fondo debe ser menor que la del estrato anterior.")
                prev = s["fondo"]
        if p["agua_modo"] == "freatica":
            a = np.array(p["agua"], float)
            if len(a) < 2 or np.any(np.diff(a[:, 0]) <= 0):
                e.append("La superficie freática necesita x creciente (al menos 2 puntos).")
        if p["superficie"] == "Poligonal manual":
            a = np.array(p["poli"], float)
            if len(a) < 3 or np.any(np.diff(a[:, 0]) <= 0):
                e.append("La poligonal necesita al menos 3 puntos con x creciente.")
        return e

    # ----------------------------------------------------------------------------------- dibujo
    def _p_ok(self):
        try:
            p = self.leer()
            return p if not self.validar(p) else None
        except Exception:
            return None

    def vista_previa(self, *_):
        p = self._p_ok()
        if p is None:
            return
        try:
            per = perfil_de(p)
        except Exception:
            return
        fig = self.c_geo.fig
        fig.clear()
        ax = fig.add_subplot(111)
        self._dibujar_perfil(ax, per, p)
        sup = None
        if p["superficie"] == "Círculo manual":
            sup = Circulo(*p["circ"])
        elif p["superficie"] == "Poligonal manual":
            a = np.array(p["poli"], float)
            sup = Poligonal(a[:, 0], a[:, 1])
        if sup is not None:
            self._dibujar_superficie(ax, per, sup, "#c00000")
        ax.set_title("Geometría del problema" + ("" if sup is None else " y superficie manual"))
        self.c_geo.draw_idle()

    def _extension(self, per):
        g = per.ground
        fin = [c.fondo for c in per.capas[:-1] if np.isscalar(c.fondo)]
        ymin = min([g[:, 1].min()] + fin)
        H = max(g[:, 1].max() - g[:, 1].min(), 1.0)
        xa, xb = g[0, 0], g[-1, 0]
        if per.anclajes:
            sg = TA._sentido(per)
            for a in per.anclajes:
                L = a.Lf + a.Lb
                xe = a.xh - sg * np.cos(np.radians(a.inc)) * L
                ye = a.yh - np.sin(np.radians(a.inc)) * L
                xa, xb, ymin = min(xa, xe - 5.5), max(xb, xe + 5.5), min(ymin, ye - 1.0)
        return xa, xb, ymin - max(0.6 * H, 2.0) * (0.3 if per.anclajes else 1.0), g[:, 1].max() + 0.25 * H

    def _dibujar_perfil(self, ax, per, p):
        xa, xb, yb_, yt_ = self._extension(per)
        xs = np.linspace(xa, xb, 400)
        yg = per.yg(xs)
        top = yg
        for i, c in enumerate(per.capas):
            bot = np.minimum(yg, per.fondo(i, xs)) if i < len(per.capas) - 1 else np.full_like(xs, yb_)
            bot = np.maximum(bot, yb_)
            ax.fill_between(xs, bot, np.maximum(top, bot), color=COLORES[i % len(COLORES)], lw=0, zorder=1)
            U = self.U
            etiqueta = (f"{c.nombre}:  c'={c.c * U['fp']:.{U['dp']}g} {U['p']}  φ'={c.phi:g}°  "
                        f"γ={c.gamma * U['fg']:.3g} {U['g']}")
            ax.fill_between([], [], [], color=COLORES[i % len(COLORES)], label=etiqueta)
            top = bot
        ax.plot(xs, yg, "k", lw=2, zorder=4)
        if per.agua is not None:
            ax.plot(per.agua[:, 0], per.agua[:, 1], "--", color="#1f6fd1", lw=1.8, zorder=6, label="Freática")
            xm = per.agua[len(per.agua) // 2, 0]
            ax.plot([xm], [float(per.yw(xm))], "v", color="#1f6fd1", zorder=6)
        elif per.ru > 0:
            ax.text(0.01, 0.02, f"ru = {per.ru:g}", transform=ax.transAxes, color="#1f6fd1")
        ax.set_xlim(xa, xb)
        ax.set_ylim(yb_, yt_)
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlabel("x (m)")
        ax.set_ylabel("cota y (m)")
        ax.grid(alpha=.25)
        self._dibujar_anclajes(ax, per)
        ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.36), fontsize=8)

    def _dibujar_anclajes(self, ax, per):
        if not per.anclajes:
            return
        U = self.U
        uf = U["f"].split("/")[0]
        sg = TA._sentido(per)
        for k, a in enumerate(per.anclajes):
            ux, uy = -sg * np.cos(np.radians(a.inc)), -np.sin(np.radians(a.inc))
            xf, yf = a.xh + ux * a.Lf, a.yh + uy * a.Lf
            xe, ye = xf + ux * a.Lb, yf + uy * a.Lb
            ax.plot([a.xh, xf], [a.yh, yf], color="#1f4fa8", lw=1.6, zorder=8, solid_capstyle="butt",
                    label="Anclaje: longitud libre" if k == 0 else None)
            ax.plot([xf, xe], [yf, ye], color="#0b2a66", lw=4.5, zorder=8, solid_capstyle="butt",
                    label="Anclaje: bulbo" if k == 0 else None)
            ax.plot([a.xh], [a.yh], "s", color="#0b2a66", ms=4.5, zorder=9)
            ax.text(xe - 0.5 * ux, ye - 0.5 * uy, f"{a.T * U['ff']:.4g} {uf}", fontsize=6.5, color="#0b2a66",
                    ha="right" if sg > 0 else "left", va="center", zorder=9)

    def _dibujar_superficie(self, ax, per, sup, color, d=None, slices=False):
        rng = _tramo_dentro(per, sup)
        if rng is None:
            return
        x0, x1 = rng
        xs = np.linspace(x0, x1, 200)
        yb = sup.yb(xs)
        ax.fill_between(xs, yb, per.yg(xs), color="#ff6b6b", alpha=.25, zorder=3)
        ax.plot(xs, yb, color=color, lw=2.2, zorder=7)
        if sup.tipo == "poligonal":
            ax.plot(sup.xs, sup.ys, "o", color=color, ms=3, zorder=7)
        if slices and d is not None:
            sg = -1.0 if d.espejo else 1.0
            ye_b = d.sup.yb(d.xint)
            ye_t = d.perfil.yg(d.xint)
            for xe, a, b in zip(d.xint, ye_b, ye_t):
                ax.plot([sg * xe, sg * xe], [a, b], color="#7a1f1f", lw=0.5, zorder=6)

    def _redibujar(self):
        r = self.r
        if r is None:
            return
        p = r["p"]
        per = r["perfil"]
        # superficie crítica
        fig = self.c_res.fig
        fig.clear()
        ax = fig.add_subplot(111)
        self._dibujar_perfil(ax, per, p)
        self._dibujar_superficie(ax, per, r["sup"], "#c00000", r["d"], slices=True)
        if r.get("sup_sin") is not None and per.anclajes and r["sup_sin"].tipo == "circulo":
            s0 = r["sup_sin"]
            rg = _tramo_dentro(per, s0)
            if rg is not None:
                xx = np.linspace(rg[0], rg[1], 150)
                ax.plot(xx, s0.yb(xx), "--", color="#555555", lw=1.6, zorder=7,
                        label=f"Superficie crítica sin anclajes (FS = {r['F_sin']:.3f})" if r.get("F_sin") else None)
                ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.36), fontsize=8)
        ref = self._F_ref(r)
        tipo = "no circular" if r["sup"].tipo == "poligonal" else "circular"
        Fm = ref[1]
        txt = f"{ref[0]}: FS = {Fm:.3f}" if Fm is not None else "—"
        fr = self._fsreq(r)
        ok_s = Fm is not None and Fm >= fr
        col = "#0a7a2f" if ok_s else "#c00000"
        if r.get("estatico"):
            me, Fe = self._F_ref_est(r)
            ok_e = Fe is not None and Fe >= self.fsreq.value()
            q = SIS.calcular(p["sismo"])
            col = "#0a7a2f" if ok_s and ok_e else "#c00000"
            ax.set_title(f"Condición sísmica (kh = {q['kh']:.3f}, kv = {q['kv']:.3f})\n"
                         f"superficie crítica {tipo} — {txt}\n"
                         f"FS sísmico requerido {fr:g}: {'CUMPLE' if ok_s else 'NO CUMPLE'}\n"
                         f"Estática ({me}): FS = {Fe:.3f}, requerido {self.fsreq.value():g}: "
                         f"{'CUMPLE' if ok_e else 'NO CUMPLE'}",
                         color=col, fontsize=8.5)
        else:
            ax.set_title(f"Superficie crítica {tipo} — {txt}\nFS requerido {fr:g}: "
                         f"{'CUMPLE' if ok_s else 'NO CUMPLE'}", color=col, fontsize=10)
        self.c_res.draw_idle()
        # comparación de métodos
        fig = self.c_met.fig
        fig.clear()
        ax = fig.add_subplot(111)
        nombres = [m for m in METODOS if r["res"].get(m, {}).get("F") is not None]
        vals = [r["res"][m]["F"] for m in nombres]
        cols = ["#1f4e79" if m in ("Spencer", "Morgenstern-Price") else "#7fa6d1" for m in nombres]
        ax.barh(range(len(nombres)), vals, color=cols)
        for i, v in enumerate(vals):
            ax.text(v * 0.985, i, f"{v:.3f}", va="center", ha="right", fontsize=9, color="white", fontweight="bold")
        ax.set_yticks(range(len(nombres)))
        ax.set_yticklabels(nombres)
        ax.invert_yaxis()
        ax.axvline(1.0, color="k", lw=1)
        fr = self._fsreq(r)
        etq_req = "FS sísmico requerido" if r.get("estatico") else "FS requerido"
        ax.axvline(fr, color="#c00000", ls="--", lw=1.4, label=f"{etq_req} = {fr:g}")
        xmax = max(max(vals) * 1.12, fr * 1.1)
        if r.get("estatico"):
            ve = [r["estatico"]["res"][m]["F"] for m in nombres]
            ys_ = [i for i, v in enumerate(ve) if v is not None]
            ax.plot([ve[i] for i in ys_], ys_, "D", color="#e8a317", mec="k", ms=7, zorder=5, label="FS estático (cada método)")
            ax.axvline(self.fsreq.value(), color="#e8a317", ls=":", lw=1.4, label=f"FS estático requerido = {self.fsreq.value():g}")
            xmax = max(xmax, max(v for v in ve if v is not None) * 1.1, self.fsreq.value() * 1.1)
        ax.set_xlim(0, xmax)
        ax.set_xlabel("Factor de seguridad")
        ax.set_title(("FS por método — condición sísmica" if r.get("estatico") else "FS de la superficie crítica por método") + "\n(azul oscuro: métodos rigurosos)", fontsize=11)
        ax.grid(alpha=.3, axis="x")
        ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.30 if r.get("estatico") else -0.14),
                  fontsize=9)
        self.c_met.draw_idle()
        # malla de búsqueda
        fig = self.c_malla.fig
        fig.clear()
        ax = fig.add_subplot(111)
        if r["malla"] is not None:
            xs, ys, Fm_ = r["malla"]
            Zm = np.ma.masked_invalid(np.asarray(Fm_, float))
            fmin = float(Zm.min())
            tope = max(2.0 * fmin, fmin + 0.5)           # los centros muy desfavorables saturan el color
            cs = ax.contourf(xs, ys, np.ma.masked_invalid(np.clip(Zm.filled(np.nan), None, tope)),
                             levels=np.linspace(fmin, tope, 19), cmap="viridis_r", extend="neither")
            fig.colorbar(cs, ax=ax, label=f"FS mínimo por centro (Bishop, tope {tope:.2f})")
            c = r["circ"]
            ax.plot([c.xc], [c.yc], "r*", ms=14, label=f"Centro crítico  R = {c.R:.1f} m")
            ax.plot(per.ground[:, 0], per.ground[:, 1], "k-", lw=1.5)
            ax.set_aspect("equal", adjustable="datalim")
            ax.legend(frameon=False)
            ax.set_title("Malla de centros de círculos de falla")
        else:
            ax.text(0.5, 0.5, "Sin búsqueda (superficie manual)", ha="center", va="center", transform=ax.transAxes)
            ax.axis("off")
        ax.set_xlabel("x (m)")
        ax.set_ylabel("y (m)")
        self.c_malla.draw_idle()
        # dovelas y resumen
        self.cb_dov.blockSignals(True)
        self.cb_dov.clear()
        for m in nombres:
            self.cb_dov.addItem(m)
        self.cb_dov.setCurrentText("Spencer" if "Spencer" in nombres else (nombres[0] if nombres else ""))
        self.cb_dov.blockSignals(False)
        self.llenar_dovelas()
        self.llenar_anclajes()
        self.resumen.setPlainText(self.texto_resumen(r))

    def _fsreq(self, r=None):
        """FS requerido que corresponde al resultado mostrado: el sísmico si el análisis incluye sismo."""
        r = r if r is not None else self.r
        if r is not None and r.get("estatico") and (r["p"].get("sismo") or {}).get("usar"):
            return self.s_fs.value()
        return self.fsreq.value()

    def _F_ref_est(self, r):
        if not r.get("estatico"):
            return None, None
        return INF.ref_estatico(r)

    def _F_ref(self, r):
        """Método de referencia para el veredicto: el de la búsqueda si es válido, si no Spencer."""
        m = r["p"]["metodo"]
        if m not in r["res"] or r["res"][m]["F"] is None or (r["sup"].tipo == "poligonal" and m in SOLO_CIRCULAR):
            m = "Spencer"
        return m, r["res"].get(m, {}).get("F")

    def llenar_dovelas(self, *_):
        r = self.r
        if r is None or not self.cb_dov.currentText():
            return
        m = self.cb_dov.currentText()
        det = r["res"][m].get("det")
        d = r["d"]
        U = self.U
        sg = -1.0 if d.espejo else 1.0
        cols = ["#", "x medio (m)", "Ancho (m)", "α base (°)", "Long. base (m)", f"Peso W ({U['f']})", f"c' ({U['p']})",
                "φ' (°)", f"u base ({U['p']})", f"N' ({U['f']})", f"S resist. ({U['f']})", f"E interdovela ({U['f']})",
                f"X interdovela ({U['f']})"]
        con_sis = d.Qs is not None and bool(np.any(d.Qs))
        if con_sis:
            cols.append(f"Fh sísmica kh·W ({U['f']})")
        self.t_dov.setColumnCount(len(cols))
        self.t_dov.setHorizontalHeaderLabels(cols)
        self.t_dov.setRowCount(d.n)
        ff, fp = U["ff"], U["fp"]
        bw = np.diff(d.xint)
        for j in range(d.n):
            vals = [j + 1, sg * d.xm[j], bw[j], np.degrees(d.alpha[j]), d.l[j], d.W[j] * ff, d.c[j] * fp, d.phi[j],
                    d.ul[j] / d.l[j] * fp]
            if det is not None:
                vals += [det["Np"][j] * ff, det["S"][j] * ff]
                vals += [det["E"][j + 1] * ff, det["X"][j + 1] * ff] if "E" in det else [float("nan")] * 2
            else:
                vals += [float("nan")] * 4
            if con_sis:
                vals.append(d.Qs[j] * ff)
            for k, v in enumerate(vals):
                txt = "—" if (isinstance(v, float) and not np.isfinite(v)) else (str(v) if k == 0 else f"{v:.3f}")
                self.t_dov.setItem(j, k, QtWidgets.QTableWidgetItem(txt))
        self.t_dov.resizeColumnsToContents()

    def llenar_anclajes(self):
        r = self.r
        t = self.t_ares
        filas = r.get("anc_filas") if r else None
        if not filas:
            t.setRowCount(0)
            t.setColumnCount(0)
            self.txt_anc.setPlainText("Sin anclajes en este análisis. Marque «Incluir los anclajes…» en el panel "
                                      "izquierdo o use «Diseñar anclajes para el FS requerido».")
            return
        U = self.U
        uf, ff = self._uf(U), U["ff"]
        cols = ["N.º", "x cabeza (m)", "Cota cabeza (m)", "Incl. (°)", "L libre (m)", "L bulbo (m)", "L total (m)",
                f"Td diseño ({uf})", f"Tensado ({uf})", f"Prueba 1.33Td ({uf})", "Tendón", "Ø perf. (mm)",
                "Sep. horiz. (m)", f"Carga por m ({U['f']})", "FS adherencia", "Uso del acero"]
        t.setColumnCount(len(cols))
        t.setHorizontalHeaderLabels(cols)
        t.setRowCount(len(filas))
        for i, f in enumerate(filas):
            vals = [f["n"], f"{f['xh']:.2f}", f"{f['yh']:.2f}", f"{f['inc']:.1f}", f"{f['Lf']:.1f}", f"{f['Lb']:.1f}",
                    f"{f['L']:.1f}", f"{f['Td'] * ff:.4g}", f"{f['P0'] * ff:.4g}", f"{f['Pt'] * ff:.4g}", f["acero"],
                    f"{f['D'] * 1000:.0f}", f"{f['sh']:.2f}", f"{f['T_m'] * ff:.4g}", f"{f['fsb']:.2f}",
                    f"{f['util'] * 100:.0f} %"]
            for j, v in enumerate(vals):
                t.setItem(i, j, QtWidgets.QTableWidgetItem(str(v)))
        t.resizeColumnsToContents()
        self.txt_anc.setPlainText(self.texto_anclajes(r))

    def texto_diseno(self, r):
        return INF.texto_diseno(r, self.U)

    def texto_anclajes(self, r):
        U = self.U
        uf, ff = self._uf(U), U["ff"]
        filas = r["anc_filas"]
        L = []
        dis = r.get("diseno")
        if dis:
            L.append(self.texto_diseno(r))
            L.append("")
        if r.get("F_sin") is not None:
            ref = self._F_ref(r)
            L.append(f"Factor de seguridad sin anclajes ({r['m_sin']}): {r['F_sin']:.3f}")
            L.append(f"Factor de seguridad con anclajes ({ref[0]}): {ref[1]:.3f}   (requerido {self._fsreq(r):g})")
        Tm = sum(f["T_m"] for f in filas)
        L.append(f"Anclajes: {len(filas)} filas en el plano;  fuerza total aportada por metro de talud: "
                 f"{Tm * ff:.4g} {U['f']}")
        Ls = [f["L"] for f in filas]
        L.append(f"Longitud total: de {min(Ls):.1f} a {max(Ls):.1f} m;  tensado (bloqueo): "
                 f"{filas[0]['P0'] * ff:.4g} {uf};  prueba: {filas[0]['Pt'] * ff:.4g} {uf};  tendón: {filas[0]['acero']}")
        for f in filas:
            if f["s_sup"] is not None:
                L.append(f"  Anclaje {f['n']}: la superficie crítica está a {f['s_sup']:.1f} m de la cabeza; "
                         f"longitud libre {f['Lf']:.1f} m; bulbo {f['Lb']:.1f} m")
        av = list(dis["avisos"]) if dis else []
        av += [a for a in r.get("anc_avisos", []) if a not in av]
        if av:
            L.append("")
            L.append("AVISOS")
            L += ["  • " + a for a in av]
        L.append("")
        L.append("NOTAS")
        L.append("  • Prediseño: confirme la adherencia qs con ensayos de arrancamiento y el tendón con el proveedor.")
        L.append("  • No se diseña la placa de apoyo, la protección contra corrosión ni la estabilidad del grupo.")
        return "\n".join(L)

    def _reevaluar(self, *_):
        if self.r is not None:
            self._redibujar()

    # ------------------------------------------------------------------------------- cálculo
    def calcular(self, *_, modo="calc"):
        if not isinstance(modo, str):
            modo = "calc"
        try:
            p = self.leer()
        except Exception as ex:
            QtWidgets.QMessageBox.warning(self, APP, f"Revise los datos: {ex}")
            return
        err = self.validar(p)
        if err:
            QtWidgets.QMessageBox.warning(self, APP, "\n".join(err))
            return
        self.b_calc.setEnabled(False)
        self.b_cancel.setEnabled(True)
        self.barra.setValue(0)
        self.b_dis.setEnabled(False)
        self.statusBar().showMessage("Diseñando anclajes (puede tardar 1–2 min)…" if modo == "diseno"
                                     else "Buscando la superficie crítica…")
        self.t0 = time.time()
        self.hilo = QtCore.QThread()
        self.worker = Worker(p, modo)
        self.worker.moveToThread(self.hilo)
        self.hilo.started.connect(self.worker.run)
        self.worker.progreso.connect(lambda i, n: self.barra.setValue(int(100 * i / n)))
        self.worker.terminado.connect(self.en_fin)
        self.worker.error.connect(self.en_error)
        self.worker.terminado.connect(self.hilo.quit)
        self.worker.error.connect(self.hilo.quit)
        self.hilo.start()

    def cancelar(self):
        if self.hilo is not None:
            self.worker.cancelar()
            self.statusBar().showMessage("Cancelando…")

    def en_error(self, txt):
        self.b_dis.setEnabled(True)
        self.b_calc.setEnabled(True)
        self.b_cancel.setEnabled(False)
        self.statusBar().showMessage("Error")
        QtWidgets.QMessageBox.critical(self, APP, "El cálculo falló:\n\n" + txt[-1500:])

    def en_fin(self, r):
        self.b_calc.setEnabled(True)
        self.b_dis.setEnabled(True)
        self.b_cancel.setEnabled(False)
        self.barra.setValue(100)
        self.r = r
        dis = r.get("diseno")
        if dis is not None and r["p"].get("anc"):
            self._poner_dis(r["p"]["anc_dis"])
            self._llenar_anc(r["p"]["anc"])
            self.anc_usar.blockSignals(True)
            self.anc_usar.setChecked(True)
            self.anc_usar.blockSignals(False)
        self._redibujar()
        self.vista_previa()
        self.tabs.setCurrentIndex(1)
        self.statusBar().showMessage(f"Terminado en {r['t']:.1f} s")
        if dis is not None and not getattr(self, "_silencio", False):
            QtWidgets.QMessageBox.information(self, "Diseño de anclajes", self.texto_diseno(r) + (
                "\n\nAvisos:\n• " + "\n• ".join(dis["avisos"]) if dis["avisos"] else ""))

    # -------------------------------------------------------------------------------- textos
    def texto_resumen(self, r):
        p, d, U = r["p"], r["d"], self.U
        m, Fm = self._F_ref(r)
        sup = r["sup"]
        L = [f"{APP} {VERSION} — resumen   (unidades: {U['p']}, {U['g']}, {U['f']})", "=" * 74]
        g = np.array(p["terreno"])
        L.append(f"Talud: altura {g[:, 1].max() - g[:, 1].min():.2f} m;  terreno con {len(g)} puntos;  "
                 f"agua: {'superficie freática' if p['agua_modo'] == 'freatica' else 'ru = %g' % p['ru'] if p['agua_modo'] == 'ru' else 'no'}")
        L.append("Estratos:")
        for i, e in enumerate(p["estratos"]):
            fo = "∞" if e["fondo"] is None else f"{e['fondo']:.2f}"
            L.append(f"  {i+1}. {e['nombre']:<22} fondo y={fo:>6} m   c'={e['c']*U['fp']:.{U['dp']}f}  φ'={e['phi']:g}°  "
                     f"γ={e['gamma']*U['fg']:.3g}  γsat={e['gamma_sat']*U['fg']:.3g}")
        L.append("")
        if sup.tipo == "circulo":
            L.append(f"Superficie crítica circular: centro ({sup.xc:.2f}, {sup.yc:.2f}) m, R = {sup.R:.2f} m; "
                     f"entra en x = {(-d.x1 if d.espejo else d.x0):.2f} m y sale en x = {(-d.x0 if d.espejo else d.x1):.2f} m")
        else:
            L.append(f"Superficie no circular con {len(sup.xs)} vértices; longitud en planta "
                     f"{d.x1 - d.x0:.2f} m; {d.n} dovelas")
        if r.get("aviso"):
            L.append("Nota: " + r["aviso"])
        L.append(f"Dovelas: {d.n};  dirección del deslizamiento: hacia {'la izquierda' if d.espejo else 'la derecha'}")
        L.append("")
        if r.get("estatico"):
            q = SIS.calcular(p["sismo"])
            L.append("SISMO PSEUDO-ESTÁTICO (AGIES)")
            L.append("  " + q["texto"])
            L.append(f"  kv = {q['kv']:.3f} (+ hacia arriba);  FS requeridos: estático {self.fsreq.value():g}, "
                     f"sísmico {self._fsreq(r):g}")
            L.append("  AGIES no fija kh: aquí kh = f·AMSd con f elegido por el ingeniero.")
            L.append("")
            L.append("FACTOR DE SEGURIDAD POR MÉTODO         sísmico   estático")
            for mt in METODOS:
                rs, re_ = r["res"][mt], r["estatico"]["res"][mt]
                v = f"{rs['F']:.3f}" if rs["F"] is not None else "  —  "
                ve = f"{re_['F']:.3f}" if re_["F"] is not None else "  —  "
                extra = f"   [{rs['aviso'].strip()}]" if rs["aviso"] else ""
                L.append(f"  {mt:<22} {v:>10} {ve:>10}{extra}")
        else:
            L.append("FACTOR DE SEGURIDAD POR MÉTODO")
            for mt in METODOS:
                rs = r["res"][mt]
                v = f"{rs['F']:.3f}" if rs["F"] is not None else "  —  "
                extra = f"   (λ = {rs['lam']:.3f})" if rs.get("lam") is not None else ""
                extra += f"   [{rs['aviso'].strip()}]" if rs["aviso"] else ""
                L.append(f"  {mt:<22} {v}{extra}")
        if r.get("anc_filas"):
            filas = r["anc_filas"]
            uf, ff = self._uf(U), U["ff"]
            L.append("")
            L.append("ANCLAJES PRETENSADOS")
            if r.get("F_sin") is not None:
                L.append(f"  FS sin anclajes ({r['m_sin']}): {r['F_sin']:.3f}")
            L.append(f"  {len(filas)} anclajes por sección; carga de diseño Td = {filas[0]['Td'] * ff:.4g} {uf}; "
                     f"tensado {filas[0]['P0'] * ff:.4g} {uf}; separación horizontal {filas[0]['sh']:.2f} m; "
                     f"tendón: {filas[0]['acero']}")
            L.append("   N.º   cota(m)   L libre   L bulbo   L total")
            for f in filas:
                L.append(f"  {f['n']:>3}   {f['yh']:>7.2f}   {f['Lf']:>7.1f}   {f['Lb']:>7.1f}   {f['L']:>7.1f}")
        L.append("")
        fr = self._fsreq(r)
        ok = Fm is not None and Fm >= fr
        if r.get("estatico"):
            me, Fe = self._F_ref_est(r)
            ok_e = Fe is not None and Fe >= self.fsreq.value()
            L.append(f"Condición ESTÁTICA   ({me}): FS = {Fe:.3f}   |   FS requerido = {self.fsreq.value():g}   →   "
                     f"{'CUMPLE' if ok_e else 'NO CUMPLE'}")
            L.append(f"Condición SÍSMICA    ({m}): FS = {Fm:.3f}   |   FS requerido = {fr:g}   →   "
                     f"{'CUMPLE' if ok else 'NO CUMPLE'}")
            L.append(f"RESULTADO GLOBAL: {'CUMPLE' if ok and ok_e else 'NO CUMPLE'}")
        else:
            L.append(f"Referencia ({m}): FS = {Fm:.3f}   |   FS requerido = {fr:g}   →   "
                     f"{'CUMPLE' if ok else 'NO CUMPLE'}" if Fm is not None else "Sin resultado de referencia")
        if r["F_circ"] is not None and r["F_poli"] is not None:
            L.append(f"Círculo crítico: FS = {r['F_circ']:.3f};  superficie no circular optimizada: FS = {r['F_poli']:.3f} "
                     f"({(1 - r['F_poli'] / r['F_circ']) * 100:.1f} % menor)")
        if r["malla"] is not None and r["circ"] is not None:
            xs, ys, _ = r["malla"]
            c = r["circ"]
            borde = (c.xc <= xs[0] + 1e-9 or c.xc >= xs[-1] - 1e-9 or abs(c.yc - ys[0]) <= 1e-9 or c.yc >= ys[-1] - 1e-9)
            if borde:
                L.append("ATENCIÓN: el centro crítico quedó en el borde de la malla de búsqueda; use precisión «Fina» "
                         "o amplíe el terreno.")
        L.append("")
        L.append("NOTAS")
        L.append("  • Los métodos rigurosos (Spencer, Morgenstern–Price) cumplen equilibrio de fuerzas y de momentos.")
        L.append("  • Fellenius y Janbu simplificado suelen dar valores menores (conservadores).")
        L.append("  • Presión de poros: hidrostática vertical bajo la freática (algo conservadora con flujo en el talud).")
        L.append("  • No incluye sobrecargas, grietas de tracción ni análisis dinámico; el sismo es solo pseudo-estático (v0.4).")
        L.append(f"  • Tiempo de cálculo: {r['t']:.1f} s")
        return "\n".join(L)

    # ---------------------------------------------------------------------------------- archivo
    def nuevo(self):
        self.cargar(PROYECTO_DEFECTO)
        self.ruta = None
        self.vista_previa()

    def abrir(self):
        ruta, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Abrir proyecto", "", "Proyecto TaludesFEM (*.tfem *.json)")
        if ruta:
            with open(ruta, encoding="utf-8") as f:
                self.cargar(json.load(f))
            self.ruta = ruta
            self.vista_previa()

    def guardar(self):
        ruta, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Guardar proyecto", self.ruta or "proyecto.tfem",
                                                        "Proyecto TaludesFEM (*.tfem)")
        if ruta:
            with open(ruta, "w", encoding="utf-8") as f:
                json.dump(self.leer(), f, ensure_ascii=False, indent=2)
            self.ruta = ruta

    def exportar(self, carpeta=None):
        if self.r is None:
            QtWidgets.QMessageBox.information(self, APP, "Primero ejecute un cálculo.")
            return
        if not carpeta or isinstance(carpeta, bool):
            carpeta = QtWidgets.QFileDialog.getExistingDirectory(self, "Carpeta para exportar")
        if not carpeta:
            return
        for c, n in ((self.c_res, "superficie_critica.png"), (self.c_met, "comparacion_metodos.png"),
                     (self.c_malla, "malla_busqueda.png"), (self.c_geo, "geometria.png")):
            c.fig.savefig(os.path.join(carpeta, n), dpi=150)
        with open(os.path.join(carpeta, "resumen.txt"), "w", encoding="utf-8") as f:
            f.write(self.resumen.toPlainText())
        with open(os.path.join(carpeta, "proyecto.tfem"), "w", encoding="utf-8") as f:
            json.dump(self.r["p"], f, ensure_ascii=False, indent=2)
        U = self.U
        with open(os.path.join(carpeta, "factores_seguridad.csv"), "w", encoding="utf-8") as f:
            f.write("metodo,FS,lambda,aviso\n")
            for m in METODOS:
                rs = self.r["res"][m]
                f.write(f"{m},{'' if rs['F'] is None else '%.4f' % rs['F']},{'' if rs.get('lam') is None else '%.4f' % rs['lam']},"
                        f"\"{rs['aviso'].strip()}\"\n")
        self.statusBar().showMessage(f"Resultados exportados en {carpeta}")

    # ------------------------------------------------------------------ informe y exportación de datos
    def _meta(self, preguntar=True):
        cfg = QtCore.QSettings("TEQNIA", APP)
        campos = [("proyecto", "Proyecto"), ("ubicacion", "Ubicación"), ("cliente", "Cliente"),
                  ("elaboro", "Elaborado por")]
        meta = {k: cfg.value("meta/" + k, "") for k, _ in campos}
        meta["observaciones"] = ""
        if not preguntar:
            return meta
        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle("Datos del informe")
        dlg.setMinimumWidth(460)
        fl = QtWidgets.QFormLayout(dlg)
        ed = {}
        for k, et in campos:
            ed[k] = QtWidgets.QLineEdit(meta[k])
            fl.addRow(et, ed[k])
        obs = QtWidgets.QPlainTextEdit()
        obs.setPlaceholderText("Observaciones o comentarios que se incluirán al final del informe (opcional)")
        obs.setFixedHeight(90)
        fl.addRow("Observaciones", obs)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        bb.accepted.connect(dlg.accept)
        bb.rejected.connect(dlg.reject)
        fl.addRow(bb)
        if dlg.exec() != QtWidgets.QDialog.Accepted:
            return None
        for k, _ in campos:
            meta[k] = ed[k].text().strip()
            cfg.setValue("meta/" + k, meta[k])
        meta["observaciones"] = obs.toPlainText().strip()
        return meta

    def _imagenes(self, carpeta):
        imgs = {}
        for clave, canv in (("geometria", self.c_geo), ("critica", self.c_res), ("metodos", self.c_met),
                            ("malla", self.c_malla)):
            ruta = os.path.join(carpeta, clave + ".png")
            canv.fig.savefig(ruta, dpi=170, facecolor="white", bbox_inches="tight")
            imgs[clave] = ruta
        return imgs

    def _hay_resultado(self):
        if self.r is None:
            QtWidgets.QMessageBox.information(self, APP, "Primero ejecute un cálculo.")
            return False
        return True

    def exportar_excel(self, ruta=None, meta=None):
        if not self._hay_resultado():
            return
        if not ruta or isinstance(ruta, bool):
            ruta, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Exportar datos a Excel", "datos_taludes.xlsx",
                                                            "Libro de Excel (*.xlsx)")
        if not ruta:
            return
        try:
            INF.exportar_excel(ruta, self.r, self.U, self._fsreq(), self._F_ref(self.r),
                               meta if meta is not None else self._meta(False), APP, VERSION)
        except Exception as ex:
            QtWidgets.QMessageBox.critical(self, APP, f"No se pudo escribir el archivo:\n{ex}")
            return
        self.statusBar().showMessage(f"Datos exportados en {ruta}")

    def informe(self, formato="pdf", ruta=None, meta=None):
        if not self._hay_resultado():
            return
        if meta is None:
            meta = self._meta(True)
            if meta is None:
                return
        if not ruta or isinstance(ruta, bool):
            filtro = "Documento PDF (*.pdf)" if formato == "pdf" else "Documento de Word (*.docx)"
            ruta, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Guardar informe", f"informe_talud.{formato}", filtro)
        if not ruta:
            return
        try:
            with tempfile.TemporaryDirectory() as tmp:
                imgs = self._imagenes(tmp)
                bloques = INF.construir_bloques(self.r, self.U, self._fsreq(), self._F_ref(self.r), meta, imgs,
                                                APP, VERSION)
                (INF.informe_pdf if formato == "pdf" else INF.informe_docx)(ruta, bloques, APP, VERSION)
        except Exception as ex:
            QtWidgets.QMessageBox.critical(self, APP, f"No se pudo generar el informe:\n{ex}")
            return
        self.statusBar().showMessage(f"Informe guardado en {ruta}")

    def limitaciones(self):
        QtWidgets.QMessageBox.information(self, "Alcance y limitaciones", (
            "• Equilibrio límite 2D (deformación plana), esfuerzos efectivos, estratos horizontales.\n"
            "• Superficies circulares y poligonales; búsqueda automática del FS mínimo.\n"
            "• Agua: superficie freática (u hidrostática vertical) o coeficiente ru.\n"
            "• Anclajes pretensados: prediseño (carga, longitudes, tendón); no incluye otros refuerzos.\n"
            "• Sismo: método pseudo-estático (kh·W, kv·W en cada dovela) con parámetros de AGIES NSE 2;\n"
            "  AGIES no fija kh, lo elige el ingeniero (kh = f·AMSd). Sin aumento de presión de poros.\n"
            "• No incluye (v0.4): sobrecargas, grietas de tracción, flujo transitorio, análisis dinámico\n"
            "  ni desplazamientos permanentes (Newmark), ni reducción de resistencia por elementos finitos.\n"
            "• Para arcilla no drenada use c = su y φ = 0."))


def autotest(salida, proyecto=None, modo="calc"):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv)
    w = Ventana()
    w.resize(1400, 860)
    if proyecto:
        with open(proyecto, encoding="utf-8") as f:
            w.cargar(json.load(f))
        w.vista_previa()
    w.show()
    w._silencio = True
    w.calcular(modo=modo)
    t0 = time.time()
    while w.r is None and time.time() - t0 < 600:
        app.processEvents()
        time.sleep(0.05)
    app.processEvents()
    os.makedirs(salida, exist_ok=True)
    if w.r is None:
        return 1
    w.exportar(salida)
    meta = dict(proyecto="Proyecto de prueba", ubicacion="Guatemala", cliente="Cliente", elaboro="TEQNIA",
                observaciones="Prueba automática.")
    w.exportar_excel(os.path.join(salida, "datos_taludes.xlsx"), meta)
    w.informe("pdf", os.path.join(salida, "informe_talud.pdf"), meta)
    w.informe("docx", os.path.join(salida, "informe_talud.docx"), meta)
    for i, nombre in enumerate(("geometria", "critica", "metodos", "malla", "dovelas", "anclajes", "resumen", "info")):
        w.tabs.setCurrentIndex(i)
        app.processEvents()
        w.grab().save(os.path.join(salida, f"captura_{i+1}_{nombre}.png"))
    print(w.resumen.toPlainText())
    return 0


def main():
    if "--autotest-anclajes" in sys.argv:
        i = sys.argv.index("--autotest-anclajes")
        salida = sys.argv[i + 1] if len(sys.argv) > i + 1 else "autotest_salida"
        proyecto = sys.argv[i + 2] if len(sys.argv) > i + 2 else None
        sys.exit(autotest(salida, proyecto, "diseno"))
    if "--autotest" in sys.argv:
        i = sys.argv.index("--autotest")
        salida = sys.argv[i + 1] if len(sys.argv) > i + 1 else "autotest_salida"
        proyecto = sys.argv[i + 2] if len(sys.argv) > i + 2 else None
        sys.exit(autotest(salida, proyecto))
    app = QtWidgets.QApplication(sys.argv)
    app.setApplicationName(APP)
    w = Ventana()
    w.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
