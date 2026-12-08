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
from taludes_le import (Capa, Circulo, Perfil, Poligonal, METODOS, SOLO_CIRCULAR, analizar, _tramo_dentro,
                        crear_dovelas)

APP = "TaludesFEM"
VERSION = "0.1"
G = 9.80665
UNID_DEFECTO = "t/m², t/m³"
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
    "fsreq": 1.5,
}


def perfil_de(p):
    g = np.array(p["terreno"], float)
    capas = [Capa(e["nombre"], e["c"], e["phi"], e["gamma"], e["gamma_sat"], e["fondo"]) for e in p["estratos"]]
    agua, ru = None, 0.0
    if p["agua_modo"] == "freatica":
        agua = np.array(p["agua"], float)
    elif p["agua_modo"] == "ru":
        ru = float(p["ru"])
    return Perfil(g, capas, agua, ru)


def ejecutar(p, callback=None, cancelar=None):
    """Búsqueda (si aplica) y análisis con todos los métodos. Devuelve dict de resultados."""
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
    out.update(d=d, res=res, sup=sup, t=time.time() - t0)
    return out


class Worker(QtCore.QObject):
    progreso = QtCore.Signal(int, int)
    terminado = QtCore.Signal(object)
    error = QtCore.Signal(str)

    def __init__(self, p):
        super().__init__()
        self.p = p
        self._c = False

    def cancelar(self):
        self._c = True

    @QtCore.Slot()
    def run(self):
        try:
            r = ejecutar(self.p, lambda i, n: self.progreso.emit(i, n), lambda: self._c)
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
                             ("Exportar resultados…", self.exportar, "Ctrl+E"), (None, None, None),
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

    def _visibilidad(self, *_):
        s = self.sup.currentText()
        self.w_circ.setVisible(s == "Círculo manual")
        self.w_poli.setVisible(s == "Poligonal manual")
        self.metodo.setEnabled(s.startswith("Búsqueda"))
        self.prec.setEnabled(s.startswith("Búsqueda"))
        m = self.agua_modo.currentIndex()
        self.t_agua.setVisible(m == 1)
        self.ru.setEnabled(m == 2)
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
            est = self.leer()["estratos"]
        except Exception:
            est = None
        self._u_tabla = self.unid.currentText()
        if est is not None:
            self._llenar_tabla(est)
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
                "fsreq": self.fsreq.value()}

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
        return g[0, 0], g[-1, 0], ymin - max(0.6 * H, 2.0), g[:, 1].max() + 0.25 * H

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
        ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.36), fontsize=8)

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
        ref = self._F_ref(r)
        tipo = "no circular" if r["sup"].tipo == "poligonal" else "circular"
        Fm = ref[1]
        txt = f"{ref[0]}: FS = {Fm:.3f}" if Fm is not None else "—"
        col = "#0a7a2f" if Fm is not None and Fm >= self.fsreq.value() else "#c00000"
        ax.set_title(f"Superficie crítica {tipo} — {txt}\nFS requerido {self.fsreq.value():g}: "
                     f"{'CUMPLE' if Fm is not None and Fm >= self.fsreq.value() else 'NO CUMPLE'}", color=col, fontsize=10)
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
        ax.axvline(self.fsreq.value(), color="#c00000", ls="--", lw=1.4, label=f"FS requerido = {self.fsreq.value():g}")
        ax.set_xlim(0, max(max(vals) * 1.12, self.fsreq.value() * 1.1))
        ax.set_xlabel("Factor de seguridad")
        ax.set_title("FS de la superficie crítica por método\n(azul oscuro: métodos rigurosos)", fontsize=11)
        ax.grid(alpha=.3, axis="x")
        ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.14), fontsize=9)
        self.c_met.draw_idle()
        # malla de búsqueda
        fig = self.c_malla.fig
        fig.clear()
        ax = fig.add_subplot(111)
        if r["malla"] is not None:
            xs, ys, Fm_ = r["malla"]
            cs = ax.contourf(xs, ys, np.ma.masked_invalid(Fm_), levels=18, cmap="viridis_r")
            fig.colorbar(cs, ax=ax, label="FS mínimo por centro (Bishop)")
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
        self.resumen.setPlainText(self.texto_resumen(r))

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
            for k, v in enumerate(vals):
                txt = "—" if (isinstance(v, float) and not np.isfinite(v)) else (str(v) if k == 0 else f"{v:.3f}")
                self.t_dov.setItem(j, k, QtWidgets.QTableWidgetItem(txt))
        self.t_dov.resizeColumnsToContents()

    def _reevaluar(self, *_):
        if self.r is not None:
            self._redibujar()

    # ------------------------------------------------------------------------------- cálculo
    def calcular(self):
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
        self.statusBar().showMessage("Buscando la superficie crítica…")
        self.t0 = time.time()
        self.hilo = QtCore.QThread()
        self.worker = Worker(p)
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
        self.b_calc.setEnabled(True)
        self.b_cancel.setEnabled(False)
        self.statusBar().showMessage("Error")
        QtWidgets.QMessageBox.critical(self, APP, "El cálculo falló:\n\n" + txt[-1500:])

    def en_fin(self, r):
        self.b_calc.setEnabled(True)
        self.b_cancel.setEnabled(False)
        self.barra.setValue(100)
        self.r = r
        self._redibujar()
        self.tabs.setCurrentIndex(1)
        self.statusBar().showMessage(f"Terminado en {r['t']:.1f} s")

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
        L.append("FACTOR DE SEGURIDAD POR MÉTODO")
        for mt in METODOS:
            rs = r["res"][mt]
            v = f"{rs['F']:.3f}" if rs["F"] is not None else "  —  "
            extra = f"   (λ = {rs['lam']:.3f})" if rs.get("lam") is not None else ""
            extra += f"   [{rs['aviso'].strip()}]" if rs["aviso"] else ""
            L.append(f"  {mt:<22} {v}{extra}")
        L.append("")
        ok = Fm is not None and Fm >= self.fsreq.value()
        L.append(f"Referencia ({m}): FS = {Fm:.3f}   |   FS requerido = {self.fsreq.value():g}   →   "
                 f"{'CUMPLE' if ok else 'NO CUMPLE'}" if Fm is not None else "Sin resultado de referencia")
        if r["F_circ"] is not None and r["F_poli"] is not None:
            L.append(f"Círculo crítico: FS = {r['F_circ']:.3f};  superficie no circular optimizada: FS = {r['F_poli']:.3f} "
                     f"({(1 - r['F_poli'] / r['F_circ']) * 100:.1f} % menor)")
        if r["malla"] is not None and r["circ"] is not None:
            xs, ys, _ = r["malla"]
            c = r["circ"]
            borde = (c.xc <= xs[0] + 1e-9 or c.xc >= xs[-1] - 1e-9 or c.yc <= ys[0] + 1e-9 or c.yc >= ys[-1] - 1e-9)
            if borde:
                L.append("ATENCIÓN: el centro crítico quedó en el borde de la malla de búsqueda; use precisión «Fina» "
                         "o amplíe el terreno.")
        L.append("")
        L.append("NOTAS")
        L.append("  • Los métodos rigurosos (Spencer, Morgenstern–Price) cumplen equilibrio de fuerzas y de momentos.")
        L.append("  • Fellenius y Janbu simplificado suelen dar valores menores (conservadores).")
        L.append("  • Presión de poros: hidrostática vertical bajo la freática (algo conservadora con flujo en el talud).")
        L.append("  • No incluye sismo, sobrecargas, refuerzos ni grietas de tracción (v0.1).")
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

    def limitaciones(self):
        QtWidgets.QMessageBox.information(self, "Alcance y limitaciones", (
            "• Equilibrio límite 2D (deformación plana), esfuerzos efectivos, estratos horizontales.\n"
            "• Superficies circulares y poligonales; búsqueda automática del FS mínimo.\n"
            "• Agua: superficie freática (u hidrostática vertical) o coeficiente ru.\n"
            "• No incluye (v0.1): sismo pseudoestático, sobrecargas, refuerzos, grietas de tracción, flujo\n"
            "  transitorio ni reducción de resistencia por elementos finitos.\n"
            "• Para arcilla no drenada use c = su y φ = 0."))


def autotest(salida, proyecto=None):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv)
    w = Ventana()
    w.resize(1400, 860)
    if proyecto:
        with open(proyecto, encoding="utf-8") as f:
            w.cargar(json.load(f))
        w.vista_previa()
    w.show()
    w.calcular()
    t0 = time.time()
    while w.r is None and time.time() - t0 < 600:
        app.processEvents()
        time.sleep(0.05)
    app.processEvents()
    os.makedirs(salida, exist_ok=True)
    if w.r is None:
        return 1
    w.exportar(salida)
    for i, nombre in enumerate(("geometria", "critica", "metodos", "malla", "dovelas", "resumen", "info")):
        w.tabs.setCurrentIndex(i)
        app.processEvents()
        w.grab().save(os.path.join(salida, f"captura_{i+1}_{nombre}.png"))
    print(w.resumen.toPlainText())
    return 0


def main():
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
