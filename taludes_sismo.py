"""
taludes_sismo.py - Parámetros sísmicos del análisis pseudo-estático de taludes según AGIES (Guatemala).

Lo que fija la norma (verificado en AGIES NSE 2-2024 y NSE 2.1):
  - Scd = Kd · Scs          con Kd = 0.66 (sismo ordinario), 0.80 (severo), 1.00 (extremo), 0.55 (mínimo)   [NSE 2, 4.5.3]
  - AMSd = 0.40 · Scd       aceleración máxima del suelo (equivalente a PGA) para licuación y taludes      [NSE 2, 4.5.6]
  - Sismo por categoría de obra para taludes bajo edificación: II → ordinario, III → severo, IV → extremo   [NSE 2, 10.3.2]
  - FS ≥ 1.5 estático (permanente); FS ≥ 1.35 estático temporal; FS ≥ 1.10 con sismo                      [NSE 2.1, 7.4; NSE 2, 10.3.2]

Lo que la norma NO fija (decisión del ingeniero): el coeficiente sísmico horizontal kh del método pseudo-estático.
Aquí kh = f · AMSd, con f elegido por el usuario (por defecto 0.5, criterio usual de la práctica: Hynes-Griffin y
Franklin 1984; FHWA). El kv se toma como fracción de kh (por defecto 0).
"""
from __future__ import annotations

KD = {"Ordinario (10 % en 50 años)": 0.66, "Severo (5 % en 50 años)": 0.80,
      "Extremo (2 % en 50 años)": 1.00, "Mínimo (excepción)": 0.55}
SISMO_DEFECTO = "Ordinario (10 % en 50 años)"
CATEGORIA_SISMO = {"II": "Ordinario (10 % en 50 años)", "III": "Severo (5 % en 50 años)",
                   "IV": "Extremo (2 % en 50 años)"}
MODOS = ["Desde Scr (AGIES NSE 2)", "Desde la aceleración máxima AMS (g)", "Directo: kh"]

FS_ESTATICO_PERMANENTE = 1.50
FS_ESTATICO_TEMPORAL = 1.35
FS_SISMICO = 1.10

SISMO_PROYECTO = dict(usar=False, modo=MODOS[0], sismo=SISMO_DEFECTO, Scr=1.50, Fa=1.0, Na=1.0, AMS=0.40,
                      fkh=0.5, kh=0.20, kv_rel=0.0, fs_sis=FS_SISMICO)


def calcular(s):
    """Devuelve dict(kh, kv, AMS, Scd, Scs, Kd, texto) a partir de la configuración `s` (dict de SISMO_PROYECTO)."""
    s = {**SISMO_PROYECTO, **(s or {})}
    out = dict(Kd=None, Scs=None, Scd=None, AMS=None, f=None)
    modo = s["modo"]
    if modo == MODOS[2]:
        kh = float(s["kh"])
        txt = f"kh = {kh:.3f} (valor directo)"
    else:
        if modo == MODOS[0]:
            Kd = KD.get(s["sismo"], 0.66)
            Scs = float(s["Scr"]) * float(s["Fa"]) * float(s["Na"])
            Scd = Kd * Scs
            AMS = 0.40 * Scd
            out.update(Kd=Kd, Scs=Scs, Scd=Scd)
            txt = (f"Scs = Scr·Fa·Na = {s['Scr']:g}·{s['Fa']:g}·{s['Na']:g} = {Scs:.3f} g;  Scd = Kd·Scs = "
                   f"{Kd:g}·{Scs:.3f} = {Scd:.3f} g;  AMSd = 0.40·Scd = {AMS:.3f} g")
        else:
            AMS = float(s["AMS"])
            txt = f"AMSd = {AMS:.3f} g (valor dado)"
        kh = float(s["fkh"]) * AMS
        out.update(AMS=AMS, f=float(s["fkh"]))
        txt += f";  kh = f·AMSd = {s['fkh']:g}·{AMS:.3f} = {kh:.3f}"
    kv = float(s["kv_rel"]) * kh
    out.update(kh=kh, kv=kv, texto=txt)
    return out
