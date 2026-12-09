"""
taludes_busqueda.py - Búsqueda de la superficie de falla crítica (menor factor de seguridad).

  * Circular: malla de centros × radios (con Bishop simplificado en forma cerrada, muy rápido) y
    afinamiento con Nelder-Mead usando el método pedido.
  * No circular: polilínea de m puntos que parte del círculo crítico y se optimiza (Powell).
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import minimize

from taludes_le import (Circulo, Poligonal, crear_dovelas, analizar_metodo, fellenius, _tramo_dentro)


def bishop_rapido(d, F=None, it=60):
    """Bishop simplificado por iteración de punto fijo (forma cerrada); None si no converge."""
    sa, ca = np.sin(d.alpha), np.cos(d.alpha)
    den = np.sum(d.W * sa) + (d.Mq / d.sup.R if d.Mq else 0.0)     # el momento de los anclajes reduce el actuante
    if den <= 1e-9:
        return None
    b = d.l * ca
    num0 = d.c * b + (d.W - d.Qy - d.ul * ca) * d.tphi
    F = F or max(fellenius(d), 0.3)
    for _ in range(it):
        ma = ca + sa * d.tphi / F
        if np.any(ma <= 0.2):
            return None
        Fn = np.sum(num0 / ma) / den
        if abs(Fn - F) < 1e-9:
            return float(Fn)
        F = Fn
    return float(F)


def _F_de(perfil, sup, metodo, n):
    d = crear_dovelas(perfil, sup, n)
    if d is None:
        return None, None
    if metodo == "Bishop simplificado":
        F = bishop_rapido(d)
        return (F, d) if F is not None else (None, d)
    r = analizar_metodo(d, metodo)
    return r["F"], d


def zona_talud(perfil):
    g = perfil.ground
    ymax, ymin = g[:, 1].max(), g[:, 1].min()
    pend = np.abs(np.diff(g[:, 1])) > 1e-9
    if pend.any():
        idx = np.where(pend)[0]
        xa, xb = g[idx.min(), 0], g[idx.max() + 1, 0]
    else:
        xa, xb = g[0, 0], g[-1, 0]
    return xa, xb, ymin, ymax


def buscar_circular(perfil, metodo="Bishop simplificado", nx=18, ny=14, nR=12, n=30, profundidad=1.5,
                    refinar=True, n_final=40, callback=None, cancelar=None):
    """Devuelve dict(F, circulo, malla=(xc, yc, Fmin), tabla=[(F,xc,yc,R)...]) o None."""
    xa, xb, ymin, ymax = zona_talud(perfil)
    H = max(ymax - ymin, 1e-3)
    xs = np.linspace(xa - 1.0 * H, xb + 1.0 * H, nx)
    ys = np.linspace(ymax + 0.25 * H, ymax + 2.5 * H, ny)
    yt = np.linspace(ymin - profundidad * H, ymin + 0.6 * H, nR)       # cota del punto más bajo
    Fm = np.full((ny, nx), np.nan)
    best = (np.inf, None)
    mejorR = {}
    for iy, yc in enumerate(ys):
        if cancelar is not None and cancelar():
            return None
        for ix, xc in enumerate(xs):
            for ylow in yt:
                R = yc - ylow
                if R <= 0:
                    continue
                F, d = _F_de(perfil, Circulo(xc, yc, R), "Bishop simplificado", n)
                if F is None or F <= 0.05:
                    continue
                if not np.isfinite(Fm[iy, ix]) or F < Fm[iy, ix]:
                    Fm[iy, ix] = F
                    mejorR[(iy, ix)] = (F, (xc, yc, R))
                if F < best[0]:
                    best = (F, (xc, yc, R))
        if callback is not None:
            callback(iy + 1, ny)
    if best[1] is None:
        return None
    x0 = np.array(best[1])
    if refinar:
        def obj_de(met):
            def obj(v):
                if v[2] <= 0.1:
                    return 1e3
                F, _ = _F_de(perfil, Circulo(*v), met, n)
                return 1e3 if F is None or F <= 0.05 else F
            return obj
        opts = lambda: dict(xatol=1e-3 * H, fatol=1e-6, initial_simplex=_simplex(x0, 0.05 * H), maxiter=250)
        obj = obj_de("Bishop simplificado")
        cands = sorted(mejorR.values(), key=lambda t: t[0])[:4]       # los 4 mejores centros de la malla
        fbest = obj(x0)
        for _, c0 in cands:
            c0 = np.array(c0)
            sol = minimize(obj, c0, method="Nelder-Mead",
                           options=dict(xatol=1e-3 * H, fatol=1e-7, initial_simplex=_simplex(c0, 0.06 * H), maxiter=400))
            if sol.fun < fbest:
                fbest, x0 = sol.fun, sol.x
        if metodo != "Bishop simplificado":
            obj = obj_de(metodo)
            f0 = obj(x0)
            if f0 < 1e3:
                sol = minimize(obj, x0, method="Nelder-Mead", options=opts())
                if sol.fun < f0:
                    x0 = sol.x
    circ = Circulo(*x0)
    F, d = _F_de(perfil, circ, metodo, n_final)
    return dict(F=F, circulo=circ, malla=(xs, ys, Fm), metodo=metodo)


def _simplex(x0, s):
    S = np.vstack([x0] + [x0 + s * np.eye(len(x0))[i] for i in range(len(x0))])
    return S


def buscar_poligonal(perfil, circ, metodo="Spencer", m=9, m2=13, n=40, n_final=120, cancelar=None):
    """Optimiza una superficie poligonal partiendo del círculo crítico: primero con m vértices (varios arranques)
    y luego se afina con m2 vértices. Devuelve dict(F, superficie) o None."""
    rng_ = _tramo_dentro(perfil, circ)
    if rng_ is None:
        return None
    x0, x1 = rng_
    L = x1 - x0
    xmin, xmax = perfil.ground[0, 0], perfil.ground[-1, 0]
    H = max(perfil.ground[:, 1].max() - perfil.ground[:, 1].min(), 1.0)

    def armar(v, mm):
        xe0, xe1 = v[0], v[1]
        if not (xmin <= xe0 < xe1 <= xmax) or xe1 - xe0 < 0.2 * L:
            return None
        xs = np.linspace(xe0, xe1, mm)
        ys = np.concatenate([[float(perfil.yg(xe0))], v[2:], [float(perfil.yg(xe1))]])
        return Poligonal(xs, ys)

    def obj_m(mm):
        def obj(v):
            if cancelar is not None and cancelar():
                return 1e3
            sup = armar(v, mm)
            if sup is None:
                return 1e3
            d = crear_dovelas(perfil, sup, n)
            if d is None or np.any(d.yt - d.yb < 0.02):
                return 1e3
            r = analizar_metodo(d, metodo)
            if r["F"] is None or r["F"] <= 0.05:
                return 1e3
            pen = 0.0
            if r["det"] is not None:
                if np.any(r["det"]["Np"] < 0):
                    pen += 5.0 * float(np.sum(np.minimum(r["det"]["Np"], 0) ** 2) ** 0.5 / d.W.sum())
                if "E" in r["det"] and np.any(r["det"]["E"] < 0):
                    pen += 5.0 * float(np.sum(np.minimum(r["det"]["E"], 0) ** 2) ** 0.5 / d.W.sum())
            return r["F"] + pen
        return obj

    def desde_circulo(mm):
        xs0 = np.linspace(x0, x1, mm)
        ys0 = circ.yb(xs0)
        return np.concatenate([[x0, x1], ys0[1:-1]])

    obj = obj_m(m)
    base = desde_circulo(m)
    rng = np.random.default_rng(1)
    arranques = [base]
    for f in (-0.12, 0.10):                      # más profundo / más somero
        v = base.copy()
        v[2:] = v[2:] + f * H * np.sin(np.linspace(0, np.pi, m)[1:-1])
        arranques.append(v)
    for _ in range(2):
        v = base.copy()
        v[2:] = v[2:] + 0.06 * H * rng.standard_normal(m - 2)
        arranques.append(v)
    best, fbest = base, obj(base)
    for v0 in arranques:
        if cancelar is not None and cancelar():
            break
        if obj(v0) >= 1e3:
            continue
        sol = minimize(obj, v0, method="Powell", options=dict(xtol=1e-3, ftol=1e-7, maxiter=2000))
        if sol.fun < fbest - 1e-9:
            best, fbest = sol.x, sol.fun
    sup = armar(best, m)
    mm = m
    if m2 and m2 > m and sup is not None and not (cancelar is not None and cancelar()):
        xs2 = np.linspace(best[0], best[1], m2)
        ys2 = np.interp(xs2, sup.xs, sup.ys)
        v2 = np.concatenate([[best[0], best[1]], ys2[1:-1]])
        obj2 = obj_m(m2)
        f2 = obj2(v2)
        if f2 < 1e3:
            sol = minimize(obj2, v2, method="Powell", options=dict(xtol=1e-3, ftol=1e-7, maxiter=2000))
            if min(sol.fun, f2) < fbest - 1e-9:
                best = sol.x if sol.fun < f2 else v2
                sup, mm = armar(best, m2), m2
    if sup is None:
        return None
    d = crear_dovelas(perfil, sup, n_final)
    if d is None:
        return None
    r = analizar_metodo(d, metodo)
    return dict(F=r["F"], superficie=sup, metodo=metodo)
