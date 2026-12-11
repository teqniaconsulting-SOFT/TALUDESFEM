"""Validación de TaludesFEM: referencias publicadas y comprobaciones internas. Ejecutar: python validar_taludes.py"""
import numpy as np

from taludes_busqueda import bishop_rapido, buscar_circular, buscar_poligonal
from taludes_le import (Anclaje, Capa, Circulo, Perfil, Poligonal, METODOS, analizar, analizar_metodo, barrido,
                        crear_dovelas, fuerzas_anclajes, F_momentos, _tramo_dentro)
import taludes_anclajes as TA
import taludes_sismo as SIS

OK = True


def chk(nombre, valor, ref, tol, rel=True):
    global OK
    err = abs(valor - ref) / abs(ref) if rel else abs(valor - ref)
    bien = err <= tol
    OK &= bien
    print(f"  [{'OK' if bien else 'FALLA'}] {nombre}: {valor:.4f} (ref {ref:.4f}, error {err * 100 if rel else err:.2f}{'%' if rel else ''})")


print("A) ACADS ejemplo 1(a) (Giam & Donald 1989): talud 2:1, H = 10 m, c' = 3 kPa, φ' = 19.6°, γ = 20 kN/m³")
print("   Referencia: resultados de Slide2 (Rocscience) 0.987 Bishop, 0.986 Spencer, 0.986 GLE, 0.990 Janbu corregido;")
print("   FS de referencia del ACADS = 1.00")
g = np.array([[20, 25], [30, 25], [50, 35], [70, 35]], float)
per = Perfil(g, [Capa("suelo", 3, 19.6, 20, 20, 20.0), Capa("base", 1000, 45, 25, 25, None)])
r = buscar_circular(per, "Spencer", nx=26, ny=20, nR=16)
d, res = analizar(per, r["circulo"], n=60)
chk("Bishop simplificado", res["Bishop simplificado"]["F"], 0.987, 0.01)
chk("Spencer", res["Spencer"]["F"], 0.986, 0.01)
chk("Morgenstern-Price", res["Morgenstern-Price"]["F"], 0.986, 0.01)
chk("Janbu corregido", res["Janbu corregido"]["F"], 0.990, 0.01)
chk("Spencer frente al FS de referencia del ACADS (1.00)", res["Spencer"]["F"], 1.00, 0.02)

print("B) Números de estabilidad de Taylor, arcilla φ = 0 homogénea profunda (Ns = c/(γ·H·FS))")
for beta, ns in ((90, 0.261), (75, 0.219), (60, 0.191)):
    H = 10.0
    run = H / np.tan(np.radians(min(beta, 89.9)))
    gg = np.array([[-60, H], [0, H], [run, 0], [run + 80, 0]], float)
    p2 = Perfil(gg, [Capa("a", 50, 0, 20, 20, None)])
    rr = buscar_circular(p2, "Bishop simplificado", nx=26, ny=20, nR=18, profundidad=3.0)
    chk(f"β = {beta}°: Ns", 50 / (20 * H * rr["F"]), ns, 0.02)

print("C) Coherencias internas")
c = Circulo(*[r["circulo"].xc, r["circulo"].yc, r["circulo"].R])
dd = crear_dovelas(per, c, 40)
Fb = bishop_rapido(dd)
chk("Bishop (formulación general) = Bishop (forma cerrada)", analizar_metodo(dd, "Bishop simplificado")["F"], Fb, 1e-6)
g2 = g.copy(); g2[:, 0] *= -1
p_esp = Perfil(g2[::-1], [Capa("suelo", 3, 19.6, 20, 20, 20.0), Capa("base", 1000, 45, 25, 25, None)])
d2, res2 = analizar(p_esp, Circulo(-c.xc, c.yc, c.R), ["Spencer"], n=40)
d1, res1 = analizar(per, c, ["Spencer"], n=40)
chk("Invariancia al espejo (talud hacia la izquierda)", res2["Spencer"]["F"], res1["Spencer"]["F"], 1e-6)
rm, rs = analizar_metodo(dd, "Morgenstern-Price", "constante"), analizar_metodo(dd, "Spencer")
chk("Morgenstern-Price con f = constante = Spencer", rm["F"], rs["F"], 1e-6)
sp = analizar_metodo(dd, "Spencer")
a = sp["_a"]
e_n, m_, _ = barrido(sp["F"], a, dd, detalle=True)
print(f"  residuos de equilibrio en Spencer: fuerza horizontal {e_n / dd.W.sum():.1e} (·ΣW), momento {m_ / (dd.W.sum() * (dd.x1 - dd.x0)):.1e}")
OK &= abs(e_n / dd.W.sum()) < 1e-8 and abs(m_ / (dd.W.sum() * (dd.x1 - dd.x0))) < 1e-8

print("D) Orden esperado de los métodos en el círculo crítico (Fellenius < Bishop ≈ Spencer; Janbu simp. < Janbu corr.)")
F = {m: res[m]["F"] for m in METODOS}
bien = F["Fellenius"] < F["Bishop simplificado"] and F["Janbu simplificado"] < F["Janbu corregido"] and \
    abs(F["Bishop simplificado"] - F["Spencer"]) / F["Spencer"] < 0.02
OK &= bien
print(f"  [{'OK' if bien else 'FALLA'}] " + ", ".join(f"{k}: {v:.3f}" for k, v in F.items()))

print("E) Agua: el FS debe bajar al subir la freática")
Fs = []
for yw in (None, 28, 31, 34):
    pw = Perfil(g, per.capas, None if yw is None else np.array([[20, yw], [70, yw]], float))
    Fs.append(analizar(pw, r["circulo"], ["Spencer"], n=40)[1]["Spencer"]["F"])
bien = all(Fs[i] > Fs[i + 1] for i in range(3))
OK &= bien
print(f"  [{'OK' if bien else 'FALLA'}] FS = " + ", ".join(f"{x:.3f}" for x in Fs))

print("F) Superficie no circular con un estrato débil delgado (debe dar un FS claramente menor que el círculo)")
g3 = np.array([[0, 10], [20, 10], [40, 0], [90, 0]], float)
cap = [Capa("firme", 20, 30, 19, 20, -2.0), Capa("capa débil", 0, 8, 18, 19, -3.0), Capa("firme", 20, 30, 19, 20, None)]
p3 = Perfil(g3, cap)
rc = buscar_circular(p3, "Spencer", nx=24, ny=18, nR=16, profundidad=2.0)
rp = buscar_poligonal(p3, rc["circulo"], "Spencer")
mejora = 1 - rp["F"] / rc["F"]
bien = rp["F"] <= rc["F"] + 1e-9
OK &= bien
print(f"  [{'OK' if bien else 'FALLA'}] FS circular crítico {rc['F']:.3f};  no circular {rp['F']:.3f} ({mejora * 100:.1f} % menor)")

print("G) Anclajes pretensados")
gA = np.array([[0, 10], [20, 10], [40, 0], [65, 0]], float)
capA = [Capa("a", 15, 22, 18, 19.5, -4.0), Capa("b", 30, 30, 19, 20.5, None)]
aguaA = np.array([[0, 6], [20, 5], [60, 0], [65, 0]], float)
cA = Circulo(34.37, 18.53, 19.36)


def perfil_anc(T, espejo=False, Lf=(12, 10), Lb=8.0):
    gg, aa = gA.copy(), aguaA.copy()
    anc = [Anclaje(26, 7.0, 15, Lf[0], Lb, T, 2.5), Anclaje(33, 3.5, 15, Lf[1], Lb, T, 2.5)]
    if espejo:
        gg[:, 0] *= -1
        gg = gg[::-1]
        aa[:, 0] *= -1
        aa = aa[::-1]
        anc = [Anclaje(-a.xh, a.yh, a.inc, a.Lf, a.Lb, a.T, a.sh) for a in anc]
    pp = Perfil(gg, capA, aa)
    pp.anclajes = anc
    return pp


Fsin = analizar(Perfil(gA, capA, aguaA), cA, ["Spencer"], 60)[1]["Spencer"]["F"]
F0a = analizar(perfil_anc(0.0), cA, ["Spencer"], 60)[1]["Spencer"]["F"]
chk("G1) Anclajes con T = 0 equivalen a no tener anclajes", F0a, Fsin, 1e-9)
dA = crear_dovelas(perfil_anc(500.0), cA, 60)
chk("G2) Bishop con anclajes: forma cerrada = formulación general", bishop_rapido(dA), F_momentos(np.zeros(dA.n + 1), dA, 1.3), 1e-6)
Fa = analizar(perfil_anc(500.0), cA, ["Spencer"], 60)[1]["Spencer"]["F"]
Fb = analizar(perfil_anc(500.0, True), Circulo(-34.37, 18.53, 19.36), ["Spencer"], 60)[1]["Spencer"]["F"]
chk("G3) Invariancia al espejo con anclajes", Fb, Fa, 1e-9)
# equilibrio global con anclajes (Spencer)
dd, rr = analizar(perfil_anc(500.0), cA, ["Spencer"], 60)
det = rr["Spencer"]["det"]
sa_, ca_ = np.sin(dd.alpha), np.cos(dd.alpha)
Nt_, S_ = det["Np"] + dd.ul, det["S"]
Ox, Oy = dd.O
res_fx = abs(np.sum(Nt_ * sa_ - S_ * ca_ + dd.Qx)) / dd.W.sum()
res_fy = abs(np.sum(-dd.W + Nt_ * ca_ + S_ * sa_ + dd.Qy)) / dd.W.sum()
res_m = abs(np.sum(dd.W * (Ox - dd.xm) + (dd.xm - Ox) * Nt_ * ca_ - (dd.yb - Oy) * Nt_ * sa_
                   + S_ * ((dd.xm - Ox) * sa_ + (dd.yb - Oy) * ca_)) + dd.Mq) / (dd.W.sum() * (dd.x1 - dd.x0))
bien = max(res_fx, res_fy, res_m) < 1e-9
OK &= bien
print(f"  [{'OK' if bien else 'FALLA'}] G4) Equilibrio global (ΣFx, ΣFy, ΣM) con anclajes: residuos {res_fx:.1e}, {res_fy:.1e}, {res_m:.1e}")
Ts = [0, 100, 300, 600]
Fs_ = [analizar(perfil_anc(t), cA, ["Spencer"], 60)[1]["Spencer"]["F"] for t in Ts]
bien = all(Fs_[i] < Fs_[i + 1] for i in range(3))
OK &= bien
print(f"  [{'OK' if bien else 'FALLA'}] G5) FS crece con la carga: " + ", ".join(f"{x:.3f}" for x in Fs_))
# G6: comprobación independiente, arcilla φ = 0 (F = c·L·R / momento actuante), un anclaje horizontal-inclinado
gC = np.array([[0, 10], [20, 10], [40, 0], [70, 0]], float)
perC = Perfil(gC, [Capa("arcilla", 40.0, 0.0, 18, 18, None)])
perC.anclajes = [Anclaje(30, 5.0, 20, 15.0, 6.0, 300.0, 2.0)]
cC = Circulo(30.0, 22.0, 24.0)
x0c, x1c = _tramo_dentro(perC, cC)
xx = np.linspace(x0c, x1c, 20001)
Wm = np.trapezoid(18 * (perC.yg(xx) - cC.yb(xx)) * (cC.xc - xx), xx)               # momento de los pesos respecto al centro
th0, th1 = np.arctan2(cC.yb(x0c) - cC.yc, x0c - cC.xc), np.arctan2(cC.yb(x1c) - cC.yc, x1c - cC.xc)
Larc = cC.R * abs(th1 - th0)
fa = fuerzas_anclajes(perC, cC, x0c, x1c, 1.0)[0]
Mq_ = (fa["xq"] - cC.xc) * fa["Qy"] - (fa["yq"] - cC.yc) * fa["Qx"]
Fexp = 40.0 * Larc * cC.R / (Wm + Mq_)
Fc = analizar(perC, cC, ["Bishop simplificado", "Spencer"], 120)[1]
chk("G6) φ = 0 con anclaje: Bishop frente a F = c·L·R/(M_pesos + M_anclaje)", Fc["Bishop simplificado"]["F"], Fexp, 2e-3)
# G7: el factor de adherencia disminuye linealmente dentro del bulbo y es 0 después del extremo
sc0 = TA.distancia_a_superficie(perC, cC, 30, 5.0, 20)
fac = []
for Lf_ in (sc0 + 1.0, sc0 - 1.5, sc0 - 7.0):
    perC.anclajes = [Anclaje(30, 5.0, 20, Lf_, 6.0, 300.0, 2.0)]
    ff_ = fuerzas_anclajes(perC, cC, x0c, x1c, 1.0)
    fac.append(ff_[0]["factor"] if ff_ else 0.0)
bien = abs(fac[0] - 1.0) < 1e-9 and abs(fac[1] - (6.0 - 1.5) / 6.0) < 1e-6 and fac[2] == 0.0
OK &= bien
print(f"  [{'OK' if bien else 'FALLA'}] G7) Factor de aporte: libre = 1, a 1.5 m dentro del bulbo de 6 m = 0.75, tras el extremo = 0 -> "
      + ", ".join(f"{x:.3f}" for x in fac))
# G8: diseño automático
perD = Perfil(np.array([[0, 10], [20, 10], [40, 0], [65, 0]], float), [Capa("a", 8, 22, 18, 19.5, None)])
rD = TA.disenar(perD, dict(sv=3.0, sh=3.0, qs=200.0), 1.5)
okD = rD["ok"] and rD["F"] >= 1.5 - 1e-9
filasD, _ = TA.resumen_anclajes(perD, rD["anclajes"], rD["dp"], rD["circ"])
libres = all(f["Lf"] >= f["s_sup"] + rD["dp"]["margen"] - 0.05 for f in filasD if f["s_sup"] is not None)
rV = buscar_circular(TA.con_anclajes(perD, rD["anclajes"]), "Bishop simplificado", nx=26, ny=20, nR=16)
bien = okD and libres and rV["F"] >= 1.5 - 0.02
OK &= bien
print(f"  [{'OK' if bien else 'FALLA'}] G8) Diseño automático: FS sin anclajes {rD['F0']:.3f}; {len(rD['anclajes'])} anclajes de "
      f"Td = {rD['T']:.0f} kN -> FS {rD['F']:.3f} (verificación con búsqueda fina {rV['F']:.3f}); bulbo más allá de la superficie: {libres}")

print("H) Sismo pseudo-estático (AGIES): kh·W horizontal y kv·W vertical en el centroide de cada dovela")
gH = np.array([[0, 10], [20, 10], [40, 0], [70, 0]], float)
capH = [Capa("a", 12, 28, 19, 19, None)]
supH = Poligonal(np.array([10.0, 40.0]), np.array([10.0, 0.0]))
psi = np.arctan(10 / 30)
WH = 50.0 * 19.0                          # triángulo (10,10)-(20,10)-(40,0): área 50 m², γ = 19 kN/m³
LH = float(np.hypot(30, 10))
for kh_, kv_ in ((0.0, 0.0), (0.15, 0.0), (0.30, 0.0), (0.20, 0.10)):
    Wv = WH * (1 - kv_)
    Fcul = (12 * LH + (Wv * np.cos(psi) - kh_ * WH * np.sin(psi)) * np.tan(np.radians(28))) / (Wv * np.sin(psi) + kh_ * WH * np.cos(psi))
    FH = analizar(Perfil(gH, capH, None, 0.0, kh=kh_, kv=kv_), supH, ["Spencer", "Janbu simplificado"], 60)[1]
    chk(f"H1) Cuña plana (Culmann) kh = {kh_:g}, kv = {kv_:g}: Spencer", FH["Spencer"]["F"], Fcul, 1e-4)
chk("H1b) Cuña plana kh = 0.3: Janbu simplificado", analizar(Perfil(gH, capH, None, 0.0, kh=0.3), supH, ["Janbu simplificado"], 60)[1]["Janbu simplificado"]["F"],
    (12 * LH + (WH * np.cos(psi) - 0.3 * WH * np.sin(psi)) * np.tan(np.radians(28))) / (WH * np.sin(psi) + 0.3 * WH * np.cos(psi)), 1e-4)
# H2: arcilla φ = 0, círculo: F = c·L·R / (ΣW·(Ox − x) + kh·ΣW·(Oy − yc))
cH = Circulo(35, 28, 30)
perH = Perfil(gH, [Capa("arcilla", 40, 0, 18, 18, None)], None, 0.0, kh=0.20)
dH = crear_dovelas(perH, cH, 200)
OxH, OyH = dH.O
FexH = np.sum(dH.c * dH.l) * cH.R / (np.sum(dH.W * (OxH - dH.xm)) + 0.20 * np.sum(dH.W * (OyH - 0.5 * (dH.yb + dH.yt))))
rH = analizar(perH, cH, ["Bishop simplificado", "Fellenius", "Spencer"], 200)[1]
chk("H2) φ = 0 con kh = 0.2: Bishop frente al equilibrio de momentos", rH["Bishop simplificado"]["F"], FexH, 1e-3)
chk("H2b) φ = 0 con kh = 0.2: Spencer frente al equilibrio de momentos", rH["Spencer"]["F"], FexH, 1e-3)
chk("H2c) φ = 0 con kh = 0.2: Fellenius (momentos) frente al equilibrio de momentos", rH["Fellenius"]["F"], FexH, 1e-3)
# H3: invariancia al espejo, equilibrio global y monotonía
perS = Perfil(np.array([[0, 10], [20, 10], [40, 0], [70, 0]], float), [Capa("a", 8, 22, 18, 19.5, None)], None, 0.0, kh=0.2)
perSm = perS.espejo()
cS = Circulo(30, 26, 24)
cSm = Circulo(-30, 26, 24)
chk("H3) Invariancia al espejo con sismo (Spencer)", analizar(perSm, cSm, ["Spencer"], 80)[1]["Spencer"]["F"],
    analizar(perS, cS, ["Spencer"], 80)[1]["Spencer"]["F"], 1e-6)
dS, rS = analizar(perS, cS, ["Spencer"], 80)
det = rS["Spencer"]["det"]
sa_, ca_ = np.sin(dS.alpha), np.cos(dS.alpha)
Nt_, S_ = det["Np"] + dS.ul, det["S"]
fx = abs(np.sum(Nt_ * sa_ - S_ * ca_ + dS.Qx)) / dS.W.sum()
fy = abs(np.sum(-dS.W + Nt_ * ca_ + S_ * sa_ + dS.Qy)) / dS.W.sum()
OxS, OyS = dS.O
mm = abs(np.sum(dS.W * (OxS - dS.xm) + (dS.xm - OxS) * Nt_ * ca_ - (dS.yb - OyS) * Nt_ * sa_
                + S_ * ((dS.xm - OxS) * sa_ + (dS.yb - OyS) * ca_)) + dS.Mq) / (dS.W.sum() * (dS.x1 - dS.x0))
bien = max(fx, fy, mm) < 1e-9
OK &= bien
print(f"  [{'OK' if bien else 'FALLA'}] H4) Equilibrio global con sismo: residuos {fx:.1e}, {fy:.1e}, {mm:.1e}")
Fk = [analizar(Perfil(perS.ground, perS.capas, None, 0.0, kh=k_), cS, ["Spencer"], 60)[1]["Spencer"]["F"] for k_ in (0, 0.1, 0.2, 0.3)]
bien = all(Fk[i] > Fk[i + 1] for i in range(3))
OK &= bien
print(f"  [{'OK' if bien else 'FALLA'}] H5) FS decrece al aumentar kh: " + ", ".join(f"{x:.3f}" for x in Fk))
# H6: parámetros AGIES
q = SIS.calcular(dict(modo=SIS.MODOS[0], sismo="Severo (5 % en 50 años)", Scr=1.5, Fa=1.0, Na=1.0, fkh=0.5))
chk("H6) AGIES: Scs = 1.5 g, Kd = 0.80 -> Scd = 1.20 g -> AMSd = 0.40·Scd = 0.48 g -> kh = 0.5·AMSd", q["kh"], 0.5 * 0.40 * 0.80 * 1.5, 1e-12)
# H7: el diseño de anclajes con sismo cumple FS sísmico
perQ = Perfil(np.array([[0, 10], [20, 10], [40, 0], [65, 0]], float), [Capa("a", 8, 22, 18, 19.5, None)], None, 0.0, kh=0.15)
FQ0 = buscar_circular(perQ, "Bishop simplificado", **TA.BUSQ_RAPIDA)["F"]
rQ = TA.disenar(perQ, dict(sv=3.0, sh=3.0, qs=200.0), 1.10)
rQv = buscar_circular(TA.con_anclajes(perQ, rQ["anclajes"]), "Bishop simplificado", nx=26, ny=20, nR=16)
bien = rQ["ok"] and rQv["F"] >= 1.10 - 0.02
OK &= bien
print(f"  [{'OK' if bien else 'FALLA'}] H7) Diseño de anclajes con sismo (kh = 0.15, FS requerido 1.10): FS sin anclajes {FQ0:.3f}; "
      f"{len(rQ['anclajes'])} anclajes de Td = {rQ['T']:.0f} kN -> FS {rQ['F']:.3f} (verificación fina {rQv['F']:.3f})")

print("\nRESULTADO GLOBAL:", "TODO CORRECTO" if OK else "HAY FALLAS")
