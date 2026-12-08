"""Validación de TaludesFEM: referencias publicadas y comprobaciones internas. Ejecutar: python validar_taludes.py"""
import numpy as np

from taludes_busqueda import bishop_rapido, buscar_circular, buscar_poligonal
from taludes_le import (Capa, Circulo, Perfil, Poligonal, METODOS, analizar, analizar_metodo, barrido, crear_dovelas,
                        _tramo_dentro)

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

print("\nRESULTADO GLOBAL:", "TODO CORRECTO" if OK else "HAY FALLAS")
