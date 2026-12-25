"""Benchmark tables for i3322-lab (exact unless marked float)."""
import time
from fractions import Fraction as F
from math import acos, degrees, sqrt

from i3322.core import (
    ablation_census, box_certificate, deterministic_census,
    deterministic_value, dot, efficiency_value, embedded_value,
    noise_threshold, optimal_bloch, partially_entangled_value,
    qubit_value, rational_sphere_points, s_float, s_value_sq_terms,
)


def table1():
    print("== 1. Deterministic census (local bound) ==")
    c = deterministic_census()
    print("dist:", {str(k): v for k, v in sorted(c["dist"].items())})
    print("max:", c["max"], "maximizers:", len(c["maximizers"]), "/ 64")


def table2():
    print("== 2. Optimal qubit family (exact Q(sqrt3)) ==")
    for c, s in [(F(0), F(1)), (F(3, 5), F(4, 5)), (F(5, 13), F(12, 13)),
                 (F(1), F(0)), (F(-7, 25), F(24, 25))]:
        a, bt = optimal_bloch(c, s)
        print(f"a3=(0,{c},{s})  I={qubit_value(a, bt)}  "
              f"col_sq={s_value_sq_terms(a)}")


def table3():
    print("== 3. Reduced bound f(u)=2sqrt(u+1)+sqrt(4-u), u=|a1+a2|^2 ==")
    for u in [F(0), F(1), F(2), F(3), F(7, 2), F(4)]:
        f = 2 * sqrt(float(u) + 1) + sqrt(4 - float(u))
        print(f"u={u}  f={f:.6f}  I_max(u)={-1 + f / 4:.6f}  "
              f"cert_residual_(u-3)^2={(u - 3) ** 2}")


def table4():
    print("== 4. Interval-box certificate g(u,w) <= 5+eps (own) ==")
    for eps in [F(1, 10), F(1, 20), F(1, 50)]:
        boxes, worst = box_certificate(eps)
        print(f"eps={eps}  boxes={boxes}  worst_bound={float(worst):.6f}")


def table5():
    print("== 5. Rational Bloch sphere census (float S, max 5) ==")
    for denom in [2, 3]:
        pts = rational_sphere_points(denom)
        best = 0.0
        for a1 in pts:
            for a2 in pts:
                for a3 in pts:
                    v = s_float([[float(x) for x in a]
                                 for a in (a1, a2, a3)])
                    best = max(best, v)
        print(f"denom={denom}  points={len(pts)}  triples={len(pts) ** 3}"
              f"  best_S={best:.6f}  best_I={-1 + best / 4:.6f}")


def table6():
    print("== 6. Partially entangled, optimal directions: I=lambda-3/4 ==")
    for delta, lam in [(F(0), F(1)), (F(7, 25), F(24, 25)),
                       (F(5, 13), F(12, 13)), (F(3, 5), F(4, 5)),
                       (F(20, 29), F(21, 29)), (F(1), F(0))]:
        v = partially_entangled_value(delta, lam)
        print(f"delta={delta} lambda={lam}  I={v}  deficit={F(1, 4) - v.p}")


def table7():
    print("== 7. Qutrit block embedding I=(1-eps)/4+eps*D ==")
    c = deterministic_census()
    print("D distribution:", {str(k): v for k, v in sorted(c["dist"].items())})
    for eps in [F(1, 100), F(1, 10), F(1, 2)]:
        vals = [embedded_value(eps,
                               tuple((m >> i) & 1 for i in range(3)),
                               tuple((m >> (3 + j)) & 1 for j in range(3)))
                for m in range(64)]
        print(f"eps={eps}  max={max(vals)}  min={min(vals)}  "
              f"at_quarter={sum(1 for v in vals if v == F(1, 4))}")


def table8():
    print("== 8. White-noise visibility thresholds ==")
    print("v=1/4, target 0   : p >", noise_threshold())
    print("v=1/4+6e-5 (author d=12), target 1/4: p >",
          noise_threshold(F(25006, 100000), F(1, 4)),
          float(noise_threshold(F(25006, 100000), F(1, 4))))
    print("v=1/4-1e-4 (author open chains <=11), target 0: p >",
          noise_threshold(F(2499, 10000)))


def table9():
    print("== 9. Detector efficiency (no-click = 0) ==")
    for eta in [F(4, 5), F(8, 9), F(9, 10), F(19, 20), F(1)]:
        print(f"eta={eta}  I={efficiency_value(eta, eta)}")
    print("eta_A=1 needs eta_B > 2/3; eta_B=1 needs eta_A > 6/7")


def table10():
    print("== 10. Ablations + norm threshold ==")
    ab = ablation_census()
    for key in sorted(ab):
        if ab[key] != 0:
            print("breaks local bound:", key, "max", ab[key])
    print("all other single flips/zeros keep deterministic max 0")
    cosang = 1 - 2 * 0.6196 ** 2
    print(f"author norm threshold 0.6196 <-> Bloch angle "
          f"{degrees(acos(cosang)):.2f} deg; optimal strategy angle "
          f"60 deg (norm 1/2)")


if __name__ == "__main__":
    t0 = time.time()
    for fn in [table1, table2, table3, table4, table5, table6, table7,
               table8, table9, table10]:
        fn()
    print(f"total {time.time() - t0:.1f}s")
