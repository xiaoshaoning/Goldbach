"""Special-structure and variance diagnostics for discriminant cohomology.

Part A: extend Newton normalized-volume data for Disc(Q-h) and check whether
the per-dimension base nv^(1/D) stays bounded or grows with d.
Part B: exhaustive moments of S(Q)=sum_{h in M_D} mu(Q-h) over all monic Q
of degree d over F_p; compare to random-sign variance/kurtosis.
Evidence only; no asymptotic proof.
"""
import sys

sys.path.insert(0, '.')
from smallff import SmallField
from cohomology_newton_probe import newton_data


def newton_extension():
    print("Newton normalized-volume base nv^(1/D) for Disc(Q-h):")
    print(f"{'d':>2} {'D':>2} {'terms':>6} {'deg':>4} {'nv':>10} "
          f"{'nv^(1/D)':>9} {'crude/nv':>9}")
    for d in range(3, 8):
        for D in range(1, min(d - 1, 5) + 1):
            terms, deg, nv = newton_data(d, D)
            crude = (2 * d - 2) ** D
            print(f"{d:2d} {D:2d} {terms:6d} {deg:4d} {nv:10.1f} "
                  f"{nv ** (1.0 / D):9.3f} {crude / nv:9.2f}")


def variance_table(p, dmax):
    field = SmallField(p, dmax)
    print(f"\nF_{p}[t] moments of S(Q)=sum_{{h in M_D}} mu(Q-h) "
          f"over all monic Q degree d:")
    print(f"{'d':>2} {'D':>2} {'#Q':>5} {'mean':>7} {'max|S|/q^(D/2)':>14} "
          f"{'E[S2]/nz':>9} {'E[S4]/nz2':>10} {'P(S=0)':>7}")
    for d in range(3, dmax + 1):
        for D in range(1, d):
            Qs = field.polys[d]
            hs = field.polys[D]
            vals = []
            nzs = []
            for Q in Qs:
                S = 0
                nz = 0
                for h in hs:
                    f = field.sub(Q, h)
                    mu = field.mu[d][field.encode(f)]
                    S += mu
                    if mu:
                        nz += 1
                vals.append(S)
                nzs.append(nz)
            nQ = len(vals)
            mean = sum(vals) / nQ
            E2 = sum(v * v for v in vals) / nQ
            E4 = sum(v ** 4 for v in vals) / nQ
            avg_nz = sum(nzs) / nQ
            max_abs = max(abs(v) for v in vals)
            zero_frac = sum(1 for v in vals if v == 0) / nQ
            scale = p ** (D / 2.0)
            e2nz = E2 / avg_nz if avg_nz else float('nan')
            e4nz2 = E4 / (avg_nz ** 2) if avg_nz else float('nan')
            print(f"{d:2d} {D:2d} {nQ:5d} {mean:7.2f} "
                  f"{max_abs / scale:14.3f} {e2nz:9.3f} "
                  f"{e4nz2:10.3f} {zero_frac:7.3f}")


if __name__ == "__main__":
    newton_extension()
    variance_table(3, 5)
    variance_table(5, 4)
    variance_table(7, 4)
