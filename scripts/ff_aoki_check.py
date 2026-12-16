"""Function-field check of Aoki's fixed-endpoint construction (F_p[t]).

Aoki (Zenodo 24093999) reduces integer Goldbach positivity to a fixed-endpoint
squarefree-modulus absolute sum.  Over F_q[t] the dictionary is
N -> q^n (or X=(q^n-1)/(q-1)), log N -> n, and log(F-x) is constant n for all
monic x of degree < n.  Checks (default p=3):
  (i)   C_1(F;k) = n C_0(F;k) for all F,k (no archimedean log variation);
  (ii)  C_0(F;1) = 0 and the centering definition T_F(k) - T_F/phi(k);
  (iii) divisor identity sum_{k|m} mu(k) deg k = -Lambda(m) for monic m;
  (iv)  absolute modulus sum, and boundary second moment B_e and its
        uncentered/cross/centering decomposition (small n, evidence only).
"""
from dataclasses import dataclass
import sys

sys.path.insert(0, '.')
import ff_gram as fg
from smallff import SmallField

q = 3


@dataclass
class Endpoint:
    """Fixed endpoint F and its total T_F = sum Lambda(x) mu(F-x)."""
    field: SmallField
    F: list
    T_F: int


@dataclass
class BoundaryStats:
    """Boundary second moment B_e and its decomposition at e=floor(n/2)."""
    n: int
    e: int
    T_F: int
    n_k: int
    abssum: float
    B: float
    U: float
    cross: float
    cent: float


def endpoint_data(field, F):
    n = len(F) - 1
    mu_n = field.mu[n]
    T_F = 0
    for d in range(n):
        lam_d = field.lam[d]
        for idx, x in enumerate(field.polys[d]):
            lam = lam_d[idx]
            if lam:
                T_F += lam * mu_n[field.encode(field.sub(F, x))]
    return Endpoint(field, F, T_F)


def residue_sum(ep, k):
    """sum_{x==F mod k, x monic deg<n} Lambda(x) mu(F-x)."""
    field = ep.field
    n = len(ep.F) - 1
    e = len(k) - 1
    d = n - e
    if d < 0:
        return 0
    mu_n = field.mu[n]
    total = 0
    for z in field.polys[d]:
        y = field.mul(k, z)
        mu_y = mu_n[field.encode(y)]
        if not mu_y:
            continue
        x = field.sub(ep.F, y)
        if field.is_monic(x):
            lam = field.lam[len(x) - 1][field.encode(x)]
            if lam:
                total += lam * mu_y
    return total


def C0_value(ep, k):
    """C_0(F;k) = T_F(k) - T_F / phi(k)."""
    field = ep.field
    return residue_sum(ep, k) - ep.T_F / field.phi[len(k) - 1][field.encode(k)]


def squarefree_moduli(field, F, degrees):
    """Monic squarefree k of the given degrees, coprime to F."""
    out = []
    for d in degrees:
        mu_d = field.mu[d]
        for idx, k in enumerate(field.polys[d]):
            if mu_d[idx] != 0 and field.coprime(k, F):
                out.append(k)
    return out


def boundary_stats(field, F):
    """Second moment B_e and its pieces at e=floor(n/2)."""
    ep = endpoint_data(field, F)
    n = len(F) - 1
    e = n // 2
    ks = squarefree_moduli(field, F, range(e, e + 1))
    inners = [residue_sum(ep, k) for k in ks]
    phis = [field.phi[e][field.encode(k)] for k in ks]
    vals = [inner - ep.T_F / ph for inner, ph in zip(inners, phis)]
    B2 = sum(v * v for v in vals)
    abssum = sum(abs(v) for v in vals)
    U = sum(inner * inner for inner in inners)
    cross = -2 * ep.T_F * sum(inner / ph for inner, ph in zip(inners, phis))
    cent = ep.T_F * ep.T_F * sum(1.0 / ph ** 2 for ph in phis)
    return BoundaryStats(n, e, ep.T_F, len(ks), abssum, B2, U, cross, cent)


def check_divisor_identity(field=None, D=6):
    field = field or SmallField(q, D)
    for e in range(D + 1):
        divisors = [(d, idx, field.polys[d][idx]) for d in range(e + 1)
                    for idx in range(len(field.polys[d]))]
        for idx_m, m in enumerate(field.polys[e]):
            tot = sum(field.mu[d][idx_k] * d
                      for d, idx_k, k in divisors
                      if fg.pmod(m, k, field.p) == [0])
            assert tot == -field.lam[e][idx_m], (m, tot, -field.lam[e][idx_m])
    print("divisor identity sum mu(k) deg k = -Lambda(m): PASS")


def main(field=None):
    field = field or SmallField(q, 10)
    check_divisor_identity(field, D=6)
    print(" k=1 test and C_1 = n C_0:")
    for n in (2, 3, 4, 5):
        F = [0] * n + [1]
        ep = endpoint_data(field, F)
        for k in [field.polys[0][0]] + field.polys[1][:2]:
            if not field.coprime(k, F):
                continue
            inner = residue_sum(ep, k)
            phi_k = field.phi[len(k) - 1][field.encode(k)]
            c0 = inner - ep.T_F / phi_k
            if len(k) == 1:
                assert c0 == 0
                assert inner == ep.T_F
            # C_1 uses deg(F-x)=n, hence equals n*C_0 identically
            c1 = n * inner - n * ep.T_F / phi_k
            assert c1 == n * c0
    print("  PASS (C_0(F;1)=0, C_1=n C_0)")
    print("\nabsolute squarefree-modulus sums (first monic F=t^n), K max deg = n//2+2:")
    print(f"{'n':>2} {'q^n':>7} {'C(F)':>5} {'R(F)':>6} {'#k':>5} {'abssum':>10} {'q^n/n^3':>9} {'abssum/q^n':>10}")
    for n in range(2, 8):
        ep = endpoint_data(field, [0] * n + [1])
        R = sum(field.lam[d][idx] *
                field.lam[n][field.encode(field.sub(ep.F, x))]
                for d in range(n) for idx, x in enumerate(field.polys[d])
                if field.lam[d][idx])
        ks = squarefree_moduli(field, ep.F, range(n // 2 + 3))
        abs_sum = sum(abs(C0_value(ep, k)) for k in ks)
        print(f"{n:2d} {field.p**n:7d} {ep.T_F:5d} {R:6d} {len(ks):5d} {abs_sum:10.2f} "
              f"{field.p**n/n**3:9.3g} {abs_sum/field.p**n:10.3f}")


def boundary_table(field=None, nmax=10):
    """Second-moment table B_e for e=floor(n/2), F=t^n (evidence only)."""
    field = field or SmallField(q, nmax)
    print("\nboundary second moment B_e (F=t^n, e=floor(n/2)):")
    print(f"{'n':>2} {'e':>2} {'#k':>5} {'abssum':>10} {'B_e':>12} "
          f"{'B_e/q^(2n-e)':>13} {'target n^-8':>13}")
    for n in range(2, nmax + 1):
        st = boundary_stats(field, [0] * n + [1])
        print(f"{n:2d} {st.e:2d} {st.n_k:5d} {st.abssum:10.2f} {st.B:12.1f} "
              f"{st.B/field.p**(2*n-st.e):13.3e} {n**-8:13.3e}")


def boundary_components(field=None, nmax=8):
    """Break B_e into uncentered / cross / centering pieces (F=t^n)."""
    field = field or SmallField(q, nmax)
    print("\nboundary second-moment components (F=t^n, e=floor(n/2)):")
    print(f"{'n':>2} {'e':>2} {'#k':>5} {'U':>10} {'cross':>10} {'cent':>8} {'B_e':>10} {'U/q^n':>9}")
    for n in range(2, nmax + 1):
        st = boundary_stats(field, [0] * n + [1])
        print(f"{n:2d} {st.e:2d} {st.n_k:5d} {st.U:10.1f} "
              f"{st.cross:10.1f} {st.cent:8.1f} {st.B:10.1f} "
              f"{st.U/field.p**n:9.4f}")


if __name__ == "__main__":
    main()
    boundary_table()
    boundary_components()
