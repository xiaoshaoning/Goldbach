#!/usr/bin/env python3
"""Toy two-fiber non-topological cross differential on genuine order complexes.

Choose Q=t^3+t^2 over F_3 and two slices h,h' with:
  f=Q-h squarefree with 3 prime factors -> Delta(P_f) ~ S^1;
  f'=Q-h' squarefree with 2 prime factors -> Delta(P_{f'}) ~ S^0.
Build the actual augmented simplicial chain complexes (including degree -1
C_{-1}=Q), and define a degree -1 chain map phi: F_f -> F_{f'}[1] by mapping
one edge of the S^1 cycle to the reduced 0-cycle (1,-1) of S^0 (and other
edges to 0).  Then d_total = diag(d_f,d_f') + phi satisfies d_total^2=0.
Compute homology dimensions before/after: Euler characteristic is unchanged
but the two top homology classes cancel.
Finite diagnostic only; this is a non-topological chain-map toy model, not
an arithmetic construction uniform in Q,D.
"""
import sympy as sp

from smallff import SmallField
from ff_local_complex_probe import factor_monic
import ff_gram as fg


def proper_divisors(f, sf, irr, p):
    facs = factor_monic(f, irr, p)
    exps = [e for _, e in facs]
    polys = [P for P, _ in facs]
    import itertools
    out = []
    for tup in itertools.product(*[range(e + 1) for e in exps]):
        if all(k == 0 for k in tup) or all(tup[i] == exps[i] for i in range(len(exps))):
            continue
        prod = [1]
        for P, k in zip(polys, tup):
            for _ in range(k):
                prod = sf.mul(prod, P)
        out.append(tuple(prod))
    return out


def build_order_complex(f, sf, irr, p):
    """Return C0 vertices, C1 comparable pairs, boundary matrices d0,d1."""
    V = proper_divisors(f, sf, irr, p)
    edges = []
    for a in V:
        for b in V:
            if a == b:
                continue
            if len(a) <= len(b):
                _, r = fg.pdivmod(list(b), list(a), p)
                if fg.ptrim(r) == [0] and len(a) < len(b):
                    edges.append((a, b))
    # C0 vertices, C1 edges, C_-1 one augmentation
    idx = {v: i for i, v in enumerate(V)}
    n0, n1 = len(V), len(edges)
    d0 = sp.zeros(1, n0) if n0 else sp.zeros(1, 0)
    if n0:
        d0 = sp.Matrix([[1] * n0])
    d1 = sp.zeros(n0, n1)
    for j, (a, b) in enumerate(edges):
        d1[idx[b], j] += 1
        d1[idx[a], j] -= 1
    return V, edges, d0, d1


def hom_dims(dim_minus1, dim0, dim1, d0, d1):
    def rank(M):
        return 0 if M.rows == 0 or M.cols == 0 else int(M.rank())
    r0 = rank(d0)
    r1 = rank(d1)
    h_minus1 = dim_minus1 - r0
    h0 = dim0 - r0 - r1
    h1 = dim1 - r1
    return h_minus1, h0, h1


def main():
    p = 3
    sf = SmallField(p, 3)
    irr = fg.monic_irreducibles(p, 3)
    Q = [0, 0, 1, 1]  # t^3 + t^2 over F_3
    h = [0, 1, 1]     # t^2+t
    h2 = [0, 2, 1]    # t^2+2t
    f = sf.sub(Q, h)
    f2 = sf.sub(Q, h2)
    facs = factor_monic(f, irr, p)
    facs2 = factor_monic(f2, irr, p)
    print("Q=", Q, "h=", h, "f=", f, "factors f:", [(P, e) for P, e in facs])
    print("h'=", h2, "f'=", f2, "factors f':", [(P, e) for P, e in facs2])
    assert all(e == 1 for _, e in facs) and len(facs) == 3
    assert all(e == 1 for _, e in facs2) and len(facs2) == 2
    V1, E1, d0A, d1A = build_order_complex(f, sf, irr, p)
    V2, E2, d0B, d1B = build_order_complex(f2, sf, irr, p)
    print("fiber A: C_-1=1, C0=", len(V1), "C1=", len(E1))
    print("fiber B: C_-1=1, C0=", len(V2), "C1=", len(E2))
    hA = hom_dims(1, len(V1), len(E1), d0A, d1A)
    hB = hom_dims(1, len(V2), len(E2), d0B, d1B)
    print("direct sum homology (H_-1,H0,H1): A=", hA, "B=", hB)
    # Build phi1: C1(A) -> C0(B), degree -1.
    # Each column maps to a cycle of B (sum coeffs =0); choose one edge of
    # the A cycle to map to (1,-1) (assuming V2 has two vertices).
    assert len(V2) == 2
    phi1 = sp.zeros(len(V2), len(E1))
    if E1:
        phi1[0, 0] = 1
        phi1[1, 0] = -1
    # phi0: C0(A) -> C_-1(B)=Q, zero
    phi0 = sp.zeros(1, len(V1))
    # verify chain-map sign condition d_B phi1 + phi0 d_A = 0
    cond1 = d0B * phi1 + phi0 * d1A
    # verify directly total differential square
    # degrees: -1: dims A1+B1 = 1+1; 0: A0+B0; 1: A1+B1
    nm1 = 1 + 1
    n0 = len(V1) + len(V2)
    n1 = len(E1) + len(E2)
    # d_total: C1 -> C0 is block [[d1A,0],[phi1,d1B]]
    dt1 = sp.zeros(n0, n1)
    dt1[:len(V1), :len(E1)] = d1A
    dt1[len(V1):, :len(E1)] = phi1
    dt1[len(V1):, len(E1):] = d1B
    # d_total: C0 -> C_-1 block [[d0A,0],[phi0,d0B]]
    dt0 = sp.zeros(nm1, n0)
    dt0[:1, :len(V1)] = d0A
    dt0[1:, :len(V1)] = phi0
    dt0[1:, len(V1):] = d0B
    # check dt0*dt1=0
    square = dt0 * dt1
    print("phi chain-map condition d_B phi1 + phi0 d_A =",
          all(x == 0 for x in cond1))
    print("total differential square zero:", square == sp.zeros(nm1, n1))
    hTot = hom_dims(nm1, n0, n1, dt0, dt1)
    hDirect = (hA[0] + hB[0], hA[1] + hB[1], hA[2] + hB[2])
    print("homology direct (H_-1,H0,H1)=", hDirect)
    print("homology with cross phi (H_-1,H0,H1)=", hTot)
    e_direct = (-1) ** (-1) * hDirect[0] + hDirect[1] * (-1) ** 0 + hDirect[2] * (-1) ** 1
    e_tot = (-1) ** (-1) * hTot[0] + hTot[1] * (-1) ** 0 + hTot[2] * (-1) ** 1
    print("Euler direct=", e_direct, "Euler cross=", e_tot)
    print("(Toy chain map cancels two sphere classes while preserving Euler; "
          "uniform arithmetic choice of phi remains open.)")


if __name__ == "__main__":
    main()
