"""Probe the Lemma BC gap (Lemma 6.1 boundary / coprime restriction).

Checks over F_3[t]:
  (i)   T_F(k) differs from the unrestricted mu(z) sum when (k,z)>1;
  (ii)  for squarefree k, T_F(k)=mu(k)*W(k) with W(k) the (k,z)=1 sum;
  (iii) single-prime recursion B_P(k)=sum_{r>=0} A(k P^r);
  (iv)  multi-prime expansion over tuples of prime powers and the size of
        terms whose coefficient degree exceeds theta'*n;
  (v)   direct linear-form slices S_D = sum Lambda(a+kh) mu(k(Q-h));
  (vi)  parameter-feasibility comparison for delta' = 1-theta'.
Evidence/diagnostics only.
"""
import itertools
import sys

sys.path.insert(0, '.')
import ff_gram as fg
from smallff import SmallField
import ff_aoki_check as A


def A_sum(fld, F, coeff):
    """W_all(coeff) = sum_{w monic deg n-deg coeff, F-coeff*w monic}
    Lambda(F-coeff*w) mu(w)."""
    n = len(F) - 1
    e = len(coeff) - 1
    d = n - e
    if d < 0:
        return 0
    total = 0
    for w in fld.polys[d]:
        y = fld.mul(coeff, w)
        x = fld.sub(F, y)
        if fld.is_monic(x):
            lam = fld.lam[len(x) - 1][fld.encode(x)]
            mw = fld.mu[d][fld.encode(w)]
            if lam and mw:
                total += lam * mw
    return total


def factors_of(fld, k, irr):
    out = []
    x = k
    for P in irr:
        if len(P) - 1 > len(x) - 1:
            break
        while fg.pmod(x, P, fld.p) == [0]:
            out.append(P)
            x, _ = fg.pdivmod(x, P, fld.p)
        if len(x) == 1:
            break
    return out


def multi_series(fld, F, k, primes):
    n = len(F) - 1
    e = len(k) - 1
    max_total = n - e
    ranges = []
    for P in primes:
        r = len(P) - 1
        ranges.append(range(max_total // r + 1))
    terms = []
    for exps in itertools.product(*ranges):
        if sum(r * x for r, x in zip((len(P) - 1 for P in primes), exps)) > max_total:
            continue
        coeff = k
        for P, r in zip(primes, exps):
            for _ in range(r):
                coeff = fld.mul(coeff, P)
        terms.append((len(coeff) - 1, exps, A_sum(fld, F, coeff)))
    return terms


def slice_sums(fld, F, k):
    """S_D = sum_{h in M_D} Lambda(a+kh) mu(k(Q-h)), with F=a+kQ."""
    n = len(F) - 1
    e = len(k) - 1
    d = n - e
    Q, _ = fg.pdivmod(F, k, fld.p)
    rows = []
    for D in range(d):
        total = 0
        for h in fld.polys[D]:
            y = fld.sub(Q, h)
            ky = fld.mul(k, y)
            mu_y = fld.mu[n][fld.encode(ky)]
            if not mu_y:
                continue
            x = fld.sub(F, ky)
            if fld.is_monic(x):
                lam = fld.lam[len(x) - 1][fld.encode(x)]
                if lam:
                    total += lam * mu_y
        rows.append((D, total))
    return rows


def dEH_constant(eta, delta):
    """Assembly formula for the dEH branch (beta->0, epsilon->infty),
    omitting the common field-degree prefactor; used only for relative
    comparison of delta choices."""
    theta = 0.5 + eta
    tp = 1.0 - theta
    ratio = tp / (1.0 - tp)
    alpha = ratio * (1.0 + 1e-8)
    if alpha >= 1.0:
        return None
    b1 = 1.0 + (2.0 + 2.0 * alpha) / (1.0 - alpha)
    b2 = (1.0 + alpha + 2.0 / delta) / (1.0 - alpha)
    return (2.0 * max(b1, b2)) ** 2


def main():
    fld = SmallField(3, 7)
    irr = fg.monic_irreducibles(3, 6)

    print("counterexample F=t^2+1, k=t+1 over F_3[t]:")
    F = [1, 0, 1]
    k = [1, 1]
    ep = A.endpoint_data(fld, F)
    T = A.residue_sum(ep, k)
    mu_k = fld.mu[1][fld.encode(k)]
    # unrestricted mu(z) sum with monic x=F-kz
    un = 0
    n = 2
    for z in fld.polys[n - 1]:
        y = fld.mul(k, z)
        x = fld.sub(F, y)
        if fld.is_monic(x):
            lam = fld.lam[len(x) - 1][fld.encode(x)]
            mz = fld.mu[n - 1][fld.encode(z)]
            if lam and mz:
                un += lam * mz
    print(f"  T_F(k)={T}, mu(k)={mu_k}, sum mu(z)={un}, mu(k)*sum={mu_k*un}")

    # (ii)+(iii)+(iv)
    print("\nprime-power expansion of W(k) (q=3, random/sample F):")
    cases = [
        ([0, 0, 0, 1], [1, 1]),
        ([1, 0, 1, 1], [1, 1]),
        ([0, 0, 0, 0, 1], [2, 0, 1]),  # (t+1)(t+2) over F_3
        ([1, 0, 1, 0, 1], [1, 1]),
        ([1, 0, 1, 0, 1], [2, 0, 1]),
    ]
    for F, k in cases:
        if fld.mu[len(k) - 1][fld.encode(k)] == 0:
            continue
        ep = A.endpoint_data(fld, F)
        T = A.residue_sum(ep, k)
        mu_k = fld.mu[len(k) - 1][fld.encode(k)]
        W = T * mu_k
        primes = factors_of(fld, k, irr)
        terms = multi_series(fld, F, k, primes)
        total = sum(v for _, _, v in terms)
        tail_half = sum(abs(v) for deg, _, v in terms
                        if deg > (len(F) - 1) // 2)
        print(f"  F={F} k={k} primes={len(primes)} T={T} W={W:.1f} "
              f"sum_series={total} terms={len(terms)} tail_deg>n/2={tail_half}")

    # (v) direct linear-form slices for p=3,5
    print("\ndirect linear-form slices S_D = sum_{h in M_D} "
          "Lambda(a+kh) mu(k(Q-h)):")
    for p, n in [(3, 6), (5, 5)]:
        fldp = SmallField(p, max(n, 6))
        F = [0] * n + [1]
        k = [1, 1]  # t+1, coprime to t^n
        ep = A.endpoint_data(fldp, F)
        T = A.residue_sum(ep, k)
        rows = slice_sums(fldp, F, k)
        print(f"  p={p} n={n} F=t^{n} k=t+1 T_F(k)={T} "
              f"slices={[(D, S) for D, S in rows]}")
        ratios = [(D, abs(S), p ** D) for D, S in rows]
        print("    |S_D|/q^D = " +
              ", ".join(f"D={D}:{absS}/{qD}" for D, absS, qD in ratios))

    # (vi) parameter feasibility for replacing tilde delta by delta' < 1-theta'
    print("\nparameter feasibility (dEH branch, common prefactor omitted):")
    etas = [i / 100000 for i in range(1, 2631)]
    old = min((dEH_constant(eta, 0.99), eta) for eta in etas)
    direct_rows = []
    for eta in etas:
        tp = 1.0 - (0.5 + eta)
        c = dEH_constant(eta, tp)
        if c is not None:
            direct_rows.append((c, eta))
    direct = min(direct_rows)
    print(f"  old delta=0.99: min C={old[0]:.1f} at eta={old[1]:.5f}")
    print(f"  direct delta'=1-theta'={1 - (0.5 + direct[1]):.5f}: "
          f"min C={direct[0]:.1f} at eta={direct[1]:.5f}")
    print(f"  relative threshold factor = {direct[0] / old[0]:.3f}")


if __name__ == "__main__":
    main()
