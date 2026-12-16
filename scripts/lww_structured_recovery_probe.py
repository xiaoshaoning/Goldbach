#!/usr/bin/env python3
"""Finite structured LWW W recovery probe using exact residue modulus P.

Uses small prime bands P1={5}, P2={7,11}, P=385, computes exact
m_W = average_{(a,P)=1} W(a+h) over reduced residues, normalized Wbar=W/m_W,
and evaluates T3*Wbar on the small Type II determinant sum.
Finite diagnostic only.
"""

from math import log
from math import gcd
from numeric_utils import sieve_mu_lam_spf



def main() -> None:
    N = 10000
    K = 40
    h = 2
    U = 6
    V = 6
    P1 = [5]
    P2 = [7, 11]
    Pmod = 5 * 7 * 11
    V1 = sum(1.0 / p for p in P1)
    V2 = sum(1.0 / p for p in P2)
    mu, lam, spf = sieve_mu_lam_spf(N + h)
    cV = [0.0] * (N + 1)
    for d in range(V + 1, N + 1):
        if lam[d]:
            for mlt in range(d, N + 1, d):
                cV[mlt] += lam[d]

    def omega(n, P):
        return sum(1 for p in P if n % p == 0)

    def Wraw(n, rho):
        val = 1.0
        for P, Vi in ((P1, V1), (P2, V2)):
            w = omega(n, P)
            if w == 0:
                return 0.0
            val *= (rho ** (w - 1)) * w / Vi
        return val

    def divisors(n):
        ds = [1]
        m = n
        while m > 1:
            p = spf[m]
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            new = []
            pe = 1
            for _ in range(e + 1):
                for d in ds:
                    new.append(d * pe)
                pe *= p
            ds = new
        return ds

    # collect T3 terms
    terms = []
    for k in range(1, K + 1):
        maxm = (N + h) // k
        for m in range(1, maxm + 1):
            n = k * m - h
            if n <= 2 or mu[m] == 0:
                continue
            base = mu[m] * log(m)
            for d in divisors(n):
                if d <= U:
                    continue
                ell = n // d
                if ell <= V:
                    continue
                md = mu[d]
                if md == 0:
                    continue
                cv = cV[ell]
                if cv == 0:
                    continue
                terms.append((m, ell, md * cv * base))
    total = sum(t for _, _, t in terms)
    print(f"N={N},K={K},h={h},U=V={U},P={Pmod},terms={len(terms)},T3={total:.4f}")
    reduced = [a for a in range(Pmod) if gcd(a, Pmod) == 1]
    print("rho    m_W       mean(Wbar)  var(Wbar)  T3Wbar(m)/T3  T3Wbar(ell)/T3")
    for rho in (0.2, 0.5, 0.8):
        vals = [Wraw((a + h) % Pmod if (a + h) % Pmod != 0 else Pmod, rho)
                for a in reduced]
        mW = sum(vals) / len(vals)
        wb = [v / mW for v in vals]
        mean = sum(wb) / len(wb)
        var = sum((x - mean) ** 2 for x in wb) / len(wb)
        twm = sum(t * Wraw(m, rho) / mW for m, _, t in terms)
        twl = sum(t * Wraw(ell, rho) / mW for _, ell, t in terms)
        print(f"{rho:4.1f}  {mW:8.4f}  {mean:9.4f}  {var:9.4f}  "
              f"{twm/total:13.4f}  {twl/total:14.4f}")
    print("(finite diagnostic only)")


if __name__ == "__main__":
    main()
