"""Function-field Gram matrix and its top eigenvalue: small cases."""
import numpy as np
import ff_gram as fg
import ff_classmass as fc


def gram(ff, M=60, sig1=1.0/8.0):
    p, n = ff.p, ff.n
    ks, _ = fg.build_odd_characters(ff)
    monics = [list(fg._monic_polys(p, m)) for m in range(n)]
    r1 = p ** (-(0.5 + sig1))       # Re(1/2+s) = 5/8   ->  |u| = q^{-5/8}
    r2 = p ** (-0.5) * np.exp(-1.0 / n)   # Re(1/2+s) = 1/2 + 1/(n log q)
    w = r1 ** (2 * np.arange(M + 1)) + r2 ** (2 * np.arange(M + 1))
    B = np.zeros((len(ks), M + 1), dtype=complex)
    roots_on = []
    for i, k in enumerate(ks):
        c = fg.L_coeffs(ff, k, monics)
        B[i] = fg.power_series_logderiv(c, M)
        # check RH: roots of L(u,chi) all of modulus p^{-1/2}
        rho = np.roots(list(c)[::-1])
        if i == 0:
            roots_on = np.abs(rho)
        else:
            roots_on = np.concatenate([roots_on, np.abs(rho)])
    Bw = B * np.sqrt(w)[None, :]
    G = Bw @ Bw.conj().T
    ev = np.linalg.eigvalsh(G)
    return G, ev, roots_on, ks


def report(p, degs, M=60):
    print(f"q = {p}")
    for n in degs:
        F = None
        for cand in fg._monic_polys(p, n):
            if fg.is_irreducible(cand, p):
                F = cand
                break
        ff = fg.FF(p, F)
        G, ev, ro, ks = gram(ff, M=M)
        h = len(ks)
        tr = ev.sum()
        lmax = ev[-1]
        S = 1.0
        for P in fc.monic_primes(p, 6):
            if len(P) == 1:
                continue
            x = 1.0 / (p ** (len(P) - 1))
            if all(c == 0 for c in fg.pmod(F, P, p)):
                S *= 1.0 / (1.0 - x)
            else:
                S *= (1.0 - 2 * x) / (1.0 - x) ** 2
        Lam = np.sqrt(S) * n ** 1.5 * p ** (-n / 2.0)
        print(f"  n={n} F={F} phi={ff.size} #odd={h}  "
              f"|roots(L)| in [{ro.min():.4f},{ro.max():.4f}] vs q^-1/2={p**-0.5:.4f}")
        print(f"      tr G={tr:.3f}  lmax(G)={lmax:.3f}  eff.rank={tr/lmax:.2f} of {h}"
              f"   ||P_F||=(2/phi)lmax={2*lmax/ff.size:.4f}  "
              f"Lambda_F={Lam:.4f}  ratio={2*lmax/ff.size/Lam:.3f}")


if __name__ == "__main__":
    report(3, [2, 3, 4, 5], M=60)
    report(5, [2, 3], M=60)
