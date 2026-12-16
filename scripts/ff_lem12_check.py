"""Numerical enforcer for FF-Lemmas 1 and 2 (F_3[t], rho <= 8).

Lemma 1:  sum_{deg d<=rho} mu(d)/phi(d) * (rho - deg d)  ->  K_F
          sum_{deg d<=rho} mu(d)/phi(d)                  ->  0
Lemma 2:  sum_{deg d<=rho} mu(d)(-deg d) g(d)/phi(d)     ->  S(F)/A(F)
with K_F = prod_P (1-2/|P|)/(1-1/|P|)^2 * prod_{P|F} (|P|-1)/(|P|-2)
(checked also for F = T, where K_F = 2 * K_1).
"""
import ff_gram as fg

p = 3
D = 8


def monos(d):
    out = []
    for idx in range(p ** d):
        a = [0] * (d + 1); a[d] = 1; x = idx
        for i in range(d):
            a[i] = x % p; x //= p
        out.append(a)
    return out


def build_irreducibles(D):
    irr = []
    for d in range(1, D + 1):
        for a in monos(d):
            ok = True
            for g in irr:
                if len(g) - 1 > d // 2:
                    break
                if fg.pmod(a, g, p) == [0]:
                    ok = False
                    break
            if ok:
                irr.append(a)
    return irr


IRR = build_irreducibles(D)


def factors_of(f):
    """list of (P, exponent) for monic f."""
    x = list(f); out = []
    for P in IRR:
        if len(P) - 1 > len(x) - 1:
            break
        c = 0
        while True:
            q, r = fg.pdivmod(x, P, p)
            if r == [0]:
                x = q; c += 1
            else:
                break
        if c:
            out.append((P, c))
        if len(x) == 1:
            break
    if len(x) > 1:
        out.append((x, 1))
    return out


def mu_phi_g(f):
    fs = factors_of(f)
    mu = 1; sq = True; ph = 1; gg = 1.0
    for P, c in fs:
        if c > 1:
            sq = False
        dP = len(P) - 1
        Nn = p ** dP
        ph *= p ** (dP * c) - p ** (dP * (c - 1))
        gg *= (Nn - 1) ** 2 / (Nn * Nn - Nn - 1)
    if not sq:
        mu = 0
    else:
        mu = (-1) ** len(fs)
    return mu, ph, gg


def main():
    S = []; T = []; L2 = []
    for rho in range(D + 1):
        s1 = t1 = l2 = 0.0
        for e in range(rho + 1):
            for d in monos(e):
                mu, ph, gg = mu_phi_g(d)
                if mu == 0:
                    continue
                t1 += mu / ph
                s1 += mu / ph * (rho - e)
                l2 += mu * (-e) * gg / ph
        S.append(s1); T.append(t1); L2.append(l2)
    print("rho   L1(weighted)   L1(unweighted)   L2")
    for r in range(D + 1):
        print(f"{r:3d}   {S[r]:.5f}       {T[r]:.3e}       {L2[r]:.5f}")
    # predicted constants (primes up to deg 10)
    irr10 = build_irreducibles(10)
    prod = 1.0
    for P in irr10:
        Nn = p ** (len(P) - 1)
        prod *= (1 - 2.0 / Nn) / (1 - 1.0 / Nn) ** 2
    A = 1.0
    for P in irr10:
        Nn = p ** (len(P) - 1)
        A *= 1 - 1.0 / (Nn * (Nn - 1))
    print("\npredicted K_1 =", round(prod, 5), "  observed:", round(S[-1], 5))
    print("predicted S/A =", round(prod / A, 5), "  observed L2:", round(L2[-1], 5))
    assert abs(S[-1] - prod) < 1e-3 and abs(L2[-1] - prod / A) < 1e-3

    # F = T (monic deg 1): coprime to F means d(0) != 0, deg d >= 1.
    sF = 0.0
    for e in range(D + 1):
        for d in monos(e):
            if e > 0 and d[0] == 0:
                continue
            mu, ph, gg = mu_phi_g(d)
            if mu == 0:
                continue
            sF += mu / ph * (D - e)
    predF = prod * (p - 1) / (p - 2)   # factor (|P|-1)/(|P|-2) at P = T
    print("F=T: predicted K_F =", round(predF, 5), "  observed:", round(sF, 5))
    assert abs(sF - predF) < 1e-3


if __name__ == "__main__":
    main()
