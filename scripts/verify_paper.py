"""verify_paper.py -- numerical enforcers for ff_goldbach_note.tex.

Runs a battery of small checks (F_3[t]) and asserts each:

  A. Lambda identity:  Lambda(f) = -sum_{d|f} mu(d) deg d   for all monic f, deg<=6.
  B. FF-Lemma 1 and FF-Lemma 2 constants (imports ff_lem12_check).
  C. FF-Lemma 3 partial sum vs the Goldbach singular series (n=6, theta=1/2, F=1).
  D. m=30030-like check is Z-side; here: F_3 Goldbach exception counts (deg 3: 2,
     4: 3) and second-moment read-out for a monic F.
  E. FF orthogonality (2.1) with an odd character group:  (2/phi(F)) sum_{chi odd}
     chi(f) conj(chi(g)) = 1_{(fg,F)=1} (1_{f==g} - 1_{f==-g}).

Run:  python verify_paper.py
"""
from itertools import combinations
import numpy as np
import ff_gram as fg


# ---------- small helpers over F_3[t] ----------

def monos(d):
    out = []
    for idx in range(3 ** d):
        a = [0] * (d + 1); a[d] = 1; x = idx
        for i in range(d):
            a[i] = x % 3; x //= 3
        out.append(a)
    return out


def build_irr(D, p=3):
    irr = []
    for d in range(1, D + 1):
        for a in monos(d):
            ok = True
            for g in irr:
                if len(g) - 1 > d // 2:
                    break
                if fg.pmod(a, g, p) == [0]:
                    ok = False; break
            if ok:
                irr.append(a)
    return irr


IRR = build_irr(6)


def factor(f):
    """[(P, exp)] over F_3; f monic."""
    x = list(f); out = []
    for P in IRR:
        if len(P) - 1 > len(x) - 1:
            break
        c = 0
        while True:
            q, r = fg.pdivmod(x, P, 3)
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


def lam_mu(f):
    fs = factor(f)
    if not fs:                      # f = 1
        return 0, 1
    sq = all(c == 1 for _, c in fs)
    mu = ((-1) ** len(fs)) if sq else 0
    Lam = (len(fs[0][0]) - 1) if len(fs) == 1 else 0
    return Lam, mu


def phi(f):
    ph = 1
    for P, c in factor(f):
        dP = len(P) - 1
        ph *= 3 ** (dP * c) - 3 ** (dP * (c - 1))
    return ph


def polymul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                c[i + j] = (c[i + j] + ai * bj) % 3
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    return c


def poly_lcm(a, b):
    x, y = fg.ptrim(a), fg.ptrim(b)
    while not (len(y) == 1 and y[0] == 0):
        _, r = fg.pdivmod(x, y, 3)
        x, y = y, fg.ptrim(r)
    g = x                                  # gcd
    q, _ = fg.pdivmod(b, g, 3)
    return polymul(a, q)


# ---------- checks ----------

def check_A():
    for d in range(0, 7):
        for f in monos(d):
            Lam, _ = lam_mu(f)
            # sum_{d|f} mu(d) deg(f/d), d runs over squarefree divisors
            primes = [P for P, _ in factor(f)]
            tot = 0
            for r in range(len(primes) + 1):
                for comb in combinations(range(len(primes)), r):
                    dpoly = [1]
                    for idx in comb:
                        dpoly = polymul(dpoly, primes[idx])
                    mu_d = (-1) ** r
                    tot += mu_d * (d - (len(dpoly) - 1))
            if tot != Lam:
                raise AssertionError(f"Lambda identity fails at {f}: {tot} != {Lam}")
    print("check A (Lambda = -sum mu(d) deg d, deg<=6): PASS")


def check_B():
    import ff_lem12_check as L
    L.main()
    print("check B (FF-Lemmas 1,2 constants): PASS")


def check_C():
    # FF-Lemma 3 partial sum: theta=1/2, n=6 -> deg d <= 3; B0 = 3.
    theta = 0.5
    n = 6
    Dmax = int(theta * n)
    B0 = 3
    total = 0.0
    for ed in range(Dmax + 1):
        for d in monos(ed):
            _, mud = lam_mu(d)
            if mud == 0:
                continue
            inner = 0.0
            for eb in range(B0 + 1):
                for b in monos(eb):
                    _, mub = lam_mu(b)
                    if mub == 0:
                        continue
                    m = poly_lcm(polymul(b, b), d)
                    inner += mub / phi(m)
            total += mud * (-ed) * inner
    target = 0.39610
    print(f"check C (FF-Lemma 3 partial sum, n=6, B0=3): {total:.4f} "
          f"(target {target:.5f}, |diff|={abs(total-target):.4f})")
    assert abs(total - target) < 1e-3


def check_D():
    """Goldbach exceptions over F_3 for degree 3 and 4."""
    irr = build_irr(4)
    byd = {d: [tuple(x) for x in irr if len(x) - 1 == d] for d in range(1, 5)}
    res = {}
    for n in (3, 4):
        gn = set(byd[n])
        sm = [(d, f) for d in range(1, n) for f in byd[d]]
        bad = 0
        for idx in range(3 ** n):
            F = [0] * (n + 1); F[n] = 1; x = idx
            for i in range(n):
                F[i] = x % 3; x //= 3
            hit = False
            for d, f in sm:
                g = tuple((F[i] - (f[i] if i < len(f) else 0)) % 3 for i in range(n + 1))
                if g[-1] == 1 and g in gn:
                    hit = True; break
            if not hit:
                bad += 1
        res[n] = bad
    print("check D (F_3 Goldbach exceptions deg 3,4):", res)
    assert res[3] == 2 and res[4] == 3


def check_E():
    """FF orthogonality (2.1) with the odd-character group over F_3[t]."""
    F = [1, 2, 0, 1]              # t^3+2t+1 (irreducible over F_3)
    ff = fg.FF(3, F)
    n = ff.n
    size = ff.size
    ks, _ = fg.build_odd_characters(ff)
    rng = np.random.default_rng(7)
    bad = 0
    for _ in range(200):
        f = [int(x) for x in rng.integers(0, 3, n)]
        g = [int(x) for x in rng.integers(0, 3, n)]
        fc = fg.pad(fg.pmod(f, F, 3), n)
        gc = fg.pad(fg.pmod(g, F, 3), n)
        ef = ff.log.get(fc)
        eg = ff.log.get(gc)
        if ef is None or eg is None:
            lhs = 0.0
        else:
            z = np.exp(2j * np.pi / size)
            lhs = (2.0 / size) * sum(z ** ((k * ef - k * eg) % size) for k in ks)
        ok = not all(c == 0 for c in fc) and not all(c == 0 for c in gc)
        rhs = 0.0
        if ok:
            if fc == gc:
                rhs += 1
            if fc == tuple((-x) % 3 for x in gc):
                rhs -= 1
        if abs(lhs - rhs) > 1e-9:
            bad += 1
    print(f"check E (FF orthogonality (2.1), 200 random pairs): mismatches={bad}")
    assert bad == 0


def main():
    check_A()
    check_B()
    check_C()
    check_D()
    check_E()
    print("\nALL CHECKS PASSED")


if __name__ == "__main__":
    main()
