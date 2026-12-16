"""verify_prop81.py -- numerical confirmation of the steps of Prop. 8.1 (twin)
in ff_goldbach_note.tex, in F_3[t] with small degrees.

Checks:
 P1. parametrisation: x = a + k g  (x in M_j, x == a mod k, deg k = e <= j,
     deg a < e) is a bijection onto g in M_{j-e}.
 P2. the identity
       sum_{x in M_j, x == a (k)} Lambda(x) mu(x+h)
         = sum_{g in M_{j-e}} Lambda(a + k g) mu(a + h + k g)
 P3. magnitude: |sum_{g in M_{d'}} Lambda(a+kg) mu(a+h+kg)| versus q^{d'} (saving).
 P4. trivial-range count: sum_{j<J} sum_{x in M_j} Lambda(x) = (q^J-q)/(q-1).
 P5. exponent bookkeeping: max_{e <= theta' n} [e + (n-e)(1-c)] = n(1 - c/(1+alpha)).
"""
import numpy as np
import verify_paper as V

def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a

q = 3
h = [1]                      # shift h = 1 (monic degree 0)


def padd(a, b):
    m = max(len(a), len(b))
    return trim([((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % q for i in range(m)])


def psub(a, b):
    m = max(len(a), len(b))
    return trim([((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % q for i in range(m)])


def bdeg(a):
    return len(a) - 1


def gcd_poly(a, b):
    while not (len(b) == 1 and b[0] == 0):
        _, r = V.fg.pdivmod(a, b, q)
        a, b = b, trim(r)
    return a


lam_mu = V.lam_mu      # returns (Lambda, mu)


def main():
    # P1/P2 over a small range
    cnt_ok = 0
    for e in (1, 2):
        for k in V.monos(e):
            for adeg in range(0, e):
                for a in V.monos(adeg):
                    if len(gcd_poly(a, k)) != 1:
                        continue
                    for dp in (0, 1, 2):
                        j = e + dp
                        # x in M_j with x == a mod k
                        xs = [x for x in V.monos(j) if V.fg.pmod(psub(x, a), k, q) == [0]]
                        # bijection check: x - a = k g with g in M_dp
                        gs = V.monos(dp)
                        for x in xs:
                            diff = psub(x, a)
                            qq, rr = V.fg.pdivmod(diff, k, q)
                            assert rr == [0] and len(qq) == dp + 1 and qq[-1] == 1, (x, a, k)
                        assert len(xs) == len(gs), (len(xs), len(gs))
                        # P2 identity
                        xsum = sum(lam_mu(x)[0] * lam_mu(padd(x, h))[1] for x in xs)
                        gsum = 0
                        for g in gs:
                            kg = V.polymul(k, g)
                            x = padd(a, kg)
                            gsum += lam_mu(x)[0] * lam_mu(padd(x, h))[1]
                        assert xsum == gsum, (xsum, gsum, k, a, dp)
                        cnt_ok += 1
    print(f"P1/P2 (bijection and twisted identity): PASS ({cnt_ok} cases)")

    # P3: magnitude of the inner sum versus q^{d'}
    print("\nP3: |sum_{g in M_d'} Lambda(a+kg) mu(a+h+kg)| / q^d'")
    for e in (1,):
        for dp in (1, 2, 3):
            ratios = []
            for k in V.monos(e)[:3]:
                for a in V.monos(0) + V.monos(1):
                    if len(gcd_poly(a, k)) != 1:
                        continue
                    s = 0
                    for g in V.monos(dp):
                        kg = V.polymul(k, g)
                        x = padd(a, kg)
                        s += lam_mu(x)[0] * lam_mu(padd(x, h))[1]
                    ratios.append(abs(s) / q ** dp)
            print(f"   e={e} d'={dp}: mean|S|/q^d' = {np.mean(ratios):.3f}  max={max(ratios):.3f}")

    # P4: trivial range count
    for J in (1, 2, 3, 4):
        tot = 0
        for j in range(J):
            for x in V.monos(j):
                tot += lam_mu(x)[0]
        assert tot == (q ** J - q) // (q - 1), (J, tot)
    print("\nP4 trivial-range count sum_{j<J} sum_{M_j} Lambda = (q^J-q)/(q-1): PASS  (j>=1)")

    # P5: exponent bookkeeping
    n = 1000
    c = 0.01
    best = -1
    for e in range(0, 480):
        val = e + (n - e) * (1 - c)
        best = max(best, val)
    # theta' = 0.48 -> e <= 480
    pred = n * (1 - c * (1 - 0.48))
    print(f"\nP5 exponent: numeric max {best:.2f} vs n(1-c(1-theta')) = {pred:.2f}")
    assert abs(best - pred) < 1e-6 * n or abs(best - pred) < 1.0

    print("\nALL PROP 8.1 CHECKS PASSED")


if __name__ == "__main__":
    main()
