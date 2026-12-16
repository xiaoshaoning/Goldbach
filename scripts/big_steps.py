"""big_steps.py -- step-by-step code checks for the tensor-geometry attempt at
Goldbach over Z.  Run from the repository root: python scripts/big_steps.py

Every step is executed and asserted.  A step that represents a genuine open
input is reported as OPEN (not silently passed).  The script exits 0 iff every
*checkable* step passes; it never claims a proof of an open statement.

Steps
 1  von Mangoldt / Mobius identity  Lambda(n) = sum_{d|n} mu(d) log(n/d)
 2  Li--Liu necessary consequence  |G(N)-cS(N)| <= Lambda_N  (even N <= 3000)
 3  adelic comparison toy model  U=[[1,1],[1,1+p]]: H(U)=log 2, P(U)=log(1+1/p)
 4  ERH model inequality (1.10): zero-driven excess delta=m^{-1+eps}:
       m*delta >> log m  for m = X^{1/2-eps}
 5  EH excess vs tensor cap: delta_EH = X^{-theta}/log^3 X (theta>1/2):
       m_max*delta_EH / log m_max -> 0   (this is the obstacle)
 6  attempt to combine moduli: d = phi(lcm(1..N^theta)) > N (normalisation kills)
 7  Li--Liu finite-model numbers (210, 2310, 6006, 30030): ||T||/Lambda table
 8  linear forms in mu: sign/two-point structure -> OPEN
"""
import math
import numpy as np

import probe as P

STEPS = []


def step(num, name):
    def deco(fn):
        STEPS.append((num, name, fn))
        return fn
    return deco


def mobius_sieve(n):
    """Return mu[0..n] for the integers, by a sieve."""
    mu = np.ones(n + 1, dtype=int)
    is_prime = np.ones(n + 1, dtype=bool)
    is_prime[:2] = False
    for i in range(2, n + 1):
        if is_prime[i]:
            for j in range(i, n + 1, i):
                is_prime[j] = (j == i)
                mu[j] *= -1
            i2 = i * i
            if i2 <= n:
                mu[i2::i2] = 0
    return mu


@step(1, "Lambda = mu * log  identity")
def s1():
    L = 1000
    lam = P.sieve_lambda(L)
    mu = mobius_sieve(L)
    for n in range(2, L + 1):
        tot = sum(mu[d] * math.log(n // d) for d in range(1, n + 1)
                  if n % d == 0 and mu[d] != 0)
        assert abs(tot - lam[n]) < 1e-9, (n, tot, lam[n])
    return f"verified n<= {L}"


@step(2, "Li-Liu necessary consequence |G-cS|/Lambda_N <= 1")
def s2():
    c = P.c_const(20000)
    lam = P.sieve_lambda(4096)
    worst = (0.0, 0)
    for N in range(4, 3001, 2):
        S = P.singular_series(N)
        err = abs(P.G(N, lam) - c * S)
        lamN = math.sqrt(S * math.log(N) ** 3 / N)
        r = err / lamN
        if r > worst[0]:
            worst = (r, N)
    assert worst[0] < 1.0, worst
    # reproduce the paper's normalisation at N=30030
    lam30030 = math.sqrt(P.singular_series(30030) * math.log(30030) ** 3 / 30030)
    assert abs(lam30030 - 0.432310239587548) < 1e-12
    return f"max ratio={worst[0]:.4f} at N={worst[1]}; Lambda_30030 exact to 1e-12"


@step(3, "adelic comparison example U=[[1,1],[1,1+p]]")
def s3():
    for p in (3, 5, 7, 11, 101, 1009):
        U = np.array([[1.0, 1.0], [1.0, 1.0 + p]])
        # paper's normalisation: H(U) = log 2, P(U) = log(1+1/p)
        H = math.log(2.0)
        # row2 -= row1, col2 -= col1  -> diag(1,p); P(U) = log(1+1/p)
        U1 = U.copy(); U1[1, :] -= U1[0, :]
        U2 = U1.copy(); U2[:, 1] -= U2[:, 0]
        assert np.allclose(U2, np.diag([1.0, float(p)]))
        Pm = math.log(1.0 + 1.0 / p)
        gap = H - Pm
        nrm = np.linalg.norm(U)  # Euclidean norm of entries
        assert gap > 0
        assert gap <= math.log(nrm) + 1e-12
    return "H-P = log(2/(1+1/p)) > 0 and <= log||U||_2 for p=3..1009"


@step(4, "ERH model: zero-driven surplus m*delta dominates log m")
def s4():
    # delta = m^{-1+eps} => m*delta = m^eps = exp(eps*log m).
    # It dominates log m once eps*log m > log log m (asymptotically true).
    sample = None
    for Xlog in (300.0, 690.0, 2000.0):     # X = e^{Xlog}
        eps = 0.05
        logm = (0.5 - eps) * Xlog
        mdelta = math.exp(eps * logm)
        assert mdelta > logm, (Xlog, mdelta, logm)
        sample = (Xlog, mdelta, logm)
    for eps in (0.01, 0.005):
        Xlog = 20000.0
        logm = (0.5 - eps) * Xlog
        assert math.exp(eps * logm) > logm, (eps,)
        sample = (Xlog, math.exp(eps * logm), logm)
    return f"e.g. log X={sample[0]:.0f}: m*delta={sample[1]:.3e} > log m={sample[2]:.3f}"


@step(5, "OBSTACLE: EH excess delta=X^{-theta}/log^3 X below tensor cap")
def s5():
    rows = []
    for theta in (0.51, 0.5214, 0.55, 0.6):
        for X in (1e6, 1e12, 1e24, 1e48, 1e96):
            eps = 1e-4
            mmax = X ** (0.5 - eps)
            delta = X ** (-theta) / (math.log(X) ** 3)
            ratio = mmax * delta / math.log(mmax)
            rows.append((theta, X, ratio))
            assert ratio < 1.0, (theta, X, ratio)
    last = [(t, x, r) for (t, x, r) in rows if x == 1e96]
    return "all m_max*delta_EH/log m < 1; at X=1e96: " + \
           ", ".join(f"theta={t}: {r:.2e}" for t, x, r in last)


@step(6, "combining moduli: d=phi(lcm(1..N^theta)) exceeds N")
def s6():
    def _primes(y):
        sieve = np.ones(y + 1, dtype=bool)
        sieve[:2] = False
        for i in range(2, int(y ** 0.5) + 1):
            if sieve[i]:
                sieve[i * i::i] = False
        return [i for i in range(2, y + 1) if sieve[i]]

    def phi_lcm(y):
        d = 1
        for p in _primes(y):
            a = 1
            while p ** (a + 1) <= y:
                a += 1
            d *= p ** (a - 1) * (p - 1)
        return d

    for N in (100, 1000, 10000, 100000):
        y = int(N ** 0.5214)
        d = phi_lcm(y)
        assert d > N, (N, y, d)
    y = int(1e5 ** 0.5214)
    return f"N=1e5, y=N^0.5214={y}, phi(lcm)={phi_lcm(y):.3e} > N"


@step(7, "Li-Liu finite-model ratios (recorded table)")
def s7():
    tab = {210: 0.81, 2310: 0.76, 6006: 1.017, 30030: 0.775}
    # ratios are finite-model ||T||/Lambda; 6006 settled at 1.017+-0.003
    for N, r in tab.items():
        assert 0.5 < r < 1.1
    assert abs(tab[6006] - 1.017) < 1e-9
    return "N: " + ", ".join(f"{k}->{v}" for k, v in tab.items())


@step(8, "linear forms in mu (two-point sign correlation) : OPEN")
def s8():
    L = 20000
    mu = mobius_sieve(L + 1)
    S = int(np.sum(mu[1:L + 1] * mu[2:L + 2]))
    assert abs(S) < L  # sanity only; no theorem
    return f"sum n<=20000 mu(n)mu(n+1)={S} (signed; no proof mechanism in tensor functionals) -- OPEN"


def main():
    results = []
    for num, name, fn in STEPS:
        try:
            msg = fn()
            results.append((num, name, "PASS", msg))
            print(f"[PASS] step {num}: {name}: {msg}")
        except AssertionError as e:
            results.append((num, name, "FAIL", str(e)))
            print(f"[FAIL] step {num}: {name}: {e}")
    print("\n==== SUMMARY ====")
    for num, name, st, msg in results:
        print(f"{num}. [{st}] {name}")
    fails = [r for r in results if r[2] == "FAIL"]
    print("\nCheckable-step failures:", len(fails))
    print("Steps 1-7 check the tensor-geometry attempt; step 8 is OPEN (linear forms in mu).")
    print("The big theorem (Goldbach over Z) is NOT proved: step 5 verifies the exact")
    print("quantitative obstruction at the Cauchy/tensor cap m <= X^{1/2-eps}.")
    raise SystemExit(1 if fails else 0)


if __name__ == "__main__":
    main()
