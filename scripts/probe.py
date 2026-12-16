"""Empirical check of the Li-Liu residual scale.

Li & Liu (2026), Thm 7.1:  c*S(N) - G(N) = <T_N v_N, v_N>  exactly, with ||v_N|| <= 1.
Hence |c*S(N) - G(N)| <= ||T_N||.  Hypothesis R is the norm bound ||T_N|| <= Lambda_N,
Lambda_N = sqrt(S(N) log(N)^3 / N)  (their zero-norm dictionary, eq. (2.30)).
So |c*S(N) - G(N)| <= Lambda_N is necessary for R.  This script measures that ratio.

Definitions: eq (1.2) singular series, (1.3) G(N), (1.4) c = int_0^1 phi^2.
Weight: phi(u) = (1 - (6(u-1/2))^2)^2 on [1/3, 2/3] (symmetric, matches the paper's support).
"""
import os
import math
import numpy as np

C2 = 0.66016181584686957392  # twin prime constant

def sieve_lambda(L):
    lam = np.zeros(L + 1)
    is_comp = np.zeros(L + 1, dtype=bool)
    for p in range(2, L + 1):
        if not is_comp[p]:
            lp = math.log(p)
            is_comp[p * p::p] = True
            pk = p
            while pk <= L:
                lam[pk] = lp
                pk *= p
    return lam

def factors(N):
    fs, x, p = [], N, 2
    while p * p <= x:
        if x % p == 0:
            fs.append(p)
            while x % p == 0:
                x //= p
        p += 1
    if x > 1:
        fs.append(x)
    return fs

def singular_series(N):
    s = 2 * C2
    for p in factors(N):
        if p > 2:
            s *= (p - 1) / (p - 2)
    return s

def phi(u):
    t = (u - 0.5) * 6.0
    return np.where(np.abs(t) < 1.0, (1.0 - t * t) ** 2, 0.0)

def c_const(n=200000):
    u = (np.arange(n) + 0.5) / n
    return float(np.sum(phi(u) ** 2) / n)

def G(N, lam):
    n = np.arange(1, N)
    mask = np.ones(N - 1, dtype=bool)
    for p in factors(N):
        mask &= (n % p) != 0
    return float(np.sum(lam[1:N] * lam[N - 1:0:-1] * phi(n / N) ** 2 * mask) / N)

def check_30030():
    """paper/press: 905 unordered Goldbach representations of 30030."""
    N = 30030
    isp = np.zeros(N + 1, dtype=bool)
    isp[2:] = True
    for p in range(2, int(N ** 0.5) + 1):
        if isp[p]:
            isp[p * p::p] = False
    pairs = [p for p in range(2, N // 2 + 1) if isp[p] and isp[N - p]]
    inside = [p for p in pairs if N / 3 <= p <= 2 * N / 3]
    return len(pairs), len(inside)

def main():
    c = c_const()
    print(f"c = int phi^2 du = {c:.6f}")
    tot, ins = check_30030()
    print(f"N=30030 unordered Goldbach pairs: total={tot}, both in [N/3,2N/3]={ins}")

    L = 1 << 17
    lam = sieve_lambda(L)
    NMAX = 60000
    rows = []
    for N in range(4, NMAX + 1, 2):
        S = singular_series(N)
        err = abs(G(N, lam) - c * S)
        lamN = math.sqrt(S * math.log(N) ** 3 / N)
        rows.append((N, S, err, lamN, err / lamN))
    r = np.array([x[4] for x in rows])
    W = np.array([x[0] for x in rows])
    print(f"\nall even N <= {NMAX}: err/Lambda_N  max={r.max():.4f}  "
          f"mean={r.mean():.4f}  median={np.median(r):.4f}")
    for lo, hi in ((4, 1000), (1000, 10000), (10000, 30000), (30000, 60000)):
        m = (W >= lo) & (W < hi)
        print(f"  N in [{lo:5d},{hi:5d}): max={r[m].max():.4f} mean={r[m].mean():.4f}")
    print("\n sample N:   S(N)     err        Lambda_N   err/Lambda_N")
    for N in (30, 210, 2310, 30030, 60000):
        row = next(x for x in rows if x[0] == N)
        print(f"  {N:6d} {row[1]:8.3f}  {row[2]:.3e}  {row[3]:.3e}  {row[4]:.4f}")
    os.makedirs("data", exist_ok=True)
    np.savetxt("data/probe_results.csv", np.array(rows), delimiter=",",
               header="N,S,err,Lambda,ratio", comments="")

if __name__ == "__main__":
    main()
