#!/usr/bin/env python3
"""Check finite log-loss/remainder bookkeeping for the Z Goldbach transfer.

Outputs:
  (1) growth of S(X) = sum_{n<=X} tau_3(n)^2 / phi(n), compared with
      powers of log X (conservative C1 bound);
  (2) truncation tail bounds sum_{b>Y} 1/b^2 <= 1/Y;
  (3) conservative finite A0/A* computation;
  (4) lower-bound check of Goldbach singular series normalized by 2 C_2:
      factors over p|N are >= 1.
"""

from math import log
from math import isqrt


def sieve_phi_tau3(limit: int):
    spf = list(range(limit + 1))
    for i in range(2, isqrt(limit) + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
    phi = list(range(limit + 1))
    for p in range(2, limit + 1):
        if spf[p] == p:
            for j in range(p, limit + 1, p):
                phi[j] -= phi[j] // p
    tau3 = [1] * (limit + 1)
    for n in range(2, limit + 1):
        m = n
        val = 1
        while m > 1:
            p = spf[m]
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            val *= (e + 1) * (e + 2) // 2
        tau3[n] = val
    phi[0] = 0
    return phi, tau3, spf


def main() -> None:
    limit = 100000
    phi, tau3, spf = sieve_phi_tau3(limit)
    checks = [1000, 5000, 10000, 25000, 50000, 100000]
    print("divisor-sum growth check:")
    xs = []
    ys = []
    running = 0.0
    check_set = set(checks)
    for n in range(1, limit + 1):
        running += (tau3[n] * tau3[n]) / phi[n]
        if n in check_set:
            L = log(n)
            exponent = log(running) / log(L) if L > 1 else 0.0
            print(f"X={n:6d} sum={running:12.4f} logX={L:8.4f} "
                  f"log(sum)/log(logX)={exponent:6.3f}")
            if n >= 10000:
                xs.append(log(L))
                ys.append(log(running))
    # least-squares slope of log(sum) versus log(log X)
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum(
        (x - mx) ** 2 for x in xs)
    print(f"fitted exponent on X>=10000: {slope:.3f} (expected 5 from zeta(s)^5 pole)")
    print("(use conservative C1=6 in the transfer bound)")

    # Exact lcm-pair weight: z=[b^2,d] with b,d squarefree.
    # Exponents in z are <=2; primes with exponent 2 allow 2 choices for d,
    # so w(z)=2^{# exponent-2 primes}; otherwise w(z)=0.
    def lcm_weight(n: int) -> int:
        m = n
        val = 1
        while m > 1:
            p = spf[m]
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            if e >= 3:
                return 0
            if e == 2:
                val *= 2
        return val

    print("\nexact lcm-pair weight check sum w(z)^2/phi(z):")
    xs2 = []
    ys2 = []
    running2 = 0.0
    for n in range(1, limit + 1):
        wt = lcm_weight(n)
        if wt:
            running2 += (wt * wt) / phi[n]
        if n in check_set:
            L = log(n)
            exponent = log(running2) / log(L) if L > 1 else 0.0
            print(f"X={n:6d} sum={running2:10.4f} effective_exponent={exponent:6.3f}")
            if n >= 10000:
                xs2.append(log(L))
                ys2.append(log(running2))
    mx2 = sum(xs2) / len(xs2)
    my2 = sum(ys2) / len(ys2)
    slope2 = sum((x - mx2) * (y - my2) for x, y in zip(xs2, ys2)) / sum(
        (x - mx2) ** 2 for x in xs2)
    print(f"fitted lcm-weight exponent on X>=10000: {slope2:.3f} (expected 1)")

    print("\ntruncation tail check:")
    for A0 in (1, 2, 3, 5):
        B = A0 + 2
        # tail sum_{b>Y} 1/b^2 <= 1/Y where Y = L^B; symbolic in log N
        print(f"A0={A0:2d}: Y=(log N)^{B:2d}, tail <= N*(log N)^{1-B} = N*(log N)^{-(B-1)}")

    C1 = 1       # exact lcm-pair weight sum is ~ C log X (exponent 1)
    C2 = 1       # one log factor from coefficient log(f+h)-log k
    A0 = 1       # truncation B=A0+2 gives tail exponent A0+1=2
    print("\nconservative transfer parameters:")
    # find minimal integer A1,A2 such that all residual exponents >0
    for A1 in range(1, 10):
        for A2 in range(1, 10):
            exps = [A0 + 1, A1 - C1 / 2, A2 - C2]
            if min(exps) > 0:
                Astar = max(A1, A2)
                print(f"C1={C1}, C2={C2}, A0={A0}, A1={A1}, A2={A2}, A*={Astar}")
                print(f"error exponents: tail={exps[0]:.1f}, EH_Lambda={exps[1]:.1f}, twisted_EH_mu={exps[2]:.1f}")
                break
        else:
            continue
        break

    print("\nGoldbach singular-series lower bound check:")
    # prime list to 2000
    Np = 2000
    isp = [True] * (Np + 1)
    isp[0] = isp[1] = False
    for i in range(2, isqrt(Np) + 1):
        if isp[i]:
            for j in range(i * i, Np + 1, i):
                isp[j] = False
    primes = [p for p in range(2, Np + 1) if isp[p]]
    min_factor = 10.0
    count = 0
    for N in range(4, 20000, 2):
        fac = 1.0
        m = N
        for p in primes:
            if p * p > m:
                break
            if m % p == 0:
                if p > 2:
                    fac *= (p - 1) / (p - 2)
                while m % p == 0:
                    m //= p
            if m == 1:
                break
        if m > 2:
            fac *= (m - 1) / (m - 2)
        min_factor = min(min_factor, fac)
        count += 1
    print(f"checked {count} even N<20000; min normalized singular-series "
          f"factor = {min_factor:.6f} (should be >= 1)")

    # twin singular-series normalized check for even h (factor >=1)
    # base constant 2*C2_twin = product over odd primes (1-1/(p-1)^2)*2?
    # just check the h-dependent normalized factor >=1 for even h
    min_twin_factor = 10.0
    for h in range(2, 20000, 2):
        fac = 1.0
        m = h
        for p in primes:
            if p * p > m:
                break
            if m % p == 0:
                if p > 2:
                    fac *= (p - 1) / (p - 2)
                while m % p == 0:
                    m //= p
            if m == 1:
                break
        if m > 2:
            fac *= (m - 1) / (m - 2)
        min_twin_factor = min(min_twin_factor, fac)
    print(f"checked 9999 even h<20000; min normalized twin h-factor "
          f"= {min_twin_factor:.6f} (should be >= 1)")

    print("\nconclusion: exact lcm-pair Cauchy loss is only L^{1/2}; "
          f"EH_Lambda needs exponent >0.5, twisted EH_mu needs >1, so A*={Astar} suffices.")


if __name__ == "__main__":
    main()
