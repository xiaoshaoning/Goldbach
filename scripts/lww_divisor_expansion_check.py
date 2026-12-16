#!/usr/bin/env python3
"""Verify LWW W(n)=sum_{d|n} c_d divisor expansion and truncation error.

Finite check for two prime bands with rho=0.5:
  c_d = prod_i [ ell_i (rho-1)^(ell_i-1) / V_i ] for squarefree d with
  ell_i primes in band P_i (all ell_i>=1); 0 otherwise.
Truncate at ell_i<=R and compare average pointwise error on n<=N with 1/R!.
"""

def main() -> None:
    N = 50000
    rho = 0.5
    P1 = [5, 7]
    P2 = [11, 13, 17, 19]
    V = [sum(1.0 / p for p in P1), sum(1.0 / p for p in P2)]
    bands = [P1, P2]

    def omega_list(n):
        return [sum(1 for p in P if n % p == 0) for P in bands]

    def W(n):
        val = 1.0
        for w, Vi in zip(omega_list(n), V):
            if w == 0:
                return 0.0
            val *= (rho ** (w - 1)) * w / Vi
        return val

    # build all c_d for squarefree d supported on band primes
    entries = []

    def rec(idx, d, coeff, counts):
        if idx == len(bands):
            if all(c >= 1 for c in counts):
                entries.append((d, coeff))
            return
        primes = bands[idx]
        L = len(primes)
        for mask in range(1 << L):
            dd = d
            cnt = 0
            for j, p in enumerate(primes):
                if mask & (1 << j):
                    dd *= p
                    cnt += 1
            if cnt >= 1:
                new_coeff = coeff * cnt * ((rho - 1.0) ** (cnt - 1)) / V[idx]
                new_counts = counts + [cnt]
                rec(idx + 1, dd, new_coeff, new_counts)

    rec(0, 1, 1.0, [])
    print(f"bands P1={P1}, P2={P2}, number of nonempty squarefree divisors={len(entries)}")
    print("coeffs (first 10):", [(d, round(c, 4)) for d, c in entries[:10]])
    maxc = max(abs(c) for _, c in entries)
    sumabs = sum(abs(c) for _, c in entries)
    print(f"max |c_d|={maxc:.4f}, sum|c_d|={sumabs:.4f}")

    # verify exact expansion for n<=N (only n with possible divisibility matter)
    mismatches = 0
    total_err_R = {1: 0.0, 2: 0.0}
    total_W = 0.0
    for n in range(1, N + 1):
        wl = omega_list(n)
        w = W(n)
        total_W += w
        # exact divisor-sum coefficients
        val = 0.0
        for d, c in entries:
            if n % d == 0:
                val += c
        if abs(val - w) > 1e-9:
            mismatches += 1
            if mismatches < 5:
                print("mismatch", n, w, val, wl)
        # truncated divisor sums R=1,2: keep only squarefree divisors with counts<=R
        # need per-entry counts; recompute simple by using primes count
        for R in (1, 2):
            valR = 0.0
            for d, c in entries:
                if n % d != 0:
                    continue
                # count from d
                ok = True
                for P in bands:
                    cnt = sum(1 for p in P if d % p == 0)
                    if cnt > R:
                        ok = False
                        break
                if ok:
                    valR += c
            total_err_R[R] += abs(w - valR)
    print(f"checked n=1..{N}: mismatches={mismatches}")
    print(f"average |W| over n<=N: {total_W/N:.4f}")
    for R in (1, 2):
        print(f"average pointwise truncation error R={R}: {total_err_R[R]/N:.4f} "
              f"(1/R!={1.0/__import__('math').factorial(R):.4f})")
    print("(finite diagnostic; asymptotic use R=ceil(log L) in LWW)")


if __name__ == "__main__":
    main()
