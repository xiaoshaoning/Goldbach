#!/usr/bin/env python3
"""Finite probe of the Coprime-UABS target

    |sum_{h in M_D, (Q-h,k)=1} mu(Q-h)| <= C(q) d^C q^{D/2}.

Enumerates small F_3[t], F_5[t], all monic Q of degree<=maxdeg, monic
squarefree k, and boxes h in M_D; reports max normalized ratios and
checks no obvious counterexample.  Finite diagnostic only.
"""

from smallff import SmallField


def main():
    for p, maxdeg in [(3, 4), (5, 3)]:
        sf = SmallField(p, maxdeg)
        # squarefree k list up to maxdeg (including k=1)
        ks = []
        for dk in range(maxdeg + 1):
            for ik, k in enumerate(sf.polys[dk]):
                if sf.mu[dk][ik] != 0:
                    ks.append(k)
        print(f"\n=== p={p}, maxdeg={maxdeg}, #squarefree k={len(ks)} ===")
        for d in range(1, maxdeg + 1):
            max_ratio = 0.0
            arg = None
            checks = 0
            for qi, Q in enumerate(sf.polys[d]):
                for D in range(0, d + 1):
                    scale = p ** (D / 2.0)
                    # precompute mu(Q-h) for h in M_D
                    mus = []
                    for h in sf.polys[D]:
                        f = sf.sub(Q, h)
                        df = len(f) - 1
                        if df < 0 or df > maxdeg:
                            mus.append(0)
                        else:
                            mus.append(sf.mu[df][sf.encode(f)])
                    for k in ks:
                        s = 0
                        for h, mu in zip(sf.polys[D], mus):
                            if mu and sf.coprime(sf.sub(Q, h), k):
                                s += mu
                        checks += 1
                        ratio = abs(s) / scale if scale else 0
                        if ratio > max_ratio:
                            max_ratio = ratio
                            arg = (Q, k, D, s)
            print(f" deg Q={d}: checks={checks:6d}, max |S|/p^(D/2)={max_ratio:.3f}, "
                  f"arg(Q,k,D,S)={arg}")
        print("(finite diagnostic only; no proof of Coprime-UABS)")


if __name__ == "__main__":
    main()
