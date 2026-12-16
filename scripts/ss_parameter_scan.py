"""Parameter/coverage scan for SS22 Theorem 4.5 on the product slice.

For each admissible field q=p^E > 75353 p^2, checks whether there exist
epsilon,delta>0 so that:
  (i) SS22 Thm4.5 q-condition:
        q > (p E / min{eps/(eps+2), eps*delta/(eps+delta)})^2
      i.e. min{...} > E/sqrt(q/p^2);
  (ii) the middle divisor/complement range r>R,s>R is empty at the worst
       boundary r_e=e/n=theta', alpha=D/n=1-theta':
         delta <= (1-2 theta')/2,
         eps   <= (1-2 theta')/(1+2 theta').
Reports best achievable min under the coverage bounds vs threshold.
Evidence/parameter diagnostic only.
"""
import math


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def next_prime(n):
    while not is_prime(n):
        n += 1
    return n


def min_p_for_E(E):
    # smallest odd prime p with p^(E-2) > 75353
    p = 3
    while p ** (E - 2) <= 75353:
        p = next_prime(p + 2)
    return p


def best_min(theta):
    delta_max = 0.5 - theta
    eps_max = (1 - 2 * theta) / (1 + 2 * theta) if theta < 0.5 else 0.0
    if delta_max <= 0 or eps_max <= 0:
        return 0.0, eps_max, delta_max
    # both min components increase in eps,delta; use maxima
    f1 = eps_max / (eps_max + 2)
    f2 = eps_max * delta_max / (eps_max + delta_max)
    return min(f1, f2), eps_max, delta_max


def scan(theta=0.478, Emax=24):
    print(f"SS22 Thm4.5 coverage scan at theta'={theta}:")
    print(f"{'E':>2} {'p_min':>8} {'q/p^2':>12} {'threshold':>9} "
          f"{'eps_max':>8} {'del_max':>8} {'achieved':>9} {'pass':>5}")
    fails = []
    for E in range(3, Emax + 1):
        p = min_p_for_E(E)
        ratio = p ** (E - 2)
        thresh = E / math.sqrt(ratio)
        achieved, eps, delta = best_min(theta)
        ok = achieved > thresh
        if not ok:
            fails.append((E, p, achieved, thresh))
        print(f"{E:2d} {p:8d} {ratio:12.1f} {thresh:9.4f} "
              f"{eps:8.4f} {delta:8.4f} {achieved:9.4f} {str(ok):>5}")
    print(f"failures: {len(fails)} -> {fails}")
    return fails


if __name__ == "__main__":
    scan(0.478, 24)
    print()
    scan(0.45, 20)
