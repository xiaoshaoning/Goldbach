#!/usr/bin/env python3
"""Compare log-saving exponents of current analytic methods with transfer A*.

- Transfer requirement from COMPUTE_A0_TRANSFER.md: Cauchy divisor loss
  ~ (log X)^(C1/2) with exact C1=5 (safe 6), so need A_EH > C1/2 ~2.5-3.
- Hughes/LWW fixed-form exponents: Lambda*mu max 1/2, mu*mu max 1.
- OpenAI two-point block exponent: c = delta/(6 W A),
  delta=1/200, W>=10, A>=1000 (optimistic A>22).
"""


def main() -> None:
    C1_exact = 1   # exact lcm-pair weight sum ~ C log X
    print("transfer lower target:")
    print(f"  exact lcm-pair C1={C1_exact}: sqrt loss exponent {C1_exact/2:.2f}, "
          f"need EH_Lambda A1 > {C1_exact/2:.2f}")
    print("  twisted EH_mu coefficient loses one log factor: need A2 > 1")
    print("  minimal integer target A*=2")

    print("\ncurrent fixed-form exponent bounds:")
    for name, e in [("Hughes/LWW Lambda*mu (eta->0)", 0.5),
                    ("Hughes/LWW mu*mu (eta->0)", 1.0)]:
        print(f"  {name}: {e}")

    delta = 1.0 / 200.0
    W_min = 10.0
    for A, label in [(1000.0, "literal A>=1000"), (22.0, "optimistic A>22")]:
        c = delta / (6.0 * W_min * A)
        print(f"  OpenAI block exponent ({label}, W=10): c={c:.6f}")

    target = 1.0  # twisted EH_mu needs >1 (one log factor); EH_Lambda needs >0.5
    print("\nShortfall versus twisted EH_mu target A>1:")
    print("  Hughes Lambda*mu: 1 - 0.5 = 0.5 short (strictly <1)")
    print("  Hughes mu*mu:     1 - 1.0 = 0.0 short (strict eta>0)")
    print(f"  OpenAI optimistic c=delta/(6*10*22)={delta/(6*10*22):.6f} "
          f"(short {1.0-delta/(6*10*22):.3f})")
    required_AW = delta / (6.0 * target)
    print(f"To get OpenAI exponent >1 with delta=1/200 would need W*A < "
          f"{required_AW:.6f}")
    print("Conclusion: parameter tuning alone cannot reach A*>1; need a sharper "
          "analytic method or a transfer save avoiding the extra log factor.")


if __name__ == "__main__":
    main()
