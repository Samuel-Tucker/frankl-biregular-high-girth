#!/usr/bin/env python3
"""
Exact Rational Verifier for Theorem 5B (Elementary Fibre-Counting Tail at Girth >= 6, Zero LLL):
  For any finite linear (girth >= 6) (d, k)-biregular hypergraph (d >= 3, k >= 3),
  with q := 1 - 2^{-(d-1)}:
      Pr[x not in U] <= 1 / (1 + d * max(0, 1 - k*(d-1)*q^{k-1})).
  This upper bound is strictly < 1/2 iff k * q^{k-1} < 1/d.
  Because ((k+1)*q^{k}) / (k*q^{k-1}) = q*(k+1)/k < 1 for all k > 2^{d-1} - 1,
  checking the first crossing K_0(d) >= 2^{d-1} certifies ALL k >= K_0(d) to infinity!

All frequency lower bounds are strictly rounded DOWNWARD (conservative).
"""
from fractions import Fraction
import json
import os
import sys


def verify_tail(degrees=(3, 4, 5, 6)) -> dict:
    out = {}
    for d in degrees:
        q = Fraction(2 ** (d - 1) - 1, 2 ** (d - 1))
        mono_start = 2 ** (d - 1)
        # Verify monotonicity ratio q * (k+1)/k < 1 at mono_start (and hence for all k >= mono_start)
        assert q * Fraction(mono_start + 1, mono_start) < 1

        k0 = None
        for k in range(mono_start, 2000):
            lhs = k * (q ** (k - 1))
            if lhs < Fraction(1, d):
                # Confirm predecessor fails the strict criterion
                prev_lhs = (k - 1) * (q ** (k - 2))
                assert prev_lhs >= Fraction(1, d), f"d={d}: predecessor {k-1} already passed!"
                denom_inner = 1 - k * (d - 1) * (q ** (k - 1))
                assert denom_inner > 0
                abs_ub = Fraction(1, 1 + d * denom_inner)
                assert abs_ub < Fraction(1, 2)
                freq_lb = Fraction(1, 1) - abs_ub
                # Conservative ceiling of abs_ub in ppm -> conservative floor of freq_lb in ppm!
                abs_ub_ppm = (1_000_000 * abs_ub.numerator + abs_ub.denominator - 1) // abs_ub.denominator
                freq_lb_ppm = 1_000_000 - abs_ub_ppm
                assert Fraction(freq_lb_ppm, 1_000_000) <= freq_lb
                out[str(d)] = {
                    "d": d,
                    "q": f"{q.numerator}/{q.denominator}",
                    "mono_start_k": mono_start,
                    "K0": k,
                    "abs_upper_bound_ppm": abs_ub_ppm,
                    "freq_lower_bound_pct_floor": f"{freq_lb_ppm / 10000:.4f}%",
                    "predecessor_fails_strict": True,
                }
                print(
                    f"[PASS] d={d}: ALL k >= {k:3d} (girth >= 6) | "
                    f"abs <= {abs_ub_ppm/1e6:.6f} | freq >= {freq_lb_ppm/10000:.4f}% (downward-rounded)"
                )
                k0 = k
                break
        assert k0 is not None
    return out


def main() -> int:
    res = verify_tail((3, 4, 5, 6))
    # Verify expected exact thresholds and downward-rounded percentages
    assert res["3"]["K0"] == 14 and res["3"]["freq_lower_bound_pct_floor"] == "50.1095%"
    assert res["4"]["K0"] == 39 and res["4"]["freq_lower_bound_pct_floor"] == "51.7404%"
    assert res["5"]["K0"] == 97 and res["5"]["freq_lower_bound_pct_floor"] == "51.1224%"
    assert res["6"]["K0"] == 229 and res["6"]["freq_lower_bound_pct_floor"] == "51.5896%"

    if "--write" in sys.argv:
        root_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        cert_path = os.path.join(root_dir, "certificates", "theorem5b_fibre_tail.json")
        os.makedirs(os.path.dirname(cert_path), exist_ok=True)
        with open(cert_path, "w", encoding="utf-8") as fp:
            json.dump(res, fp, indent=2)
        print(f"Wrote {cert_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
