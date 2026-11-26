#!/usr/bin/env python3
"""
Exact Outward-Rounded Interval Witness Script for Finite-Depth Pure-Boundary Oscillations
at d = 4, k = 5..14 (depths 381..400).

Honest scope (per Codex gpt-6.2-astra audit 2026-11-26):
  - Certifies rigorous FINITE-DEPTH lower/upper enclosures (width <= 1 ppm using 10^{-160}
    outward rational rounding) for pure-boundary worst-case root absence at depths 381..400.
  - Does NOT claim an infinite-depth barrier or Neimark-Sacker bifurcation proof; k = 14
    remains explicitly OPEN for tree-cone methods.
"""
from fractions import Fraction
import json
import os
import sys


def dg_step(dL: Fraction, dU: Fraction, gL: Fraction, gU: Fraction, m: int) -> tuple[Fraction, Fraction, Fraction, Fraction]:
    ndL = (1 - (1 - gL) ** m) / (1 + dU) ** m
    ndU = (1 - (1 - gU) ** m) / (1 + dL) ** m
    ngL = ((1 - gU) / (1 + dU)) ** m
    ngU = ((1 - gL) / (1 + dL)) ** m
    return ndL, ndU, ngL, ngU


def rbox(dL: Fraction, dU: Fraction, gL: Fraction, gU: Fraction, G: int) -> tuple[Fraction, Fraction, Fraction, Fraction]:
    return (
        Fraction(dL.numerator * G // dL.denominator, G),
        Fraction((dU.numerator * G + dU.denominator - 1) // dU.denominator, G),
        Fraction(gL.numerator * G // gL.denominator, G),
        Fraction((gU.numerator * G + gU.denominator - 1) // gU.denominator, G),
    )


def root_abs_interval(dL: Fraction, dU: Fraction, gL: Fraction, gU: Fraction, d: int) -> tuple[Fraction, Fraction]:
    # abs = 1 / (1 + (1 + delta)^d - (1 - gamma)^d)
    # denominator min: delta=dL, gamma=gL -> (1+dL)^d - (1-gL)^d (Wait: -(1-g)^d is INCREASING in g, so MIN at g=gL!)
    # denominator max: delta=dU, gamma=gU -> (1+dU)^d - (1-gU)^d
    den_min = (1 + dL) ** d - (1 - gL) ** d
    den_max = (1 + dU) ** d - (1 - gU) ** d
    assert den_min > -1 and den_max > -1
    return Fraction(1, 1 + den_max), Fraction(1, 1 + den_min)


def compute_window_enclosure(d: int = 4, ks=range(5, 15), t_lo: int = 381, t_hi: int = 400) -> dict:
    G = 10**160
    # All pure-boundary initial states after 1 step into (delta, gamma) on Q_t:
    # Even parity t=0: q_0=(0,1,0) -> (0,0); odd parity t=1: p_0=(0,1,0) -> q_1=(1,0,1) -> (0,1);
    # also q_0=(0,0,1) -> p_1=(1,0,0) -> q_2=(0,1,0) -> (0,0); p_0=(1,0,0) -> q_1=(0,1,0) -> (0,0).
    starts = [
        ("q0=(0,1,0)", 0, (Fraction(0), Fraction(0), Fraction(0), Fraction(0))),
        ("p0=(0,1,0)->q1=(1,0,1)", 1, (Fraction(0), Fraction(0), Fraction(1), Fraction(1))),
        ("p0=(1,0,0)->q1=(0,1,0)", 1, (Fraction(0), Fraction(0), Fraction(0), Fraction(0))),
        ("q0=(0,0,1)->q2=(0,1,0)", 2, (Fraction(0), Fraction(0), Fraction(0), Fraction(0))),
    ]
    out = {}
    for k in ks:
        best_lo = Fraction(0)
        best_hi = Fraction(0)
        for _, t0, box0 in starts:
            dL, dU, gL, gU = box0
            t = t0
            while t < t_hi:
                pd = rbox(*dg_step(dL, dU, gL, gU, d - 1), G)
                dL, dU, gL, gU = rbox(*dg_step(*pd, k - 1), G)
                t += 2
                if t_lo <= t <= t_hi:
                    alo, ahi = root_abs_interval(dL, dU, gL, gU, d)
                    if alo > best_lo:
                        best_lo = alo
                    if ahi > best_hi:
                        best_hi = ahi
        lo_ppm = (1_000_000 * best_lo.numerator) // best_lo.denominator
        hi_ppm = (1_000_000 * best_hi.numerator + best_hi.denominator - 1) // best_hi.denominator
        assert hi_ppm - lo_ppm <= 1, f"k={k}: interval too wide [{lo_ppm}, {hi_ppm}]"
        out[str(k)] = {
            "d": d,
            "k": k,
            "depth_window": [t_lo, t_hi],
            "max_absence_ppm_interval": [lo_ppm, hi_ppm],
            "exceeds_half_in_window": lo_ppm > 500_000,
        }
        print(f"[PASS] d=4, k={k:2d} (depths {t_lo}..{t_hi}): max pure-boundary absence in [{lo_ppm}, {hi_ppm}] ppm")
    return out


def main() -> int:
    res = compute_window_enclosure()
    if "--write" in sys.argv:
        root_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        cert_path = os.path.join(root_dir, "certificates", "d4_finite_depth_oscillations.json")
        os.makedirs(os.path.dirname(cert_path), exist_ok=True)
        with open(cert_path, "w", encoding="utf-8") as fp:
            json.dump(res, fp, indent=2)
        print(f"Wrote {cert_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
