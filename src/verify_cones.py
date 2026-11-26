#!/usr/bin/env python3
"""
Exact Integer Outer-Cone Prover & Read-Only Certificate Verifier for:
  1. Theorem 5A Part I: ALL finite degrees d = 3..25 at k = 3
  2. Theorem 5C (Positive d = 4 Cone Map): k = 3, 4, and k = 15..38

Audit-hardened against Codex gpt-6.2-astra review (2026-11-26):
  - Enforces strict CCW-convexity (orient > 0) on EVERY intermediate polygon (res, base,
    and final outputs) whenever len(poly) >= 3.
  - Handles degenerate 1-vertex and 2-vertex cones rigorously (rejects empty cones, checks
    exact ray equality for singletons, checks BOTH collinearity AND projected segment
    membership for 2-vertex edges).
  - Enforces v >= w (-x - 2y <= -1) on every product-space outer approximation.
  - Uses pure integer arithmetic for all soundness assertions (float is used ONLY as a
    heuristic hint to propose normal directions; every halfspace RHS is computed via exact
    Fraction ceiling and containment is asserted via exact integer determinants).
  - Never claims unverified outer invariants (e.g. a >= c on outer polygons); Part I soundness
    requires only conservative outer containment, nonnegativity, and the exact root test.
  - Separates `--generate` (writes certificates) from default read-only `--verify` (replays
    exact parameters from the saved certificate and verifies every exact numerator,
    denominator, ppm bound, and vertex count without modifying any file on disk!).
"""
from fractions import Fraction
from math import gcd
import argparse
import json
import os
import sys
import time


def primitive(ray: tuple[int, int, int]) -> tuple[int, int, int] | None:
    a, b, c = ray
    if a == 0 and b == 0 and c == 0:
        return None
    assert a >= 0 and b >= 0 and c >= 0, f"Negative cone coordinate: {ray}"
    g = gcd(gcd(a, b), c)
    return (a // g, b // g, c // g)


def orient(p: tuple[int, int, int], q: tuple[int, int, int], r: tuple[int, int, int]) -> int:
    a, b, c = p
    u, v, w = q
    x, y, z = r
    return a * (v * z - w * y) + b * (w * x - u * z) + c * (u * y - v * x)


def proj_xy(ray: tuple[int, int, int]) -> tuple[Fraction, Fraction]:
    s = ray[0] + ray[1] + ray[2]
    assert s > 0
    return (Fraction(ray[0], s), Fraction(ray[1], s))


def assert_strict_convex_and_contains(outer: tuple[tuple[int, int, int], ...], inner: tuple[tuple[int, int, int], ...]) -> None:
    """Rigorous exact integer check of convexity of `outer` AND containment of every ray of `inner`."""
    assert len(outer) >= 1, "Empty outer cone!"
    assert len(inner) >= 1, "Empty inner cone!"
    if len(outer) == 1:
        o0 = outer[0]
        assert all(v == o0 for v in inner), "Singleton containment failed!"
        return
    if len(outer) == 2:
        o0, o1 = outer
        p0, p1 = proj_xy(o0), proj_xy(o1)
        lo_x, hi_x = min(p0[0], p1[0]), max(p0[0], p1[0])
        lo_y, hi_y = min(p0[1], p1[1]), max(p0[1], p1[1])
        for v in inner:
            assert orient(o0, o1, v) == 0, "Collinearity failed for 2-vertex cone!"
            pv = proj_xy(v)
            assert lo_x <= pv[0] <= hi_x and lo_y <= pv[1] <= hi_y, "Point outside 2-vertex segment!"
        return
    n = len(outer)
    for i in range(n):
        turn = orient(outer[i - 1], outer[i], outer[(i + 1) % n])
        assert turn > 0, f"Non-strictly-convex vertex at {i}: orient={turn}"
    for v in inner:
        for i in range(n):
            assert orient(outer[i - 1], outer[i], v) >= 0, "Outer polygon containment failed!"


def hull(rays) -> tuple[tuple[int, int, int], ...]:
    unique = {v for ray in rays if (v := primitive(ray)) is not None}
    assert len(unique) >= 1, "Empty ray set in hull()"
    ordered = sorted(unique, key=proj_xy)
    if len(ordered) < 3:
        poly = tuple(ordered)
        assert_strict_convex_and_contains(poly, tuple(ordered))
        return poly

    def chain(items):
        acc = []
        for v in items:
            while len(acc) >= 2 and orient(acc[-2], acc[-1], v) <= 0:
                acc.pop()
            acc.append(v)
        return acc

    poly = tuple(chain(ordered)[:-1] + chain(reversed(ordered))[:-1])
    assert_strict_convex_and_contains(poly, tuple(ordered))
    return poly


def outer_adaptive_safe(
    poly: tuple[tuple[int, int, int], ...],
    max_verts: int = 32,
    max_bits: int = 120,
    grid: int = 10**30,
    enforce_v_ge_w: bool = False,
) -> tuple[tuple[int, int, int], ...]:
    """Exact conservative outer-bounding polygon containing `poly`."""
    assert len(poly) >= 1
    if len(poly) <= max_verts and max(max(v).bit_length() for v in poly) <= max_bits:
        assert_strict_convex_and_contains(poly, poly)
        if enforce_v_ge_w:
            assert all(v[1] >= v[2] for v in poly)
        return poly

    pts = [proj_xy(v) for v in poly]
    n = len(pts)
    norm_set = {(-1, 0), (0, -1), (1, 1), (1, 0), (0, 1), (-1, -1), (1, -1), (-1, 1)}
    if enforce_v_ge_w:
        norm_set.add((-1, -2))  # -x - 2y <= -1  <=>  y >= 1 - x - y = z  <=>  v >= w

    k_keep = min(n, max(1, max_verts - 9))
    for j in range(k_keep):
        i = (j * n) // k_keep
        x1, y1 = pts[i]
        x2, y2 = pts[(i + 1) % n]
        dx = float(x2 - x1)
        dy = float(y2 - y1)
        mag = max(abs(dx), abs(dy))
        if mag > 1e-30:
            q_scale = 100000
            nx = int(round((dy / mag) * q_scale))
            ny = int(round((-dx / mag) * q_scale))
            g = gcd(abs(nx), abs(ny))
            if g > 0:
                norm_set.add((nx // g, ny // g))

    halfspaces = []
    for nx, ny in sorted(norm_set):
        mx = max(nx * x + ny * y for x, y in pts)
        num = (mx.numerator * grid + mx.denominator - 1) // mx.denominator
        if (nx, ny) == (-1, 0) and num > 0:
            num = 0
        if (nx, ny) == (0, -1) and num > 0:
            num = 0
        if (nx, ny) == (1, 1) and num > grid:
            num = grid
        if enforce_v_ge_w and (nx, ny) == (-1, -2) and num > -grid:
            num = -grid
        halfspaces.append((nx, ny, num))

    clip_poly = [(Fraction(0), Fraction(0)), (Fraction(grid), Fraction(0)), (Fraction(0), Fraction(grid))]
    for nx, ny, rhs in halfspaces:
        assert len(clip_poly) >= 1, "Empty clipped polygon!"
        out = []
        m = len(clip_poly)
        for i in range(m):
            p1, p2 = clip_poly[i], clip_poly[(i + 1) % m]
            d1 = nx * p1[0] + ny * p1[1] - rhs
            d2 = nx * p2[0] + ny * p2[1] - rhs
            if d1 <= 0:
                out.append(p1)
                if d2 > 0:
                    t = -d1 / (d2 - d1)
                    out.append((p1[0] + t * (p2[0] - p1[0]), p1[1] + t * (p2[1] - p1[1])))
            elif d2 <= 0:
                t = -d1 / (d2 - d1)
                out.append((p1[0] + t * (p2[0] - p1[0]), p1[1] + t * (p2[1] - p1[1])))
        clip_poly = out

    outer_rays = []
    for X, Y in clip_poly:
        Z = Fraction(grid) - X - Y
        assert X >= 0 and Y >= 0 and Z >= 0
        if enforce_v_ge_w:
            assert Y >= Z, f"v >= w violated: {Y} < {Z}"
        lcm_d = X.denominator * Y.denominator // gcd(X.denominator, Y.denominator)
        lcm_d = lcm_d * Z.denominator // gcd(lcm_d, Z.denominator)
        a, b, c = int(X * lcm_d), int(Y * lcm_d), int(Z * lcm_d)
        if a + b + c > 0:
            outer_rays.append(primitive((a, b, c)))

    outer = hull(outer_rays)
    assert_strict_convex_and_contains(outer, poly)
    if enforce_v_ge_w:
        assert all(v[1] >= v[2] for v in outer)
    return outer


def children_safe(
    incoming: tuple[tuple[int, int, int], ...],
    m: int,
    max_verts: int = 32,
    max_bits: int = 120,
    grid: int = 10**30,
) -> tuple[tuple[int, int, int], ...]:
    """Conservative exact outer cone for all m-fold coordinatewise products of incoming factors."""
    assert m >= 1 and len(incoming) >= 1
    factors = hull((b + c, a + b, b) for a, b, c in incoming)
    res: tuple[tuple[int, int, int], ...] = ((1, 1, 1),)
    base = factors
    rem = m
    while rem > 0:
        if rem & 1:
            prod = hull((u * i, v * j, w * k) for u, v, w in res for i, j, k in base)
            res = outer_adaptive_safe(prod, max_verts=max_verts, max_bits=max_bits, grid=grid, enforce_v_ge_w=True)
        rem >>= 1
        if rem > 0:
            sq = hull((u * i, v * j, w * k) for u, v, w in base for i, j, k in base)
            base = outer_adaptive_safe(sq, max_verts=max_verts, max_bits=max_bits, grid=grid, enforce_v_ge_w=True)
    out = hull((u, v - w, w) for u, v, w in res)
    return outer_adaptive_safe(out, max_verts=max_verts, max_bits=max_bits, grid=grid, enforce_v_ge_w=False)


def fraction_at_root(P: tuple[tuple[int, int, int], ...], d: int) -> tuple[Fraction, tuple[int, int, int]]:
    assert len(P) >= 1, "Empty cone at root!"
    best_f = None
    best_r = None
    for a, b, c in P:
        num = (b + c) ** d
        den = num + (a + b) ** d - (b ** d)
        assert den > 0, f"Nonpositive root denominator for ray {(a, b, c)}"
        f = Fraction(num, den)
        if best_f is None or f > best_f:
            best_f = f
            best_r = (a, b, c)
    assert best_f is not None and best_r is not None
    return best_f, best_r


def run_case(d: int, k: int, max_depth: int, max_verts: int, max_bits: int, grid: int) -> dict:
    p = q = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    for depth in range(1, max_depth + 1):
        np_ = children_safe(q, d - 1, max_verts=max_verts, max_bits=max_bits, grid=grid)
        nq_ = children_safe(p, k - 1, max_verts=max_verts, max_bits=max_bits, grid=grid)
        if depth >= 3:
            assert all(b + c > 0 and a + b > 0 for a, b, c in np_)
            assert all(b + c > 0 and a + b > 0 for a, b, c in nq_)
        p, q = np_, nq_
        f, worst = fraction_at_root(q, d)
        if f < Fraction(1, 2):
            abs_ub_ppm = (1_000_000 * f.numerator + f.denominator - 1) // f.denominator
            freq_lb_ppm = 1_000_000 - abs_ub_ppm
            assert Fraction(freq_lb_ppm, 1_000_000) <= Fraction(1, 1) - f
            return {
                "d": d,
                "k": k,
                "depth": depth,
                "girth": 2 * depth + 4,
                "params": {"max_verts": max_verts, "max_bits": max_bits, "grid_exp10": len(str(grid)) - 1},
                "abs_upper_bound_exact": f"{f.numerator}/{f.denominator}",
                "abs_upper_bound_ppm": abs_ub_ppm,
                "freq_lower_bound_pct_floor": f"{freq_lb_ppm / 10000:.4f}%",
                "hull_verts": len(q),
                "worst_ray": [str(worst[0]), str(worst[1]), str(worst[2])],
                "all_intermediate_strict_ccw_convex": True,
            }
    raise RuntimeError(f"Failed to certify (d={d}, k={k}) within max_depth={max_depth}")


def build_part1() -> dict:
    # Unified strong parameters: max_verts=60 for d<=7 (gives clean >0.15% margin at d=5!), 26 for d>=8
    certs = {}
    for d in range(3, 26):
        mv = 60 if d <= 8 else 26
        rec = run_case(d, 3, max_depth=22, max_verts=mv, max_bits=120, grid=10**30)
        certs[str(d)] = rec
        print(
            f"[PASS] 5A Part I d={d:2d}, k=3: L={rec['depth']:2d}, g>={rec['girth']:2d} | "
            f"abs <= {rec['abs_upper_bound_ppm']/1e6:.6f} | freq >= {rec['freq_lower_bound_pct_floor']} | verts={rec['hull_verts']}",
            flush=True,
        )
    return certs


def build_d4_map() -> dict:
    # Unified exact integer parameters: fast (<30s full replay) & strictly conservative (v >= w enforced)
    certs = {}
    ks = [3, 4] + list(range(15, 39))
    for k in ks:
        md = 42 if k == 4 else 16
        mv = 58 if k == 4 else 52
        rec = run_case(4, k, max_depth=md, max_verts=mv, max_bits=72, grid=10**18)
        certs[str(k)] = rec
        print(
            f"[PASS] d=4 map k={k:2d}: L={rec['depth']:2d}, g>={rec['girth']:2d} | "
            f"abs <= {rec['abs_upper_bound_ppm']/1e6:.6f} | freq >= {rec['freq_lower_bound_pct_floor']} | verts={rec['hull_verts']}",
            flush=True,
        )
    return certs


def verify_saved(cert_path: str) -> None:
    saved = json.load(open(cert_path, "r", encoding="utf-8"))
    for key, expected in saved.items():
        p = expected["params"]
        got = run_case(
            expected["d"],
            expected["k"],
            max_depth=expected["depth"],
            max_verts=p["max_verts"],
            max_bits=p["max_bits"],
            grid=10 ** p["grid_exp10"],
        )
        assert got["depth"] == expected["depth"], f"depth mismatch on {key}"
        assert got["girth"] == expected["girth"], f"girth mismatch on {key}"
        assert got["abs_upper_bound_exact"] == expected["abs_upper_bound_exact"], f"exact fraction mismatch on {key}"
        assert got["abs_upper_bound_ppm"] == expected["abs_upper_bound_ppm"], f"ppm mismatch on {key}"
        assert got["hull_verts"] == expected["hull_verts"], f"hull_verts mismatch on {key}"
    print(f"[VERIFIED READ-ONLY] {cert_path}: {len(saved)}/{len(saved)} exact integer certificates reproduced bit-for-bit!")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", choices=["part1", "d4map", "all"], default="all")
    ap.add_argument("--generate", action="store_true", help="Generate and write certificates (default is read-only verify)")
    args = ap.parse_args()

    root_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    cert_dir = os.path.join(root_dir, "certificates")
    p1_path = os.path.join(cert_dir, "theorem5a_part1_d3_to_25.json")
    d4_path = os.path.join(cert_dir, "theorem5c_d4_positive_map.json")

    t0 = time.time()
    if args.generate:
        os.makedirs(cert_dir, exist_ok=True)
        if args.suite in ("part1", "all"):
            c1 = build_part1()
            with open(p1_path, "w", encoding="utf-8") as fp:
                json.dump(c1, fp, indent=2)
        if args.suite in ("d4map", "all"):
            c4 = build_d4_map()
            with open(d4_path, "w", encoding="utf-8") as fp:
                json.dump(c4, fp, indent=2)
    else:
        if args.suite in ("part1", "all"):
            verify_saved(p1_path)
        if args.suite in ("d4map", "all"):
            verify_saved(d4_path)
    print(f"Elapsed: {time.time() - t0:.2f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
