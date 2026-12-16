#!/usr/bin/env python3
"""Shared finite-field helpers for the elliptic-curve diagnostics."""


def curve_points_mod_p(p, A, B):
    """Affine points of y^2 = x^3 + A x + B over F_p (excludes infinity)."""
    pts = []
    for x in range(p):
        rhs = (x * x * x + A * x + B) % p
        for y in range(p):
            if (y * y - rhs) % p == 0:
                pts.append((x, y))
    return pts
