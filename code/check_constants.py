"""Rational checks of the decimal inequalities used in the analytic parts of the paper.

Every quantity is an exact fraction. The pentagon radius g = 1/(2 cos(pi/10)) is the smallest
positive root of p(x) = 5x^4 - 5x^2 + 1, and p > 0 on (0, g), p < 0 just above g, so the sign of
p at a rational point decides on which side of g it lies. Run: python3 check_constants.py
"""
from fractions import Fraction as Q

checks = []


def check(name, cond):
    checks.append((name, bool(cond)))


def p(x):
    return 5 * x**4 - 5 * x**2 + 1


def below_g(x):
    """x < g for 0 < x < 0.85 (p has no other root in that range)."""
    return 0 < x < Q(85, 100) and p(x) > 0


def above_g(x):
    return 0 < x < Q(85, 100) and p(x) < 0


g_lo, g_hi = Q(5257311, 10**7), Q(5257312, 10**7)
check("bracket of g", below_g(g_lo) and above_g(g_hi))
eps = Q(7, 10**6)

# Section 3: the range g < R <= 0.526
r, c = Q(526, 1000), Q(5257, 10000)
check("0.5257 < g < 0.526", below_g(c) and above_g(r) and g_lo > c and g_hi < r)
check("d > 0.16 when q > 0.5257", c**2 - Q(1, 4) > Q(16, 100) ** 2)
check("|U| < 0.001", (r**2 - c**2) / (2 * Q(16, 100)) < Q(1, 1000))
check("vertex radii > 0.524", c - Q(1, 1000) > Q(524, 1000))
check("barycentric weight > 0.23", Q(16, 100) / (Q(16, 100) + r) > Q(23, 100))
lo = Q(524, 1000)
# D(w) = 1/(2 w sqrt(4w-1)); D(0.526^2)/D(0.524^2) > 0.9, squared to avoid roots
check("D ratio > 0.9", lo**4 * (4 * lo**2 - 1) > Q(9, 10) ** 2 * r**4 * (4 * r**2 - 1))
check("0.23 * 4.5 > 1", Q(23, 100) * Q(45, 10) > 1)

# Section 4: certificate radius
leaf = Q(525720, 10**6)
check("leaf radius < g - 7e-6", leaf + eps < g_lo)

# Section 6: stability constants
check("g - 7e-6 > 0.5257", g_lo - eps > c)
check("1/0.035 <= 29", Q(1) / Q(35, 1000) <= 29)
check("(R+q)(R-q)/(2d) <= 99 eps", 2 * r * 30 / (2 * Q(16, 100)) <= 99)
check("t_i, R stay in [0.524, 0.526]", g_hi + 29 * eps < r and g_lo - 100 * eps > lo)
# |cos A| < 0.85 on the box [0.524, 0.526]^2: cos A = (s^2+t^2-1)/(2st) < 0 there and
# s^2+t^2-1+1.7st is increasing in s and t, so its minimum is at s = t = 0.524.
check("cos A > -0.85 on the box", 2 * lo**2 - 1 + Q(17, 10) * lo**2 > 0)
check("cos A < 0 on the box", 2 * r**2 - 1 < 0)
# |dA/ds| = |s^2 - t^2 + 1| / (2 s^2 t sin A) < 1.003 / (2 * 0.524^3 * (1/2)) < 8
check("numerator < 1.003", 1 + r**2 - lo**2 < Q(1003, 1000))
check("sin A > 1/2", 1 - Q(85, 100) ** 2 > Q(1, 4))
check("partial derivatives < 8", Q(1003, 1000) < 8 * 2 * lo**3 * Q(1, 2))
check("1040 = 8*(29+101), 1616 = 8*202, 464 = 8*58", (8 * 130, 8 * 202, 8 * 58) == (1040, 1616, 464))
check("position error < 2000 eps", 101 + r * 3120 < 2000)
check("eta = 2000 eps <= 0.014", 2000 * eps <= Q(14, 1000))
check("neighborhoods disjoint", 2 * Q(14, 1000) < Q(6, 10))

# Section 6: five-disk cover of the Reuleaux pentagon
lo_c72, hi_c72 = Q(309, 1000), Q(31, 100)   # cos 72 = (sqrt5 - 1)/4
check("0.309 < cos72", (4 * lo_c72 + 1) ** 2 < 5)
check("cos72 < 0.31", (4 * hi_c72 + 1) ** 2 > 5)
cc = Q(1, 12)
check("vertex at 72 degrees", r**2 + cc**2 - 2 * c * lo_c72 * cc < Q(51, 100) ** 2)
check("1 - g <= 0.475", 1 - Q(475, 1000) <= g_lo)
check("cut ray at 108 degrees", Q(475, 1000) ** 2 + cc**2 + 2 * Q(475, 1000) * hi_c72 * cc < Q(51, 100) ** 2)
check("vertex at 0 degrees", g_hi - cc < Q(51, 100))
check("rescaled radius < 0.5257", Q(51, 100) * (1 + Q(14, 1000) / (1 - g_hi)) < c)

bad = [n for n, ok in checks if not ok]
for n, ok in checks:
    print(("ok   " if ok else "FAIL ") + n)
print(f"{len(checks) - len(bad)} of {len(checks)} rational checks passed")
raise SystemExit(1 if bad else 0)
