"""Exact symbolic checks for the arc identities, normal equation, and safety margins."""

import sympy as s

R = s.Rational
b, t, x, d, z, y, v, u, g, w, m, e = s.symbols("b t x d z y v u g w m e", real=True)


def avg(f):
    return s.integrate(s.expand(f), (x, 0, 1))


# Fastest path, each variation of height parameterized from its own end
tau = t**2 / 3
p = t**2 * (1 - x**2) / 2
v2 = t**2 * x**2
V = lambda y: 4 * y**2 - 2 * d * y + R(24, 5)
W = lambda y: 2 * d * y - R(48, 5)
assert s.expand(avg(p * v2) / 2 - R(3, 10) * tau**2) == 0
arc = sum(V(b + k * p) + W(b + k * p) * v2 for k in (1, -1)) / 2
D = 4 * b**2 + 2 * d * b * (tau - 1) + R(24, 5) * (tau - 1) ** 2
assert s.expand(avg(arc) - D) == 0
# The cubic tilt in the first and second variations
J = 4 * (y + e * g) ** 2 + (2 * d * (y + e * g) - m) * (v + e * w) ** 2
linear = s.expand(J).coeff(e, 1)
quad = s.expand(J).coeff(e, 2)
total = lambda F: s.diff(F, y) * v + s.diff(F, v) * u + s.diff(F, g) * w
A = 8 * y - 2 * d * (1 + v**2)
B = 2 * m - 4 * d * y
assert (
    s.expand(linear - total(2 * (2 * d * y - m) * v * g) - (A + B * u + 2 * d) * g) == 0
)
assert (
    s.expand(quad - total(2 * d * v * g**2) - (4 - 2 * d * u) * g**2 + B * w**2 / 2)
    == 0
)
assert s.expand(total(A) - (8 - 4 * d * u) * v) == 0
assert s.expand(total(B) + 4 * d * v) == 0


def minimum(f):
    pol = s.Poly(f, y)
    a, b, c = pol.all_coeffs()
    assert a > 0
    return c - b * b / (4 * a)


assert minimum(4 * y**2 - 39 * y + 120) > 0
assert minimum(4 * (6 - 3 * y / 2) ** 2 + R(24, 5) * (y - 1) ** 2) == R(648, 23)
j = R(24, 5)
assert (j * R(15, 4)) ** 2 * 48 < 125**2
large = j * R(9, 16) - R(9, 16) - R(9, 10)
assert large == R(99, 80)
assert 48 * (large * 16) ** 2 > 125**2
assert R(192, 5) * ((j - R(1, 4)) * R(11, 5) ** 2) ** 2 > 125**2
assert 30 * R(648, 23) ** 2 > 125**2
assert (2 * j - R(1, 2)) / 4 == R(91, 40) > R(9, 4)
assert 8 * R(91, 40) - 17 - R(1, 2) == R(7, 10)
assert 4 * R(91, 40) + 2 * j - 17 > R(7, 10)
assert 12**3 < 42**2 and 4**2 * 12 < 14**2
h = R(1, 100)
assert 56 * h < R(7, 10)
assert 24 * h * h + 35 * h < R(1, 2)
assert 600**2 * 48 < (4200 - 2) ** 2
print(
    "arc identity, two variation coefficients, curvature derivatives and rational margins OK"
)
print("minimum at intermediate arc lengths:", R(648, 23))
print("positive gaps:", R(7, 10) - 56 * h, R(1, 2) - 24 * h * h - 35 * h)
