"""Independent O(t^2) test using the Hill transfer matrix and exact interpolation."""

from fractions import Fraction as F
from math import factorial as fact


def trace_coeffs(widths, delta):
    # Multiply 2x2 propagators as series in the spectral parameter.
    def mul(A, B):
        a, b, c, d = A
        e, f, g, h = B
        return a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h

    R = [(1, 0, 0, 1)] + [(0,) * 4] * 3
    for i, h in enumerate(widths):
        z = 1 - (-1) ** i * delta
        # first layer light so density is 1-delta
        T = []
        for j in range(4):
            k = (-z) ** j
            C = k * h ** (2 * j) / fact(2 * j)
            T.append(
                (
                    C,
                    k * h ** (2 * j + 1) / fact(2 * j + 1),
                    k * h ** (2 * j - 1) / fact(2 * j - 1) if j else 0,
                    C,
                )
            )
        R = [
            tuple(map(sum, zip(*(mul(T[j], R[m - j]) for j in range(m + 1)))))
            for m in range(4)
        ]
    t = [r[0] + r[3] for r in R]
    assert t[:2] == [2, -1]
    return t[2], -t[3]


def coefficient(values, order):
    # degree <=8 through nine symmetric rational nodes
    out = F(0)
    for x, y in values.items():
        c = [F(1)]
        for z in values:
            if x == z:
                continue
            c = [(b - z * a) / (x - z) for a, b in zip(c + [0], [0] + c)]
        out += c[order] * y
    return out


def trial(vel, d, K):
    m = len(vel)
    assert sum(vel) == vel[0] == 0
    h = F(1, 2 * m)
    a = F(1, 48 * m * m)
    mu = K * a
    data = {}
    for j in range(-4, 5):
        eps = h * j / 100
        widths = []
        for i, v in enumerate(vel):
            widths.extend([h, h + eps * (vel[(i + 1) % m] - v)])
        assert min(widths) > 0
        c2, c3 = trace_coeffs(widths, d)
        r1 = c2 - F(1, 12)
        r2 = F(1, 360) + 2 * c2 * r1 - c3
        data[eps] = (2 * r1**2 - r2 + mu * r1) / d**2
    direct = coefficient(data, 2)
    assert coefficient(data, 1) == 0
    ramps = []
    g = F(0)
    for v in vel:
        ramps.append((1, g, -2 * v))
        g -= 2 * v * h
        ramps.append((-1, g, 0))
    assert g == 0
    avg = sum(h * (g + b * h / 2) for u, g, b in ramps)
    bulk = F(0)
    for u, g, b in ramps:
        g -= avg
        mean_f = -u * h**2 / 12
        bulk += (4 - 2 * d * u) * (h * g * g + h**2 * b * g + h**3 * b * b / 3) + (
            2 * d * mean_f - mu
        ) * b * b * h
    switch = 2 * F(K - 4, 96 * m**3) * sum(v * v for v in vel)
    assert direct == bulk + switch and direct != bulk and direct != bulk + 2 * switch
    print(m, d, K, direct, bulk, switch)


if __name__ == "__main__":
    print("M delta K direct bulk interface")
    for v in ([0, 1, -2, 1], [0, -3, 2, -1, 2], [0, 1, -1, 1, -1, 1, -1]):
        for d in (F(1, 9), F(1, 2), F(99, 100)):
            for K in (6, 11):
                trial(v, d, K)
