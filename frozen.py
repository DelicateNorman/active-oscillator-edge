"""Independent finite-level enclosures by freezing the killing rate on small cells."""

from flint import arb as R, ctx

ctx.prec = 180
P = R.pi()
H = 2 * P
Q = (-H).exp()
X = (1 + Q) / (5 * (1 - Q))
rate = R(1) / 100
b = R(1) / 4 + (rate * P.sqrt()).log() / H - rate / 2


def mesh(n, k):
    t = [P / 2 * (R(i) / n) ** k for i in range(n + 1)]
    t = t + [P - z for z in t[-2::-1]]
    cells = []
    for u, v in zip(t, t[1:]):
        I = u.union(v)
        box = (-2 * I).exp() * I.sin()
        cells.append((v - u, max(R(0), box.lower()), box.upper()))
    return cells


def update(x, y, t, z):
    # Favorable, unfavorable weights. The generator has nonpositive eigenvalues.
    w = (z * z + rate * rate).sqrt()
    k = rate / (w + z)
    r = (-t * rate * (1 - k)).exp()
    p = (-t * (rate + z + w)).exp()
    den = 1 + k * k
    m = (r + k * k * p) / den
    n = k * (r - p) / den
    l = (p + k * k * r) / den
    return m * x + n * y, n * x + l * y


def enclose(base, level, cells, tail=6):
    s = R(base) * Q ** (-level)
    x = X0 = R(1) / 2
    y = Y0 = R(0)
    for _ in range(level + tail):
        for dt, lo, hi in cells:
            x, y = update(x, y, dt, s * hi)
            X0, Y0 = update(X0, Y0, dt, s * lo)
        x, y = y, x
        X0, Y0 = Y0, X0
        s *= Q
    L = R(base).log() + level * H
    factor = (L**2 / (4 * H) - b * L).exp()
    return (x + y) * factor * (-2 * s * X).exp(), (X0 + Y0) * factor


def phase(base, level, cells):
    # Start with only the favorable half of the stationary mixture.
    # Multiply by the infinite correction for all later levels.
    a, c = enclose(base, level, cells)
    t = R(base) * Q ** (-level)
    if not t > 10**8:
        raise ArithmeticError("tail outside range")
    err = 2 / t.sqrt().sqrt() / (1 - Q.sqrt().sqrt())
    return a * (-err).exp(), c * err.exp()


if __name__ == "__main__":
    cells = mesh(8192, 6)
    first = phase(100, 4, cells)
    second = phase(1500, 4, cells)
    low = second[0] / first[1]
    high = second[1] / first[0]
    for name, pair in [
        ("phase 100", first),
        ("phase 1500", second),
        ("second / first", (low, high)),
    ]:
        print(name, *(x.str(12) for x in pair))
    if not (low > R("3.68") and high < R("3.77")):
        raise ArithmeticError("comparison failed")
