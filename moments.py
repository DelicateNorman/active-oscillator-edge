"""Independent finite-transform check using stationary oscillator moments."""

from flint import arb as R, acb as C, ctx
from math import factorial

ctx.prec = 1984
pi = R.pi()
a = 2
rate = R(1) / 100
q = (-2 * pi).exp()
edge = (1 + q) / (5 * (1 - q))
b = R(1) / 4 + (rate * pi.sqrt()).log() / (2 * pi) - rate / 2


def need(x):
    if not x:
        raise ArithmeticError("inconclusive moment enclosure")


def series(n):
    row = [C(1)]
    out = [R(1)]
    for d in range(1, n + 1):
        # -i Z/2 plus its conjugate, with Z' = (-a+i)Z + sign.
        ext = [C(0)] + row + [C(0)]
        r = d * a + 2 * (d % 2) * rate
        row = [
            C(0, 1) * (ext[j + 1] - ext[j]) / (2 * C(r, d - 2 * j))
            for j in range(d + 1)
        ]
        v = sum(row)
        need(v.imag.contains(0))
        out.append(v.real)
        if d in (2, 20, 100, 500, 900):
            moment = out[-1] * factorial(d) / edge**d
            need(moment > 0 and moment < 1)
            print("even moment", d, moment.str(15))
    return out


def evaluate(coeff, s):
    u = s * edge
    n = len(coeff)
    tail = u**n / factorial(n)
    need(tail < R("1e-25"))
    y = R(0)
    for v in reversed(coeff):
        y = s * y + v
    return y * (-u).exp() + R(0, tail.abs_upper())


if __name__ == "__main__":
    seq = series(900)
    for s in (R(100), R(1500)):
        H = (-(s.log() ** 2) / (8 * pi) + b * s.log()).exp()
        f = evaluate(seq, s) / (2 * H)
        need(f > 0 and f.rad() < R("1e-20"))
        print("initial scaled plus half", int(s.unique_fmpz()), f.str(16))
    try:
        evaluate(seq[:51], R(1500))
    except ArithmeticError:
        print("short expansion rejected")
    else:
        raise AssertionError("short expansion accepted")
