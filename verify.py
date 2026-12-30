"""Ball certificate for a nonconstant phase at a=2 throughout a rate interval."""

from flint import ctx, arb as R, fmpq as Q

ctx.prec = 180
pi = R.pi()
h = 2 * pi
q = (-h).exp()
M = 2 * (1 + q) / 5
X = (1 + q) / (5 * (1 - q))


def need(b):
    if not b:
        raise ArithmeticError("unproved inequality")


def bounds(s, lo, hi):
    d = 1 / s.sqrt().sqrt()
    m = (-2 * d).exp() * (1 - d * d / 6)
    cap = pi**2 * hi**2 / (q * s).sqrt()
    low = (-d - cap).exp() * (1 - (-s.sqrt()).exp())
    high = cap.exp() * (
        1 / m.sqrt()
        + 2 * (pi * s).sqrt() * (-m * s.sqrt()).exp()
        + R(1).exp() * s * (-M * s).exp() / (lo**2 * pi.sqrt())
    )
    tail = 2 * d * q.sqrt().sqrt() / (1 - q.sqrt().sqrt())
    return low * (-tail).exp(), high * tail.exp()


def run(s0, s1, lo, hi, factor, report=False):
    need(lo >= Q(1, 1000) and hi <= Q(1, 100) and s0 >= 100 and s1 > s0)
    lo, hi = R(lo), R(hi)
    need(q > R(1) / 600 and q < R(1) / 500 and M > R(2) / 5)
    # On the tail, t=sqrt(s)>=100. Both ratios decrease in t.
    t = R(100)
    need((-R(1) / 5).exp() * (1 - R(1) / 600) > R(4) / 5)
    need(2 * pi.sqrt() * t**2 * (-4 * t / 5).exp() < R(1) / 100)
    need(R(2000000) * t**3 * (-2 * t * t / 5).exp() < R(1) / 100)
    need(pi**2 * hi**2 / q.sqrt() < R(1) / 40)
    need(pi.sqrt() * R(2) > R(1).exp())
    # For log H(s0)/H(s1) discard the favorable no-flip factor in H.
    b = R(1) / 4 + (hi * pi.sqrt()).log() / h
    scale = ((s1.log() - s0.log()) * ((s0.log() + s1.log()) / (4 * h) - b)).exp()
    fmin = (-pi * hi - 2 * X * q * s1).exp()
    low = bounds(s1, lo, hi)[0]
    high = bounds(s0, lo, hi)[1]
    ratio = fmin * scale * low / high
    if report:
        for name, x in zip(
            [
                "initial",
                "scale",
                "later product lower",
                "earlier product upper",
                "phase ratio lower",
            ],
            [fmin, scale, low, high, ratio],
        ):
            print(name, x.str(14))
    need(ratio > factor)


if __name__ == "__main__":
    args = [R(100), R(1500), Q(1, 1000), Q(1, 100), Q(137, 100)]
    run(*args, report=True)
    for i, value in [
        (0, R(1500)),
        (1, R(101)),
        (2, Q(1, 100000)),
        (3, Q(1, 10)),
        (4, Q(14, 10)),
    ]:
        case = args.copy()
        case[i] = value
        try:
            run(*case)
        except ArithmeticError:
            print("rejected field", i)
        else:
            raise AssertionError("control accepted")
