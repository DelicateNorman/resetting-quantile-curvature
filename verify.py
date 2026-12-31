"""Interval checks for single crossings of Poisson reset survival curves."""

from math import factorial

from flint import arb as A
from flint import ctx

ctx.prec = 90
pi = A.pi()


def Q(a, b=1000):
    return A(a) / b


def req(test):
    if not test:
        raise ArithmeticError("interval check failed")


# Taylor polynomials, with common tail radius below.
coefs = [
    [
        A.bernoulli(2 * n)
        / factorial(2 * n)
        * (2 * n + 1 if j >= 1 else 1)
        * (2 * n if j >= 2 else 1)
        for n in range(1, 17)
    ]
    for j in range(3)
]


def horner(a, z):
    out = a[-1]
    for c in reversed(a[:-1]):
        out = out * z + c
    return out


def rate(y):
    y2 = y * y
    h, p, q = [horner(v, y2) for v in coefs]
    err = A(0, Q(1, 10**13))
    return y + y2 / 2 + y2 * y * h + err, 1 + y + y2 * p + err, 1 + y * q + err


# S(z)=sin(sqrt(z))/sqrt(z), W(z)=2(1-cos(sqrt(z)))/z.
cs = [A((-1) ** n) / factorial(2 * n + 1) for n in range(22)]
cw = [A(2 * (-1) ** n) / factorial(2 * n + 2) for n in range(22)]


def residual(y, u, h):
    r, p, q = h
    j = r * (r - y * y)
    jp = p * (2 * r - y * y) - 2 * y * r
    v = u * u
    if u > Q(29, 10):
        a = u.sin() / u
        w = 2 * (1 - u.cos()) / v
        d = v + (v * r + r * r) * w
        dp = p * (v + 2 * r) * w
        b = v + y * y
        return 2 / pi * (p * a / d - 1 / b), 2 / pi * (
            a * (q - p * dp / d) / d + 2 * y / (b * b)
        )
    # Compute divided differences S[v,-y^2], W[v,-y^2], W[v,-y^2,-y^2] and derivatives.
    z = -y * y
    w = horner(cw, v)

    def dd(c):
        a = b = d = e = A(0)
        for f in reversed(c[1:]):
            e = e * z + d
            d = d * z + b
            b = b * z + a
            a = a * v + f
        # a = (P(v)-P(0))/v. Use b,d,e to restore the base node.
        return a + z * b, b + z * d, d + z * e

    err = A(0, Q(1, 10**17))
    s1, s2, _ = dd(cs)
    w1, w2, w3 = dd(cw)
    w += err
    s1 += err
    s2 += err
    w1 += err
    w2 += err
    w3 += err
    d = 1 + r * w + j * w1
    dp = p * w + jp * w1 - 2 * y * j * w2
    t = p * s1 - r * w1 - j * w2
    tp = q * s1 - 2 * y * p * s2 - p * w1 + 2 * y * r * w2 - jp * w2 + 4 * y * j * w3
    return 2 / pi * (t / d), 2 / pi * ((tp - t * dp / d) / d)


def cover(fn, y0, y1, u0, u1, depth=0):
    y = y0.union(y1)
    u = u0.union(u1)
    if fn(y, u):
        return 1
    if depth >= 34:
        raise ArithmeticError((fn.__name__, y, u))
    if (y1 - y0) * 3 > u1 - u0:
        m = (y0 + y1) / 2
        return cover(fn, y0, m, u0, u1, depth + 1) + cover(fn, m, y1, u0, u1, depth + 1)
    m = (u0 + u1) / 2
    return cover(fn, y0, y1, u0, m, depth + 1) + cover(fn, y0, y1, m, u1, depth + 1)


def point(y, u):
    if not (u > Q(29, 10) or u < Q(31, 10)):
        return False
    r, p, q = h = rate(y)
    if not (
        r < Q(33, 10)
        and p > 0
        and p < Q(33, 10)
        and q > 0
        and q < Q(18, 10)
        and y * q < Q(86, 100) * p
    ):
        return False
    b, d = residual(y, u, h)
    return (
        b > -Q(110)
        and b < -Q(104) + Q(55) * y + Q(6) * u * u
        and d < Q(60)
        and d > Q(47) - Q(35) * y - Q(7) * u * u
    )


def final(k, x):
    y = k * x
    if y > Q(16, 10):
        return True
    if not y < Q(17, 10):
        return False
    _, p, q = rate(y)
    g = (-x * x).exp() / pi.sqrt()
    c = g * pi / 4
    e = (-x).erfc()
    G = g + x * e
    U = Q(104) - Q(55) * y - Q(9) * k * k
    V = U - Q(6) * k * k
    W = Q(47) - Q(35) * y - Q(105, 10000) * k * k
    Z = W - Q(7) * k * k
    L = G - Q(110) * k * k * c
    H = G - k * k * c * U
    C = g / 2 - k * k * c * (x * x * U + Q(3, 2) * V)
    B = e + (Q(60) * k * k * k + Q(220) * x * k * k) * c
    T = (
        e
        - x * g
        + c
        * (
            k * k * k * ((1 + x * x) * W + Q(3, 2) * Z)
            + 2 * x * k * k * (x * x * U + Q(3, 2) * V)
        )
    )
    return L > 0 and B > 0 and C > 0 and T > k * (q / p) * H + B * C / L


def scalars():
    for y, m in [(Q(159, 100), 1), (Q(160, 100), -1)]:
        req(m * (2 * (1 - (-y).exp()) - y) > 0)
    t = Q(37, 50)

    def E(n):
        return (A(n) / (2 * t.sqrt())).erfc()

    def G(n):
        return (t + n * n * Q(1, 2)) * E(n) - n * (t / pi).sqrt() * (
            -n * n / (4 * t)
        ).exp()

    req(t * E(1) + G(2) - 2 * G(1) > 0)
    z = A(5) / 2
    w = z.sqrt()
    s = (-w).exp()
    I = J = A(0)
    for n in range(1, 5):
        b = A(n * n) / 6
        u = (z * b).sqrt()
        v = A(n) / (2 * b.sqrt())
        l = s**n * (u - v).erfc()
        h = s ** (-n) * (u + v).erfc()
        F = (l - h) / 2
        D = -n * (l + h) / (4 * w)
        f = n * (-z * b - v * v).exp() / (2 * b * (A.pi() * b).sqrt())
        J += f - z * F
        I += (n * w / 2 - 1) * s**n + 2 * (b * f + F + z * D)
    I += s**5 * (2 + w / 2 * (5 + s / (1 - s))) / (1 - s)
    J += s**5 * 9 / 25 / (1 - s)
    req(I < Q(214) and J < Q(258))
    print("Short times and weighted tails passed.")


if __name__ == "__main__":
    print("final", cover(final, A(0), Q(7, 6), A(0), A(4)), flush=True)
    print("point", cover(point, A(0), Q(16, 10), A(0), A(6)), flush=True)
    scalars()
