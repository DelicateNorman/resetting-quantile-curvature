"""High precision checks of the transform, sign test, and sample quantile curvatures."""

from mpmath import mp


def rate(y):
    return y**2 / (-mp.expm1(-y))


def comparison(y, t):
    r = rate(y)
    p = mp.diff(rate, y)

    def Q(s):
        a = mp.sqrt(s + r)
        b = 1 - mp.exp(-a)
        return b / (s + r - r * b)

    def inv(f):
        return mp.invertlaplace(f, t, method="talbot")

    q = inv(Q)
    h = inv(lambda s: Q(s) ** 2)
    x = inv(lambda s: Q(s) ** 3)
    qt = inv(lambda s: s * Q(s) - 1)
    qtt = inv(lambda s: s * (s * Q(s) - 1))
    qr = h - t * q
    qrr = 2 * x - 2 * t * h + t * t * q
    qrt = inv(lambda s: s * Q(s) ** 2) - q - t * qt
    slope = -qr / qt
    curvature = -(qrr + 2 * qrt * slope + qtt * slope * slope) / qt

    def cut(u):
        # Imaginary part on the upper edge, evaluated as a complex quotient.
        b = 1 - mp.exp(-1j * u)
        return -2 * u / mp.pi * mp.im(b / (-u * u - r * b)) * mp.exp(-t * (r + u * u))

    spectral = 2 * y / p * mp.exp(-t * (r - y * y)) + mp.quad(cut, [0, y, 3, 7, mp.inf])
    if abs(spectral / q - 1) > mp.mpf("1.e-27"):
        raise ArithmeticError("cut and inversion disagree")
    if t >= mp.mpf("0.74") and y < mp.mpf("1.59") and t * (qrt * q - qr * qt) >= qr * q:
        raise ArithmeticError("normalized sign failed")
    if y > mp.mpf("1.6") and qr <= 0:
        raise ArithmeticError("high rate sign failed")
    return curvature


def main():
    for y in [".01", ".5", "1.58", "2.5"]:
        values = [comparison(mp.mpf(y), mp.mpf(t)) for t in [".1", ".74", "2", "8"]]
        print("Sample quantile curvatures at y =", y, *[mp.nstr(c, 9) for c in values])
    Z = mp.mpf("2.5")
    I = J = 0
    for n in range(1, 9):
        b = mp.mpf(n) ** 2 / 6

        def weighted(t, n=n):
            return (
                mp.exp(-Z * t - n * n / (4 * t))
                * n
                / (2 * mp.sqrt(mp.pi) * t ** mp.mpf("2.5"))
            ) * (n * n / (4 * t) - mp.mpf("1.5"))

        I += mp.quad(lambda t, w=weighted: t * abs(w(t)), [0, b, mp.inf])
        J -= mp.quad(weighted, [b, mp.inf])
    if I >= mp.mpf(".214") or J >= mp.mpf(".258"):
        raise ArithmeticError("tail checks failed")
    print("Weighted integrals through n = 8", mp.nstr(I, 12), mp.nstr(J, 12))


if __name__ == "__main__":
    mp.dps = 42
    main()
