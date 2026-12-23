from common import *

B = CM(S)


def test(H, l, m):
    # (cos(us), i sin(us)/tan s) or any real multiple
    A = CM(8, 4)
    A[0, 0] = H
    A[1, 0] = 1
    for i in range(3):
        A[2 + i, 1 + i] = l
        for j in range(3):
            A[5 + i, 1 + j] = C(-l * M[i, j], m if i == j else 0)
    return pd((-(A.conjugate().transpose() * B * A)).tolist())


def response(s, u, near):
    b = beta(s)
    l = (u * s).cos()
    m = u * (u * s).sinc() * s.cos() / s.sinc()
    if not near:
        H = (
            1 / (1 + C(0, u * (u * s).sinc() / s.sinc()) * (C(0, K * u)).exp())
            - l * (b / C(0, m - l) + b.conjugate() / C(0, m + l)) / 2
        )
    else:
        # Taylor divided differences about u=1
        w = u - 1
        c = s.cos() / s.sinc()
        L = C(c, K)
        z = K * w
        e2 = -K * K * (z / 2).sinc() ** 2 / 2

        # (sinc(z)-1)/z by Taylor with absolute error
        def rem(z):
            a = -R(1) / 121645100408832000
            for j in range(8, 0, -1):
                a = (-1) ** j / R.fac_ui(2 * j + 1) + z * z * a
            return z * a + R(0, (abs(z) ** 19 / R.fac_ui(21)).upper())

        e = C(e2, K * K * rem(z))
        q = s * w
        r = -s * s * (q / 2).sinc() ** 2 / 2 + c * s * rem(q)
        J = e + r + C(0, K * c) + w * (e * c + C(0, K * r) + w * e * r)
        H = (
            J / (L * (L + w * J))
            + (-s * q * (q / 2).sinc() ** 2 / 2 - s * rem(q) - s * s.tan() * q.sinc())
            / (L * q.sinc())
            - b.conjugate() * l / C(0, 2 * (m + l))
        )
    return H, l, m


def run():
    # tail u>=40
    need(test(C(R(0, ".08"), R(0, ".08")), ball(0, ".026"), R(1)), "tail")
    count = 0

    def cover(a, b, c, d, near, depth):
        nonlocal count
        count += 1
        if test(*response(ball(c, d) * pi / 94, ball(a, b), near)):
            return
        need(depth < 32, (a, b, c, d))
        if (b - a) > R(".002") * (1 + b * b) * (d - c):
            h = (a + b) / 2
            cover(a, h, c, d, near, depth + 1)
            cover(h, b, c, d, near, depth + 1)
        else:
            h = (c + d) / 2
            cover(a, b, c, h, near, depth + 1)
            cover(a, b, h, d, near, depth + 1)

    for i in range(80):
        cover(R(i) / 2, R(i + 1) / 2, R(0), R(1), i in (1, 2), 0)
    print("PASS frequency", count)


if __name__ == "__main__":
    start = time.monotonic()
    need(sys.argv[1:] in ([], ["sign"]), "argument")
    if sys.argv[1:]:
        B = -B
    run()
    metrics(start)
