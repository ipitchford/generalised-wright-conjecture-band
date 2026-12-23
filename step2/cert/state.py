from common import *
PRM = json.load(open("params.json"))
BL = [[R(z) for z in row] for row in PRM["blocks"]]
A1, A0, V2 = R(PRM["a1"]), R(PRM["a0"]), R(PRM["v2"])
DMAX, PMAX = R(PRM["dmax"]), R(PRM["pmax"])
from itertools import product, combinations_with_replacement as cr
from math import comb
from functools import cache

# order [y,v,r,y²,yv,yr,v²,vr,r²]
mons = list(cr(range(3), 1)) + list(cr(range(3), 2))


def key(i, j):
    return tuple(sorted(mons[i] + mons[j]))


keys = sorted(set(key(i, j) for i, j in product(range(9), repeat=2)))


def indices(p):
    return list(range(p, 9))


@cache
def cells(p):
    return {
        k: [(i, j) for i in indices(p) for j in indices(p) if key(i, j) == k]
        for k in keys
    }


@cache
def links(p):
    # optionally add (y-Y) times a monomial
    return [
        (keys.index(k), keys.index((0,) + k))
        for k in keys
        if len(k) < 4 and cells(p)[k] and cells(p)[(0,) + k]
    ]


def vec(*values):
    return Mat([list(values) + [0] * (9 - len(values))])


def mul(a, b):
    return vec(
        0,
        0,
        0,
        *(
            a[0, i] * b[0, j] + (a[0, j] * b[0, i] if i != j else 0)
            for i, j in mons[3:]
        ),
    )


def outer(a, b):
    return a.transpose() * b


y, v, r = vec(1), vec(0, 1), vec(0, 0, 1)
x = y - r


def coeff(p, d, Y, j, slope):
    s = p.sqrt() / 2
    t2 = s.tan() ** 2
    z = beta(s)
    b, c = z.real, z.imag
    B = x * b + v * c
    k = Y * slope + j
    g = -(1 - d) * (R(1) / 2 + k * Y)
    a = d + g * Y
    D = y * d + mul(y, y) * g
    f = -v + y * (a * b)
    h = x + y * (a * c)
    W = Mat(
        [
            u.entries()
            for u in (
                mul(x, x) + mul(f, f) * t2,
                mul(x, v) + mul(f, h) * t2,
                mul(v, v) + mul(h, h) * t2,
            )
        ]
    )
    Q = Mat(
        [u.entries() for u in (mul(x, f) * 2, mul(x, h) + mul(v, f), mul(v, h) * 2)]
    )
    A = Mat([r.entries(), D.entries()] + W.tolist() + (Q - M * W).tolist())
    G = A.transpose() * S * A
    G += outer(B, y) * (-2 * d) + (
        outer(r, mul(B, y + x)) + outer(mul(B, y), mul(y, y)) * (2 * k)
    ) * (1 - d)
    F = Mat([[0, -1, 0, -t2], [3, 0, t2 - 2, 0], [0, 2 - t2, 0, -3], [t2, 0, 1, 0]])
    aa, bb, cc, ee = F.solve(Mat([[-b], [-c], [0], [0]])).entries()

    def der(u, w):
        return (
            mul(u, u) * (3 * aa * b + bb * c)
            + mul(u, w) * (2 * bb * b + 2 * cc * c)
            + mul(w, w) * (cc * b + 3 * ee * c)
        )

    T = der(x, v) + (der(-v, x) + der((f - v) / 2, (x + h) / 2) * 4 + der(f, h)) * (
        t2 / 6
    )
    G -= outer(D, T) * (1 - d)
    for i, u in enumerate([x, v]):
        for m, w in enumerate([f, h]):
            G -= outer(u, w) * (2 * d * U[i, m])
    return [sum(G[i, l] for i, l in cells(0)[k]) for k in keys]


P, N, J, H = 8, 12, 4, 4
blocks = len(BL)


def node(i, n):
    return R(i) / n


def left(g):
    # left end of block g (g = blocks gives the right end of the box)
    return BL[g][0] if g < blocks else BL[-1][1]


def transform(n, lo=0, hi=1):
    V = Mat([[node(i, n) ** j for j in range(n + 1)] for i in range(n + 1)])
    # convert powers in global variable to local Bernstein coefficients
    return (
        Mat(
            [
                [
                    sum(
                        R(comb(j, k))
                        * lo ** (j - k)
                        * (hi - lo) ** k
                        * comb(i, k)
                        / comb(n, k)
                        for k in range(min(i, j) + 1)
                    )
                    for j in range(n + 1)
                ]
                for i in range(n + 1)
            ]
        )
        * V.inv()
    )


def change(data, dim, matrix):
    out = {}
    for idx in data:
        if idx[dim]:
            continue

        def at(i):
            return idx[:dim] + (i,) + idx[dim + 1 :]

        z = matrix * Mat([data[at(i)] for i in range(matrix.ncols())])
        for i, row in enumerate(z.tolist()):
            out[at(i)] = row
    return out


def tensor():
    for g in range(blocks):
        a0, b0, sl, jl, jh = BL[g]
        vals = {
            (i, h, l, j): coeff(
                PMAX * node(i, P),
                DMAX * node(h, H),
                a0 + (b0 - a0) * node(l, N),
                jl + (jh - jl) * node(j, J),
                sl,
            )
            for i, h, l, j in product(
                range(P + 1), range(H + 1), range(N + 1), range(J + 1)
            )
        }
        for dim, n in [(0, P), (1, H), (2, N), (3, J)]:
            vals = change(vals, dim, transform(n))
        yield g, vals


def verify(fault=False):
    import gzip

    with gzip.open("gram.json.gz", "rt") as stream:
        props = json.load(stream, parse_float=R, parse_int=R)
    count = 0
    for g, a in tensor():
        for h, j in product(range(H + 1), range(J + 1)):
            p = 0 if h else 2
            G, w, u = props[f"{g},{h},{j}"]
            for i in range(N + 1):
                b, c = w[i]
                need(b >= 0 and c >= 0, "multiplier")
                gram = Mat(G[i])
                need(gram.nrows() == gram.ncols() == 9 - p, "Gram dimension")
                gram = (gram + gram.transpose()) / 2
                adj = [R(0)] * len(keys)
                adj[keys.index((2, 2, 2, 2))] += b
                adj[keys.index((2, 2, 2))] += b * A1
                adj[keys.index((2, 2))] -= b * A0 + c * V2
                adj[keys.index((1, 1, 2, 2))] += c
                for m, (low, up) in enumerate(links(p)):
                    for row, t, weight in [(i, g, N - i), (i - 1, g + 1, i)]:
                        if weight:
                            v0 = u[row][m] * weight / N
                            adj[up] += v0
                            adj[low] -= v0 * left(t)
                for l, k in enumerate(keys):
                    adj[l] -= sum(gram[ii - p, jj - p] for ii, jj in cells(p)[k])
                for ii in range(P + 1):
                    gram0 = gram.tolist()
                    for l, k in enumerate(keys):
                        pairs = cells(p)[k]
                        diff = a[ii, h, i, j][l] + adj[l]
                        if not pairs:
                            need(diff.contains(0), "structural zero")
                            continue
                        err = (diff + R(0, "0.000001")) / len(pairs)
                        for m, n in pairs:
                            gram0[m - p][n - p] += err
                    if fault and not count:
                        gram0[0][0] = R(-1)
                    need(pd(gram0), ("state pivot", g, h, j, i, ii))
                    count += 1
    print("PASS state", count)
    need(count == blocks * (H + 1) * (J + 1) * (N + 1) * (P + 1), "count")


if __name__ == "__main__":
    start = time.monotonic()
    need(sys.argv[1:] in ([], ["gram"]), "argument")
    verify(bool(sys.argv[1:]))
    metrics(start)
