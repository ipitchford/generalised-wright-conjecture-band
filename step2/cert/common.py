import sys, json, time, resource
import flint
from flint import arb as R, acb as C, arb_mat as Mat, acb_mat as CM, ctx


def need(ok, why):
    if not ok:
        raise ValueError(why)


need(
    sys.version_info[:3] == (3, 13, 5)
    and flint.__version__ == "0.9.0"
    and flint.__FLINT_VERSION__ == "3.6.0",
    "version",
)
ctx.prec = 144
ctx.threads = 1
pi = R.pi()
K = pi / 2


def ball(l, h):
    return R(l).union(R(h))


with open("supply.json") as src:
    raw = json.load(src, parse_float=R)
S, U = Mat(raw["S"]), Mat(raw["U"])
for a, n in [(S, 8), (U, 2)]:
    need(
        a.nrows() == a.ncols() == n and all(abs(z) < 4 for z in a.entries()),
        "dimensions",
    )
    # use symmetric parts throughout
S = (S + S.transpose()) / 2
U = (U + U.transpose()) / 2
M = Mat([[0, -2, 0], [1, 0, -1], [0, 2, 0]])


def beta(s):
    return 2 / C(-K * (2 * s).sinc(), s.cos() ** 2)


def pd(A):
    n = len(A)
    for k in range(n):
        v = A[k][k].real
        if not v > 0:
            return False
        for i in range(k + 1, n):
            q = A[i][k] / v
            for j in range(k + 1, i + 1):
                A[i][j] -= q * (
                    A[j][k].conjugate() if isinstance(A[j][k], C) else A[j][k]
                )
    return True


def metrics(start):
    print(
        "seconds %.3f maxrss_bytes %d"
        % (time.monotonic() - start, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    )
