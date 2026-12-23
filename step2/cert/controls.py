from common import *
from state import coeff, keys, PRM


def run(mode):
    # Check the degree-two homological equation and resonant sign at d=23.
    s = pi / 94
    D = C(1, -2 * s.cos())
    h20 = -1 / (2 * D)
    if mode == "coefficient":
        h20 += R(".001")
    # independent substitution in the polynomial
    lam = C(0, 2 * s).exp()
    A = 2 * s.sin()
    resid = h20 * (lam**46 * (lam**2 - 1) + A) + A / 2
    need(abs(resid) < R("1e-32"), "homological residual")
    for c in [R(PRM["clo"]), R(0), R(PRM["chi"])]:
        need((beta(s) * ((1 - c) / 2 - h20)).real < 0, "resonance")
    # Along v=r=0, the quadratic part is necessary in the proposed test.
    delta = -R("1e-9") if mode == "above" else R(".001")
    val = coeff(4 * s * s, delta, R(0), R(".17"), R(0))[keys.index((0, 0))]
    if mode == "above":
        need(val < 0, "inconclusive quadratic")
    need(val > 0, "negative quadratic")
    print("PASS local")


if __name__ == "__main__":
    need(sys.argv[1:] in ([], ["above"], ["coefficient"]), "arguments")
    run((sys.argv[1:] + [""])[0])
