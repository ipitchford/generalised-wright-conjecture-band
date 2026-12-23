"""Rigorous interpolation-in-the-angle error bound for state.py (Levin-May release, doi:10.5281/zenodo.25544168,
Section 6, 'Interpolation in the angle', recomputed for the band inputs of params.json by ball arithmetic instead of hand estimates).

state.py replaces each monomial coefficient c(p) of (7)+S[xi], p = theta^2 in [0, PMAX], by its degree-8
interpolant at the nine equal nodes, and accepts an error interval of +-1e-6 per monomial (zero at
delta-index h = 0 for the structural zeros, which vanish identically at delta = 0).
Every factor of the coefficients is an even analytic function of theta = 2s, hence analytic in p:
  B_pm = 2/(-K sinc(2s) pm i cos^2 s),  b = (B_+ + B_-)/2,  c = (B_+ - B_-)/(2i),  t2 = tan^2 s.
(For real s these are Re/Im of beta(s), as used in state.py.)  Contour formula on |p| = RAD:
  |c(p) - I_8 c(p)| <= Mc * RAD * PMAX^9 / (RAD - PMAX)^10   for p in [0, PMAX],
where Mc bounds |c| on the circle.  This script bounds |c| on the circle for complex delta in the square
|Re|,|Im| <= .1 (which contains the disc |delta| <= .1), Y in each block, j in each block's band.
For structural zeros c/(delta/.05) is analytic in delta and by the maximum principle on |delta| = .1 is
bounded by Mc * .05/.1 <= Mc, so the same Mc serves both cases.  Fails by exception (python -O safe)."""
import sys
from common import *
from itertools import product
import state as ST

PRM = json.load(open("params.json"))
PMAX = R(PRM["pmax"]); RAD = R("0.25")
need(str(PRM["pmax"]) == ".0045", ("pmax", PRM["pmax"]))
SC, UC, MC = CM(S), CM(U), CM(M)
FAULT = sys.argv[1:] == ["fault"]
need(sys.argv[1:] in ([], ["fault"]), "argument")
NARC, NY = 64, 4

def cvec(*values):
    return CM([list(values) + [0] * (9 - len(values))])
def cmul(a, b):
    return cvec(0, 0, 0, *(a[0, i] * b[0, j] + (a[0, j] * b[0, i] if i != j else 0) for i, j in ST.mons[3:]))
def couter(a, b):
    return a.transpose() * b
y, v, r = cvec(1), cvec(0, 1), cvec(0, 0, 1)
x = y - r

def ccoeff(s, d, Y, j, slope):
    """state.coeff with complex s and delta (same algebra, line by line)."""
    t2 = s.tan() ** 2
    den0 = -K * (2 * s).sinc(); q = s.cos() ** 2
    Bp = 2 / (den0 + C(0, 1) * q); Bm = 2 / (den0 - C(0, 1) * q)
    b = (Bp + Bm) / 2; c = (Bp - Bm) / C(0, 2)
    B = x * b + v * c
    k = Y * slope + j
    g = -(1 - d) * (C(1) / 2 + k * Y)
    a = d + g * Y
    D = y * d + cmul(y, y) * g
    f = -v + y * (a * b)
    h = x + y * (a * c)
    W = CM([u.entries() for u in (cmul(x, x) + cmul(f, f) * t2, cmul(x, v) + cmul(f, h) * t2, cmul(v, v) + cmul(h, h) * t2)])
    Q = CM([u.entries() for u in (cmul(x, f) * 2, cmul(x, h) + cmul(v, f), cmul(v, h) * 2)])
    A = CM([r.entries(), D.entries()] + W.tolist() + (Q - MC * W).tolist())
    G = A.transpose() * SC * A
    G += couter(B, y) * (-2 * d) + (couter(r, cmul(B, y + x)) + couter(cmul(B, y), cmul(y, y)) * (2 * k)) * (1 - d)
    F = CM([[0, -1, 0, -t2], [3, 0, t2 - 2, 0], [0, 2 - t2, 0, -3], [t2, 0, 1, 0]])
    aa, bb, cc, ee = F.solve(CM([[-b], [-c], [0], [0]])).entries()
    def der(u, w):
        return cmul(u, u) * (3 * aa * b + bb * c) + cmul(u, w) * (2 * bb * b + 2 * cc * c) + cmul(w, w) * (cc * b + 3 * ee * c)
    T = der(x, v) + (der(-v, x) + der((f - v) / 2, (x + h) / 2) * 4 + der(f, h)) * (t2 / 6)
    G -= couter(D, T) * (1 - d)
    for i, u in enumerate([x, v]):
        for m, w in enumerate([f, h]):
            G -= couter(u, w) * (2 * d * UC[i, m])
    return [sum(G[i, l] for i, l in ST.cells(0)[kk]) for kk in ST.keys]

# positive control: at real nodes the complex version reproduces state.coeff
for (i, h, g) in [(3, 2, 0), (8, 4, 5), (0, 1, 2)]:
    a0, b0, sl, jl, jh = ST.BL[g]
    p = PMAX * i / 8; dd = R("0.05") * h / 4; Y = (a0 + b0) / 2; jj = (jl + jh) / 2
    ref = ST.coeff(p, dd, Y, jj, sl)
    got = ccoeff(C(p.sqrt() / 2), C(dd), C(Y), C(jj), sl)
    need(all(abs(u - w) < R("1e-30") for u, w in zip(ref, got)), ("control mismatch", i, h, g))
print("PASS control: complex coefficients agree with state.coeff at real nodes")

dsq = C(ball("-0.1", "0.1"), ball("-0.1", "0.1"))
Mc = R(0); evals = 0
twopi = 2 * pi
for g in range(len(ST.BL)):
    a0, b0, sl, jl, jh = ST.BL[g]
    jb = ball(jl, jh)
    for iy in range(NY):
        Yb = ball(a0 + (b0 - a0) * iy / NY, a0 + (b0 - a0) * (iy + 1) / NY)
        for ia in range(NARC):
            phi = ball(twopi * ia / NARC, twopi * (ia + 1) / NARC)
            theta = RAD.sqrt() * C(0, phi / 2).exp()          # theta^2 = RAD e^{i phi}
            cs = ccoeff(theta / 2, dsq, C(Yb), C(jb), sl); evals += 1
            for z in cs:
                need(z.is_finite(), ("non-finite", g, iy, ia))
                Mc = Mc.max(R(abs(z).upper()))
need(evals == len(ST.BL) * NY * NARC, "coverage count")
if FAULT:
    Mc = Mc * R(10) ** 10   # negative control: a coefficient bound 1e10 times larger must be rejected
err = Mc * RAD * PMAX ** 9 / (RAD - PMAX) ** 10
print("coefficient bound on |p| = .25, |delta| <= .1 (square), all blocks: Mc <=", Mc.upper())
print("interpolation error <=", err.upper())
need(err < R("1e-6"), ("interpolation error too large", err))
print("PASS interpolation: error < 1e-6 for every monomial (structural zeros: |c|/(delta/.05) < 1e-6 too)")
