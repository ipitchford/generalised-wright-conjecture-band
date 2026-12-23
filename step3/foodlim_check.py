"""Arb check (python -O safe) that the normalised food-limited (Michaelis-Menten) feedback
    g(y) = lam*g0(y/lam), g0(x) = (1+C)(e^x-1)/(1+C e^x), lam = (1-C)/(1+C)   [g'(0)=g''(0)=1]
satisfies the band-class hypotheses of cert/params.json for every C in [0, CMAX]:
 (A) per-block cubic band k(y)-s_g y in (jl_g, jh_g) and D(y)=y-(1-delta)g(y) in (Dlo,Dhi), delta in [0,dmax], on the box;
 (B) domination by F=f_cF: k_g(y) < k_F(y) on [-3,0)u(0,1.71] (equivalent to |g|<=|F| with equal signs there),
     and for y<=-3: g(y) > -(1-C) >= -1 > F(-3) >= F(y).
Derivatives: g0^(n)(x) = (1+C)^2 e^x/(1+Ce^x)^2 * p_n(sig), sig=Ce^x/(1+Ce^x), p1=1, p2=1-2s, p3=1-6s+6s^2, p4=(1-2s)(1-12s+12s^2)."""
import sys, json, math
from flint import arb as R, ctx
ctx.prec = 144
def need(ok, why):
    if not ok: raise ValueError(why)
def ball(a, b): return R(a).union(R(b))
from pathlib import Path
Pm = json.load(open(Path(__file__).resolve().parent.parent / "step2" / "cert" / "params.json"))  # portable
CMAX = R(sys.argv[1]); NC = int(sys.argv[2])
cF = R(Pm["cF"])
def F(y): return -(-cF / (1 - cF) * ((1 - cF) * y).expm1()).log1p() / cF
def dF(y):  # F' = 1 + (e^{cF F}-1)/cF
    return 1 + (cF * F(y)).expm1() / cF
from flint import arb_series as AS
NS = 24
ctx.cap = NS + 1
def kseries(fun, Y):
    """k(Y) = sum_{n=3}^{NS-1} a_n(0) Y^{n-3} + Y^{NS-3} a_NS(xi), xi in [0,Y]  (Taylor, Lagrange remainder);
    a_n(z) = g^(n)(z)/n! from arb_series coefficients of fun(z + t)."""
    c0 = fun(AS([R(0), 1])).coeffs()
    cr = fun(AS([ball(0, Y), 1])).coeffs()
    acc = cr[NS]
    for n in range(NS - 1, 2, -1):
        acc = acc * Y + c0[n]
    return acc
def mk(Cb):
    def g(y):
        x = y * (1 + Cb) / (1 - Cb); e = x.exp(); return (1 - Cb) * (e - 1) / (1 + Cb * e)
    def d1(y):
        e = (y * (1 + Cb) / (1 - Cb)).exp(); return (1 + Cb)**2 * e / (1 + Cb * e)**2
    def k(Y, a, b):
        if abs(float(Y.mid())) <= 0.9:
            return kseries(g, Y)
        m = (a + b) / 2
        return (g(m) - m - m * m / 2 + (Y - m) * (d1(Y) - 1 - Y)) / Y**3
    return g, k
def kF(Y, a, b):
    if abs(float(Y.mid())) <= 0.3:
        return kseries(lambda z: -(1 - cF / (1 - cF) * (((1 - cF) * z).exp() - 1)).log() / cF, Y)
    m = (a + b) / 2
    return (F(m) - m - m * m / 2 + (Y - m) * (dF(Y) - 1 - Y)) / Y**3
bl = [[R(z) for z in row] for row in Pm["blocks"]]
Dlo, Dhi, dmax = R(Pm["Dlo"]), R(Pm["Dhi"]), R(Pm["dmax"])
ylo, yhi = R(Pm["ylo"]), R(Pm["yhi"])
lo_i = math.floor(float((ylo * 10000).lower())) - 1; hi_i = math.ceil(float((yhi * 10000).upper())) + 1
need(F(R(-3)) < -1, "F(-3) < -1")
cells = 0
for ci in range(NC):
    Cb = ball(CMAX * ci / NC, CMAX * (ci + 1) / NC)
    g, k = mk(Cb)
    # C >= 0 by construction, so inf g = -(1-C) >= -1
    for i in range(lo_i, hi_i):                      # (A)
        a = R(i) / 10000; b = R(i + 1) / 10000; Y = ball(a, b)
        kk = k(Y, a, b)
        for (A0, B0, s, jl, jh) in bl:
            if b <= A0 or a >= B0: continue
            j = kk - s * Y
            need(j > jl and j < jh, ("k band", ci, i, j))
        gY = Y + Y * Y / 2 + kk * Y**3
        D = Y - gY + ball(0, dmax) * gY
        need(D > Dlo and D < Dhi, ("D", ci, i, D))
        cells += 1
    for i in list(range(-30000, 0)) + list(range(0, 17100)):   # (B) on [-3, 1.71]
        a = R(i) / 10000; b = R(i + 1) / 10000; Y = ball(a, b)
        need(k(Y, a, b) < kF(Y, a, b), ("domination", ci, i))
        cells += 1
print("PASS food-limited band membership for C in [0, %s] (%d C-cells, %d checks)" % (sys.argv[1], NC, cells))
