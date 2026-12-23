"""Step 3 interval checks at the Wright end s=0 (Arb, 144 bits; fails by exception, python -O safe).
(a) continuous critical coordinate: Z = B*[u(t) + i int_{-K}^0 e^{-i s} u(t+s) ds], B* = 2/(-K+i);
    |v| = |Im Z| <= Ym(|Im B*| + int_0^K |Re(B* e^{i s})| ds) and v^2 < v2;
(b) H_c(0) = 1 + Im B* in (.41,.425);
(c) continuous confinement: the round5/ cell test of the Levin-May release with C0 = kappa_bar (pi/2, resp. .95 pi/2) and T = 1.45
    (conservative: kappa_bar - I(kappa_bar) <= C0 - I(T) for T <= kappa_bar <= C0);
(d) residue check: 1/(1 + i w e^{iKw}) - B*/(2i(w-1)) is bounded near w = 1 (removable).
"""
import sys, json, os
from pathlib import Path
CERT = Path(__file__).resolve().parent.parent / "step2" / "cert"  # relative to this file (portable)
sys.path.insert(0, str(CERT))
os.chdir(CERT)
import bounds as BD
from flint import arb as R, acb as C, ctx
ctx.prec = 144
def need(ok, why):
    if not ok: raise ValueError(why)
P = json.load(open("params.json"))
K = R.pi() / 2
Bs = 2 / C(-K, 1)
Ym = (-R(P["ylo"])).max(R(P["yhi"]))
# (a) integral of |Re(B* e^{is})| on [0,K] by 4000 interval cells (upper bound)
n = 4000; tot = R(0)
for j in range(n):
    s = (R(j) + R(0).union(R(1))) * K / n
    tot += abs((Bs * C(0, s).exp()).real) * K / n
v = Ym * (abs(Bs.imag) + tot)
need(v * v < R(P["v2"]), ("v", v))
print("PASS continuous v: |v| <=", v.upper(), " v^2 <", (v * v).upper(), "<", P["v2"])
# (b)
dc = 1 + Bs.imag
need(dc > R(".41") and dc < R(".425"), "dc")
print("PASS H_c(0) = 1 + Im B* =", dc.str(10))
# (c) continuous confinement with C0 = kappa_bar (pass by temporarily replacing the constants)
src = open("bounds.py").read()
def run_exc(low, C0):
    c = BD.cF; F = lambda x: BD.fc(c, x)
    L = lambda x: -(-(1 - c) / c * (c * x).expm1()).log1p() / ((1 - c) * x)
    T = R("1.45"); qmax = R(P["qmax"])
    xm = c * qmax; kap = (xm.exp() - 1 - xm) / xm ** 2
    cap = -(1 - c).log() / c; dom = -c.log() / (1 - c)
    need(C0 * cap < dom, "max inside domain (continuous: M <= kappa_bar*cap)")
    need(T <= C0, "T <= kappa_bar")
    surv = 0
    for i in range(int(float((cap * 10000).upper())) + 1):
        l = R(i) / 10000; u = l + R(1) / 10000
        if l > cap: continue
        P0 = l * (1 - c * l / 2)
        if i == 0: area = R(1) / 2
        elif -(1 - P0).log() < T * P0: area = ((1 - P0) * (1 - P0).log() + P0) / P0 ** 2
        else:
            need(-(1 - P0).log() > T * P0, "area"); area = T - T / P0 - (-T * P0).expm1() / P0 ** 2
        H = C0 - area
        need(H > 0 and u * H < dom, "pole")
        q = F(u * H); need(q < qmax, "q")
        Q = q * (1 + kap * c * q)
        U0 = C0 - ((1 + Q) * Q.log1p() - Q) / Q ** 2
        need(U0 > 0, "U")
        if not ((L(l) if i else R(1)) > q / u * U0):
            need(not low, ("low survives", i))
            need(u * L(u) < -R(P["ylo"]) and u * H < R(P["yhi"]), ("box", i)); surv += 1
    return surv
need(run_exc(True, R(".95") * K) == 0, "low")
s = run_exc(False, K)
print("PASS continuous confinement: kappa <= .95 pi/2 no survivors; kappa <= pi/2 survivors", s, "inside box")
# (d) removable singularity at w=1 (sample ball near 1, excluding 1)
for e in ["1e-3", "-1e-3", "1e-6", "-1e-6"]:
    w = 1 + R(e)
    val = 1 / (1 + C(0, w) * C(0, K * w).exp()) - Bs / (2 * C(0, 1) * (w - 1))
    need(abs(val) < 5, ("removable", e, val))
print("PASS residue: B*/(2i) is the residue of 1/(1+i w e^{iKw}) at w=1")
