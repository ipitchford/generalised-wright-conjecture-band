"""Band certificate, part 1 (Arb, 144 bits). Generalises round5/bounds.py of the Levin-May release (doi:10.5281/zenodo.25544168) to params.json.
Proves: (a) confinement for F=f_cF (both strength ranges), (b) per-block cubic band and D range for
c in [clo, chi] on the box, (c) the residual and velocity bounds (4). Fails by exception (python -O safe)."""
import sys, json, time, resource
import flint
from flint import arb as R, acb as C, ctx

def need(ok, why):
    if not ok:
        raise ValueError(why)

need(sys.version_info[:3] == (3, 13, 5) and flint.__version__ == "0.9.0" and flint.__FLINT_VERSION__ == "3.6.0", "version")
ctx.prec = 144
ctx.threads = 1
pi = R.pi(); K = pi / 2
def ball(l, h):
    return R(l).union(R(h))
def beta(s):
    return 2 / C(-K * (2 * s).sinc(), s.cos() ** 2)
P = json.load(open("params.json"))
Rp = lambda k: R(P[k])
cF, clo, chi = Rp("cF"), Rp("clo"), Rp("chi")
ylo, yhi = Rp("ylo"), Rp("yhi")
need(P["chi"] == P["cF"] and clo < 0 < chi and cF < R(".5"), "band order")

def fc(c, x):
    return -(-c / (1 - c) * ((1 - c) * x).expm1()).log1p() / c

def excursion(low, width=10000):
    c = cF
    F = lambda x: fc(c, x)
    L = lambda x: -(-(1 - c) / c * (c * x).expm1()).log1p() / ((1 - c) * x)
    T = R("1.45"); qmax = Rp("qmax"); ratio = Rp("ratio") if low else R(1)
    need(P["ratio"] == ".95", "ratio fixed at .95 (T=1.45 argument)")   # 23*.95*A(23) > 1.46
    need(R(23) * R(".95") * 2 * (pi / 94).sin() > T, "T")
    C0 = R("1.495") if low else R("1.5731")
    need(K * ratio + R(".067") ** 2 / 2 < C0, "C0")
    xm = c * qmax
    kap = (xm.exp() - 1 - xm) / xm ** 2          # e^x <= 1+x+kap x^2 on [0,xm]
    cap = -(1 - c).log() / c                     # -inf F
    dom = -c.log() / (1 - c)                     # F finite below dom
    # positive maximum <= (d+1) b cap with (d+1)A <= 24*pi/47 for d>=23, inside the domain
    need(R(24) * pi / 47 * cap < dom, "max inside domain")
    Qmax = qmax * (1 + kap * c * qmax)
    need((Qmax * R(".067")).exp() / 8 + Qmax / 8 < R(1) / 2, "trapezoid cost")
    n = int(float((cap * width).upper())) + 1
    surv = 0; Hm = R(0); Lm = R(0)
    for i in range(n):
        l = R(i) / width; u = l + R(1) / width
        if l > cap:
            continue
        need(l < cap, "cap cell")
        P0 = l * (1 - c * l / 2)
        if i == 0:
            area = R(1) / 2
        elif -(1 - P0).log() < T * P0:
            area = ((1 - P0) * (1 - P0).log() + P0) / P0 ** 2
        else:
            need(-(1 - P0).log() > T * P0, ("area", i))
            area = T - T / P0 - (-T * P0).expm1() / P0 ** 2
        H = C0 - area
        need(H > 0 and u * H < dom, ("pole", i))
        q = F(u * H)
        need(q < qmax, ("q", i))
        Q = q * (1 + kap * c * q)
        U0 = C0 - ((1 + Q) * Q.log1p() - Q) / Q ** 2
        need(U0 > 0, "U")
        if not ((L(l) if i else R(1)) > q / u * U0):
            need(not low, ("lower range survives", i))
            uL = u * L(u) if u < cap else R(100)
            need(uL < -ylo and u * H < yhi, ("box", i))
            surv += 1
    print("PASS excursion", "low" if low else "high", "survivor cells", surv)

def feedback():
    Dlo, Dhi, dmax = Rp("Dlo"), Rp("Dhi"), Rp("dmax")
    bl = P["blocks"]
    need(bl[0][0] == P["ylo"] and bl[-1][1] == P["yhi"], "block ends")
    for g in range(len(bl) - 1):
        need(bl[g][1] == bl[g + 1][0], "blocks contiguous")
    import math; lo_i = math.floor(float((ylo * 10000).lower())) - 1; hi_i = math.ceil(float((yhi * 10000).upper())) + 1
    need(R(lo_i) / 10000 <= ylo and R(hi_i) / 10000 >= yhi, "mesh covers box")
    count = 0
    for c in [clo, chi]:
        v = lambda z: fc(c, z)
        for i in range(lo_i, hi_i):
            a = R(i) / 10000; b = R(i + 1) / 10000
            Y = ball(a, b)
            if -200 <= i < 200:
                # k = f'''(0)/6 + Y f''''(xi)/24, xi in [0,Y]; f''''= c^2 E p^3 + 4 c E^2 p^2 + E^3 p,
                # E = exp(c f), p = f' = 1 + (E-1)/c (from f' = 1 + (e^{cf}-1)/c)
                V = v(ball(0, Y))
                E = (c * V).exp()
                p = 1 + (c * V).expm1() / c
                k = (1 + c) / 6 + Y * (c * c * E * p ** 3 + 4 * c * E * E * p * p + E ** 3 * p) / 24
            else:
                m = (a + b) / 2
                n = v(m) - m - m * m / 2 + (Y - m) * ((c * v(Y)).expm1() / c - Y)
                k = n / Y ** 3
            hit = 0
            for (A0, B0, s, jl, jh) in bl:
                A0, B0 = R(A0), R(B0)
                if b <= A0 or a >= B0:
                    continue
                hit += 1
                j = k - R(s) * Y
                need(j > R(jl) and j < R(jh), ("k band", i, c, j))
            need(hit >= 1, ("cell outside blocks", i))
            D = Y - v(Y) + ball(0, dmax) * v(Y)
            need(D > Dlo and D < Dhi, ("D", i, D))
            count += 1
    print("PASS feedback cells", count)

def norms():
    Ym = (-ylo).max(yhi); Dm = (-Rp("Dlo")).max(Rp("Dhi"))
    high = R(0); vmax = R(0); dcl = R(10); dch = R(-10)
    for i in range(-199, 8):
        s = pi / (2 - 4 * i) if i < 0 else ball(i, i + 1) * pi / (802 * 8)
        if -23 < i < 0:
            continue
        n = -i if i < 0 else 400
        tau = K - s; A = 2 * s.sin(); dA = tau * s.sinc()
        h = beta(s) * s.cos() / 2
        z = C(0, 2 * s).exp()
        direct = 2 * h * A * z / (1 + z)
        total = abs(direct.real); v = abs((2 * h * z).imag)
        for j in range(n):
            x = R(j) / n if i < 0 else ball(j - 2, j + 1) / n
            v += abs((2 * h * C(0, -x * tau).exp()).imag) * dA / n
            w = 2 * h * C(0, x * tau + 2 * s).exp(); rot = C(0, tau).exp()
            total += dA / n * (abs(w.real) + abs(1 - (w * rot).real) + abs(1 - dA * x - (w * rot * rot).real))
        v = v * Ym + abs(direct.imag) * Dm
        high = high.max(total); vmax = vmax.max(v)
        dc = 1 + beta(s).imag; dcl = dcl.min(dc); dch = dch.max(dc)
    need(high < R(".90"), "tail start")                 # + .15 tail (analytic, Levin-May paper Sec. 4) => 1.05
    need(dcl > R(".41") and dch < R(".425"), "dc")
    need(vmax * vmax < Rp("v2"), ("v", vmax))
    # residual: r = kernel * D, D in mid + rad[-1,1]; sum kernel in [.41,.425], abs sum <= 1.05
    Dlo, Dhi = Rp("Dlo"), Rp("Dhi"); mid = (Dlo + Dhi) / 2; rad = (Dhi - Dlo) / 2
    need(mid < 0, "mid sign")
    rmin = mid * R(".425") - rad * R("1.05"); rmax = mid * R(".41") + rad * R("1.05")
    a1, a0 = Rp("a1"), Rp("a0")
    for rr in (rmin, rmax):
        need(rr * rr + a1 * rr - a0 < 0, ("r poly", rr))
    print("PASS norms v^2 <", (vmax * vmax).upper(), "r in", rmin.lower(), rmax.upper())

if __name__ == "__main__":
    t = time.monotonic()
    excursion(True); excursion(False); feedback(); norms()
    print("seconds %.3f maxrss_bytes %d" % (time.monotonic() - t, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
