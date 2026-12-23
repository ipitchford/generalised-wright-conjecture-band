"""[Band adaptation 23 Dec 2026: F=f_.15, Q=q(1+kap*c*q) with kap=(e^{x}-1-x)/x^2 at x=c*1.6, q*<1.6,
 claims uL<.872, uH<.553; otherwise unchanged from the Levin-May version.]
Independent arb re-implementation of the Section 3 cell exclusion (Proposition 3.3 of paper/wright-band.tex).
Does not import bounds.py. All comparisons are certain (ball) comparisons."""
from flint import arb, fmpq, ctx

ctx.prec = 128
c = arb(15) / 100          # F = f_{.15}
one = arb(1)
T = arb(145) / 100
PMAX = -(one - c).log() / c  # p < -log(.93)/.07 (lower bound of f_c over c <= .07)
out = []
_x = c * arb(16) / 10
KAP = (_x.exp() - 1 - _x) / _x ** 2


def p_(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    out.append(s)


def F(y):
    return -(one - c / (one - c) * ((one - c) * y).expm1()).log() / c


def Finv(w):  # inverse of F
    return (one + (one - c) / c * (one - (-c * w).exp())).log() / (one - c)


def L(pv):  # L(p) = -F^{-1}(-p)/p
    return -Finv(-pv) / pv


def Iplus(P0):
    # branch 2 is always a valid lower bound; branch 1 only when -log(1-P0) <= T P0 certainly
    b2 = T - T / P0 - ((-T * P0).exp() - 1) / P0 ** 2
    if -(one - P0).log() <= T * P0:
        return ((one - P0) * (one - P0).log() + P0) / P0 ** 2
    return b2


def Iminus(Q):
    return ((one + Q) * (one + Q).log() - Q) / Q ** 2


def run(C0, name):
    N = 10000
    k = 0
    survivors = []
    maxq = arb(0)
    bad = []
    while True:
        l = arb(fmpq(k, N))
        u = arb(fmpq(k + 1, N))
        last = False
        if not (u < PMAX):
            u = PMAX
            last = True
        if k == 0:
            Ip = arb(1) / 2  # limit of I_+ at P0 -> 0 (first-branch limit)
        else:
            Ip = Iplus(l * (one - c / 2 * l))  # .035 = .07/2
        H = C0 - Ip
        qs = F(u * H)
        maxq = maxq.union(qs) if k else qs
        Qs = qs * (one + KAP * c * qs)
        U0 = C0 - Iminus(Qs)
        Ll = one if k == 0 else L(l)
        excluded = Ll > (qs / u) * U0
        if not (qs < arb(16) / 10):
            bad.append(("q*>=1.6", k))
        if not excluded:
            if last:
                bad.append(("last cell not excluded", k))
            else:
                survivors.append((k, (u * L(u)).upper(), (u * H).upper()))
        if last:
            break
        k += 1
    p_(f"[{name}] C0={C0}: cells {k+1} on (0, pmax={PMAX.mid()}); survivors {len(survivors)};"
       f" max q* upper {maxq.upper()}; problems {bad[:5]}")
    if survivors:
        mL = max(s[1] for s in survivors)
        mH = max(s[2] for s in survivors)
        p_(f"   surviving p-range: ({survivors[0][0]/N}, {(survivors[-1][0]+1)/N}];"
           f" max u L(u) = {mL} (claim < .872);  max u H = {mH} (claim < .553)")
        contiguous = all(survivors[i + 1][0] == survivors[i][0] + 1 for i in range(len(survivors) - 1))
        p_(f"   survivors contiguous from p=0: {contiguous and survivors[0][0] == 0}")
    return survivors


# C0 and T constraints over d >= 23 (and d -> infinity)
pi = arb.pi()
worst = {}
for d in list(range(23, 2001)) + [10 ** 4, 10 ** 6]:
    x = pi / (4 * d + 2)
    A = 2 * x.sin()
    for fac, C0 in [(arb(95) / 100, arb(1495) / 1000), (one, arb(15731) / 10000)]:
        b = fac * A
        val = (d + one / 2) * b + b * b / 2
        key = "95" if fac < 1 else "100"
        ok = (val < C0) and (d * b > T) and (b <= arb(67) / 1000)
        if not ok:
            p_(f"constraint FAIL at d={d} fac={fac}: (d+1/2)b+b^2/2={val}, db={d*b}")
        worst[key] = max(worst.get(key, 0), float(val.upper().mid()))
p_(f"max over d of (d+1/2)b+b^2/2: b=.95A -> {worst["95"]:.6f} (<1.495), b=A -> {worst["100"]:.6f} (<1.5731); db>1.45 and b<=.067 checked")
# limit d->inf
p_(f"limits: .95*pi/2 = {(arb(95)/100*pi/2).mid()}, pi/2 = {(pi/2).mid()}")
QM = arb(16)/10*(one+KAP*c*arb(16)/10)
p_(f"Qmax={QM}; e^(Qmax*.067)/8+Qmax/8 = {(QM*arb(67)/1000).exp()/8+QM/8} (claim < 1/2)")
p_(f"(d+1)A*pmax <= 24pi/47*pmax = {24*pi/47*PMAX} vs domain {-(c.log())/(one-c)}")
s_low = run(arb(1495) / 1000, "b=.95A")
s_high = run(arb(15731) / 10000, "b=A")
# replay verdict (added 23 Dec 2026): fail by exception, -O safe
fails = [l for l in out if "FAIL" in l or ("problems [" in l and "problems []" not in l)]
if fails or s_low or not s_high:
    raise ValueError(("sec3 cells", fails[:3], len(s_low)))
if not (all(arb(x[1]) < arb(872) / 1000 for x in s_high) and all(arb(x[2]) < arb(553) / 1000 for x in s_high)
        and s_high[0][0] == 0 and all(s_high[i + 1][0] == s_high[i][0] + 1 for i in range(len(s_high) - 1))):
    raise ValueError("sec3 box claims")
p_("PASS sec3 cells: low 0 survivors, high survivors contiguous and inside the box")
# optional transcript: only when SEC3_OUT names a new file (never overwrites; nothing written by default)
_o = __import__("os").environ.get("SEC3_OUT")
if _o:
    with open(_o, "x") as _f:
        _f.write("\n".join(out) + "\n")
