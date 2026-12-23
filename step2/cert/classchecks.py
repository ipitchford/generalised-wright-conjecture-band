"""Checks added after review (23 Dec 2026) for the class form of Theorem 2.  Fails by exception (-O safe).
(a) Normal-form sign at alpha = A(d).  For f with f''(0)=1, f'''(0)=1+c_eff the relative cubic coefficient is
    gamma = beta0 ((1-c_eff)/2 - h20),  h20 = -1/(2(1-2i cos s)),  beta0 = 1/(-(d+1/2) + (i/2) cot s).
    Analytic lemma: Re(-h20) > 0 and 0 < Im(-h20) = cos s/(1+4cos^2 s) <= 1/4, and cot s/(2d+1) < 2/pi
    (cot s < 1/s, s = pi/(2(2d+1))).  Hence Re(gamma)|den|^2 = -(d+1/2)Re w + (cot s/2) Im w < 0 as soon as
    (1/(2 pi)) < (1-c_eff)/2, i.e. for every c_eff < 1 - 1/pi and every d >= 1.  The block containing y = 0
    allows c_eff = 6k(0) - 1 in [6 jlo - 1, 6 jhi - 1]; this script reads the band from params.json, checks
    the analytic inequality at its upper end in Arb, and as a control evaluates Re(gamma) < 0 directly at
    both ends for d = 23..3000.
(b) Domination radius.  In the discrete confinement the positive maximum is at most (d+1)A * cap with
    cap = -log(1-cF)/cF (the bound of |F| on the negative axis), and (d+1)A <= (d+1)pi/(2d+1) <= 24 pi/47
    for d >= 23.  Check 24 pi/47 * cap < 1.739, so domination through y = 1.739 suffices.
Argument 'fault': replaces the band end by c_eff = 0.69 > 1 - 1/pi; the analytic inequality must fail."""
from common import *
PRM = json.load(open("params.json"))
need(sys.argv[1:] in ([], ["fault"]), "argument")
fault = sys.argv[1:] == ["fault"]
# (a) the block containing 0
blk = [b for b in PRM["blocks"] if R(b[0]) < 0 and R(b[1]) > 0]
need(len(blk) == 1, "one block contains 0")
lo, hi = 6 * R(blk[0][3]) - 1, 6 * R(blk[0][4]) - 1
if fault:
    hi = R("0.69")
need(hi < R("0.2") + R("1e-30") or fault, ("band end", hi))
need(1 / (2 * pi) < (1 - hi) / 2, ("normal form: analytic inequality fails", hi))
for d in range(23, 3001):
    s = pi / (2 * (2 * d + 1))
    need(s.cos() / s.sin() / (2 * d + 1) < 2 / pi, ("cot bound", d))
    h20 = -1 / (2 * C(1, -2 * s.cos()))
    b0 = 1 / C(-(R(d) + R(1) / 2), s.cos() / s.sin() / 2)
    for c in (lo, hi):
        need((b0 * ((1 - c) / 2 - h20)).real < 0, ("Re gamma", d, c))
print("PASS class normal form: c_eff in", lo.str(5), hi.str(5), "< 1 - 1/pi; Re gamma < 0 (analytic, all d; control d = 23..3000)")
# (b)
cF = R(PRM["cF"])
cap = -(1 - cF).log() / cF
rad = 24 * pi / 47 * cap
need(rad < R("1.739"), ("domination radius", rad))
print("PASS class domination radius: (d+1)A*cap <= 24pi/47*cap =", rad.str(8), "< 1.739")
