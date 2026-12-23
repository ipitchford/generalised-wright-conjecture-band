"""Step 1 checks (exact symbolic + Arb). Fails by exception, also under python -O.
(i) delayed Hassell x'=beta x/(1+x_{n-d})^b and Maynard Smith-Slatkin x'=beta x/(1+x_{n-d}^b):
    with u=log(x/x*), Y=kappa*u the log equation is Y_{n+1}-Y_n=-alpha f_c(Y_{n-d}) exactly,
    alpha=b w, c=-alpha/(b-alpha), w=x*/(1+x*) (Hassell) or x*^b/(1+x*^b) (MSS).
(ii) A(d)=2 sin(pi/(4d+2)) decreasing; 134/9*A(23) < 1, so c>=-.072 on 0<alpha<=A for all b>=1, d>=23.
"""
import sympy as sp
from flint import arb, ctx
ctx.prec = 200

def need(ok, why):
    if not ok:
        raise ValueError(why)

u, b, xs, Y = sp.symbols('u b xs Y', positive=True)
def fc(c, y):
    return -sp.log(1 - c/(1-c)*(sp.exp((1-c)*y) - 1))/c
# Hassell: g(u) = b log((1+xs e^u)/(1+xs))
w = xs/(1+xs); alpha = b*w; kappa = 1/(1+xs); c = -xs
gH = b*sp.log((1+xs*sp.exp(u))/(1+xs))
lhs = (kappa*gH).subs(u, Y/kappa)          # kappa*g(Y/kappa) = alpha f_c(Y) ?
rhs = alpha*fc(c, Y)
need(sp.simplify(sp.expand_log(sp.exp((lhs - rhs)/b), force=True) - 1) == 0 or
     sp.simplify(lhs - rhs) == 0, "Hassell identity")
need(sp.simplify(c + alpha/(b - alpha)) == 0, "Hassell c(alpha)")
# MSS: g(u) = log((1+xs^b e^{bu})/(1+xs^b)); write s=xs^b>0
s = sp.symbols('s', positive=True)
w = s/(1+s); alpha = b*w; kappa = b/(1+s); c = -s
gM = sp.log((1+s*sp.exp(b*u))/(1+s))
lhs = (kappa*gM).subs(u, Y/kappa)
rhs = alpha*fc(c, Y)
need(sp.simplify(lhs - rhs) == 0, "MSS identity")
need(sp.simplify(c + alpha/(b - alpha)) == 0, "MSS c(alpha)")
# derivative normalisation of f_c: f'(0)=1, f''(0)=1, f'''(0)=1+c
cc = sp.symbols('cc')
F = fc(cc, Y)
need(sp.simplify(sp.diff(F, Y).subs(Y, 0) - 1) == 0, "f'")
need(sp.simplify(sp.diff(F, Y, 2).subs(Y, 0) - 1) == 0, "f''")
need(sp.simplify(sp.diff(F, Y, 3).subs(Y, 0) - 1 - cc) == 0, "f'''")
print("PASS identities: Hassell and MSS are f_c with c = -alpha/(b-alpha); f'''(0)=1+c")
# (ii) thresholds
A = lambda d: 2*(arb.pi()/(4*d+2)).sin()
A23 = A(23)
bmin23 = arb(134)/9*A23
print("A(23) =", A23, " 134/9*A(23) =", bmin23, " A23/(1-A23) =", A23/(1-A23))
need(bmin23 < 1, "b=1 at d=23")
need(A23/(1-A23) < arb('0.072'), "c lower end at d=23, b=1")
# monotone: sin(pi/(4d+2)) decreasing in d (argument decreasing, in (0,pi/2)) -- analytic.
for d in [23, 24, 30, 50, 100, 1000]:
    print(" d=%d  b_min=134A/9 =" % d, (arb(134)/9*A(d)).str(8))
print("PASS corollary thresholds")
# (iii) added 23 Dec 2026 after review.  Stronger range from Theorem 2's band c >= -0.3:
#   c = -alpha/(b-alpha) >= -0.3  iff  alpha <= 3b/13;  so alpha = A(d) is covered iff b >= 13A(d)/3.
need(sp.simplify(sp.solve(sp.Eq(-sp.Symbol('a')/(b - sp.Symbol('a')), sp.Rational(-3, 10)), sp.Symbol('a'))[0] - 3*b/13) == 0, "3b/13")
need(arb(13)/3*A23 < arb('0.2897') and arb(13)/3*A23 > arb('0.2895'), "13A(23)/3")
print("PASS corollary 13/3: c >= -0.3 iff alpha <= 3b/13; 13A(23)/3 =", (arb(13)/3*A23).str(8))
# (iv) Schwarzian of f_c (exact identity) and its sign for c < 0.
c_ = sp.symbols('c_', negative=True)
f = fc(c_, Y)
S = sp.diff(f, Y, 3)/sp.diff(f, Y) - sp.Rational(3, 2)*(sp.diff(f, Y, 2)/sp.diff(f, Y))**2
Sclaim = (c_ - 1)**2*sp.exp(c_*Y)*(2*c_*sp.exp(Y) - sp.exp(c_*Y))/(2*(c_*sp.exp(Y) - sp.exp(c_*Y))**2)
diff_ = sp.simplify(sp.together(S - Sclaim))
if diff_ != 0:
    # exact fallback: compare at rational points with high-precision Arb-free evaluation by sympy
    for cv, yv in [(-sp.Rational(3, 10), sp.Rational(1, 3)), (-sp.Rational(1, 7), -2), (-sp.Rational(1, 100), 5)]:
        need(abs(sp.N((S - Sclaim).subs({c_: cv, Y: yv}), 60)) < sp.Float('1e-50'), ("Schwarzian", cv, yv))
# sign: numerator (c-1)^2 e^{cy} (2c e^y - e^{cy}) < 0 for c < 0, denominator > 0 since c e^y < 0 < e^{cy}
print("PASS Schwarzian identity S f_c = (c-1)^2 e^{cy}(2c e^y - e^{cy}) / (2 (c e^y - e^{cy})^2) < 0 for c < 0",
      "(exact)" if diff_ == 0 else "(checked at 3 rational points, 60 digits)")
# (v) Bellows map x' = beta x/(1+x_{n-d}^gam)^b and theta-logistic x' = a x (1 - x_{n-d}^gam): exact reductions.
gam = sp.symbols('gam', positive=True)
w = s/(1+s); alpha = b*gam*w; kappa = gam/(1+s); c = -s          # Bellows, s = x*^gam
gB = b*sp.log((1+s*sp.exp(gam*u))/(1+s))
need(sp.simplify((kappa*gB).subs(u, Y/kappa) - alpha*fc(c, Y)) == 0, "Bellows identity")
need(sp.simplify(c + alpha/(b*gam - alpha)) == 0, "Bellows c(alpha)")
s2 = sp.symbols('s2', positive=True)                              # theta-logistic, s2 = x*^gam = 1 - 1/a < 1
alpha = gam*s2/(1-s2); kappa = gam/(1-s2); c = s2
gT = -sp.log((1-s2*sp.exp(gam*u))/(1-s2))                        # -(log-increment) of x' = a x (1 - x^gam)
diffT = sp.simplify(sp.expand_log((kappa*gT).subs(u, Y/kappa) - alpha*fc(c, Y), force=True))
if diffT != 0:
    for sv, gv, yv in [(sp.Rational(1, 10), sp.Rational(3, 2), sp.Rational(-1, 3)), (sp.Rational(1, 7), 2, sp.Rational(1, 5))]:
        need(abs(sp.N(((kappa*gT).subs(u, Y/kappa) - alpha*fc(c, Y)).subs({s2: sv, gam: gv, Y: yv}), 60)) < sp.Float('1e-50'), "theta-logistic")
need(sp.simplify(c - alpha/(gam + alpha)) == 0, "theta-logistic c(alpha)")
print("PASS Bellows: c = -alpha/(b gam - alpha), alpha = b gam x*^gam/(1+x*^gam); theta-logistic: c = alpha/(gam+alpha), alpha = gam (a-1)",
      "(exact)" if diffT == 0 else "(theta-logistic checked at 2 rational points)")
