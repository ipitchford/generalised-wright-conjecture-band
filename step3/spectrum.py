"""Arb check of the spectral fact used in Lemma K: h(s) = s + exp(-K s), K = pi/2, has in the closed right
half-plane exactly the two roots s = +-i, both simple (h'(+-i) = 1 +- iK != 0).  (Classical: Hayes 1950.)
Proof checked here: a root with Re s >= 0 has |s| = exp(-K Re s) <= 1, so it lies in [0,1] x [-1,1].
Boxes of side 1/128 not meeting the discs |s -+ i| <= .1 are excluded by 0 not in h(box).  On each disc,
|h'(s) - h'(+-i)| < |h'(+-i)| holds on a box covering the disc, so h is injective there (Re of a
rotated derivative is positive), hence +-i is the only root in it.  Fails by exception (python -O safe)."""
from flint import arb as R, acb as C, ctx
ctx.prec = 128
def need(ok, why):
    if not ok: raise ValueError(why)
K = R.pi() / 2
h = lambda s: s + (-K * s).exp()
dh = lambda s: 1 - K * (-K * s).exp()
def ball(a, b): return R(a).union(R(b))
n = 128; skipped = 0
for i in range(n):
    for j in range(2 * n):
        sl, sh = R(i) / n, R(i + 1) / n; wl, wh = R(j - n) / n, R(j - n + 1) / n
        # skip boxes entirely inside a disc of radius .1 about +-i (they are handled below)
        if all(((x * x) + (abs(y) - 1) ** 2 < R("0.01")) for x in (sl, sh) for y in (wl, wh)):
            skipped += 1; continue
        val = h(C(ball(sl, sh), ball(wl, wh)))
        if val.contains(0):
            # subdivide once more
            for a in range(4):
                for b in range(4):
                    sub = C(ball(sl + (sh - sl) * a / 4, sl + (sh - sl) * (a + 1) / 4), ball(wl + (wh - wl) * b / 4, wl + (wh - wl) * (b + 1) / 4))
                    inside = abs(sub - C(0, 1)) < R("0.1") or abs(sub - C(0, -1)) < R("0.1")
                    if inside: continue
                    need(not h(sub).contains(0), ("possible root", i, j, a, b))
for sgn in (1, -1):
    z = C(0, sgn); d0 = dh(z)
    need(abs(h(z)) < R("1e-30"), "root at +-i")
    disc = C(ball("-0.1", "0.1"), sgn + ball("-0.1", "0.1"))
    need(abs(dh(disc) - d0) < abs(d0), ("injectivity", sgn))
print("PASS spectrum: only roots of s+exp(-pi s/2) with Re s >= 0 are +-i, simple; boxes skipped near +-i:", skipped)
