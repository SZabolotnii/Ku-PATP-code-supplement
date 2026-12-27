#!/usr/bin/env python3
"""Certify the shape of g_2(alpha) by ball arithmetic (python-flint / Arb).

Every printed PASS is a rigorous enclosure, not a floating-point observation: the
derivative of g_2 with respect to p is enclosed on a finite cover of the admissible
exponent set and its sign is read from the enclosure.

  g_2 = Delta/(Delta + S^2),  Delta = c2*nu_{2p} - nu_{p+1}^2,
  S = nu_{p+1} - p*c2*nu_{p-1},  p = p_2(alpha) = 1/2 + alpha/2 + alpha^2.

p_2 is strictly increasing on [0,1], so monotonicity in p and in alpha is the same thing.
The admissible set is alpha in [0, 0.45] U [0.55, 1], the set the calibration grid covers.

Usage: python certify/unimodality.py      (about 15 s; exit 0 only if every claim passes)
"""
import csv, os, sys
from flint import arb, arb_series, ctx, fmpq

ctx.prec = 128
Q = lambda a, b=1: arb(fmpq(a, b))


def pow_series(base, q):
    """base^q for an arb base > 0 and an arb_series q."""
    return (q * base.log()).exp()


def laplace(q):                       # f = exp(-|x|)/2
    return (q + 1).gamma()


def gg(b):                            # f ~ exp(-|x|^b); scale is irrelevant for g_2
    b = arb(b)
    return lambda q: ((q + 1) / b).gamma() / (1 / b).gamma()


def student(nu):                      # t(nu), unscaled
    nu = arb(nu)
    def f(q):
        return (pow_series(nu, q / 2) * ((q + 1) / 2).gamma() * ((nu - q) / 2).gamma()
                / (Q(1, 2).gamma() * (nu / 2).gamma()))
    return f


def uniform_mix(w, s):                # w U(-1,1) + (1-w) U(-s,s)
    w, s = arb(w), arb(s)
    return lambda q: (w + (1 - w) * pow_series(s, q)) / (q + 1)


def const(nu, q):
    return nu(arb_series([arb(q)], prec=1))[0]


def g2(nu, x, order=2):
    """Taylor coefficients of g_2 at the ball x: value, derivative, half the second derivative."""
    ctx.cap = order
    p = arb_series([x, 1], prec=order)
    c2 = const(nu, 2)
    ctx.cap = order
    a, m, d = nu(2 * p), nu(p + 1), nu(p - 1)
    delta = c2 * a - m * m
    S = m - p * c2 * d
    g = delta / (delta + S * S)
    return [g[k] for k in range(order)]


def coef_enclosure(nu, lo, hi, k):
    """k-th Taylor coefficient of g_2 on [lo, hi] in mean-value form."""
    mid = arb(((lo + hi) / 2).mid())
    rad = (((hi - lo) / 2) * (1 + Q(1, 2) ** 60)).upper()      # slack: the ball covers both endpoints
    ball = arb(mid.mid(), rad)
    return g2(nu, mid, k + 1)[k] + (k + 1) * g2(nu, ball, k + 2)[k + 1] * arb(0, rad)


def sign_on(nu, lo, hi, want, k=1, depth=0):
    """Number of cells used if the k-th derivative of g_2 has sign `want` on [lo, hi], else 0."""
    try:
        c = coef_enclosure(nu, lo, hi, k)
        if (c > 0) if want > 0 else (c < 0):
            return 1
        if (c < 0) if want > 0 else (c > 0):
            return 0
    except ValueError:          # the denominator ball still contains zero: bisect
        pass
    if depth > 16:
        return 0
    mid = arb(((lo + hi) / 2).mid())
    a = sign_on(nu, lo, mid, want, k, depth + 1)
    if not a:
        return 0
    b = sign_on(nu, mid, hi, want, k, depth + 1)
    return b and a + b


def p2(alpha):
    a = arb(alpha)
    return Q(1, 2) + a / 2 + a * a


rows, bad = [], 0


def claim(law, text, ok, detail=""):
    global bad
    bad += not ok
    rows.append((law, text, "PASS" if ok else "FAIL", detail))
    print(f"{'PASS' if ok else 'FAIL'}  {law:10s} {text}  {detail}")


L = (p2(0), p2(fmpq(9, 20)))
R = (p2(fmpq(11, 20)), p2(1))
for name, nu, sg in (("Laplace", laplace, 1), ("GG(1.5)", gg(fmpq(3, 2)), 1), ("GG(4)", gg(4), -1)):
    word = "increasing" if sg > 0 else "decreasing"
    for side, (lo, hi) in (("[0,0.45]", L), ("[0.55,1]", R)):
        if name == "GG(1.5)" and side == "[0,0.45]":
            # the score of GG(3/2) is proportional to sign(x)|x|^(1/2), so g_2 attains the
            # Cramer-Rao floor at p = 1/2 and g_2'(1/2) = 0; convexity settles the first cell
            cut = p2(fmpq(1, 50))
            n1, n2 = sign_on(nu, lo, cut, 1, k=2), sign_on(nu, cut, hi, 1)
            n = n1 and n2 and n1 + n2
        else:
            n = sign_on(nu, lo, hi, sg)
        claim(name, f"g2 strictly {word} on {side}", bool(n), f"{n} cells")
    lo, hi = g2(nu, L[1])[0], g2(nu, R[0])[0]
    claim(name, "same order across the band", bool(lo < hi if sg > 0 else lo > hi),
          f"g2(0.45)={lo.str(5, radius=False)} g2(0.55)={hi.str(5, radius=False)}")

t6 = student(6)
a, b = fmpq(60, 100), fmpq(64, 100)
for text, lo, hi, sg, k in (
        ("g2 strictly decreasing on [0,0.45]", L[0], L[1], -1, 1),
        ("g2 strictly decreasing on [0.55,0.60]", R[0], p2(a), -1, 1),
        ("g2 strictly convex in p on [0.60,0.64]", p2(a), p2(b), 1, 2),
        ("g2 strictly increasing on [0.64,1]", p2(b), R[1], 1, 1)):
    n = sign_on(t6, lo, hi, sg, k)
    claim("t(6)", text, bool(n), f"{n} cells")
v0, v1 = g2(t6, p2(fmpq(6177, 10000)))[0], g2(t6, L[1])[0]
claim("t(6)", "global minimum lies on the right branch", bool(v0 < v1),
      f"g2(0.6177)={v0.str(6, radius=False)} g2(0.45)={v1.str(6, radius=False)}")

# --- the general statement is false: (1/5) U(-1,1) + (4/5) U(-12,12) -----------------
mix = uniform_mix(fmpq(1, 5), 12)
vals = {al: g2(mix, p2(al))[0] for al in (fmpq(0), fmpq(11, 20), fmpq(77, 100), fmpq(1))}
txt = " ".join(f"g2({float(k.p)/float(k.q):.2f})={v.str(6, radius=False)}" for k, v in vals.items())
v = list(vals.values())
claim("uniform mix", "g2(0.55) < g2(0.77) and g2(1) < g2(0.77): two minima on one branch",
      bool(v[1] < v[2]) and bool(v[3] < v[2]), txt)
c2 = const(mix, 2)
stein = lambda al: const(mix, p2(al) + 1) - p2(al) * c2 * const(mix, p2(al) - 1)
s0, s1 = stein(fmpq(77, 100)), stein(fmpq(775, 1000))
claim("uniform mix", "Stein discrepancy changes sign in (0.770,0.775), so g2 = 1 there",
      bool(s0 * s1 < 0), f"S={s0.str(4, radius=False)}, {s1.str(4, radius=False)}")

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "unimodality.csv")
with open(out, "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["law", "claim", "verdict", "detail"]); w.writerows(rows)
print(f"{len(rows)} claims, {bad} failed")
sys.exit(bool(bad))
