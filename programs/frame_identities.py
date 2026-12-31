"""Exact checks of the algebraic identities in the paper "Positive mass and curvature coupling in semiclassical gravity".

Everything is done in rational arithmetic at one point of a random metric. Functions of four variables are Taylor polynomials of
total degree 3 with random rational coefficients. Signature (-+++), G is the Einstein tensor. No estimate is tested here.
Standard library only."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement as cwr
import random

random.seed(31122026)
DEG, D4 = 3, range(4)

class T:
    """Taylor polynomial; keys are sorted tuples of variable numbers."""
    __slots__ = ("c",)
    def __init__(self, c=None): self.c = {k: v for k, v in (c or {}).items() if v}
    @staticmethod
    def lift(x): return x if isinstance(x, T) else T({(): Q(x)})
    def __add__(a, b):
        r = dict(a.c)
        for k, v in T.lift(b).c.items(): r[k] = r.get(k, 0) + v
        return T(r)
    __radd__ = __add__
    def __neg__(a): return T({k: -v for k, v in a.c.items()})
    def __sub__(a, b): return a + (-T.lift(b))
    def __rsub__(a, b): return T.lift(b) - a
    def __mul__(a, b):
        r = {}
        for k, v in a.c.items():
            for l, w in T.lift(b).c.items():
                if len(k) + len(l) <= DEG:
                    m = tuple(sorted(k + l)); r[m] = r.get(m, 0) + v * w
        return T(r)
    __rmul__ = __mul__
    def inv(a):
        c = a.c[()]; u = T.lift(1) - a * (1 / c); s = T.lift(1)
        for _ in range(DEG): s = T.lift(1) + u * s
        return s * (1 / c)
    def __truediv__(a, b): return a * T.lift(b).inv()
    def __rtruediv__(a, b): return T.lift(b) * a.inv()
    def d(a, i):
        r = {}
        for k, v in a.c.items():
            n = k.count(i)
            if n:
                l = list(k); l.remove(i); r[tuple(l)] = v * n
        return T(r)
    def at(a): return a.c.get((), Q(0))

def rnd(value, scale=11, variables=D4):
    r = {(): Q(value)}
    for n in (1, 2, 3):
        for k in cwr(variables, n): r[k] = Q(random.randint(-5, 5), scale)
    return T(r)

def total(xs):
    s = T()
    for x in xs: s = s + x
    return s

def inverse(g):
    a = [[g[i][j] for j in D4] + [T.lift(int(i == j)) for j in D4] for i in D4]
    for c in D4:
        p = next(i for i in range(c, 4) if a[i][c].at() != 0); a[c], a[p] = a[p], a[c]
        q = a[c][c].inv(); a[c] = [q * v for v in a[c]]
        for i in D4:
            if i != c: f = a[i][c]; a[i] = [u - f * v for u, v in zip(a[i], a[c])]
    return [r[4:] for r in a]

class Metric:
    def __init__(s, g):
        s.g, s.i = g, inverse(g)
        low = [[[(g[e][b].d(c) + g[e][c].d(b) - g[b][c].d(e)) * Q(1, 2) for c in D4] for b in D4] for e in D4]
        s.G = G = [[[total(s.i[a][e] * low[e][b][c] for e in D4) for c in D4] for b in D4] for a in D4]
        s.ric = [[total(G[a][b][c].d(a) - G[a][a][b].d(c) + total(G[a][a][e] * G[e][b][c] - G[a][c][e] * G[e][a][b] for e in D4)
                        for a in D4) for c in D4] for b in D4]
        s.R = s.trace(s.ric)
        s.ein = [[s.ric[a][b] - g[a][b] * s.R * Q(1, 2) for b in D4] for a in D4]
    def trace(s, t): return total(s.i[a][b] * t[a][b] for a in D4 for b in D4)
    def dot(s, u, v): return total(s.i[a][b] * u.d(a) * v.d(b) for a in D4 for b in D4)
    def hess(s, f): return [[f.d(a).d(b) - total(s.G[c][a][b] * f.d(c) for c in D4) for b in D4] for a in D4]
    def box(s, f): return s.trace(s.hess(f))
    def improve(s, f):
        """(g Box - nabla nabla + G) f"""
        h = s.hess(f); b_ = s.trace(h)
        return [[s.g[a][b] * b_ - h[a][b] + s.ein[a][b] * f for b in D4] for a in D4]
    def t0(s, f, m2=0):
        """minimal stress tensor of the classical field f with squared mass m2"""
        k = (s.dot(f, f) + f * f * m2) * Q(1, 2)
        return [[f.d(a) * f.d(b) - s.g[a][b] * k for b in D4] for a in D4]
    def div(s, t):
        """nabla^a t_ab at the point"""
        return [total(s.i[a][c] * (t[a][b].d(c) - total(s.G[e][c][a] * t[e][b] + s.G[e][c][b] * t[a][e] for e in D4))
                      for a in D4 for c in D4).at() for b in D4]

def comb(*terms): return [[total(T.lift(c) * t[a][b] for c, t in terms) for b in D4] for a in D4]
def same(x, y): return all(x[a][b].at() == y[a][b].at() for a in D4 for b in D4)
def scaled(f, g): return [[f * v for v in r] for r in g]
def Qt(met, w, p):
    """Q[w,p] of the paper: (1/4)(d(w^2)dp+dp d(w^2)-g g(d(w^2),dp)) + p(dw dw-g|dw|^2/2)"""
    s = w * w; k = met.dot(s, p)
    return comb((Q(1, 4), [[s.d(a) * p.d(b) + p.d(a) * s.d(b) - met.g[a][b] * k for b in D4] for a in D4]), (p, met.t0(w)))

bad = 0
def report(name, good):
    global bad
    print(("ok     " if good else "FAILED ") + name); bad += not good

g = [[None] * 4 for _ in D4]
for a in D4:
    for b in range(a, 4):
        g[a][b] = g[b][a] = rnd(((-1, 1, 1, 1)[a] if a == b else 0) + Q(random.randint(-2, 2), 17), 13)
m = Metric(g); xi, m2 = Q(3, 7), Q(5, 3)
F, w, p, P = rnd(Q(7, 5)), rnd(Q(6, 5)), rnd(Q(2, 3)), rnd(Q(1, 2))
report("0  contracted Bianchi identity for the random metric", m.div(m.ein) == [0] * 4)

# Lemma 2.1
mt = Metric(scaled(F, g)); left = m.improve(F)
good = comb((F, mt.ein), (Q(-3, 2) / F, m.t0(F)))
report("1  F G+(g Box-nabla nabla)F = F G[Fg]-(3/2F)(dF dF-g|dF|^2/2)", same(left, good))
report("1c control: the factor 1 in place of 3/2 is rejected", not same(left, comb((F, mt.ein), (Q(-1) / F, m.t0(F)))))

# conservation laws
report("2  div (g Box-nabla nabla+G)P = -R dP/2", m.div(m.improve(P)) == [(m.R * P.d(b) * Q(-1, 2)).at() for b in D4])
f = w * p; V = m.box(w) / w
report("3  div T0[f] = (Box f-m^2 f) df", m.div(m.t0(f, m2)) == [((m.box(f) - f * m2) * f.d(b)).at() for b in D4])

# the second metric w^2 g
al = w * w; mh = Metric(scaled(al, g)); M2 = m2 / al
report("4  (Box_g-m^2-V)(w p) = w^3 (Box_h-m^2/w^2)p, h=w^2 g, V=Box w/w",
       (m.box(f) - f * m2 - V * f).at() == (al * w * (mh.box(p) - M2 * p)).at())
lhs = m.t0(f, m2)
report("5  T0[w p;g,m] = w^2 T0[p;h,m/w]+Q[w,p^2]", same(lhs, comb((al, mh.t0(p, M2)), (1, Qt(m, w, p * p)))))
report("5c control: without Q the two tensors differ", not same(lhs, comb((al, mh.t0(p, M2)))))
report("6  div Q[w,P] = V d(w^2 P)/2 + w^3 dw Box_h P/2 for every function P",
       m.div(Qt(m, w, P)) == [(V * (al * P).d(b) * Q(1, 2) + al * w * w.d(b) * mh.box(P) * Q(1, 2)).at() for b in D4])
S = [[None] * 4 for _ in D4]
for a in D4:
    for b in range(a, 4): S[a][b] = S[b][a] = rnd(Q(random.randint(-3, 3), 2))
dh = mh.div(S); tr = mh.trace(S)
report("7  div_g(w^2 S) = w^4 div_h S + w^3 dw tr_h S for every symmetric S",
       m.div(scaled(al, S)) == [(al * al).at() * dh[b] + (al * w * w.d(b) * tr).at() for b in D4])
report("8  tr_h T0[p;h,M]+Box_h p^2/2 = -M^2 p^2+p(Box_h-M^2)p",
       (mh.trace(mh.t0(p, M2)) + mh.box(p * p) * Q(1, 2)).at() == (-1 * M2 * p * p + p * (mh.box(p) - M2 * p)).at())

# equation (2.1) with the splitting (4.8) of the paper, units 8 pi G=1, no field equation used
Txi = comb((1, m.t0(f, m2)), (xi, m.improve(f * f))); FF = 1 - f * f * xi; rest = comb((1, m.ein), (-1, Txi)); iF = 1 / FF
mf = Metric(scaled(FF, g))
def right(sign): return comb((iF, rest), (iF * al, mh.t0(p, M2)), (sign * iF, Qt(m, w, p * p)), (iF * iF * Q(3, 2), m.t0(FF)))
report("9  G[Fg] = (1/F)(T_rest+w^2 T0[p;h,m/w]+Q)+(3/2F^2)(dF dF-g|dF|^2/2), xi=3/7", same(mf.ein, right(1)))
report("9c control: the wrong sign of Q is rejected", not same(mf.ein, right(-1)))

# the constraint used for the initial data of Section 9.2: g=-N^2 dt^2+chi^4 delta, field at rest at t=0
sp = (1, 2, 3); N, ch = rnd(Q(4, 3), 9, sp), rnd(Q(5, 4), 9, sp)
ph = rnd(Q(3, 2), 9, sp); ph = ph + T({(0, 0): Q(2, 3), (0, 0, 1): Q(1, 5), (0, 0, 0): Q(1, 7)})       # d_t phi=0 at t=0
gs = [[T() for _ in D4] for _ in D4]; gs[0][0] = -1 * N * N
for i in sp: gs[i][i] = ch * ch * ch * ch
ms = Metric(gs); lap = lambda u: total(u.d(i).d(i) for i in sp)
Tx = comb((1, ms.t0(ph)), (xi, ms.improve(ph * ph))); nn = lambda t: (t[0][0] / (N * N)).at()
c = ch.at(); q2 = ph * ph; s2 = total(ph.d(i) * ph.d(i) for i in sp).at()
flux = lap(q2).at() * c ** 2 + 2 * c * total(ch.d(i) * q2.d(i) for i in sp).at()                      # div(chi^2 d phi^2)
report("10 G(n,n) = -4 chi^-5 Lap chi", nn(ms.ein) == -4 * lap(ch).at() / c ** 5)
report("11 T^xi(n,n) = |d phi|^2/(2 chi^4)-xi chi^-6 div(chi^2 d phi^2)+xi G(n,n)phi^2",
       nn(Tx) == s2 / (2 * c ** 4) - xi * flux / c ** 6 + xi * nn(ms.ein) * q2.at())

# running constants for the coupling xi: heat kernel coefficient (1/2)(1/6-xi)^2 R^2+(1/180)(Riem^2-Ric^2), Gauss-Bonnet, a_4=-1/480
for x in (Q(0), Q(1, 6), xi, Q(-2)):
    r2 = Q(1, 2) * (Q(1, 6) - x) ** 2 - Q(1, 180); ric2 = Q(3, 180); k = Q(-1, 480) / ric2
    if k * r2 != -(1 - 6 * x) ** 2 / 576 + Q(1, 1440): report("12 constants at xi=%s" % x, False)
report("12 pi^2 a_3 = -(1-6 xi)^2/576+1/1440, pi^2 a_4 = -1/480; xi=0 gives -1/960, -1/480", -Q(1, 576) + Q(1, 1440) == -Q(1, 960))
print("RESULT ALL CHECKS PASSED" if bad == 0 else "RESULT %d CHECKS FAILED" % bad)
raise SystemExit(1 if bad else 0)
