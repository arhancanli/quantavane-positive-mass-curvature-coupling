"""Exact certificates for Proposition 1.2 of the paper "Positive mass and curvature coupling in semiclassical gravity".

Initial data at a moment of time symmetry on R^3: metric chi^4 delta, a classical massless field phi with coupling xi, dust of density rho.
With s=1+r^2 and y=s^(-1/2), so 0<y<=1, F=1-8 pi G xi phi^2 and P=pi G phi^2 the Hamiltonian constraint is

  2 pi G chi^5 rho / y^4 = -F L[chi] - chi pi G phi_y^2 (1-y^2) + 2 xi chi L[P] + 4 xi (1-y^2) chi_y P_y,
  L[u] = (1-y^2) u_yy - 3 y u_y   (the flat Laplace operator divided by y^4).

The mass is G M = 2 chi_y(0). Shown with fractions only: chi>0, rho>0 for all 0<y<=1, right side >0 also at y=0, and M<0.
F is negative in the middle in both cases. Only the constraints are tested. Nothing is said about the evolution.
Standard library only."""
from fractions import Fraction as Q
from math import comb, sqrt

def add(*ps):
    n = max(map(len, ps)); return [sum((p[i] for p in ps if i < len(p)), Q(0)) for i in range(n)]
def mul(a, b):
    o = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, z in enumerate(b): o[i + j] += x * z
    return o
def sc(c, a): return [Q(c) * x for x in a]
def der(a): return [i * a[i] for i in range(1, len(a))] or [Q(0)]
def ev(p, x):
    s = Q(0)
    for c in reversed(p): s = s * x + c
    return s
def trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0: p.pop()
    return p
Y, W1 = [Q(0), Q(1)], [Q(1), Q(0), Q(-1)]                                   # y and 1-y^2
def L(u): return add(mul(W1, der(der(u))), sc(-3, mul(Y, der(u))))
def density(chi, P, grad2, xi):
    """grad2 = pi G phi_y^2"""
    F = add([Q(1)], sc(-8 * xi, P))
    return trim(add(sc(-1, mul(F, L(chi))), sc(-1, mul(mul(chi, grad2), W1)), sc(2 * xi, mul(chi, L(P))),
                    sc(4 * xi, mul(mul(der(chi), der(P)), W1))))

def bernstein(p, lo, hi):
    n = len(p) - 1; q = list(p); h = hi - lo
    for i in range(n):
        for j in range(n - 1, i - 1, -1): q[j] += lo * q[j + 1]
    q = [q[j] * h ** j for j in range(n + 1)]
    return [sum(Q(comb(i, j), comb(n, j)) * q[j] for j in range(i + 1)) for i in range(n + 1)]
def pieces(p, lo, hi):
    """number of intervals in a proof of p>0 on [lo,hi]: all Bernstein coefficients positive on each; 0 if there is no proof.
    Neighbouring intervals share the same end point, and the lengths are added up and compared with hi-lo."""
    todo, count, length = [(bernstein(p, lo, hi), hi - lo, 0)], 0, Q(0)
    while todo:
        b, h, depth = todo.pop()
        if min(b) > 0: count += 1; length += h; continue
        if min(b[0], b[-1]) <= 0 or depth > 24: return 0
        left, right = [], []
        while b: left.append(b[0]); right.append(b[-1]); b = [(b[i] + b[i + 1]) / 2 for i in range(len(b) - 1)]
        todo += [(left, h / 2, depth + 1), (right[::-1], h / 2, depth + 1)]
    return count if length == hi - lo else 0

bad = 0
def report(name, good):
    global bad
    print(("ok     " if good else "FAILED ") + name); bad += not good

# (a) xi=1: phi^2=(125/(pi G)) y^4, chi=1-(3/5)y-(3/10)y^2
def case_a(amount, xi):
    k = Q(amount)                                                            # pi G phi^2=k y^4, phi_y^2 pi G=4 k y^2
    return density([Q(1), Q(-3, 5), Q(-3, 10)], [Q(0)] * 4 + [k], [Q(0), Q(0), 4 * k], Q(xi))
chi = [Q(1), Q(-3, 5), Q(-3, 10)]; N = case_a(125, 1)
print("(a) polynomial:", " ".join(str(c) for c in N))
report("(a) it is 3/5-(9/5)y+(12488/5)y^2-2700y^3-8050y^4+6300y^5+5250y^6",
       N == [Q(3, 5), Q(-9, 5), Q(12488, 5), Q(-2700), Q(-8050), Q(6300), Q(5250)])
n1, n2 = pieces(N, Q(0), Q(1)), pieces(chi, Q(0), Q(1))
report("(a) rho>0 (%d intervals) and chi>0 (%d interval) on [0,1]" % (n1, n2), n1 > 0 and n2 > 0)
report("(a) G M = %s < 0, F(0) = %d < 0, chi(0) = %s" % (2 * chi[1], 1 - 8 * 125, ev(chi, Q(1))), 2 * chi[1] < 0)
print("       F=0 at r=%.4f; phi(0)=%.2f Planck masses" % (sqrt(sqrt(1000) - 1), sqrt(125 / 3.141592653589793)))

# (b) xi=1/6: phi=(3/(4 pi G))^(1/2) f, f=160(y^40+y^4/100), chi a cubic spline in y with 25 rational coefficients
KNOTS = [Q(s) for s in ("0 1/10 1/5 3/10 2/5 13/30 7/15 1/2 8/15 17/30 3/5 19/30 2/3 7/10 11/15 23/30 4/5 5/6 13/15 9/10 14/15 29/30 1").split()]
COEFF = [Q(int(s), 10 ** 7) for s in ("10000000 9966667 9755188 9425208 9070924 8764380 8521749 8367779 8203783 8027617 7836385 7626029 "
         "7390669 7121468 6804608 6417621 5923051 5260922 4356575 3109039 1824209 931080 472627 319277 261512").split()]
t = [KNOTS[0]] * 3 + KNOTS + [KNOTS[-1]] * 3
def basis(i, k, j):
    """B-spline of degree k with the knots t_i..t_(i+k+1), as a polynomial on [t_j,t_(j+1)]"""
    if k == 0: return [Q(int(i == j))]
    o = [Q(0)]
    if t[i + k] != t[i]: o = add(o, mul(sc(1 / (t[i + k] - t[i]), [-t[i], Q(1)]), basis(i, k - 1, j)))
    if t[i + k + 1] != t[i + 1]: o = add(o, mul(sc(1 / (t[i + k + 1] - t[i + 1]), [t[i + k + 1], Q(-1)]), basis(i + 1, k - 1, j)))
    return o
SPLINE = [(t[j], t[j + 1], add(*[sc(COEFF[i], basis(i, 3, j)) for i in range(j - 3, j + 1)])) for j in range(3, len(t) - 4)]
def field(size):
    f = [Q(0)] * 41; f[40] = Q(size); f[4] = Q(size, 100); return f
def case_b(size, xi):
    f = field(size); P, g2 = sc(Q(3, 4), mul(f, f)), sc(Q(3, 4), mul(der(f), der(f)))
    return [(lo, hi, density(c, P, g2, Q(xi))) for lo, hi, c in SPLINE]
smooth = all(ev(u, a[1]) == ev(v, a[1]) for a, b in zip(SPLINE, SPLINE[1:])
             for u, v in ((a[2], b[2]), (der(a[2]), der(b[2])), (der(der(a[2])), der(der(b[2])))))
report("(b) chi is of class C^2 at all %d interior knots, chi=1 at infinity, the pieces cover [0,1]" % (len(SPLINE) - 1),
       smooth and SPLINE[0][2][0] == 1 and SPLINE[0][0] == 0 and SPLINE[-1][1] == 1 and all(a[1] == b[0] for a, b in zip(SPLINE, SPLINE[1:])))
nr = [pieces(d, lo, hi) for lo, hi, d in case_b(160, Q(1, 6))]; nc = [pieces(c, lo, hi) for lo, hi, c in SPLINE]
report("(b) rho>0 (%d intervals) and chi>0 (%d intervals) on [0,1]" % (sum(nr), sum(nc)), min(nr) > 0 and min(nc) > 0)
gm = 2 * der(SPLINE[0][2])[0]; f1 = ev(field(160), Q(1)); F1 = 1 - f1 * f1
report("(b) G M = %.6f < 0, F(0) = %.0f < 0, chi(0) = %.4f" % (gm, F1, ev(SPLINE[-1][2], Q(1))), gm < 0 and F1 < 0)
print("       exact G M = %s; phi(0)=%.1f Planck masses" % (gm, sqrt(3 / (4 * 3.141592653589793)) * float(f1)))

# controls: the same tests have to reject data that the theorem excludes
report("(c) control: with xi=0 the density of (a) is negative somewhere", pieces(case_a(125, 0), Q(0), Q(1)) == 0
       and min(ev(case_a(125, 0), Q(k, 50)) for k in range(51)) < 0)
weak = case_a(Q(1, 9), 1)                                                     # F>=1-8/9>0 everywhere, the same chi with M<0
report("(c) control: with a weaker field, F>=1/9, the density of (a) is negative somewhere",
       pieces(weak, Q(0), Q(1)) == 0 and min(ev(weak, Q(k, 50)) for k in range(51)) < 0)
low = [min(ev(d, lo + (hi - lo) * Q(k, 5)) for k in range(6)) for lo, hi, d in case_b(Q(1, 2), Q(1, 6))]
report("(c) control: with a weaker field, F>0, the density of (b) is negative somewhere",
       1 - ev(field(Q(1, 2)), Q(1)) ** 2 > 0 and min(low) < 0)
report("(c) control: a polynomial with a double zero is not accepted", pieces([Q(1, 9), Q(-2, 3), Q(1)], Q(0), Q(1)) == 0)
print("RESULT ALL CHECKS PASSED" if bad == 0 else "RESULT %d CHECKS FAILED" % bad)
raise SystemExit(1 if bad else 0)
