"""The mass of one classical configuration, calculated three times (floating point, standard library only).

A classical massless field phi(r)=A exp(-r^2) with coupling xi at a moment of time symmetry, metric u^4 delta, no other matter, G=1.
(1) From the constraint of the metric g, with the energy density of the coupled field.
(2) From the constraint of the metric F g, F=1-8 pi xi phi^2.
(3) From formula (1.9) of the paper: M = int (1/2) u F^(-3/4)|d phi|^2 + (3/32 pi) int u F^(-7/4)|dF|^2, integrals over flat space, u -> 1.
The paper proves that the three numbers agree and are positive if F>0. This is a test of formulas, not a proof."""
import math

def solve(rhs, R=12.0, n=12000):
    """u''+(2/r)u'=rhs(r,u,u'), regular at 0. Returns the mass 2b/a of u=a+b/r outside, and the list of values of u/a."""
    h = R / n; u, v, r = 1.0, 0.0, 0.0; vals = [1.0]
    def f(r, u, v): return (v, rhs(r, u, v) / 3) if r < 1e-12 else (v, rhs(r, u, v) - 2 * v / r)
    for _ in range(n):
        a1, b1 = f(r, u, v); a2, b2 = f(r + h / 2, u + h / 2 * a1, v + h / 2 * b1)
        a3, b3 = f(r + h / 2, u + h / 2 * a2, v + h / 2 * b2); a4, b4 = f(r + h, u + h * a3, v + h * b3)
        u += h / 6 * (a1 + 2 * a2 + 2 * a3 + a4); v += h / 6 * (b1 + 2 * b2 + 2 * b3 + b4); r += h; vals.append(u)
    b = -r * r * v; a = u - b / r
    return 2 * b / a, [x / a for x in vals], h

def masses(xi, A, factor=1.5):
    ph = lambda r: A * math.exp(-r * r); dph = lambda r: -2 * r * ph(r)
    s2 = lambda r: ph(r) ** 2; ds = lambda r: 2 * ph(r) * dph(r); lap = lambda r: A * A * math.exp(-2 * r * r) * (16 * r * r - 12)
    F = lambda r: 1 - 8 * math.pi * xi * s2(r); dF = lambda r: -8 * math.pi * xi * ds(r)
    m1, u, h = solve(lambda r, c, d: -2 * math.pi / F(r) * (.5 * dph(r) ** 2 * c - xi * c * lap(r) - 2 * xi * d * ds(r)))
    m2, _, _ = solve(lambda r, c, d: -2 * math.pi * c * (.5 * dph(r) ** 2 / F(r) + factor * dF(r) ** 2 / (16 * math.pi * F(r) ** 2)))
    m3 = 0.0
    for i, x in enumerate(u):                                                  # Simpson's rule
        r = i * h; w = (1 if i in (0, len(u) - 1) else 4 if i % 2 else 2) * h / 3 * 4 * math.pi * r * r
        m3 += w * x * (.5 * F(r) ** -.75 * dph(r) ** 2 + 3 / (32 * math.pi) * F(r) ** -1.75 * dF(r) ** 2)
    return m1, m2, m3, F(0)

bad = 0
def report(name, good):
    global bad
    print(("ok     " if good else "FAILED ") + name); bad += not good

for xi in (1 / 6, -0.1, -0.5, 1.0, 0.0):
    for A in (0.02, 0.1, 0.2, 0.4):
        if 1 - 8 * math.pi * xi * A * A <= 0.05: continue
        m1, m2, m3, F0 = masses(xi, A)
        report("xi=%+.3f A=%.2f F(0)=%.3f  from g %.9f  from Fg %.9f  formula %.9f" % (xi, A, F0, m1, m2, m3),
               m3 > 0 and abs(m1 - m2) < 1e-7 * m3 and abs(m1 - m3) < 1e-7 * m3)
m1, m2, m3, F0 = masses(1.0, 0.1, factor=1.0)
report("control: with the factor 1 in place of 3/2 the masses differ, %.6f and %.6f" % (m1, m2), abs(m1 - m2) > 1e-3 * m3)
f, r = 0.3, 1e4                                                                # F=1+f/r changes the mass by f/2: hypothesis F-1=o(1/r)
flux = lambda c, r: -2 * (-c / r ** 2) * 4 * math.pi * r ** 2 / (16 * math.pi)  # (1/16 pi) flux of d_j g_ij-d_i g_jj for g=(1+c/r)delta
report("control: a tail F-1=f/r changes the mass by f/2", abs(flux(f, r) - f / 2) < 1e-12)
print("RESULT ALL CHECKS PASSED" if bad == 0 else "RESULT %d CHECKS FAILED" % bad)
raise SystemExit(1 if bad else 0)
