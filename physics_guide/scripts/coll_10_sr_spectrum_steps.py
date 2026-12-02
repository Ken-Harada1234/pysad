# -*- coding: utf-8 -*-
r"""シンクロトロン放射のスペクトルの導出の各段の確認 (17_collective.md §10.1、13_radiation.md §3.1)。

(a) 放射積分 (S1) の部分積分に使うベクトルの恒等式:
    d/dt [ n×(n×β) / (1 - n·β) ] = n×((n-β)×β') / (1 - n·β)²  (n は定ベクトル)。
(b) Larmor の式: 遅い電荷の放射場の角度分布 sin²Θ の全立体角の積分が 8π/3。
    Liénard の式: 不変量 (dp/dτ)² - (dE/dτ)²/c² = m² γ⁶ [a² - (v×a)²/c²]。
(c) Airy 関数の 2 乗の角度の積分 (A1): ∫ Ai²(x+u²) du = (1/2) ∫_{2^{2/3}x}^∞ Ai(v) dv。
(d) S(x) ≡ ∫ [Ai'²(x+u²) + u² Ai²(x+u²)] du = -2^{-2/3} [Ai'(w) + (w/2) ∫_w^∞ Ai],  w = 2^{2/3} x。
(e) F(y) = y ∫_y^∞ K_{5/3} = y [2 K_{2/3}(y) - ∫_y^∞ K_{1/3}] = -(2π√3 y/w) [Ai'(w) + (w/2) ∫_w^∞ Ai],  y = (2/3) w^{3/2}。
(f) ψ 積分: ∫ dψ g² [K_{2/3}²(ξ) + (ψ²/g) K_{1/3}²(ξ)] = (2π/√3) F(y) / (γ⁵ y²)。
(g) Ai² の積の表示: Ai²(z) = (1/(2π^{3/2})) ∫_0^∞ s^{-1/2} cos(s³/12 + z s + π/4) ds。
pysad は使わない (mpmath・sympy・numpy)。
"""
import math
import _common as C

C.start(__file__)
import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 25

print('== (a) d/dt [n×(n×β)/(1-n·β)] = n×((n-β)×β\')/(1-n·β)² ==')
t = sp.Symbol('t', real=True)
rng = np.random.default_rng(5)
nv = rng.normal(size=3)
nv = nv / np.linalg.norm(nv)
n = sp.Matrix([sp.Rational(str(round(float(v), 6))) for v in nv])
n = n / sp.sqrt(n.dot(n))
b = sp.Matrix([sp.Rational(3, 10) * sp.sin(t), sp.Rational(1, 5) * sp.cos(2 * t) * t, sp.Rational(2, 5) * sp.exp(-t * t)])
bd = b.diff(t)
lhs = (n.cross(n.cross(b)) / (1 - n.dot(b))).diff(t)
rhs = n.cross((n - b).cross(bd)) / (1 - n.dot(b))**2
for tv in (0.3, -1.1, 2.0):
    d = (lhs - rhs).subs(t, tv).evalf(20)
    print('  t = %+.1f: 左辺 - 右辺 の 3 成分 = (%.1e, %.1e, %.1e)' % (tv, d[0], d[1], d[2]))

print('\n== (b) Larmor と Liénard ==')
th = sp.Symbol('theta')
print('  ∫ sin²Θ dΩ = 2π ∫_0^π sin³Θ dΘ =', sp.integrate(2 * sp.pi * sp.sin(th)**3, (th, 0, sp.pi)), '(8π/3)')
vx, vy, vz, ax, ay, az, cc, m = sp.symbols('v_x v_y v_z a_x a_y a_z c m', real=True)
v = sp.Matrix([vx, vy, vz]); a = sp.Matrix([ax, ay, az])
gam = 1 / sp.sqrt(1 - v.dot(v) / cc**2)
gdot = gam**3 * v.dot(a) / cc**2                       # dγ/dt
dpdtau = gam * m * (gam * a + gdot * v)                # γ d(γ m v)/dt
dEdtau = gam * m * cc**2 * gdot                        # γ d(γ m c²)/dt
inv = dpdtau.dot(dpdtau) - dEdtau**2 / cc**2
target = m**2 * gam**6 * (a.dot(a) - v.cross(a).dot(v.cross(a)) / cc**2)
vals = {vx: 0.3, vy: -0.2, vz: 0.5, ax: 1.1, ay: 0.4, az: -0.7, cc: 1, m: 1}
print('  (dp/dτ)² - (dE/dτ)²/c² - m²γ⁶[a² - (v×a)²/c²] (数値の代入) = %.1e' % float((inv - target).subs(vals)))
print('  同じ式の sympy の簡約:', sp.simplify(inv - target))

Ai = lambda z: mp.airyai(z)
Aip = lambda z: mp.airyai(z, derivative=1)
intAi = lambda w: mp.quad(Ai, [w, w + 2, w + 8, mp.inf])

print('\n== (c) (A1) ∫ Ai²(x+u²) du = (1/2) ∫_{2^{2/3}x}^∞ Ai ==')
for x in (mp.mpf('0'), mp.mpf('0.4'), mp.mpf('1.7'), mp.mpf('-0.8')):
    lhs = 2 * mp.quad(lambda u: Ai(x + u * u)**2, [0, 1, 3, mp.inf])
    rhs = intAi(2**(mp.mpf(2) / 3) * x) / 2
    print('  x = %+.1f: 左辺 %s   右辺 %s' % (x, mp.nstr(lhs, 14), mp.nstr(rhs, 14)))

print('\n== (d) S(x) = ∫ [Ai\'² + u² Ai²](x+u²) du = -2^{-2/3} [Ai\'(w) + (w/2) ∫_w^∞ Ai] ==')
for x in (mp.mpf('0.2'), mp.mpf('0.9'), mp.mpf('2.0')):
    lhs = 2 * mp.quad(lambda u: Aip(x + u * u)**2 + u * u * Ai(x + u * u)**2, [0, 1, 3, mp.inf])
    w = 2**(mp.mpf(2) / 3) * x
    rhs = -2**(-mp.mpf(2) / 3) * (Aip(w) + w / 2 * intAi(w))
    print('  x = %.1f: 左辺 %s   右辺 %s' % (x, mp.nstr(lhs, 14), mp.nstr(rhs, 14)))

print('\n== (e) F(y) の 3 つの形 ==')
K = lambda nu, x: mp.besselk(nu, x)
for y in (mp.mpf('0.05'), mp.mpf('0.3'), mp.mpf('1'), mp.mpf('3')):
    F1 = y * mp.quad(lambda s: K(mp.mpf(5) / 3, s), [y, y + 1, mp.inf])
    F2 = y * (2 * K(mp.mpf(2) / 3, y) - mp.quad(lambda s: K(mp.mpf(1) / 3, s), [y, y + 1, mp.inf]))
    w = (mp.mpf(3) * y / 2)**(mp.mpf(2) / 3)
    F3 = -(2 * mp.pi * mp.sqrt(3) * y / w) * (Aip(w) + w / 2 * intAi(w))
    print('  y = %-4s: y∫K_{5/3} = %s   y[2K_{2/3} - ∫K_{1/3}] = %s   Airy の形 = %s' % (mp.nstr(y, 3), mp.nstr(F1, 13), mp.nstr(F2, 13), mp.nstr(F3, 13)))

print('\n== (f) ψ 積分 = (2π/√3) F(y)/(γ⁵ y²) ==')
gam_ = mp.mpf(50)
for y in (mp.mpf('0.05'), mp.mpf('0.3'), mp.mpf('1'), mp.mpf('3')):
    wRc = mp.mpf(3) / 2 * y * gam_**3            # ωR/c

    def integrand(psi):
        g = 1 / gam_**2 + psi * psi
        xi = wRc / 3 * g**1.5
        return g * g * (K(mp.mpf(2) / 3, xi)**2 + psi * psi / g * K(mp.mpf(1) / 3, xi)**2)

    lhs = 2 * mp.quad(integrand, [0, 1 / gam_, 5 / gam_, 40 / gam_])
    F1 = y * mp.quad(lambda s: K(mp.mpf(5) / 3, s), [y, y + 1, mp.inf])
    rhs = 2 * mp.pi / mp.sqrt(3) * F1 / (gam_**5 * y * y)
    print('  y = %-4s: 左辺 %s   右辺 %s   比 %s' % (mp.nstr(y, 3), mp.nstr(lhs, 12), mp.nstr(rhs, 12), mp.nstr(lhs / rhs, 12)))

print('\n== (g) Ai²(z) = (1/(2π^{3/2})) ∫_0^∞ s^{-1/2} cos(s³/12 + z s + π/4) ds ==')
# 積分路を s = r e^{iπ/6} に回すと e^{i s³/12} = e^{-r³/12} で減衰する (被積分関数は第 1 象限で解析的)
for z in (mp.mpf('0'), mp.mpf('0.7'), mp.mpf('2.0')):
    ph = mp.e**(1j * mp.pi / 6)
    val = mp.quad(lambda r: (r * ph)**(-0.5) * mp.e**(1j * ((r * ph)**3 / 12 + z * r * ph + mp.pi / 4)) * ph, [0, 1, 4, 12])
    rhs = mp.re(val) / (2 * mp.pi**1.5)
    print('  z = %.1f: Ai² = %s   積の表示 = %s' % (z, mp.nstr(Ai(z)**2, 14), mp.nstr(rhs, 14)))
