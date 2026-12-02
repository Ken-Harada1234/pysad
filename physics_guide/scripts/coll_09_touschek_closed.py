# -*- coding: utf-8 -*-
r"""Touschek の式の補足の確認 (17_collective.md §8.2・§8.5)。

(a) H(ε) (17.33) の閉じた形 (17.33a) と、標準の関数 D(ε) = ε^{3/2} H(ε) (17.33b)。
(b) (17.33) の 2 倍 (正側と負側) と、D(ε) で書いた標準の式 (17.33c) の一致。
(c) 同種の電子の断面積 (17.27): (1/4)[f(χ)+f(π-χ)]² + (3/4)[f(χ)-f(π-χ)]² = 1/s⁴ + 1/c⁴ - 1/(s²c²) (f = 1/sin²(χ/2))。
(d) クーロンポテンシャルのフーリエ変換: ∫ e^{-εr}/r e^{-iκ·r} d³r = 4π/(κ²+ε²)。
(e) Rutherford 散乱の衝突係数と散乱角 b = (k/(μ v²)) cot(θ/2) を、運動方程式の積分と比べる (§9.2)。
(f) 修正 Bessel 関数のロンスキアン x (I_m K_m' - I_m' K_m) = -1 (§7.1 の加法定理の導出)。
pysad は使わない (numpy・scipy)。
"""
import math
import _common as C

C.start(__file__)
import numpy as np
from scipy.integrate import quad
from scipy.special import exp1


def _split(f, e):
    m = max(1.0, 2 * e)
    return (quad(f, e, m, epsabs=0, epsrel=1e-13, limit=400)[0]
            + quad(f, m, np.inf, epsabs=0, epsrel=1e-13, limit=400)[0])


def H(e):
    """(17.33) の H(ε) の数値積分"""
    return _split(lambda t: (t / e - 1 - 0.5 * math.log(t / e)) * math.exp(-t) / t**2, e)


def Lint(e):
    """∫_ε^∞ ln t e^{-t}/t dt"""
    return _split(lambda t: math.log(t) * math.exp(-t) / t, e)


print('== (a) H(ε) の閉じた形 (17.33a) と D(ε) = ε^{3/2} H(ε) (17.33b) ==')
for e in (1e-3, 1e-2, 0.1, 1.0, 3.0):
    h = H(e)
    closed = -1.5 * math.exp(-e) / e + 0.5 * Lint(e) + exp1(e) * (1 / e + 1.5 - 0.5 * math.log(e))
    D = math.sqrt(e) * (-1.5 * math.exp(-e) + 0.5 * e * Lint(e) + 0.5 * (3 * e - e * math.log(e) + 2) * exp1(e))
    print('  ε = %-6g H (数値積分) %.10e  (17.33a) %.10e  比-1 %+.1e   D (17.33b) %.8e  ε^{3/2}H %.8e  比-1 %+.1e'
          % (e, h, closed, closed / h - 1, D, e**1.5 * h, D / (e**1.5 * h) - 1))

print('\n== (b) (17.33) × 2 と (17.33c) ==')
re_, c = 2.8179403262e-15, 299792458.0
gam = 3e9 / 0.51099895e6
bet = math.sqrt(1 - 1 / gam**2)
p0 = gam * bet
sx, sy, sz, sxp, N, a = 100e-6, 10e-6, 5e-3, 1e-4, 1e10, 0.02
Vs = gam * (4 * math.pi)**1.5 * sx * sy * sz
lam1 = (p0 * sxp)**2
eps = (bet * a)**2 / lam1
r1 = 2 * math.sqrt(math.pi) * re_**2 * c * N / (2 * gam * Vs * lam1**1.5) * H(eps)
r2 = re_**2 * c * N * eps**1.5 * H(eps) / (8 * math.pi * gam**2 * sx * sy * sz * bet**3 * a**3)
print('  3 GeV、σx = 100 μm、σy = 10 μm、σz = 5 mm、σx\' = 1e-4、N = 1e10、a = 2%')
print('  ε = %.6e   (17.33) × 2 = %.8e /s   (17.33c) = %.8e /s   比-1 %+.1e' % (eps, r1, r2, r2 / r1 - 1))
print('  1 - β³ = %.1e' % (1 - bet**3))

print('\n== (c) 同種の電子の断面積の 3 項 ==')
for chi in (0.3, 1.1, 2.5):
    s, cc = math.sin(chi / 2), math.cos(chi / 2)
    f1, f2 = 1 / s**2, 1 / cc**2
    lhs = 0.25 * (f1 + f2)**2 + 0.75 * (f1 - f2)**2
    rhs = 1 / s**4 + 1 / cc**4 - 1 / (s * s * cc * cc)
    print('  χ = %.1f  (1/4)(f+f\')² + (3/4)(f-f\')² = %.10f   1/s⁴ + 1/c⁴ - 1/(s²c²) = %.10f' % (chi, lhs, rhs))

print('\n== (d) ∫ e^{-εr}/r e^{-iκ·r} d³r = (4π/κ) ∫_0^∞ e^{-εr} sin κr dr = 4π/(κ²+ε²) ==')
for q, mu in ((1.3, 0.2), (0.7, 0.05)):
    v = 4 * math.pi / q * quad(lambda r: math.exp(-mu * r) * math.sin(q * r), 0, np.inf, limit=2000)[0]
    print('  κ = %.1f、ε = %.2f: 数値 %.8f   4π/(κ²+ε²) = %.8f' % (q, mu, v, 4 * math.pi / (q * q + mu * mu)))

print('\n== (e) Rutherford 散乱: 運動方程式の積分の散乱角と b = (k/(μ v²)) cot(θ/2) ==')
from scipy.integrate import solve_ivp
kk, mu, v = 1.0, 0.5, 1.3
for b in (0.3, 1.0, 5.0):
    x0 = -2000.0

    def rhs(t, u):
        x, y, vx, vy = u
        r3 = (x * x + y * y)**1.5
        return [vx, vy, kk * x / r3 / mu, kk * y / r3 / mu]

    r = solve_ivp(rhs, (0, 2 * abs(x0) / v), [x0, b, v, 0.0], rtol=1e-12, atol=1e-12)
    vx, vy = r.y[2, -1], r.y[3, -1]
    th_num = math.atan2(vy, vx)
    # 有限の出発点・到達点の補正 (無限遠の速さ v_inf² = v² + 2k/(μ|x0|)) を入れた式
    vinf2 = v * v + 2 * kk / (mu * abs(x0))
    binf = b * v / math.sqrt(vinf2)
    th = 2 * math.atan(kk / (mu * vinf2 * binf))
    print('  b = %.1f: 積分 θ = %.9f   式 θ = 2 arctan(k/(μ v² b)) = %.9f   差 %.1e' % (b, th_num, th, th_num - th))

print('\n== (f) ロンスキアン x (I_m K_m\' - I_m\' K_m) = -1 ==')
from scipy.special import iv, kv, ivp, kvp
for m in range(4):
    print('  m = %d: ' % m + '  '.join('x=%.1f: %.12f' % (x, x * (iv(m, x) * kvp(m, x) - ivp(m, x) * kv(m, x))) for x in (0.3, 1.0, 5.0)))
