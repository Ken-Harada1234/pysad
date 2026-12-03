# -*- coding: utf-8 -*-
r"""3 次元ガウス束の空間電荷の蹴りの平均と、pysad (v2) の SPAC の確認 (17_collective.md §7.5)。

drift L の間、粒子は動かないとする。条件: 電子、200 MeV/c、N = 1e11、σx = σy = σ = 1 mm、σz = 2 mm、L = 0.5 m。

(a) 自由空間。静止系の電位 (17.25) で、ガウス分布での平均が 1 次元の積分になること:
      <x Δpx>/<x²> = (N r_e L/(γ²β²)) (2/√π) ∫_0^∞ dt / ((2a+t)² sqrt(2c+t))        a = 2σ²、c = 2(γσz)²
      <z Δδ>/<z²>  = (N r_e L/β²)     (2/√π) ∫_0^∞ dt / ((2a+t) (2c+t)^{3/2})
    を高精度の積分で求め、長い束 (γσz ≫ σ) の閉じた式
      横 r_e N L/(4√π γ³β² σz σ²)、  縦 r_e N L (ln(4c/a) − 2)/(4√π γ³β² σz³)
    と比べる。
(b) 数値積分の落とし穴。粒子ごとに (17.25) の勾配を数値積分するとき、t ~ σ² の細い山と t ~ (γσz)² の長い裾を 1 回の求積でまたぐと、
    値が小さく出る。区間を尺度ごとに分けた場合と比べる。
(c) 半径 b の導体の管の中 (γσz ≫ b)。管の壁を基準にした電位 (λ/4πε0) g(r)、g(r) = Ein(b²/2σ²) − Ein(r²/2σ²) から
      <z Δδ>/<z²> = r_e N L <g>/(4√π γ³β² σz³)、<g> = Ein(b²/2σ²) − ln 2        (横は壁に依らない)
    <Ein(u)> = ln 2 (u は平均 1 の指数分布) を数値で確かめ、粒子の和で rms も求める。
(d) pysad (v2) の SPAC (DRIFT の RADIUS = b。導体の管の中の 3 次元の Poisson 方程式) の追跡 1 回と、(a)・(c) を比べる。
"""
import io
import math
import re
import numpy as np
import _common as C

C.start(__file__)
import mpmath as mp
from scipy.integrate import quad
from scipy.special import exp1

rc = 2.8179403262e-15
me = 0.51099895e6
N, sx, sz, L, p_ev = 1e11, 1e-3, 2e-3, 0.5, 0.2e9
g0 = math.sqrt(1 + (p_ev / me) ** 2)
b2 = 1 - 1 / g0 ** 2
a = 2 * sx ** 2
c = 2 * (g0 * sz) ** 2
print('条件: 200 MeV/c の電子 (γ = %.4f)、N = 1e11、σ = 1 mm、σz = 2 mm、L = 0.5 m。静止系のバンチ長 γσz = %.4f m' % (g0, g0 * sz))

# ------------------------------------------------------------------ (a)
print('\n== (a) 自由空間: ガウス分布での平均 ==')
mp.mp.dps = 30
pts = [0, a, 100 * a, c, 100 * c, mp.inf]
Ix = mp.quad(lambda t: 1 / ((2 * a + t) ** 2 * mp.sqrt(2 * c + t)), pts)
Iz = mp.quad(lambda t: 1 / ((2 * a + t) * (2 * c + t) ** mp.mpf('1.5')), pts)
kx = N * rc * L / (g0 ** 2 * b2) * float(2 / mp.sqrt(mp.pi) * Ix)
kz = N * rc * L / b2 * float(2 / mp.sqrt(mp.pi) * Iz)
kx_long = rc * N * L / (4 * math.sqrt(math.pi) * g0 ** 3 * b2 * sz * sx ** 2)
Kz = rc * N * L / (4 * math.sqrt(math.pi) * g0 ** 3 * b2 * sz ** 3)
free = math.log(4 * c / a) - 2
print('横 <x Δpx>/<x²>: 積分 %.6e、長い束の式 %.6e (比 %.6f)' % (kx, kx_long, kx / kx_long))
print('縦 <z Δδ>/<z²> : 積分 %.6e、長い束の式 %.6e (比 %.6f。係数 ln(4c/a) − 2 = %.4f)' % (kz, Kz * free, kz / (Kz * free), free))
# 平均の式そのものの確認: 1 方向のガウス平均
t0 = 3.3e-6
num = quad(lambda x: x * x * math.exp(-x * x / (a + t0)) * math.exp(-x * x / (2 * sx ** 2)) / math.sqrt(2 * math.pi * sx ** 2), -20 * sx, 20 * sx)[0]
print('  <x² exp(−x²/(a+t))> (t = %.1e): 数値 %.10e、式 σ²((a+t)/(2a+t))^{3/2} = %.10e' % (t0, num, sx ** 2 * ((a + t0) / (2 * a + t0)) ** 1.5))

# ------------------------------------------------------------------ (b)
print('\n== (b) 粒子ごとの数値積分: 区間の取り方 ==')
n = 1500
rng = np.random.default_rng(1)
x = sx * rng.standard_normal(n)
y = sx * rng.standard_normal(n)
zeta = g0 * sz * rng.standard_normal(n)
parts = ((0, a), (a, 1e2 * a), (1e2 * a, 1e4 * a), (1e4 * a, c), (c, 1e2 * c), (1e2 * c, np.inf))
f_one = np.empty(n)
f_split = np.empty(n)
import warnings
with warnings.catch_warnings():
    warnings.simplefilter('ignore')
    for i in range(n):
        def f(t, i=i):
            aa = a + t
            cc = c + t
            return 2 * x[i] / aa * math.exp(-(x[i] ** 2 + y[i] ** 2) / aa - zeta[i] ** 2 / cc) / (aa * math.sqrt(cc))
        f_one[i] = quad(f, 0, np.inf, limit=200)[0]
        f_split[i] = sum(quad(f, lo, hi, limit=200)[0] for lo, hi in parts)
for nm, fx in (('[0, ∞) を 1 回で積分', f_one), ('区間を 6 つに分ける', f_split)):
    dpx = N * rc * L * fx / math.sqrt(math.pi) / (g0 ** 2 * b2)
    s = np.sum(x * dpx) / np.sum(x * x)
    print('粒子 %d 個の和 (%s): %.4e (平均の式との比 %.3f)' % (n, nm, s, s / kx))
print('  (粒子の和の統計の誤差の目安: 1/sqrt(n) = %.1f%%)' % (100 / math.sqrt(n)))

# ------------------------------------------------------------------ (c)
print('\n== (c) 半径 b の導体の管の中 ==')
EULER = 0.5772156649015329


def ein(u):
    u = np.asarray(u, float)
    return np.where(u > 1e-8, np.log(np.maximum(u, 1e-300)) + EULER + exp1(np.maximum(u, 1e-300)), u)


m_ein = quad(lambda u: math.exp(-u) * float(ein(u)), 0, 60)[0]
print('<Ein(u)> (u は平均 1 の指数分布): 数値 %.12f、ln 2 = %.12f' % (m_ein, math.log(2)))
rng = np.random.default_rng(7)
n2 = 400000
X = sx * rng.standard_normal(n2)
Y = sx * rng.standard_normal(n2)
Z = sz * rng.standard_normal(n2)
u = (X * X + Y * Y) / (2 * sx ** 2)
lam = N / (math.sqrt(2 * math.pi) * sz) * np.exp(-Z * Z / (2 * sz ** 2))
dlam = -Z / sz ** 2 * lam
dpx = 2 * rc * lam * L / (b2 * g0 ** 3) * (-np.expm1(-u)) * X / (X * X + Y * Y)
rms_px = math.sqrt(np.mean(dpx ** 2))
print('横 (壁に依らない): 傾き %.4e (粒子 %d 個の和。式 %.4e)、rms(Δpx) %.4e' % (np.sum(X * dpx) / np.sum(X * X), n2, kx_long, rms_px))
wall = {}
for b in (0.005, 0.02, 0.05):
    U = b * b / (2 * sx ** 2)
    gbar = float(ein(U)) - math.log(2)
    dd = -rc * L / (b2 * g0 ** 3) * (float(ein(U)) - ein(u)) * dlam
    wall[b] = (Kz * gbar, math.sqrt(np.mean(dd ** 2)))
    print('b = %.3f m: <g> = %.4f、縦の傾き %.4e (粒子の和 %.4e)、rms(Δδ) %.4e、自由空間の傾きとの比 %.3f' % (
        b, gbar, Kz * gbar, np.sum(Z * dd) / np.sum(Z * Z), wall[b][1], gbar / free))

# ------------------------------------------------------------------ (d)
print('\n== (d) pysad (v2) の SPAC の追跡 ==')
from pysad.ffscmd import run_sad_string
from pysad import compat
compat.set_mode('v2')
print('pysad:', C.pysad_src())
NPART = 100000
SRC = '''MOMENTUM = 0.2 GEV;
DRIFT D = (L=0.5 RADIUS=%g);
MARK ST = ();
LINE LA = (ST D);
FFS;
NORAD; RFSW;
NP = %d;
PBUNCH = 1e11;
SPAC;
USE LA;
n = %d; sx = 1e-3; sz = 2e-3;
SeedRandom[12345];
x = sx*GaussRandom[n]; y = sx*GaussRandom[n]; z = sz*GaussRandom[n];
zer = Table[0, {n}];
b = {1, {x, zer, y, zer, z, zer, Table[1, {n}]}};
r = TrackParticles[b, 1, 1, 1];
pxf = r[[2, 2]]; pyf = r[[2, 4]]; dpf = r[[2, 6]];
$FORM = "18.10";
Print["TAG ", (Plus @@ (x*pxf))/(Plus @@ (x*x)), " ", (Plus @@ (y*pyf))/(Plus @@ (y*y)), " ", (Plus @@ (z*dpf))/(Plus @@ (z*z)), " ",
  Sqrt[Plus @@ (pxf^2)/n], " ", Sqrt[Plus @@ (dpf^2)/n]];
Exit;
'''
print('粒子 %d 個、乱数の種 12345。括弧の中は解析の値との比' % NPART)
for b in (0.005, 0.02, 0.05):
    out = io.StringIO()
    run_sad_string(SRC % (b, NPART, NPART), out=out)
    line = [l for l in out.getvalue().splitlines() if l.startswith('TAG')]
    v = [float(t) for t in re.findall(r'[-+]?\d*\.\d+(?:[eE][-+]?\d+)?', line[0])]
    print('RADIUS = %.3f: 横の傾き x %.4e (%.4f)・y %.4e (%.4f)、rms(Δpx) %.4e (%.4f)、縦の傾き %.4e (%.4f)、rms(Δδ) %.4e (%.4f)' % (
        b, v[0], v[0] / kx_long, v[1], v[1] / kx_long, v[3], v[3] / rms_px, v[2], v[2] / wall[b][0], v[4], v[4] / wall[b][1]))
compat.set_mode(None)
print('  (参考: 自由空間の縦の傾き %.4e は、RADIUS = 0.02 の管の中の値の %.2f 倍)' % (Kz * free, free / (wall[0.02][0] / Kz)))
