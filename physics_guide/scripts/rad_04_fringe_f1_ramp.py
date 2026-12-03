# -*- coding: utf-8 -*-
r"""フリンジ F1 のある磁石の放射 (13_radiation.md §4.5、docs/39_k64_vs_main_trunk.md §3.3・§3.5)。

模型: 磁場 (BEND) ・勾配 (QUAD) が、硬い端を中心に、幅 F1 で 0 から 1 へ線形に立ち上がる (形状関数 g(s))。

(a) 線形の立ち上がりの積分 (sympy): ∫g ds = L (曲げ角は変わらない)、∫g² ds = L − F1/3、∫g³ ds = L − F1/2。
(b) BEND 1 台の追跡 (pysad、RAD・NOFLUC) の損失と、古典放射の式 Δδ = −(2/3) r_e γ0³ κ0² (L − F1/3)。
(c) 偏向磁石 24 台のリングの Emittance[] の U0・σE と、式 (U0 ∝ L − F1/3、σE ∝ sqrt((L − F1/2)/(L − F1/3)))。
    k64 モードは K64 と同じ (出口の F1 の 1 つめの断片の放射が落ちる: docs/30 の B343)。v2 は直してある。
(d) QUAD 1 台の追跡の損失と、勾配が線形に立ち上がる場の中の軌道に沿った古典放射の積分。
図: figures/rad_fringe_f1_u0.png (U0 と F1)。

条件: 電子 3 GeV/c。BEND は L = 1 m、ANGLE = π/24。QUAD は L = 0.4 m、K1 = 0.8 (積分した強さ)、FRINGE = 3。
"""
import io
import math
import re
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
import _common as C

C.start(__file__)
from pysad.ffscmd import run_sad_string
from pysad import compat

print('pysad:', C.pysad_src())
RE = 2.8179403262e-15
MC2 = 0.51099895e6
P0 = 3.0e9
G0 = math.sqrt(1 + (P0 / MC2) ** 2)
NUM = re.compile(r'[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?')


def sad(src, mode):
    compat.set_mode(mode)
    out = io.StringIO()
    run_sad_string(src, out=out)
    compat.set_mode(None)
    return [[float(x) for x in NUM.findall(l[3:])] for l in out.getvalue().splitlines() if l.startswith('TAG')]


# ------------------------------------------------------------------ (a)
print('\n== (a) 線形の立ち上がりの積分 ==')
s, L, F = sp.symbols('s L F1', positive=True)
ramp = sp.Rational(1, 2) + s / F                     # 端 (s = 0) を中心に、−F1/2 から +F1/2 で 0 → 1
for n in (1, 2, 3):
    one = sp.integrate(ramp ** n, (s, -F / 2, F / 2))                 # 立ち上がり 1 つ
    total = sp.simplify((L - F) + 2 * one)                             # 平らな部分 L − F1 と、立ち上がり 2 つ
    print('∫g^%d ds: 立ち上がり 1 つ = %s、磁石全体 = %s' % (n, one, total))

# ------------------------------------------------------------------ (b)
print('\n== (b) BEND 1 台の追跡の損失 ==')
ANG = math.pi / 24
BSRC = '''MOMENTUM = 3 GEV;
BEND B = (L=1.0 ANGLE=%r FRINGE=3 F1=%r);
DRIFT D = (L=0.5);
MARK ST = ();
LINE LA = (ST D B D);
FFS;
RAD; NOFLUC; NORFSW;
USE LA;
b = {1, {{0},{0},{0},{0},{0},{0},{1}}};
r = TrackParticles[b, 4, 1, 1];
$FORM = "20.14";
Print["TAG ", r[[2,6,1]]];
'''
base = 2.0 / 3.0 * RE * G0 ** 3 * ANG ** 2 / 1.0
print('古典放射の式 (F1 = 0): (2/3) r_e γ0³ θ²/L = %.8e (γ0 = %.4f)' % (base, G0))
trk = {}
for f1 in (0.0, 0.1, 0.2):
    row = []
    for mode in ('k64', 'v2'):
        row.append(-sad(BSRC % (ANG, f1), mode)[0][0])
    trk[f1] = row[1]
    ana = base * (1 - f1 / 3.0)
    print('F1 = %.1f: 式 %.8e、追跡 k64 %.8e (比 %.6f)、v2 %.8e (比 %.6f)、F1 = 0 との比 %.5f (式 1 − F1/3L = %.5f)' % (
        f1, ana, row[0], row[0] / ana, row[1], row[1] / ana, row[1] / trk[0.0], 1 - f1 / 3.0))

# ------------------------------------------------------------------ (c)
print('\n== (c) 偏向磁石 24 台のリングの Emittance[] ==')
RSRC = '''MOMENTUM = 3 GEV;
DRIFT D1 = (L=0.5) D2 = (L=0.3);
QUAD QF = (L=0.15 K1=0.225) QD = (L=0.3 K1=-0.45);
BEND BB = (L=1.0 ANGLE=%r FRINGE=3 F1=%r);
CAVI RF = (L=0 VOLT=3e6 FREQ=5e8 PHI=0);
MARK ORG = ();
LINE CELL = (QF D1 BB D2 QD D1 BB D2 QF);
LINE RING = (ORG RF 12*CELL);
FFS;
USE RING;
CELL; CALC;
RFSW; RAD; NOFLUC;
e = Emittance[];
$FORM = "20.14";
Print["TAG ", EnergyLossU0/.e, " ", MomentumSpread/.e, " ", DampingRate/.e];
'''
u0_formula0 = 24 * base * P0
print('U0 の式 (F1 = 0): 24 台 × (2/3) r_e γ0³ θ²/L × p0c = %.2f eV' % u0_formula0)
emit = {}
for f1 in (0.0, 0.1, 0.2):
    emit[f1] = {m: sad(RSRC % (ANG, f1), m)[0] for m in ('k64', 'v2')}
se0 = emit[0.0]['v2'][1]
for f1 in (0.0, 0.1, 0.2):
    u_ana = u0_formula0 * (1 - f1 / 3.0)
    s_ana = se0 * math.sqrt((1 - f1 / 2.0) / (1 - f1 / 3.0))
    k, v = emit[f1]['k64'], emit[f1]['v2']
    print('F1 = %.1f: U0 式 %.1f、Emittance[] k64 %.1f (式との比 %.4f)・v2 %.1f (式との比 %.5f)、追跡 24 台ぶん %.1f | σE 式 %.4e、k64 %.4e・v2 %.4e' % (
        f1, u_ana, k[0], k[0] / u_ana, v[0], v[0] / u_ana, 24 * trk[f1] * P0, s_ana, k[1], v[1]))
print('  (σE の式は、F1 = 0 の v2 の値に sqrt((L − F1/2)/(L − F1/3)) を掛けたもの。減衰分配 Jz の変化は入れていない)')
jz = {f: -2 * emit[f]['v2'][4] * P0 / emit[f]['v2'][0] for f in emit}
for f1 in (0.1, 0.2):
    full = se0 * math.sqrt((1 - f1 / 2.0) / (1 - f1 / 3.0) * jz[0.0] / jz[f1])
    print('F1 = %.1f: Jz (v2 の縦の減衰率から) %.5f (F1 = 0 は %.5f)。σE の式に Jz の比を入れると %.5e (Emittance[] v2 との比 %.6f)' % (
        f1, jz[f1], jz[0.0], full, emit[f1]['v2'][1] / full))

# ------------------------------------------------------------------ (d)
print('\n== (d) QUAD 1 台の追跡の損失と、線形に立ち上がる勾配の中の古典放射 ==')
LQ, K1 = 0.4, 0.8
kq = K1 / LQ                    # 勾配 (長さあたり)。SAD の K1 は積分した強さ
DR = 0.2


def gshape(sv, f1):
    """QUAD (0 ≤ s ≤ LQ) の形状関数。f1 = 0 は硬い端"""
    if f1 <= 0:
        return 1.0 if 0.0 <= sv <= LQ else 0.0
    a = min(max(0.5 + sv / f1, 0.0), 1.0)
    b = min(max(0.5 + (LQ - sv) / f1, 0.0), 1.0)
    return min(a, b)


def classical_loss(x0, px0, y0, py0, d0, f1):
    """傍軸の運動 x'' = −k g x/(1+δ)、y'' = +k g y/(1+δ) に沿って、dδ/ds = −(2/3) r_e γ0³ (1+δ)² κ0²、κ0² = (k g)² (x² + y²) を積分"""
    def rhs(sv, u):
        x, xp, y, yp, loss = u
        g = gshape(sv, f1)
        kk = kq * g / (1 + d0)
        return [xp, -kk * x, yp, kk * y, 2.0 / 3.0 * RE * G0 ** 3 * (1 + d0) ** 2 * (kq * g) ** 2 * (x * x + y * y)]
    brk = sorted({-DR, -f1 / 2, 0.0, f1 / 2, LQ - f1 / 2, LQ, LQ + f1 / 2, LQ + DR})
    u = [x0, px0 / (1 + d0), y0, py0 / (1 + d0), 0.0]
    for a, b in zip(brk[:-1], brk[1:]):
        if b - a <= 0:
            continue
        r = solve_ivp(rhs, (a, b), u, method='DOP853', rtol=1e-12, atol=1e-18, max_step=(b - a) / 50)
        u = list(r.y[:, -1])
    return u[4]


QSRC = '''MOMENTUM = 3 GEV;
QUAD Q = (L=0.4 K1=0.8 %s);
DRIFT D = (L=0.2);
MARK ST = ();
LINE LA = (ST D Q D);
FFS;
RAD; NOFLUC; NORFSW;
USE LA;
b = {1, {{1e-3, 2e-3, 0}, {0, 0, 1e-3}, {1e-3, -1e-3, 2e-3}, {0, 5e-4, 0}, {0, 0, 0}, {0, 1e-2, -5e-3}, {1, 1, 1}}};
r = TrackParticles[b, 4, 1, 1];
$FORM = "20.14";
Print["TAG ", r[[2,6]]];
'''
PART = [(1e-3, 0.0, 1e-3, 0.0, 0.0), (2e-3, 0.0, -1e-3, 5e-4, 1e-2), (0.0, 1e-3, 2e-3, 0.0, -5e-3)]
for label, kw, f1 in (('F1 なし', '', 0.0), ('FRINGE = 3、F1 = 0.1', 'FRINGE=3 F1=0.1', 0.1)):
    res = {m: sad(QSRC % kw, m)[0] for m in ('k64', 'v2')}
    print(label)
    for i, (x0, px0, y0, py0, d0) in enumerate(PART):
        ref = classical_loss(x0, px0, y0, py0, d0, f1)
        ref0 = classical_loss(x0, px0, y0, py0, d0, 0.0)
        lk, lv = d0 - res['k64'][i], d0 - res['v2'][i]
        print('  粒子 %d (δ = %+.0e): 式 (この F1) %.5e、式 (硬い端) %.5e、追跡 k64 %.5e・v2 %.5e、追跡/式 = %.4f (k64)・%.4f (v2)' % (
            i + 1, d0, ref, ref0, lk, lv, lk / ref, lv / ref))

# ------------------------------------------------------------------ 図
matplotlib = C.font()
import matplotlib.pyplot as plt
fs = np.linspace(0, 0.2, 21)
fig, ax = plt.subplots(figsize=(6.4, 4.2))
ax.plot(fs, u0_formula0 * (1 - fs / 3.0) / 1e3, '-', color='0.3', label='式: U0 ∝ L − F1/3')
ax.plot(list(trk), [24 * trk[f] * P0 / 1e3 for f in trk], 'o', ms=9, mfc='none', color='C0', label='pysad の追跡 (BEND 1 台の損失 × 24)')
ax.plot(list(emit), [emit[f]['v2'][0] / 1e3 for f in emit], 'x', ms=9, mew=2, color='C2', label='pysad の Emittance[] (v2)')
ax.plot(list(emit), [emit[f]['k64'][0] / 1e3 for f in emit], 's', color='C3', label='pysad の Emittance[] (k64 = K64 の gs と同じ)')
ax.set_xlabel('BEND のフリンジ F1 [m] (L = 1 m)')
ax.set_ylabel('1 周の放射損失 U0 [keV]')
ax.set_title('F1 つきの偏向磁石 24 台のリングの U0 (3 GeV)')
ax.grid(alpha=0.3)
ax.legend(fontsize=9)
fig.tight_layout()
fig.savefig(C.FIG_DIR + '/rad_fringe_f1_u0.png', dpi=110)
print('\n図: figures/rad_fringe_f1_u0.png')
