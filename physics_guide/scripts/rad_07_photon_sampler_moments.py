# -*- coding: utf-8 -*-
"""追跡の量子励起 (FLUC ON) が使う、光子のエネルギーの抽出の式 `drndsr` (K64 の drndsr.f。一様乱数 p から x = u/u_c を作る逆関数の近似) の
1 次・2 次のモーメントを、数値積分で求めて、シンクロトロン放射のスペクトルの厳密な値と比べる (13 章 §5)。

厳密な値 (光子数のスペクトル n(x) ∝ ∫_x^∞ K_{5/3}(t) dt で平均): <x> = 8/(15√3) = 0.307920、<x²> = 11/27 = 0.407407。
`drndsr` の式は p の 3 つの区間で別の有理式・多項式。モーメントは ∫_0^1 x(p)^k dp (p が一様なので、そのまま平均になる)。
あわせて、偏向磁石 1 台の追跡 (RAD ON・FLUC ON、粒子 200 万個。k64 と v2) の平均の損失と <δ²> を、Emittance[] の経路の値 (決定論的な損失と励起の行列 B) と比べる。

使い方: py -3.12 physics_guide/scripts/rad_07_photon_sampler_moments.py   (出力は physics_guide/outputs/rad_07_photon_sampler_moments.out.txt)
"""
import io
import math
import os
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, ROOT)
os.environ.setdefault('PYSAD_QUIET', '1')
warnings.simplefilter('ignore')
import numpy as np
from scipy.integrate import quad

OUT = os.path.join(HERE, '..', 'outputs', 'rad_07_photon_sampler_moments.out.txt')
lines = []


def out(s=''):
    lines.append(s)
    print(s)


def x_of_p(p):
    """drndsr.f の式 (pysad/sadrandom.py の drndsr と同じ)"""
    if p < 0.658:
        p2 = p * p
        return (((0.41841680 * p2 + 0.14175015) * p2 + 0.30528148) * p2 + 0.53520052) * p2 * p
    q = 1.0 - p
    if q > 0.0297:
        return (((-0.32809490 * q + 0.20653610) * q + 0.011920005)
                / (((q + 0.88765651) * q + 0.19270658) * q + 0.0033141692))
    t = -math.log(q)
    return (674.99117 * t + 148.32871) / ((t - 225.45670) * t - 692.23986) + t


def moment(k):
    a = quad(lambda p: x_of_p(p) ** k, 0.0, 0.658, epsabs=1e-14, epsrel=1e-13, limit=200)[0]
    b = quad(lambda p: x_of_p(p) ** k, 0.658, 1.0 - 0.0297, epsabs=1e-14, epsrel=1e-13, limit=200)[0]
    # 裾: q = e^{-t}、dp = e^{-t} dt、t は −ln 0.0297 から ∞
    t0 = -math.log(0.0297)
    c = quad(lambda t: ((674.99117 * t + 148.32871) / ((t - 225.45670) * t - 692.23986) + t) ** k * math.exp(-t), t0, 60.0, epsabs=1e-16, epsrel=1e-13, limit=200)[0]
    return a + b + c, (a, b, c)


out('光子のエネルギーの抽出の式 drndsr (x = u/u_c) のモーメント (数値積分)')
ex = {1: 8.0 / (15.0 * math.sqrt(3.0)), 2: 11.0 / 27.0, 3: None}
for k in (1, 2):
    m, parts = moment(k)
    out('  <x^%d>: drndsr %.6f (区間ごと: p < 0.658 が %.6f、中間 %.6f、裾 q < 0.0297 が %.6f)、厳密 %.6f、比 %.5f (差 %+.2f%%)' % (
        k, m, parts[0], parts[1], parts[2], ex[k], m / ex[k], (m / ex[k] - 1) * 100))
out('  区間の境目での x の値: p = 0.658 で %.6f (左) と %.6f (右)、q = 0.0297 で %.6f (左) と %.6f (右)' % (
    x_of_p(0.658 - 1e-12), x_of_p(0.658 + 1e-12), x_of_p(1 - 0.0297 - 1e-12), x_of_p(1 - 0.0297 + 1e-12)))

# 偏向磁石 1 台の追跡の統計 (pysad の追跡。v2)
import io as _io
from pysad import compat
from pysad import calc6d as C6
from pysad.emit6d import _Phys
from pysad.trksetup import TrackSetup, state_out

src = _io.open(os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_01.sad'), encoding='utf8', errors='replace').read()
for mode in ('k64', 'v2'):
    compat.set_mode(mode)
    st, ffs = TrackSetup.from_source(src, 'RING', rad=True, rfsw=True, fluc=True, alost=0.1)
    loc = [i for i, e in enumerate(st.els) if str(getattr(e, 'name', '')) == 'BH'][0] + 1
    el = st.els[loc - 1]
    N = 2000000
    tr = st.make_run(np.zeros((N, 6)), alost=1e30, zlost=1e30)
    with np.errstate(all='ignore'):
        tr.segment(loc, loc + 1)
    S = state_out(tr.S, tr.n)[:, :6]
    ph = _Phys(float(ffs.momentum()), float(st.circ))
    s6 = C6._turn([el], np.zeros(6), ph, trf0=float(st.trf0), rfsw=True, radcod=True, radiation=True)
    d_det, b55 = float(np.array(s6.cod)[5]), float(np.array(s6.B)[5, 5])
    d_trk, v_trk = float(S[:, 5].mean()), float(S[:, 5].var())
    out('')
    out('偏向磁石 1 台 (ASTRID2 の BH: 0.58 GeV、L = 0.85 m、30°)、設計軌道、粒子 %d 個 (RAD ON・FLUC ON、%s)' % (N, mode))
    out('  平均の損失 Δδ: 追跡 %.6e、Emittance[] の経路 (決定論的) %.6e、比 %.5f (統計の誤差 %.1e)' % (d_trk, d_det, d_trk / d_det, math.sqrt(v_trk / N) / abs(d_det)))
    out('  <δ²> の増加: 追跡 %.5e、Emittance[] の励起の行列 B %.5e、比 %.5f (統計の誤差 %.1e)' % (v_trk, b55, v_trk / b55, math.sqrt(2.0 / N)))
    out('  参考: 光子数の期待値 (5/(2√3)) α γ θ = %.3f 個' % (5.0 / (2.0 * math.sqrt(3.0)) / 137.035999 * math.hypot(1.0, float(ffs.momentum()) / 0.51099895e6) * float(el.ANGLE)))
io.open(OUT, 'w', encoding='utf8', newline='\n').write('\n'.join(lines) + '\n')
