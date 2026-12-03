# -*- coding: utf-8 -*-
"""K1 ≠ 0 の偏向磁石 1 台の写像を、独立な運動方程式の積分と比べる (05 章 §8)。

(a) 本体: 追跡の関数 (tbendi の C(ℓ/2) B(ℓ) C(ℓ/2) の合成。端のフリンジなし) を並べた写像と、K64 の K1 の定義
    ((1 + hx) ∂b/∂x が一様 = 中央面の磁場 B_y = B_0 + (K1/h) ln(r/ρ0)) のローレンツ力を直接積分した写像 (扇形、硬い端、フリンジなし)。
(b) 端の四極のフリンジ: (a) の前後に ttfrin (±K1) を掛けたものと、追跡の全体 (TrackSetup の 1 要素)。
(c) CALC: v2 の CALC の写像 (フリンジを切ったもの・入れたもの) と、独立な積分・追跡。行列も、差分のヤコビアンと比べる。
(d) F1 つき (FRINGE = 3) の、積分した K1 の配り方: 追跡の断片の K1 の和と、K64 の CALC の配り方の和。

磁石: ASTRID2 の BH (L = 0.85 m、ANGLE = 0.523599、K1/L = −1.6782 m⁻²、E1 = E2 = 0)。入口の座標は δ = 2% の閉軌道 (リングの中の値)。
独立な積分は pysad/tests/script_tests/_u1_indep.py (pysad・SAD のコードを使わない。DOP853、rtol 1e-13)。

使い方: py -3.12 physics_guide/scripts/bend_10_k1_bend_exact_and_fringe.py   (出力は physics_guide/outputs/bend_10_k1_bend_exact_and_fringe.out.txt)
"""
import io
import math
import os
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'pysad', 'tests', 'script_tests'))
os.environ.setdefault('PYSAD_QUIET', '1')
warnings.simplefilter('ignore')
import numpy as np

import _u1_indep as U
from pysad import compat
from pysad import lattice as LT
from pysad import track6 as T6
from pysad.trksetup import TrackSetup, state_out

OUT = os.path.join(HERE, '..', 'outputs', 'bend_10_k1_bend_exact_and_fringe.out.txt')
lines = []


def out(s=''):
    lines.append(s)
    print(s)


compat.set_mode('v2')
DELTA = 0.02
src = io.open(os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_01.sad'), encoding='utf8', errors='replace').read()
st, _ffs = TrackSetup.from_source(src, 'RING', rad=False, rfsw=False, alost=0.1)
loc = [i for i, e in enumerate(st.els) if str(getattr(e, 'name', '')) == 'BH'][0] + 1
el = st.els[loc - 1]
L, ang, k = float(el.L), float(el.ANGLE), float(el.K1)        # pysad の el.K1 は長さあたり (K1/L)
rho0 = L / ang
p = 1.0 + DELTA
c1 = st.closed_orbit_dp(loc, DELTA)
field = U.make_field('log', rho0, k)


def exact(c):
    """独立な積分 (本体だけ)。c = (x, px, y, py) (px・py は p0 で割った正準運動量)"""
    o = U.sector_map(field, rho0, ang, p, (c[0], c[1] / p, c[2], c[3] / p))
    return np.array([o[0], o[1] * p, o[2], o[3] * p])


def track(c):
    tr = st.make_run(np.atleast_2d(c), alost=1e30, zlost=1e30)
    with np.errstate(all='ignore'):
        tr.segment(loc, loc + 1)
    return state_out(tr.S, tr.n)[0].copy()


def manual(c, fringe):
    """追跡の関数を手で並べた写像 (端の薄い写像は E1 = E2 = 0 で y = 0 の軌道には効かない)。fringe: 両端の ttfrin を掛けるか"""
    m = T6._BendI()
    m.rhob = m.rho0 = rho0
    m.lin = False
    m.dp = c[5]
    m.p = 1.0 + c[5]
    m.rhoe = m.rhob * m.p
    cc = np.array(c, dtype=float)
    cc[1] /= m.p
    cc[3] /= m.p

    class P:
        pass
    if fringe:
        q = P()
        q.c = cc
        T6._ttfrin4(q, k * L, L)
    m.xi, m.pxi, m.yi, m.pyi, m.zi = cc[0], cc[1], cc[2], cc[3], cc[4]
    nd = 1 + int(abs(ang / 1e-3))
    aln, akx, phn = L / nd, k * L / nd, ang / nd
    ak0 = al0 = ph0 = 0.0
    for _n in range(nd):
        T6._tbendiinit(m, akx, aln)
        T6._tbendicorr(m, (akx + ak0) * 0.5, (aln + al0) * 0.5, (phn + ph0) * 0.5)
        ak0, al0, ph0 = akx, aln, phn
        T6._tbendibody(m, aln)
    T6._tbendicorr(m, ak0 * 0.5, al0 * 0.5, ph0 * 0.5)
    cc = np.array([m.xi, m.pxi, m.yi, m.pyi, m.zi, c[5]])
    if fringe:
        q = P()
        q.c = cc
        T6._ttfrin4(q, -k * L, L)
    return np.array([cc[0], cc[1] * m.p, cc[2], cc[3] * m.p]), nd


def calc(c, fringe):
    compat.set_bend_k1_fringe_calc(None if fringe else False)
    try:
        co, M = LT._bend_k1_cod_matrix(el, np.array(c, dtype=float))
    finally:
        compat.set_bend_k1_fringe_calc(None)
    return np.array(co)[:4], np.array(M)[:4, :4]


def jac(f, c, h=1e-6):
    J = np.zeros((4, 4))
    for i in range(4):
        a = np.array(c, dtype=float)
        b = a.copy()
        a[i] += h
        b[i] -= h
        J[:, i] = (f(a) - f(b)) / (2 * h)
    return J


out('K1 ≠ 0 の偏向磁石 1 台: ASTRID2 の BH (L = %.4f m、ANGLE = %.6f、K1/L = %.4f /m²、ρ0 = %.4f m)、δ = %+.2f%%' % (L, ang, k, rho0, DELTA * 100))
out('入口の座標 (δ の閉軌道): x = %.6e m、px = %.6e、y = py = 0' % (c1[0], c1[1]))
e0 = exact(c1[:4])
m0, nd = manual(c1, False)
m1, _ = manual(c1, True)
t0 = track(c1)[:4]
out('')
out('(a) 本体 (スライス %d 個の C(ℓ/2) B(ℓ) C(ℓ/2)、フリンジなし) − 独立な積分: Δx = %+.2e m、Δpx = %+.2e' % (nd, m0[0] - e0[0], m0[1] - e0[1]))
out('(b) 追跡の全体 − 独立な積分: Δx = %+.3e m、Δpx = %+.3e   (両端の四極のフリンジの分)' % (t0[0] - e0[0], t0[1] - e0[1]))
out('    追跡の全体 − (本体の前後に ttfrin を掛けたもの): Δx = %+.1e m、Δpx = %+.1e' % (t0[0] - m1[0], t0[1] - m1[1]))
a_in = k / 4 / p * c1[0] ** 2
a_out = -k / 4 / p * e0[0] ** 2
out('    フリンジの大きさ a = ±K1 x²/(4L(1 + δ)): 入口 (x = %.3e m) %+.3e、出口 (x = %.3e m、px = %.3e) %+.3e' % (c1[0], a_in, e0[0], e0[1], a_out))
out('    出口のフリンジの 1 次の式 Δpx = −a px = %+.3e、Δx = a x/3 = %+.3e m (入口の分は本体を通って出口に伝わるので、単純な和にはならない)' % (-a_out * e0[1], a_out * e0[0] / 3))
c_off, M_off = calc(c1, False)
c_on, M_on = calc(c1, True)
out('(c) v2 の CALC の写像 (フリンジを切る) − 独立な積分: Δx = %+.2e m、Δpx = %+.2e' % (c_off[0] - e0[0], c_off[1] - e0[1]))
out('    v2 の CALC の写像 (フリンジを入れる = 既定) − 追跡の全体: Δx = %+.1e m、Δpx = %+.1e' % (c_on[0] - t0[0], c_on[1] - t0[1]))
Je = jac(exact, c1[:4])
Jt = jac(lambda v: track(np.concatenate([v, c1[4:]]))[:4], c1[:4], h=1e-7)
out('    x 面の行列: CALC (フリンジを切る) − 独立な積分のヤコビアン、最大 %.1e' % np.max(np.abs(M_off[:2, :2] - Je[:2, :2])))
out('    x 面の行列: CALC (フリンジを切る) − 追跡のヤコビアン、最大 %.1e   (K64 の CALC と追跡の食い違い。B345)' % np.max(np.abs(M_off[:2, :2] - Jt[:2, :2])))
out('    x 面の行列: CALC (既定) − 追跡のヤコビアン、最大 %.1e' % np.max(np.abs(M_on[:2, :2] - Jt[:2, :2])))
out('    y 面の行列: CALC (フリンジを切る) − 追跡のヤコビアン、最大 %.1e、CALC (既定) − 追跡のヤコビアン、最大 %.1e' % (
    np.max(np.abs(M_off[2:, 2:] - Jt[2:, 2:])), np.max(np.abs(M_on[2:, 2:] - Jt[2:, 2:]))))
out('')
out('(d) F1 つき (FRINGE = 3) のとき、積分した K1 の配り方 (この磁石に F1 を足した場合の、式の値)')
out('    F1 [m]   al/al0 − 1      追跡の K1 の和/K1 − 1   K64 の CALC の和/K1 − 1   ΔK1L (CALC − 追跡)')
for f1 in (0.05, 0.1, 0.2):
    al = L - 2 * (ang * f1) ** 2 / 48.0 / L           # alcorr (E1 = E2 = 0 では sin の比が 1)
    fs = 0.5 * f1 + 0.5 * f1
    rbc = 1.0 - fs / L
    sum_calc = (al * rbc + fs) / L                    # Σ alx / al0 (alx の和 = al·rbc + fs)
    sum_trk = 1.0                                     # Σ alx / al (alx の和 = al)
    out('    %.2f     %+.3e     %+.1e              %+.3e              %+.2e' % (f1, al / L - 1, sum_trk - 1, sum_calc - 1, (sum_calc - 1) * k * L))
io.open(OUT, 'w', encoding='utf8', newline='\n').write('\n'.join(lines) + '\n')
