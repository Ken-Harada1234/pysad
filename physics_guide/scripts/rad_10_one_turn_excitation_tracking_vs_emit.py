# -*- coding: utf-8 -*-
"""リング 1 周の量子励起: 追跡 (RAD ON・FLUC ON。設計軌道から広がり 0 で出した粒子の、1 周後の共分散) と、
Emittance[] の経路の 1 周の励起の行列 B (calc6d。K64 の tradke の訳) を比べる (13 章 §6.4)。v2 と k64。

リング: ASTRID2 (example/astrid/lattice/ASTRID2_v01_01.sad。0.58 GeV、周長 45.7 m。偏向磁石 12 台がすべて勾配つき)。RFSW ON。
あわせて、放射なしの 1 周の行列の固有モード (x・z) の不変量 J_k = |v_k† S X|² の、1 周あたりの平均の増加 <J_k> = v_k† S Σ S^T v_k を
追跡の共分散 Σ と B の両方から出す (平衡エミッタンスは、この増加を減衰率で割ったもの)。

K64 の追跡 (k64 モード) は、勾配つきの偏向磁石の中で、光子を出したあとの曲率半径を更新しない (docs/30 の B76) ので、
磁石の中で出た光子が横の運動を励起しない (rad_08)。1 周では、その分だけ B と食い違う。
参考に、受け取ったままの K64 の gs で同じ追跡 (20 万粒子、1 回) をした値を定数で入れてある。

使い方: py -3.12 physics_guide/scripts/rad_10_one_turn_excitation_tracking_vs_emit.py [粒子数 (既定 160000)]
        (出力は physics_guide/outputs/rad_10_one_turn_excitation_tracking_vs_emit.out.txt。既定で 15 分程度)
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

OUT = os.path.join(HERE, '..', 'outputs', 'rad_10_one_turn_excitation_tracking_vs_emit.out.txt')
lines = []


def out(s=''):
    lines.append(s)
    print(s)
    sys.stdout.flush()


NPART = int(sys.argv[1]) if len(sys.argv) > 1 else 160000
PAIRS = ((0, 0), (0, 1), (1, 1), (0, 5), (1, 5), (5, 5), (4, 4), (4, 5))
NAME = {0: 'x', 1: 'px', 4: 'z', 5: 'δ'}
# 受け取ったままの K64 の gs (RFSW・RAD・FLUC、SeedRandom[12345]、20 万粒子、設計軌道から 1 周) の共分散
GS = {(0, 0): 7.41402160943e-13, (0, 1): 3.82711997665e-14, (1, 1): 5.72081798838e-14, (0, 5): -4.2060585234e-13,
      (1, 5): 6.72150132450e-14, (5, 5): 6.39706749961e-12, (4, 4): 4.46613441657e-13, (4, 5): -1.4288353345e-12}
GS_N = 200000

from pysad import compat
from pysad import calc6d as C6
from pysad.emit6d import _Phys
from pysad.trksetup import TrackSetup, state_out
import pysad.track6 as T6

SRC = io.open(os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_01.sad'), encoding='utf8', errors='replace').read()
S6 = np.zeros((6, 6))
for _k in range(3):
    S6[2 * _k, 2 * _k + 1] = 1.0
    S6[2 * _k + 1, 2 * _k] = -1.0


def modes(T):
    """1 周の行列 T の固有ベクトル (v† S v = i に規格化)。{0: x, 1: y, 2: z} → (v, チューンの端数)"""
    w, V = np.linalg.eig(T)
    res = {}
    for j in range(6):
        v = V[:, j]
        n = v.conj() @ S6 @ v
        if n.imag <= 0:
            continue
        v = v / math.sqrt(n.imag)
        k = int(np.argmax([abs(v[0]) ** 2 + abs(v[1]) ** 2, abs(v[2]) ** 2 + abs(v[3]) ** 2, abs(v[4]) ** 2 + abs(v[5]) ** 2]))
        res[k] = (v, math.atan2(w[j].imag, w[j].real) / (2 * math.pi))
    return res


def jmean(v, cov):
    return float((v.conj() @ S6 @ cov @ S6.T @ v).real)


# K64 の乱数 (seed ← 48828125·seed mod 2^32) は、種を 8 で割った余りが 1・5 の列 (A) と 3・7 の列 (B) の 2 本だけで、どちらも周期 2^30。
# ASTRID2 の 1 周は粒子 1 個あたり約 6440 個の乱数を引くので、16 万粒子で周期のほぼ 1 回ぶん。粒子を増やしても同じ乱数列の繰り返しになる
# (rad_11)。そこで、列ごとに 16 万粒子の追跡を 1 回ずつ行い、別々に出す
RUNS = (('A (種 20261205、mod 8 = 5)', 20261205), ('B (種 20261207、mod 8 = 7)', 20261207))
out('リング 1 周の量子励起: 追跡 (FLUC ON) の共分散と、Emittance[] の経路の励起の行列 B')
out('ASTRID2 (0.58 GeV、周長 45.7 m)、RFSW ON、設計軌道から広がり 0 で 1 周。粒子 %d 個の追跡を、乱数の 2 本の列 (A・B) で 1 回ずつ' % NPART)
out('統計の誤差の目安 (粒子 %d 個の分散): ±%.2f%% (1 回あたり)' % (NPART, 100 * math.sqrt(2.1 / NPART)))
for mode in ('v2', 'k64'):
    compat.set_mode(mode)
    st, ffs = TrackSetup.from_source(SRC, 'RING', rad=True, rfsw=True, fluc=True, alost=0.1)
    ph = _Phys(float(ffs.momentum()), float(st.circ))
    els = list(st.els)
    B = np.array(C6._turn(els, np.zeros(6), ph, trf0=float(st.trf0), rfsw=True, radcod=True, radiation=True).B)
    T0 = np.array(C6._turn(els, np.zeros(6), ph, trf0=float(st.trf0), rfsw=True, radcod=False, radiation=False).T)
    covs = []
    for lab, seed in RUNS:
        st.seed = None
        T6.RNG.restore(seed)
        tr = st.make_run(np.zeros((NPART, 6)), alost=1e30, zlost=1e30)
        with np.errstate(all='ignore'):
            tr.segment(1, len(els) + 1)
        covs.append(np.cov(state_out(tr.S, tr.n)[:, :6].T))
    cm = (covs[0] + covs[1]) / 2.0
    out()
    out('%s モード (要素 %d 個)。追跡/B を、列 A・列 B・平均の順に' % (mode, len(els)))
    for i, j in PAIRS:
        s = '  <%s %s>: B %+.5e、追跡/B = %.4f・%.4f・平均 %.4f' % (NAME[i], NAME[j], B[i, j], covs[0][i, j] / B[i, j], covs[1][i, j] / B[i, j], cm[i, j] / B[i, j])
        if mode == 'k64':
            s += '。gs の追跡 %+.5e (gs/B = %.4f、gs/pysad の追跡の平均 = %.4f)' % (GS[(i, j)], GS[(i, j)] / B[i, j], GS[(i, j)] / cm[i, j])
        out(s)
    md = modes(T0)
    for k, nm in ((0, 'x'), (2, 'z')):
        v, nu = md[k]
        jt = [jmean(v, c) for c in covs]
        jb = jmean(v, B)
        out('  モード %s (チューンの端数 %.5f) の <J> の 1 周あたりの増加: B %.5e、追跡/B = %.4f・%.4f・平均 %.4f' % (
            nm, abs(nu), jb, jt[0] / jb, jt[1] / jb, (jt[0] + jt[1]) / 2.0 / jb))
# 参考: 周期を超えて乱数を引いた場合 (粒子 30 万個 = 周期の約 1.8 倍)。列 A の種 3 個、v2
compat.set_mode('v2')
st, ffs = TrackSetup.from_source(SRC, 'RING', rad=True, rfsw=True, fluc=True, alost=0.1)
ph = _Phys(float(ffs.momentum()), float(st.circ))
els = list(st.els)
B = np.array(C6._turn(els, np.zeros(6), ph, trf0=float(st.trf0), rfsw=True, radcod=True, radiation=True).B)
NBIG = 300000
rr = []
for seed in (20261205, 20262205, 20263205):
    st.seed = None
    T6.RNG.restore(seed)
    tr = st.make_run(np.zeros((NBIG, 6)), alost=1e30, zlost=1e30)
    with np.errstate(all='ignore'):
        tr.segment(1, len(els) + 1)
    rr.append(float(np.cov(state_out(tr.S, tr.n)[:, :6].T)[5, 5] / B[5, 5]))
out()
out('参考 (v2): 粒子 %d 個 (乱数は周期 2^30 の約 1.8 倍)、列 A の種 3 個の <δ δ> の追跡/B = %s' % (NBIG, '・'.join('%.4f' % r for r in rr)))
out('  (独立な標本なら、粒子 %d 個の統計の誤差は ±%.2f%%)' % (NBIG, 100 * math.sqrt(2.1 / NBIG)))
out()
out('gs の値は 1 回の追跡 (粒子 %d 個、SeedRandom[12345] = 列 A。乱数は周期の約 1.2 回ぶん)' % GS_N)
io.open(OUT, 'w', encoding='utf8', newline='\n').write('\n'.join(lines) + '\n')
