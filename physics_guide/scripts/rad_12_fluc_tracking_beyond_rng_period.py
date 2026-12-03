# -*- coding: utf-8 -*-
"""FLUC ON の追跡で、粒子数を増やして K64 の乱数の周期 (2^30) を超えて引いたときに、1 周の <δ²> がどうなるかを調べる (13 章 §6.4 の (8))。

リング: ASTRID2 (0.58 GeV、周長 45.7 m)。v2、RFSW ON・RAD・FLUC ON、設計軌道から広がり 0 で 1 周。粒子 1 個・1 周で約 6440 個の乱数を引く
(16.7 万粒子で周期 1 回ぶん)。粒子数 8 万・16 万・30 万・50 万を、乱数の 2 本の列 (A: 種を 8 で割った余りが 1・5、B: 3・7) で 1 回ずつ追跡し、
<δ²> を Emittance[] の経路の励起の行列 B の <δ δ> (偏向磁石 12 台ぶんの W の和。刻みの偏りは無い) で割る。水平のモードの不変量の増加の比も出す。

独立な標本なら、比は 1 のまわりに ±sqrt(2.1/粒子数) でばらつく。

使い方: py -3.12 physics_guide/scripts/rad_12_fluc_tracking_beyond_rng_period.py   (出力は physics_guide/outputs/ の同じ名前の .out.txt。30 分程度)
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

OUT = os.path.join(HERE, '..', 'outputs', 'rad_12_fluc_tracking_beyond_rng_period.out.txt')
lines = []


def out(s=''):
    lines.append(s)
    print(s)
    sys.stdout.flush()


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


def mode_x(T):
    w, V = np.linalg.eig(T)
    for j in range(6):
        v = V[:, j]
        n = v.conj() @ S6 @ v
        if n.imag > 0 and abs(v[0]) ** 2 + abs(v[1]) ** 2 > 0.5 * float(np.sum(np.abs(v) ** 2)):
            return v / math.sqrt(n.imag)
    raise RuntimeError('mode x not found')


compat.set_mode('v2')
st, ffs = TrackSetup.from_source(SRC, 'RING', rad=True, rfsw=True, fluc=True, alost=0.1)
ph = _Phys(float(ffs.momentum()), float(st.circ))
els = list(st.els)
B = np.array(C6._turn(els, np.zeros(6), ph, trf0=float(st.trf0), rfsw=True, radcod=True, radiation=True).B)
vx = mode_x(np.array(C6._turn(els, np.zeros(6), ph, trf0=float(st.trf0), rfsw=True, radcod=False, radiation=False).T))
jb = float((vx.conj() @ S6 @ B @ S6.T @ vx).real)
out('FLUC ON の追跡 (v2、ASTRID2 の 1 周) の <δ²> と、乱数の周期 2^30。粒子 1 個・1 周で引く乱数は約 6440 個')
out('  粒子数   乱数/2^30  統計の誤差   <δ²>/B: 列 A (種 20261205)  列 B (種 20261207)   モード x の <J> の増加/B: 列 A  列 B')
for n in (80000, 160000, 300000, 500000):
    r = []
    for seed in (20261205, 20261207):
        st.seed = None
        T6.RNG.restore(seed)
        tr = st.make_run(np.zeros((n, 6)), alost=1e30, zlost=1e30)
        with np.errstate(all='ignore'):
            tr.segment(1, len(els) + 1)
        c = np.cov(state_out(tr.S, tr.n)[:, :6].T)
        r.append((c[5, 5] / B[5, 5], float((vx.conj() @ S6 @ c @ S6.T @ vx).real) / jb))
    out('  %6d   %.2f       ±%.2f%%      %.4f                      %.4f               %.4f                      %.4f' % (
        n, n * 6440.0 / 2.0 ** 30, 100 * math.sqrt(2.1 / n), r[0][0], r[1][0], r[0][1], r[1][1]))
io.open(OUT, 'w', encoding='utf8', newline='\n').write('\n'.join(lines) + '\n')
