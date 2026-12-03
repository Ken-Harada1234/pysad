# -*- coding: utf-8 -*-
"""K1 ≠ 0 の偏向磁石の両端の、四極成分の非線形フリンジによるチューンのずれ (12 章 §7.2)。

フリンジの写像を閉軌道 (x0, x0', y = 0) のまわりで線形化すると、x 面は [[1 + a, 0], [−κ, 1 − a]]、y 面は [[1 − a, 0], [−κ, 1 + a]]
(a = ±k x0²/(4(1 + δ))、κ = 2 a x0'/x0、k = K1/L、符号は入口 +・出口 −)。1 周の行列に挟むと、
  Δνx = Σ (a/2π) (βx x0'/x0 − αx)、Δνy = Σ (a/2π) (βy x0'/x0 + αy)        (和は偏向磁石の両端)
この式の値を、(1) フリンジを入れない CALC と入れた CALC の差、(2) 微小振幅の追跡のチューンとフリンジなしの CALC の差、と比べる。
リング: ASTRID2 (0.58 GeV、周長 45.7 m)。偏向磁石 BH (L = 0.85 m、30°、K1/L = −1.6782 m⁻²) 12 台。RFSW・RAD OFF。

使い方: py -3.12 physics_guide/scripts/opt_06_bend_k1_fringe_tune.py   (出力は physics_guide/outputs/opt_06_bend_k1_fringe_tune.out.txt)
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

from pysad import compat
from pysad.parser import load_sad_string
from pysad.trksetup import TrackSetup
from pysad.freqmap import frequency_map

OUT = os.path.join(HERE, '..', 'outputs', 'opt_06_bend_k1_fringe_tune.out.txt')
lines = []


def out(s=''):
    lines.append(s)
    print(s)


compat.set_mode('v2')
src = io.open(os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_01.sad'), encoding='utf8', errors='replace').read()
K = -1.6782                                   # K1/L [1/m²]
dps = [-0.02, -0.01, 0.01, 0.02]
st, _ffs = TrackSetup.from_source(src, 'RING', rad=False, rfsw=False, alost=0.1)
r = frequency_map(st, 2, x=[1e-6], y=[1e-6], dp=dps, nturn=1024)
out('K1 ≠ 0 の偏向磁石の両端の四極成分のフリンジによるチューンのずれ: ASTRID2 (0.58 GeV、45.7 m)、BH 12 台 (K1/L = %.4f /m²)' % K)
out('式: Δνx = Σ (a/2π)(βx x0\'/x0 − αx)、Δνy = Σ (a/2π)(βy x0\'/x0 + αy)、a = ±k x0²/(4(1 + δ)) (入口 +、出口 −)')
out('')
out('   δ      式 (Δνx, Δνy)            CALC の差 (フリンジあり − なし)   追跡 − CALC (フリンジなし)     偏向磁石の端の |x0| の最大 [mm]')
for j, d in enumerate(dps):
    lat = load_sad_string(src).build_lattice('RING')
    rows1 = lat.twiss_table(delta=d)
    compat.set_bend_k1_fringe_calc(False)          # フリンジを入れない CALC (K64 の tbende.f と同じ扱い)
    try:
        rows = lat.twiss_table(delta=d)
    finally:
        compat.set_bend_k1_fringe_calc(None)
    p = 1.0 + d
    sx = sy = 0.0
    xm = 0.0
    for i in range(1, len(rows)):
        if str(rows[i].name) != 'BH':
            continue
        for row, sgn in ((rows[i - 1], +1.0), (rows[i], -1.0)):      # 行 i−1 = 入口、行 i = 出口
            x0, xp = row.x_cod, row.px_cod / p
            a = sgn * K * x0 * x0 / (4.0 * p)
            # Twiss の表の β・α は (x, px/p0) の正準変数のもの。x' = px/p の幾何の変数では β_g = β p、α は同じ
            sx += a / (2 * math.pi) * (row.betx * p * xp / x0 - row.alfx)
            sy += a / (2 * math.pi) * (row.bety * p * xp / x0 + row.alfy)
            xm = max(xm, abs(x0))
    nu = lambda rw: (rw[-1].mux / 2 / math.pi % 1, rw[-1].muy / 2 / math.pi % 1)
    n1, n0 = nu(rows1), nu(rows)
    tx, ty = float(r.nux1[j]) % 1, float(r.nuy1[j]) % 1
    out('  %+.0f%%   (%+.3e, %+.3e)   (%+.3e, %+.3e)   (%+.3e, %+.3e)   %.2f' % (
        d * 100, sx, sy, n1[0] - n0[0], n1[1] - n0[1], tx - n0[0], ty - n0[1], xm * 1e3))
out('')
out('読み方: 3 つの列が同じなら、フリンジなしの CALC と追跡の差は、この式のフリンジの項で説明がつく。')
io.open(OUT, 'w', encoding='utf8', newline='\n').write('\n'.join(lines) + '\n')
