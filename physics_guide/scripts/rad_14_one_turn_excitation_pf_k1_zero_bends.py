# -*- coding: utf-8 -*-
"""勾配なしの偏向磁石のリング (PF、2.5 GeV) の 1 周の量子励起: 追跡 (RAD ON・FLUC ON) の共分散と、Emittance[] の経路の励起の行列 B を比べる
(13 章 §6.4 の (7))。v2 と k64。rad_10 (ASTRID2: 偏向磁石がすべて勾配つき) と対になる確認。

見ること:
  - 勾配なしの偏向磁石では、K64 の追跡 (k64 モード) も横の運動を励起する (B76 は勾配つきの偏向磁石だけ)。v2 と k64 が同じになる。
  - Emittance[] の B は、刻みの倍率 EMITDIV = 4 (v2 の既定) と 64 の 2 通りを出す。要素 1 台の B は刻みの 1 次で偏るが ((13.7e))、
    水平のモードの不変量の 1 周あたりの増加 (平衡エミッタンスを決める量) では 1 次の項が打ち消し合う ((13.7f))。

リング: example/pf/lattice/pf_2005_036nmrad.sad (周長 187 m)。RFSW ON、設計軌道から広がり 0 で 1 周。
追跡は粒子 30 万個 (引く乱数は周期 2^30 の 0.35 倍) を、K64 の乱数の 2 本の列 (A・B。rad_11) で 1 回ずつ。

使い方: py -3.12 physics_guide/scripts/rad_14_one_turn_excitation_pf_k1_zero_bends.py [粒子数 (既定 300000)]
        (出力は physics_guide/outputs/ の同じ名前の .out.txt。2 分程度)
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

OUT = os.path.join(HERE, '..', 'outputs', 'rad_14_one_turn_excitation_pf_k1_zero_bends.out.txt')
lines = []


def out(s=''):
    lines.append(s)
    print(s)
    sys.stdout.flush()


NPART = int(sys.argv[1]) if len(sys.argv) > 1 else 300000
PAIRS = ((0, 0), (0, 1), (1, 1), (0, 5), (1, 5), (5, 5), (4, 4), (4, 5))
NAME = {0: 'x', 1: 'px', 4: 'z', 5: 'δ'}
RUNS = (('A', 20261205), ('B', 20261207))

from pysad import compat
from pysad import calc6d as C6
from pysad.emit6d import _Phys
from pysad.trksetup import TrackSetup, state_out
import pysad.track6 as T6

SRC = io.open(os.path.join(ROOT, 'example', 'pf', 'lattice', 'pf_2005_036nmrad.sad'), encoding='utf8', errors='replace').read()
S6 = np.zeros((6, 6))
for _k in range(3):
    S6[2 * _k, 2 * _k + 1] = 1.0
    S6[2 * _k + 1, 2 * _k] = -1.0


def modes(T):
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


out('リング 1 周の量子励起 (勾配なしの偏向磁石のリング): 追跡 (FLUC ON) の共分散と、Emittance[] の経路の励起の行列 B')
out('PF (pf_2005_036nmrad、2.5 GeV、周長 187 m)、RFSW ON、設計軌道から広がり 0 で 1 周。粒子 %d 個の追跡を、乱数の 2 本の列 (A・B) で 1 回ずつ' % NPART)
out('統計の誤差の目安 (粒子 %d 個の分散): ±%.2f%% (1 回あたり)' % (NPART, 100 * math.sqrt(2.1 / NPART)))
for mode in ('v2', 'k64'):
    compat.set_mode(mode)
    st, ffs = TrackSetup.from_source(SRC, 'RING', rad=True, rfsw=True, fluc=True, alost=0.1)
    els = list(st.els)
    nb = sum(1 for e in els if type(e).__name__ == 'Bend' and float(getattr(e, 'ANGLE', 0.0)) != 0.0)
    nk = sum(1 for e in els if type(e).__name__ == 'Bend' and float(getattr(e, 'ANGLE', 0.0)) != 0.0 and float(getattr(e, 'K1', 0.0)) != 0.0)
    Bs = {}
    for ed in (4.0, 64.0):
        ph = _Phys(float(ffs.momentum()), float(st.circ), emidiv=ed)
        Bs[ed] = np.array(C6._turn(els, np.zeros(6), ph, trf0=float(st.trf0), rfsw=True, radcod=True, radiation=True).B)
    T0 = np.array(C6._turn(els, np.zeros(6), _Phys(float(ffs.momentum()), float(st.circ)), trf0=float(st.trf0), rfsw=True, radcod=False, radiation=False).T)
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
    out('%s モード (要素 %d 個。偏向磁石 %d 台、うち勾配つき %d 台)' % (mode, len(els), nb, nk))
    out('  成分     B (EMITDIV = 64)    B (EMITDIV = 4)/B (64)   追跡/B (64): 列 A・列 B・平均')
    for i, j in PAIRS:
        b64, b4 = Bs[64.0][i, j], Bs[4.0][i, j]
        out('  <%s %s>  %+.5e      %.4f                    %.4f・%.4f・%.4f' % (NAME[i], NAME[j], b64, b4 / b64, covs[0][i, j] / b64, covs[1][i, j] / b64, cm[i, j] / b64))
    md = modes(T0)
    for k, nm in ((0, 'x'), (2, 'z')):
        v, nu = md[k]
        j64, j4 = jmean(v, Bs[64.0]), jmean(v, Bs[4.0])
        jt = [jmean(v, c) for c in covs]
        out('  モード %s (チューンの端数 %.5f) の <J> の 1 周あたりの増加: B (64) %.5e、B (4)/B (64) = %.5f、追跡/B (64) = %.4f・%.4f・平均 %.4f' % (
            nm, abs(nu), j64, j4 / j64, jt[0] / j64, jt[1] / j64, (jt[0] + jt[1]) / 2.0 / j64))
io.open(OUT, 'w', encoding='utf8', newline='\n').write('\n'.join(lines) + '\n')
