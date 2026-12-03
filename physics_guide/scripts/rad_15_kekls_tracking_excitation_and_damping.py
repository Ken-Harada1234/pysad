# -*- coding: utf-8 -*-
"""大きなリング A (KEK-LS、3 GeV、周長 603 m。勾配つきの偏向磁石を含む低エミッタンスのリング) で、追跡と Emittance[] の経路の
減衰と量子励起を比べる (13 章 §6.4 の (9))。v2 と k64。rad_10・rad_13 (ASTRID2) と同じ手順。

  (a) 減衰: 追跡 (RAD ON・NOFLUC) の 1 周の写像の閉軌道でのヤコビアン (13 粒子の中心差分) の固有値から a_k = −ln|λ_k|。
      Emittance[] の側は T + D の固有値。
  (b) 励起: 追跡 (RAD ON・FLUC ON) で、設計軌道から広がり 0 で出した粒子の 1 周後の共分散から、水平・縦のモードの不変量の
      1 周あたりの増加を出し、Emittance[] の経路の励起の行列 B (EMITDIV = 64) の値と比べる。粒子は乱数の 2 本の列で 1 回ずつ。
  (c) 追跡で作る平衡の水平エミッタンス / Emittance[] の値 = 励起の比 / 減衰の比 (計算値)。

K64 の追跡は、勾配つきの偏向磁石で放射のあとの曲率半径を更新しない (docs/30 の B76)。

リング: pysad/tests/kek-ls_v03_12.lat (clone にだけある)。RFSW ON。

使い方: py -3.12 physics_guide/scripts/rad_15_kekls_tracking_excitation_and_damping.py [粒子数 (既定 100000)]
        (出力は physics_guide/outputs/ の同じ名前の .out.txt。20 分程度)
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
from numba import njit

OUT = os.path.join(HERE, '..', 'outputs', 'rad_15_kekls_tracking_excitation_and_damping.out.txt')
lines = []


def out(s=''):
    lines.append(s)
    print(s)
    sys.stdout.flush()


NPART = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
LAT = os.path.join(ROOT, 'pysad', 'tests', 'kek-ls_v03_12.lat')
if not os.path.exists(LAT):
    print('ラティスのファイルが無い:', LAT)
    sys.exit(0)

from pysad import compat
from pysad import calc6d as C6
from pysad.emit6d import _Phys
from pysad.trksetup import TrackSetup, state_out
import pysad.track6 as T6

SRC = io.open(LAT, encoding='utf8', errors='replace').read()
H = np.array([1e-7, 1e-7, 1e-7, 1e-7, 1e-6, 1e-7])
S6 = np.zeros((6, 6))
for _k in range(3):
    S6[2 * _k, 2 * _k + 1] = 1.0
    S6[2 * _k + 1, 2 * _k] = -1.0
P30 = 2 ** 30


@njit(cache=False)
def steps(s0, s1, nmax):
    s = s0 % 4294967296
    t = s1 % 4294967296
    for n in range(nmax):
        if s == t:
            return n
        s = (48828125 * s) % 4294967296
    return -1


def one_turn(st, pts):
    tr = st.make_run(np.array(pts, dtype=float), alost=1e30, zlost=1e30)
    with np.errstate(all='ignore'):
        tr.segment(1, len(st.els) + 1)
    return state_out(tr.S, tr.n)[:, :6].copy(), tr


def stencil(c0):
    c = np.tile(c0, (13, 1))
    for k in range(6):
        c[1 + 2 * k, k] += H[k]
        c[2 + 2 * k, k] -= H[k]
    return c


def jac(S):
    return np.array([(S[1 + 2 * k] - S[2 + 2 * k]) / (2 * H[k]) for k in range(6)]).T


def modes(M):
    """固有モードを {0: x, 1: y, 2: z} に分けて (v† S v = i に規格化した固有ベクトル, チューンの端数, −ln|λ|) を返す"""
    w, V = np.linalg.eig(M)
    res = {}
    for j in range(6):
        v = V[:, j]
        n = v.conj() @ S6 @ v
        if n.imag <= 0:
            continue
        v = v / math.sqrt(n.imag)
        k = int(np.argmax([abs(v[0]) ** 2 + abs(v[1]) ** 2, abs(v[2]) ** 2 + abs(v[3]) ** 2, abs(v[4]) ** 2 + abs(v[5]) ** 2]))
        res[k] = (v, math.atan2(w[j].imag, w[j].real) / (2 * math.pi), -math.log(abs(w[j])))
    return res


def jmean(v, cov):
    return float((v.conj() @ S6 @ cov @ S6.T @ v).real)


out('大きなリング A (KEK-LS、3 GeV): 追跡と Emittance[] の経路の、減衰と量子励起。RFSW ON')
NM = {0: 'x', 1: 'y', 2: 'z'}
for mode in ('v2', 'k64'):
    compat.set_mode(mode)
    # (a) 減衰
    st, ffs = TrackSetup.from_source(SRC, 'RING', rad=True, rfsw=True, fluc=False, alost=0.1)
    els = list(st.els)
    p0 = float(ffs.momentum())
    nb = [e for e in els if type(e).__name__ == 'Bend' and float(getattr(e, 'ANGLE', 0.0)) != 0.0]
    nk = [e for e in nb if float(getattr(e, 'K1', 0.0)) != 0.0]
    ang_k = sum(abs(float(e.ANGLE)) for e in nk)
    ang_a = sum(abs(float(e.ANGLE)) for e in nb)
    c0 = np.zeros(6)
    for it in range(12):
        S, _ = one_turn(st, stencil(c0))
        d = np.linalg.solve(jac(S) - np.eye(6), -(S[0] - c0))
        c0 = c0 + d
        if np.abs(d).max() < 1e-14:
            break
    S, _ = one_turn(st, stencil(c0))
    J = jac(S)
    ph = _Phys(p0, float(st.circ), emidiv=64.0)
    s6 = C6._turn(els, c0.copy(), ph, trf0=float(st.trf0), rfsw=True, radcod=True, radiation=True)
    M = np.array(s6.T) + np.array(s6.D)
    mt, me = modes(J), modes(M)
    tot_e = sum(me[k][2] for k in range(3))
    tot_t = sum(mt[k][2] for k in range(3))
    out()
    out('%s モード (要素 %d 個、周長 %.2f m。偏向磁石 %d 台、うち勾配つき %d 台: 偏向角の %.1f%%)' % (mode, len(els), float(st.circ), len(nb), len(nk), 100 * ang_k / ang_a))
    out('  (a) 減衰 a = −ln|λ| (1 周)。追跡の閉軌道の残差 %.1e、|追跡のヤコビアン − (T + D)| の最大 %.1e' % (np.abs(S[0] - c0).max(), np.abs(J - M).max()))
    for k in (0, 1, 2):
        out('    モード %s (チューンの端数 %.5f): 追跡 %.6e、Emittance[] %.6e、比 %.5f。分配数: 追跡 %.4f、Emittance[] %.4f' % (
            NM[k], abs(me[k][1]), mt[k][2], me[k][2], mt[k][2] / me[k][2], 4 * mt[k][2] / tot_e, 4 * me[k][2] / tot_e))
    out('    和: 追跡 %.6e (分配数の和 %.4f)、Emittance[] %.6e' % (tot_t, 4 * tot_t / tot_e, tot_e))
    rx = mt[0][2] / me[0][2]
    # (b) 励起
    st, ffs = TrackSetup.from_source(SRC, 'RING', rad=True, rfsw=True, fluc=True, alost=0.1)
    els = list(st.els)
    ph = _Phys(p0, float(st.circ), emidiv=64.0)
    B = np.array(C6._turn(els, np.zeros(6), ph, trf0=float(st.trf0), rfsw=True, radcod=True, radiation=True).B)
    T0 = np.array(C6._turn(els, np.zeros(6), ph, trf0=float(st.trf0), rfsw=True, radcod=False, radiation=False).T)
    m0 = modes(T0)
    gx, gz, dd = [], [], []
    ndraw = 0
    for seed in (20261205, 20261207):
        st.seed = None
        T6.RNG.restore(seed)
        s0 = int(T6.RNG.seed)
        tr = st.make_run(np.zeros((NPART, 6)), alost=1e30, zlost=1e30)
        with np.errstate(all='ignore'):
            tr.segment(1, len(els) + 1)
        c = np.cov(state_out(tr.S, tr.n)[:, :6].T)
        s1 = int(tr.rs[0]) if hasattr(tr, 'rs') else int(T6.RNG.seed)
        ndraw = steps(s0, s1, P30)
        gx.append(jmean(m0[0][0], c) / jmean(m0[0][0], B))
        gz.append(jmean(m0[2][0], c) / jmean(m0[2][0], B))
        dd.append(c[5, 5] / B[5, 5])
    out('  (b) 励起 (粒子 %d 個 × 乱数の 2 本の列。1 回に引いた乱数は周期 2^30 の %.2f 倍、粒子 1 個・1 周で %.0f 個。統計の誤差の目安 ±%.2f%%)' % (
        NPART, ndraw / P30, ndraw / NPART, 100 * math.sqrt(2.1 / NPART)))
    out('    <δ δ> の追跡/B = %.4f・%.4f、モード x の <J> の増加の追跡/B = %.4f・%.4f (平均 %.4f)、モード z = %.4f・%.4f' % (
        dd[0], dd[1], gx[0], gx[1], (gx[0] + gx[1]) / 2, gz[0], gz[1]))
    out('  (c) 追跡で作る平衡の水平エミッタンス / Emittance[] の値 (計算値) = 励起の比 %.4f / 減衰の比 %.4f = %.3f' % ((gx[0] + gx[1]) / 2, rx, (gx[0] + gx[1]) / 2 / rx))
io.open(OUT, 'w', encoding='utf8', newline='\n').write('\n'.join(lines) + '\n')
