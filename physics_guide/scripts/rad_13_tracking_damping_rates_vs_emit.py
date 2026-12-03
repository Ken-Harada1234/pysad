# -*- coding: utf-8 -*-
"""追跡 (RAD ON・NOFLUC、RFSW ON) の 1 周の写像から、3 つのモードの減衰 (1 周あたりの −ln|λ_k|) を出して、
Emittance[] の経路 (calc6d の 1 周の行列 T + D の固有値) と比べる (13 章 §6.4 の (9))。v2 と k64。

手順: 追跡の 1 周の写像の閉軌道をニュートン法で求め (13 粒子の中心差分のヤコビアン)、その点でのヤコビアンの固有値 λ_k から
a_k = −ln|λ_k| を出す。減衰の分配数は J_k = 4 a_k / (2 U0/E0) (2 U0/E0 は Emittance[] の経路の a_k の和)。

リング: ASTRID2 (0.58 GeV、周長 45.7 m。偏向磁石 12 台がすべて勾配つき)。K64 の追跡は、勾配つきの偏向磁石で放射のあとの曲率半径を
更新しない (docs/30 の B76) ので、水平の減衰がずれる。受け取ったままの K64 の gs で同じ 13 粒子を 1 周追跡して出した値を、定数で入れてある。
あわせて、rad_10 の水平のモードの励起の比 (追跡 / Emittance[]) と組み合わせて、追跡で作る平衡の水平エミッタンスの比
(励起の比 / 減衰の比) を出す (追跡を平衡まで回した値ではない)。

使い方: py -3.12 physics_guide/scripts/rad_13_tracking_damping_rates_vs_emit.py   (出力は physics_guide/outputs/ の同じ名前の .out.txt。数秒)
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

OUT = os.path.join(HERE, '..', 'outputs', 'rad_13_tracking_damping_rates_vs_emit.out.txt')
lines = []


def out(s=''):
    lines.append(s)
    print(s)
    sys.stdout.flush()


from pysad import compat
from pysad import calc6d as C6
from pysad.emit6d import _Phys
from pysad.trksetup import TrackSetup, state_out

SRC = io.open(os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_01.sad'), encoding='utf8', errors='replace').read()
H = np.array([1e-7, 1e-7, 1e-7, 1e-7, 1e-6, 1e-7])
# 受け取ったままの K64 の gs (RFSW・RAD・NOFLUC、NPARA = 1) で、k64 の追跡の閉軌道のまわりの同じ 13 粒子を 1 周追跡して、
# 同じ差分で作ったヤコビアンの固有値から出した a_k (z・y・x の順)。gs は放射の損失を RF の位相で補わないので、軌道は δ が 1e-5 ずれている
GS_DEC = (8.637619e-06, 5.316099e-06, 5.315143e-06)
# rad_10 の、水平のモードの不変量の 1 周あたりの増加の比 (追跡 / Emittance[] の B。乱数の 2 本の列の平均)
GROWTH_X = {'v2': 0.9969, 'k64': 1.1095}


def one_turn(st, pts):
    tr = st.make_run(np.array(pts, dtype=float), alost=1e30, zlost=1e30)
    with np.errstate(all='ignore'):
        tr.segment(1, len(st.els) + 1)
    return state_out(tr.S, tr.n)[:, :6].copy()


def stencil(c0):
    c = np.tile(c0, (13, 1))
    for k in range(6):
        c[1 + 2 * k, k] += H[k]
        c[2 + 2 * k, k] -= H[k]
    return c


def jac(S):
    return np.array([(S[1 + 2 * k] - S[2 + 2 * k]) / (2 * H[k]) for k in range(6)]).T


def decs(M):
    """(チューンの端数, −ln|λ|) を、チューンの小さい順 (z・y・x) に"""
    r = [(math.atan2(lam.imag, lam.real) / (2 * math.pi), -math.log(abs(lam))) for lam in np.linalg.eigvals(M) if lam.imag > 0]
    return sorted(r)


out('追跡の 1 周の写像の減衰 (−ln|λ|) と、Emittance[] の経路 (T + D の固有値)。ASTRID2 (0.58 GeV)、RFSW ON・RAD ON・NOFLUC')
NAMES = ('z', 'y', 'x')
for mode in ('v2', 'k64'):
    compat.set_mode(mode)
    st, ffs = TrackSetup.from_source(SRC, 'RING', rad=True, rfsw=True, fluc=False, alost=0.1)
    ph = _Phys(float(ffs.momentum()), float(st.circ))
    c0 = np.zeros(6)
    for it in range(10):
        S = one_turn(st, stencil(c0))
        d = np.linalg.solve(jac(S) - np.eye(6), -(S[0] - c0))
        c0 = c0 + d
        if np.abs(d).max() < 1e-14:
            break
    S = one_turn(st, stencil(c0))
    J = jac(S)
    s6 = C6._turn(list(st.els), c0.copy(), ph, trf0=float(st.trf0), rfsw=True, radcod=True, radiation=True)
    M = np.array(s6.T) + np.array(s6.D)
    dt, de = decs(J), decs(M)
    tot_t, tot_e = sum(a for _, a in dt), sum(a for _, a in de)
    out()
    out('%s モード: 追跡の閉軌道 (x, px, z, δ) = (%.3e, %.3e, %.3e, %.3e)、1 周後の残差 %.1e。|追跡のヤコビアン − (T + D)| の最大 %.1e' % (
        mode, c0[0], c0[1], c0[4], c0[5], np.abs(S[0] - c0).max(), np.abs(J - M).max()))
    for nm, (nt, at), (ne, ae) in zip(NAMES, dt, de):
        s = '  モード %s (チューンの端数 %.5f): a (追跡) %.6e、a (Emittance[]) %.6e、比 %.5f。分配数 J: 追跡 %.5f、Emittance[] %.5f' % (
            nm, nt, at, ae, at / ae, 4 * at / tot_e, 4 * ae / tot_e)
        if mode == 'k64':
            s += '。gs の追跡 a = %.6e (J = %.5f)' % (GS_DEC[NAMES.index(nm)], 4 * GS_DEC[NAMES.index(nm)] / tot_e)
        out(s)
    s = '  和: 追跡 %.6e (分配数の和 %.4f)、Emittance[] %.6e (= 2 U0/E0。和 4)。−(1/2) ln det: 追跡 %.6e、Emittance[] %.6e' % (
        tot_t, 4 * tot_t / tot_e, tot_e, -0.5 * math.log(np.linalg.det(J)), -0.5 * math.log(np.linalg.det(M)))
    if mode == 'k64':
        s += '。gs の追跡の和 %.6e (分配数の和 %.4f)' % (sum(GS_DEC), 4 * sum(GS_DEC) / tot_e)
    out(s)
    rx = dt[2][1] / de[2][1]
    out('  追跡で作る平衡の水平エミッタンス / Emittance[] の値 (計算値) = 励起の比 %.4f / 減衰の比 %.4f = %.3f' % (GROWTH_X[mode], rx, GROWTH_X[mode] / rx))
io.open(OUT, 'w', encoding='utf8', newline='\n').write('\n'.join(lines) + '\n')
