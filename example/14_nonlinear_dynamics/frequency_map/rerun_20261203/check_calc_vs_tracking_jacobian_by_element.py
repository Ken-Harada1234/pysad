# -*- coding: utf-8 -*-
"""δ ≠ 0 の閉軌道のまわりで、要素ごとの CALC の転送行列 (Twiss の表の β・α・μ から作る 2×2) と、
追跡の写像の差分のヤコビアン (9 粒子、刻み h) を比べ、どの要素で CALC と追跡がずれるかを出す。
ASTRID2 (0.58 GeV、45.7 m)、RFSW・RAD OFF。結合なしの場合だけ。
使い方: py -3.12 check_calc_vs_tracking_jacobian_by_element.py [モード (v2|k64)] [δ]
"""
import io, os, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf8')
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..'))
sys.path.insert(0, ROOT)
os.environ.setdefault('PYSAD_QUIET', '1')
import warnings
warnings.simplefilter('ignore')
import numpy as np
from pysad import compat
from pysad.parser import load_sad_string
from pysad.trksetup import TrackSetup, state_out

mode = sys.argv[1] if len(sys.argv) > 1 else 'v2'
d = float(sys.argv[2]) if len(sys.argv) > 2 else 0.02
compat.set_mode(mode)
src = io.open(os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_01.sad'), encoding='utf8', errors='replace').read()
lat = load_sad_string(src).build_lattice('RING')
rows = lat.twiss_table(delta=d)
names = [str(r.name) for r in rows]
st, _ffs = TrackSetup.from_source(src, 'RING', rad=False, rfsw=False, alost=0.1)
c0 = st.closed_orbit_dp(1, d)
h = 1e-7
c = np.tile(c0, (9, 1))
for k in range(4):
    c[1 + 2 * k, k] += h
    c[2 + 2 * k, k] -= h
tr = st.make_run(c, alost=1e30, zlost=1e30)
print('モード %s、δ = %+.3f、要素数 %d、表の行数 %d、閉軌道 (x, px, y, py) = %s' % (mode, d, st.nlat, len(rows), np.array2string(c0[:4], precision=6)))


def calc_mat(r1, r2, pl):
    b1, a1, m1 = getattr(r1, 'bet' + pl), getattr(r1, 'alf' + pl), getattr(r1, 'mu' + pl)
    b2, a2, m2 = getattr(r2, 'bet' + pl), getattr(r2, 'alf' + pl), getattr(r2, 'mu' + pl)
    dm = m2 - m1
    cs, sn = np.cos(dm), np.sin(dm)
    return np.array([[np.sqrt(b2 / b1) * (cs + a1 * sn), np.sqrt(b1 * b2) * sn],
                     [-((1 + a1 * a2) * sn + (a2 - a1) * cs) / np.sqrt(b1 * b2), np.sqrt(b1 / b2) * (cs - a2 * sn)]])


def diffs(s):
    return np.array([s[1 + 2 * k, :4] - s[2 + 2 * k, :4] for k in range(4)]).T      # 列 = 4 つの方向の差


S0 = state_out(tr.S, tr.n).copy()
by = {}
tot = {'x': np.eye(2), 'y': np.eye(2)}
totc = {'x': np.eye(2), 'y': np.eye(2)}
p = 1.0 + d
for i in range(1, st.nlat):
    with np.errstate(all='ignore'):
        tr.segment(i, i + 1)
    S1 = state_out(tr.S, tr.n).copy()
    J = diffs(S1) @ np.linalg.inv(diffs(S0))
    S0 = S1
    # 表の行 i−1 → i が要素 i (行 0 は始点)。追跡の座標と CALC の表は同じ規格化 (ドリフトの M12 が一致することで確かめた)
    for pl, sl in (('x', slice(0, 2)), ('y', slice(2, 4))):
        Jt = J[sl, sl].copy()
        Mc = calc_mat(rows[i - 1], rows[i], pl)
        tot[pl] = Jt @ tot[pl]
        totc[pl] = Mc @ totc[pl]
        nm = names[i] if i < len(names) else '?'
        e = Mc - Jt
        v = by.setdefault((nm, pl), [0, 0.0, 0.0, 0.0, 0.0])
        v[0] += 1
        for q, (a, b) in enumerate(((0, 0), (0, 1), (1, 0), (1, 1))):
            v[1 + q] = max(v[1 + q], abs(e[a, b]))
for pl in ('x', 'y'):
    top = sorted(((k, v) for k, v in by.items() if k[1] == pl), key=lambda t: -max(t[1][1:]))[:9]
    print('%s 面: CALC − 追跡のヤコビアン の要素ごとの最大 [名前 ×個数: M11, M12, M21, M22]' % pl)
    for k, v in top:
        print('   %-8s ×%-3d %.2e %.2e %.2e %.2e' % (k[0], v[0], v[1], v[2], v[3], v[4]))
    nu_t = np.arccos(np.trace(tot[pl]) / 2) / 2 / np.pi
    nu_c = np.arccos(np.trace(totc[pl]) / 2) / 2 / np.pi
    print('   1 周の行列のトレースから: 追跡のヤコビアンの端数 %.6f、CALC の端数 %.6f、差 (CALC − 追跡) %+.2e (端数は 0.5 で折り返す)' % (nu_t, nu_c, nu_c - nu_t))
