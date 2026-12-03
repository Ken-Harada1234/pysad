# -*- coding: utf-8 -*-
"""δ ≠ 0 の閉軌道のまわりで、要素ごとの CALC の転送行列 (Twiss の表の β・α・μ から作る 2×2) と、追跡の写像の差分のヤコビアン (9 粒子、刻み h) を比べる。
リングを選べる。要素の種類 (クラス) ごとに差の最大を出し、差の大きい要素の名前を上から並べる。RFSW・RAD OFF。結合なしの場合だけ。
使い方: py -3.12 check_calc_vs_tracking_jacobian_by_type.py <リング> [モード (v2|k64)] [δ]
  リング: astrid2 | kekls | ファイルのパス (LINE は RING)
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

RINGS = {'astrid2': os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_01.sad'),
         'kekls': os.path.join(ROOT, 'pysad', 'tests', 'kek-ls_v03_12.lat')}
ring = sys.argv[1]
mode = sys.argv[2] if len(sys.argv) > 2 else 'v2'
d = float(sys.argv[3]) if len(sys.argv) > 3 else 0.02
line = sys.argv[4] if len(sys.argv) > 4 else 'RING'
compat.set_mode(mode)
path = RINGS.get(ring, ring)
src = io.open(path, encoding='utf8', errors='replace').read()
lat = load_sad_string(src).build_lattice(line)
rows = lat.twiss_table(delta=d)
els = getattr(lat, 'elements', None) or lat.els
st, _ffs = TrackSetup.from_source(src, line, rad=False, rfsw=False, alost=0.1)
c0 = st.closed_orbit_dp(1, d)
h = 1e-7
c = np.tile(c0, (9, 1))
for k in range(4):
    c[1 + 2 * k, k] += h
    c[2 + 2 * k, k] -= h
tr = st.make_run(c, alost=1e30, zlost=1e30)
print('%s、モード %s、δ = %+.3f、要素数 %d (表 %d 行、ラティス %d 要素)、閉軌道 (x, px, y, py) = %s' % (
    os.path.basename(path), mode, d, st.nlat, len(rows), len(els), np.array2string(c0[:4], precision=6)))


def calc_mat(r1, r2, pl):
    b1, a1, m1 = getattr(r1, 'bet' + pl), getattr(r1, 'alf' + pl), getattr(r1, 'mu' + pl)
    b2, a2, m2 = getattr(r2, 'bet' + pl), getattr(r2, 'alf' + pl), getattr(r2, 'mu' + pl)
    dm = m2 - m1
    cs, sn = np.cos(dm), np.sin(dm)
    return np.array([[np.sqrt(b2 / b1) * (cs + a1 * sn), np.sqrt(b1 * b2) * sn],
                     [-((1 + a1 * a2) * sn + (a2 - a1) * cs) / np.sqrt(b1 * b2), np.sqrt(b1 / b2) * (cs - a2 * sn)]])


def diffs(s):
    return np.array([s[1 + 2 * k, :4] - s[2 + 2 * k, :4] for k in range(4)]).T


S0 = state_out(tr.S, tr.n).copy()
byname, bytype = {}, {}
tot = {'x': np.eye(2), 'y': np.eye(2)}
totc = {'x': np.eye(2), 'y': np.eye(2)}
xmax = 0.0
coup = 0.0
for i in range(1, st.nlat):
    with np.errstate(all='ignore'):
        tr.segment(i, i + 1)
    S1 = state_out(tr.S, tr.n).copy()
    J = diffs(S1) @ np.linalg.inv(diffs(S0))
    xmax = max(xmax, abs(S0[0, 0]), abs(S0[0, 2]))
    S0 = S1
    coup = max(coup, float(np.max(np.abs(J[0:2, 2:4]))), float(np.max(np.abs(J[2:4, 0:2]))))
    el = els[i - 1] if i - 1 < len(els) else None
    tn = type(el).__name__ if el is not None else '?'
    nm = str(rows[i].name)
    e = 0.0
    for pl, sl in (('x', slice(0, 2)), ('y', slice(2, 4))):
        Mc = calc_mat(rows[i - 1], rows[i], pl)
        tot[pl] = J[sl, sl] @ tot[pl]
        totc[pl] = Mc @ totc[pl]
        e = max(e, float(np.max(np.abs(Mc - J[sl, sl]))))
    v = bytype.setdefault(tn, [0, 0.0])
    v[0] += 1
    v[1] = max(v[1], e)
    w = byname.setdefault((tn, nm), [0, 0.0])
    w[0] += 1
    w[1] = max(w[1], e)
print('軌道のずれ |x|・|y| の最大 %.2e m、追跡のヤコビアンの x–y の結合の成分の最大 %.1e' % (xmax, coup))
print('要素の種類ごとの、CALC の行列 − 追跡のヤコビアン の成分の最大:')
for tn, v in sorted(bytype.items(), key=lambda t: -t[1][1]):
    print('   %-12s ×%-5d %.2e' % (tn, v[0], v[1]))
print('差の大きい要素 (名前ごと、上位 8):')
for (tn, nm), w in sorted(byname.items(), key=lambda t: -t[1][1])[:8]:
    print('   %-12s %-10s ×%-4d %.2e' % (tn, nm, w[0], w[1]))
for pl in ('x', 'y'):
    nu_t = np.arccos(np.clip(np.trace(tot[pl]) / 2, -1, 1)) / 2 / np.pi
    nu_c = np.arccos(np.clip(np.trace(totc[pl]) / 2, -1, 1)) / 2 / np.pi
    print('   %s: 1 周の行列のトレースから、追跡のヤコビアンの端数 %.6f、CALC の端数 %.6f、差 %+.2e' % (pl, nu_t, nu_c, nu_c - nu_t))
