# -*- coding: utf-8 -*-
"""要素ごとの 6×6 の行列を、CALC6D・Emittance[] の経路 (calc6d._turn。放射なし) と、追跡の写像の差分のヤコビアン (13 粒子) で比べる。
閉軌道でなく、ずれた初期値 (x・y・z・δ) から出た 1 本の軌道の上で、要素ごとに比べる (どの軌道の上でも、行列は写像の微分のはず)。
RFSW ON・RAD OFF (RFSW OFF の追跡は z を追わないので、RFSW ON で比べる)。z の行・δ の列 (行路長・速度の項) の整合を見る。
使い方: py -3.12 check_calc6d_vs_tracking_jacobian_6d.py <astrid2|mpw|kekls|パス> [v2|k64] [x0] [y0] [δ]
環境変数 CHK_RAD=1 で放射つき (RAD ON・NOFLUC の追跡と、放射を入れた行列 T + D)。そのとき δ の行も比べる。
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
from pysad import calc6d as C6
from pysad.emit6d import _Phys
from pysad.trksetup import TrackSetup, state_out

RINGS = {'astrid2': (os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_01.sad'), 'RING'),
         'mpw': (os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_02_id.sad'), 'RINGMPW'),
         'kekls': (os.path.join(ROOT, 'pysad', 'tests', 'kek-ls_v03_12.lat'), 'RING')}
case = sys.argv[1]
mode = sys.argv[2] if len(sys.argv) > 2 else 'v2'
x0 = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-3
y0 = float(sys.argv[4]) if len(sys.argv) > 4 else 5e-4
d0 = float(sys.argv[5]) if len(sys.argv) > 5 else 5e-3
compat.set_mode(mode)
path, line = RINGS.get(case, (case, 'RING'))
src = io.open(path, encoding='utf8', errors='replace').read()
RAD = os.environ.get('CHK_RAD') == '1'
st, ffs = TrackSetup.from_source(src, line, rad=RAD, rfsw=True, alost=0.1)
els = st.els
p0 = float(ffs.momentum())
ph = _Phys(p0, float(st.circ))          # (運動量 [eV/c]、周長 [m])。周長は、HARM で決まる空洞の波数 ω0·HARM/c に要る
c0 = np.array([x0, 0.0, y0, 0.0, 1e-3, d0])
h = np.array([1e-7, 1e-7, 1e-7, 1e-7, 1e-6, 1e-7])
c = np.tile(c0, (13, 1))
for k in range(6):
    c[1 + 2 * k, k] += h[k]
    c[2 + 2 * k, k] -= h[k]
tr = st.make_run(c, alost=1e30, zlost=1e30)
print('%s (%s)、モード %s、p0 = %.4g eV/c、初期値 (x, px, y, py, z, δ) = %s、要素数 %d、放射 %s' % (os.path.basename(path), line, mode, p0, np.array2string(c0, precision=4), len(els), 'ON (NOFLUC)' if RAD else 'OFF'))


def diffs(s):
    return np.array([s[1 + 2 * k, :6] - s[2 + 2 * k, :6] for k in range(6)]).T


S0 = state_out(tr.S, tr.n).copy()
bytype = {}
byname = {}
nskip = 0
for i in range(1, st.nlat):
    with np.errstate(all='ignore'):
        tr.segment(i, i + 1)
    S1 = state_out(tr.S, tr.n).copy()
    J = diffs(S1) @ np.linalg.inv(diffs(S0))
    el = els[i - 1]
    cin = S0[0].copy()
    try:
        with np.errstate(all='ignore'):
            s6 = C6._turn([el], cin.copy(), ph, trf0=float(st.trf0), rfsw=True, radcod=RAD, radiation=RAD)
        T = np.array(s6.T) + (np.array(s6.D) if RAD else 0.0)          # 放射つきの全体の行列は T + D
        co = np.array(s6.cod)
        e = np.abs(T - J)
        v = bytype.setdefault(type(el).__name__, [0, 0.0, 0.0, 0.0, 0.0, 0.0])
        v[0] += 1
        v[1] = max(v[1], float(e[:4, :4].max()))            # 4×4
        v[2] = max(v[2], float(e[:4, 5].max()))             # δ の列 (x, px, y, py)
        v[3] = max(v[3], float(e[4, :].max()))              # z の行
        v[4] = max(v[4], float(np.abs(co[:4] - S1[0, :4]).max()))   # 出口の軌道 (x, px, y, py)
        v[5] = max(v[5], abs(float(co[4] - S1[0, 4])))      # 出口の z
        v.append(0.0) if len(v) < 7 else None
        v[6] = max(v[6], float(e[5, :].max()))              # δ の行 (放射つきのとき 0 でない)
        w = byname.setdefault((type(el).__name__, str(getattr(el, 'name', '?'))), [0, 0.0, 0.0, 0.0])
        w[0] += 1
        w[1] = max(w[1], float(e[:4, :4].max()))
        w[2] = max(w[2], float(e[:4, 5].max()))
        w[3] = max(w[3], float(e[4, :].max()))
    except Exception as ex:      # noqa
        nskip += 1
    S0 = S1
print('比べられなかった要素 %d' % nskip)
print('要素の種類ごとの最大 [4×4 の差、δ の列の差、z の行の差、出口の軌道 (x,px,y,py) の差、出口の z の差]:')
for tn, v in sorted(bytype.items(), key=lambda t: -max(t[1][1:4])):
    print('   %-12s ×%-5d %.2e   %.2e   %.2e   %.2e   %.2e   δ の行 %.2e' % (tn, v[0], v[1], v[2], v[3], v[4], v[5], v[6]))
print('δ の列・z の行の差の大きい要素 (名前ごと、上位 6) [4×4、δ の列、z の行]:')
for (tn, nm), w in sorted(byname.items(), key=lambda t: -max(t[1][2], t[1][3]))[:6]:
    g = lambda k: float(getattr([e for e in els if str(getattr(e, 'name', '')) == nm][0], k, 0.0) or 0.0)
    print('   %-10s %-10s ×%-4d %.2e   %.2e   %.2e   (L %.3f ANGLE %.4f K0 %.2e K1 %.3f E1 %.3f)' % (tn, nm, w[0], w[1], w[2], w[3], g('L'), g('ANGLE'), g('K0'), g('K1'), g('E1')))
