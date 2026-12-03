# -*- coding: utf-8 -*-
"""フリンジ F1 つきの QUAD 1 台の放射損失 (出口の δ の変化) を、追跡 (RAD ON・NOFLUC) と Emittance[] の経路 (calc6d._turn、radcod) で比べる (B344)。
あわせて、線形の立ち上がりの模型の古典放射の積分 (軌道に沿って |B_perp|² を積分) とも比べる。
QUAD: L = 0.4 m、K1 (積分) = 0.8、3 GeV。入口の座標 x0・y0 (px = py = 0)。FRINGE = 3、F1 = 0・0.05・0.1・0.2。
古典放射: Δδ = −(2/3) r_e γ³ ∫ (B_perp/Bρ)² ds (1 + δ)² …の最低次。ここでは δ = 0、軌道は直線 (x = x0、y = y0) で近似し、勾配 g(s) = k·f(s)、
  f は長さ F1 の線形の立ち上がり (中心が硬い端の位置。∫f ds = L を保つ) とする。∫ f² ds = L − F1/3 (両端)。
使い方: py -3.12 physics_guide/scripts/rad_06_quad_f1_tracking_vs_emit.py   (v2 と k64 の両方を走らせ、出力を physics_guide/outputs/rad_06_quad_f1_tracking_vs_emit.out.txt に書く)
"""
import io, os, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf8')
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, ROOT)
os.environ.setdefault('PYSAD_QUIET', '1')
import warnings
warnings.simplefilter('ignore')
import numpy as np
from pysad import compat
from pysad import calc6d as C6
from pysad.emit6d import _Phys
from pysad.trksetup import TrackSetup, state_out

_lines = []
_print = print


def print(*a):          # 画面と出力ファイルの両方へ
    _lines.append(' '.join(str(x) for x in a))
    _print(*a)


for mode in ('v2', 'k64'):
    compat.set_mode(mode)
    RE, MC2, P0 = 2.8179403262e-15, 0.51099895e6, 3.0e9
    G0 = (1 + (P0 / MC2) ** 2) ** 0.5
    L, K1L = 0.4, 0.8
    k = K1L / L
    x0, y0 = 5e-3, 3e-3
    print('QUAD (L = %.1f m、K1 = %.1f、3 GeV)、入口 x = %.0f mm、y = %.0f mm、モード %s' % (L, K1L, x0 * 1e3, y0 * 1e3, mode))
    print('  F1 [m]   追跡の Δδ        Emittance[] の経路の Δδ   古典放射 (線形の立ち上がり、直線の軌道)   追跡/古典   Emit/古典   F1 = 0 との比 (追跡、Emit、式 1 − F1/3L)')
    base = {}
    for f1 in (0.0, 0.05, 0.1, 0.2):
        opt = '' if f1 == 0 else ' F1=%g FRINGE=3' % f1
        src = '''MOMENTUM = 3 GEV;
    DRIFT D1 = (L=0.5);
    QUAD Q1 = (L=%g K1=%g%s) QD = (L=0.4 K1=-0.8);
    BEND B1 = (L=1 ANGLE=0.2617993877991494);
    CAVI RF = (L=0 VOLT=3e6 FREQ=5e8 PHI=0);
    LINE RING = (12*(Q1 D1 B1 D1 QD D1 B1 D1) RF);
    ''' % (L, K1L, opt)
        st, ffs = TrackSetup.from_source(src, 'RING', rad=True, rfsw=True, alost=0.1)
        loc = [i for i, e in enumerate(st.els) if str(getattr(e, 'name', '')) == 'Q1'][0] + 1
        el = st.els[loc - 1]
        c0 = np.array([x0, 0.0, y0, 0.0, 0.0, 0.0])
        tr = st.make_run(c0[None, :], alost=1e30, zlost=1e30)
        with np.errstate(all='ignore'):
            tr.segment(loc, loc + 1)
        dt = state_out(tr.S, tr.n)[0][5]
        ph = _Phys(float(ffs.momentum()), float(st.circ))
        s6 = C6._turn([el], c0.copy(), ph, trf0=float(st.trf0), rfsw=True, radcod=True, radiation=True)
        de = float(np.array(s6.cod)[5])
        cl = -2.0 / 3.0 * RE * G0 ** 3 * k * k * (x0 * x0 + y0 * y0) * (L - f1 / 3.0)
        if f1 == 0:
            base = dict(t=dt, e=de)
        print('  %.2f     %.6e   %.6e             %.6e                              %.4f      %.4f      %.4f、%.4f、%.4f' % (
            f1, dt, de, cl, dt / cl, de / cl, dt / base['t'], de / base['e'], 1 - f1 / 3 / L))
io.open(os.path.join(HERE, '..', 'outputs', 'rad_06_quad_f1_tracking_vs_emit.out.txt'), 'w', encoding='utf8', newline='\n').write('\n'.join(_lines) + '\n')
