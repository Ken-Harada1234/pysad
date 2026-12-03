# -*- coding: utf-8 -*-
"""誤差つきの KEK-LS (v03_68。3 GeV、570.72 m。乱数の誤差 × 倍率、補正なし。垂直の COD と x–y の結合がある) で、
要素ごとの CALC の 4×4 の行列と追跡の差分のヤコビアンを比べる。v2 (B345 あり・なし) と k64。RFSW・RAD OFF、δ = 0。
台本は pysad/tests/script_tests/test_v24_H3_qcod_robust.py の _script(倍率) (example/kek_ls の誤差のモジュール。SeedRandom[111])。
使い方: py -3.12 check_calc_vs_tracking_jacobian_4d_kekls_errors.py [倍率]
"""
import contextlib, io, os, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf8')
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'pysad', 'tests', 'script_tests'))
os.environ.setdefault('PYSAD_QUIET', '1')
import warnings
warnings.simplefilter('ignore')
import numpy as np
import test_v24_H3_qcod_robust as T
from pysad import compat
from pysad import lattice as LT
from pysad.ffscmd import run_sad_string
from pysad.trksetup import TrackSetup, state_out

scale = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0


def run(mode, fringe):
    compat.set_mode(mode)
    compat.set_bend_k1_fringe_calc(fringe)
    try:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            ffs, _ = run_sad_string(T._script(scale).replace('stop;', ''), out=io.StringIO(), cwd=os.path.join(T.KL, 'errors'))
        calc_tune = [float(v) for v in [l.split() for l in buf.getvalue().split('\n') if l.startswith('TUNE')][-1][1:3]] if 'TUNE' in buf.getvalue() else None
        st = TrackSetup.from_ffs(ffs, rad=False, rfsw=False, alost=0.1)
        els = st.els
        c0 = st.closed_orbit_dp(1, 0.0)
        h = 1e-7
        c = np.tile(c0, (9, 1))
        for k in range(4):
            c[1 + 2 * k, k] += h
            c[2 + 2 * k, k] -= h
        tr = st.make_run(c, alost=1e30, zlost=1e30)
        diffs = lambda s: np.array([s[1 + 2 * k, :4] - s[2 + 2 * k, :4] for k in range(4)]).T
        s0 = state_out(tr.S, tr.n).copy()
        worst = {}
        tot, totc = np.eye(4), np.eye(4)
        xmax = ymax = 0.0
        for i in range(1, st.nlat):
            with np.errstate(all='ignore'):
                tr.segment(i, i + 1)
            s1 = state_out(tr.S, tr.n).copy()
            jac = diffs(s1) @ np.linalg.inv(diffs(s0))
            el = els[i - 1]
            cin = s0[0].copy()
            xmax, ymax = max(xmax, abs(cin[0])), max(ymax, abs(cin[2]))
            with np.errstate(all='ignore'):
                m_el, _cout = LT._el_cod_step(el, cin.copy(), float(cin[5]))
            m4 = np.array(m_el)[:4, :4]
            tn = type(el).__name__
            worst[tn] = max(worst.get(tn, 0.0), float(np.max(np.abs(m4 - jac))))
            tot, totc = jac @ tot, m4 @ totc
            s0 = s1
        tunes = lambda m: sorted(set(round(abs(float(np.angle(e))) / 2 / np.pi, 9) for e in np.linalg.eigvals(m)))
        return worst, tunes(tot), tunes(totc), xmax, ymax, calc_tune
    finally:
        compat.set_bend_k1_fringe_calc(None)


print('誤差つきの KEK-LS (v03_68)、誤差の倍率 %.1f、δ = 0、RFSW・RAD OFF' % scale)
for mode, fr, lab in (('v2', None, 'v2 (今)'), ('v2', False, 'v2 (BEND の K1 の端のフリンジを CALC に入れない)'), ('k64', None, 'k64')):
    w, tt, tc, xm, ym, ct = run(mode, fr)
    top = sorted(w.items(), key=lambda t: -t[1])[:4]
    print('== %s: 軌道のずれ |x| %.2e・|y| %.2e m' % (lab, xm, ym))
    print('   要素の行列の差の最大: ' + ', '.join('%s %.2e' % kv for kv in top))
    print('   1 周の固有値の位相/2π: 追跡のヤコビアン (%.7f, %.7f)、CALC の要素の行列の積 (%.7f, %.7f)、差 (%+.2e, %+.2e)' % (tt[0], tt[1], tc[0], tc[1], tc[0] - tt[0], tc[1] - tt[1]))
