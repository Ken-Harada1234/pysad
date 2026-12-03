# -*- coding: utf-8 -*-
"""閉軌道のまわりで、要素ごとの CALC の 4×4 の行列 (lattice._el_cod_step が返す行列。x–y の結合つき) と、追跡の写像の差分のヤコビアンを比べる。

Twiss の表から 2×2 を作る方法 (check_calc_vs_tracking_jacobian_by_type.py) と違い、CALC の要素ごとの行列をそのまま使うので、
x–y の結合 (垂直のずれ・ロール・スキュー) があってもよい。CALC に渡す入口の軌道は、追跡の中心の粒子の座標 (要素ごとに同じ軌道の上で比べる)。
出口の軌道の差 (CALC の写像 − 追跡) も出す。RFSW・RAD OFF。差分は 9 粒子、刻み 1e-7。

使い方: py -3.12 check_calc_vs_tracking_jacobian_4d.py <場合> [モード (v2|k64)] [δ]
  場合: astrid2      ASTRID2 (0.58 GeV、45.7 m)
        astrid2_dy   同じリングの四極 QF3 (12 台) に DY = 0.3 mm (垂直の COD)
        astrid2_err  QF3 に DX = 0.2 mm・DY = 0.3 mm・ROTATE = 1 mrad、偏向磁石 BH (12 台) に ROTATE = 0.5 mrad・DY = 0.2 mm
        mpw          挿入光源 (MPW) つきの ASTRID2 (ASTRID2_v01_02_id.sad の RINGMPW)
        kekls        大きなリング A (KEK-LS。3 GeV、603.1 m)
        ファイルのパス (LINE は RING)
"""
import io
import os
import sys

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf8')
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..'))
sys.path.insert(0, ROOT)
os.environ.setdefault('PYSAD_QUIET', '1')
import warnings

warnings.simplefilter('ignore')
import numpy as np

from pysad import compat
from pysad import lattice as LT
from pysad.trksetup import TrackSetup, state_out

ASTRID = os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_01.sad')
QF3 = 'QF3 = ( L =0.1800 K1 =5.939500*0.1800 )'
BH = 'BH = (L = 0.8500 ANGLE = 0.523599 K1 = -1.678200*0.8500  E1=0 E2=0)'


def source(case):
    """(ラティスの台本、LINE の名前、表示の名前)"""
    rd = lambda p: io.open(p, encoding='utf8', errors='replace').read()
    if case == 'astrid2':
        return rd(ASTRID), 'RING', 'ASTRID2'
    if case in ('astrid2_dy', 'astrid2_err'):
        s = rd(ASTRID)
        assert s.count(QF3) == 1 and s.count(BH) == 1
        if case == 'astrid2_dy':
            return s.replace(QF3, QF3[:-1] + 'DY=0.0003 )'), 'RING', 'ASTRID2 + QF3 の DY = 0.3 mm'
        s = s.replace(QF3, QF3[:-1] + 'DX=0.0002 DY=0.0003 ROTATE=0.001 )').replace(BH, BH[:-1] + ' ROTATE=0.0005 DY=0.0002)')
        return s, 'RING', 'ASTRID2 + QF3 の DX・DY・ROTATE + BH の ROTATE・DY'
    if case == 'mpw':
        return rd(os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_02_id.sad')), 'RINGMPW', 'ASTRID2 + MPW'
    if case == 'kekls':
        return rd(os.path.join(ROOT, 'pysad', 'tests', 'kek-ls_v03_12.lat')), 'RING', '大きなリング A'
    return rd(case), 'RING', os.path.basename(case)


def compare(case, delta=0.0, h=1e-7):
    """今の互換モードで比べる。戻り: dict(bytype = {種類: [数, 行列の差の最大, 出口の軌道の差の最大]}, byname、tune_track・tune_calc (1 周の 4×4 の固有値の位相/2π)、xmax、ymax、label)"""
    src, line, label = source(case)
    st, _ffs = TrackSetup.from_source(src, line, rad=False, rfsw=False, alost=0.1)
    els = st.els
    c0 = st.closed_orbit_dp(1, delta)
    c = np.tile(c0, (9, 1))
    for k in range(4):
        c[1 + 2 * k, k] += h
        c[2 + 2 * k, k] -= h
    tr = st.make_run(c, alost=1e30, zlost=1e30)

    def diffs(s):
        return np.array([s[1 + 2 * k, :4] - s[2 + 2 * k, :4] for k in range(4)]).T

    s0 = state_out(tr.S, tr.n).copy()
    bytype, byname = {}, {}
    tot = np.eye(4)
    totc = np.eye(4)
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
            m_el, cout = LT._el_cod_step(el, cin.copy(), float(cin[5]))
        m4 = np.array(m_el)[:4, :4]
        em = float(np.max(np.abs(m4 - jac)))
        ec = float(np.max(np.abs(np.array(cout)[:4] - s1[0, :4])))
        tot = jac @ tot
        totc = m4 @ totc
        s0 = s1
        tn = type(el).__name__
        for key, dct in ((tn, bytype), ((tn, str(getattr(el, 'name', '?'))), byname)):
            v = dct.setdefault(key, [0, 0.0, 0.0])
            v[0] += 1
            v[1] = max(v[1], em)
            v[2] = max(v[2], ec)

    def tunes(m):
        return sorted(set(round(abs(float(np.angle(e))) / 2 / np.pi, 9) for e in np.linalg.eigvals(m)))

    return dict(bytype=bytype, byname=byname, tune_track=tunes(tot), tune_calc=tunes(totc), xmax=xmax, ymax=ymax, label=label, nel=len(els), c0=c0)


def main():
    case = sys.argv[1]
    mode = sys.argv[2] if len(sys.argv) > 2 else 'v2'
    d = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
    compat.set_mode(mode)
    r = compare(case, d)
    print('%s、モード %s、δ = %+.3f、要素数 %d、閉軌道 (x, px, y, py) = %s' % (r['label'], mode, d, r['nel'], np.array2string(r['c0'][:4], precision=6)))
    print('軌道のずれの最大 |x| %.2e m・|y| %.2e m' % (r['xmax'], r['ymax']))
    print('要素の種類ごとの最大 [行列の差 (CALC − 追跡のヤコビアン)、出口の軌道の差 (CALC の写像 − 追跡)]:')
    for tn, v in sorted(r['bytype'].items(), key=lambda t: -t[1][1]):
        print('   %-12s ×%-5d %.2e   %.2e' % (tn, v[0], v[1], v[2]))
    print('差の大きい要素 (名前ごと、上位 6):')
    for (tn, nm), w in sorted(r['byname'].items(), key=lambda t: -t[1][1])[:6]:
        print('   %-12s %-10s ×%-4d %.2e   %.2e' % (tn, nm, w[0], w[1], w[2]))
    tt, tc = r['tune_track'], r['tune_calc']
    print('1 周の 4×4 の行列の固有値の位相 / 2π: 追跡のヤコビアン %s、CALC %s' % (tt, tc))
    if len(tt) == len(tc):
        print('   差 (CALC − 追跡) %s' % ['%+.2e' % (a - b) for a, b in zip(tc, tt)])


if __name__ == '__main__':
    main()
