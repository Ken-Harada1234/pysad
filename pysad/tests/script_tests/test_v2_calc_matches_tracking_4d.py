# -*- coding: utf-8 -*-
"""v2 の CALC の要素ごとの行列が、追跡の写像の線形化 (差分のヤコビアン) と合うこと (docs/27 §7)。

K64 の CALC と追跡は別のルーチンで、設計軌道では合うが、ずれた閉軌道 (δ ≠ 0、COD、ロール) のまわりでは差が出る
(厚い 6 極の線形化 B326、K1 ≠ 0 の BEND の端の四極のフリンジ B345、ずれた BEND の入口の回転 B09 など)。v2 はそれらを直してあり、
CALC の 4×4 の行列 (lattice._el_cod_step) が、追跡の 1 要素の写像の差分 (9 粒子、刻み 1e-7) のヤコビアンと 1e-6 以内で合う。
この試験は、その整合がどの要素の種類でも保たれていることを見張る (新しい修正で CALC か追跡の片方だけを変えると落ちる)。

場合: ASTRID2 (0.58 GeV、周長 45.7 m) の (1) δ = 2%、(2) 四極に垂直のずれ (垂直の COD、6 極で x–y が結合)、(3) 四極と偏向磁石にずれとロール、
(4) 挿入光源 (MPW) つきの δ = 1%、(5) 6 極を K2・K3・K1 つきの厚い MULT に替えた δ = 2%。
6 次元 (CALC6D・Emittance[] の経路の行列。z の行・δ の列・空洞を含む) は、ずれた初期値から出た 1 本の軌道の上で比べる。RFSW・RAD OFF。CALC に渡す入口の軌道は追跡の中心の粒子の座標 (同じ軌道の上で比べる)。
"""
import io
import os

import numpy as np
import pytest

from pysad import compat
from pysad import lattice as LT
from pysad.trksetup import TrackSetup, state_out

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'))
ASTRID = os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_01.sad')
MPW = os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_02_id.sad')
QF3 = 'QF3 = ( L =0.1800 K1 =5.939500*0.1800 )'
BH = 'BH = (L = 0.8500 ANGLE = 0.523599 K1 = -1.678200*0.8500  E1=0 E2=0)'
SEXT = ' SEXT   SD      =(L =.15  K2 =-11.729486011842393 )\n        SF      =(L =.075 K2 =8.681418961367605 )'
MULT = ' MULT   SD      =(L =.15  K2 =-11.729486011842393 K3=30 )\n        SF      =(L =.075 K2 =8.681418961367605 K1=0.01 )'
pytestmark = pytest.mark.skipif(not (os.path.exists(ASTRID) and os.path.exists(MPW)), reason='example/astrid/lattice のラティスが無い (clone のリポジトリにだけある)')


def source(case):
    rd = lambda p: io.open(p, encoding='utf8', errors='replace').read()
    if case == 'mpw':
        return rd(MPW), 'RINGMPW'
    s = rd(ASTRID)
    assert s.count(QF3) == 1 and s.count(BH) == 1
    if case == 'dy':
        s = s.replace(QF3, QF3[:-1] + 'DY=0.0003 )')
    elif case == 'mult':              # 6 極を、K2・K3・K1 つきの厚い MULT に替える
        assert s.count(SEXT) == 1
        s = s.replace(SEXT, MULT)
    elif case == 'err':
        s = s.replace(QF3, QF3[:-1] + 'DX=0.0002 DY=0.0003 ROTATE=0.001 )').replace(BH, BH[:-1] + ' ROTATE=0.0005 DY=0.0002)')
    return s, 'RING'


def compare(case, delta, h=1e-7):
    """今の互換モードで比べる。戻り: ({要素の種類: 行列の差の最大}、1 周のチューンの差の最大、軌道のずれ |x|・|y| の最大)"""
    src, line = source(case)
    st, _ffs = TrackSetup.from_source(src, line, rad=False, rfsw=False, alost=0.1)
    c0 = st.closed_orbit_dp(1, delta)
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
        el = st.els[i - 1]
        cin = s0[0].copy()
        xmax, ymax = max(xmax, abs(cin[0])), max(ymax, abs(cin[2]))
        with np.errstate(all='ignore'):
            m_el, _cout = LT._el_cod_step(el, cin.copy(), float(cin[5]))
        m4 = np.array(m_el)[:4, :4]
        tn = type(el).__name__
        worst[tn] = max(worst.get(tn, 0.0), float(np.max(np.abs(m4 - jac))))
        tot, totc = jac @ tot, m4 @ totc
        s0 = s1
    tunes = lambda m: sorted(abs(float(np.angle(e))) / 2 / np.pi for e in np.linalg.eigvals(m))
    dnu = max(abs(a - b) for a, b in zip(tunes(totc), tunes(tot)))
    return worst, dnu, xmax, ymax


@pytest.fixture
def mode():
    old = compat.mode()
    yield compat.set_mode
    compat.set_mode(old)


# (場合、δ、軌道のずれの下限 x・y [m])。下限は、比べる軌道が実際にずれていることの確認
CASES = [('nominal', 0.02, 4e-3, 0.0), ('dy', 0.0, 0.0, 1e-3), ('err', 0.0, 1e-3, 5e-4), ('mpw', 0.01, 4e-3, 0.0), ('mult', 0.02, 4e-3, 0.0)]


@pytest.mark.parametrize('case,delta,xmin,ymin', CASES)
def test_v2_calc_matrix_is_tracking_jacobian(mode, case, delta, xmin, ymin):
    """v2: どの種類の要素でも、CALC の行列が追跡のヤコビアンと 1e-6 以内。1 周のチューンは 1e-5 以内 (実際の差は 6e-6 以下。docs/27 §7)"""
    mode('v2')
    worst, dnu, xmax, ymax = compare(case, delta)
    assert xmax >= xmin and ymax >= ymin
    assert max(worst.values()) < 1e-6, worst
    assert dnu < 1e-5


def test_k64_differs_as_k64(mode):
    """k64: K64 のまま。δ = 2% では厚い 6 極 (B326) と K1 ≠ 0 の BEND (B345) で 5e-5 以上、ずれとロールのある BEND では 1e-4 以上違う。
    (この差が k64 で消えたら、K64 の再現を崩している)"""
    mode('k64')
    worst, dnu, _x, _y = compare('nominal', 0.02)
    assert worst['Sextupole'] > 5e-5 and worst['Bend'] > 5e-5 and dnu > 5e-4
    worst, dnu, _x, _y = compare('err', 0.0)
    assert worst['Bend'] > 1e-4 and dnu > 5e-5


def compare6(case, x0=1e-3, y0=5e-4, d0=5e-3, rad=False):
    """6 次元: CALC6D・Emittance[] の経路の 6×6 の行列 (calc6d._turn、放射を切る) と、追跡の 6×6 の差分のヤコビアン (13 粒子)。
    ずれた初期値 (x0, 0, y0, 0, 1 mm, d0) から出た 1 本の軌道の上で、要素ごとに比べる。RFSW ON。
    rad=True は放射つき: 追跡は RAD ON・NOFLUC、行列は T + D (D = 放射による部分)。
    戻り: {要素の種類: (4×4 の差、δ の列の差、z の行の差、δ の行の差) の最大}"""
    from pysad import calc6d as C6
    from pysad.emit6d import _Phys
    src, line = source(case)
    st, ffs = TrackSetup.from_source(src, line, rad=rad, rfsw=True, alost=0.1)
    ph = _Phys(float(ffs.momentum()), float(st.circ))            # (運動量 [eV/c]、周長 [m])
    c0 = np.array([x0, 0.0, y0, 0.0, 1e-3, d0])
    h = np.array([1e-7, 1e-7, 1e-7, 1e-7, 1e-6, 1e-7])
    c = np.tile(c0, (13, 1))
    for k in range(6):
        c[1 + 2 * k, k] += h[k]
        c[2 + 2 * k, k] -= h[k]
    tr = st.make_run(c, alost=1e30, zlost=1e30)
    diffs = lambda s: np.array([s[1 + 2 * k, :6] - s[2 + 2 * k, :6] for k in range(6)]).T
    s0 = state_out(tr.S, tr.n).copy()
    worst = {}
    for i in range(1, st.nlat):
        with np.errstate(all='ignore'):
            tr.segment(i, i + 1)
        s1 = state_out(tr.S, tr.n).copy()
        jac = diffs(s1) @ np.linalg.inv(diffs(s0))
        el = st.els[i - 1]
        with np.errstate(all='ignore'):
            s6 = C6._turn([el], s0[0].copy(), ph, trf0=float(st.trf0), rfsw=True, radcod=rad, radiation=rad)
        e = np.abs(np.array(s6.T) + (np.array(s6.D) if rad else 0.0) - jac)
        tn = type(el).__name__
        w = worst.get(tn, (0.0, 0.0, 0.0, 0.0))
        worst[tn] = (max(w[0], float(e[:4, :4].max())), max(w[1], float(e[:4, 5].max())), max(w[2], float(e[4, :].max())), max(w[3], float(e[5, :].max())))
        s0 = s1
    return worst


def test_v2_6d_matrix_is_tracking_jacobian(mode):
    """v2: 6 次元の行列 (z の行・δ の列・空洞を含む) も、追跡のヤコビアンと 1e-6 以内 (実際は 3e-8 以下。docs/27 §7)。
    k64 は、厚い 6 極と K1 ≠ 0 の BEND の 4×4 が 1e-5 以上違う (K64 のまま)"""
    mode('v2')
    worst = compare6('nominal')
    assert 'Cavity' in worst and 'Bend' in worst and 'Sextupole' in worst
    assert max(max(v) for v in worst.values()) < 1e-6, worst
    assert max(worst['Cavity']) < 1e-9
    mode('k64')
    worst = compare6('nominal')
    assert worst['Sextupole'][0] > 1e-5 and worst['Bend'][0] > 5e-6


def test_v2_6d_matrix_with_radiation_is_tracking_jacobian(mode):
    """v2: 放射を入れた 6 次元の行列 (T + D) も、RAD ON・NOFLUC の追跡のヤコビアンと合う。放射だけが作る δ の行は 1e-8 以内 (実際は 1.2e-9)。
    k64 は、偏向磁石の δ の行が 3e-8 以上違う (Emittance[] の放射の扱いの K64 の誤り。v2 が直しているもの)"""
    mode('v2')
    worst = compare6('nominal', rad=True)
    assert max(max(v[:3]) for v in worst.values()) < 1e-6, worst
    assert max(v[3] for v in worst.values()) < 1e-8, worst
    mode('k64')
    worst = compare6('nominal', rad=True)
    assert worst['Bend'][3] > 3e-8
