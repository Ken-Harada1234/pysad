# -*- coding: utf-8 -*-
"""K1 ≠ 0 の BEND の両端の、四極成分の非線形フリンジと CALC (docs/30 の B345)。

K64 の追跡 (tbendi.f) は、ANGLE ≠ 0・K1 ≠ 0 の BEND の入口と出口で、四極成分の非線形フリンジ ttfrin (nord = 4、±K1) を掛ける。
K64 の CALC・Emittance[] (tbende.f) にはそれが無い。設計軌道 (x = y = 0) ではフリンジは恒等なので設計の光学は同じだが、
動いた軌道 (δ ≠ 0 の閉軌道・COD) のまわりの線形化が、追跡の写像のヤコビアンと K1·x² の大きさで食い違う (チューンで δ² に比例)。
v2 は、CALC・Emittance[] に追跡と同じ条件 (DISFRIN = 0、FRINGE > −4、入口は FRINGE ≠ 2、出口は FRINGE ≠ 1) で入れる。k64 は K64 のまま。

F1 つき (FRINGE ≠ 0) の同じ BEND では、もう 1 つ別の違いがある (B346): K64 の CALC は積分した K1 を長さの補正の前の al0 で配るので、
設計軌道でも CALC と追跡が合わない。v2 は追跡と同じ al で配る。

リング: ASTRID2 (0.58 GeV、周長 45.7 m。複合機能の扇形の偏向磁石 BH 12 台: L = 0.85 m、30°、K1 L = −1.426)。δ = 2% の閉軌道のまわりで比べる。
追跡の側は、TrackSetup の 1 要素の区間の写像を 9 粒子 (刻み 1e-7) で差分したヤコビアン。CALC の側は、Twiss の表の β・α・μ から作った 2×2 の行列。
k64 の CALC のチューンは、受け取ったままの K64 の gs (2026-12-03 のパッチの前の sad1.exe) の値を固定する。
"""
import io
import math
import os

import numpy as np
import pytest

from pysad import compat
from pysad import lattice as LT
from pysad.parser import load_sad_string
from pysad.trksetup import TrackSetup, state_out

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'))
ASTRID = os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_01.sad')
BH_DEF = 'E1=0 E2=0)'           # BH = (L = 0.85 ANGLE = 0.523599 K1 = −1.6782·0.85 E1=0 E2=0) の末尾。試験はここにキーワードを足す
pytestmark = pytest.mark.skipif(not os.path.exists(ASTRID), reason='example/astrid/lattice/ASTRID2_v01_01.sad が無い (clone のリポジトリにだけある)')


def ring(opt=''):
    src = io.open(ASTRID, encoding='utf8', errors='replace').read()
    assert src.count(BH_DEF) == 1
    if opt == 'MULT':                 # BH を、同じ L・ANGLE・K1 の MULT に替える (MULT の ANGLE≠0 は BEND と同じ本体を通る)
        a = src.index('BEND', src.rindex(';', 0, src.index(BH_DEF)))
        return src[:a] + 'MULT' + src[a + 4:].replace(BH_DEF, ')', 1)
    return src.replace(BH_DEF, 'E1=0 E2=0 %s)' % opt)


DELTA = 0.02


@pytest.fixture
def v2():
    old = compat.mode()
    compat.set_mode('v2')
    yield
    compat.set_mode(old)


@pytest.fixture
def k64():
    old = compat.mode()
    compat.set_mode('k64')
    yield
    compat.set_mode(old)


def _calc_mat(r1, r2, pl):
    b1, a1, m1 = getattr(r1, 'bet' + pl), getattr(r1, 'alf' + pl), getattr(r1, 'mu' + pl)
    b2, a2, m2 = getattr(r2, 'bet' + pl), getattr(r2, 'alf' + pl), getattr(r2, 'mu' + pl)
    dm = m2 - m1
    cs, sn = math.cos(dm), math.sin(dm)
    return np.array([[math.sqrt(b2 / b1) * (cs + a1 * sn), math.sqrt(b1 * b2) * sn],
                     [-((1 + a1 * a2) * sn + (a2 - a1) * cs) / math.sqrt(b1 * b2), math.sqrt(b1 / b2) * (cs - a2 * sn)]])


def compare(opt='', delta=DELTA, h=1e-7):
    """今の互換モードで、δ の閉軌道のまわりの CALC の行列と追跡のヤコビアンを比べる。
    戻り: (BEND の行列の差の最大、(CALC の端数 x・y)、(追跡のヤコビアンの端数 x・y)、BEND の入口の |x| の最大)"""
    src = ring(opt)
    lat = load_sad_string(src).build_lattice('RING')
    rows = lat.twiss_table(delta=delta)
    st, _ffs = TrackSetup.from_source(src, 'RING', rad=False, rfsw=False, alost=0.1)
    c0 = st.closed_orbit_dp(1, delta)
    c = np.tile(c0, (9, 1))
    for k in range(4):
        c[1 + 2 * k, k] += h
        c[2 + 2 * k, k] -= h
    tr = st.make_run(c, alost=1e30, zlost=1e30)

    def diffs(s):
        return np.array([s[1 + 2 * k, :4] - s[2 + 2 * k, :4] for k in range(4)]).T

    s0 = state_out(tr.S, tr.n).copy()
    tot = {'x': np.eye(2), 'y': np.eye(2)}
    totc = {'x': np.eye(2), 'y': np.eye(2)}
    worst = 0.0
    xmax = 0.0
    for i in range(1, st.nlat):
        with np.errstate(all='ignore'):
            tr.segment(i, i + 1)
        s1 = state_out(tr.S, tr.n).copy()
        jac = diffs(s1) @ np.linalg.inv(diffs(s0))
        isbend = str(rows[i].name) == 'BH'
        if isbend:
            xmax = max(xmax, abs(s0[0, 0]))
        s0 = s1
        for pl, sl in (('x', slice(0, 2)), ('y', slice(2, 4))):
            mc = _calc_mat(rows[i - 1], rows[i], pl)
            tot[pl] = jac[sl, sl] @ tot[pl]
            totc[pl] = mc @ totc[pl]
            if isbend:
                worst = max(worst, float(np.max(np.abs(mc - jac[sl, sl]))))
    nu = lambda m: math.acos(np.trace(m) / 2) / 2 / math.pi
    return worst, (nu(totc['x']), nu(totc['y'])), (nu(tot['x']), nu(tot['y'])), xmax


# 受け取ったままの K64 の gs (2026-12-03 のパッチの前の sad1.exe) の CALC。台本: ASTRID2 の RING、CELL、NORFSW、NORAD、DP0 = ±0.02、Twiss["NX"・"NY", "$$$"]/2π の端数
GS_CALC = {-0.02: (0.194281616394087, 0.157233879586068), 0.02: (0.1968094537858525, 0.158842710015836)}


@pytest.mark.parametrize('opt', ['', 'FRINGE=1', 'FRINGE=2', 'E1=0.02 E2=0.03', 'MULT'])
def test_v2_calc_matches_tracking_jacobian(v2, opt):
    """v2: δ = 2% の閉軌道のまわりで、BEND の CALC の行列が追跡の写像のヤコビアンと合い、1 周のチューンも合う。
    FRINGE = 1・2 は、追跡が入口だけ・出口だけにフリンジを掛ける場合 (CALC も同じ側だけ)。'MULT' は、BH を同じ L・ANGLE・K1 の MULT に替えた場合。残りの差 (4e-7) は、追跡の端が薄い写像であること (B117)"""
    worst, nc, nt, xmax = compare(opt)
    assert xmax > 3e-3                       # 偏向磁石の入口の軌道のずれ (フリンジが効く大きさ)
    assert worst < 2e-6
    assert abs(nc[0] - nt[0]) < 2e-6 and abs(nc[1] - nt[1]) < 2e-5


def test_k64_calc_stays_as_k64(k64):
    """k64: CALC は K64 のまま (gs の CALC と同じ値)。追跡のヤコビアンとは BEND の行列が 9e-5 違い、チューンは 8e-4・1.6e-3 違う
    (厚い 6 極の線形化 B326 と、この BEND のフリンジ B345 の両方の分)"""
    worst, nc, nt, _x = compare('')
    assert abs(nc[0] - GS_CALC[0.02][0]) < 2e-7 and abs(nc[1] - GS_CALC[0.02][1]) < 2e-7
    assert 5e-5 < worst < 2e-4
    assert abs(nc[0] - nt[0]) > 5e-4 and abs(nc[1] - nt[1]) > 1e-3


def test_k64_calc_minus_delta(k64):
    lat = load_sad_string(ring()).build_lattice('RING')
    r = lat.twiss_table(delta=-0.02)[-1]
    assert abs(r.mux / 2 / math.pi % 1 - GS_CALC[-0.02][0]) < 2e-7
    assert abs(r.muy / 2 / math.pi % 1 - GS_CALC[-0.02][1]) < 2e-7


BITS = '''MOMENTUM = 3 GEV;
BEND B0 = (L=1 ANGLE=0.1) B1 = (L=1 ANGLE=0.1 K1=0.2) B2 = (L=1 ANGLE=0.1 K1=0.2 FRINGE=1) B3 = (L=1 ANGLE=0.1 K1=0.2 FRINGE=2)
     B4 = (L=1 ANGLE=0.1 K1=0.2 FRINGE=3) B5 = (L=1 ANGLE=0.1 K1=0.2 DISFRIN=1) B6 = (L=1 K1=0.2) B7 = (L=1 ANGLE=0.1 K1=0.2 F1=0.1 FRINGE=3);
LINE RING = (B0 B1 B2 B3 B4 B5 B6 B7);
'''


def _els(src, line='RING'):
    lat = load_sad_string(src).build_lattice(line)
    els = getattr(lat, 'elements', None) or lat.els
    return {str(getattr(e, 'name', '')): e for e in els}


def test_fringe_bits(v2):
    """旗: 8 = 入口、16 = 出口。条件は追跡 (tbendi.f) と同じ: DISFRIN = 0、FRINGE > −4、入口は FRINGE ≠ 2、出口は FRINGE ≠ 1。K1 = 0・ANGLE = 0 は 0"""
    e = _els(BITS)
    got = {k: LT._bend_k1_fringe_bits(e[k]) for k in ('B0', 'B1', 'B2', 'B3', 'B4', 'B5', 'B6', 'B7')}
    assert got == {'B0': 0, 'B1': 24, 'B2': 8, 'B3': 16, 'B4': 24, 'B5': 0, 'B6': 0, 'B7': 24}
    compat.set_mode('k64')
    try:
        assert all(LT._bend_k1_fringe_bits(e[k]) == 0 for k in got)
    finally:
        compat.set_mode('v2')


def test_three_code_paths_agree(v2):
    """CALC の 3 つの経路 (numba の核 elkern.k_bend、Python の lattice._bend_k1_cod_matrix、Emittance[] の Python の emit6d._tbende_core) が同じ写像・行列になる。
    旗を 0 にした結果との差は、両端のフリンジ (lattice._tqfrie_cod) を前後に掛けたものと同じ。軸上 (x = y = 0) では旗の有無で変わらない"""
    from pysad import emit6d as E6
    el = _els(ring())['BH']
    cod = np.array([4.0e-3, 1.5e-3, 1.0e-3, -0.5e-3, 0.0, 0.02])
    cf, mf = LT._bend_step_fast(el, cod)
    cp, mp = LT._bend_k1_cod_matrix(el, cod)
    st = E6._State(cod.copy(), E6._Phys(1e9, 1.0))
    E6._tbende_core(st, el, enarad=False)
    idx = np.ix_(range(4), range(4))
    assert np.max(np.abs(cf[:4] - cp[:4])) < 1e-13 and np.max(np.abs(mf[idx] - mp[idx])) < 1e-11
    assert np.max(np.abs(st.cod[:4] - cp[:4])) < 1e-13 and np.max(np.abs(st.T[idx] - mp[idx])) < 1e-11
    ak, al = float(el.K1) * float(el.L), float(el.L)
    compat.set_bend_k1_fringe_calc(False)
    try:
        assert LT._bend_k1_fringe_bits(el) == 0 and LT._bend_k1_fringe_cond(el) == 24
        c0, _m0 = LT._bend_k1_cod_matrix(el, LT._tqfrie_cod(cod, ak, al))
        want = LT._tqfrie_cod(c0, -ak, al)
        assert np.max(np.abs(want[:4] - cp[:4])) < 1e-14
        assert np.max(np.abs(c0[:4] - cp[:4])) > 1e-8                      # フリンジは実際に効いている
        on = np.array([0.0, 2.0e-3, 0.0, 0.0, 0.0, 0.02])
        a, ma = LT._bend_k1_cod_matrix(el, on)
        cf0, _mf0 = LT._bend_step_fast(el, cod)
        assert np.max(np.abs(cf0[:4] - LT._bend_k1_cod_matrix(el, cod)[0][:4])) < 1e-13      # 切ったときも numba の核と Python の経路が同じ
    finally:
        compat.set_bend_k1_fringe_calc(None)
    b, mb = LT._bend_k1_cod_matrix(el, on)
    # 入口が軸上なら入口のフリンジは恒等。出口は x ≠ 0 なので、出口の分だけ違う
    assert np.max(np.abs(LT._tqfrie_cod(a, -ak, al)[:4] - b[:4])) < 1e-14


def test_design_optics_unchanged(v2):
    """δ = 0 の設計の光学は、フリンジの有無で変わらない (設計軌道 x = y = 0 ではフリンジは恒等)"""
    lat = load_sad_string(ring()).build_lattice('RING')
    r1 = lat.twiss_table(delta=0.0)[-1]
    compat.set_bend_k1_fringe_calc(False)
    try:
        r0 = lat.twiss_table(delta=0.0)[-1]
    finally:
        compat.set_bend_k1_fringe_calc(None)
    assert abs(r1.mux - r0.mux) < 1e-12 and abs(r1.muy - r0.muy) < 1e-12
    assert abs(r1.betx - r0.betx) < 1e-11 and abs(r1.bety - r0.bety) < 1e-11


def test_mode_switch_with_same_lattice():
    """同じ Lattice で互換モード・切り替えを変えても、そのたびに正しい CALC になる (1 周の CALC の表にはモードに依らない条件だけを入れてある)。
    順序: v2 → k64 → v2 (フリンジを切る) → v2。k64 は gs の CALC の値、v2 のフリンジなしは修正の前の v2 の値 (0.197494, 0.159786)"""
    old = compat.mode()
    try:
        compat.set_mode('v2')
        lat = load_sad_string(ring()).build_lattice('RING')
        nu = lambda: tuple(v / 2 / math.pi % 1 for v in (lat.twiss_table(delta=DELTA)[-1].mux, lat.twiss_table(delta=DELTA)[-1].muy))
        a = nu()
        compat.set_mode('k64')
        b = nu()
        compat.set_mode('v2')
        compat.set_bend_k1_fringe_calc(False)
        c = nu()
        compat.set_bend_k1_fringe_calc(None)
        d = nu()
    finally:
        compat.set_bend_k1_fringe_calc(None)
        compat.set_mode(old)
    assert abs(b[0] - GS_CALC[0.02][0]) < 2e-7 and abs(b[1] - GS_CALC[0.02][1]) < 2e-7
    assert abs(c[0] - 0.197494) < 2e-6 and abs(c[1] - 0.159786) < 2e-6
    assert abs(a[0] - 0.197544) < 2e-6 and abs(a[1] - 0.160414) < 2e-6
    assert abs(a[0] - d[0]) < 1e-7 and abs(a[1] - d[1]) < 1e-7        # 閉軌道の反復の出発点が違うので、1e-9 の違いは出る


# ---- B346: F1 つき (FRINGE ≠ 0) の K1 ≠ 0 の BEND の、積分した K1 の配り方
# 受け取ったままの K64 の gs: BH に F1 = 0.05 FRINGE = 3 を足した ASTRID2、δ = 0、NORFSW・NORAD。
# CALC の端数 (Twiss["NX"・"NY", "$$$"]/2π) と、TrackParticles の 1 周の差分 (刻み 1e-5) のヤコビアンのトレースから出した端数
GS_F1_CALC = (0.179937051738775, 0.082507561134277)
GS_F1_TRACK = (0.1798980, 0.0830949)


def test_v2_f1_k1_bend_calc_matches_tracking(v2):
    """v2 (B346): F1 つきの K1 ≠ 0 の BEND でも、CALC の行列が追跡のヤコビアンと合う (δ = 0 で 1e-9、δ = 2% で 2e-6)。
    δ = 0 の CALC のチューンは、K64 の gs の TrackParticles から出したチューンと同じ"""
    worst, nc, nt, _x = compare('F1=0.05 FRINGE=3', delta=0.0)
    assert worst < 1e-9
    assert abs(nc[0] - nt[0]) < 1e-9 and abs(nc[1] - nt[1]) < 1e-9
    assert abs(nc[0] - GS_F1_TRACK[0]) < 5e-7 and abs(nc[1] - GS_F1_TRACK[1]) < 5e-7
    worst, nc, nt, _x = compare('F1=0.05 FRINGE=3', delta=DELTA)
    assert worst < 2e-6
    assert abs(nc[0] - nt[0]) < 5e-6 and abs(nc[1] - nt[1]) < 2e-5


def test_k64_f1_k1_bend_calc_stays_as_k64(k64):
    """k64: K64 のまま。設計軌道 (δ = 0) でも、CALC のチューンが追跡と (3.9e-5, 5.9e-4) 違う (gs の CALC と gs の TrackParticles の差と同じ)。
    原因は、CALC (tbende.f) が K1 を長さの補正の前の al0 で配り (akx = ak·alx/al0)、積分した K1 が al/al0 倍に減ること"""
    worst, nc, nt, _x = compare('F1=0.05 FRINGE=3', delta=0.0)
    assert abs(nc[0] - GS_F1_CALC[0]) < 2e-7 and abs(nc[1] - GS_F1_CALC[1]) < 2e-7
    assert abs(nt[0] - GS_F1_TRACK[0]) < 5e-7 and abs(nt[1] - GS_F1_TRACK[1]) < 5e-7
    assert 5e-5 < worst < 1e-4
    assert abs((nc[1] - nt[1]) - (GS_F1_CALC[1] - GS_F1_TRACK[1])) < 1e-6


def test_f1_without_fringe_flag_unchanged(v2):
    """FRINGE = 0 では F1 は効かない (K64 の仕様)。v2 の B346 の分岐にも入らず、F1 なしと同じ行列になる"""
    from pysad import emit6d as E6
    cod = np.array([2.0e-3, 1.0e-3, 0.5e-3, 0.2e-3, 0.0, 0.01])
    out = []
    for opt in ('', 'F1=0.05'):
        el = _els(ring(opt))['BH']
        st = E6._State(cod.copy(), E6._Phys(1e9, 1.0))
        E6._tbende_core(st, el, enarad=False)
        out.append((st.cod.copy(), st.T.copy()))
    assert np.max(np.abs(out[0][0] - out[1][0])) == 0.0 and np.max(np.abs(out[0][1] - out[1][1])) == 0.0


if __name__ == '__main__':
    import sys
    for mode in ('v2', 'k64'):
        compat.set_mode(mode)
        for opt in (sys.argv[1:] or ['', 'FRINGE=1', 'FRINGE=2', 'FRINGE=3']):
            try:
                w, nc, nt, xm = compare(opt)
            except Exception as e:      # noqa
                print('%s [%s]: %r' % (mode, opt, e))
                continue
            print('%s [%s]: BEND の行列の差 %.2e、CALC (%.6f, %.6f)、追跡 (%.6f, %.6f)、差 (%+.2e, %+.2e)、|x| %.2e' % (
                mode, opt, w, nc[0], nc[1], nt[0], nt[1], nc[0] - nt[0], nc[1] - nt[1], xm))
