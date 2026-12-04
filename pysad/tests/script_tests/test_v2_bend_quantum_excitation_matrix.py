# -*- coding: utf-8 -*-
"""扇形の偏向磁石 1 台の量子励起の行列 B (出口の 2 次のモーメントの増加) を、閉じた式 (物理ガイド 13 章 §6.4 の (13.7d)) と比べる。

- Emittance[] の経路 (K64 の tradke の訳) は、1 刻みの励起を刻みの終わりに足すので、B が刻みの 1 次で小さい ((13.7e))。
  <px δ> の成分から刻みを決めると、ほかの成分の偏りが予想どおりになる。勾配なしの偏向磁石は、刻み数が EMITDIV に比例する。
- 追跡 (RAD ON・FLUC ON) の共分散は、v2 では閉じた式と合う。k64 は、勾配つきの偏向磁石で横の成分が出ない (docs/30 の B76)。

磁石は ASTRID2 の BH (0.58 GeV、L = 0.85 m、30°、K1 = −1.4265) と、同じ磁石で K1 = 0 にしたもの。設計軌道。
"""
import io
import math
import os

import numpy as np
import pytest

from pysad import calc6d as C6
from pysad import compat
from pysad.emit6d import _Phys
from pysad.trksetup import TrackSetup, state_out
import pysad.track6 as T6

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
LAT = os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_01.sad')
K1TXT = 'K1 = -1.678200*0.8500'
PAIRS = ((0, 0), (0, 1), (1, 1), (0, 5), (1, 5), (4, 4), (4, 5), (0, 4), (1, 4))

pytestmark = pytest.mark.skipif(not os.path.exists(LAT), reason='ASTRID2 のラティスが無い')


def _cs(K, t):
    if K > 0:
        w = math.sqrt(K)
        return math.cos(w * t), math.sin(w * t) / w
    w = math.sqrt(-K)
    return math.cosh(w * t), math.sinh(w * t) / w


def closed(h, k, L):
    """(13.7d) の B/W と、終点の応答の積 w_i(L) w_j(L)、積分 ∫ w_i w_j dt"""
    K = h * h + k
    C, S = _cs(K, L)
    a, b = h / K, h * h / K
    I = np.zeros((6, 6))
    I[0, 0] = a * a * (1.5 * L - 2 * S + S * C / 2)
    I[0, 1] = a * h * (1 - C) ** 2 / (2 * K)
    I[1, 1] = h * h * (L - S * C) / (2 * K)
    I[0, 5] = a * (L - S)
    I[1, 5] = h * (1 - C) / K
    I[5, 5] = L
    I[4, 5] = -b * (L * L / 2 - (1 - C) / K)
    I[4, 4] = b * b * (L ** 3 / 3 - 2 * (S - L * C) / K + (L - S * C) / (2 * K))
    I[0, 4] = -a * b * (L - S) ** 2 / 2
    I[1, 4] = -h * b * ((S - L * C) / K - (L - S * C) / (2 * K))
    I = I + np.triu(I, 1).T
    w = np.array([a * (1 - C), h * S, 0.0, 0.0, -b * (L - S), 1.0])
    return I / L, np.outer(w, w), I


def _setup(mode, k1zero=False):
    compat.set_mode(mode)
    src = io.open(LAT, encoding='utf8', errors='replace').read()
    assert src.count(K1TXT) == 1
    if k1zero:
        src = src.replace(K1TXT, 'K1 = 0')
    st, ffs = TrackSetup.from_source(src, 'RING', rad=True, rfsw=True, fluc=True, alost=0.1)
    loc = [i for i, e in enumerate(st.els) if str(getattr(e, 'name', '')) == 'BH'][0] + 1
    el = st.els[loc - 1]
    return st, ffs, loc, el, float(el.ANGLE) / float(el.L), float(el.K1), float(el.L)


def _emit_b(st, ffs, el, emidiv=None):
    ph = _Phys(float(ffs.momentum()), float(st.circ), emidiv=emidiv)
    return np.array(C6._turn([el], np.zeros(6), ph, trf0=float(st.trf0), rfsw=True, radcod=True, radiation=True).B)


def _track_cov(st, loc, n, seeds):
    covs = []
    for seed in seeds:
        st.seed = None
        T6.RNG.restore(seed)
        tr = st.make_run(np.zeros((n, 6)), alost=1e30, zlost=1e30)
        with np.errstate(all='ignore'):
            tr.segment(loc, loc + 1)
        covs.append(np.cov(state_out(tr.S, tr.n)[:, :6].T))
    return np.mean(covs, axis=0)


@pytest.fixture(autouse=True)
def _restore_mode():
    yield
    compat.set_mode('k64')


def test_closed_form_weak_focusing_limit():
    """集束の弱い極限 (|K_x| L² = 1e-3): B_pxδ → Wθ/2、B_pxpx → Wθ²/3、B_xδ → WθL/6、B_xpx → Wθ²L/8、B_xx → Wθ²L²/20、B_zδ → −Wθ²L/24、
    B_zz → Wθ⁴L²/252。極限からの差は K_x L² の程度"""
    h, L = 0.01, 0.5
    for kx in (4e-3, -4e-3):
        Bw, _, _ = closed(h, kx - h * h, L)       # K_x = kx
        th = h * L
        assert Bw[1, 5] == pytest.approx(th / 2, rel=2e-3)
        assert Bw[1, 1] == pytest.approx(th * th / 3, rel=2e-3)
        assert Bw[0, 5] == pytest.approx(th * L / 6, rel=2e-3)
        assert Bw[0, 1] == pytest.approx(th * th * L / 8, rel=2e-3)
        assert Bw[0, 0] == pytest.approx(th * th * L * L / 20, rel=2e-3)
        assert Bw[4, 5] == pytest.approx(-th * th * L / 24, rel=2e-3)
        assert Bw[4, 4] == pytest.approx(th ** 4 * L * L / 252, rel=2e-3)


@pytest.mark.parametrize('mode', ['v2', 'k64'])
def test_emit_path_is_first_order_in_slice_k1_bend(mode):
    """勾配つき (1 mrad の 524 刻み): <px δ> の偏りは −2.055e-3 で、刻み L/Δ = 524。ほかの 8 成分の偏りは (13.7e) の予想と 1.5% 以内"""
    st, ffs, loc, el, h, k, L = _setup(mode)
    B = _emit_b(st, ffs, el)
    Bw, ww, I = closed(h, k, L)
    W = B[5, 5]
    assert W == pytest.approx(5.38874e-13, rel=1e-5)
    b15 = B[1, 5] / (W * Bw[1, 5]) - 1.0
    assert b15 == pytest.approx(-2.0550e-3, rel=2e-3)
    dl = -2.0 * b15 * I[1, 5] / ww[1, 5]
    assert L / dl == pytest.approx(524.0, abs=0.3)
    for i, j in PAIRS:
        bias = B[i, j] / (W * Bw[i, j]) - 1.0
        pred = -(dl / 2.0) * ww[i, j] / I[i, j]
        assert bias == pytest.approx(pred, rel=1.5e-2), (i, j)
        assert -8e-3 < bias < -1.5e-3


def test_emit_path_k1_zero_slices_scale_with_emitdiv():
    """勾配なし: 刻み数は EMITDIV に比例 (7・26・101・401)。偏りは EMITDIV = 1 で −14% (<px δ>)、v2 の既定の 16 で −1.0%、64 で 1% 以下"""
    st, ffs, loc, el, h, k, L = _setup('v2', k1zero=True)
    assert k == 0.0
    Bw, ww, I = closed(h, k, L)
    want = {1.0: 7.0, 4.0: 26.0, 16.0: 101.0, 64.0: 401.0}
    for ed, nd in want.items():
        B = _emit_b(st, ffs, el, emidiv=ed)
        W = B[5, 5]
        b15 = B[1, 5] / (W * Bw[1, 5]) - 1.0
        dl = -2.0 * b15 * I[1, 5] / ww[1, 5]
        assert L / dl == pytest.approx(nd, abs=0.05), ed
        if ed == 1.0:
            assert b15 == pytest.approx(-0.14004, rel=1e-3)
        if ed == 64.0:
            for i, j in PAIRS:
                assert -1e-2 < B[i, j] / (W * Bw[i, j]) - 1.0 < 0.0, (i, j)
    # v2 の既定 (EMITDIV = 16) は 101 刻み
    B = _emit_b(st, ffs, el)
    assert B[1, 5] / (B[5, 5] * Bw[1, 5]) - 1.0 == pytest.approx(-9.6760e-3, rel=1e-3)


def test_tracking_v2_matches_closed_form():
    """v2 の追跡 (FLUC ON) の共分散は閉じた式と合う (粒子 10 万個 × 乱数の 2 本の列。統計の誤差は 0.5% 程度)"""
    st, ffs, loc, el, h, k, L = _setup('v2')
    W = _emit_b(st, ffs, el)[5, 5]
    Bw, _, _ = closed(h, k, L)
    cov = _track_cov(st, loc, 100000, (20261205, 20261207))
    assert cov[5, 5] / W == pytest.approx(1.0, abs=2e-2)
    for i, j in ((0, 0), (0, 1), (1, 1), (0, 5), (1, 5), (4, 5)):
        assert cov[i, j] / (W * Bw[i, j]) == pytest.approx(1.0, abs=2.5e-2), (i, j)


def test_tracking_k64_has_no_transverse_excitation_inside_k1_bend():
    """k64 の追跡 (B76): 勾配つきの偏向磁石の中で出た光子が横の運動を励起しない。<x²>・<px²> は閉じた式の 1e-4 倍以下、
    <px δ> は刻みの中の補正の分 (0.2%) だけ"""
    st, ffs, loc, el, h, k, L = _setup('k64')
    W = _emit_b(st, ffs, el)[5, 5]
    Bw, _, _ = closed(h, k, L)
    cov = _track_cov(st, loc, 50000, (20261205,))
    assert cov[0, 0] / (W * Bw[0, 0]) < 1e-4
    assert cov[1, 1] / (W * Bw[1, 1]) < 1e-4
    assert 1.5e-3 < cov[1, 5] / (W * Bw[1, 5]) < 2.5e-3
    assert cov[5, 5] / W == pytest.approx(0.991, abs=2e-2)


def test_tracking_k1_zero_bend_same_in_both_modes():
    """勾配なしの偏向磁石の追跡は、k64 でも横の成分が出る (v2 と同じ)"""
    for mode in ('v2', 'k64'):
        st, ffs, loc, el, h, k, L = _setup(mode, k1zero=True)
        W = _emit_b(st, ffs, el, emidiv=64.0)[5, 5]
        Bw, _, _ = closed(h, k, L)
        cov = _track_cov(st, loc, 60000, (20261205, 20261207))
        for i, j in ((1, 1), (0, 5), (1, 5)):
            assert cov[i, j] / (W * Bw[i, j]) == pytest.approx(1.0, abs=3e-2), (mode, i, j)


_H = np.array([1e-7, 1e-7, 1e-7, 1e-7, 1e-6, 1e-7])


def _decrements(mode, mult=False):
    """追跡 (RAD ON・NOFLUC) の 1 周の写像の閉軌道でのヤコビアンと、Emittance[] の経路の T + D から、−ln|λ| を (z, y, x) の順に"""
    compat.set_mode(mode)
    src = io.open(LAT, encoding='utf8', errors='replace').read()
    if mult:      # 偏向磁石 BH を、同じ L・ANGLE・K1 の MULT (ANGLE ≠ 0) に置き換える
        bend = 'BEND\n\tBH = (L = 0.8500 ANGLE = 0.523599 K1 = -1.678200*0.8500  E1=0 E2=0)\n;'
        assert src.count(bend) == 1
        src = src.replace(bend, 'MULT\n\tBH = (L = 0.8500 ANGLE = 0.523599 K1 = -1.678200*0.8500)\n;')
    st, ffs = TrackSetup.from_source(src, 'RING', rad=True, rfsw=True, fluc=False, alost=0.1)
    ph = _Phys(float(ffs.momentum()), float(st.circ))

    def turn(c0):
        c = np.tile(c0, (13, 1))
        for k in range(6):
            c[1 + 2 * k, k] += _H[k]
            c[2 + 2 * k, k] -= _H[k]
        tr = st.make_run(c, alost=1e30, zlost=1e30)
        with np.errstate(all='ignore'):
            tr.segment(1, len(st.els) + 1)
        S = state_out(tr.S, tr.n)[:, :6].copy()
        return S, np.array([(S[1 + 2 * k] - S[2 + 2 * k]) / (2 * _H[k]) for k in range(6)]).T

    c0 = np.zeros(6)
    for _ in range(10):
        S, J = turn(c0)
        d = np.linalg.solve(J - np.eye(6), -(S[0] - c0))
        c0 = c0 + d
        if np.abs(d).max() < 1e-14:
            break
    S, J = turn(c0)
    s6 = C6._turn(list(st.els), c0.copy(), ph, trf0=float(st.trf0), rfsw=True, radcod=True, radiation=True)
    M = np.array(s6.T) + np.array(s6.D)

    def dec(A):
        return sorted((math.atan2(v.imag, v.real), -math.log(abs(v))) for v in np.linalg.eigvals(A) if v.imag > 0)
    return [a for _, a in dec(J)], [a for _, a in dec(M)], float(np.abs(J - M).max())


def test_tracking_damping_decrements_match_emit_v2():
    """v2: 追跡の 1 周の写像の減衰 −ln|λ| は Emittance[] の経路 (T + D) と 1e-5 で合う。分配数は Jx = 1.375、Jz = 1.625、和 4"""
    dt, de, dj = _decrements('v2')
    assert dj < 2e-8
    for a, b in zip(dt, de):
        assert a == pytest.approx(b, rel=1e-5)
    tot = sum(de)
    assert tot == pytest.approx(2.12645e-5, rel=1e-4)
    assert 4 * dt[2] / tot == pytest.approx(1.3751, abs=2e-4)
    assert 4 * dt[0] / tot == pytest.approx(1.6249, abs=2e-4)
    assert sum(dt) == pytest.approx(tot, rel=1e-5)


def test_tracking_damping_k64_horizontal_is_smaller():
    """k64 (B76): 追跡の水平の減衰は Emittance[] の 0.727 倍 (gs の追跡のヤコビアンからも 5.315e-6)。y・z は合い、分配数の和は 3.62"""
    dt, de, dj = _decrements('k64')
    assert dt[2] / de[2] == pytest.approx(0.72694, abs=5e-4)
    assert dt[2] == pytest.approx(5.315143e-06, rel=5e-4)          # 受け取ったままの gs の 13 粒子の追跡から出した値
    assert dt[1] == pytest.approx(de[1], rel=1e-4)
    assert dt[0] == pytest.approx(de[0], rel=1e-4)
    assert 4 * sum(dt) / sum(de) == pytest.approx(3.6245, abs=2e-3)


def test_tracking_damping_mult_with_angle():
    """ANGLE ≠ 0・K1 ≠ 0 の MULT (偏向磁石 BH を置き換えたリング): v2 の追跡の減衰は Emittance[] と 1e-5 で合う。
    k64 は水平が 0.9953 倍 (MULT は外側の分割ごとに rhoe を作り直すので、BEND の 0.727 倍より小さいずれ。gs の追跡からも 0.9953)"""
    dt, de, dj = _decrements('v2', mult=True)
    for a, b in zip(dt, de):
        assert a == pytest.approx(b, rel=1e-5)
    dt, de, dj = _decrements('k64', mult=True)
    assert dt[2] / de[2] == pytest.approx(0.99526, abs=3e-4)
    assert dt[2] == pytest.approx(7.275985e-06, rel=5e-4)          # B76 を直す前の gs (パッチ 50 本のビルド) の 13 粒子の追跡から出した値
    assert dt[1] == pytest.approx(de[1], rel=1e-4) and dt[0] == pytest.approx(de[0], rel=1e-4)

