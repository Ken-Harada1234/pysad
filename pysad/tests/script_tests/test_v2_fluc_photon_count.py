# -*- coding: utf-8 -*-
"""追跡の量子励起 (FLUC ON) の光子数のポアソン抽出の打ち切り (docs/30 の B347)。

K64 の `tdusrn` (drndsr.f) は、一様乱数 p を 1 つ引き、累積確率 pn = P(N ≤ n) が p を超えるまで光子を 1 個ずつ足す (ポアソン分布の逆関数)。
ただし、光子を足したあとに pn > 0.9999 なら、p がまだ pn より大きくても止める。期待光子数 anp が小さい刻みでは pn がすぐ 0.9999 を超えるので
(anp < 0.0141 なら 1 個足しただけで超える)、光子数が min(N, K) に切り詰められ、平均が anp より小さくなる (K = 1 なら 1 − e^{−anp} ≈ anp (1 − anp/2))。
刻みの細かい要素 (K1 ≠ 0 の BEND は 1 mrad ごと) の低いエネルギーの追跡で、放射の平均の損失が最大 0.7%、量子励起が最大 1% 小さくなる。
v2 は打ち切らない (上限 10000 個の安全弁だけ)。k64 は K64 のまま。

受け取ったままの K64 の gs での確認 (ASTRID2、NORFSW・RAD、1 周): NOFLUC の Δδ = −1.06321451e-5、FLUC (20 万粒子) の平均 −1.05690961e-5
(比 0.99407 ± 0.00053。予想 1 − anp/2 = 0.99403、anp = 6.260/524)。
"""
import io
import math
import os

import numpy as np
import pytest

from pysad import compat
from pysad import sadrandom as SR

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'))
ASTRID = os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_01.sad')
ANP = 6.260 / 524           # ASTRID2 の偏向磁石 (光子 6.26 個、524 刻み) の 1 刻みの期待光子数


class FakeRng:
    """tran() が、与えた列の値を順に返す (最初の 1 つが光子数を決める p。残りは光子のエネルギーと位置)"""

    def __init__(self, vals):
        self.vals = list(vals)

    def tran(self):
        return self.vals.pop(0) if self.vals else 0.5


@pytest.fixture
def mode():
    old = compat.mode()
    yield compat.set_mode
    compat.set_mode(old)


def _count(p, anp, fn=SR.tdusrn):
    return fn(FakeRng([p]), anp)[3]


def test_cumulative_probabilities():
    """前提: anp = 0.01195 では P(N ≤ 1) = 0.999929 > 0.9999 > P(N = 0) = 0.98812。P(N ≤ 2) = 0.9999997"""
    p0 = math.exp(-ANP)
    assert p0 < 0.9999 < p0 * (1 + ANP) < 0.99995 < p0 * (1 + ANP + ANP ** 2 / 2)


@pytest.mark.parametrize('fn', [SR.tdusrn, SR.tdusrnpl])
def test_v2_does_not_truncate(mode, fn):
    """p = 0.99995 は P(N ≤ 1) と P(N ≤ 2) の間なので、ポアソン分布の逆関数は N = 2。v2 は 2 個、k64 は 1 個で止まる (K64 の打ち切り)。
    p が小さいとき (0 個・1 個) は両モードで同じ"""
    for m, want in (('v2', 2.0), ('k64', 1.0)):
        mode(m)
        assert _count(0.99995, ANP, fn) == want
        assert _count(0.5, ANP, fn) == 0.0 and _count(0.995, ANP, fn) == 1.0


def _expected_count(anp, fn, npts=200001):
    """光子数の期待値 ∫_0^1 n(p) dp を、段の位置 (累積確率) から厳密に作る: n(p) は p の階段関数なので、段ごとに 1 点ずつ関数を呼んで幅を掛ける"""
    p0 = math.exp(-anp)
    edges = [0.0, p0]
    term = p0
    for n in range(1, 40):
        term *= anp / n
        edges.append(min(1.0, edges[-1] + term))
    tot = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        if b > a:
            tot += (b - a) * _count(0.5 * (a + b), anp, fn)
    return tot


@pytest.mark.parametrize('anp', [0.002, ANP, 0.014, 0.05, 0.3, 2.0])
def test_expected_photon_number(mode, anp):
    """v2: 光子数の期待値が anp (1e-9 以内)。k64: min(N, K) の期待値で、anp < 0.0141 では 1 − e^{−anp} (anp/2 だけ小さい)"""
    mode('v2')
    assert abs(_expected_count(anp, SR.tdusrn) / anp - 1) < 1e-9
    mode('k64')
    e = _expected_count(anp, SR.tdusrn)
    if anp < 0.0141:
        assert abs(e - (1 - math.exp(-anp))) < 1e-12
        assert abs((1 - e / anp) - anp / 2) < anp ** 2
    else:
        assert 0.0 < 1 - e / anp < 1.3e-3          # K ≥ 2 では不足は小さい (最大は anp = 0.084 の 0.12%)


@pytest.mark.skipif(not os.path.exists(ASTRID), reason='example/astrid/lattice/ASTRID2_v01_01.sad が無い (clone のリポジトリにだけある)')
def test_bend_mean_loss_with_fluc(mode):
    """偏向磁石 1 台 (ASTRID2 の BH、設計軌道) の追跡 (RAD ON・FLUC ON、numba の経路) の平均の損失を、決定論的な損失 (Emittance[] の経路) と比べる。
    v2 は 1 と統計の範囲 (40 万粒子で ±0.13%) で合う。k64 は 0.594% 小さい (予想 anp/2 = 0.597%。gs も同じ)。励起 <δ²> は v2 が B の 0.5% 以内、k64 は約 1% 小さい"""
    from pysad import calc6d as C6
    from pysad.emit6d import _Phys
    from pysad.trksetup import TrackSetup, state_out
    src = io.open(ASTRID, encoding='utf8', errors='replace').read()
    n = 400000
    got = {}
    for m in ('v2', 'k64'):
        mode(m)
        st, ffs = TrackSetup.from_source(src, 'RING', rad=True, rfsw=True, fluc=True, alost=0.1)
        loc = [i for i, e in enumerate(st.els) if str(getattr(e, 'name', '')) == 'BH'][0] + 1
        tr = st.make_run(np.zeros((n, 6)), alost=1e30, zlost=1e30)
        with np.errstate(all='ignore'):
            tr.segment(loc, loc + 1)
        d = state_out(tr.S, tr.n)[:, 5]
        ph = _Phys(float(ffs.momentum()), float(st.circ))
        s6 = C6._turn([st.els[loc - 1]], np.zeros(6), ph, trf0=float(st.trf0), rfsw=True, radcod=True, radiation=True)
        got[m] = (float(d.mean()) / float(np.array(s6.cod)[5]), float(d.var()) / float(np.array(s6.B)[5, 5]))
    assert abs(got['v2'][0] - 1) < 4e-3 and abs(got['v2'][1] - 1) < 8e-3
    assert 0.990 < got['k64'][0] < 0.9975 and got['k64'][1] < 0.997
    assert got['v2'][0] - got['k64'][0] > 3e-3
