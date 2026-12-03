# -*- coding: utf-8 -*-
"""フリンジ F1 のある BEND の Emittance[] の放射 (docs/30 の B343、物理ガイド 13 章 §4.7)。

K64 の `tbende` (K1 = 0 の分岐) は、出口の F1 の 2 つの断片のうち 1 つめ (rbh) の放射を呼ばない。入口と、K1 ≠ 0 の分岐は断片ごとに放射する。
そのため、F1 つきの BEND の Emittance[] の U0 が、線形の立ち上がりの式 U0 ∝ L − F1/3 より小さい (出口 1 つにつき rbh²·F1/2 = 0.311 F1 ぶん)。
v2 は 1 つめの断片も放射する。k64 モードは K64 のまま (K64 の gs の値を固定する)。

リング: 偏向磁石 24 台 (L = 1 m、ANGLE = π/24) と四極 (x・y とも安定)、3 GeV。U0 の式は 24·(2/3) r_e γ0³ θ²/L·p0c·(1 − ΣF/6L) (ΣF = 入口と出口のフリンジの長さの和)。
"""
import io
import math
import re

import pytest

from pysad import compat
from pysad.ffscmd import run_sad_string

NUM = re.compile(r'[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?')
RE = 2.8179403262e-15
MC2 = 0.51099895e6
P0 = 3.0e9
ANG = math.pi / 24
G0 = math.sqrt(1 + (P0 / MC2) ** 2)
U0_HARD = 24 * 2.0 / 3.0 * RE * G0 ** 3 * ANG ** 2 * P0          # 468979.7 eV

RING = '''MOMENTUM = 3 GEV;
DRIFT D1 = (L=0.5) D2 = (L=0.3);
QUAD QF = (L=0.15 K1=0.225) QD = (L=0.3 K1=-0.45);
BEND BB = (L=1.0 ANGLE=%r %s);
CAVI RF = (L=0 VOLT=3e6 FREQ=5e8 PHI=0);
MARK ORG = ();
LINE CELL = (QF D1 BB D2 QD D1 BB D2 QF);
LINE RING = (ORG RF 12*CELL);
FFS;
USE RING;
CELL; CALC;
RFSW; RAD; NOFLUC;
e = Emittance[];
$FORM = "20.14";
Print["TAG ", EnergyLossU0/.e, " ", MomentumSpread/.e, " ", DampingRate/.e];
'''


def emit(kw, mode):
    compat.set_mode(mode)
    try:
        out = io.StringIO()
        run_sad_string(RING % (ANG, kw), out=out)
    finally:
        compat.set_mode(None)
    tag = [l for l in out.getvalue().splitlines() if l.startswith('TAG')][0]
    return [float(x) for x in NUM.findall(tag[3:])]


def test_hard_edge_u0_is_the_classical_formula():
    assert emit('', 'v2')[0] == pytest.approx(U0_HARD, rel=1e-7)
    assert emit('', 'k64')[0] == pytest.approx(U0_HARD, rel=1e-7)


@pytest.mark.parametrize('kw,sumf', [
    ('FRINGE=3 F1=0.1', 0.2), ('FRINGE=3 F1=0.2', 0.4), ('FRINGE=1 F1=0.1', 0.2),
    ('FRINGE=-1 F1=0.1', 0.1), ('FRINGE=-2 F1=0.1', 0.1),          # 入口だけ・出口だけ
    ('FRINGE=3 F1=0.1 FB1=0.05 FB2=-0.02', 0.15 + 0.08),           # fb1 = F1 + FB1、fb2 = F1 + FB2
    ('FRINGE=3 F1=0.1 E1=0.5 E2=0.5', 0.2),                        # 端の角つき
])
def test_v2_u0_follows_the_linear_ramp_formula(kw, sumf):
    u0 = emit(kw, 'v2')[0]
    assert u0 == pytest.approx(U0_HARD * (1 - sumf / 6.0), rel=3e-5)


def test_v2_energy_spread_follows_the_ramp_integrals():
    """σE² ∝ I3/(Jz I2)。I2 ∝ L − F1/3、I3 ∝ L − F1/2。Jz は Emittance[] の縦の減衰率から (Jz = 2 αz E0/U0)。3e-5 で合う。
    Jz の変化を入れないと 1.2e-3 (F1 = 0.2)"""
    def jz(v):
        return -2 * v[4] * P0 / v[0]
    v0 = emit('', 'v2')
    for f1 in (0.1, 0.2):
        v = emit('FRINGE=3 F1=%r' % f1, 'v2')
        assert v[1] == pytest.approx(v0[1] * math.sqrt((1 - f1 / 2) / (1 - f1 / 3) * jz(v0) / jz(v)), rel=3e-5)
        assert v[1] == pytest.approx(v0[1] * math.sqrt((1 - f1 / 2) / (1 - f1 / 3)), rel=2e-3)


def test_v2_is_continuous_between_k1_zero_and_tiny_k1():
    """K1 = 0 の分岐と K1 ≠ 0 の分岐 (断片ごとに放射する) が、K1 → 0 でつながる。K64 は 3% 跳ぶ"""
    a = emit('FRINGE=3 F1=0.1', 'v2')[0]
    b = emit('FRINGE=3 F1=0.1 K1=1e-9', 'v2')[0]
    assert a == pytest.approx(b, rel=1e-6)          # B346 の後は 2.5e-7 (B346 の前は、K1 ≠ 0 の分岐の断片の角の和が ANGLE·al/al0 で、1.3e-5 の段差があった)
    ka = emit('FRINGE=3 F1=0.1', 'k64')[0]
    kb = emit('FRINGE=3 F1=0.1 K1=1e-9', 'k64')[0]
    # K1 ≠ 0 の分岐は、放射の呼び方は両モードで同じ。v2 は、断片の角と K1 を長さの補正の後の長さ al で配る (B346。K64 は補正の前の al0:
    # 断片の角の和が ANGLE·al/al0 になり、U0 が 2 (al0/al − 1) = 1.4e-5 だけ小さい)。この差だけが残る
    assert 1.2e-5 < b / kb - 1 < 1.5e-5
    assert kb == pytest.approx(453344.0435, abs=0.01)             # 受け取ったままの K64 の gs の値 (K1 = 1e-9)
    assert ka / kb == pytest.approx(0.96783, abs=2e-5)             # K64: 出口の 1 つめの断片の放射が無い


def test_k64_mode_keeps_the_k64_values():
    """受け取ったままの K64 の gs の値 (同じリング。F1 = 0.1 の EMIT の U0 = 438764.6027 eV。F1 = 0.2 は、偏向磁石の並びが同じ別のリングの gs の値 408554.2 eV:
    U0 は設計軌道だけで決まる)"""
    assert emit('FRINGE=3 F1=0.1', 'k64')[0] == pytest.approx(438764.6, abs=0.06)
    assert emit('FRINGE=3 F1=0.2', 'k64')[0] == pytest.approx(408554.2, abs=0.06)
    # 落ちる分は、出口 1 つにつき rbh²·F1/2 (rbh = 1/2 + 1/sqrt(12)): 入口 F1/3 + 出口 rbl²·F1/2 だけが残る
    rbh = 0.5 + 1 / math.sqrt(12.0)
    rbl = 1 / 6.0 / rbh
    for f1, u in ((0.1, 438764.6), (0.2, 408554.2)):
        assert u == pytest.approx(U0_HARD * (1 - f1 + f1 / 3 + rbl ** 2 * f1 / 2), rel=5e-5)


def test_v2_emittance_u0_matches_tracking_loss():
    """追跡 (RAD、FLUC なし) の BEND 1 台の損失 × 24 × p0c が、Emittance[] の U0 に合う (F1 = 0.2 で 1e-5)"""
    src = '''MOMENTUM = 3 GEV;
BEND B = (L=1.0 ANGLE=%r FRINGE=3 F1=0.2);
DRIFT D = (L=0.5);
MARK ST = ();
LINE LA = (ST D B D);
FFS;
RAD; NOFLUC; NORFSW;
USE LA;
b = {1, {{0},{0},{0},{0},{0},{0},{1}}};
r = TrackParticles[b, 4, 1, 1];
$FORM = "20.14";
Print["TAG ", r[[2,6,1]]];
''' % ANG
    compat.set_mode('v2')
    try:
        out = io.StringIO()
        run_sad_string(src, out=out)
    finally:
        compat.set_mode(None)
    tag = [l for l in out.getvalue().splitlines() if l.startswith('TAG')][0]
    loss = -float(NUM.findall(tag[3:])[0])
    assert 24 * loss * P0 == pytest.approx(emit('FRINGE=3 F1=0.2', 'v2')[0], rel=2e-5)
