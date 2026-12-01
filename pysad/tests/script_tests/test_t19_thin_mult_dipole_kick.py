# -*- coding: utf-8 -*-
"""長さ 0 (薄い) の MULT で K0・SK0 だけが非零 (nmmax=0) のときの、追跡の双極キック (K64 の tmulti.f の薄い枝。K64 側の修正 T19 を取り込む)。

K64 (受け取った木) は、この組み合わせで追跡の蹴りを出さない (CALC は出す)。修正後の K64 は、各分割で akrm(0) = akr(0)/ndiv として
cx = akrm(0)/(1+δ)、px −= Re(cx)、py += Im(cx)。nmmax≥1 の枝 (すでに蹴る) と、L≠0 の枝は変えない。k64 と v2 の両方で蹴る。

基準: 修正を当てた K64 の gs (SAD Ver.1.4.4.2k64) で、同じ台本 (最小の試験) を動かした出力 (2026-12-01)。
"""
from __future__ import annotations

import io

import pytest

from pysad.ffscmd import run_sad_string

SRC = '''MOMENTUM = 3 GEV;
MULT M0 = (L=0 K0=0.01);
MULT M1 = (L=0 K0=0);
MULT M2 = (L=0 SK0=0.01);
MULT M3 = (L=0 K0=0.01 K1=1e-9);
DRIFT D = (L=1);
MARK ST = ();
LINE LA = (ST D M0 D); LINE LB = (ST D M1 D); LINE LC = (ST D M2 D); LINE LD = (ST D M3 D);
FFS;
NORAD; NORFSW;
b0 = {1, {{1e-3}, {1e-4}, {1e-3}, {-1e-4}, {0}, {1e-3}, {1}}};
USE LA; r1 = TrackParticles[b0, 1, 1, 1];
USE LB; r2 = TrackParticles[b0, 1, 1, 1];
USE LC; r3 = TrackParticles[b0, 1, 1, 1];
USE LD; r4 = TrackParticles[b0, 1, 1, 1];
'''

# gs (T19 あり) の出力: x, px, y, py, z, dp の順
GS = {
    'r1': [-.0087906936, -.0099000000, 8.0019491252E-4, -1.000000000E-4, 0.0, .0010000000],     # K0=.01 L=0
    'r2': [.0011998002, 1.0000000000E-4, 8.0019979821E-4, -1.000000000E-4, 0.0, .0010000000],   # K0=0 (蹴りなし)
    'r3': [.0011998051, 1.0000000000E-4, .0107906936, .0099000000, 0.0, .0010000000],           # SK0=.01 L=0
    'r4': [-.0087906936, -.0099000000, 8.0019491342E-4, -9.999999910E-5, 0.0, .0010000000],     # K0=.01, K1=1e-9 (nmmax=1。もとから蹴る)
}


def _run():
    out = io.StringIO()
    ffs, I = run_sad_string(SRC, out=out)
    got = {}
    for k in ('r1', 'r2', 'r3', 'r4'):
        r = I.get(k)
        got[k] = [float(r[1][i][0]) if hasattr(r[1][i], '__len__') else float(r[1][i]) for i in range(6)]
    return out.getvalue(), got


def _check(got):
    for k, ref in GS.items():
        assert got[k] == pytest.approx(ref, abs=2e-10, rel=1e-9), (k, got[k], ref)
    # 蹴りの大きさ: K0=.01 の px は −.01、SK0=.01 の py は +.01 (K0=0 との差)
    assert got['r1'][1] - got['r2'][1] == pytest.approx(-0.01, abs=1e-12)
    assert got['r3'][3] - got['r2'][3] == pytest.approx(0.01, abs=1e-12)
    assert got['r4'][1] == pytest.approx(got['r1'][1], abs=5e-9)           # 薄い枝 (nmmax=0) と nmmax=1 の枝の蹴りが同じ


def test_thin_mult_k0_sk0_kick_matches_gs_k64():
    """k64 モード (conftest の既定): K0・SK0 だけの薄い MULT が蹴る"""
    out, got = _run()
    assert 'Error' not in out and '???' not in out, out
    _check(got)


def test_thin_mult_k0_sk0_kick_matches_gs_v2(v2_mode):
    """v2 モードも同じ"""
    out, got = _run()
    assert 'Error' not in out and '???' not in out, out
    _check(got)
