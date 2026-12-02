# -*- coding: utf-8 -*-
"""ソレノイド領域内の MULT を含むリングの放射込みの EMIT (RFSW RAD NOFLUC)。

3 GeV の小さなリング (24 セル + 領域内に MULT 1 本) の EMITX・EMITY・SIGE・SIGZ を、gs (SAD Ver.1.4.4.2k64。T19 を当てた /SAD の gs、2026-12-02) と比べる。
領域内の MULT: K1 のみ・K0 + K1 + F1 + FRINGE=3・L=0 の SK0 + K2・傾き (CHI1 CHI2 DZ DX)・SK1 + K2 + K0 + AE1 AE2。k64 モードは gs と 1e-5 (相対) 以内。
RF 付き MULT (傾きあり・なし)・領域内の BEND (K0)・領域内の QUAD (F1・F2・FRINGE、K1<0 と ROTATE) も。v2 は EMIT の既存の修正 (領域の外の BEND などの修正) で gs と 数 % 違うので、ここでは k64 だけ。"""
from __future__ import annotations

import io
import re

import pytest

from pysad.ffscmd import run_sad_string

CASES = {
    'e01_drift': (
        'MOMENTUM = 3 GEV;\n'
        'DRIFT D1=(L=1.0) D2=(L=0.5) DS=(L=0.1);\n'
        'QUAD QF=(L=0.3 K1=0.7) QD=(L=0.3 K1=-0.6);\n'
        'BEND B=(L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);\n'
        'MARK ORIGIN=();\n'
        'CAVI RF=(L=0 VOLT=3E6 FREQ=5.0E8 PHI=0);\n'
        'SOL SA=(BOUND=1 GEO=1 BZ=1.0) SB=(BOUND=1 BZ=0);\n'
        '\n'
        'LINE CELL=(DS QF D2 B D2 QD DS D1);\n'
        'LINE RING=(ORIGIN RF 23*CELL SA D1 D1 D1 SB CELL);\n'
        'FFS;\n'
        'USE RING; CELL; CALC;\n'
        'Print["TAG_TUNE ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'RFSW; RAD; NOFLUC; EMIT;\n'
        'Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];\n'
        'e = Emittance[];\n'
        'Exit;\n'
        '\n'
        ,
        [8.176712844373277e-07, 1.1170488358779746e-08, 0.0011887116759567089, 0.020971873471466732]),
    'e02_mult_k1': (
        'MOMENTUM = 3 GEV;\n'
        'DRIFT D1=(L=1.0) D2=(L=0.5) DS=(L=0.1);\n'
        'QUAD QF=(L=0.3 K1=0.7) QD=(L=0.3 K1=-0.6);\n'
        'BEND B=(L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);\n'
        'MARK ORIGIN=();\n'
        'CAVI RF=(L=0 VOLT=3E6 FREQ=5.0E8 PHI=0);\n'
        'SOL SA=(BOUND=1 GEO=1 BZ=1.0) SB=(BOUND=1 BZ=0);\n'
        'MULT M1=(L=0.05 K1=0.4);\n'
        'LINE CELL=(DS QF D2 B D2 QD DS D1);\n'
        'LINE RING=(ORIGIN RF 23*CELL SA D1 M1 D1 SB CELL);\n'
        'FFS;\n'
        'USE RING; CELL; CALC;\n'
        'Print["TAG_TUNE ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'RFSW; RAD; NOFLUC; EMIT;\n'
        'Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];\n'
        'e = Emittance[];\n'
        'Exit;\n'
        '\n'
        ,
        [1.1371354060373592e-06, 3.961680988525427e-09, 0.0011879829893059423, 0.021004390053924488]),
    'e03_mult_k0': (
        'MOMENTUM = 3 GEV;\n'
        'DRIFT D1=(L=1.0) D2=(L=0.5) DS=(L=0.1);\n'
        'QUAD QF=(L=0.3 K1=0.7) QD=(L=0.3 K1=-0.6);\n'
        'BEND B=(L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);\n'
        'MARK ORIGIN=();\n'
        'CAVI RF=(L=0 VOLT=3E6 FREQ=5.0E8 PHI=0);\n'
        'SOL SA=(BOUND=1 GEO=1 BZ=1.0) SB=(BOUND=1 BZ=0);\n'
        'MULT M1=(L=0.05 K0=1e-3 K1=0.4 F1=0.02 FRINGE=3);\n'
        'LINE CELL=(DS QF D2 B D2 QD DS D1);\n'
        'LINE RING=(ORIGIN RF 23*CELL SA D1 M1 D1 SB CELL);\n'
        'FFS;\n'
        'USE RING; CELL; CALC;\n'
        'Print["TAG_TUNE ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'RFSW; RAD; NOFLUC; EMIT;\n'
        'Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];\n'
        'e = Emittance[];\n'
        'Exit;\n'
        '\n'
        ,
        [1.1240275382840285e-06, 3.983311210351841e-09, 0.0011882823141025828, 0.021009107722652035]),
    'e04_mult_sk0_thin': (
        'MOMENTUM = 3 GEV;\n'
        'DRIFT D1=(L=1.0) D2=(L=0.5) DS=(L=0.1);\n'
        'QUAD QF=(L=0.3 K1=0.7) QD=(L=0.3 K1=-0.6);\n'
        'BEND B=(L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);\n'
        'MARK ORIGIN=();\n'
        'CAVI RF=(L=0 VOLT=3E6 FREQ=5.0E8 PHI=0);\n'
        'SOL SA=(BOUND=1 GEO=1 BZ=1.0) SB=(BOUND=1 BZ=0);\n'
        'MULT M1=(L=0 SK0=1e-4 K2=5);\n'
        'LINE CELL=(DS QF D2 B D2 QD DS D1);\n'
        'LINE RING=(ORIGIN RF 23*CELL SA D1 M1 D1 SB CELL);\n'
        'FFS;\n'
        'USE RING; CELL; CALC;\n'
        'Print["TAG_TUNE ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'RFSW; RAD; NOFLUC; EMIT;\n'
        'Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];\n'
        'e = Emittance[];\n'
        'Exit;\n'
        '\n'
        ,
        [8.739216986586376e-07, 6.192763075601186e-09, 0.0011881826522431881, 0.021048058846230733]),
    'e05_tilt': (
        'MOMENTUM = 3 GEV;\n'
        'DRIFT D1=(L=1.0) D2=(L=0.5) DS=(L=0.1);\n'
        'QUAD QF=(L=0.3 K1=0.7) QD=(L=0.3 K1=-0.6);\n'
        'BEND B=(L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);\n'
        'MARK ORIGIN=();\n'
        'CAVI RF=(L=0 VOLT=3E6 FREQ=5.0E8 PHI=0);\n'
        'SOL SA=(BOUND=1 GEO=1 BZ=1.0) SB=(BOUND=1 BZ=0);\n'
        'MULT M1=(L=0.05 K1=0.4 CHI1=1e-3 CHI2=-2e-3 DZ=5e-4 DX=1e-4 F1=0.02 FRINGE=3);\n'
        'LINE CELL=(DS QF D2 B D2 QD DS D1);\n'
        'LINE RING=(ORIGIN RF 23*CELL SA D1 M1 D1 SB CELL);\n'
        'FFS;\n'
        'USE RING; CELL; CALC;\n'
        'Print["TAG_TUNE ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'RFSW; RAD; NOFLUC; EMIT;\n'
        'Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];\n'
        'e = Emittance[];\n'
        'Exit;\n'
        '\n'
        ,
        [1.1374395859760812e-06, 3.957973492684178e-09, 0.0011879761272309741, 0.021004279071772276]),
    'e06_ae_sk': (
        'MOMENTUM = 3 GEV;\n'
        'DRIFT D1=(L=1.0) D2=(L=0.5) DS=(L=0.1);\n'
        'QUAD QF=(L=0.3 K1=0.7) QD=(L=0.3 K1=-0.6);\n'
        'BEND B=(L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);\n'
        'MARK ORIGIN=();\n'
        'CAVI RF=(L=0 VOLT=3E6 FREQ=5.0E8 PHI=0);\n'
        'SOL SA=(BOUND=1 GEO=1 BZ=1.0) SB=(BOUND=1 BZ=0);\n'
        'MULT M1=(L=0.05 K0=1e-3 SK1=0.1 K2=3 AE1=1e-3 AE2=-1e-3);\n'
        'LINE CELL=(DS QF D2 B D2 QD DS D1);\n'
        'LINE RING=(ORIGIN RF 23*CELL SA D1 M1 D1 SB CELL);\n'
        'FFS;\n'
        'USE RING; CELL; CALC;\n'
        'Print["TAG_TUNE ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'RFSW; RAD; NOFLUC; EMIT;\n'
        'Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];\n'
        'e = Emittance[];\n'
        'Exit;\n'
        '\n'
        ,
        [8.528172563956215e-07, 2.7775330435380197e-09, 0.0011882750474842174, 0.021038436048966356]),
    'h01_rfmult': (
        'MOMENTUM = 3 GEV;\n'
        'DRIFT D1=(L=1.0) D2=(L=0.5) DS=(L=0.1);\n'
        'QUAD QF=(L=0.3 K1=0.7) QD=(L=0.3 K1=-0.6);\n'
        'BEND B=(L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);\n'
        'MARK ORIGIN=();\n'
        'CAVI RF=(L=0 VOLT=3E6 FREQ=5.0E8 PHI=0);\n'
        'SOL SA=(BOUND=1 GEO=1 BZ=1.0) SB=(BOUND=1 BZ=0);\n'
        'MULT M1=(L=0.05 K1=0.4 VOLT=2e5 FREQ=5.0e8 PHI=0.1);\n'
        'LINE CELL=(DS QF D2 B D2 QD DS D1);\n'
        'LINE RING=(ORIGIN RF 23*CELL SA D1 M1 D1 SB CELL);\n'
        'FFS;\n'
        'USE RING; CELL; CALC;\n'
        'Print["TAG_TUNE ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'RFSW; RAD; NOFLUC; EMIT;\n'
        'Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];\n'
        'b0 = {1, {{1e-4, -2e-4, 5e-5}, {1e-5, 3e-5, -2e-5}, {-1e-4, 1e-4, 2e-4}, {2e-5, -1e-5, 1e-5}, {0, 0, 0}, {1e-3, -1e-3, 0}, {1, 1, 1}}};\n'
        'r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'Exit;\n'
        '\n'
        ,
        [1.1364147336717926e-06, 3.961018479629939e-09, 0.001187026397767854, 0.020119501040617153]),
    'h04_tilt_rf': (
        'MOMENTUM = 3 GEV;\n'
        'DRIFT D1=(L=1.0) D2=(L=0.5) DS=(L=0.1);\n'
        'QUAD QF=(L=0.3 K1=0.7) QD=(L=0.3 K1=-0.6);\n'
        'BEND B=(L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);\n'
        'MARK ORIGIN=();\n'
        'CAVI RF=(L=0 VOLT=3E6 FREQ=5.0E8 PHI=0);\n'
        'SOL SA=(BOUND=1 GEO=1 BZ=1.0) SB=(BOUND=1 BZ=0);\n'
        'MULT M1=(L=0.05 K1=0.4 CHI1=1e-3 VOLT=2e5 FREQ=5.0e8 PHI=0.1);\n'
        'LINE CELL=(DS QF D2 B D2 QD DS D1);\n'
        'LINE RING=(ORIGIN RF 23*CELL SA D1 M1 D1 SB CELL);\n'
        'FFS;\n'
        'USE RING; CELL; CALC;\n'
        'Print["TAG_TUNE ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'RFSW; RAD; NOFLUC; EMIT;\n'
        'Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];\n'
        'b0 = {1, {{1e-4, -2e-4, 5e-5}, {1e-5, 3e-5, -2e-5}, {-1e-4, 1e-4, 2e-4}, {2e-5, -1e-5, 1e-5}, {0, 0, 0}, {1e-3, -1e-3, 0}, {1, 1, 1}}};\n'
        'r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'Exit;\n'
        '\n'
        ,
        [1.1362849371005783e-06, 3.961222264182445e-09, 0.0011870296138537467, 0.020119549163181205]),
    'h05_bend': (
        'MOMENTUM = 3 GEV;\n'
        'DRIFT D1=(L=1.0) D2=(L=0.5) DS=(L=0.1);\n'
        'QUAD QF=(L=0.3 K1=0.7) QD=(L=0.3 K1=-0.6);\n'
        'BEND B=(L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);\n'
        'MARK ORIGIN=();\n'
        'CAVI RF=(L=0 VOLT=3E6 FREQ=5.0E8 PHI=0);\n'
        'SOL SA=(BOUND=1 GEO=1 BZ=1.0) SB=(BOUND=1 BZ=0);\n'
        'BEND M1=(L=0.05 K0=1e-3);\n'
        'LINE CELL=(DS QF D2 B D2 QD DS D1);\n'
        'LINE RING=(ORIGIN RF 23*CELL SA D1 M1 D1 SB CELL);\n'
        'FFS;\n'
        'USE RING; CELL; CALC;\n'
        'Print["TAG_TUNE ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'RFSW; RAD; NOFLUC; EMIT;\n'
        'Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];\n'
        'b0 = {1, {{1e-4, -2e-4, 5e-5}, {1e-5, 3e-5, -2e-5}, {-1e-4, 1e-4, 2e-4}, {2e-5, -1e-5, 1e-5}, {0, 0, 0}, {1e-3, -1e-3, 0}, {1, 1, 1}}};\n'
        'r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'Exit;\n'
        '\n'
        ,
        [8.584087960963805e-07, 6.38017193155885e-09, 0.00118824323367663, 0.0210401736199701]),
    'h06_quad_tilt_fringe': (
        'MOMENTUM = 3 GEV;\n'
        'DRIFT D1=(L=1.0) D2=(L=0.5) DS=(L=0.1);\n'
        'QUAD QF=(L=0.3 K1=0.7) QD=(L=0.3 K1=-0.6);\n'
        'BEND B=(L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);\n'
        'MARK ORIGIN=();\n'
        'CAVI RF=(L=0 VOLT=3E6 FREQ=5.0E8 PHI=0);\n'
        'SOL SA=(BOUND=1 GEO=1 BZ=1.0) SB=(BOUND=1 BZ=0);\n'
        'QUAD M1=(L=0.05 K1=0.4 F1=0.02 FRINGE=3);\n'
        'LINE CELL=(DS QF D2 B D2 QD DS D1);\n'
        'LINE RING=(ORIGIN RF 23*CELL SA D1 M1 D1 SB CELL);\n'
        'FFS;\n'
        'USE RING; CELL; CALC;\n'
        'Print["TAG_TUNE ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'RFSW; RAD; NOFLUC; EMIT;\n'
        'Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];\n'
        'b0 = {1, {{1e-4, -2e-4, 5e-5}, {1e-5, 3e-5, -2e-5}, {-1e-4, 1e-4, 2e-4}, {2e-5, -1e-5, 1e-5}, {0, 0, 0}, {1e-3, -1e-3, 0}, {1, 1, 1}}};\n'
        'r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'Exit;\n'
        '\n'
        ,
        [1.137027831990769e-06, 3.96199998700425e-09, 0.0011879830307909961, 0.02100439481472491]),
    'h07_quad_f1': (
        'MOMENTUM = 3 GEV;\n'
        'DRIFT D1=(L=1.0) D2=(L=0.5) DS=(L=0.1);\n'
        'QUAD QF=(L=0.3 K1=0.7) QD=(L=0.3 K1=-0.6);\n'
        'BEND B=(L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);\n'
        'MARK ORIGIN=();\n'
        'CAVI RF=(L=0 VOLT=3E6 FREQ=5.0E8 PHI=0);\n'
        'SOL SA=(BOUND=1 GEO=1 BZ=1.0) SB=(BOUND=1 BZ=0);\n'
        'QUAD M1=(L=0.05 K1=0.4 F1=0.02 F2=0.01 FRINGE=3);\n'
        'LINE CELL=(DS QF D2 B D2 QD DS D1);\n'
        'LINE RING=(ORIGIN RF 23*CELL SA D1 M1 D1 SB CELL);\n'
        'FFS;\n'
        'USE RING; CELL; CALC;\n'
        'Print["TAG_TUNE ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'RFSW; RAD; NOFLUC; EMIT;\n'
        'Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];\n'
        'b0 = {1, {{1e-4, -2e-4, 5e-5}, {1e-5, 3e-5, -2e-5}, {-1e-4, 1e-4, 2e-4}, {2e-5, -1e-5, 1e-5}, {0, 0, 0}, {1e-3, -1e-3, 0}, {1, 1, 1}}};\n'
        'r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'Exit;\n'
        '\n'
        ,
        [1.1496090382334636e-06, 3.4452036979550093e-09, 0.0011880224789575671, 0.02099400485986451]),
    'h09_quad_k1neg_rot': (
        'MOMENTUM = 3 GEV;\n'
        'DRIFT D1=(L=1.0) D2=(L=0.5) DS=(L=0.1);\n'
        'QUAD QF=(L=0.3 K1=0.7) QD=(L=0.3 K1=-0.6);\n'
        'BEND B=(L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);\n'
        'MARK ORIGIN=();\n'
        'CAVI RF=(L=0 VOLT=3E6 FREQ=5.0E8 PHI=0);\n'
        'SOL SA=(BOUND=1 GEO=1 BZ=1.0) SB=(BOUND=1 BZ=0);\n'
        'QUAD M1=(L=0.05 K1=-0.4 ROTATE=0.2 F1=0.02 FRINGE=3);\n'
        'LINE CELL=(DS QF D2 B D2 QD DS D1);\n'
        'LINE RING=(ORIGIN RF 23*CELL SA D1 M1 D1 SB CELL);\n'
        'FFS;\n'
        'USE RING; CELL; CALC;\n'
        'Print["TAG_TUNE ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'RFSW; RAD; NOFLUC; EMIT;\n'
        'Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];\n'
        'b0 = {1, {{1e-4, -2e-4, 5e-5}, {1e-5, 3e-5, -2e-5}, {-1e-4, 1e-4, 2e-4}, {2e-5, -1e-5, 1e-5}, {0, 0, 0}, {1e-3, -1e-3, 0}, {1, 1, 1}}};\n'
        'r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'Exit;\n'
        '\n'
        ,
        [2.647233339697301e-06, 8.321882469314336e-08, 0.0011873764079687295, 0.021469401969758117]),
}


@pytest.mark.parametrize("name", list(CASES))
def test_emit_with_mult_in_sol_region_matches_gs_k64(name):
    src, ref = CASES[name]
    out = io.StringIO()
    run_sad_string(src, out=out)
    txt = out.getvalue()
    assert "closed orbit not found" not in txt, txt[-600:]
    m = re.search(r"^TAG_EMIT EMITX=(\S+) EMITY=(\S+) SIGE=(\S+) SIGZ=(\S+)", txt, re.M)
    assert m, txt[-600:]
    got = [float(x) for x in m.groups()]
    assert got == pytest.approx(ref, rel=1e-5), (name, got, ref)


FCASES = {
    'f03_k0': (
        'MOMENTUM = 3 GEV;\n'
        'DRIFT D1=(L=1.0) D2=(L=0.5) DS=(L=0.1);\n'
        'QUAD QF=(L=0.3 K1=0.7) QD=(L=0.3 K1=-0.6);\n'
        'BEND B=(L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);\n'
        'MARK ORIGIN=();\n'
        'CAVI RF=(L=0 VOLT=3E6 FREQ=5.0E8 PHI=0);\n'
        'SOL SA=(BOUND=1 GEO=1 BZ=1.0) SB=(BOUND=1 BZ=0);\n'
        'MULT M1=(L=0.05 K0=1e-3 K1=0.4 F1=0.02 FRINGE=3);\n'
        'LINE CELL=(DS QF D2 B D2 QD DS D1);\n'
        'LINE RING=(ORIGIN RF 23*CELL SA D1 M1 D1 SB CELL);\n'
        'FFS;\n'
        'USE RING; CELL; CALC;\n'
        'Print["TAG_TUNE ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'Print["TAG_GEO ", LINE["GX","$$$"], " ", LINE["GZ","$$$"], " ", LINE["S","$$$"], " ", LINE["GCHI2","$$$"]];\n'
        'Print["TAG_OPT ", Twiss["EX",1], " ", Twiss["EY",1], " ", Twiss["BX",1], " ", Twiss["BY",1]];\n'
        'RFSW; RAD; NOFLUC;\n'
        'b0 = {1, {{1e-4, -2e-4, 5e-5}, {1e-5, 3e-5, -2e-5}, {-1e-4, 1e-4, 2e-4}, {2e-5, -1e-5, 1e-5}, {0, 0, 0}, {1e-3, -1e-3, 0}, {1, 1, 1}}};\n'
        'r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'CALC6D;\n'
        'Print["TAG_C6 ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'Exit;\n'
        '\n'
        ,
        [1.9807966637011991, -0.00025211161142654813, 98.05000050484574, -4.92185962679303e-05], [-0.0018804025328384927, 0.0037467476532687923, 0.0003423443954423991, -0.0009309529665536643, 0.0018882980658250553, 0.00015338133681101263, -0.00045675065411340744, 0.0008566044840794724, 0.0008801216563774271, 0.00023074379011790803, -0.00042950067082070126, -0.0004202563375007856, -0.001951237611931991, 0.003140447043706955, 0.0006848404222651879, 0.00047810225468898973, -0.0015197678858306597, -0.0005208212290987632], [6.162102026149729, 4.207091964629022]),
    'f05_tilt': (
        'MOMENTUM = 3 GEV;\n'
        'DRIFT D1=(L=1.0) D2=(L=0.5) DS=(L=0.1);\n'
        'QUAD QF=(L=0.3 K1=0.7) QD=(L=0.3 K1=-0.6);\n'
        'BEND B=(L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);\n'
        'MARK ORIGIN=();\n'
        'CAVI RF=(L=0 VOLT=3E6 FREQ=5.0E8 PHI=0);\n'
        'SOL SA=(BOUND=1 GEO=1 BZ=1.0) SB=(BOUND=1 BZ=0);\n'
        'MULT M1=(L=0.05 K1=0.4 CHI1=1e-3 CHI2=-2e-3 DZ=5e-4 DX=1e-4 F1=0.02 FRINGE=3);\n'
        'LINE CELL=(DS QF D2 B D2 QD DS D1);\n'
        'LINE RING=(ORIGIN RF 23*CELL SA D1 M1 D1 SB CELL);\n'
        'FFS;\n'
        'USE RING; CELL; CALC;\n'
        'Print["TAG_TUNE ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'Print["TAG_GEO ", LINE["GX","$$$"], " ", LINE["GZ","$$$"], " ", LINE["S","$$$"], " ", LINE["GCHI2","$$$"]];\n'
        'Print["TAG_OPT ", Twiss["EX",1], " ", Twiss["EY",1], " ", Twiss["BX",1], " ", Twiss["BY",1]];\n'
        'RFSW; RAD; NOFLUC;\n'
        'b0 = {1, {{1e-4, -2e-4, 5e-5}, {1e-5, 3e-5, -2e-5}, {-1e-4, 1e-4, 2e-4}, {2e-5, -1e-5, 1e-5}, {0, 0, 0}, {1e-3, -1e-3, 0}, {1, 1, 1}}};\n'
        'r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'CALC6D;\n'
        'Print["TAG_C6 ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'Exit;\n'
        '\n'
        ,
        [1.9801290764607233, 0.00010623888950575685, 98.05000000065759, 2.0780497555820296e-05], [-0.0018822964175008645, 0.003752228183765095, 0.0003439119238877942, -0.0009317037626784058, 0.0018904350065025348, 0.00015397293175701667, -0.0004565543389482759, 0.0008559922557472218, 0.0008798892589616206, 0.00023065894502999774, -0.0004292427982522491, -0.00042015043785438035, -0.0019501288000530776, 0.0031377196673398164, 0.0006843449716977779, 0.0004781153410735032, -0.001519773235582227, -0.0005208154540261074], [6.162120415621153, 4.2071217657792594]),
    'f04_thin': (
        'MOMENTUM = 3 GEV;\n'
        'DRIFT D1=(L=1.0) D2=(L=0.5) DS=(L=0.1);\n'
        'QUAD QF=(L=0.3 K1=0.7) QD=(L=0.3 K1=-0.6);\n'
        'BEND B=(L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);\n'
        'MARK ORIGIN=();\n'
        'CAVI RF=(L=0 VOLT=3E6 FREQ=5.0E8 PHI=0);\n'
        'SOL SA=(BOUND=1 GEO=1 BZ=1.0) SB=(BOUND=1 BZ=0);\n'
        'MULT M1=(L=0 SK0=1e-4 K2=5);\n'
        'LINE CELL=(DS QF D2 B D2 QD DS D1);\n'
        'LINE RING=(ORIGIN RF 23*CELL SA D1 M1 D1 SB CELL);\n'
        'FFS;\n'
        'USE RING; CELL; CALC;\n'
        'Print["TAG_TUNE ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'Print["TAG_GEO ", LINE["GX","$$$"], " ", LINE["GZ","$$$"], " ", LINE["S","$$$"], " ", LINE["GCHI2","$$$"]];\n'
        'Print["TAG_OPT ", Twiss["EX",1], " ", Twiss["EY",1], " ", Twiss["BX",1], " ", Twiss["BY",1]];\n'
        'RFSW; RAD; NOFLUC;\n'
        'b0 = {1, {{1e-4, -2e-4, 5e-5}, {1e-5, 3e-5, -2e-5}, {-1e-4, 1e-4, 2e-4}, {2e-5, -1e-5, 1e-5}, {0, 0, 0}, {1e-3, -1e-3, 0}, {1, 1, 1}}};\n'
        'r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'CALC6D;\n'
        'Print["TAG_C6 ", Twiss["NX","$$$"]/(2 Pi), " ", Twiss["NY","$$$"]/(2 Pi)];\n'
        'Exit;\n'
        '\n'
        ,
        [1.931848400531364, -0.0004910152369088932, 98.0000000049999, -9.635163593247596e-05], [-0.0008649340544319666, 0.00133082184383616, 8.40384861359163e-06, -0.0005580330850905026, 0.0010005549907795832, 3.143086562208261e-05, -0.00032745355761049517, 0.0006926013567711668, 0.000560043187795654, 0.0001767367449943413, -0.000359656034319067, -0.00028732245953992555, -0.0020823900908169828, 0.0034539429279577868, 0.0007289041824233459, 0.00047811492063693965, -0.0015197663688581128, -0.0005208143717570671], [6.130978010476511, 4.282724437243548]),
}


def _line(txt, tag):
    return [l for l in txt.split(chr(10)) if l.startswith(tag + " ")][-1]


@pytest.mark.parametrize("name", list(FCASES))
def test_geometry_rad_tracking_and_calc6d_with_mult_in_sol_region_match_gs_k64(name):
    """同じリングで、幾何 (GX・GZ・S・GCHI2)・RAD 込みの 1 周の追跡 (x, px, y, py, z, dp の 3 粒子)・CALC6D のチューンが gs と合う (k64)"""
    src, geo, r, c6 = FCASES[name]
    out = io.StringIO()
    run_sad_string(src, out=out)
    txt = out.getvalue()
    assert [float(x) for x in _line(txt, "TAG_GEO").split()[1:5]] == pytest.approx(geo, rel=1e-8, abs=1e-12)
    m = re.search(r"TAG_R \{(.*?)\}", txt, re.S)
    got = [float(x) for x in m.group(1).replace(" ", "").replace(chr(10), "").split(",") if x][:18]
    assert got == pytest.approx(r, abs=2e-8)
    assert [float(x) for x in _line(txt, "TAG_C6").split()[1:3]] == pytest.approx(c6, abs=1e-7)
