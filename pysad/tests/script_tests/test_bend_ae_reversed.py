# -*- coding: utf-8 -*-
"""逆向きに置いた BEND (`-B`) の AE1・AE2・E1・E2・K1 の入れ替え。参照は K64 の gs (WSL のビルド) の出力 (k64 モード)。
条件: 3 GeV、BEND L=1.2 ANGLE=0.1963495 E1=0.4 E2=0.6 AE1=0.02 AE2=-0.015 K1=0.05 を、順向き 6 セル + 逆向き 6 セル (`-B`) に並べたリング。
確認: CALC (CELL) のチューン・βx は gs と全桁一致 (16 桁表示)、TrackParticles (20 粒子 3 周) も全桁一致。
限界: BEND だけ。MULT・F1・FB1・FB2 の逆向きは別 (docs/31)。"""
import io
import re

CALC_SRC = r'''MOMENTUM = 3GEV;
DRIFT D1 = (L=1) D2 = (L=0.5);
QUAD QF = (L=0.3 K1=0.7) QD = (L=0.3 K1=-0.6);
BEND B = (L=1.2 ANGLE=0.19634954084936207 E1=0.4 E2=0.6 AE1=0.02 AE2=-0.015 K1=0.05);
CAVI RFC = (VOLT=1.5e6 HARM=64);
MARK ST = ();
LINE CELL1 = (QF D2 B D2 QD D1);
LINE CELLR = (QF D2 -B D2 QD D1);
LINE RING = (ST 6*CELL1 6*CELLR RFC);
FFS;
USE RING;
CELL; NORAD; NOFLUC; CALC;
$FORM = "16.10";
Print["TUNE ", Twiss["NX","$$$"], " ", Twiss["NY","$$$"]];
Print["BX ", Twiss["BX",{10,40,70}]];
Exit;
'''
TRACK_SRC = r'''MOMENTUM = 3GEV;
DRIFT D1 = (L=1) D2 = (L=0.5);
QUAD QF = (L=0.3 K1=0.7) QD = (L=0.3 K1=-0.6);
BEND B = (L=1.2 ANGLE=0.19634954084936207 E1=0.4 E2=0.6 AE1=0.02 AE2=-0.015 K1=0.05);
CAVI RFC = (VOLT=1.5e6 HARM=64);
MARK ST = ();
LINE CELL1 = (QF D2 B D2 QD D1);
LINE CELLR = (QF D2 -B D2 QD D1);
LINE RING = (ST 6*CELL1 6*CELLR RFC);
FFS;
USE RING;
TRPT; INS; NORAD; NOFLUC; RFSW;
n = 20;
x0  = Table[1e-3*Sin[0.37*i], {i, n}];
px0 = Table[1e-4*Cos[0.11*i], {i, n}];
y0  = Table[1e-3*Cos[0.23*i], {i, n}];
py0 = Table[1e-4*Sin[0.71*i], {i, n}];
z0  = Table[0.003*Sin[0.13*i], {i, n}];
dp0 = Table[1e-3*Cos[0.31*i], {i, n}];
fl0 = Table[1, {i, n}];
r = TrackParticles[{1, {x0, px0, y0, py0, z0, dp0, fl0}}, 1, 1, 3];
$FORM = "16.10";
res = r[[2]];
Do[Print["R ", k, " ", res[[k, 1]], " ", res[[k, 7]], " ", res[[k, 20]]], {k, 6}];
Exit;
'''
CALC_REF_TUNE = [17.1126578514, 10.9346988061]
CALC_REF_BX = [3.9377588791, 3.9366798340, 3.9342570896]
TRACK_REF = [
    [1.0, 3.4042782625E-4, -6.845027934E-4, -.0010023551],
    [2.0, 1.2318612271E-4, -5.025869600E-4, -7.499796059E-4],
    [3.0, .0018440314, -3.400852565E-4, 8.8899574197E-5],
    [4.0, -.0011703570, 1.7439230332E-4, 2.8587472050E-7],
    [5.0, -.0019914312, .0036525402, -9.751191925E-4],
    [6.0, 9.3656977674E-4, -5.197331982E-4, 9.9785089918E-4],
]


def _out(src):
    from pysad.ffscmd import run_sad_string
    buf = io.StringIO()
    run_sad_string(src, out=buf)
    return buf.getvalue()


def _nums(s):
    return [float(v) for v in re.findall(r'[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?', s)]


def test_reversed_bend_ae_calc_matches_gs():
    out = _out(CALC_SRC)
    tune = [_nums(l[4:]) for l in out.splitlines() if l.startswith('TUNE ')][0]
    bx = [_nums(l[2:]) for l in out.splitlines() if l.startswith('BX ')][0]
    for a, b in zip(tune, CALC_REF_TUNE):
        assert abs(a - b) < 1e-9, (tune, CALC_REF_TUNE)
    for a, b in zip(bx, CALC_REF_BX):
        assert abs(a - b) < 1e-9, (bx, CALC_REF_BX)


def test_reversed_bend_ae_tracking_matches_gs():
    rows = [[float(v) for v in l.split()[1:]] for l in _out(TRACK_SRC).splitlines() if l.startswith('R ')]
    assert len(rows) == len(TRACK_REF) == 6
    for r, q in zip(rows, TRACK_REF):
        for a, b in zip(r, q):
            assert abs(a - b) <= 1e-9 * max(abs(b), 1e-3), (r, q)
