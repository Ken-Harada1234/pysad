# -*- coding: utf-8 -*-
"""逆向きに置いた BEND・MULT・QUAD (`-BEND` など) の端のフリンジの向き。

K64 の `tpara` は、逆向きの要素 (`cmp%ori = .false.`) で入口と出口を入れ替える: BEND・MULT は FB1↔FB2、MULT・QUAD は FRINGE (FRMD) の 1↔2 と
F1K1F↔F1K1B・F2K1F↔F2K1B。pysad は入れ替えていなかった (FB1≠FB2 の逆向きの BEND は gs と 1e-8、FRINGE=1 の逆向きの四極は 3e-5 ずれた)。
基準は gs (SAD Ver.1.4.4.2k64。T19 を当てた /SAD の gs、2026-12-02) の `TrackParticles` の 1 回の出力 (x, px, y, py, z, dp の 3 粒子分)。
v2 は MULT の K0 + K1 で k64 と 6e-9 違う (本体の刻み) ので、MULT の 3 件は k64 だけ。
"""
from __future__ import annotations

import io
import re

import pytest

from pysad.ffscmd import run_sad_string

CASES = {
    'r01_bend_fwd': (
        'MOMENTUM = 7 GEV;\n'
        'MARK MK0=();\n'
        'BEND BW=(L=0.216174 K0=0.0107248 FRINGE=1 FB1=0.2036 FB2=0.146736);\n'
        'LINE LA=(MK0 BW);\n'
        'FFS;\n'
        'NORAD; NORFSW;\n'
        '$FORM = "20.14";\n'
        'b0 = {1, {{1e-3, -2e-3, 5e-4}, {1e-4, 3e-4, -2e-4}, {-1e-3, 1e-3, 2e-3}, {2e-4, -1e-4, 1e-4}, {0, 0, 0}, {1e-3, -2e-3, 0}, {1, 1, 1}}};\n'
        'USE LA; r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'exit;\n'
        '\n'
        ,
        [-0.000136446406215, -0.0030966637726, -0.000702484334963, -0.0106248, -0.0104248, -0.0109248, -0.000956824534614, 0.0009783537912989, 0.00202165822529, 0.0002003678804208, -0.000100379273983, 9.921261947967e-05, 0.0, 0.0, 0.0, 0.001, -0.002, 0.0]),
    'r02_bend_rev': (
        'MOMENTUM = 7 GEV;\n'
        'MARK MK0=();\n'
        'BEND BW=(L=0.216174 K0=0.0107248 FRINGE=1 FB1=0.2036 FB2=0.146736);\n'
        'LINE LA=(MK0 -BW);\n'
        'FFS;\n'
        'NORAD; NORFSW;\n'
        '$FORM = "20.14";\n'
        'b0 = {1, {{1e-3, -2e-3, 5e-4}, {1e-4, 3e-4, -2e-4}, {-1e-3, 1e-3, 2e-3}, {2e-4, -1e-4, 1e-4}, {0, 0, 0}, {1e-3, -2e-3, 0}, {1, 1, 1}}};\n'
        'USE LA; r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'exit;\n'
        '\n'
        ,
        [-0.000136528685661, -0.00309649871833, -0.000702484333945, -0.0106248, -0.0104248, -0.0109248, -0.00095681950124, 0.0009783487276236, 0.00202164813433, 0.0002003688847219, -0.000100379777933, 9.921313014799e-05, 0.0, 0.0, 0.0, 0.001, -0.002, 0.0]),
    'r03_mult_rev_f3': (
        'MOMENTUM = 7 GEV;\n'
        'MARK MK0=();\n'
        'MULT MM=(L=0.2 K0=0.01 K1=0.3 FRINGE=3 FB1=0.2 FB2=0.1 F1=0.02);\n'
        'LINE LA=(MK0 -MM);\n'
        'FFS;\n'
        'NORAD; NORFSW;\n'
        '$FORM = "20.14";\n'
        'b0 = {1, {{1e-3, -2e-3, 5e-4}, {1e-4, 3e-4, -2e-4}, {-1e-3, 1e-3, 2e-3}, {2e-4, -1e-4, 1e-4}, {0, 0, 0}, {1e-3, -2e-3, 0}, {1, 1, 1}}};\n'
        'USE LA; r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'exit;\n'
        '\n'
        ,
        [-4.17926132762e-06, -0.00287757182004, -0.000549606924874, -0.01010014752604, -0.00901487440935, -0.01024262470265, -0.000989768737369, 0.00100997806066, 0.00208052367026, -9.66174954271e-05, 0.0001996835956059, 0.0007082850631761, 0.0, 0.0, 0.0, 0.001, -0.002, 0.0]),
    'r04_mult_rev_f1': (
        'MOMENTUM = 7 GEV;\n'
        'MARK MK0=();\n'
        'MULT MM=(L=0.2 K0=0.01 K1=0.3 FRINGE=1 FB1=0.2 FB2=0.1 F1=0.02);\n'
        'LINE LA=(MK0 -MM);\n'
        'FFS;\n'
        'NORAD; NORFSW;\n'
        '$FORM = "20.14";\n'
        'b0 = {1, {{1e-3, -2e-3, 5e-4}, {1e-4, 3e-4, -2e-4}, {-1e-3, 1e-3, 2e-3}, {2e-4, -1e-4, 1e-4}, {0, 0, 0}, {1e-3, -2e-3, 0}, {1, 1, 1}}};\n'
        'USE LA; r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'exit;\n'
        '\n'
        ,
        [-4.20038540636e-06, -0.00287760392823, -0.000549691635835, -0.01010014340118, -0.00901487190021, -0.01024259401884, -0.00098973517389, 0.00100994796621, 0.00208045298275, -9.65674633134e-05, 0.0001996461473773, 0.0007081662519738, 0.0, 0.0, 0.0, 0.001, -0.002, 0.0]),
    'r05_mult_fwd_f1': (
        'MOMENTUM = 7 GEV;\n'
        'MARK MK0=();\n'
        'MULT MM=(L=0.2 K0=0.01 K1=0.3 FRINGE=1 FB1=0.2 FB2=0.1 F1=0.02);\n'
        'LINE LA=(MK0 MM);\n'
        'FFS;\n'
        'NORAD; NORFSW;\n'
        '$FORM = "20.14";\n'
        'b0 = {1, {{1e-3, -2e-3, 5e-4}, {1e-4, 3e-4, -2e-4}, {-1e-3, 1e-3, 2e-3}, {2e-4, -1e-4, 1e-4}, {0, 0, 0}, {1e-3, -2e-3, 0}, {1, 1, 1}}};\n'
        'USE LA; r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'exit;\n'
        '\n'
        ,
        [-4.01087055175e-06, -0.00287776677023, -0.000549485885832, -0.01010041461826, -0.0090150319697, -0.01024286359349, -0.00098980173774, 0.00101000854199, 0.00208059116989, -9.70749137467e-05, 0.0002000744430097, 0.0007092378952275, 0.0, 0.0, 0.0, 0.001, -0.002, 0.0]),
    'r06_bend_rev_angle': (
        'MOMENTUM = 7 GEV;\n'
        'MARK MK0=();\n'
        'BEND BW=(L=0.5 ANGLE=0.1 E1=0.3 E2=0.1 FRINGE=1 FB1=0.2 FB2=0.1);\n'
        'LINE LA=(MK0 -BW);\n'
        'FFS;\n'
        'NORAD; NORFSW;\n'
        '$FORM = "20.14";\n'
        'b0 = {1, {{1e-3, -2e-3, 5e-4}, {1e-4, 3e-4, -2e-4}, {-1e-3, 1e-3, 2e-3}, {2e-4, -1e-4, 1e-4}, {0, 0, 0}, {1e-3, -2e-3, 0}, {1, 1, 1}}};\n'
        'USE LA; r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'exit;\n'
        '\n'
        ,
        [0.00107060852933, -0.00189153192336, 0.0003981389210746, 0.0001877791079213, 0.0001234285087733, -0.000205606835466, -0.000899405041812, 0.0009492233577388, 0.00204870858265, 0.0002055207971584, -0.000105798024878, 8.7761077174e-05, 0.0, 0.0, 0.0, 0.001, -0.002, 0.0]),
    'r07_quad_rev_f1': (
        'MOMENTUM = 7 GEV;\n'
        'MARK MK0=();\n'
        'QUAD QQ=(L=0.4 K1=0.5 FRINGE=1 F1=0.05 F2=0.02);\n'
        'LINE LA=(MK0 -QQ);\n'
        'FFS;\n'
        'NORAD; NORFSW;\n'
        '$FORM = "20.14";\n'
        'b0 = {1, {{1e-3, -2e-3, 5e-4}, {1e-4, 3e-4, -2e-4}, {-1e-3, 1e-3, 2e-3}, {2e-4, -1e-4, 1e-4}, {0, 0, 0}, {1e-3, -2e-3, 0}, {1, 1, 1}}};\n'
        'USE LA; r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'exit;\n'
        '\n'
        ,
        [0.0009307028763611, -0.00165581961954, 0.0003629639296982, -0.000393289552683, 0.00123721197943, -0.000422027004437, -0.00101143651546, 0.00105010758747, 0.0022158155433, -0.00029654039754, 0.0004067309335644, 0.00114398297966, 0.0, 0.0, 0.0, 0.001, -0.002, 0.0]),
    'r08_quad_fwd_f1': (
        'MOMENTUM = 7 GEV;\n'
        'MARK MK0=();\n'
        'QUAD QQ=(L=0.4 K1=0.5 FRINGE=1 F1=0.05 F2=0.02);\n'
        'LINE LA=(MK0 QQ);\n'
        'FFS;\n'
        'NORAD; NORFSW;\n'
        '$FORM = "20.14";\n'
        'b0 = {1, {{1e-3, -2e-3, 5e-4}, {1e-4, 3e-4, -2e-4}, {-1e-3, 1e-3, 2e-3}, {2e-4, -1e-4, 1e-4}, {0, 0, 0}, {1e-3, -2e-3, 0}, {1, 1, 1}}};\n'
        'USE LA; r = TrackParticles[b0, 1, 1, 1];\n'
        'Print["TAG_R ", Flatten[Take[r[[2]], 6]]];\n'
        'exit;\n'
        '\n'
        ,
        [0.0009425327080606, -0.00167962197985, 0.0003688915384384, -0.000394472429534, 0.00123364046895, -0.000419655246225, -0.00102461681179, 0.00106336622614, 0.00224222882467, -0.000299176626194, 0.000408058414802, 0.0011426639884, 0.0, 0.0, 0.0, 0.001, -0.002, 0.0]),
}
ALL = ['r01_bend_fwd', 'r02_bend_rev', 'r03_mult_rev_f3', 'r04_mult_rev_f1', 'r05_mult_fwd_f1', 'r06_bend_rev_angle', 'r07_quad_rev_f1', 'r08_quad_fwd_f1']
V2 = ['r01_bend_fwd', 'r02_bend_rev', 'r06_bend_rev_angle', 'r07_quad_rev_f1', 'r08_quad_fwd_f1']


def _run(name):
    src, ref = CASES[name]
    out = io.StringIO()
    run_sad_string(src, out=out)
    m = re.search(r"TAG_R\s*\{(.*?)\}", out.getvalue().replace("\n", " "))
    assert m, out.getvalue()[-400:]
    return [float(x) for x in m.group(1).replace(" ", "").split(",") if x][:18], ref


@pytest.mark.parametrize("name", ALL)
def test_reversed_element_matches_gs_k64(name):
    got, ref = _run(name)
    assert got == pytest.approx(ref, abs=1e-9, rel=1e-9), (name, max(abs(a - b) for a, b in zip(got, ref)))


@pytest.mark.parametrize("name", V2)
def test_reversed_element_matches_gs_v2(v2_mode, name):
    got, ref = _run(name)
    assert got == pytest.approx(ref, abs=1e-9, rel=1e-9), (name, max(abs(a - b) for a, b in zip(got, ref)))


def test_ffs_reads_the_definition_side_of_reversed_attributes():
    """FFS の LINE["FB1"]・LINE["FRINGE"] は、逆向きの要素でも定義の値を返す (parser が入れ替えた値でなく)"""
    src = "MOMENTUM = 7 GEV; MARK MK0=(); MULT MM=(L=0.2 K0=0.01 K1=0.3 FRINGE=1 FB1=0.2 FB2=0.1);" \
          " BEND BW=(L=0.2 K0=0.01 FRINGE=1 FB1=0.2 FB2=0.1); QUAD QQ=(L=0.4 K1=0.5 FRINGE=1);" \
          " LINE LA=(MK0 -MM -BW -QQ);\nFFS;\nUSE LA;\n" \
          " Print[\"RES \", LINE[\"FB1\",2], \" \", LINE[\"FB2\",2], \" \", LINE[\"FRINGE\",2], \" \", LINE[\"FB1\",3], \" \", LINE[\"FB2\",3], \" \", LINE[\"FRINGE\",4]]; exit;"
    out = io.StringIO()
    run_sad_string(src, out=out)
    m = re.search(r"^RES\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)", out.getvalue(), re.M)
    assert m, out.getvalue()[-400:]
    v = [float(x) for x in m.groups()]
    assert v == pytest.approx([0.2, 0.1, 1.0, 0.2, 0.1, 1.0])
