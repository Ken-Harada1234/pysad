# -*- coding: utf-8 -*-
"""UND の磁場のキーワード B0X・B0Y (K64 の名前。単位 T)。参照は K64 の gs (WSL のビルド) の出力 (K64_phys_items_20261203/B37_UND_field_keywords)。
K64 の名前表に登録されているのは B0X・B0Y で、FBX・FBY・BX・BY は Undefined keyword (内部の定数名が FBX で、取り違えやすい)。
B0X は x 方向の運動 (F0 = B0X/pgev·c)、B0Y は y 方向の運動 (G0)。軸上の粒子の出口の変位が gs と全桁一致 (L=1 POLE=1.5 SLICE=500、3 GeV)。
軸外の粒子 (KX=3 QY=4 PHI=40、B0X=0.3 B0Y=-0.2、6 粒子) の出口も、k64 モードは gs と全桁一致 (k64 は磁場つきでも undulator.f の直訳 k_und。
B78: dpds を二重に掛ける K64 の癖まで再現する。v2 は dpds 1 回の式 k_und_field で、軸外の収束は解析式 (e B0/p)²/2·L·y と一致し gs より約 SLICE 倍強い)。
限界: 放射 (RAD)・CALC・Emittance[] は未確認。"""
import io
import re

import pytest

SRC = r'''MOMENTUM = 3 GEV;
MARK ST = ();
UND U0 = (L=1 POLE=1.5 SLICE=500);
UND UY = (L=1 POLE=1.5 SLICE=500 B0Y=0.5);
UND UX = (L=1 POLE=1.5 SLICE=500 B0X=0.5);
LINE L0 = (ST U0);
LINE LY = (ST UY);
LINE LX = (ST UX);
FFS;
NORAD; NORFSW;
b0 = {1, {{0,0},{0,0},{0,0},{0,0},{0,0},{0,0},{1,1}}};
USE L0; r = TrackParticles[b0, 1, 1, 1];
Print["TAG_NOFIELD ", Table[r[[2]][[i]][[1]], {i,1,6}]];
USE LY; r = TrackParticles[b0, 1, 1, 1];
Print["TAG_B0Y ", Table[r[[2]][[i]][[1]], {i,1,6}]];
USE LX; r = TrackParticles[b0, 1, 1, 1];
Print["TAG_B0X ", Table[r[[2]][[i]][[1]], {i,1,6}]];
Exit;
'''


def _tags(src):
    from pysad.ffscmd import run_sad_string
    buf = io.StringIO()
    run_sad_string(src, out=buf)
    out = {}
    for l in buf.getvalue().splitlines():
        m = re.match(r'^TAG_(\w+) \{(.*)\}', l)
        if m:
            out[m.group(1)] = [float(v) for v in m.group(2).split(',')]
    return out


@pytest.mark.parametrize('mode', ['k64', 'v2'])
def test_und_b0x_b0y_match_gs(mode):
    from pysad import compat
    old = compat._mode
    compat.set_mode(mode)
    try:
        t = _tags(SRC)
    finally:
        compat.set_mode(old)
    assert t['NOFIELD'] == [0.0] * 6
    assert abs(t['B0Y'][2] - 0.0011249787892187355) < 1e-15 and all(abs(v) < 1e-15 for i, v in enumerate(t['B0Y']) if i != 2)
    assert abs(t['B0X'][0] + 0.0011249787892187355) < 1e-15 and all(abs(v) < 1e-15 for i, v in enumerate(t['B0X']) if i != 0)


SRC_OFFAXIS = r'''MOMENTUM = 3 GEV;
MARK ST = ();
UND U1 = (L=1.2 POLE=4 SLICE=300 B0X=0.3 B0Y=-0.2 KX=3 QY=4 PHI=40);
LINE L1 = (ST U1);
FFS;
NORAD; NORFSW;
n = 6;
b = {1, {Table[1e-3*Sin[0.7*i],{i,n}], Table[1e-4*Cos[0.3*i],{i,n}], Table[1e-3*Cos[0.9*i],{i,n}], Table[1e-4*Sin[0.4*i],{i,n}], Table[2e-3*Sin[0.5*i],{i,n}], Table[1e-3*Cos[0.2*i],{i,n}], Table[1,{i,n}]}};
USE L1; r = TrackParticles[b, 1, 1, 1];
$FORM = "16.10";
Do[Print["R ", i, " ", r[[2]][[1,i]], " ", r[[2]][[2,i]], " ", r[[2]][[3,i]], " ", r[[2]][[4,i]], " ", r[[2]][[5,i]], " ", r[[2]][[6,i]]], {i,n}];
Exit;
'''
REF_OFFAXIS = [[1.0, 0.00075875329521, 9.5533405548e-05, 0.00066828887154, 3.8939350258e-05, 0.0, 0.00098006657784], [2.0, 0.0010843971, 8.2533393613e-05, -0.0001412093088, 7.173495208e-05, 0.0, 0.000921060994], [3.0, 0.00093773044808, 6.2161248243e-05, -0.0007923296469, 9.3204914064e-05, 0.0, 0.00082533561491], [4.0, 0.00037842970237, 3.6236658956e-05, -0.0007768964332, 9.9958725459e-05, 0.0, 0.00069670670935], [5.0, -0.0003423017163, 7.0751780162e-06, -0.0001017340424, 9.0930089531e-05, 0.0, 0.00054030230587], [6.0, -0.0008988221443, -2.271852353e-05, 0.00071572942361, 6.7545282732e-05, 0.0, 0.00036235775448]]


def test_und_offaxis_matches_gs_in_k64():
    """軸外の粒子 (KX・QY・PHI つき): k64 は gs と全桁一致。v2 は違う (B78 の dpds の二重掛けを直した式)"""
    from pysad import compat
    from pysad.ffscmd import run_sad_string
    old = compat._mode
    compat.set_mode('k64')
    try:
        buf = io.StringIO()
        run_sad_string(SRC_OFFAXIS, out=buf)
    finally:
        compat.set_mode(old)
    got = [[float(v) for v in l.split()[1:]] for l in buf.getvalue().splitlines() if re.match(r'^R +[0-9]', l)]
    assert len(got) == len(REF_OFFAXIS) == 6
    for r, q in zip(got, REF_OFFAXIS):
        for a, b in zip(r, q):
            assert abs(a - b) <= 1e-9 * max(abs(b), 1e-4), (r, q)
