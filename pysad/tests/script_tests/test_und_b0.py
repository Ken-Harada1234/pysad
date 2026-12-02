# -*- coding: utf-8 -*-
"""UND の磁場のキーワード B0X・B0Y (K64 の名前。単位 T)。参照は K64 の gs (WSL のビルド) の出力 (K64_phys_items_20261203/B37_UND_field_keywords)。
K64 の名前表に登録されているのは B0X・B0Y で、FBX・FBY・BX・BY は Undefined keyword (内部の定数名が FBX で、取り違えやすい)。
B0X は x 方向の運動 (F0 = B0X/pgev·c)、B0Y は y 方向の運動 (G0)。軸上の粒子の出口の変位が gs と全桁一致 (L=1 POLE=1.5 SLICE=500、3 GeV)。
限界: 確かめたのは軸上の粒子だけ。軸外の粒子の垂直の収束は、gs が pysad (undulator.f の直訳) より約 250 倍弱い (B0X=2 T、y=1 mm の粒子で y' の変化が gs 9.6e-8、pysad 2.4e-5。
解析式の (e B0/p)²/2·L·y = 2.4e-5 は pysad と一致)。K64 の側の調査が要る。放射・CALC・Emittance[] は未確認。"""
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
