# -*- coding: utf-8 -*-
"""PHSROT の位相のキーワード: K64 の名前表は PSIX・PSIY・PSIZ (initb1.f)。PX・PY・PZ も受ける (これまでの名前)。
これまで PSIX=0.1 と書いた PHSROT は、警告なしで恒等だった (pysad は PX・PY・PZ だけを読んでいた)。確認: PSI 名と P 名の追跡が同じで、恒等ではない (v2)。
限界: k64 モードの PHSROT の追跡は K64 が全 0 を返す誤り (B38) のまま NotImplementedError。バグを直した gs との比較は、行列の積の修正を入れた gs の出力とは未照合。"""
import io

SRC = '''MOMENTUM = 3GEV;
MARK ST = ();
PHSROT PR = (AX=0.5 BX=8 AY=-0.3 BY=3 %s);
LINE L = (ST PR);
FFS;
USE L;
NORAD; NORFSW;
b = {1, {{1e-3,2e-3},{1e-4,-1e-4},{1e-3,-2e-3},{1e-4,2e-4},{1e-3,0},{1e-3,2e-3},{1,1}}};
r = TrackParticles[b, 1, 1, 1];
$FORM = "14.8";
Print["R ", r[[2]]];
Exit;
'''


def _out(kw):
    from pysad import compat
    from pysad.ffscmd import run_sad_string
    old = compat._mode
    compat.set_mode('v2')
    try:
        buf = io.StringIO()
        run_sad_string(SRC % kw, out=buf)
    finally:
        compat.set_mode(old)
    return ''.join(l for l in buf.getvalue().splitlines() if l.startswith('R '))


def test_psi_names_equal_p_names_and_are_not_identity():
    a = _out('PSIX=0.1 PSIY=0.07 PSIZ=0.02')
    b = _out('PX=0.1 PY=0.07 PZ=0.02')
    c = _out('PSIX=0 PSIY=0 PSIZ=0')
    assert a and a == b
    assert a != c                                  # 恒等ではない (位相が回っている)
