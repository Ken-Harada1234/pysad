# -*- coding: utf-8 -*-
"""ANGLE≠0 の MULT のフリンジ FB1/FB2 (CALC のチューンと Emittance[]・EMIT)。参照は K64 の gs (WSL のビルド) の出力 (k64 モード)。
K64 の tmultae は、スライスの長さ aln をフリンジの分だけ縮め、tbende を alcorr=.false. で呼ぶ (長さの補正を二重にしない)。
条件: 3 GeV、MULT L=1.2 ANGLE=0.1963495 K1=0.05 FRINGE=3 を 32 セル (QF D2 M D2 QD D1) に並べたリング、CAVI 1.5 MV、RAD。
確認: チューンは全桁 (10 桁)、εx は 5 桁一致、εz は 6e-6 以内。限界: 追跡 (TrackParticles) は別 (multa.py)。F1 つきの ANGLE≠0 の MULT は未対応のまま。"""
import io
import re

import pytest

SRC = r'''MOMENTUM = 3GEV;
DRIFT D1 = (L=1) D2 = (L=0.5);
QUAD QF = (L=0.3 K1=0.7) QD = (L=0.3 K1=-0.6);
MULT M = (L=1.2 ANGLE=0.19634954084936207 K1=0.05 FB1=%s FB2=%s FRINGE=3);
CAVI RFC = (VOLT=1.5e6 HARM=64);
MARK ST = ();
LINE CELL1 = (QF D2 M D2 QD D1);
LINE RING = (ST 32*CELL1 RFC);
FFS;
USE RING;
CELL; RAD; NOFLUC; RFSW; CALC; EMIT;
$FORM = "16.10";
Print["TUNE ", Twiss["NX","$$$"], " ", Twiss["NY","$$$"]];
Exit;
'''
# FB1, FB2: (NX, NY, εx, εz)
REF = {
    ('0', '0'): (47.1680370279, 26.6720480058, 1.23951e-7, None),
    ('0.3', '0'): (47.1675032491, 26.5963203523, 1.19358e-7, 4.14796e-5),
    ('0', '0.2'): (47.1677997923, 26.5819464512, 1.21292e-7, 4.20803e-5),
}


@pytest.mark.parametrize('fb', sorted(REF))
def test_mult_angle_fb_matches_gs(fb):
    from pysad.ffscmd import run_sad_string
    buf = io.StringIO()
    run_sad_string(SRC % fb, out=buf)
    out = buf.getvalue()
    nx, ny, ex, ez = REF[fb]
    tune = [float(v) for v in re.findall(r'[-+]?\d+\.\d+', [l for l in out.splitlines() if l.startswith('TUNE ')][0])]
    assert abs(tune[0] - nx) < 1e-8 and abs(tune[1] - ny) < 1e-8, (fb, tune)
    m = re.search(r'Emittance X\s*=\s*([-+0-9.Ee]+) m', out)
    assert abs(float(m.group(1)) - ex) <= 1e-5 * ex, (fb, m.group(1))
    if ez is not None:
        m = re.search(r'Emittance Z\s*=\s*([-+0-9.Ee]+) m', out)
        assert abs(float(m.group(1)) - ez) <= 6e-6 * ez + 1e-10, (fb, m.group(1))


def test_mult_angle_f1_is_ignored_like_k64():
    """ANGLE≠0 の MULT の F1 は、K64 では光学・追跡とも効かない (tmulta・tmultae が F1 を受け取らない。gs で F1=0.1 と 0 が全桁一致)。pysad も同じ (これまでは NotImplementedError)"""
    from pysad.ffscmd import run_sad_string
    src = SRC % ('0', '0')
    buf0, buf1 = io.StringIO(), io.StringIO()
    run_sad_string(src, out=buf0)
    run_sad_string(src.replace('FRINGE=3)', 'FRINGE=3 F1=0.1)'), out=buf1)
    t0 = [l for l in buf0.getvalue().splitlines() if l.startswith('TUNE ')]
    t1 = [l for l in buf1.getvalue().splitlines() if l.startswith('TUNE ')]
    assert t0 and t0 == t1
    assert 'NaN' not in buf1.getvalue()
    assert abs(float(t1[0].split()[1]) - 47.1680370279) < 1e-8          # gs の値


def test_mult_angle_volt_is_ignored_like_k64():
    """ANGLE≠0 の MULT の VOLT は、K64 では光学・追跡とも効かない (tmultae・tmulta に RF が無い。gs で VOLT=1e5 と 0 が全桁一致)。pysad も同じ (これまでは NotImplementedError)"""
    from pysad.ffscmd import run_sad_string
    src = SRC % ('0', '0')
    buf0, buf1 = io.StringIO(), io.StringIO()
    run_sad_string(src, out=buf0)
    run_sad_string(src.replace('FRINGE=3)', 'FRINGE=3 VOLT=1e5 HARM=64)'), out=buf1)
    assert 'NaN' not in buf1.getvalue()
    t0 = [l for l in buf0.getvalue().splitlines() if l.startswith('TUNE ')]
    t1 = [l for l in buf1.getvalue().splitlines() if l.startswith('TUNE ')]
    assert t0 and t0 == t1
