# -*- coding: utf-8 -*-
"""周長 約 3 km (7 GeV と 4 GeV 級) の 2 つの大きなリングを gs と比べて見つかった 2 件の不具合の試験 (ラティスの名前・ファイルは載せない)。基準は、WSL の gs (SAD Ver.1.4.4.2k64) で同じ台本を動かした出力。

1. 薄い MULT (L なし) で FRINGE があり、K3 以上か SK3 以上が 0 でないと、`TrackParticles` が ZeroDivisionError (`General::wrongtype`) で止まっていた
   (`track6._tmulti_ens` の `abs(ak)/al` が al = 0)。Fortran は 0 割りで Inf になり (Inf > eps) は真。al = 0 は真として扱う。
2. 逆向き (`-MARK`) の OFFSET 付き MARK の位置 (s・幾何)。SADHelp: 「OFFSET の値は LINE の向きを考慮して解釈する。LINE A の中の MARK は LINE -A の中でも同じ位置を表す」。
   FFS の表示・fit の位置 (ffscmd `_mark_offset`) は反転していたが、geo.py の tfgeo の MARK の OFFSET が反転せず、s と幾何が gs と違った。

台本の数値 (s と 1 周の追跡) は gs の出力。相対 1e-11 で比べる。
"""
from __future__ import annotations

import io
import re

import pytest

from pysad.ffscmd import run_sad_string

LAT = '''MOMENTUM = 3GEV;
DRIFT D1 = (L=1.0) D2 = (L=0.5) DS = (L=0.1);
QUAD  QF = (L=0.3 K1=0.7) QD = (L=0.3 K1=-0.6);
BEND  B  = (L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);
MARK  ORIGIN = ();
MARK  PA = (OFFSET=1.5) PB = (OFFSET=-0.5);
CAVI RF = (L=0 VOLT=1.5E6 FREQ=5.0E8 PHI=0);
MULT  MT = (FRINGE=3 F1=.01 K1=1e-4 SK1=5e-5 K2=1e-3 K3=1e-2 SK3=2e-2 SK4=3e-1);
LINE CELL = (DS QF -PA D2 B D2 PA QD PB DS D1 -PB QF MT);
LINE RING = (ORIGIN RF 6*CELL);
FFS;
USE RING;
CELL;
CALC;
'''
B0 = ('b0 = {{1e-4,-2e-4,0,3e-4}, {2e-5,1e-5,-3e-5,1e-4}, {1e-4,2e-4,-2e-4,1e-4}, {-1e-5,2e-5,3e-5,-1e-5}, '
      '{0,0,0,0}, {0,1e-3,-1e-3,0}, {1,1,1,1}};\n')

# gs の出力 (K64 の gs、WSL)。TAG_S: PA.1 (-PA、QF の後)・PA.2 (PA、QD の前)・PB.1 (PB、QD の後)・PB.2 (-PB、QF の前) の s と QF.1・QD.1・QF.2 の s
GS_S = [.25, 2.75, 2.75, 4.15, .1, 2.6, 4.0]
GS_T = [[.03798163293843709, -.4727315752367569, .3511521079909544, .025765074844464934],
        [-.008311154273073749, .17319299521000386, -.10400819977209387, -.005625831587310372],
        [.0024890776094350486, .005265976647455206, -.003399281097944379, .0024914100671884097],
        [.00039798613877924517, -.002729020754395029, .0008293365321914062, .000400346642690881]]


def _run(extra):
    out = io.StringIO()
    ffs, I = run_sad_string(LAT + extra, out=out)
    return out.getvalue(), I


def test_thin_mult_with_fringe_and_high_order_tracks_like_gs():
    """薄い MULT + FRINGE + K3・SK3・SK4 を含むリングの 1 周の追跡 (ZeroDivisionError にならず、gs と 1e-11 で一致)"""
    out, I = _run(B0 + 'r = TrackParticles[{1, b0}, 1, 1, 1]; x = r[[2]][[1]]; px = r[[2]][[2]]; y = r[[2]][[3]]; py = r[[2]][[4]];\n')
    assert 'ZeroDivision' not in out and 'wrongtype' not in out, out
    for name, ref in zip(('x', 'px', 'y', 'py'), GS_T):
        got = list(I.get(name))
        assert got == pytest.approx(ref, rel=1e-11, abs=1e-15), (name, got, ref)


def test_thin_mult_fringe_k3_single_element_does_not_divide_by_zero():
    """最小の組 (FRINGE=3 と SK3 だけの薄い MULT) でも、1 要素の追跡が止まらない"""
    src = ('MOMENTUM = 7007290000;\nDRIFT D1 = (L=1.0);\nMULT M1=(FRINGE=3 SK3=5e-5);\nLINE RING = (D1 M1 D1);\nFFS;\nUSE RING;\n'
           'b0 = {{1e-4,-2e-4}, {2e-5,1e-5}, {1e-4,2e-4}, {-1e-5,2e-5}, {0,0}, {0,1e-3}, {1,1}};\n'
           'r = TrackParticles[{2, b0}, 3]; ok = Length[r[[2]]];\n')
    out = io.StringIO()
    ffs, I = run_sad_string(src, out=out)
    assert 'ZeroDivision' not in out.getvalue() and 'wrongtype' not in out.getvalue(), out.getvalue()
    assert I.get('ok') == 7


def test_reversed_mark_offset_position_matches_gs():
    """逆向き (-MARK) の OFFSET 付き MARK の s: gs と同じ。-PA (OFFSET=1.5) は前の QF の中心、-PB (OFFSET=-0.5) は次の QF の中心"""
    out, I = _run('s1 = LINE["S","PA.1"]; s2 = LINE["S","PA.2"]; s3 = LINE["S","PB.1"]; s4 = LINE["S","PB.2"]; '
                  'q1 = LINE["S","QF.1"]; q2 = LINE["S","QD.1"]; q3 = LINE["S","QF.2"];\n')
    got = [I.get(k) for k in ('s1', 's2', 's3', 's4', 'q1', 'q2', 'q3')]
    assert got == pytest.approx(GS_S, abs=1e-12)
    # 意味: -PA は QF.1 の中心 (QF.1 の入口 .1 + L/2)、PA は QD.1 の中心、PB は QD.1 の中心、-PB は QF.2 の中心
    assert got[0] == pytest.approx(got[4] + 0.15) and got[1] == pytest.approx(got[5] + 0.15)
    assert got[2] == pytest.approx(got[5] + 0.15) and got[3] == pytest.approx(got[6] + 0.15)
