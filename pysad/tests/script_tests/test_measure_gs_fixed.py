# -*- coding: utf-8 -*-
"""FFS の MEASURE (v2 モード) を、バグを直した K64 の gs と照合する。gs の出力は K64_phys_items_20261203/B42_TRCOD_sigsegv/evidence (受け取った K64 は MEASURE が無出力。
tracke.f・trcoda.f・ttinit.f の旧い呼び出しを直した複製で出した。patch は同じフォルダ)。
確認: 先頭の MARK の DP (MARK の定義の DP=0 なら運動量の広がりは 0 で分散が出ない) を使う (これまでは大域変数 DP の既定 0.01 を使い、DP=0 の MARK で ε・Twiss が違った)。
統計のブロック全体 (重心・分散行列・ε・Twiss・ビームサイズ) が、表示の全桁で一致 (粒子の乱数列まで同じ)。
条件: 1 GeV の輸送路 (長さ 9.2 m)、NP=500 と 20000、GAUSS。限界: TRCOD・MVCOD・STNCOD・ORBITJITTER・ALIGN の gs との照合は別 (差が残る)。k64 モードの MEASURE は途中の位置が未対応 (K64 のまま)。"""
import io
import re

import pytest

SRC_MIN = r'''MOMENTUM = 1 GEV;
MARK M0 = (BX=8 BY=3 AX=0.5 AY=-0.3 EX=0.2 EPX=0.01 EMITX=1E-16 EMITY=1E-16 DP=1E-5) MM=();
DRIFT D1 = (L=1.0);
QUAD QF = (L=0.3 K1=0.25) QD=(L=0.3 K1=-0.25);
BEND B1 = (L=1 ANGLE=0.05);
LINE TL = (M0 QF D1 B1 D1 QD D1 MM B1 D1 QF D1 QD D1);
FFS;
USE TL;
INS; CALC;
NP=500; GAUSS;
Print["TAG_BEFORE_MEASURE"];
MEASURE MM;
Print["TAG_AFTER_MEASURE"];
Exit;
'''

SRC_DP0 = r'''MOMENTUM = 1 GEV;
MARK M0 = (BX=8 BY=3 AX=0.5 AY=-0.3 EX=0.2 EPX=0.01 EMITX=1E-16 EMITY=1E-16 DP=0) MM=();
DRIFT D1 = (L=1.0);
QUAD QF = (L=0.3 K1=0.25) QD=(L=0.3 K1=-0.25);
BEND B1 = (L=1 ANGLE=0.05);
LINE TL = (M0 QF D1 B1 D1 QD D1 MM B1 D1 QF D1 QD D1);
FFS;
USE TL;
INS; CALC;
NP=20000; GAUSS;
Print["TAG_BEFORE_TRCOD"];
MEASURE $$$;
Print["TAG_AFTER_TRCOD"];
Exit;
'''

REF = {'min': ' Statistics at MM:   particles =  500\n RAD: F, RFSW: T, GAUSS: T, DP = 1.0000E-5, DP0 =   .000000, GCUT = 1.000E300\n                    x     px/p0         y     py/p0         z     dp/p0 \n   C of M :  6.083E-08 1.462E-08-1.858E-09 3.252E-10-2.034E-09 2.877E-07\n        x :  4.032E-12\n    px/p0 :  9.403E-13 2.193E-13\n        y : -3.443E-17-1.153E-17 1.585E-15\n    py/p0 :  1.292E-16 3.004E-17-8.269E-17 9.867E-18\n        z : -1.397E-13-3.256E-14 5.972E-19-4.493E-18 4.839E-15\n    dp/p0 :  1.938E-11 4.520E-12-1.146E-16 6.279E-16-6.715E-13 9.320E-11\n x-y projected(coupled) parameters:\n emitx: 1.0210E-16 bx:  4.352     ax: -1.951     ex: 0.2080     epx: 4.8497E-02\n emity: 9.3788E-17 by:  16.90     ay: 0.8817     ey:-1.2293E-06 epy: 6.7373E-06\n x-y decoupled parameters:\n emitu: 1.0237E-16 bu:  4.369     au: -1.957     eu: 0.2044     epu: 4.7658E-02\n emitv: 9.3448E-17 bv:  16.98     av: 0.8884     ev: 6.8071E-02 epv: 1.4198E-03\n    r1: 0.6757     r2: -1.494     r3:-1.0274E-02 r4: 7.3200E-02detr: 3.4109E-02\n   sigx: 2.0080E-06  sigy: 3.9813E-08   tilt: 8.5428E-06\n  sigpx: 4.6832E-07 sigpy: 3.1412E-09\n sigp/p: 9.6541E-06  sigz: 6.9561E-08 dp/p/z:-9.6535E-06/sigz', 'dp0': ' Statistics at $$$:   particles =20000\n RAD: F, RFSW: T, GAUSS: T, DP =   .010000, DP0 =   .000000, GCUT = 1.000E300\n                    x     px/p0         y     py/p0         z     dp/p0 \n   C of M :  3.243E-10 5.949E-11 2.701E-10-1.655E-11-7.904E-12 0.000E+00\n        x :  3.192E-15\n    px/p0 :  6.255E-16 1.257E-16\n        y :  3.701E-17 7.614E-18 1.734E-15\n    py/p0 : -4.113E-18-8.198E-19-1.519E-16 1.909E-17\n        z : -5.486E-17-8.943E-18-4.282E-19 6.265E-20 1.984E-18\n    dp/p0 :  0.000E+00 0.000E+00 0.000E+00 0.000E+00 0.000E+00 0.000E+00\n x-y projected(coupled) parameters:\n emitx: 1.0007E-16 bx:  31.90     ax: -6.251     ex:  0.000     epx:  0.000    \n emity: 1.0012E-16 by:  17.31     ay:  1.517     ey:  0.000     epy:  0.000    \n x-y decoupled parameters:\n emitu: 9.8952E-17 bu:  31.73     au: -6.215     eu:  0.000     epu:  0.000    \n emitv: 1.0124E-16 bv:  17.39     av:  1.527     ev:  0.000     epv:  0.000    \n    r1: -1.142     r2:  8.111     r3:-7.6297E-02 r4: 0.1142    detr: 0.4884    \n   sigx: 5.6499E-08  sigy: 4.1637E-08   tilt:-2.5356E-02\n  sigpx: 1.1212E-08 sigpy: 4.3696E-09\n sigp/p:  0.000      sigz: 1.4086E-09 dp/p/z:  0.000    /sigz'}



def _block(src):
    from pysad import compat
    from pysad.ffscmd import run_sad_string
    old = compat._mode
    compat.set_mode('v2')
    try:
        buf = io.StringIO()
        run_sad_string(src, out=buf)
    finally:
        compat.set_mode(old)
    t = buf.getvalue().splitlines()
    i = [k for k, l in enumerate(t) if l.startswith(' Statistics at')][0]
    j = [k for k, l in enumerate(t) if 'sigp/p' in l and k > i][0]
    return t[i:j + 1]


@pytest.mark.parametrize('name', ['min', 'dp0'])
def test_measure_matches_fixed_gs(name):
    got = _block(globals()['SRC_' + name.upper()])
    ref = REF[name].splitlines()
    assert len(got) == len(ref)
    for a, b in zip(got, ref):
        assert a.rstrip() == b.rstrip(), (a, b)
