# -*- coding: utf-8 -*-
"""TRCOD FIXCOD・MVCOD・STNCOD (k64 モード) を、バグを直した K64 の gs と照合する。gs の出力は、K64_EPICS_build_test_20261130/trcod_cmp/gs_fx1.txt (9 手順)。
確認: 直した gs では、FIXCOD・MVCOD・STNCOD は Twiss["RDX"]・Twiss["DDX"] (REFERENCE の参照の層) を変えない (trcodf・trcodm・trcods は別の層 twiss(*,ndim,*) と私用の写しに書く)。
参照を変えるのは REF だけ。k64 モードは、9 手順の出力が gs と全行一致。
v2 は FIXCOD・MVCOD・STNCOD が参照 (RDX・DDX) を更新する設計のまま (K64 のソースの読みによる。gs とは違う。docs/31)。
限界: 層 twiss(*,ndim,*) を読む機能が K64 のどこにあるかは未確認 (pysad は私用の写しとして保持するだけ)。"""
import io

SRC = r'''MOMENTUM = 1 GEV;
MARK M0 = (BX=8 BY=3 AX=0.5 AY=-0.3 EX=0.2 EPX=0.01 EMITX=1E-16 EMITY=1E-16 DP=1E-5) MM=();
DRIFT D1 = (L=1.0);
QUAD QF = (L=0.3 K1=0.25) QD=(L=0.3 K1=-0.25);
BEND B1 = (L=1 ANGLE=0.05) ST=(L=0 ANGLE=0 K0=0);
LINE TL = (M0 QF D1 B1 D1 QD ST D1 MM B1 D1 QF D1 QD D1);
FFS;
USE TL;
INS; CALC;
$FORM="12.5";
k2=LINE["POSITION","$$$"];
P[t_] := Print[t, " DX ", Twiss["DX",k2], " RDX ", Twiss["RDX",k2], " DDX ", Twiss["DDX",k2], " | MM: ", Twiss["DX","MM"], " ", Twiss["RDX","MM"], " ", Twiss["DDX","MM"]];
ST K0 1E-4; CALC; P["B1 kick"];
TRCOD FIXCOD; P["B2 after FIXCOD"];
ST K0 3E-4; CALC; P["B3 K0=3e-4"];
TRCOD STNCOD; P["B4 after STNCOD"];
TRCOD MVCOD MM; P["B5 after MVCOD MM"];
TRCOD STNCOD; P["B6 after STNCOD"];
REF; P["B7 after REF"];
ST K0 1E-4; CALC; P["B8 K0=1e-4"];
TRCOD STNCOD; P["B9 after STNCOD"];
Exit;
'''
REF = ['B1 kick DX  -4.68118E-4 RDX       .00000 DDX  -4.68118E-4 | MM:  -1.00000E-4       .00000  -1.00000E-4', 'B2 after FIXCOD DX  -4.68118E-4 RDX       .00000 DDX  -4.68118E-4 | MM:  -1.00000E-4       .00000  -1.00000E-4', 'B3 K0=3e-4 DX      -.00140 RDX       .00000 DDX      -.00140 | MM:  -3.00000E-4       .00000  -3.00000E-4', 'B4 after STNCOD DX      -.00140 RDX       .00000 DDX      -.00140 | MM:  -3.00000E-4       .00000  -3.00000E-4', 'B5 after MVCOD MM DX      -.00140 RDX       .00000 DDX      -.00140 | MM:  -3.00000E-4       .00000  -3.00000E-4', 'B6 after STNCOD DX      -.00140 RDX       .00000 DDX      -.00140 | MM:  -3.00000E-4       .00000  -3.00000E-4', 'B7 after REF DX      -.00140 RDX      -.00140 DDX       .00000 | MM:  -3.00000E-4  -3.00000E-4       .00000', 'B8 K0=1e-4 DX  -4.68118E-4 RDX      -.00140 DDX  9.362383E-4 | MM:  -1.00000E-4  -3.00000E-4  2.000000E-4', 'B9 after STNCOD DX  -4.68118E-4 RDX      -.00140 DDX  9.362383E-4 | MM:  -1.00000E-4  -3.00000E-4  2.000000E-4']


def test_trcod_fix_move_restore_do_not_touch_reference_in_k64():
    from pysad import compat
    from pysad.ffscmd import run_sad_string
    old = compat._mode
    compat.set_mode('k64')
    try:
        buf = io.StringIO()
        run_sad_string(SRC, out=buf)
    finally:
        compat.set_mode(old)
    got = [l for l in buf.getvalue().splitlines() if l.startswith('B') and l[1:2].isdigit()]
    assert got == REF
