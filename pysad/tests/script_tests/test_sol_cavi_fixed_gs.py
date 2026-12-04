# -*- coding: utf-8 -*-
"""ソレノイド領域内の CAVI の電圧 (追跡と Emittance[])。参照は、K64 のバグを直した gs の出力 (K64_phys_items_20261203/SOL_CAVI_voltage。
受け取った K64 は、領域内の厚い多極の追跡 tmultiacc・tmulte の呼び出しの引数が 2 つずれ、電圧が入らない)。
確認: v2 の追跡は、直した gs と、領域内の CAVI (L=0・0.5、BZ=0 と 0.8、3 GeV、VOLT=2e6 FREQ=5e8 PHI=0.3、4 粒子) で 1e-10 以内 (BZ=0 の領域は 1e-23、BZ=0.8 は 2e-12)。
v2 の Emittance[] は、領域内の CAVI (BZ=0.5) の縦チューンが直した gs と 1e-9 以内 (εx は v2 の EMITDIV の既定 (gs は 1) の差で 5e-4 程度違う。電圧なし・領域の外の CAVI でも同じだけ違う)。
k64 モードは、K64 の癖 (電圧が入らない) を再現するので、BZ≠0 の領域では直した gs と違う (BZ=0 の領域は一致)。
限界: 放射 (RAD)・BZ=0.5 の Emittance[] の εx・SIGZ の全桁は未確認。"""
import io
import re

import pytest

SRC_CAVI_OUT_L0_5 = r'''MOMENTUM = 3 GEV;
DRIFT D = (L=0.7);
MARK ST = ();
CAVI CV = (L=0.5 VOLT=2e6 FREQ=5e8 PHI=0.3);
LINE LA = (ST D CV D);
FFS;
NORAD; NORFSW; RFSW;
USE LA;
b0 = {1, {{1e-3,-2e-3,0,3e-3},{1e-4,2e-4,0,-1e-4},{1e-3,5e-4,-1e-3,2e-3},{-1e-4,3e-4,2e-4,5e-5},{0,0,0,0},{1e-3,-5e-3,1e-2,-1e-3},{1,1,1,1}}};
r = TrackParticles[b0, 1, 1, 1];
Do[Print["TAG_TRK ", j, " ", Table[r[[2]][[i]][[j]], {i,1,7}]], {j,1,Length[r[[2]][[1]]]}];
Print["TAG_DP ", r[[2]][[6]]];
Print["TAG_X ", r[[2]][[1]], " PX ", r[[2]][[2]]];
Exit;
'''

SRC_CAVI_SOL_L0_5_BZ0 = r'''MOMENTUM = 3 GEV;
DRIFT D = (L=0.7);
MARK ST = ();
SOL SS = (BZ=0 BOUND=1 GEO=1) SE = (BZ=0 BOUND=1);
CAVI CV = (L=0.5 VOLT=2e6 FREQ=5e8 PHI=0.3);
LINE LA = (ST D SS CV SE D);
FFS;
NORAD; NORFSW; RFSW;
USE LA;
b0 = {1, {{1e-3,-2e-3,0,3e-3},{1e-4,2e-4,0,-1e-4},{1e-3,5e-4,-1e-3,2e-3},{-1e-4,3e-4,2e-4,5e-5},{0,0,0,0},{1e-3,-5e-3,1e-2,-1e-3},{1,1,1,1}}};
r = TrackParticles[b0, 1, 1, 1];
Do[Print["TAG_TRK ", j, " ", Table[r[[2]][[i]][[j]], {i,1,7}]], {j,1,Length[r[[2]][[1]]]}];
Print["TAG_DP ", r[[2]][[6]]];
Print["TAG_X ", r[[2]][[1]], " PX ", r[[2]][[2]]];
Exit;
'''

SRC_CAVI_SOL_L0_BZ0P8 = r'''MOMENTUM = 3 GEV;
DRIFT D = (L=0.7);
MARK ST = ();
SOL SS = (BZ=0.8 BOUND=1 GEO=1) SE = (BZ=0 BOUND=1);
CAVI CV = (L=0 VOLT=2e6 FREQ=5e8 PHI=0.3);
LINE LA = (ST D SS CV SE D);
FFS;
NORAD; NORFSW; RFSW;
USE LA;
b0 = {1, {{1e-3,-2e-3,0,3e-3},{1e-4,2e-4,0,-1e-4},{1e-3,5e-4,-1e-3,2e-3},{-1e-4,3e-4,2e-4,5e-5},{0,0,0,0},{1e-3,-5e-3,1e-2,-1e-3},{1,1,1,1}}};
r = TrackParticles[b0, 1, 1, 1];
Do[Print["TAG_TRK ", j, " ", Table[r[[2]][[i]][[j]], {i,1,7}]], {j,1,Length[r[[2]][[1]]]}];
Print["TAG_DP ", r[[2]][[6]]];
Print["TAG_X ", r[[2]][[1]], " PX ", r[[2]][[2]]];
Exit;
'''

SRC_CAVI_SOL_L0_5_BZ0P8 = r'''MOMENTUM = 3 GEV;
DRIFT D = (L=0.7);
MARK ST = ();
SOL SS = (BZ=0.8 BOUND=1 GEO=1) SE = (BZ=0 BOUND=1);
CAVI CV = (L=0.5 VOLT=2e6 FREQ=5e8 PHI=0.3);
LINE LA = (ST D SS CV SE D);
FFS;
NORAD; NORFSW; RFSW;
USE LA;
b0 = {1, {{1e-3,-2e-3,0,3e-3},{1e-4,2e-4,0,-1e-4},{1e-3,5e-4,-1e-3,2e-3},{-1e-4,3e-4,2e-4,5e-5},{0,0,0,0},{1e-3,-5e-3,1e-2,-1e-3},{1,1,1,1}}};
r = TrackParticles[b0, 1, 1, 1];
Do[Print["TAG_TRK ", j, " ", Table[r[[2]][[i]][[j]], {i,1,7}]], {j,1,Length[r[[2]][[1]]]}];
Print["TAG_DP ", r[[2]][[6]]];
Print["TAG_X ", r[[2]][[1]], " PX ", r[[2]][[2]]];
Exit;
'''

REF = {'CAVI_OUT_L0_5': [[0.001189927276336496, 9.999013731252068e-05, 0.0008102695323826595, -9.999017635463895e-05, -1.8916182211391217e-08], [-0.0016182506101173652, 0.00019998023440903913, 0.0010729705768921828, 0.00029997028222374653, -1.2502742514789934e-07], [0.0, 0.0, -0.0006238231987270245, 0.0001999805083787194, -3.670139005831996e-08, 0.009802985867531889], [0.002810086857532999, -9.999019572031412e-05, 0.0020953016759665756, 4.999502941911546e-05, -1.194217140963725e-08]], 'CAVI_SOL_L0_5_BZ0': [[0.001189927276336496, 9.999013731252068e-05, 0.0008102695323826595, -9.999017635463895e-05, -1.8916182211391217e-08], [-0.0016182506101173652, 0.00019998023440903913, 0.0010729705768921828, 0.00029997028222374653, -1.2502742514789934e-07], [0.0, 0.0, -0.0006238231987270245, 0.0001999805083787194, -3.670139005831996e-08, 0.009802985867531889], [0.002810086857532999, -9.999019572031412e-05, 0.0020953016759665756, 4.999502941911546e-05, -1.194217140963725e-08]], 'CAVI_SOL_L0_BZ0P8': [[0.0011398739072983313, 9.999999989649419e-05, 0.0008601260925646753, -0.00010000000009012172, -1.393822549871827e-08], [-0.0017185650808613658, 0.0002000000001807656, 0.0009221523784599214, 0.00029999999993186903, -9.214377488678506e-08], [-4.759946892929571e-16, 1.31718528474567e-16, -0.0007227452280311815, 0.0002000000000833988, -2.7057356610507553e-08], [0.002859846037494611, -0.00010000000028349764, 0.0020700769810186644, 4.999999980297582e-05, -8.813950031617268e-09]], 'CAVI_SOL_L0_5_BZ0P8': [[0.0012050271737864527, 9.708559808626293e-05, 0.0007856782241804799, -0.00010267151015853234, -2.3697435457806545e-08], [-0.00159499288383818, 0.00020740502065243936, 0.0011046345150816138, 0.00029523219825021245, -1.408329768801014e-07], [-1.2332767594596385e-05, 3.970106735627258e-06, -0.0006230937649476833, 0.000200583424131824, -3.7080294808388174e-08], [0.0028492027558432356, -0.00010132534139295508, 0.002037149362391756, 5.0394849882999594e-05, -1.0134491473031936e-08]]}

SRC_RING = r'''MOMENTUM = 3 GEV;
DRIFT D1 = (L=0.5) D2 = (L=0.3);
QUAD QF = (L=0.15 K1=0.225) QD = (L=0.3 K1=-0.45);
BEND BB = (L=1.0 ANGLE=0.1308996939);
CAVI RF = (L=0.5 VOLT=3e6 FREQ=5e8 PHI=0);
SOL S1 = (BZ=0.5 BOUND=1 GEO=1) S2 = (BZ=0 BOUND=1);
MARK ORG = ();
LINE CELL = (QF D1 BB D2 QD D1 BB D2 QF);
LINE RING = (ORG S1 RF S2 12*CELL);
FFS;
USE RING;
CELL; CALC;
RFSW; RAD; NOFLUC;
EMIT;
e = Emittance[];
Print["TAG_VC ", RfVoltageVc/.e, " U0 ", EnergyLossU0/.e, " phis ", EquilibriumPosition/.e];
Print["TAG_EMIT EMITX=", EMITX, " SIGE=", SIGE, " SIGZ=", SIGZ];
Print["TAG_TUNES ", Tunes/.e];
Exit;
'''
REF_TUNES = [-0.06367433041159704, -0.2058227001611229, -0.030329559075249115]



def _rows(t):
    return [[float(x) for x in re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', l.split('{')[1])][:6] for l in t.splitlines() if l.startswith('TAG_TRK')]


def _run(src, mode):
    from pysad import compat
    from pysad.ffscmd import run_sad_string
    old = compat._mode
    compat.set_mode(mode)
    try:
        buf = io.StringIO()
        run_sad_string(src, out=buf)
    finally:
        compat.set_mode(old)
    return buf.getvalue()


@pytest.mark.parametrize('name', sorted(REF))
def test_cavi_in_sol_tracking_matches_fixed_gs_in_v2(name):
    got = _rows(_run(globals()['SRC_' + name], 'v2'))
    assert len(got) == len(REF[name]) == 4
    for r, q in zip(got, REF[name]):
        for a, b in zip(r, q):
            assert abs(a - b) < 1e-10, (name, r, q)


def test_cavi_in_sol_emittance_tunes_match_fixed_gs_in_v2():
    out = _run(SRC_RING, 'v2')
    m = re.search(r'TAG_TUNES \{([^}]*)\}', out)
    tunes = [float(v) for v in m.group(1).split(',')]
    for a, b in zip(tunes, REF_TUNES):
        assert abs(a - b) < 1e-9, (tunes, REF_TUNES)
