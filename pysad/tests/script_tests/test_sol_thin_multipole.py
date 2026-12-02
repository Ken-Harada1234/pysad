# -*- coding: utf-8 -*-
"""ソレノイド領域内の SEXT・OCT (DECA・DODECA も) の追跡。参照は、バグを直した K64 の gs (WSL。tturn.f の tsol の呼び出しの余分な引数を除き、tsol に tmulti の枝を足した複製。
K64_phys_items_20261203/B35_SOL_SEXT_COORD) の出力。受け取った K64 は、領域内の SEXT で SIGSEGV。
pysad は SEXT・OCT・DECA・DODECA を K_n だけを持つ MULT (領域内の MULT と同じ厚い多極) として追う (`track6.sol_thin_as_mult`)。
条件: 3 GeV、SOL (BZ=0 と 0.8、BOUND=1) の中に SEXT (L=0.4 K2=8 ROTATE=0.1 DX=1e-4)・OCT、4 粒子。k64・v2 とも。k64 は gs と 1e-15 以内 (最後の桁の丸め)。
限界: COORD・BEAMBEAM は領域内で未対応のまま (SolRegionError)。放射 (RAD) は gs と未比較。"""
import io
import re

import pytest

SRC_SEXT_SOL_BZ0 = r'''MOMENTUM = 3 GEV;
DRIFT D = (L=0.7);
MARK ST = ();
SOL SS = (BZ=0 BOUND=1 GEO=1) SE = (BZ=0 BOUND=1);
SEXT XS = (L=0.4 K2=8 ROTATE=0.1 DX=1e-4);
LINE LA = (ST D SS XS SE D);
FFS;
NORAD; NORFSW;
USE LA;
b0 = {1, {{1e-3,-2e-3,0,3e-3},{1e-4,2e-4,0,-1e-4},{1e-3,5e-4,-1e-3,2e-3},{-1e-4,3e-4,2e-4,5e-5},{0,0,0,0},{1e-3,-5e-3,1e-2,-1e-3},{1,1,1,1}}};
r = TrackParticles[b0, 1, 1, 1];
Do[Print["TAG_TRK ", j, " ", Table[r[[2]][[i]][[j]], {i,1,7}]], {j,1,Length[r[[2]][[1]]]}];
Exit;
'''

SRC_SEXT_SOL_BZ0P8 = r'''MOMENTUM = 3 GEV;
DRIFT D = (L=0.7);
MARK ST = ();
SOL SS = (BZ=0.8 BOUND=1 GEO=1) SE = (BZ=0 BOUND=1);
SEXT XS = (L=0.4 K2=8 ROTATE=0.1 DX=1e-4);
LINE LA = (ST D SS XS SE D);
FFS;
NORAD; NORFSW;
USE LA;
b0 = {1, {{1e-3,-2e-3,0,3e-3},{1e-4,2e-4,0,-1e-4},{1e-3,5e-4,-1e-3,2e-3},{-1e-4,3e-4,2e-4,5e-5},{0,0,0,0},{1e-3,-5e-3,1e-2,-1e-3},{1,1,1,1}}};
r = TrackParticles[b0, 1, 1, 1];
Do[Print["TAG_TRK ", j, " ", Table[r[[2]][[i]][[j]], {i,1,7}]], {j,1,Length[r[[2]][[1]]]}];
Exit;
'''

SRC_OCT_SOL_BZ0 = r'''MOMENTUM = 3 GEV;
DRIFT D = (L=0.7);
MARK ST = ();
SOL SS = (BZ=0 BOUND=1 GEO=1) SE = (BZ=0 BOUND=1);
OCT XS = (L=0.4 K3=200 DX=1e-4);
LINE LA = (ST D SS XS SE D);
FFS;
NORAD; NORFSW;
USE LA;
b0 = {1, {{1e-3,-2e-3,0,3e-3},{1e-4,2e-4,0,-1e-4},{1e-3,5e-4,-1e-3,2e-3},{-1e-4,3e-4,2e-4,5e-5},{0,0,0,0},{1e-3,-5e-3,1e-2,-1e-3},{1,1,1,1}}};
r = TrackParticles[b0, 1, 1, 1];
Do[Print["TAG_TRK ", j, " ", Table[r[[2]][[i]][[j]], {i,1,7}]], {j,1,Length[r[[2]][[1]]]}];
Exit;
'''

SRC_OCT_SOL_BZ0P8 = r'''MOMENTUM = 3 GEV;
DRIFT D = (L=0.7);
MARK ST = ();
SOL SS = (BZ=0.8 BOUND=1 GEO=1) SE = (BZ=0 BOUND=1);
OCT XS = (L=0.4 K3=200 DX=1e-4);
LINE LA = (ST D SS XS SE D);
FFS;
NORAD; NORFSW;
USE LA;
b0 = {1, {{1e-3,-2e-3,0,3e-3},{1e-4,2e-4,0,-1e-4},{1e-3,5e-4,-1e-3,2e-3},{-1e-4,3e-4,2e-4,5e-5},{0,0,0,0},{1e-3,-5e-3,1e-2,-1e-3},{1,1,1,1}}};
r = TrackParticles[b0, 1, 1, 1];
Do[Print["TAG_TRK ", j, " ", Table[r[[2]][[i]][[j]], {i,1,7}]], {j,1,Length[r[[2]][[1]]]}];
Exit;
'''

REF = {'sext_sol_bz0': [[0.0011812338815968965, 0.00010155336312244503, 0.0008265288031601186, -9.293305296806811e-05, 0.0, 0.001, 1.0], [-0.0016520835428252975, 0.00018468820906624925, 0.0010358466564256124, 0.000292346942432889, 0.0, -0.005, 1.0], [2.4552927508010503e-06, 2.738376612303787e-06, -0.0006437095910471792, 0.00019983996112887337, 0.0, 0.01, 1.0], [0.0028192936356149613, -0.000100540242465744, 0.0021336637100703728, 9.835347812871246e-05, 0.0, -0.001, 1.0]], 'sext_sol_bz0p8': [[0.0011935028169312138, 9.91736642551836e-05, 0.0008070686258828504, -9.508325555243618e-05, 0.0, 0.001, 1.0], [-0.001634013739774613, 0.00019071373232357696, 0.001061500803274419, 0.0002884777535344763, 0.0, -0.005, 1.0], [-7.72056564059508e-06, 5.918002097527265e-06, -0.0006431506771163247, 0.00020035387678161068, 0.0, 0.01, 1.0], [0.0028503934495697158, -0.00010201185625059065, 0.0020870951224919634, 9.864358600064559e-05, 0.0, -0.001, 1.0]], 'oct_sol_bz0': [[0.0011798650065448961, 0.0001000496385116062, 0.0008202372284759265, -9.993596400387835e-05, 0.0, 0.001, 1.0], [-0.001638079598486454, 0.00020012140228010386, 0.0010429561454155115, 0.00030026851704925835, 0.0, -0.005, 1.0], [-6.02377632571446e-09, -6.723854265666838e-09, -0.0006435484383144404, 0.0002000177094035754, 0.0, 0.01, 1.0], [0.002820211350803942, -9.956433952775831e-05, 0.0020912889134759634, 5.1329627007797925e-05, 0.0, -0.001, 1.0]], 'oct_sol_bz0p8': [[0.001192180594925779, 9.773339758785272e-05, 0.0008007755325696699, -0.00010208957552232708, 0.0, 0.001, 1.0], [-0.0016200652130185598, 0.00020607227955112277, 0.0010686835170092552, 0.000296503270525414, 0.0, -0.005, 1.0], [-1.0186478090115538e-05, 3.167229568806191e-06, -0.0006430028847420544, 0.00020051251768441375, 0.0, 0.01, 1.0], [0.002851586119135334, -0.0001006557800937023, 0.002044745908054625, 5.1651591902155616e-05, 0.0, -0.001, 1.0]]}



@pytest.mark.parametrize('name', sorted(REF))
@pytest.mark.parametrize('mode', ['k64', 'v2'])
def test_thin_multipole_in_sol_matches_fixed_gs(name, mode):
    from pysad import compat
    from pysad.ffscmd import run_sad_string
    old = compat._mode
    compat.set_mode(mode)
    try:
        buf = io.StringIO()
        run_sad_string(globals()['SRC_' + name.upper()], out=buf)
    finally:
        compat.set_mode(old)
    got = []
    for l in buf.getvalue().splitlines():
        m = re.match(r'^TAG_TRK (\d+) \{(.*)\}', l)
        if m:
            got.append([float(v) for v in m.group(2).split(',')])
    assert len(got) == len(REF[name]) == 4, buf.getvalue()[-300:]
    tol = 1e-14 if mode == 'k64' else 1e-6                 # v2 は領域内の多極の追跡が K64 の癖を直してある (gs との差は 1e-6 以内を確認)
    for r, q in zip(got, REF[name]):
        for a, b in zip(r, q):
            assert abs(a - b) <= tol * max(abs(b), 1e-3) + 1e-15, (name, mode, r, q)
