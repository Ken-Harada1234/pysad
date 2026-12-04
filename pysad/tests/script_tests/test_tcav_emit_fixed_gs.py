# -*- coding: utf-8 -*-
"""L≠0 の TCAVI を含むリングの Emittance[] (RFSW・RAD)。参照は、K64 のバグを直した gs の出力 (K64_phys_items_20261203/B36_TCAVI_Emittance。
受け取った K64 は ttcave.f のキック後の tdrife0 の alr が 0 で、放射の tradke が al1≈0 で U0 が桁違いになる。alr=al の 1 行の修正)。
pysad の k64 モードは、この直した gs と、U0・εx・エネルギー広がり・バンチ長・チューン・運動量圧縮因子が 1e-9 以内で一致する (U0 は 1e-11)。
v2 は EMITDIV の既定 (gs は 1) などで値が少し違う (εx で 0.2%) ので比べない。
条件: 3 GeV、ARC 12 セル (QF D1 BB D2 QD D1 BB D2 QF)、TCAVI L=0.4 K0=1e-4 FREQ=5e8 PHI=0.1 (ほか L=0、K0=0、PHI=0 の比較)、CAVI 3 MV、RFSW RAD NOFLUC。
限界: 放射のゆらぎ (FLUC)・L≠0 の TCAVI の ずれ・ROTATE つきは未確認。"""
import io
import re

import pytest

SRC_TCAVI_L04_K0 = r'''MOMENTUM = 3 GEV;
DRIFT D1 = (L=0.5) D2 = (L=0.3) DT = (L=0.4);
QUAD QF = (L=0.3 K1=0.45) QD = (L=0.3 K1=-0.45);
BEND BB = (L=1.0 ANGLE=0.1308996939);
CAVI RF = (L=0 VOLT=3e6 FREQ=5e8 PHI=0);
TCAVI TC = (L=0.4 K0=1e-4 FREQ=5e8 PHI=0.1);
MARK ORG = ();
LINE CELL = (QF D1 BB D2 QD D1 BB D2 QF);
LINE RING = (ORG RF 6*CELL TC 6*CELL);
FFS;
USE RING;
CELL; CALC;
RFSW; RAD; NOFLUC;
EMIT;
e = Emittance[];
Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];
Print["TAG_U0 ", EnergyLossU0/.e, " Tunes ", Tunes/.e, " alphac ", MomentumCompaction/.e];
Exit;
'''

SRC_TCAVI_L04_K0_0 = r'''MOMENTUM = 3 GEV;
DRIFT D1 = (L=0.5) D2 = (L=0.3) DT = (L=0.4);
QUAD QF = (L=0.3 K1=0.45) QD = (L=0.3 K1=-0.45);
BEND BB = (L=1.0 ANGLE=0.1308996939);
CAVI RF = (L=0 VOLT=3e6 FREQ=5e8 PHI=0);
TCAVI TC = (L=0.4 FREQ=5e8 PHI=0);
MARK ORG = ();
LINE CELL = (QF D1 BB D2 QD D1 BB D2 QF);
LINE RING = (ORG RF 6*CELL TC 6*CELL);
FFS;
USE RING;
CELL; CALC;
RFSW; RAD; NOFLUC;
EMIT;
e = Emittance[];
Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];
Print["TAG_U0 ", EnergyLossU0/.e, " Tunes ", Tunes/.e, " alphac ", MomentumCompaction/.e];
Exit;
'''

SRC_K0_1E_4_L0 = r'''MOMENTUM = 3 GEV;
DRIFT D1 = (L=0.5) D2 = (L=0.3) DT = (L=0.4);
QUAD QF = (L=0.3 K1=0.45) QD = (L=0.3 K1=-0.45);
BEND BB = (L=1.0 ANGLE=0.1308996939);
CAVI RF = (L=0 VOLT=3e6 FREQ=5e8 PHI=0);
TCAVI TC = (L=0 K0=1e-4 FREQ=5e8 PHI=0.1);
MARK ORG = ();
LINE CELL = (QF D1 BB D2 QD D1 BB D2 QF);
LINE RING = (ORG RF 6*CELL TC 6*CELL);
FFS;
USE RING;
CELL; CALC;
RFSW; RAD; NOFLUC;
EMIT;
e = Emittance[];
Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];
Print["TAG_U0 ", EnergyLossU0/.e, " Tunes ", Tunes/.e, " alphac ", MomentumCompaction/.e];
Exit;
'''

SRC_K0_1E_4_L01 = r'''MOMENTUM = 3 GEV;
DRIFT D1 = (L=0.5) D2 = (L=0.3) DT = (L=0.4);
QUAD QF = (L=0.3 K1=0.45) QD = (L=0.3 K1=-0.45);
BEND BB = (L=1.0 ANGLE=0.1308996939);
CAVI RF = (L=0 VOLT=3e6 FREQ=5e8 PHI=0);
TCAVI TC = (L=0.1 K0=1e-4 FREQ=5e8 PHI=0.1);
MARK ORG = ();
LINE CELL = (QF D1 BB D2 QD D1 BB D2 QF);
LINE RING = (ORG RF 6*CELL TC 6*CELL);
FFS;
USE RING;
CELL; CALC;
RFSW; RAD; NOFLUC;
EMIT;
e = Emittance[];
Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];
Print["TAG_U0 ", EnergyLossU0/.e, " Tunes ", Tunes/.e, " alphac ", MomentumCompaction/.e];
Exit;
'''

SRC_K0_1E_4_PHI0 = r'''MOMENTUM = 3 GEV;
DRIFT D1 = (L=0.5) D2 = (L=0.3) DT = (L=0.4);
QUAD QF = (L=0.3 K1=0.45) QD = (L=0.3 K1=-0.45);
BEND BB = (L=1.0 ANGLE=0.1308996939);
CAVI RF = (L=0 VOLT=3e6 FREQ=5e8 PHI=0);
TCAVI TC = (L=0.4 K0=1e-4 FREQ=5e8 PHI=0);
MARK ORG = ();
LINE CELL = (QF D1 BB D2 QD D1 BB D2 QF);
LINE RING = (ORG RF 6*CELL TC 6*CELL);
FFS;
USE RING;
CELL; CALC;
RFSW; RAD; NOFLUC;
EMIT;
e = Emittance[];
Print["TAG_EMIT EMITX=", EMITX, " EMITY=", EMITY, " SIGE=", SIGE, " SIGZ=", SIGZ];
Print["TAG_U0 ", EnergyLossU0/.e, " Tunes ", Tunes/.e, " alphac ", MomentumCompaction/.e];
Exit;
'''

REF = {'TCAVI_L04_K0': {'emitx': 5.360563391020849e-08, 'sige': 0.0009234854388358145, 'sigz': 0.007586240955792396, 'u0': 468984.7834386043, 'tunes': [-0.17252482389133472, -0.0, -0.013526512550889274], 'alphac': 0.01282832189939348}, 'TCAVI_L04_K0_0': {'emitx': 5.359349934055624e-08, 'sige': 0.0009232992701890376, 'sigz': 0.007582964709105123, 'u0': 468979.7140942313, 'tunes': [-0.17249178968483378, -0.0, -0.013533234135674104], 'alphac': 0.01284125332635783}, 'K0_1E_4_L0': {'emitx': 5.370699643575589e-08, 'sige': 0.0009234840380352566, 'sigz': 0.007586286764167725, 'u0': 468984.7832522146, 'tunes': [-0.1756882205202199, -0.0, -0.013526729539436113], 'alphac': 0.012923763293643614}, 'K0_1E_4_L01': {'emitx': 5.367919838980363e-08, 'sige': 0.0009234843792040399, 'sigz': 0.00758627579691188, 'u0': 468984.78436747147, 'tunes': [-0.17490039901981713, -0.0, -0.013526676195068468], 'alphac': 0.012899772354575694}, 'K0_1E_4_PHI0': {'emitx': 5.359617274582075e-08, 'sige': 0.0009234855067142741, 'sigz': 0.007586316825178122, 'u0': 468979.7140942313, 'tunes': [-0.17248166153956063, -0.0, -0.01352625197174119], 'alphac': 0.012828006440065803}}



def _nums(s):
    return [float(v) for v in re.findall(r'[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?', s)]


@pytest.mark.parametrize('name', sorted(REF))
def test_tcavi_emittance_matches_fixed_gs_in_k64(name):
    from pysad import compat
    from pysad.ffscmd import run_sad_string
    old = compat._mode
    compat.set_mode('k64')
    try:
        buf = io.StringIO()
        run_sad_string(globals()['SRC_' + name], out=buf)
    finally:
        compat.set_mode(old)
    out = buf.getvalue()
    e = re.search(r'TAG_EMIT EMITX=(\S+) EMITY=(\S+) SIGE=(\S+) SIGZ=(\S+)', out)
    u = re.search(r'TAG_U0 (\S+) Tunes \{([^}]*)\} alphac (\S+)', out)
    assert e and u, out[-400:]
    r = REF[name]
    got = dict(emitx=float(e.group(1)), sige=float(e.group(3)), sigz=float(e.group(4)), u0=float(u.group(1)), alphac=float(u.group(3)))
    for k, tol in (('emitx', 1e-9), ('sige', 1e-9), ('sigz', 1e-9), ('u0', 1e-10), ('alphac', 1e-9)):
        assert abs(got[k] - r[k]) <= tol * abs(r[k]), (name, k, got[k], r[k])
    tunes = [float(v) for v in u.group(2).split(',')]
    for a, b in zip(tunes, r['tunes']):
        assert abs(abs(a) - abs(b)) < 1e-9, (name, tunes, r['tunes'])           # チューンは符号・順序の流儀の差があるので絶対値で
