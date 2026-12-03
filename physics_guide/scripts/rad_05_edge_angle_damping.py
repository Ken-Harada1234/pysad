# -*- coding: utf-8 -*-
r"""端の角のある偏向磁石の、放射の I4 の端の項と減衰分配 J_x (13_radiation.md §4.8、docs/30 の B75)。

端の角 e の面では、水平に x ずれた粒子の、磁場の中の行路が x tan e だけ短い。放射は行路に比例するので、
    I4 = Σ_偏向磁石 [ h³ ∫η ds − h² (η_1 tan e1 + η_2 tan e2) ]      (K1 = 0。h = ANGLE/L、1: 入口、2: 出口)
J_x = 1 − I4/I2、I2 = Σ h² L。
K64 の Emittance[] (tradke) は、端の蹴りを曲げ角に入れるが行路の長さを変えないので、放射 ∝ (曲げ角)²/(行路) の端の項が 2 倍になる (B75)。

(a) リングの光学 (Twiss の EX・EPX) から I2・I4 (本体と端) を作る。本体の η(s) は扇形の式で積分する。
(b) Emittance[] の 1 周の行列の固有値から J_x = 2 α_x E0/U0 (厳密な対数減衰率) を、v2 と k64 で求め、
    式 (端の項 1 倍) と、端の項を 2 倍にした式と比べる。
リング: 偏向磁石 24 台 (L = 1 m、ANGLE = π/24)、3 GeV。E1 = E2 = 0 (扇形)、0.25、0.5 (矩形)。SAD の E1・E2 は ANGLE に対する比。
RF の電圧は 0.6 MV (ν_s = 0.011)。J_x は ν_s に依るので (3 MV では扇形で 2e-3 違う: 14 章 §6)、放射積分の式とは ν_s の小さい所で比べる。
"""
import io
import math
import re
import numpy as np
import _common as C

C.start(__file__)
from pysad.ffscmd import run_sad_string
from pysad.parser import load_sad_string
from pysad.emit6d import emittance6d
from pysad import compat

print('pysad:', C.pysad_src())
NUM = re.compile(r'[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?')
ANG = math.pi / 24
LB = 1.0
h = ANG / LB
LAT = '''MOMENTUM = 3 GEV;
DRIFT D1 = (L=0.5) D2 = (L=0.3);
QUAD QF = (L=0.15 K1=0.225) QD = (L=0.3 K1=-0.45);
BEND BB = (L=1.0 ANGLE=%.15g E1=%r E2=%r);
CAVI RF = (L=0 VOLT=0.6e6 FREQ=5e8 PHI=0);
MARK ORG = ();
LINE CELL = (QF D1 BB D2 QD D1 BB D2 QF);
LINE RING = (ORG RF 12*CELL);
'''
TW = '''FFS;
USE RING; CELL; CALC;
$FORM = "20.14";
Print["TAG ", Twiss["EX","BB.1"], " ", Twiss["EPX","BB.1"], " ", Twiss["EX","D2.1"], " ", Twiss["EX","BB.2"], " ", Twiss["EPX","BB.2"], " ", Twiss["EX","D2.2"]];
'''


def jx_exact(e12, mode):
    compat.set_mode(mode)
    lat = load_sad_string(LAT % (ANG, e12, e12)).build_lattice('RING')
    em = emittance6d(lat, 3e9, rfsw=True)
    compat.set_mode(None)
    U = em['energy_loss_eV'] / 3e9
    M = np.array(em['one_turn_matrix'], float)
    lam, vec = np.linalg.eig(M)
    al = np.zeros(3)
    for k in range(6):
        w = np.abs(vec[:, k]) ** 2
        al[int(np.argmax([w[0] + w[1], w[2] + w[3], w[4] + w[5]]))] = -math.log(abs(lam[k]))
    return 2 * al / U, em['energy_loss_eV']


print('\n%-10s %-34s %-12s %-12s %-12s | %-14s %-14s | %-12s %-12s' % (
    'E1 = E2', 'I4 の本体・端 (1 セル。I2 で割った値)', '式 J_x', '端を 2 倍', '', 'v2 の J_x', 'k64 の J_x', 'v2 − 式', 'k64 − 2 倍'))
for e12 in (0.0, 0.25, 0.5):
    compat.set_mode('v2')
    out = io.StringIO()
    run_sad_string(LAT % (ANG, e12, e12) + TW, out=out)
    compat.set_mode(None)
    v = [float(x) for x in NUM.findall([l for l in out.getvalue().splitlines() if l.startswith('TAG')][0][3:])]
    te = math.tan(e12 * ANG)
    body = 0.0
    edge = 0.0
    for k in (0, 3):
        eta1, etap1, eta2 = v[k:k + 3]
        etap_in = etap1 + h * te * eta1                    # 入口の端の蹴り Δη' = +h tan e·η (面の後ろ)
        integ = eta1 * math.sin(h * LB) / h + etap_in * (1 - math.cos(h * LB)) / h ** 2 + (LB - math.sin(h * LB) / h) / h
        # 確認: 本体の出口の η が、Twiss の出口の値と合う
        eta2_body = eta1 * math.cos(h * LB) + etap_in * math.sin(h * LB) / h + (1 - math.cos(h * LB)) / h
        assert abs(eta2_body - eta2) < 2e-9, (eta2_body, eta2)
        body += h ** 3 * integ
        edge += -h ** 2 * te * (eta1 + eta2)
    i2 = 2 * h ** 2 * LB
    jf = 1 - (body + edge) / i2
    jf2 = 1 - (body + 2 * edge) / i2
    jv, u0 = jx_exact(e12, 'v2')
    jk, _ = jx_exact(e12, 'k64')
    print('%-10.2f 本体 %+.6f、端 %+.6f           %.6f     %.6f                | %.6f       %.6f       | %+.1e    %+.1e' % (
        e12, body / i2, edge / i2, jf, jf2, jv[0], jk[0], jv[0] - jf, jk[0] - jf2))
    print('%-10s J (v2) = %s (和 %.5f)、J (k64) = %s (和 %.5f)' % ('', np.array2string(jv, precision=5), jv.sum(), np.array2string(jk, precision=5), jk.sum()))
