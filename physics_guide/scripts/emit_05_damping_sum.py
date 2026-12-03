# -*- coding: utf-8 -*-
r"""減衰率の和と Robinson の和 2U0/E0 (14_emittance.md §4.2)。

K64 (tecalc) の減衰率 a_k は、放射つきの 1 周の行列 M = T + D の固有値の、D についての 1 次の摂動の実部:
    a_k = −Re[ ½ (R⁻¹ D R の k 番目の 2×2 ブロックの跡) / λ_k ]。
厳密な減衰率 (1 周あたりの振幅の対数減衰率) は α_k = −ln|λ_k(M)|。
(a) 厳密な α_k の和は −½ ln det M で、2U0/E0 (Robinson の和) に合う。
(b) a_k と α_k の差は α_k の 2 次の大きさ: 垂直は −α²/2 (a = 1 − exp(−α) の展開)、縦はほぼ −α² (数値)、水平の係数はリングによる (数値)。
(c) Σa_k / (2U0/E0) − 1 は、y・z の項だけで −(U0/E0) [ Jy²/16 + Jz²/8 ] 程度。

(d) 1 周の励起 Δ = Σ − M Σ Mᵀ の δδ 成分と、偏向磁石ごとの局所の励起 N_γ<u²> の和 (55/(24√3)) r_e ƛ_c γ⁵ I3 の比。
    励起は、出た所から 1 周の終わりまで、残りの放射で減衰して運ばれる: (∂δ_end/∂δ_i)² = 1 − 2 Jz (U0/E0) f_i (f_i = 残りの割合)。
    一様に出るとき f の平均は 1/2 なので、比 − 1 = −Jz U0/E0 (Jz = 2 + I4/I2)。

リング: (A) 14 章の例 (偏向磁石 16 台、8 セル)、(B) 偏向磁石 24 台のリング (13 章 §4.7 と同じ)。電子、1・3・6 GeV。
"""
import math
import numpy as np
import _common as C

C.start(__file__)
from pysad.parser import load_sad_string
from pysad.emit6d import emittance6d
from pysad import compat

compat.set_mode('v2')
print('pysad:', C.pysad_src())

RING_A = '''MOMENTUM = %gGEV;
DRIFT D1=(L=0.8) D2=(L=0.3);
BEND B=(L=1.2 ANGLE=%.15g);
QUAD QF=(L=0.3 K1=0.25) QD=(L=0.3 K1=-0.30);
CAVI RF=(L=0 VOLT=%g HARM=64);
MARK ST=();
LINE CELL=(QF D1 B D2 QD D1 B D2);
LINE RING=(ST RF CELL CELL CELL CELL CELL CELL CELL CELL);
'''
RING_B = '''MOMENTUM = %gGEV;
DRIFT D1 = (L=0.5) D2 = (L=0.3);
QUAD QF = (L=0.15 K1=0.225) QD = (L=0.3 K1=-0.45);
BEND BB = (L=1.0 ANGLE=%.15g);
CAVI RF = (L=0 VOLT=%g FREQ=5e8 PHI=0);
MARK ORG = ();
LINE CELL = (QF D1 BB D2 QD D1 BB D2 QF);
LINE RING = (ORG RF 12*CELL);
'''

print('\n%-34s %-11s %-30s %-30s %-22s %-12s %-12s' % ('リング', 'U0/E0', 'a_k (K64 の定義) x, y, z', '厳密 α_k = −ln|λ| x, y, z', '(a−α)/α² x, y, z', 'Σα/(2U)−1', 'Σa/(2U)−1'))
for name, src, ang, cases in (('(A) 16 台', RING_A, 2 * math.pi / 16, ((3.0, 3e6), (3.0, 12e6), (6.0, 60e6))),
                              ('(B) 24 台', RING_B, math.pi / 24, ((3.0, 3e6), (6.0, 40e6)))):
    for E, V in cases:
        lat = load_sad_string(src % (E, ang, V)).build_lattice('RING')
        em = emittance6d(lat, E * 1e9, rfsw=True)
        U = em['energy_loss_eV'] / (E * 1e9)
        a = -np.array(em['damping_rate'], float)
        M = np.array(em['one_turn_matrix'], float)
        lam, vec = np.linalg.eig(M)
        # 固有値を、固有ベクトルの成分の大きい面 (x, y, z) に割り当てる
        al = np.zeros(3)
        for k in range(6):
            w = np.abs(vec[:, k]) ** 2
            j = int(np.argmax([w[0] + w[1], w[2] + w[3], w[4] + w[5]]))
            al[j] = -math.log(abs(lam[k]))
        J = 2 * al / U
        dev = (a - al) / al ** 2
        pred = -U * (J[1] ** 2 / 16 + J[2] ** 2 / 8)          # y の −α²/2 と z の −α² だけの見積もり (x の係数はリングによる)
        print('%-10s %.0f GeV、V = %-5.0f MV  %.5e  %s  %s  %s  %+.2e  %+.4e' % (
            name, E, V / 1e6, U, np.array2string(a, precision=4), np.array2string(al, precision=4),
            np.array2string(dev, precision=3), al.sum() / (2 * U) - 1, a.sum() / (2 * U) - 1))
        print('%-34s J = %s (和 %.5f)、y・z の項だけ −(U0/E0)[Jy²/16 + Jz²/8] = %+.4e (= %+.3f U0/E0。Σa の数値は %+.3f U0/E0)、−½ ln det M/(2U) − 1 = %+.2e' % (
            '', np.array2string(J, precision=5), J.sum(), pred, pred / U, (a.sum() / (2 * U) - 1) / U, -0.5 * math.log(np.linalg.det(M)) / (2 * U) - 1))

print()
print('== (d) 1 周の励起の δδ 成分と、局所の励起の和 ==')
RE = 2.8179403262e-15
LBAR = 3.8615926796e-13          # ƛ_c = ħ/(m c)
MC2 = 0.51099895e6
for name, src, ang, LB, nb, cases in (('(A) 16 台', RING_A, 2 * math.pi / 16, 1.2, 16, ((1.0, 1e6), (2.0, 2e6), (3.0, 3e6))),
                                      ('(B) 24 台', RING_B, math.pi / 24, 1.0, 24, ((3.0, 3e6), (6.0, 40e6)))):
    jz0 = None
    for E, V in cases:
        lat = load_sad_string(src % (E, ang, V)).build_lattice('RING')
        em = emittance6d(lat, E * 1e9, rfsw=True)
        S = np.array(em['beam_matrix'], float)
        M = np.array(em['one_turn_matrix'], float)
        D = S - M @ S @ M.T
        g = math.sqrt(1 + (E * 1e9 / MC2) ** 2)
        Q = 55 / (24 * math.sqrt(3)) * RE * LBAR * g ** 5 * nb * (ang / LB) ** 3 * LB
        U = em['energy_loss_eV'] / (E * 1e9)
        jz = 2 * max(-np.log(np.abs(np.linalg.eigvals(M)))) / U
        if jz0 is None:
            jz0 = jz                  # νs の小さい最初の場合の Jz (放射積分の Jz = 2 + I4/I2 に当たる)
        print('%-10s %.0f GeV、V = %-3.0f MV: Δδδ = %.6e、Σ N<u²> = %.6e、比 − 1 = %+.4e = %+.3f U0/E0 (Jz = %.4f)' % (
            name, E, V / 1e6, D[5, 5], Q, D[5, 5] / Q - 1, (D[5, 5] / Q - 1) / U, jz0))
compat.set_mode(None)
