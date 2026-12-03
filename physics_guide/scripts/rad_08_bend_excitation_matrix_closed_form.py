# -*- coding: utf-8 -*-
"""扇形の偏向磁石 1 台 (勾配つき・勾配なし) の量子励起の行列 B (出口での 2 次のモーメントの増加) を、閉じた式 (13 章 §6.4 の (13.8c)) で求めて、
(1) Emittance[] の経路 (K64 の tradke を訳した pysad の calc6d。刻みの倍率 EMITDIV を変える) と、
(2) 追跡 (RAD ON・FLUC ON) の粒子の統計 (v2 と k64)
と比べる。

閉じた式: 設計軌道の上で、位置 s で出た光子 (δ が −u 変わる) の、出口までの残りの長さ t = L − s の応答
  x = −u d(t)、px = −u d'(t)、z = +u e(t)、δ = −u、   d(t) = h (1 − C(t))/K、 d'(t) = h S(t)、 e(t) = h² (t − S(t))/K
(K = h² + k、C = cos √K t・S = sin √K t/√K。K < 0 は cosh・sinh) を、一様な放射 (長さあたりの分散 W/L) で積分する。

(1) の差の読み方: Emittance[] の経路は、1 刻みの励起を刻みの終わりに足す (刻みの中の輸送が無い)。この 1 次の偏りは
  B_ij(経路)/B_ij(式) − 1 = −(Δ/2) w_i(L) w_j(L) / ∫_0^L w_i w_j dt   (Δ = L/刻み数)
になる。<px δ> の成分から刻み数を決め、ほかの 8 成分の偏りを予想して、実際の値と並べる。

使い方: py -3.12 physics_guide/scripts/rad_08_bend_excitation_matrix_closed_form.py [粒子数 (既定 500000)] [種の数 (既定 6)]
        (出力は physics_guide/outputs/rad_08_bend_excitation_matrix_closed_form.out.txt。追跡は粒子数 × 種の数 × 4 通り)
"""
import io
import math
import os
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, ROOT)
os.environ.setdefault('PYSAD_QUIET', '1')
warnings.simplefilter('ignore')
import numpy as np

OUT = os.path.join(HERE, '..', 'outputs', 'rad_08_bend_excitation_matrix_closed_form.out.txt')
lines = []


def out(s=''):
    lines.append(s)
    print(s)
    sys.stdout.flush()


NPART = int(sys.argv[1]) if len(sys.argv) > 1 else 500000
NSEED = int(sys.argv[2]) if len(sys.argv) > 2 else 6
# K64 の乱数 (seed ← 48828125·seed mod 2^32) は、種を 8 で割った余りが 1・5 の列と 3・7 の列の 2 本 (どちらも周期 2^30) だけ。
# 種を 2 ずつずらして、2 本の列を交互に使う (rad_11)。偏向磁石 1 台・50 万粒子で引く乱数は周期の 0.25 倍
SEED0 = 20261205
PAIRS = ((0, 0), (0, 1), (1, 1), (0, 5), (1, 5), (4, 4), (4, 5), (0, 4), (1, 4))
NAME = {0: 'x', 1: 'px', 4: 'z', 5: 'δ'}


def cs(K, t):
    if K > 0:
        w = math.sqrt(K)
        return math.cos(w * t), math.sin(w * t) / w
    if K < 0:
        w = math.sqrt(-K)
        return math.cosh(w * t), math.sinh(w * t) / w
    return 1.0, t


def closed(h, k, L, W):
    """(13.8c)。戻り値は (B, 終点の応答 w(L) w(L)^T, 積分 ∫ w w^T dt)"""
    K = h * h + k
    C, S = cs(K, L)
    a = h / K           # d(t) = a (1 − C)
    b = h * h / K       # e(t) = b (t − S)
    I = np.zeros((6, 6))
    I[0, 0] = a * a * (1.5 * L - 2 * S + S * C / 2)
    I[0, 1] = a * h * (1 - C) ** 2 / (2 * K)
    I[1, 1] = h * h * (L - S * C) / (2 * K)
    I[0, 5] = a * (L - S)
    I[1, 5] = h * (1 - C) / K
    I[5, 5] = L
    I[4, 5] = -b * (L * L / 2 - (1 - C) / K)
    I[4, 4] = b * b * (L ** 3 / 3 - 2 * (S - L * C) / K + (L - S * C) / (2 * K))
    I[0, 4] = -a * b * (L - S) ** 2 / 2
    I[1, 4] = -h * b * ((S - L * C) / K - (L - S * C) / (2 * K))
    I = I + np.triu(I, 1).T
    w = np.array([a * (1 - C), h * S, 0.0, 0.0, -b * (L - S), 1.0])
    return W / L * I, np.outer(w, w), I


from pysad import compat
from pysad import calc6d as C6
from pysad.emit6d import _Phys
from pysad.trksetup import TrackSetup, state_out
import pysad.track6 as T6

SRC = io.open(os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_01.sad'), encoding='utf8', errors='replace').read()
K1TXT = 'K1 = -1.678200*0.8500'
assert SRC.count(K1TXT) == 1
VARIANTS = (('勾配つき (K1 = −1.4265、ASTRID2 の BH のまま)', SRC), ('勾配なし (同じ磁石で K1 = 0)', SRC.replace(K1TXT, 'K1 = 0')))


def setup(src, mode):
    compat.set_mode(mode)
    st, ffs = TrackSetup.from_source(src, 'RING', rad=True, rfsw=True, fluc=True, alost=0.1)
    loc = [i for i, e in enumerate(st.els) if str(getattr(e, 'name', '')) == 'BH'][0] + 1
    return st, ffs, loc


out('扇形の偏向磁石 1 台の励起の行列 B: 閉じた式 (13.8c)・Emittance[] の経路・追跡の統計')
out('磁石: ASTRID2 の BH (0.58 GeV、L = 0.85 m、ANGLE = 0.523599 (30°)、E1 = E2 = 0)。設計軌道。座標は (x, px, y, py, z, δ)')
out()
out('(1) Emittance[] の経路 (v2) と閉じた式。W = <δ²> の増加は Emittance[] の経路の値を使う (式の検証は、ほかの成分との比)')
for vlab, src in VARIANTS:
    st, ffs, loc = setup(src, 'v2')
    el = st.els[loc - 1]
    L, ang, k = float(el.L), float(el.ANGLE), float(el.K1)
    h = ang / L
    out()
    out('  %s: h = 1/ρ = %.6f /m、k = K1/L = %.6f /m²、K = h² + k = %+.6f /m²' % (vlab, h, k, h * h + k))
    for ed in (1.0, 4.0, 16.0, 64.0):
        ph = _Phys(float(ffs.momentum()), float(st.circ), emidiv=ed)
        s6 = C6._turn([el], np.zeros(6), ph, trf0=float(st.trf0), rfsw=True, radcod=True, radiation=True)
        B = np.array(s6.B)
        Bc, ww, I = closed(h, k, L, B[5, 5])
        # <px δ> の成分の偏りから、刻み Δ を決める: 比 − 1 = −(Δ/2) ww/I
        dl = -2.0 * (B[1, 5] / Bc[1, 5] - 1.0) * I[1, 5] / ww[1, 5]
        out('    EMITDIV = %g: <px δ> の偏り %+.4e → 刻み Δ = %.5f m (L/Δ = %.1f)。W = %.6e' % (ed, B[1, 5] / Bc[1, 5] - 1.0, dl, L / dl, B[5, 5]))
        row = []
        for i, j in PAIRS:
            pred = -(dl / 2.0) * ww[i, j] / I[i, j]
            row.append('<%s %s> %+.4e (予想 %+.4e)' % (NAME[i], NAME[j], B[i, j] / Bc[i, j] - 1.0, pred))
        out('      経路/式 − 1: ' + '、'.join(row[:5]))
        out('                   ' + '、'.join(row[5:]))
    Bc, ww, I = closed(h, k, L, 1.0)
    out('    閉じた式の B/W: ' + '、'.join('<%s %s> %+.6e' % (NAME[i], NAME[j], Bc[i, j]) for i, j in PAIRS))

out()
out('(2) 追跡 (RAD ON・FLUC ON) の出口の共分散と閉じた式。粒子 %d 個 × 種 %d 個 (± は種の間のばらつきから出した平均の誤差。乱数の 2 本の列を交互に使う)' % (NPART, NSEED))
for vlab, src in VARIANTS:
    for mode in ('v2', 'k64'):
        st, ffs, loc = setup(src, mode)
        el = st.els[loc - 1]
        L, ang, k = float(el.L), float(el.ANGLE), float(el.K1)
        h = ang / L
        covs = []
        for i in range(NSEED):
            st.seed = None
            T6.RNG.restore(SEED0 + 2 * i)
            tr = st.make_run(np.zeros((NPART, 6)), alost=1e30, zlost=1e30)
            with np.errstate(all='ignore'):
                tr.segment(loc, loc + 1)
            covs.append(np.cov(state_out(tr.S, tr.n)[:, :6].T))
        covs = np.array(covs)
        cm = covs.mean(axis=0)
        ce = covs.std(axis=0, ddof=1) / math.sqrt(NSEED) if NSEED > 1 else np.zeros((6, 6))
        ph = _Phys(float(ffs.momentum()), float(st.circ), emidiv=64.0)
        W = float(np.array(C6._turn([el], np.zeros(6), ph, trf0=float(st.trf0), rfsw=True, radcod=True, radiation=True).B)[5, 5])
        Bc, ww, I = closed(h, k, L, W)
        out()
        out('  %s、%s: <δ²> 追跡 %.5e ± %.1e、W (Emittance[] の経路) %.5e、比 %.4f ± %.4f' % (vlab, mode, cm[5, 5], ce[5, 5], W, cm[5, 5] / W, ce[5, 5] / W))
        for i, j in PAIRS:
            out('    <%s %s>: 追跡 %+.5e ± %.1e、閉じた式 %+.5e、比 %.4f ± %.4f' % (NAME[i], NAME[j], cm[i, j], ce[i, j], Bc[i, j], cm[i, j] / Bc[i, j], abs(ce[i, j] / Bc[i, j])))
io.open(OUT, 'w', encoding='utf8', newline='\n').write('\n'.join(lines) + '\n')
