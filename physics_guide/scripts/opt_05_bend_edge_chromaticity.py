# -*- coding: utf-8 -*-
r"""偏向磁石の硬い端の縦磁場と、垂直の色収差 (12_linear_optics.md §7)。

扇形の偏向磁石の端では、B_y が 0 から B0 に跳ぶ。∇×B = 0 から、端に縦磁場 B_s = ±B0 y δ(s) がある。
水平の傾き p_x を持つ粒子は、この縦磁場から垂直の蹴り
    Δp_y = −h y p_x/p_z (入口)、 +h y p_x/p_z (出口)        h = ANGLE/L
を受ける (薄い四極の K L = +h p_x/p_z (入口)、−h p_x/p_z (出口) と同じ形)。p_x は分散の傾き η' δ を含むので、垂直の色収差に
    Δ(dν_y/dδ) = (1/4π) Σ_偏向磁石 h (β_y1 η'_1 − β_y2 η'_2)        (1: 入口、2: 出口)
だけ寄与する。端の場を持たない「本体だけ」のハミルトニアンの写像には、この項が無い。

(a) 偏向磁石 1 台: 追跡の出口の p_y と、h y p_x2/p_z2 (y = 1 mm、δ = 1e-3。入口は p_x = 0)。
(b) リング (opt_02 と同じ): 上の和と、opt_02 の「追跡」と「厳密な H (フリンジなし) の写像」の dν_y/dδ の差。
(c) 水平: 端の縦磁場は p_y y の 2 次なので、水平の色収差には 1 次で寄与しない (opt_02 の水平の一致)。
"""
import io
import math
import os
import re
import _common as C

C.start(__file__)
from pysad.ffscmd import run_sad_string
from pysad import compat

compat.set_mode('v2')
print('pysad:', C.pysad_src())
NUM = re.compile(r'[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?')
ANG = 2 * math.pi / 16
LB = 1.2
h = ANG / LB


def tags(src):
    out = io.StringIO()
    run_sad_string(src, out=out)
    return [[float(x) for x in NUM.findall(l[3:])] for l in out.getvalue().splitlines() if l.startswith('TAG')]


# ------------------------------------------------------------------ (a)
print('\n== (a) 偏向磁石 1 台: 出口の p_y ==')
src = '''MOMENTUM = 3GEV;
BEND B=(L=1.2 ANGLE=%.15g %%s);
MARK ST=();
LINE LA=(ST B);
FFS;
USE LA;
NORAD; NORFSW;
b = {1, {{0, 0}, {0, 0}, {1e-3, 1e-3}, {0, 0}, {0, 0}, {1e-3, -2e-3}, {1, 1}}};
r = TrackParticles[b, 3, 1, 1];
$FORM = "22.16";
Print["TAG ", r[[2, 2]], " ", r[[2, 4]]];
''' % ANG
for lab, kw in (('既定 (DISFRIN = 0)', ''), ('DISFRIN = 1', 'DISFRIN=1')):
    v = tags(src % kw)[0]
    for i, d in enumerate((1e-3, -2e-3)):
        px2, py2 = v[i], v[2 + i]
        pz2 = math.sqrt((1 + d) ** 2 - px2 ** 2 - py2 ** 2)
        est = h * 1e-3 * px2 / pz2
        print('%-20s δ = %+.0e: 出口の p_x = %.9e (δ sin(hL) = %.9e)、p_y = %.9e、h y p_x/p_z = %.9e (比 %.6f)' % (
            lab, d, px2, d * math.sin(ANG), py2, est, py2 / est))

# ------------------------------------------------------------------ (b)
print('\n== (b) リング: 端の項の和と、垂直の色収差の差 ==')
ring = '''MOMENTUM = 3GEV;
DRIFT D1=(L=0.8) D2=(L=0.3);
BEND B=(L=1.2 ANGLE=%.15g);
QUAD QF=(L=0.3 K1=0.35) QD=(L=0.3 K1=-0.33);
MARK ST=();
LINE CELL=(QF D1 B D2 QD D1 B D2);
LINE RING=(ST CELL CELL CELL CELL CELL CELL CELL CELL);
FFS;
USE RING; CELL; CALC;
$FORM = "20.14";
Print["TAG ", Twiss["BY","B.1"], " ", Twiss["EPX","B.1"], " ", Twiss["BY","D2.1"], " ", Twiss["EPX","D2.1"], " ",
  Twiss["BY","B.2"], " ", Twiss["EPX","B.2"], " ", Twiss["BY","D2.2"], " ", Twiss["EPX","D2.2"]];
''' % ANG
v = tags(ring)[0]
tot = 0.0
for k, nm in ((0, 'B.1'), (4, 'B.2')):
    by1, ep1, by2, ep2 = v[k:k + 4]
    print('%s: 入口 β_y = %.5f、η\' = %+.6f、出口 β_y = %.5f、η\' = %+.6f → h (β_y1 η\'_1 − β_y2 η\'_2) = %+.6f' % (nm, by1, ep1, by2, ep2, h * (by1 * ep1 - by2 * ep2)))
    tot += h * (by1 * ep1 - by2 * ep2)
est = 8 * tot / (4 * math.pi)
print('8 セルの和 / 4π = %.6f' % est)
# opt_02 の出力から、厳密な H (フリンジなし) と追跡の dν_y/dδ を読む
p = os.path.join(C.OUT_DIR, 'opt_02_chromaticity.out.txt')
ref = None
trk = None
for l in io.open(p, encoding='utf8'):
    m = re.search(r'dν/dδ = \(([-0-9.]+), ([-0-9.]+)\)', l)
    if m and ref is None and '追跡' not in l:
        ref = (float(m.group(1)), float(m.group(2)))
    m = re.search(r'追跡 dν/dδ = \(([-0-9.]+), ([-0-9.]+)\)', l)
    if m and trk is None:
        trk = (float(m.group(1)), float(m.group(2)))
print('opt_02: 厳密な H (フリンジなし) の写像 dν/dδ = %s、追跡 = %s' % (ref, trk))
print('垂直の差 (追跡 − フリンジなし) = %.5f、端の項の和 = %.5f (差 %.1e)' % (trk[1] - ref[1], est, trk[1] - ref[1] - est))
print('水平の差 (追跡 − フリンジなし) = %.5f (端の縦磁場は水平に 1 次で寄与しない)' % (trk[0] - ref[0]))
compat.set_mode(None)
