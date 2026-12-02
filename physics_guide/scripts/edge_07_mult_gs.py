# -*- coding: utf-8 -*-
"""MULT の端部 (06_edge_fringe.md §9.2) の、SAD 本体 (gs) との比較。

スキュー成分つき・端つきの MULT 5 本 (領域の外。3 GeV/c、L = 0.3 m) を 1 回だけ追跡し、pysad の k64 モードの結果を gs の出力と比べる。
  M1: K2 + SK2 (6 極 + スキュー 6 極。非線形フリンジ ttfrins の回転の向き (6.13b))
  M2: SK1 + F1 + FRINGE=3 (スキュー四極の線形フリンジ)
  M3: K0 + SK0 + K1 + FB1 + FB2 + FRINGE=3 (tblfri の水平・垂直)
  M4: K3 + SK3、FRINGE=1 (8 極)
  M5: SK2、DISFRIN=1 (非線形フリンジなし)
基準 GS は、K64 の gs (SAD Ver.1.4.4.2k64。2026-10-19 のビルド、無修正。sad1.exe の SHA256 は 8f49b07a… (Linux6)) の出力 (2026-12-02。$FORM = "20.14")。
gs が無くても動く (基準は下に書き込んである)。台本は SRC。
あわせて、比較の感度 (端の項を入れた場合と入れない場合の pysad の差) を出す: 差が端の効果より十分小さければ、端の式が gs と同じと言える。
"""
import contextlib
import io
import re
import numpy as np
import _common as C

C.start(__file__)
from pysad import compat
from pysad.ffscmd import run_sad_string

print('pysad:', C.pysad_src())

BEAM = 'b0 = {1, {{1e-3, -2e-3, 5e-4}, {1e-4, 3e-4, -2e-4}, {-1e-3, 1e-3, 2e-3}, {2e-4, -1e-4, 1e-4}, {0, 0, 0}, {1e-3, -2e-3, 0}, {1, 1, 1}}};\n'
ELEMS = {
    1: 'L=0.3 K2=40 SK2=25 FRINGE=3',
    2: 'L=0.3 SK1=0.4 F1=0.02 FRINGE=3',
    3: 'L=0.3 K0=0.01 SK0=0.004 K1=0.3 FB1=0.03 FB2=0.05 FRINGE=3',
    4: 'L=0.3 K3=900 SK3=-600 FRINGE=1',
    5: 'L=0.3 SK2=25 FRINGE=3 DISFRIN=1',
}
# gs の出力: (x の 3 粒子、px、y、py、z) の順。3 粒子の初期値は BEAM
GS = {
    1: [.00104321532937, -.00187556836531, 4.251843698058E-4, 7.280766256476E-5, 1.974900060295E-4, -9.91504413729E-5,
        -9.09467368523E-4, 9.397101046319E-4, .00204716722464, 1.627987479295E-4, -1.40391162083E-4, 8.818250301713E-5, 0.0, 0.0, 0.0],
    2: [9.558540691783E-4, -.00175444268617, 6.028671373993E-4, -2.71917326514E-4, 6.743843769680E-4, 6.138259363458E-4,
        -7.99350087913E-4, 7.574911832954E-4, .00209843270992, 6.023091712616E-4, -8.62141760871E-4, 2.961957330330E-4, 0.0, 0.0, 0.0],
    3: [-.00149733908326, -.00418474514230, -.00210785075829, -.01005368789247, -.00898172260161, -.01018393922263,
        3.708870889707E-5, .00203679847233, .00321377998639, .00397101354653, .00425726445768, .00477614032840, 0.0, 0.0, 0.0],
    4: [.00105006794063, -.00184988750484, 4.003812217673E-4, 1.004683159022E-4, 2.992551199353E-4, -1.98476279045E-4,
        -9.00136103848E-4, 9.503189455779E-4, .00204987452036, 1.998495290603E-4, -9.83483104239E-5, 9.948353962353E-5, 0.0, 0.0, 0.0],
    5: [.00104385658121, -.00186156225512, 4.057631635209E-4, 7.568749446936E-5, 2.529453749779E-4, -1.77191044931E-4,
        -8.99694832818E-4, 9.586231512492E-4, .00203789257299, 2.018188869604E-4, -6.54946443528E-5, 5.140261865782E-5, 0.0, 0.0, 0.0],
}
NUM = re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?')


def src(el):
    return ('MOMENTUM = 3 GEV;\nDRIFT D=(L=0.1);\nMARK ST=();\nMULT M1=(%s);\nLINE L1=(ST D M1 D);\nFFS;\nNORAD; NORFSW;\n$FORM = "20.14";\n' % el
            + BEAM + 'USE L1; r = TrackParticles[b0, "$$$", 1, 1];\nPrint["TAG_R ", Flatten[Take[r[[2]], 5]]];\nexit;\n')


def run(el):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
        run_sad_string(src(el))
    t = buf.getvalue()
    i = t.rindex('TAG_R ')
    return np.array([float(x) for x in NUM.findall(t[i + 6:])][:15])


print('\n台本 (M1 の場合。ほかは MULT の括弧の中だけが違う):')
print(src(ELEMS[1]))

print('== (a) pysad と gs の差 (x, px, y, py, z の 3 粒子。gs の表示は 14 桁) ==')
for mode in ('k64', 'v2'):
    compat.set_mode(mode)
    for k in sorted(ELEMS):
        r = run(ELEMS[k])
        g = np.array(GS[k])
        print('%-3s M%d (%s): 最大差 %.1e (値の最大 %.1e)' % (mode, k, ELEMS[k], np.abs(r - g).max(), np.abs(g).max()))

print('\n== (b) 比較の感度: 端の項を入れた場合と入れない場合の pysad (k64) の差 ==')
compat.set_mode('k64')
for a, b, lab in ((1, 'L=0.3 K2=40 SK2=25 FRINGE=3 DISFRIN=1', 'M1: 非線形フリンジあり (DISFRIN=0) と なし (DISFRIN=1)'),
                  (2, 'L=0.3 SK1=0.4 FRINGE=3', 'M2: F1=0.02 と F1 なし'),
                  (2, 'L=0.3 SK1=0.4 F1=0.02 FRINGE=3 DISFRIN=1', 'M2: 非線形フリンジあり と なし'),
                  (3, 'L=0.3 K0=0.01 SK0=0.004 K1=0.3 FRINGE=3', 'M3: FB1・FB2 あり と なし'),
                  (3, 'L=0.3 K0=0.01 SK0=0.004 K1=0.3 FB1=0.05 FB2=0.03 FRINGE=3', 'M3: FB1 と FB2 を入れ替えた場合'),
                  (4, 'L=0.3 K3=900 SK3=-600 FRINGE=1 DISFRIN=1', 'M4: 非線形フリンジあり と なし'),
                  (1, 'L=0.3 K2=40 SK2=-25 FRINGE=3', 'M1: SK2 の符号を変えた場合')):
    print('%s の差 = %.1e' % (lab, np.abs(run(ELEMS[a]) - run(b)).max()))
print('→ (a) の k64 の差が (b) より十分小さければ、その端の項 (式・符号・入口と出口の向き) は gs と同じ')
