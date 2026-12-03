# -*- coding: utf-8 -*-
"""Emittance[] の平衡エミッタンス εx が、放射の刻みの倍率 EMITDIV にどう依るかを、2 つのリングで調べる (13 章 §6.4)。

Emittance[] の経路 (K64 の tradke) は、1 刻みの励起を刻みの終わりに足すので、要素 1 台の励起の行列は刻みの 1 次で偏る
(rad_08_bend_excitation_matrix_closed_form.py)。リング 1 周の平衡エミッタンスでは、その 1 次の項が偏向磁石の入口と出口で
打ち消し合い ((13.7e))、残りはおよそ刻みの 2 次になる。ここでは EMITDIV = 1, 2, 4, ..., 128 の εx を出し、
刻みの 2 次を仮定した外挿 (64 と 128 から (4 ε_128 − ε_64)/3) との差と、EMITDIV を 2 倍にしたときの差の比を出す。
減衰率・σδ・εz・U0 が EMITDIV にほとんど依らないことも出す。
EMITDIV と EMITDIVB は積で効く (偏向磁石の刻み数は EMITDIV·EMITDIVB に比例) ことも確かめる。

リング: 大きなリング A (pysad/tests/kek-ls_v03_12.lat。3 GeV。clone にだけある) と PF (example/pf/lattice/pf_2005_036nmrad.sad。2.5 GeV)。
v2、RFSW ON・RADCOD ON。

使い方: py -3.12 physics_guide/scripts/rad_09_emitdiv_convergence_ring.py   (出力は physics_guide/outputs/rad_09_emitdiv_convergence_ring.out.txt。数分)
"""
import io
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, ROOT)
os.environ.setdefault('PYSAD_QUIET', '1')
warnings.simplefilter('ignore')

from pysad import compat
from pysad import emit6d
from pysad.emit6d import emittance6d
from pysad.trksetup import TrackSetup

OUT = os.path.join(HERE, '..', 'outputs', 'rad_09_emitdiv_convergence_ring.out.txt')
lines = []


def out(s=''):
    lines.append(s)
    print(s)
    sys.stdout.flush()


RINGS = (('大きなリング A (3 GeV)', os.path.join(ROOT, 'pysad', 'tests', 'kek-ls_v03_12.lat'), 'RING'),
         ('PF (2.5 GeV、pf_2005_036nmrad)', os.path.join(ROOT, 'example', 'pf', 'lattice', 'pf_2005_036nmrad.sad'), 'RING'))
DIVS = (1, 2, 4, 8, 16, 32, 64, 128)
compat.set_mode('v2')
out('Emittance[] の εx の EMITDIV への依存 (v2、RFSW ON・RADCOD ON)')
try:
    for lab, path, line in RINGS:
        if not os.path.exists(path):
            out('%s: ラティスのファイルが無いので飛ばす' % lab)
            continue
        src = io.open(path, encoding='utf8', errors='replace').read()
        st, ffs = TrackSetup.from_source(src, line, rad=False, rfsw=True, fluc=False, alost=0.1)
        p0 = float(ffs.momentum())
        ex = {}
        oth = {}
        for d in DIVS:
            emit6d.EMITDIV[0], emit6d.EMITDIV[1] = float(d), 1.0
            r = emittance6d(ffs.lat, p0, rfsw=True, radcod=True)
            ex[d] = r['emittance_x']
            oth[d] = (np.array(r['damping_rate'], dtype=float), float(r['momentum_spread']), float(r['emittance_z']), float(r['energy_loss_eV']))
        lim = (4.0 * ex[128] - ex[64]) / 3.0
        out()
        out('%s (周長 %.2f m)。外挿 (刻みの 2 次を仮定) εx = %.8e m' % (lab, float(st.circ), lim))
        out('  EMITDIV   εx [m]            外挿との差      1 つ前の差との比')
        prev = None
        for d in DIVS:
            e = ex[d] / lim - 1.0
            out('  %7d   %.10e   %+.3e   %s' % (d, ex[d], e, '' if prev is None else '%.2f' % (prev / e)))
            prev = e
        out('  減衰率 (3 つのモード)・σδ・εz・U0 の、EMITDIV = 128 の値との差 (相対)')
        for d in (1, 4, 16):
            out('  %7d   減衰率 %s、σδ %+.1e、εz %+.1e、U0 %+.1e' % (d, '・'.join('%+.1e' % v for v in (oth[d][0] / oth[128][0] - 1.0)),
                oth[d][1] / oth[128][1] - 1.0, oth[d][2] / oth[128][2] - 1.0, oth[d][3] / oth[128][3] - 1.0))
        # EMITDIV と EMITDIVB の積
        emit6d.EMITDIV[0], emit6d.EMITDIV[1] = 2.0, 2.0
        e22 = emittance6d(ffs.lat, p0, rfsw=True, radcod=True)['emittance_x']
        emit6d.EMITDIV[0], emit6d.EMITDIV[1] = 1.0, 4.0
        e14 = emittance6d(ffs.lat, p0, rfsw=True, radcod=True)['emittance_x']
        emit6d.EMITDIV[0], emit6d.EMITDIV[1] = None, None
        edef = emittance6d(ffs.lat, p0, rfsw=True, radcod=True)['emittance_x']
        out('  EMITDIV = 2・EMITDIVB = 2: %.10e、EMITDIV = 1・EMITDIVB = 4: %.10e (EMITDIV = 4・EMITDIVB = 1 は %.10e)' % (e22, e14, ex[4]))
        out('  v2 の既定 (EMITDIV を与えない): %.10e (外挿との差 %+.3e)' % (edef, edef / lim - 1.0))
finally:
    emit6d.EMITDIV[0], emit6d.EMITDIV[1] = None, None
io.open(OUT, 'w', encoding='utf8', newline='\n').write('\n'.join(lines) + '\n')
