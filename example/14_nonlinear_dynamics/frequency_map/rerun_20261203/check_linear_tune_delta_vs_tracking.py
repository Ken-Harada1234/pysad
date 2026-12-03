# -*- coding: utf-8 -*-
"""δ ≠ 0 の線形のチューン (CALC: lat.twiss_table(delta=δ)) と、微小振幅 (1e-6 m) の追跡 + NAFF のチューンを比べる。
k64、v2 (K1 ≠ 0 の BEND の端の四極のフリンジを CALC に入れない = B345 の修正の前)、v2 (今) の 3 通り。RFSW・RAD OFF、1024 周。
使い方: py -3.12 check_linear_tune_delta_vs_tracking.py [astrid2|kekls]
"""
import io, os, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf8')
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..'))
sys.path.insert(0, ROOT)
os.environ.setdefault('PYSAD_QUIET', '1')
import warnings
warnings.simplefilter('ignore')
import numpy as np
from pysad import compat
from pysad.parser import load_sad_string
from pysad.trksetup import TrackSetup
from pysad.freqmap import frequency_map

RINGS = {'astrid2': (os.path.join(ROOT, 'example', 'astrid', 'lattice', 'ASTRID2_v01_01.sad'), 2, 'ASTRID2 (0.58 GeV、45.7 m)'),
         'kekls': (os.path.join(ROOT, 'pysad', 'tests', 'kek-ls_v03_12.lat'), 3, '大きなリング A (KEK-LS。3 GeV、603.1 m)')}
ring = sys.argv[1] if len(sys.argv) > 1 else 'astrid2'
path, loc, label = RINGS[ring]
src = io.open(path, encoding='utf8', errors='replace').read()
dps = [-0.02, -0.01, 0.0, 0.01, 0.02]
print('%s、位置 %d、RFSW・RAD OFF、1024 周。CALC − 追跡 (νx, νy)' % (label, loc))
track = {}
for mode, lab, fringe in (('k64', 'k64', None), ('v2', 'v2 (端の四極のフリンジを CALC に入れない)', False), ('v2', 'v2 (今)', None)):
    compat.set_mode(mode)
    compat.set_bend_k1_fringe_calc(fringe)
    try:
        lat = load_sad_string(src).build_lattice('RING')
        calc = []
        for d in dps:
            try:
                rows = lat.twiss_table(delta=d)
                calc.append((rows[-1].mux / 2 / np.pi % 1, rows[-1].muy / 2 / np.pi % 1))
            except Exception as e:      # noqa
                calc.append((np.nan, np.nan))
    finally:
        compat.set_bend_k1_fringe_calc(None)
    if mode not in track:
        st, _ffs = TrackSetup.from_source(src, 'RING', rad=False, rfsw=False, alost=0.1)
        r = frequency_map(st, loc, x=[1e-6], y=[1e-6], dp=dps, nturn=1024)
        track[mode] = [(float(r.nux1[j]) % 1, float(r.nuy1[j]) % 1) for j in range(len(dps))]
    print('== %s' % lab)
    for j, d in enumerate(dps):
        tx, ty = track[mode][j]
        print('   δ = %+.1f%%: CALC (%.6f, %.6f)、追跡 (%.6f, %.6f)、CALC − 追跡 (%+.2e, %+.2e)' % (d * 100, calc[j][0], calc[j][1], tx, ty, calc[j][0] - tx, calc[j][1] - ty))
