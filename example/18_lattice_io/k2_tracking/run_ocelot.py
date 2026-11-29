import sys, os, json, time, io, contextlib, runpy, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
import numpy as np
import tempfile
OUT = os.environ.get('PYSAD_K2T') or os.path.join(tempfile.gettempdir(), 'pysad_k2_tracking')
orb = json.load(open(os.path.join(OUT, 'orbits.json')))
NTURN = int(os.environ.get('NT', NT))
with contextlib.redirect_stdout(io.StringIO()):
    from ocelot import ParticleArray, Navigator
    from ocelot.cpbd.track import track


def run(name, tag):
    wd = os.path.join(OUT, name + tag)
    with contextlib.redirect_stdout(io.StringIO()):
        ns = runpy.run_path(os.path.join(wd, 'ring_oc.py'))
    from ocelot import MagneticLattice, MethodTM, SecondTM
    lat = MagneticLattice(ns['ring'], method=MethodTM({'global': SecondTM})); E = ns['E_TOT']
    res = []
    for dp in DPS:
        o = orb[name + tag][str(dp)]
        p = ParticleArray(1)
        p.E = E
        p.rparticles[:, 0] = [o[0] + AMP, o[1], o[2] + AMP, o[3], 0.0, dp]
        xs, ys = [], []
        for i in range(NTURN):
            with contextlib.redirect_stdout(io.StringIO()):
                navi = Navigator(lat)
                _, p = track(lat, p, navi, print_progress=False, calc_tws=False)
            xs.append(p.rparticles[0, 0]); ys.append(p.rparticles[2, 0])
        res.append((tune_fft(xs), tune_fft(ys), len(xs)))
        print('   ', name, tag, dp, res[-1], flush=True)
    return [(res[1][i] - res[0][i]) / (DPS[1] - DPS[0]) for i in range(2)], res


t0 = time.time()
for name in sys.argv[1:]:
    on, ro = run(name, 'on')
    off, rf = run(name, 'off')
    print(name, 'Ocelot track+FFT: turns', ro[0][2], ' xi_on', on, 'xi_off', off, 'd(sext)', [on[i] - off[i] for i in range(2)], 'time %.0fs' % (time.time() - t0), flush=True)
