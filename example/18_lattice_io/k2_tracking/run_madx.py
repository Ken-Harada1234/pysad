import sys, os, json, subprocess, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
import tempfile
OUT = os.environ.get('PYSAD_K2T') or os.path.join(tempfile.gettempdir(), 'pysad_k2_tracking')
MADX = os.environ.get('PYSAD_MADX') or r'D:\work\madx\5.09.01\madx-win64-gnu.exe'
orb = json.load(open(os.path.join(OUT, 'orbits.json')))
TAIL = """
use, sequence=ring;
ptc_create_universe;
ptc_create_layout, model=2, method=6, nst=40, exact=true;
ptc_start, x=%.12e, px=%.12e, y=%.12e, py=%.12e, t=0, pt=%.12e;
ptc_track, icase=5, closed_orbit=false, turns=%d, file="trk", onetable=true, maxaper={1,1,1,1,1,1};
ptc_track_end;
ptc_end;
stop;
"""


def run(name, tag):
    wd = os.path.join(OUT, name + tag)
    res = []
    for dp in DPS:
        o = orb[name + tag][str(dp)]
        for f in glob.glob(os.path.join(wd, 'trk*')):
            os.remove(f)
        deck = open(os.path.join(wd, 'ring.madx')).read() + TAIL % (o[0] + AMP, o[1], o[2] + AMP, o[3], dp, NT)
        open(os.path.join(wd, 'trk.madx'), 'w').write(deck)
        out = subprocess.run([MADX], stdin=open(os.path.join(wd, 'trk.madx')), capture_output=True, text=True, cwd=wd, timeout=3000).stdout
        fs = [f for f in glob.glob(os.path.join(wd, 'trk*')) if not f.endswith('.madx')]
        if not fs:
            print(out[-1500:])
            raise SystemExit('no table')
        lines = open(fs[0]).read().split('\n')
        cols = [l.split()[1:] for l in lines if l.startswith('*')][0]
        rows = [l.split() for l in lines if l.strip() and l[0] not in '@*$#']
        ix, iy = cols.index('X'), cols.index('Y')
        x = [float(r[ix]) for r in rows]
        y = [float(r[iy]) for r in rows]
        res.append((tune_fft(x), tune_fft(y), len(x)))
    return [(res[1][i] - res[0][i]) / (DPS[1] - DPS[0]) for i in range(2)], res


for name in sys.argv[1:]:
    on, ro = run(name, 'on')
    off, rf = run(name, 'off')
    print(name, 'MAD-X PTC track+FFT: turns', ro[0][2], ' xi_on', on, 'xi_off', off, 'd(sext)', [on[i] - off[i] for i in range(2)], flush=True)
