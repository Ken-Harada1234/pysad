import sys, os, json, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
import tempfile
OUT = os.environ.get('PYSAD_K2T') or os.path.join(tempfile.gettempdir(), 'pysad_k2_tracking')
P0 = {'ASTRID2': 0.58e9, 'PF': 2.5e9}
orb = json.load(open(os.path.join(OUT, 'orbits.json')))
ELE = """&run_setup
    lattice = "trk.lte", use_beamline = "TRK", p_central_mev = %s, default_order = 2, concat_order = 0, print_statistics = 0,
&end
&run_control
    n_passes = %d,
&end
&sdds_beam
    input = "beam.sdds", input_type = "elegant",
&end
&track
&end
"""


def run(name, tag):
    wd = os.path.join(OUT, name + tag)
    lte = open(os.path.join(wd, 'ring.lte')).read()
    lte += '\nW: WATCH, FILENAME="w.sdds", MODE="coordinates"\nTRK: LINE=(RING, W)\n'
    open(os.path.join(wd, 'trk.lte'), 'w', newline='\n').write(lte)
    open(os.path.join(wd, 'trk.ele'), 'w', newline='\n').write(ELE % (repr(P0[name] * 1e-6), NT))
    bg = P0[name] / 0.51099895e6
    res = []
    for dp in DPS:
        o = orb[name + tag][str(dp)]
        s = ('SDDS1\n&column name=x, units=m, type=double &end\n&column name=xp, type=double &end\n&column name=y, units=m, type=double &end\n'
             '&column name=yp, type=double &end\n&column name=t, units=s, type=double &end\n&column name=p, type=double &end\n'
             '&column name=particleID, type=long &end\n&data mode=ascii, no_row_counts=1 &end\n')
        s += '%.12e %.12e %.12e %.12e 0 %.12e 1\n' % (o[0] + AMP, o[1] / (1 + dp), o[2] + AMP, o[3] / (1 + dp), (1 + dp) * bg)
        open(os.path.join(wd, 'beam.sdds'), 'w', newline='\n').write(s)
        p = os.path.abspath(wd).replace(os.sep, '/')
        wsl = '/mnt/' + p[0].lower() + p[2:]
        cmd = ("source ~/elegant/env.sh >/dev/null 2>&1; cd '%s' && rm -f w.sdds && elegant trk.ele > trk.log 2>&1; "
               "sdds2stream -columns=x,y w.sdds" % wsl)
        r = subprocess.run(['wsl', '--', 'bash', '-lc', cmd], capture_output=True, text=True, timeout=3000)
        v = [float(t) for t in r.stdout.replace('\x00', '').split()]
        if len(v) < 2 * NT:
            print(r.stdout[-300:], r.stderr[-300:]); raise SystemExit('elegant failed %s %s' % (name, tag))
        x, y = v[0::2], v[1::2]
        res.append((tune_fft(x), tune_fft(y), len(x)))
    return [(res[1][i] - res[0][i]) / (DPS[1] - DPS[0]) for i in range(2)], res


for name in sys.argv[1:]:
    on, ro = run(name, 'on')
    off, rf = run(name, 'off')
    print(name, 'elegant SBEN track+FFT: turns', ro[0][2], ' xi_on', on, 'xi_off', off, 'd(sext)', [on[i] - off[i] for i in range(2)], flush=True)
