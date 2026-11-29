import sys, os, copy, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'))
import compare_codes as C
from pysad import lio_model
import tempfile
OUT = os.environ.get('PYSAD_K2T') or os.path.join(tempfile.gettempdir(), 'pysad_k2_tracking')
for name in sys.argv[1:]:
    path, line, p0 = C.CASES[name]
    lat = C.load_sad_file(path).build_lattice(line)
    d = lio_model.from_pysad(lat, p0, 'log', 'ring')
    d.elements = [e for e in d.elements if e.kind != 'cavity']
    for tag, zero in (('on', False), ('off', True)):
        dd = copy.deepcopy(d)
        if zero:
            for e in dd.elements:
                if e.kind == 'sext': e.p['k2'] = 0.0
        la = lio_model.to_pysad(dd)
        wd = os.path.join(OUT, name + tag); os.makedirs(wd, exist_ok=True)
        la.export(os.path.join(wd, 'ring.madx'), momentum_eV=p0, name='ring')
        la.export(os.path.join(wd, 'ring.lte'), momentum_eV=p0, name='RING', bend_type='SBEN')
        la.export(os.path.join(wd, 'ring.json'), momentum_eV=p0, name='ring', steps=100)
        la.export(os.path.join(wd, 'ring_oc.py'), momentum_eV=p0, name='ring')
        print(name, tag, 'ok', C.pysad_optics(la)[2:])
