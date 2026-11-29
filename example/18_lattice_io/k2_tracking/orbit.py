import os, tempfile, sys, json, warnings; warnings.filterwarnings('ignore'); import at, numpy as np
import os, tempfile
OUT = os.environ.get('PYSAD_K2T') or os.path.join(tempfile.gettempdir(), 'pysad_k2_tracking'); res={}
for name in sys.argv[1:]:
    for tag in ('on','off'):
        r=at.load_lattice(os.path.join(OUT, name + tag, 'ring.json')).disable_6d(copy=True)
        res[name+tag]={str(dp):list(r.find_orbit4(dp=dp)[0][:4]) for dp in (-2e-3,2e-3)}
json.dump(res,open(os.path.join(OUT,'orbits.json'),'w'),indent=1); print(json.dumps(res)[:300])
