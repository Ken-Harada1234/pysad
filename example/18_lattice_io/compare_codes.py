# -*- coding: utf-8 -*-
"""pysad のラティスを他のコードの形式で書き、各コードで光学を計算して pysad と比べる (docs/37_lattice_io.md §4 の再現)。
usage: py -3.12 compare_codes.py [FODO,ASTRID2,PF,KEKLS] [出力フォルダ]
外部のコードは、見つかったものだけを使う (環境変数で場所を指定する。無いものは skip):
  PYSAD_MADX          MAD-X の実行ファイル (標準入力から deck を流す。PTC つきの 5.x)      既定: D:\\work\\madx\\5.09.01\\madx-win64-gnu.exe
  PYSAD_PYAT_PYTHON   pyAT の入った python                                                 既定: C:\\Users\\coding\\venvs\\collective312\\Scripts\\python.exe
  PYSAD_OCELOT_PYTHON Ocelot の入った python                                                既定: py -3.12 と同じ python
  elegant は WSL (`~/elegant/env.sh` を source して `elegant`・`sdds2stream` を使う)
結果の読み方: チューンは全コードで 1e-8 程度で一致する。クロマティシティは、MAD-X の通常の twiss・elegant の CSBEND・AT の既定の BEND では
端や偏向磁石の模型の違いで差が出る (MAD-X は PTC と、elegant は SBEN と比べる。docs/37 §4)。"""
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import warnings

warnings.filterwarnings('ignore')
os.environ.setdefault('PYSAD_QUIET', '1')

import pysad
from pysad.parser import load_sad_file

HERE = os.path.dirname(os.path.abspath(__file__))
EX = os.path.dirname(HERE)
CASES = {                                       # 名前: (ファイル, ライン, 運動量 [eV])
    'FODO': (os.path.join(EX, '00_lattice', 'FODO_ring.sad'), 'RING', 3.0e9),
    'ASTRID2': (os.path.join(EX, 'astrid', 'lattice', 'ASTRID2_v01_01.sad'), 'RING', 0.58e9),
    'PF': (os.path.join(EX, 'pf', 'lattice', 'v9_16_asym.sad'), 'RING', 2.5e9),
    'KEKLS': (os.path.join(EX, 'kek_ls', 'lattice', 'kek_ls_v03_68.sad'), 'RINGC', 3.0e9),
}
MADX = os.environ.get('PYSAD_MADX') or r'D:\work\madx\5.09.01\madx-win64-gnu.exe'
PYAT = os.environ.get('PYSAD_PYAT_PYTHON') or r'C:\Users\coding\venvs\collective312\Scripts\python.exe'
OCELOT = os.environ.get('PYSAD_OCELOT_PYTHON') or sys.executable


def pysad_optics(lat):
    r = lat.twiss_table()
    return (float(r[-1].mux) / 2 / math.pi, float(r[-1].muy) / 2 / math.pi) + tuple(lat.chromaticity())


def madx(path, wd):
    if not os.path.exists(MADX):
        return None
    deck = open(path, encoding='utf-8').read() + ('\nuse, sequence=ring;\ntwiss;\nvalue, table(summ,q1), table(summ,q2);\nptc_create_universe;\n'
                                                  'ptc_create_layout, model=2, method=6, nst=40, exact=true;\nptc_twiss, closed_orbit, icase=5, no=2, table=ptc_twiss;\n'
                                                  'value, table(ptc_twiss_summary,dq1), table(ptc_twiss_summary,dq2);\nstop;\n')
    run = os.path.join(wd, 'run.madx')
    open(run, 'w', encoding='utf-8').write(deck)
    out = subprocess.run([MADX], stdin=open(run, encoding='utf-8'), capture_output=True, text=True, cwd=wd, timeout=900).stdout

    def g(tab, n):
        m = re.search(r'table\(\s*%s\s+%s\s*\)\s*=\s*([-+0-9.eE]+)' % (tab, n), out)
        return float(m.group(1)) if m else float('nan')
    return g('summ', 'q1'), g('summ', 'q2'), g('ptc_twiss_summary', 'dq1'), g('ptc_twiss_summary', 'dq2')


def pyat(path):
    if not os.path.exists(PYAT):
        return None
    code = ('import sys, json, warnings; warnings.filterwarnings("ignore"); import at\n'
            'r = at.load_lattice(sys.argv[1]).disable_6d(copy=True)\nprint(json.dumps(list(r.get_tune()) + list(r.get_chrom())))\n')
    r = subprocess.run([PYAT, '-c', code, path], capture_output=True, text=True, timeout=900)
    try:
        return tuple(json.loads(r.stdout.strip().split('\n')[-1]))
    except Exception:
        return None


def ocelot(path):
    code = ('import sys, json, runpy, io, math, contextlib, warnings; warnings.filterwarnings("ignore")\nbuf = io.StringIO()\n'
            'with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):\n    ns = runpy.run_path(sys.argv[1])\n    from ocelot import twiss\n    tws = twiss(ns["lat"])\n'
            'print(json.dumps([tws[-1].mux / 2 / math.pi, tws[-1].muy / 2 / math.pi]))\n')
    try:
        r = subprocess.run([OCELOT, '-c', code, path], capture_output=True, text=True, timeout=900)
        return tuple(json.loads(r.stdout.strip().split('\n')[-1]))
    except Exception:
        return None


def elegant(lte, wd, p0):
    from pysad import lio_elegant
    lio_elegant.write_ele_example(os.path.join(wd, 'ring.ele'), os.path.basename(lte), 'RING', p0)
    p = os.path.abspath(wd).replace(os.sep, '/')
    wsl = '/mnt/' + p[0].lower() + p[2:]
    cmd = "source ~/elegant/env.sh >/dev/null 2>&1; cd '%s' && elegant ring.ele > elegant.log 2>&1; sdds2stream -parameters=nux,nuy,dnux/dp,dnuy/dp out.twi" % wsl
    try:
        r = subprocess.run(['wsl', '--', 'bash', '-lc', cmd], capture_output=True, text=True, timeout=900)
        t = r.stdout.replace('\x00', '').split()
        return tuple(float(x) for x in t[:4]) if len(t) >= 4 else None
    except Exception:
        return None


def show(tag, v, ref, tunes_only=False):
    if v is None:
        print('   %-26s (skip: 見つからない)' % tag)
        return
    nu = [v[i] + int(ref[i]) if v[i] < 1 and ref[i] > 1 else v[i] for i in range(2)]       # pyAT・MAD-X の PTC は端数のチューンを返す
    s = '   %-26s nu = %.8f %.8f   d nu = %+.1e %+.1e' % (tag, nu[0], nu[1], nu[0] - ref[0], nu[1] - ref[1])
    if not tunes_only and len(v) >= 4:
        s += '   xi = %+.5f %+.5f   d xi = %+.1e %+.1e' % (v[2], v[3], v[2] - ref[2], v[3] - ref[3])
    print(s)


def main(names, out):
    os.makedirs(out, exist_ok=True)
    for name in names:
        path, line, p0 = CASES[name]
        lat = load_sad_file(path).build_lattice(line)
        ref = pysad_optics(lat)
        print('%s: pysad nu = %.8f %.8f   xi = %+.5f %+.5f   (%d elements)' % (name, ref[0], ref[1], ref[2], ref[3], len(lat.elements)))
        wd = os.path.join(out, name)
        os.makedirs(wd, exist_ok=True)
        f = os.path.join(wd, 'ring.madx')
        lat.export(f, momentum_eV=p0, name='ring')
        show('MAD-X twiss + PTC (xi)', madx(f, wd), ref)
        f = os.path.join(wd, 'ring.lte')
        lat.export(f, momentum_eV=p0, name='RING', bend_type='SBEN')
        show('elegant (SBEN)', elegant(f, wd, p0), ref)
        for ext in ('.json', '.m', '.mat'):
            f = os.path.join(wd, 'ring' + ext)
            lat.export(f, momentum_eV=p0, name='ring', steps=100)
        r = pyat(os.path.join(wd, 'ring.json'))
        show('pyAT (steps=100)', None if r is None else (r[0], r[1], r[2], r[3]), ref)
        f = os.path.join(wd, 'ring_oc.py')
        lat.export(f, momentum_eV=p0, name='ring')
        show('Ocelot', ocelot(f), ref, tunes_only=True)
        back = pysad.import_lattice(os.path.join(wd, 'ring.madx'), line='ring')
        b = pysad_optics(back)
        print('   往復 (書く → 読む)          d nu = %+.1e %+.1e   d xi = %+.1e %+.1e' % (b[0] - ref[0], b[1] - ref[1], b[2] - ref[2], b[3] - ref[3]))


if __name__ == '__main__':
    names = (sys.argv[1] if len(sys.argv) > 1 else 'FODO,ASTRID2').split(',')
    main(names, sys.argv[2] if len(sys.argv) > 2 else os.path.join(tempfile.gettempdir(), 'pysad_lattice_io'))
