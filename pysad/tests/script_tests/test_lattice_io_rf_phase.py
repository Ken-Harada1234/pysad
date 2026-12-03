# -*- coding: utf-8 -*-
"""ラティスの読み書きの RF の位相の規約 (docs/37_lattice_io.md §3)。

SAD (K64・pysad) の CAVI のキックは Δδ = V/(p0 c)·sin(k z − φ) (k = 2πf/c、z > 0 が先行)。φ > 0 は、基準の粒子がエネルギーを失う向き。
同じキックになる他のコードの位相:
  MAD-X  : lag = 1/2 + φ/2π
  elegant: PHASE = 180° + φ
  AT     : TimeLag = −(φ/2π) c/f
  Ocelot : phi = 90° + φ   (Ocelot の phi は電圧の山からの角度)
2.7.5 までは、φ の符号が逆だった (φ = 0 は同じ。Ocelot は φ = 0 でも山の位相になっていた)。

外部のコードとの比較 (MAD-X 5.09.01・pyAT・Ocelot) は、実行ファイル・モジュールがあるときだけ走る (環境変数 PYSAD_MADX・PYSAD_PYAT_PYTHON か、既定の場所)。
elegant は試験に入れていない (手で確かめた値は docs/history/lattice_io_rf_phase_20261203.md)。
"""
import io
import json
import math
import os
import re
import subprocess

import pytest

from pysad import latticeio as L
from pysad.ffscmd import run_sad_string
from pysad.lio_model import Elem, LatticeData

C_LIGHT = 299792458.0
P0 = 3.0e9
VOLT = 1.0e6
FREQ = 5.0e8
ZS = (0.0, 1e-3, -1e-3)          # SAD の z (先行が正)
# 受け取ったままの gs (K64) の TrackParticles の Δδ (PHI = 0.1、L = 0、RFSW・NORAD、1 周)
GS_PHI01 = (-3.32778060317e-5, -2.98004181611e-5, -3.67515395613e-5)


def line(phi, cav_L=0.0):
    return LatticeData(name='rfline', momentum_eV=P0, kdef='lin', elements=[
        Elem('marker', 'ORIGIN'), Elem('drift', 'D1', 0.5),
        Elem('cavity', 'RF', cav_L, {'volt': VOLT, 'freq': FREQ, 'phi': phi, 'harm': 0}), Elem('drift', 'D2', 0.5)])


def formula(phi):
    k = 2 * math.pi * FREQ / C_LIGHT
    return [VOLT / P0 * math.sin(k * z - phi) for z in ZS]


def sad_kick(phi):
    src = '''MOMENTUM = 3 GEV;
CAVI CA = (VOLT=1e6 FREQ=500e6 PHI=%r);
MARK ST = ();
LINE LA = (ST CA);
FFS;
NORAD; RFSW;
USE LA;
b = {1, {{0,0,0},{0,0,0},{0,0,0},{0,0,0},{0,1e-3,-1e-3},{0,0,0},{1,1,1}}};
r = TrackParticles[b, 1, 1, 1];
$FORM = "18.12";
Print["TAG ", r[[2, 6]]];
''' % phi
    out = io.StringIO()
    run_sad_string(src, out=out)
    tag = [l for l in out.getvalue().splitlines() if l.startswith('TAG')][0]
    return [float(t.replace('E', 'e')) for t in re.findall(r'[-+]?\d*\.\d+(?:[eE][-+]?\d+)?', tag)]


def written(tmp_path, phi, fmt, ext, cav_L=0.0):
    f = str(tmp_path / ('rf_%s%s' % (fmt, ext)))
    warns = L.write_data(line(phi, cav_L), f, fmt)
    return f, ('' if ext == '.mat' else open(f, encoding='utf-8').read()), warns          # .mat はバイナリ


def test_sad_cavi_kick_is_sin_kz_minus_phi():
    """SAD の側の規約。pysad の追跡が式と gs の値に合う"""
    assert sad_kick(0.1) == pytest.approx(GS_PHI01, rel=1e-10)
    for phi in (0.0, 0.1, -0.3):
        assert sad_kick(phi) == pytest.approx(formula(phi), rel=1e-6, abs=1e-14)


@pytest.mark.parametrize('phi', [0.0, 0.1, -0.3])
def test_written_phase_follows_each_code_convention(tmp_path, phi):
    _, s, _ = written(tmp_path, phi, 'madx', '.madx')
    assert float(re.search(r'lag=([-+0-9.eE]+)', s).group(1)) == pytest.approx(0.5 + phi / (2 * math.pi), abs=1e-14)
    _, s, _ = written(tmp_path, phi, 'elegant', '.lte')
    assert float(re.search(r'PHASE=([-+0-9.eE]+)', s).group(1)) == pytest.approx(180.0 + math.degrees(phi), abs=1e-11)
    _, s, _ = written(tmp_path, phi, 'ocelot', '.py', cav_L=0.5)
    assert float(re.search(r'phi=([-+0-9.eE]+)', s).group(1)) == pytest.approx(90.0 + math.degrees(phi), abs=1e-11)
    f, s, _ = written(tmp_path, phi, 'at', '.json')
    cav = [e for e in _walk(json.loads(s)) if isinstance(e, dict) and e.get('Class') == 'RFCavity'][0]
    assert float(cav.get('TimeLag', 0.0)) == pytest.approx(-(phi / (2 * math.pi)) * C_LIGHT / FREQ, abs=1e-15)


def _walk(o):
    if isinstance(o, dict):
        yield o
        for v in o.values():
            yield from _walk(v)
    elif isinstance(o, list):
        for v in o:
            yield from _walk(v)


@pytest.mark.parametrize('fmt,ext', [('madx', '.madx'), ('elegant', '.lte'), ('ocelot', '.py'), ('at', '.json'), ('at', '.m'), ('at', '.mat')])
@pytest.mark.parametrize('phi', [0.1, -0.3])
def test_phase_roundtrip(tmp_path, fmt, ext, phi):
    f, _, _ = written(tmp_path, phi, fmt, ext, cav_L=0.5 if fmt == 'ocelot' else 0.0)
    back = L.read_data(f, fmt)
    assert [e.p['phi'] for e in back.elements if e.kind == 'cavity'] == pytest.approx([phi], abs=1e-12)


def test_crest_phase_of_each_code_reads_as_minus_half_pi(tmp_path):
    """どのコードでも「山に乗って V だけ加速する位相」は、SAD の φ = −π/2 (Δδ = +V/(p0 c)) になる"""
    assert formula(-math.pi / 2)[0] == pytest.approx(VOLT / P0)
    texts = {
        ('madx', '.madx'): 'beam, particle=electron, pc=3.0;\nrf: rfcavity, l=0, volt=1, freq=500, lag=0.25;\nring: line=(rf);\n',
        ('elegant', '.lte'): 'RF: RFCA, L=0, VOLT=1e6, FREQ=500e6, PHASE=90\nRING: LINE=(RF)\n',
        ('ocelot', '.py'): "from ocelot import *\nrf = Cavity(l=0.5, v=0.001, phi=0.0, freq=500e6, eid='RF')\nring = (rf,)\nlat = MagneticLattice(ring)\n",
    }
    for (fmt, ext), text in texts.items():
        f = tmp_path / ('crest' + ext)
        f.write_text(text, encoding='utf-8')
        back = L.read_data(str(f), fmt)
        assert [e.p['phi'] for e in back.elements if e.kind == 'cavity'] == pytest.approx([-math.pi / 2], abs=1e-12), fmt


def test_ocelot_writer_warns_at_the_zero_gain_phase(tmp_path):
    """SAD の φ = 0 は Ocelot の phi = 90°。Ocelot 24.12 の track はこの位相で NaN を返すので、警告を出す"""
    _, s, warns = written(tmp_path, 0.0, 'ocelot', '.py', cav_L=0.5)
    assert 'phi=90' in s and any('NaN' in w for w in warns)
    _, s, warns = written(tmp_path, 0.1, 'ocelot', '.py', cav_L=0.5)
    assert not any('NaN' in w for w in warns)


# ---- 外部のコードで、書き出したファイルの空洞のキックを確かめる ----

def _madx_exe():
    p = os.environ.get('PYSAD_MADX') or r'D:\work\madx\5.09.01\madx-win64-gnu.exe'
    return p if os.path.isfile(p) else None


def _pyat_python():
    p = os.environ.get('PYSAD_PYAT_PYTHON') or r'C:\Users\coding\venvs\collective312\Scripts\python.exe'
    return p if os.path.isfile(p) else None


@pytest.mark.skipif(_madx_exe() is None, reason='MAD-X の実行ファイルがない (PYSAD_MADX)')
@pytest.mark.parametrize('phi', [0.0, 0.1, -0.3])
def test_written_madx_cavity_gives_the_sad_kick(tmp_path, phi):
    f, s, _ = written(tmp_path, phi, 'madx', '.madx')
    out = str(tmp_path / 'trackone.txt').replace('\\', '/')
    s += ('\nuse, period=rfline;\ntrack, onepass=true, dump=false, onetable=true;\n'
          + ''.join('start, x=0, px=0, y=0, py=0, t=%r, pt=0;\n' % z for z in ZS)
          + 'run, turns=1;\nendtrack;\nwrite, table=trackone, file="%s";\nstop;\n' % out)
    r = subprocess.run([_madx_exe()], input=s, capture_output=True, text=True, timeout=300, cwd=str(tmp_path))
    assert os.path.isfile(out), r.stdout[-2000:]
    rows = [l.split() for l in open(out) if l.strip() and l[0] not in '@*$#']
    pt = [float(c[7]) for c in rows if int(float(c[1])) == 1]
    assert len(pt) == 3
    assert pt == pytest.approx(sad_kick(phi), rel=1e-5, abs=1e-12)


@pytest.mark.skipif(_pyat_python() is None, reason='pyAT の入った python がない (PYSAD_PYAT_PYTHON)')
@pytest.mark.parametrize('phi', [0.0, 0.1, -0.3])
def test_written_at_cavity_gives_the_sad_kick(tmp_path, phi):
    f, _, _ = written(tmp_path, phi, 'at', '.json')
    code = ('import sys, json, warnings; warnings.filterwarnings("ignore"); import at, numpy as np\n'
            'ring = at.load_lattice(sys.argv[1])\n'
            'cav = [e for e in ring if isinstance(e, at.RFCavity)]\n'
            'out = []\n'
            'for z in (0.0, 1e-3, -1e-3):\n'
            '    r = np.asfortranarray(np.zeros((6, 1))); r[5, 0] = -z\n'            # AT の ct は遅れが正
            '    at.lattice_pass(cav, r, energy=ring.energy)\n'
            '    out.append(float(r[4, 0]))\n'
            'print(json.dumps(out))\n')
    r = subprocess.run([_pyat_python(), '-c', code, f], capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stderr[-2000:]
    dd = json.loads(r.stdout.strip().split('\n')[-1])
    assert dd == pytest.approx(sad_kick(phi), rel=1e-5, abs=1e-12)


@pytest.mark.parametrize('phi', [0.1, -0.3])
def test_written_ocelot_cavity_gives_the_sad_kick(tmp_path, phi):
    """Ocelot (入っているときだけ)。φ = 0 (phi = 90°) は、Ocelot 24.12 の track が NaN を返すので比べない"""
    pytest.importorskip('ocelot')
    import numpy as np
    from ocelot import Cavity, MagneticLattice, Navigator, ParticleArray, track
    _, s, _ = written(tmp_path, phi, 'ocelot', '.py', cav_L=0.5)
    m = re.search(r'Cavity\(l=([-+0-9.eE]+), v=([-+0-9.eE]+), phi=([-+0-9.eE]+), freq=([-+0-9.eE]+)', s)
    cav = Cavity(l=float(m.group(1)), v=float(m.group(2)), phi=float(m.group(3)), freq=float(m.group(4)), eid='RF')
    lat = MagneticLattice([cav])
    pa = ParticleArray(n=3)
    pa.E = P0 * 1e-9
    pa.rparticles[:] = 0.0
    pa.rparticles[4, :] = ZS
    pa.q_array[:] = 1e-12
    pa.s = 0.0
    e0 = pa.E
    track(lat, pa, Navigator(lat), print_progress=False)
    dd = ((pa.E - e0) + np.asarray(pa.rparticles[5, :]) * pa.E) / e0          # 基準のエネルギーの変化 + 粒子の p
    assert list(dd) == pytest.approx(sad_kick(phi), rel=1e-4, abs=1e-10)
