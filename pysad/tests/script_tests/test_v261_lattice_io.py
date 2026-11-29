# -*- coding: utf-8 -*-
"""ラティスの読み書き (MAD-X・elegant・Ocelot・AT・SAD): pysad.latticeio、台本の ImportLattice[]・ExportLattice[]、コマンド pysad-convert。docs/37_lattice_io.md。
リング: FODO (3 GeV、105.6 m)、ASTRID2 (0.58 GeV、45.7 m。30° の複合機能磁石)。
外部のコードとの比較 (MAD-X 5.09.01・pyAT) は、環境変数 PYSAD_MADX (実行ファイル)・PYSAD_PYAT_PYTHON (pyAT の入った python) か、既定の場所にあるときだけ走る。"""
import io
import math
import os
import subprocess
import textwrap

import pytest

from pysad import compat
from pysad import latticeio as L
from pysad.lio_model import Elem, LatticeData, find_period, from_pysad, to_pysad
from pysad.parser import load_sad_file, load_sad_string

HERE = os.path.dirname(os.path.abspath(__file__))
EX = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'example'))
FODO = os.path.join(EX, '00_lattice', 'FODO_ring.sad')
ASTRID = os.path.join(EX, 'astrid', 'lattice', 'ASTRID2_v01_01.sad')
FORMATS = [('madx', '.madx'), ('elegant', '.lte'), ('ocelot', '.py'), ('at', '.json'), ('at', '.m'), ('at', '.mat')]


def tune(lat):
    r = lat.twiss_table()
    return float(r[-1].mux) / 2 / math.pi, float(r[-1].muy) / 2 / math.pi


def all_kinds(single_mult=False, cav_L=0.0):
    """single_mult: 1 次数だけの MULT (elegant は次数ごとに 1 要素)。cav_L: RF の長さ (Ocelot は L=0 の RF を扱えず、マーカーにする)"""
    return LatticeData(name='allkinds', momentum_eV=3e9, kdef='lin', elements=[
        Elem('marker', 'ORIGIN'),
        Elem('drift', 'D1', 1.5),
        Elem('quad', 'QF', 0.3, {'k1': 2.25}),
        Elem('bend', 'B', 1.2, {'angle': 0.2618, 'k1': -0.4, 'k2': 0.0123, 'e1': 0.03, 'e2': 0.02, 'hgap': 0.015, 'fint': 0.45}),
        Elem('sext', 'SF', 0.2, {'k2': 31.5}),
        Elem('oct', 'OC', 0.1, {'k3': 700.0}),
        Elem('mult', 'MU', 0.0, {'knl': [0.0, 0.0, 0.05] if single_mult else [0.0, 0.1, 0.05, 0.02], 'ksl': [0.0, 0.0, 0.0, 0.0]}),
        Elem('monitor', 'BPM', 0.0),
        Elem('cavity', 'RF', cav_L, {'volt': 2.0e6, 'freq': 5.0e8, 'phi': 0.0, 'harm': 0}),
        Elem('drift', 'D2', 0.75),
    ])


def same(a: LatticeData, b: LatticeData, rf=True):
    assert len(a.elements) == len(b.elements)
    for x, y in zip(a.elements, b.elements):
        assert x.kind == y.kind, (x.name, x.kind, y.kind)
        assert x.L == pytest.approx(y.L, abs=1e-12)
        for k, v in x.p.items():
            w = y.p.get(k)
            if k == 'harm' or not v and not w:
                continue
            if k == 'fint' and not x.p.get('hgap'):
                continue
            if isinstance(v, list):
                n = max(len(v), len(w or []))
                pv, pw = list(v) + [0.0] * (n - len(v)), list(w or []) + [0.0] * (n - len(w or []))          # 全部 0 の成分は書かない
                assert pw == pytest.approx(pv, abs=1e-9), (x.name, k)
            else:
                assert w == pytest.approx(v, rel=1e-9, abs=1e-12), (x.name, k, v, w)


# ---- 形式の判定と中立の表現 -----------------------------------------------------------------------------------------------
def test_detect_format_from_extension_and_name():
    assert L.detect_format('a.madx') == 'madx' and L.detect_format('a.SEQ') == 'madx' and L.detect_format('a.lte') == 'elegant'
    assert L.detect_format('a.py') == 'ocelot' and L.detect_format('a.m') == 'at' and L.detect_format('a.mat') == 'at' and L.detect_format('a.sad') == 'sad'
    assert L.detect_format('a.txt', 'MAD-X') == 'madx' and L.detect_format('a.txt', 'pyAT') == 'at'
    with pytest.raises(L.LatticeIOError):
        L.detect_format('a.txt')
    with pytest.raises(L.LatticeIOError):
        L.normalize_format('xyz')


def test_find_period_allows_unrepeated_edges():
    e = [Elem('marker', 'O'), Elem('marker', 'RF')] + [Elem('drift', 'A', 1.0), Elem('quad', 'Q', 0.3, {'k1': 1.0})] * 6 + [Elem('marker', 'E')]
    assert find_period(e) == (2, 2, 6, 1)
    assert find_period([Elem('drift', 'A', 1.0), Elem('drift', 'B', 1.0)]) is None


@pytest.mark.parametrize('fmt,ext', FORMATS)
def test_all_element_kinds_roundtrip(tmp_path, fmt, ext):
    d = all_kinds(single_mult=(fmt == 'elegant'), cav_L=0.5 if fmt == 'ocelot' else 0.0)
    f = str(tmp_path / ('ring' + ext))
    L.write_data(d, f, fmt)
    back = L.read_data(f, fmt)
    same(d, back)
    if fmt != 'elegant':
        assert back.momentum_eV == pytest.approx(3e9, rel=1e-9)


def test_written_files_are_ascii_only(tmp_path):
    d = all_kinds()
    d.name = '日本語のラティス'
    d.warnings.append('警告')
    for fmt, ext in (('madx', '.madx'), ('elegant', '.lte'), ('ocelot', '.py'), ('at', '.m'), ('at', '.json'), ('sad', '.sad')):
        f = str(tmp_path / ('x' + ext))
        L.write_data(d, f, fmt)
        raw = open(f, 'rb').read()
        raw.decode('ascii')


# ---- pysad のラティスを書いて読み直す (光学が変わらない) -------------------------------------------------------------------------
@pytest.mark.parametrize('path,p0', [(FODO, 3e9), (ASTRID, 0.58e9)])
def test_sad_lattice_roundtrip_keeps_optics(tmp_path, path, p0):
    lat = load_sad_file(path).build_lattice('RING')
    nu0 = tune(lat)
    xi0 = lat.chromaticity()
    for fmt, ext in FORMATS + [('sad', '.sad')]:
        f = str(tmp_path / ('ring' + ext))
        L.export_lattice(lat, f, format=fmt, momentum_eV=p0, name='RING')
        lat2 = L.import_lattice(f, format=fmt, line='RING') if fmt in ('madx', 'elegant', 'sad') else L.import_lattice(f, format=fmt)
        nu = tune(lat2)
        assert nu[0] == pytest.approx(nu0[0], abs=1e-8) and nu[1] == pytest.approx(nu0[1], abs=1e-8), (fmt, ext)
        xi = lat2.chromaticity()
        assert xi[0] == pytest.approx(xi0[0], abs=1e-6) and xi[1] == pytest.approx(xi0[1], abs=1e-6), (fmt, ext)
        if fmt not in ('elegant',):
            assert lat2.momentum_eV == pytest.approx(p0, rel=1e-6)


def test_log_bend_gets_k2_equal_to_minus_h_k1(tmp_path):
    lat = load_sad_file(ASTRID).build_lattice('RING')
    d = from_pysad(lat, momentum_eV=0.58e9, kdef='log')
    bends = [e for e in d.elements if e.kind == 'bend' and e.p.get('k1')]
    assert bends
    for e in bends:
        h = e.p['angle'] / e.L
        assert e.p['k2'] == pytest.approx(-h * e.p['k1'], rel=1e-12)
    d2 = from_pysad(lat, momentum_eV=0.58e9, kdef='lin')
    assert all(not e.p.get('k2') for e in d2.elements if e.kind == 'bend')
    lat2 = to_pysad(d)
    assert lat2.bend_k1_def == 'log'            # k2 = -h K1 の BEND は、pysad では 'log' の K1 に戻る
    assert not any('六極成分' in w for w in lat2.io_warnings)


def test_imported_lattice_reexport_keeps_chromaticity(tmp_path):
    """読み込んだ格子を、もう一度書いても、本体の k2 = -h K1 が落ちない (bend_k1_def が 'log' になる)。"""
    lat = load_sad_file(ASTRID).build_lattice('RING')
    xi0 = lat.chromaticity()
    lat1 = to_pysad(from_pysad(lat, momentum_eV=0.58e9, kdef='log'))
    f = str(tmp_path / 'again.madx')
    L.export_lattice(lat1, f, format='madx', momentum_eV=0.58e9, name='ring')
    lat2 = L.import_lattice(f, line='ring')
    xi = lat2.chromaticity()
    assert lat2.bend_k1_def == 'log'
    assert xi[0] == pytest.approx(xi0[0], abs=1e-6) and xi[1] == pytest.approx(xi0[1], abs=1e-6)
    d = L.read_data(f, 'madx', line='ring')
    assert any(e.p.get('k2') for e in d.elements if e.kind == 'bend')       # k2 = -h K1 が書かれている


def test_external_lin_bend_warns_and_sad_writer_warns(tmp_path):
    d = LatticeData(name='r', momentum_eV=3e9, elements=[Elem('bend', 'B', 1.0, {'angle': 0.1, 'k1': 0.5, 'k2': 0.0, 'e1': 0.0, 'e2': 0.0})])
    from pysad.lio_sad import write_sad
    write_sad(d, str(tmp_path / 'x.sad'))
    assert any("'lin'" in w for w in d.warnings)
    f = str(tmp_path / 'x.madx')
    L.write_data(d, f, 'madx')
    lat = L.import_lattice(f)
    assert any('set_bend_k1_def' in w for w in lat.io_warnings)


# ---- SAD 形式 ---------------------------------------------------------------------------------------------------------------
def test_sad_writer_uses_sad_conventions(tmp_path):
    lat = load_sad_file(ASTRID).build_lattice('RING')
    f = str(tmp_path / 'a.sad')
    L.export_lattice(lat, f, format='sad', momentum_eV=0.58e9, name='RING')
    text = open(f).read()
    assert 'MOMENTUM = 580000000;' in text and 'LINE RING' in text
    back = load_sad_file(f).build_lattice('RING')
    assert tune(back) == pytest.approx(tune(lat), abs=1e-9)


# ---- MAD-X の読み込み -----------------------------------------------------------------------------------------------------
MADX_FEATURES = textwrap.dedent('''
    ! comment
    /* block
       comment */
    beam, particle=electron, energy=3.0;
    kq := 0.9;                       // deferred
    lq = 0.3;
    ang = 2*pi/12;
    d1: drift, l=1.0;
    qf: quadrupole, l=lq, k1=kq;
    qd: qf, k1=-kq;                  // inheritance
    b: rbend, l=1.2, angle=ang, e1=0.01;
    s: sextupole, l=0.2, k2=5;
    m: multipole, knl={0, 0, 0.3};
    cell: line=(qf, d1, b, d1, qd, d1);
    half: line=(2*d1, -cell);
    ring: line=(4*cell, half, m, s);
    use, sequence=ring;
    twiss;
    ''')


def test_madx_reader_features():
    from pysad.lio_madx import read_madx
    d = read_madx(MADX_FEATURES, is_text=True)
    assert d.momentum_eV == pytest.approx(math.sqrt(3e9 ** 2 - 0.51099895e6 ** 2), rel=1e-9)
    kinds = [e.kind for e in d.elements]
    assert kinds[:6] == ['quad', 'drift', 'bend', 'drift', 'quad', 'drift']
    q = {e.name: e for e in d.elements if e.kind == 'quad'}
    assert q['qf'].p['k1'] == pytest.approx(0.9) and q['qd'].p['k1'] == pytest.approx(-0.9) and q['qf'].L == pytest.approx(0.3)
    b = [e for e in d.elements if e.kind == 'bend'][0]
    ang = 2 * math.pi / 12
    assert b.p['angle'] == pytest.approx(ang)
    assert b.L == pytest.approx(1.2 * (ang / 2) / math.sin(ang / 2))                 # rbend: 直線の長さ → 弧の長さ
    assert b.p['e1'] == pytest.approx(0.01 + ang / 2) and b.p['e2'] == pytest.approx(ang / 2)
    assert len(d.elements) == 4 * 6 + (2 + 6) + 1 + 1                                # 4*cell + (2*d1, -cell) + m + s
    rev = d.elements[24 + 2:24 + 8]
    assert [e.name for e in rev] == ['d1', 'qd', 'd1', 'b', 'd1', 'qf']              # -cell は逆順
    assert d.elements[-2].kind == 'mult' and d.elements[-2].p['knl'][2] == pytest.approx(0.3)


def test_madx_sequence_with_at_from_and_refer():
    from pysad.lio_madx import read_madx
    t = textwrap.dedent('''
        q1: quadrupole, l=0.4, k1=1;
        seq: sequence, l=10, refer=centre;
        q1a: q1, at=1;
        q1b: q1, at=5.0;
        d: drift, l=1, at=2, from=q1a;
        endsequence;
        ''')
    d = read_madx(t, line='seq', is_text=True)
    assert [e.kind for e in d.elements] == ['drift', 'quad', 'drift', 'drift', 'drift', 'quad', 'drift']
    assert d.length == pytest.approx(10.0)
    assert d.elements[0].L == pytest.approx(0.8)                                     # 0 から q1a の入口 (1 − 0.2) まで


MAD8_DECK = textwrap.dedent('''
    LQ25: CONSTANT = 0.25
    KQ = 1.1
    QF : QUADRUPO, L=LQ25, K1=KQ
    DR : DRIFT, L=1.0
    BB : RBEND, L=1.0, ANGLE = 0.1, &
         K1 = 0.0
    CELL: LINE=(QF, DR, BB, DR)
    RING: LINE=(3*CELL)
    USE RING
    TWISS
    ''')


def test_madx_reader_mad8_style_deck():
    from pysad.lio_madx import read_madx
    d = read_madx(MAD8_DECK, is_text=True)
    assert d.name == 'ring' and len(d.elements) == 12
    assert d.elements[0].kind == 'quad' and d.elements[0].p['k1'] == pytest.approx(1.1) and d.elements[0].L == pytest.approx(0.25)


def test_madx_call_and_missing_line(tmp_path):
    from pysad.lio_madx import MadxError, read_madx
    (tmp_path / 'els.madx').write_text('a: drift, l=2;\nr: line=(a, a);\n')
    top = tmp_path / 'top.madx'
    top.write_text('call, file="els.madx";\nuse, sequence=r;\n')
    assert L.read_data(str(top), 'madx').length == pytest.approx(4.0)
    with pytest.raises(MadxError):
        read_madx('a: drift, l=1;\n', is_text=True)
    with pytest.raises(MadxError):
        read_madx('r: line=(zz);\n', is_text=True)


def test_madx_expression_evaluator_is_safe():
    from pysad.lio_madx import MadxError, read_madx
    with pytest.raises(MadxError):
        read_madx('a: drift, l=__import__("os").getcwd();\nr: line=(a);\n', is_text=True)


# ---- elegant の読み込み -------------------------------------------------------------------------------------------------
def test_elegant_reader_features():
    from pysad.lio_elegant import read_elegant
    t = textwrap.dedent('''
        ! comment
        D1: DRIF, L=1.5
        Q1: KQUAD, L=0.3, K1=1.2, N_KICKS=8
        B1: CSBEND, L=1.0, ANGLE=0.1, E1=0.01, E2=0.01, K1=-0.3, K2=0.2, &
            HGAP=0.02, FINT=0.4
        S1: KSEXT, L=0.2, K2=10
        M1: MARK
        W1: WATCH, FILENAME="x.w"
        K1_: KICKER, L=0.1
        C1: LINE=(Q1, D1, B1, D1)
        R: LINE=(2*C1, -C1, M1, S1, W1, K1_)
        ''')
    d = read_elegant(t, is_text=True)
    assert [e.kind for e in d.elements[:4]] == ['quad', 'drift', 'bend', 'drift'] and len(d.elements) == 4 * 3 + 4
    b = d.elements[2]
    assert b.p['k1'] == pytest.approx(-0.3) and b.p['k2'] == pytest.approx(0.2) and b.p['hgap'] == pytest.approx(0.02) and b.p['fint'] == pytest.approx(0.4)
    assert d.elements[-1].kind == 'drift' and any('KICKER' in w for w in d.warnings)


# ---- Ocelot の読み込みは実行しない ----------------------------------------------------------------------------------------
def test_ocelot_reader_does_not_execute_code(tmp_path):
    from pysad.lio_ocelot import read_ocelot
    marker = tmp_path / 'hacked.txt'
    src = textwrap.dedent('''
        import os
        from ocelot import *
        os.system("echo hacked > %s")
        open(r"%s", "w").write("x")
        E_TOT = 3.0
        d = Drift(l=1.0, eid='D')
        q = Quadrupole(l=0.3, k1=1.5, eid='Q')
        cell = (q, d, q, d)
        ring = 3 * cell
        lat = MagneticLattice(ring)
        ''' % (str(marker).replace('\\', '/'), str(marker)))
    d = read_ocelot(src, is_text=True)
    assert not marker.exists()
    assert len(d.elements) == 12 and d.elements[0].p['k1'] == pytest.approx(1.5)
    assert d.energy_eV() == pytest.approx(3e9, rel=1e-9)
    assert any('許可していない' in w for w in d.warnings)


# ---- AT の読み込み (pyAT の .m と JSON の書き方) ---------------------------------------------------------------------------
PYAT_M = textwrap.dedent('''
    function ring = ref_all()
    ring = {...
        atringparam('T', 3000000000.0, 1, 'Particle', struct('name', 'relativistic', 'rest_energy', 0.0, 'charge', -1.0), 'beam_current', 0.0);...
            atdrift('D', 0.5);...
       atquadrupole('Q', 0.3, 2.0);...
            atsbend('B', 1.2, 0.26, -1.0, 'EntranceAngle', 0.03, 'ExitAngle', 0.02, 'FringeInt1', 0.5, 'FringeInt2', 0.5, 'FullGap', 0.04, 'MaxOrder', 2, 'PolynomA', [0. 0. 0.], 'PolynomB', [0.  -1.   3.5]);...
        atsextupole('S', 0.2, 6.0);...
         atoctupole('O', 0.1, [0. 0. 0. 0.], [0.  0.  0. 16.]);...
    atthinmultipole('M', [0.01 0.   0.  ], [0.   0.5  0.25]);...
         atrfcavity('RF', 0.0, 2000000.0, 500000000.0, 100, 3000000000.0);...
           atmarker('MK');...
          atmonitor('BPM');...
    };
    end
    ''')


def test_at_m_reader_on_pyat_style_text(tmp_path):
    f = tmp_path / 'ref_all.m'
    f.write_text(PYAT_M)
    d = L.read_data(str(f), 'at')
    assert [e.kind for e in d.elements] == ['drift', 'quad', 'bend', 'sext', 'oct', 'mult', 'cavity', 'marker', 'monitor']
    b = d.elements[2]
    assert b.p['angle'] == pytest.approx(0.26) and b.p['k1'] == pytest.approx(-1.0) and b.p['k2'] == pytest.approx(7.0) and b.p['hgap'] == pytest.approx(0.02)
    assert d.elements[3].p['k2'] == pytest.approx(12.0) and d.elements[4].p['k3'] == pytest.approx(96.0)
    assert d.elements[5].p['knl'][2] == pytest.approx(0.5) and d.elements[5].p['ksl'][0] == pytest.approx(0.01)
    assert d.momentum_eV == pytest.approx(math.sqrt(3e9 ** 2 - 0.51099895e6 ** 2), rel=1e-9)


def test_at_m_writer_matches_matlab_at_2_6_function_set(tmp_path):
    d = all_kinds()
    f = str(tmp_path / 'r.m')
    L.write_data(d, f, 'at', steps=20)
    txt = open(f).read()
    assert 'atoctupole' not in txt and "atmultipole('OC'" in txt                       # Matlab 版 AT 2.6 には atoctupole がない
    assert "'NumIntSteps', 20" in txt and txt.startswith('function ring = r()')


# ---- 台本・コマンド ------------------------------------------------------------------------------------------------------------
def test_ffs_import_export_lattice(tmp_path):
    from pysad import ffscmd
    lat = load_sad_file(FODO).build_lattice('RING')
    deck = str(tmp_path / 'ring.madx').replace('\\', '/')
    out = str(tmp_path / 'out.lte').replace('\\', '/')
    L.export_lattice(lat, deck, format='madx', momentum_eV=3e9, name='ring')
    src = '''FFS;
ImportLattice["%s", Format->"MADX", Line->"ring", Name->"RING", Use->True];
CELL; CALC;
Print["NX=", Twiss["NX","$$$"]/2/Pi, " MOM=", MOMENTUM];
n = ExportLattice["%s"];
Print["N=", n];
''' % (deck, out)
    buf = io.StringIO()
    ffscmd.run_sad_string(src, out=buf, cwd=str(tmp_path))
    o = buf.getvalue()
    nx = float(o.split('NX=')[1].split()[0])
    assert nx == pytest.approx(tune(lat)[0], abs=1e-8)
    assert 'MOM=3' in o and os.path.exists(out) and 'N=242' in o


def test_cli_convert(tmp_path, capsys):
    from pysad import cli
    lat = load_sad_file(FODO).build_lattice('RING')
    a = str(tmp_path / 'a.madx')
    L.export_lattice(lat, a, format='madx', momentum_eV=3e9, name='ring')
    b = str(tmp_path / 'b.json')
    assert cli.convert_main([a, b]) == 0 and os.path.exists(b)
    assert cli.convert_main([str(tmp_path / 'none.madx'), b]) == 1
    assert 'convert' in cli.COMMANDS
    d = L.read_data(b, 'at')
    assert len(d.elements) == 242 and d.momentum_eV == pytest.approx(3e9, rel=1e-6)


def test_lattice_export_method_and_package_functions(tmp_path):
    import pysad
    lat = load_sad_file(FODO).build_lattice('RING')
    w = lat.export(str(tmp_path / 'x.lte'), momentum_eV=3e9)
    assert isinstance(w, list)
    lat2 = pysad.import_lattice(str(tmp_path / 'x.lte'))
    assert len(lat2.elements) == 242 and tune(lat2)[0] == pytest.approx(tune(lat)[0], abs=1e-9)
    pysad.convert_lattice(str(tmp_path / 'x.lte'), str(tmp_path / 'y.m'))
    assert os.path.exists(str(tmp_path / 'y.m'))


# ---- 外部のコードとの比較 (無い環境では skip) ------------------------------------------------------------------------------
def _madx_exe():
    p = os.environ.get('PYSAD_MADX') or r'D:\work\madx\5.09.01\madx-win64-gnu.exe'
    return p if os.path.exists(p) else None


def _pyat_python():
    p = os.environ.get('PYSAD_PYAT_PYTHON') or r'C:\Users\coding\venvs\collective312\Scripts\python.exe'
    return p if os.path.exists(p) else None


@pytest.mark.skipif(_madx_exe() is None, reason='MAD-X の実行ファイルがない (PYSAD_MADX)')
def test_written_madx_deck_matches_madx_tunes_and_ptc_chromaticity(tmp_path, v2_mode):
    import re
    lat = load_sad_file(ASTRID).build_lattice('RING')
    f = str(tmp_path / 'ring.madx')
    L.export_lattice(lat, f, format='madx', momentum_eV=0.58e9, name='ring')
    deck = open(f, encoding='utf-8').read() + textwrap.dedent('''
        use, sequence=ring;
        twiss;
        value, table(summ,q1), table(summ,q2);
        ptc_create_universe;
        ptc_create_layout, model=2, method=6, nst=20, exact=true;
        ptc_twiss, closed_orbit, icase=5, no=2, table=ptc_twiss;
        value, table(ptc_twiss_summary,dq1), table(ptc_twiss_summary,dq2);
        stop;
        ''')
    (tmp_path / 'run.madx').write_text(deck, encoding='utf-8')
    r = subprocess.run([_madx_exe()], stdin=open(str(tmp_path / 'run.madx'), encoding='utf-8'), capture_output=True, text=True, cwd=str(tmp_path), timeout=300)

    def g(tab, n):
        return float(re.search(r'table\(\s*%s\s+%s\s*\)\s*=\s*([-+0-9.eE]+)' % (tab, n), r.stdout).group(1))
    nu = tune(lat)
    assert g('summ', 'q1') == pytest.approx(nu[0], abs=1e-8) and g('summ', 'q2') == pytest.approx(nu[1], abs=1e-8)
    xi = lat.chromaticity()
    assert g('ptc_twiss_summary', 'dq1') == pytest.approx(xi[0], abs=2e-5) and g('ptc_twiss_summary', 'dq2') == pytest.approx(xi[1], abs=2e-5)


@pytest.mark.skipif(_pyat_python() is None, reason='pyAT の入った python がない (PYSAD_PYAT_PYTHON)')
def test_written_at_json_matches_pyat_tunes(tmp_path):
    import json
    lat = load_sad_file(ASTRID).build_lattice('RING')
    nu = tune(lat)
    code = ('import sys, json, warnings; warnings.filterwarnings("ignore"); import at\n'
            'r = at.load_lattice(sys.argv[1]).disable_6d(copy=True)\nprint(json.dumps([float(x) for x in r.get_tune()]))\n')
    for ext in ('.json', '.m', '.mat'):
        f = str(tmp_path / ('ring' + ext))
        L.export_lattice(lat, f, format='at', momentum_eV=0.58e9, name='ring', steps=100)
        r = subprocess.run([_pyat_python(), '-c', code, f], capture_output=True, text=True, timeout=600)
        t = json.loads(r.stdout.strip().split('\n')[-1])
        assert t[0] + int(nu[0]) == pytest.approx(nu[0], abs=1e-6) and t[1] + int(nu[1]) == pytest.approx(nu[1], abs=1e-6), ext
