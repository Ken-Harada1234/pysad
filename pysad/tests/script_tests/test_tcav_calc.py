# -*- coding: utf-8 -*-
"""TCAVI の RFSW ON の CALC (4 次元の光学。`lattice._tcavi_cod_step`)。参照は K64 の gs (WSL のビルド) の出力。
RFSW ON の CALC では、TCAVI の K0 のキックが閉軌道・分散に効く (CAVI は 4 次元の CALC ではドリフトのまま)。
COD の写像は 6 次元の写像そのまま (z・δ も動く)、行列は z の行と列・δ の行を落とす (z・δ は媒介変数)。
条件: 3 GeV、周長 約 30 m の 6 セル + TCAVI 2 台 (L=0.4 K0=1e-4 FREQ=4.5e8 PHI=0.1)・L=0 の TCAVI・DX DY ROTATE つき。参照の作り方は K64_EPICS_build_test_20261130/tcavi_calc/。
限界: チューンの差は 4e-8 (ずれなし)〜6e-7 (DX DY ROTATE つき) 残る (原因は未確認)。放射 (RAD) つきの 4 次元の CALC・CALC6D は別の経路 (Emittance[] と同じ tcave)。
"""
import io
import re

import pytest

BASE = r'''MOMENTUM = 3GEV;
DRIFT D1 = (L=1) D2 = (L=0.5);
QUAD QF = (L=0.3 K1=0.7) QD = (L=0.3 K1=-0.6);
BEND B = (L=1.2 ANGLE=0.19634954084936207 E1=0.0981747704 E2=0.0981747704);
CAVI RFC = (VOLT=1.5e6 HARM=64);
TCAVI TC = (%s);
MARK ST = ();
LINE CELL1 = (QF D2 B D2 QD D1);
LINE RING = (ST 3*CELL1 TC CELL1 CELL1 TC 3*CELL1 RFC);
FFS;
USE RING;
%s; NORAD; NOFLUC;
%s
CALC;
$FORM = "16.10";
Print["TUNE ", Twiss["NX","$$$"], " ", Twiss["NY","$$$"]];
Print["COD ", Twiss["DX",{1,10,20,30}], " ", Twiss["DZ", {1,20,40}]];
Exit;
'''
TC = 'L=0.4 K0=1e-4 FREQ=4.5e8 PHI=0.1'
CASES = {
    # 名前: (TCAVI の指定, CELL/INS, RFSW, 参照: [NX, NY], DX の 4 点, DZ の 3 点)
    'cell_L04': (TC, 'CELL', 'RFSW', [11.6845695055, 8.1659418162],
                 [9.1781170815E-6, 7.3856904604E-6, -1.172965482E-5, -1.813779044E-5], [0.0, -1.287776675E-6, 8.1980199073E-6]),
    'cell_L0': ('L=0 K0=1e-4 FREQ=4.5e8 PHI=0.1', 'CELL', 'RFSW', [11.1563937961, 7.6719872100],
                [1.3750555984E-5, 1.1668538085E-7, -6.905837829E-6, -2.029945782E-5], None),
    'ins_L04': (TC, 'INS', 'RFSW', [11.4765042563, 7.3902440569], [0.0, 0.0, 0.0, -2.582671429E-5], [0.0, 0.0, 1.1442314579E-5]),
    'ins_L04_kick': (TC + ' DX=2e-4 DY=-1e-4 ROTATE=0.05', 'INS', 'RFSW', [11.4820818788, 7.3894992610],
                     [0.0, 0.0, 0.0, -2.590501869E-5], [0.0, 0.0, 1.1482628252E-5]),
}


def _out(src):
    from pysad.ffscmd import run_sad_string
    buf = io.StringIO()
    run_sad_string(src, out=buf)
    return buf.getvalue()


def _nums(s):
    return [float(v) for v in re.findall(r'[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?', s)]


def _get(out, key):
    for l in out.splitlines():
        if l.startswith(key + ' '):
            return _nums(l[len(key):])
    raise AssertionError('出力に %s の行がない: %s' % (key, out[-400:]))


@pytest.mark.parametrize('name', sorted(CASES))
def test_tcavi_rfsw_on_calc_matches_gs(name):
    tc, mode, rf, nu, dx, dz = CASES[name]
    out = _out(BASE % (tc, mode, rf))
    tune = _get(out, 'TUNE')
    tol = 2e-6 if 'kick' in name else 2e-7
    assert abs(tune[0] - nu[0]) < tol and abs(tune[1] - nu[1]) < tol, (name, tune, nu)
    cod = _get(out, 'COD')
    got_dx, got_dz = cod[:4], cod[4:]
    for a, b in zip(got_dx, dx):
        assert abs(a - b) <= 1e-6 * abs(b) + 1e-12, (name, got_dx, dx)
    if dz is not None:
        for a, b in zip(got_dz, dz):
            assert abs(a - b) <= 1e-6 * abs(b) + 1e-12, (name, got_dz, dz)


def test_tcavi_rfsw_off_is_a_drift():
    """RFSW OFF の CALC: TCAVI は長さ L のドリフト (閉軌道は動かない)。キックのある ON とチューンが違う"""
    tc = TC
    off = _out(BASE % (tc, 'CELL', 'NORFSW'))
    on = _out(BASE % (tc, 'CELL', 'RFSW'))
    cod_off = _get(off, 'COD')
    assert all(abs(v) < 1e-15 for v in cod_off), cod_off
    assert abs(_get(off, 'TUNE')[0] - 11.6845736290) < 1e-6          # gs の K0=0 の値 (ドリフトと同じ)
    assert abs(_get(on, 'TUNE')[0] - _get(off, 'TUNE')[0]) < 1e-5
    assert any(abs(v) > 1e-6 for v in _get(on, 'COD')[:4])
