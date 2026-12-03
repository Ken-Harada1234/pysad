# -*- coding: utf-8 -*-
"""CSROYMatrix を、K64 のバグを直した gs (CSRSetupOY の出力から作ると wrongtype になる誤りを直した複製) と照合する。
Zl[[2]] = 1e3 (ほかは 0) の例 (nr=64、dz=1e-4、σz=4e-4 のガウス分布、CSRSetupOY[rho, Zl, {dz, 2, 2, 1e-3, 0.1, -0.1, 4}]、CSROYMatrix[info, {dz, 1e-3, 0.01, sz, 1e-3}]):
4×4 の行列の全要素と ω が、直した gs と 10 桁で一致 (k64・v2 とも)。この例の行列は対角 (diag((nω)²)): Zl の 2 番目の 1e3 は行列に効かない。
限界: 滑らかな Zl の一般の行列の値と、OYStability の成長率は未確認。k64 の CSRSetupOY の出力のうち zj は K64 の取り違え (B59) を再現するので、直した gs とは違う。"""
import io
import re

import pytest

SRC = '''FFS;
nr = 64; dz = 1e-4; sz = 4e-4;
rho = Table[Exp[-0.5*((i - nr/2)*dz/sz)^2], {i, 1, nr}];
rho = rho/(Plus @@ rho)/dz;
Zl = Table[0.0, {i, 1, nr}];
Zl[[2]] = 1e3;
info = CSRSetupOY[rho, Zl, {dz, 2, 2, 1e-3, 0.1, -0.1, 4}];
m = CSROYMatrix[info, {dz, 1e-3, 0.01, sz, 1e-3}];
$FORM = "16.10";
Do[Print["TAG_ROW ", i, " ", m[[i]]], {i, 1, 4}];
Print["TAG_INFO3 ", info[[3]]];
Exit;
'''
REF_ROWS = [[0.0100000834, 0, 0, 0], [0, 0.0400003336, 0, 0], [0, 0, 0.0100000834, 0], [0, 0, 0, 0.0400003336]]
REF_OMEGA = [0.1000004170, 0.1000004170]


@pytest.mark.parametrize('mode', ['k64', 'v2'])
def test_csroymatrix_matches_fixed_gs(mode):
    from pysad import compat
    from pysad.ffscmd import run_sad_string
    old = compat._mode
    compat.set_mode(mode)
    try:
        buf = io.StringIO()
        run_sad_string(SRC, out=buf)
    finally:
        compat.set_mode(old)
    out = buf.getvalue()
    rows = [[float(v) for v in re.findall(r'[-+]?\d*\.\d+', l.split('{', 1)[1])] for l in out.splitlines() if l.startswith('TAG_ROW')]
    om = [float(v) for v in re.findall(r'[-+]?\d*\.\d+', [l for l in out.splitlines() if l.startswith('TAG_INFO3')][0].split('{', 1)[1])]
    assert len(rows) == 4
    for r, q in zip(rows, REF_ROWS):
        for a, b in zip(r, q):
            assert abs(a - b) < 1e-9, (mode, rows)
    for a, b in zip(om, REF_OMEGA):
        assert abs(a - b) < 1e-9
