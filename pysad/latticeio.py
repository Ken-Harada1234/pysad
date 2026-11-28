# -*- coding: utf-8 -*-
"""Import / export of lattices in the formats of other codes: MAD-X, elegant, Ocelot and AT (Accelerator Toolbox).
他のコードの形式 (MAD-X・elegant・Ocelot・AT) のラティスの読み込みと書き出し。SAD の台本の `ImportLattice[]`・`ExportLattice[]` と、コマンド `pysad-convert` の本体。

    import pysad
    lat = pysad.import_lattice('ring.madx', line='ring')             # pysad の Lattice (lat.momentum_eV に基準運動量)
    pysad.export_lattice(lat, 'ring.lte', format='elegant', momentum_eV=3e9)
    pysad.convert_lattice('ring.madx', 'ring.json')                  # 形式は拡張子で判定

形式 (`format=`、大文字・小文字は区別しない) と拡張子:
    'madx'    .madx .mad .seq        MAD-X の deck (line・sequence)
    'elegant' .lte                   elegant のラティス
    'ocelot'  .py                    Ocelot のラティス (Python のファイル。読み込みは、定義だけを安全に解析する。実行しない)
    'at'      .m .mat .json          AT (Accelerator Toolbox: Matlab 版・pyAT) の .m (text)・.mat・.json

要素の単位と、SAD との対応 (QUAD の K1 = 積分値 / L、BEND の E1・E2 = ANGLE との比 → 角度) は `lio_model.py`。変換できない要素・パラメータは、
`lat.io_warnings` (書き出しは戻り値の警告の一覧) に残る。限界・確認した範囲は docs/37_lattice_io.md。
"""
from __future__ import annotations

import os
from typing import List, Optional, Tuple

from .lio_model import LatticeData, from_pysad, to_pysad

FORMATS = {
    'madx': ('.madx', '.mad', '.seq'),
    'elegant': ('.lte',),
    'ocelot': ('.py',),
    'at': ('.m', '.mat', '.json'),
    'sad': ('.sad',),
}
_ALIASES = {'mad': 'madx', 'mad-x': 'madx', 'madx': 'madx', 'elegant': 'elegant', 'lte': 'elegant', 'ocelot': 'ocelot', 'at': 'at',
            'accelerator toolbox': 'at', 'pyat': 'at', 'matlab': 'at', 'sad': 'sad'}


class LatticeIOError(Exception):
    pass


def normalize_format(fmt: Optional[str]) -> Optional[str]:
    if fmt is None:
        return None
    k = str(fmt).strip().lower()
    if k in _ALIASES:
        return _ALIASES[k]
    raise LatticeIOError('未知の形式: %s (madx・elegant・ocelot・at)' % fmt)


def detect_format(path: str, fmt: Optional[str] = None) -> str:
    """Return the format name for `path` (from `fmt`, else the extension)."""
    f = normalize_format(fmt)
    if f:
        return f
    ext = os.path.splitext(path)[1].lower()
    for name, exts in FORMATS.items():
        if ext in exts:
            return name
    raise LatticeIOError('拡張子 %s から形式を判定できない。format= で指定する (%s)' % (ext or '(なし)', '・'.join(FORMATS)))


def read_data(path: str, format: Optional[str] = None, line: Optional[str] = None, **opts) -> LatticeData:
    """Read a lattice file into `LatticeData` (neutral model)."""
    f = detect_format(path, format)
    if f == 'madx':
        from .lio_madx import read_madx
        return read_madx(path, line=line, **opts)
    if f == 'elegant':
        from .lio_elegant import read_elegant
        return read_elegant(path, line=line, **opts)
    if f == 'ocelot':
        from .lio_ocelot import read_ocelot
        return read_ocelot(path, **opts)
    if f == 'sad':
        from .lio_sad import read_sad
        return read_sad(path, line=line, **opts)
    from .lio_at import read_at
    return read_at(path, **opts)


def write_data(data: LatticeData, path: str, format: Optional[str] = None, **opts) -> List[str]:
    """Write `LatticeData`; returns the list of warnings."""
    f = detect_format(path, format)
    if f == 'madx':
        from .lio_madx import write_madx
        write_madx(data, path, **opts)
    elif f == 'elegant':
        from .lio_elegant import write_elegant
        write_elegant(data, path, **opts)
    elif f == 'ocelot':
        from .lio_ocelot import write_ocelot
        write_ocelot(data, path, **opts)
    elif f == 'sad':
        from .lio_sad import write_sad
        write_sad(data, path, **opts)
    else:
        from .lio_at import write_at
        write_at(data, path, **opts)
    return list(data.warnings)


def import_lattice(path: str, format: Optional[str] = None, line: Optional[str] = None, momentum_eV: Optional[float] = None, **opts):
    """Read a lattice file in the format of another code and return a pysad `Lattice`.
    他のコードの形式のラティスを読んで pysad の Lattice にする。`lat.momentum_eV`: 基準運動量 [eV] (ファイルにあれば。引数 momentum_eV が優先)、
    `lat.bend_k1_def`: BEND の K1 の定義 ('lin'。pysad の既定の 'log' ではない → K1≠0 の BEND があるときは compat.set_bend_k1_def('lin') (v2 のみ) で使う)、
    `lat.io_warnings`: 変換できなかった要素・パラメータの一覧。"""
    data = read_data(path, format, line, **opts)
    if momentum_eV is not None:
        data.momentum_eV = float(momentum_eV)
    lat = to_pysad(data)
    if any(e.kind == 'bend' and e.p.get('k1') for e in data.elements):
        lat.io_warnings.append("BEND の K1 は外部コードの定義 ('lin': B' 一様)。pysad で使うときは compat.set_bend_k1_def('lin') (v2 のみ) を設定する")
    return lat


def export_lattice(lat, path: str, format: Optional[str] = None, momentum_eV: Optional[float] = None, kdef: Optional[str] = None,
                   name: Optional[str] = None, **opts) -> List[str]:
    """Write a pysad `Lattice` in the format of another code. Returns the warnings.
    pysad の Lattice を、他のコードの形式で書く。momentum_eV: 基準運動量 [eV] (省略すると lat.momentum_eV。なければ beam 文などを書かない)。
    kdef: pysad の BEND の K1 の定義 ('log' か 'lin'。省略すると compat.bend_k1_def())。'log' の BEND は、他のコードの定義に直して書く (lio_model.py)。"""
    data = from_pysad(lat, momentum_eV=momentum_eV, kdef=kdef, name=name)
    return write_data(data, path, format, **opts)


def convert_lattice(src: str, dst: str, src_format: Optional[str] = None, dst_format: Optional[str] = None, line: Optional[str] = None,
                    momentum_eV: Optional[float] = None, **opts) -> List[str]:
    """Convert a lattice file from one format to another (through the neutral model; no pysad `Lattice` in between).
    ファイルからファイルへ変換する (中立の表現を経由する。pysad の Lattice は経由しない)。戻り値: 警告の一覧。"""
    data = read_data(src, src_format, line)
    if momentum_eV is not None:
        data.momentum_eV = float(momentum_eV)
    return write_data(data, dst, dst_format, **opts)
