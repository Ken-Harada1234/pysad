# -*- coding: utf-8 -*-
"""SAD lattice: writer of the neutral model as SAD lattice text, and definition of the elements in a running SAD environment.
中立のラティスの表現 (`LatticeData`) を、SAD のラティスの文字列にする (`write_sad`)。FFS の `ImportLattice[]` は、これを実行中の SAD の環境に定義する (`define_in_env`)。

SAD の規約 (lio_model.py): QUAD の K1 = 局所の k1 × L (積分値)、SEXT の K2 = k2 × L、BEND の E1・E2 = 端の角 / ANGLE (ANGLE との比)、MOMENTUM は運動量 p0 c。
BEND の K1 の定義: SAD (k64・v2 の既定) は 'log'。外部のコードの 'lin' の BEND は、本体の六極成分 k2 = −h k1 を持っていれば 'log' の K1 として書ける
(pysad から書き出した BEND が、そのまま戻る)。そうでない BEND (K1 ≠ 0 で k2 が −h k1 でない) は、K1 だけを書いて警告する (K64 では表せない。v2 の
`compat.set_bend_k1_def('lin')` で、K1 を 'lin' の定義にして使う)。
"""
from __future__ import annotations

import re
from typing import Dict, List, Optional, Tuple

from .lio_model import Elem, LatticeData, find_period


def _num(x: float) -> str:
    if x == 0:
        return '0'
    s = repr(float(x))
    return s[:-2] if s.endswith('.0') else s


def _sad_name(nm: str, used: Dict[str, object], key) -> str:
    base = re.sub(r'[^A-Za-z0-9_]', '_', nm) or 'E'
    if not re.match(r'[A-Za-z]', base):
        base = 'E_' + base
    cand, i = base, 1
    while cand.upper() in used and used[cand.upper()] != key:
        i += 1
        cand = '%s_%d' % (base, i)
    used[cand.upper()] = key
    return cand


def sad_elements(data: LatticeData) -> Tuple[List[Tuple[str, str, Dict[str, float]]], List[str], List[str]]:
    """Convert the elements to SAD: returns (definitions [(name, type, params)], sequence of names, warnings)."""
    used: Dict[str, object] = {}
    by_key: Dict[tuple, List[str]] = {}
    defs: List[Tuple[str, str, Dict[str, float]]] = []
    seq: List[str] = []
    warns: List[str] = []
    for e in data.elements:
        k = e.key()
        if k in by_key:
            seq.extend(by_key[k])
            continue
        nm = _sad_name(e.name, used, k)
        p = e.p
        names = [nm]
        if e.kind == 'drift':
            defs.append((nm, 'DRIFT', {'L': e.L}))
        elif e.kind == 'quad':
            defs.append((nm, 'QUAD', {'L': e.L, 'K1': p.get('k1', 0.0) * e.L}))
        elif e.kind == 'bend':
            ang = float(p.get('angle', 0.0))
            prm = {'L': e.L, 'ANGLE': ang}
            if ang != 0.0:
                prm['E1'] = float(p.get('e1', 0.0)) / ang
                prm['E2'] = float(p.get('e2', 0.0)) / ang
            elif p.get('e1') or p.get('e2'):
                warns.append('BEND %s: ANGLE = 0 で端の角がある (E1・E2 は ANGLE との比なので書けない)' % e.name)
            k1, k2 = float(p.get('k1', 0.0)), float(p.get('k2', 0.0))
            if k1:
                prm['K1'] = k1 * e.L
                h = ang / e.L if e.L else 0.0
                if not (k2 and abs(k2 + h * k1) <= 1e-9 * max(abs(k2), 1e-30)):
                    msg = ("BEND %s: K1 は外部のコードの定義 ('lin': B' 一様)。SAD の BEND の K1 は 'log' (本体に k2 = −h k1 の六極成分を持つ BEND に相当)。"
                           "K1 の値のまま書いた。v2 では compat.set_bend_k1_def('lin') で使う" % e.name)
                    if msg not in warns:
                        warns.append(msg)
            elif k2:
                warns.append('BEND %s: 本体の六極成分 k2 = %g は書けない' % (e.name, k2))
            if p.get('hgap'):
                prm['HGAP'] = float(p['hgap'])
                prm['FINT'] = float(p.get('fint', 0.5) if p.get('fint') is not None else 0.5)
            defs.append((nm, 'BEND', prm))
        elif e.kind == 'sext':
            defs.append((nm, 'SEXT', {'L': e.L, 'K2': p.get('k2', 0.0) * e.L}))
        elif e.kind == 'oct':
            defs.append((nm, 'OCT', {'L': e.L, 'K3': p.get('k3', 0.0) * e.L}))
        elif e.kind == 'mult':
            names = []
            if e.L > 0:
                dn = nm + '_L'
                defs.append((dn, 'DRIFT', {'L': e.L}))
                names.append(dn)
            prm = {'L': 0.0}
            for i, v in enumerate(p.get('knl') or []):
                if i >= 1 and v:
                    prm['K%d' % i] = float(v)
            for i, v in enumerate(p.get('ksl') or []):
                if i >= 1 and v:
                    prm['SK%d' % i] = float(v)
            defs.append((nm, 'MULT', prm))
            names.append(nm)
        elif e.kind == 'cavity':
            prm = {'L': e.L, 'VOLT': float(p.get('volt', 0.0)), 'FREQ': float(p.get('freq', 0.0)), 'PHI': float(p.get('phi', 0.0) or 0.0)}
            defs.append((nm, 'CAVI', prm))
        elif e.kind == 'monitor':
            defs.append((nm, 'MONI', {'L': e.L} if e.L else {}))
        else:
            defs.append((nm, 'MARK', {}))
        by_key[k] = names
        seq.extend(names)
    return defs, seq, warns


def write_sad(data: LatticeData, path: Optional[str] = None, line_name: Optional[str] = None, periods: bool = True) -> str:
    """Write a SAD lattice (text). SAD のラティスの文字列にする (path があれば書く)。"""
    defs, seq, warns = sad_elements(data)
    data.warnings.extend(w for w in warns if w not in data.warnings)
    ring = (line_name or re.sub(r'[^A-Za-z0-9_]', '_', data.name or 'RING')).upper()
    out = ['! SAD lattice written by pysad (pysad.lio_sad)', '! source lattice: %s, %d elements' % ((data.name or '').encode('ascii', 'replace').decode('ascii'), len(data.elements))]
    if data.momentum_eV:
        out.append('MOMENTUM = %s;' % _num(data.momentum_eV))
    for nm, typ, prm in defs:
        out.append('%s %s = (%s);' % (typ, nm, ' '.join('%s=%s' % (k, _num(v)) for k, v in prm.items())))
    per = find_period(data.elements) if periods and len(seq) == len(data.elements) else None
    items = seq
    if per:
        a, n_per, n_rep, b = per
        n = len(seq)
        out.append('LINE CELL_ = (%s);' % ' '.join(seq[a:a + n_per]))
        items = seq[:a] + ['%d*CELL_' % n_rep] + (seq[n - b:] if b else [])
    out.append('LINE %s = (%s);' % (ring, ' '.join(items)))
    text = '\n'.join(out) + '\n'
    if path:
        with open(path, 'w', encoding='utf-8', newline='\n') as f:
            f.write(text)
    return text


def define_in_env(env, data: LatticeData, line_name: str = 'RING') -> Tuple[str, List[str]]:
    """Define the elements and the beam line of `data` in a SAD environment (parser.SADEnvironment). Returns (beam line name, warnings).
    実行中の SAD の環境に、要素とビームラインを定義する (SAD の `READ` で .sad を読んだのと同じ状態。`USE` で使う)。"""
    defs, seq, warns = sad_elements(data)
    for nm, typ, prm in defs:
        env.define_element(nm.upper(), typ, {k: float(v) for k, v in prm.items()})
    name = line_name.upper()
    env.define_beamline(name, [s.upper() for s in seq])
    return name, warns


def read_sad(path: str, line: Optional[str] = None) -> LatticeData:
    """Read a SAD lattice file into `LatticeData` (the pysad `Lattice` of the line, converted with from_pysad).
    SAD のラティスのファイルを読む (指定した LINE を pysad の Lattice にして、LatticeData にする)。line を省略すると最後に定義された LINE。"""
    from .parser import load_sad_file
    from .lio_model import from_pysad
    sc = load_sad_file(path)
    names = list(getattr(sc.env, '_beamlines', {}).keys()) if hasattr(sc, 'env') else []
    nm = line or (names[-1] if names else None)
    if not nm:
        raise ValueError('SAD のファイルに LINE が見つからない')
    lat = sc.build_lattice(nm)
    data = from_pysad(lat, name=nm)
    try:
        m = sc.env.get('MOMENTUM')
        if isinstance(m, (int, float)) and m > 0:
            data.momentum_eV = float(m)
    except Exception:
        pass
    return data
