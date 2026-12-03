# -*- coding: utf-8 -*-
"""elegant lattice (.lte): writer and reader (for `ImportLattice[]` / `ExportLattice[]`, `pysad.latticeio`).
elegant のラティス (.lte) の書き出し (`write_elegant`) と読み込み (`read_elegant`)。

書き出し: DRIF・KQUAD・CSBEND (L・ANGLE・E1・E2・K1・K2・HGAP・FINT)・KSEXT・KOCT・MULT (薄い多極。次数ごとに 1 個)・RFCA・MARK・MONI、
  `NAME: LINE=(...)` (周期は `24*CELL`)。elegant は基準運動量を .lte に持たない (.ele の `&run_setup` の `p_central_mev`) ので、書かない。
  運動量は呼び出し側 (`write_ele_example`) が、解析用の最小の .ele を書く時に使う。
読み込み: `NAME: TYPE, P=v, ...` の定義 (行末の `&` で継続)、`NAME: LINE=(...)` (`n*NAME`・`-NAME`・入れ子)、DRIF・EDRIF・QUAD・KQUAD・CSBEND・CSRCSBEND・SBEN・RBEN・
  KSEXT・SEXT・KOCT・OCTU・MULT・RFCA・RFCW・MARK・MONI・HMON・VMON・WATCH・KICKER 類 (長さだけ)。パラメータの値は数値だけ (rpn 式・`%` の変数は読めない)。

BEND の K1: elegant の CSBEND の K1 は B' 一様 ('lin')。SAD (log) の BEND は、K2 = −h K1 を足して書く (lio_model.py)。
RF の位相: elegant は kick = V sin(2π f t + PHASE) (t は遅れが正)。SAD は δ += V/(p0 c) sin(k z − φ) (z = −c t は先行が正) = V/(p0 c) sin(2π f t + π + φ)。
  同じ kick にするには PHASE = 180° + φ (φ = 0 は PHASE = 180°。遷移エネルギーより上の電子リングの、放射なしの安定な位相)。
  elegant の RFCA で、φ = 0.1 の Δδ が SAD と 6 桁一致 (表示の桁)。
限界・未確認は docs/37_lattice_io.md。
"""
from __future__ import annotations

import math
import re
from typing import Dict, List, Optional

from .lio_model import Elem, LatticeData, find_period

_NKICK = {'quad': 8, 'bend': 16, 'sext': 8, 'oct': 8}


def _num(x: float) -> str:
    if x == 0:
        return '0'
    s = repr(float(x))
    return s[:-2] if s.endswith('.0') else s


def _name(nm: str, used: Dict[str, str], key) -> str:
    base = re.sub(r'[^A-Za-z0-9_.]', '_', nm).upper() or 'E'
    if not re.match(r'[A-Z_]', base):
        base = '_' + base
    cand, i = base, 1
    while cand in used and used[cand] != key:
        i += 1
        cand = '%s_%d' % (base, i)
    used[cand] = key
    return cand


def write_elegant(data: LatticeData, path: Optional[str] = None, line_name: Optional[str] = None, periods: bool = True, bend_type: str = 'CSBEND') -> str:
    """Write an elegant lattice (.lte). Returns the text (and writes it to `path` if given).
    bend_type: 'CSBEND' (既定。elegant の標準の、追跡向きの偏向磁石) か 'SBEN' (行列ベースの扇形)。FODO で垂直のクロマティシティが CSBEND は 3.7% 違い、SBEN は pysad・PTC と一致した (§限界)"""
    used: Dict[str, object] = {}
    by_key: Dict[tuple, List[str]] = {}
    defs: List[str] = []
    seq: List[List[str]] = []
    nm_ascii = (data.name or 'ring').encode('ascii', 'replace').decode('ascii')
    for e in data.elements:
        k = e.key()
        if k in by_key:
            seq.append(by_key[k])
            continue
        nm = _name(e.name, used, k)
        p = e.p
        names = [nm]
        if e.kind == 'drift':
            defs.append('%s: DRIF, L=%s' % (nm, _num(e.L)))
        elif e.kind == 'quad':
            defs.append('%s: KQUAD, L=%s, K1=%s, N_KICKS=%d' % (nm, _num(e.L), _num(p.get('k1', 0.0)), _NKICK['quad']))
        elif e.kind == 'bend':
            parts = ['L=%s' % _num(e.L), 'ANGLE=%s' % _num(p.get('angle', 0.0))]
            for key, ek in (('e1', 'E1'), ('e2', 'E2'), ('k1', 'K1'), ('k2', 'K2'), ('hgap', 'HGAP')):
                if p.get(key):
                    parts.append('%s=%s' % (ek, _num(p[key])))
            if p.get('hgap') and p.get('fint') is not None:
                parts.append('FINT=%s' % _num(p['fint']))
            parts.append('N_KICKS=%d' % _NKICK['bend'])
            if bend_type.upper() == 'SBEN':
                parts = [x for x in parts if not x.startswith('N_KICKS')]
            defs.append('%s: %s, %s' % (nm, bend_type.upper(), ', '.join(parts)))
        elif e.kind == 'sext':
            defs.append('%s: KSEXT, L=%s, K2=%s, N_KICKS=%d' % (nm, _num(e.L), _num(p.get('k2', 0.0)), _NKICK['sext']))
        elif e.kind == 'oct':
            defs.append('%s: KOCT, L=%s, K3=%s, N_KICKS=%d' % (nm, _num(e.L), _num(p.get('k3', 0.0)), _NKICK['oct']))
        elif e.kind == 'mult':
            names = []
            if e.L > 0:
                dn = nm + '_L'
                defs.append('%s: DRIF, L=%s' % (dn, _num(e.L)))
                names.append(dn)
            knl = list(p.get('knl') or [])
            nz = [(n, v) for n, v in enumerate(knl) if v and n >= 1]
            if not nz:
                defs.append('%s: MARK' % nm)
                names.append(nm)
            for n, v in nz:
                mn = '%s_K%d' % (nm, n) if len(nz) > 1 else nm
                defs.append('%s: MULT, L=0, ORDER=%d, KNL=%s' % (mn, n, _num(v)))
                names.append(mn)
        elif e.kind == 'cavity':
            parts = ['L=%s' % _num(e.L), 'VOLT=%s' % _num(p.get('volt', 0.0)), 'FREQ=%s' % _num(p.get('freq', 0.0)),
                     'PHASE=%s' % _num(180.0 + math.degrees(p.get('phi') or 0.0))]
            defs.append('%s: RFCA, %s' % (nm, ', '.join(parts)))
        elif e.kind == 'monitor':
            defs.append('%s: MONI%s' % (nm, (', L=%s' % _num(e.L)) if e.L else ''))
        else:
            defs.append('%s: MARK' % nm)
        by_key[k] = names
        seq.append(names)
    flat = [n for ns in seq for n in ns]
    ring = (line_name or re.sub(r'[^A-Za-z0-9_]', '_', data.name or 'RING')).upper()
    if ring in used:
        ring = 'RING_LINE'
    out = ['! elegant lattice written by pysad (pysad.lio_elegant)',
           '! source lattice: %s, circumference %.6f m, %d elements' % (nm_ascii, data.length, len(data.elements))]
    if data.kdef == 'log':
        out.append("! BEND K1: converted from the SAD definition (log) to the elegant one (uniform B'), with K2 = -h*K1 added")
    if data.warnings:
        out.append('! %d conversion warning(s): see the return value of export_lattice()' % len(data.warnings))
    if data.momentum_eV:
        out.append('! reference momentum p0 c = %s MeV (&run_setup: p_central_mev)' % _num(data.momentum_eV * 1e-6))
    out.extend(defs)
    per = find_period(data.elements) if periods else None
    if per:
        a, n_per, n_rep, b = per
        n = len(data.elements)
        cell = [x for ns in seq[a:a + n_per] for x in ns]
        pre = [x for ns in seq[:a] for x in ns]
        suf = [x for ns in seq[n - b:] for x in ns] if b else []
        out.append(_line('CELL_', cell))
        out.append(_line(ring, pre + ['%d*CELL_' % n_rep] + suf))
    else:
        out.append(_line(ring, flat))
    text = '\n'.join(out) + '\n'
    if path:
        with open(path, 'w', encoding='utf-8', newline='\n') as f:
            f.write(text)
    return text


def _line(name: str, items: List[str], width: int = 100) -> str:
    lines, cur = [], '%s: LINE=(' % name
    for i, it in enumerate(items):
        tok = it + (',' if i < len(items) - 1 else ')')
        if len(cur) + len(tok) + 1 > width:
            lines.append(cur.rstrip() + ' &')
            cur = '    '
        cur += tok + ' '
    lines.append(cur.rstrip())
    return '\n'.join(lines)


def write_ele_example(path: str, lte: str, line: str, momentum_eV: float, twi: str = 'out.twi', mag_pass: bool = False) -> None:
    """Write a minimal elegant command file that computes the Twiss parameters (for checking a written lattice).
    書き出した .lte のオプティクス (チューン・クロマティシティ) を elegant で調べるための、最小の .ele を書く。"""
    t = ('&run_setup\n    lattice = "%s",\n    use_beamline = "%s",\n    p_central_mev = %s,\n    default_order = 2,\n    concat_order = 0,\n    '
         'print_statistics = 0,\n    magnets = "mag.out",\n    parameters = "par.out",\n&end\n\n&run_control\n&end\n\n'
         '&twiss_output\n    filename = "%s",\n    matched = 1,\n    radiation_integrals = 1,\n&end\n\n&bunched_beam\n&end\n&track\n&end\n'
         % (lte, line, _num(momentum_eV * 1e-6), twi))
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        f.write(t)


# ---------------------------------------------------------------------------------------------
# reader
# ---------------------------------------------------------------------------------------------
class ElegantError(Exception):
    pass


_TYPES = {
    'drift': ('DRIF', 'DRIFT', 'EDRIFT', 'LSCDRIFT', 'CSRDRIFT', 'CSRDRIF', 'LSCDRIF'),
    'quad': ('QUAD', 'KQUAD', 'QUADRUPOLE', 'KQUSE'),
    'bend': ('CSBEND', 'CSRCSBEND', 'SBEN', 'SBEND', 'CSBEN', 'RBEN', 'RBEND', 'CRBEND', 'BEND'),
    'sext': ('KSEXT', 'SEXT', 'SEXTUPOLE'),
    'oct': ('KOCT', 'OCTU', 'OCTUPOLE'),
    'mult': ('MULT', 'KPOLY'),
    'cavity': ('RFCA', 'RFCW', 'MODRF', 'RFMODE', 'RFDF', 'TWLA'),
    'monitor': ('MONI', 'HMON', 'VMON', 'MONITOR'),
    'marker': ('MARK', 'MARKER', 'WATCH', 'SCRAPER', 'MAXAMP', 'MALIGN', 'ROTATE', 'TWISS', 'CHARGE', 'MATTER', 'EMATRIX', 'IBSCATTER', 'REFLECT', 'RECIRC', 'CENTER'),
    'kicker': ('KICKER', 'HKICK', 'VKICK', 'EHKICK', 'EVKICK', 'EKICKER', 'BMXYZ', 'EDRIFT', 'MBUMPER', 'SOLE', 'CORGPIPE', 'UKICKMAP'),
}
_KIND_OF = {t: k for k, ts in _TYPES.items() for t in ts if t != 'EDRIFT' or k == 'drift'}


def _logical_lines(text: str) -> List[str]:
    out, cur = [], ''
    for ln in text.split('\n'):
        s = ln.rstrip()
        if s.lstrip().startswith('!'):
            continue
        s = re.sub(r'\s!.*$', '', s) if '"' not in s else s
        if s.endswith('&'):
            cur += s[:-1] + ' '
            continue
        cur += s
        if cur.strip():
            out.append(cur.strip())
        cur = ''
    if cur.strip():
        out.append(cur.strip())
    return out


def _split_args(s: str) -> List[str]:
    parts, depth, cur, q = [], 0, [], False
    for ch in s:
        if ch == '"':
            q = not q
        if not q:
            if ch == '(':
                depth += 1
            elif ch == ')':
                depth -= 1
            elif ch == ',' and depth == 0:
                parts.append(''.join(cur))
                cur = []
                continue
        cur.append(ch)
    parts.append(''.join(cur))
    return [p.strip() for p in parts if p.strip()]


def _val(v: str) -> float:
    s = v.strip().strip('"').strip("'")
    try:
        return float(s.replace('d', 'e').replace('D', 'e'))
    except ValueError as ex:
        raise ElegantError('数値でない値 (rpn 式など): %s' % v) from ex


def read_elegant(source: str, line: Optional[str] = None, is_text: bool = False) -> LatticeData:
    """Read an elegant lattice (.lte). `line`: name of the LINE to expand (default: the last LINE defined).
    elegant のラティス (.lte) を読む。line: 展開する LINE の名前 (省略すると最後に定義された LINE)。"""
    if is_text:
        text = source
    else:
        with open(source, encoding='utf-8', errors='replace') as f:
            text = f.read()
    defs: Dict[str, tuple] = {}
    lines: Dict[str, str] = {}
    order: List[str] = []
    warns: List[str] = []
    for ln in _logical_lines(text):
        m = re.match(r'^"?([^":\s]+)"?\s*:\s*(.*)$', ln)
        if not m:
            continue
        name, rest = m.group(1).upper(), m.group(2).strip()
        mm = re.match(r'^LINE\s*=\s*\((.*)\)\s*$', rest, flags=re.I | re.S)
        if mm:
            lines[name] = mm.group(1)
            order.append(name)
            continue
        parts = _split_args(rest)
        if not parts:
            continue
        typ = parts[0].upper()
        args = {}
        for a in parts[1:]:
            kv = a.split('=', 1)
            if len(kv) == 2:
                args[kv[0].strip().upper()] = kv[1].strip()
        defs[name] = (typ, args)
    target = (line or (order[-1] if order else '')).upper()
    if target not in lines:
        raise ElegantError('LINE %s が見つからない' % (target or '(なし)'))

    def expand(body: str, stack=()) -> List[str]:
        out: List[str] = []
        for tok in _split_args(body):
            t = tok.strip()
            rep = 1
            m = re.match(r'^(\d+)\s*\*\s*(.*)$', t)
            if m:
                rep, t = int(m.group(1)), m.group(2).strip()
            neg = t.startswith('-')
            if neg:
                t = t[1:].strip()
            if t.startswith('(') and t.endswith(')'):
                sub = expand(t[1:-1], stack)
            else:
                n = t.upper().strip('"')
                if n in lines:
                    if n in stack:
                        raise ElegantError('LINE の循環参照: %s' % n)
                    sub = expand(lines[n], stack + (n,))
                elif n in defs:
                    sub = [n]
                else:
                    raise ElegantError('LINE の中の未定義の名前: %s' % t)
            if neg:
                sub = list(reversed(sub))
            out.extend(sub * rep)
        return out

    names = expand(lines[target], (target,))
    cache: Dict[str, List[Elem]] = {}
    elems: List[Elem] = []
    for n in names:
        if n not in cache:
            cache[n] = _make(n, defs[n], warns)
        for e in cache[n]:
            elems.append(Elem(e.kind, e.name, e.L, dict(e.p)))
    return LatticeData(name=target.lower(), elements=elems, kdef='lin', warnings=warns)


def _make(name: str, d: tuple, warns: List[str]) -> List[Elem]:
    typ, a = d
    kind = _KIND_OF.get(typ)

    def num(key, default=0.0):
        v = a.get(key)
        return default if v is None else _val(v)
    L = num('L')
    if kind is None:
        warns.append('要素 %s: 未対応の型 %s。%s にした' % (name, typ, 'ドリフト' if L > 0 else 'マーカー'))
        return [Elem('drift' if L > 0 else 'marker', name, L)]
    if kind == 'drift':
        return [Elem('drift', name, L)]
    if kind in ('marker',):
        return [Elem('marker', name, 0.0)]
    if kind == 'monitor':
        return [Elem('monitor', name, L)]
    if kind == 'kicker':
        warns.append('要素 %s (%s) は%sにした (kick は入れない)' % (name, typ, 'ドリフト' if L > 0 else 'マーカー'))
        return [Elem('drift' if L > 0 else 'marker', name, L)]
    if num('TILT'):
        warns.append('要素 %s: TILT = %g は入れていない' % (name, num('TILT')))
    if kind == 'quad':
        return [Elem('quad', name, L, {'k1': num('K1')})]
    if kind == 'bend':
        ang = num('ANGLE')
        e1, e2 = num('E1'), num('E2')
        if typ in ('RBEN', 'RBEND', 'CRBEND'):
            e1 += ang / 2.0
            e2 += ang / 2.0
            warns.append('要素 %s (%s): 矩形磁石は、弧の長さ = L、端の角 = ANGLE/2 + E として扇形にした (未確認)' % (name, typ))
        return [Elem('bend', name, L, {'angle': ang, 'k1': num('K1'), 'k2': num('K2'), 'e1': e1, 'e2': e2, 'hgap': num('HGAP'), 'fint': num('FINT')})]
    if kind == 'sext':
        return [Elem('sext', name, L, {'k2': num('K2')})]
    if kind == 'oct':
        return [Elem('oct', name, L, {'k3': num('K3')})]
    if kind == 'mult':
        order = int(num('ORDER', 1))
        knl = [0.0] * (order + 1)
        knl[order] = num('KNL')
        if L > 0:
            return [Elem('drift', name + '_L', L), Elem('mult', name, 0.0, {'knl': knl})]
        return [Elem('mult', name, 0.0, {'knl': knl})]
    if kind == 'cavity':
        return [Elem('cavity', name, L, {'volt': num('VOLT'), 'freq': num('FREQ'), 'phi': math.radians(num('PHASE', 180.0) - 180.0)})]
    return [Elem('marker', name, 0.0)]
