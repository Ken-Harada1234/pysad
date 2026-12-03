# -*- coding: utf-8 -*-
"""MAD-X lattice deck: writer and reader (for `ImportLattice[]` / `ExportLattice[]`, `pysad.latticeio`).
MAD-X のラティスの deck の書き出し (`write_madx`) と読み込み (`read_madx`)。

書き出し: `beam`・要素の定義 (同じ内容は 1 回)・周期が見つかれば `cell: line=(...)` と `ring: line=(24*cell)`、なければ平らな `ring: line=(...)`。
  対応: drift・quadrupole・sbend (angle・k1・k2・e1・e2・hgap・fint)・sextupole・octupole・multipole・rfcavity・marker・monitor。
読み込み: `name: class, attr=...;` の定義、変数 (`=`・`:=`、四則・累乗・関数・pi・twopi・degrad)、`line=(...)` (繰り返し `n*name`・反転 `-name`・入れ子)、
  `sequence ... endsequence` (`at=`・`from=`・`refer=`。間をドリフトで埋める)、`beam`・`use`・`call, file=`、rbend (矩形磁石の長さと端の角を扇形に直す)、継承 (`b2: b1, k1=…`)。
  `twiss`・`ptc_*`・`select` など、ラティスに関係しない命令は読み飛ばす。
限界・未確認は docs/37_lattice_io.md。
"""
from __future__ import annotations

import ast
import math
import os
import re
from typing import Dict, List, Optional

from .lio_model import Elem, LatticeData, find_period, momentum_from_energy, M_ELECTRON_EV

_RESERVED = {'beam', 'use', 'value', 'line', 'sequence', 'endsequence', 'twiss', 'select', 'call', 'title', 'option', 'stop', 'return', 'exit',
             'marker', 'drift', 'sbend', 'rbend', 'quadrupole', 'sextupole', 'octupole', 'multipole', 'rfcavity', 'monitor', 'kicker', 'at', 'from',
             'l', 'k1', 'k2', 'angle', 'e1', 'e2', 'tilt', 'volt', 'freq', 'lag', 'in', 'out', 'if', 'else', 'while', 'macro', 'const', 'real', 'int',
             'survey', 'match', 'ptc_create_universe', 'ptc_create_layout', 'ptc_twiss', 'ptc_end', 'track', 'run', 'start', 'endtrack', 'save', 'seqedit',
             'install', 'remove', 'flatten', 'cycle', 'sol', 'sin', 'cos', 'tan', 'exp', 'log', 'sqrt', 'pi', 'twopi', 'degrad', 'raddeg'}


# ---------------------------------------------------------------------------------------------
# writer
# ---------------------------------------------------------------------------------------------
def _num(x: float) -> str:
    if x == 0:
        return '0'
    s = repr(float(x))
    if s.endswith('.0'):
        s = s[:-2]
    return s


def _safe_names(data: LatticeData):
    """Assign a unique valid MAD-X name to each distinct element definition. Returns (list of names per element, definitions dict name -> Elem)."""
    used: Dict[str, str] = {}               # lower name -> key signature
    defs: Dict[str, Elem] = {}
    by_key: Dict[tuple, str] = {}
    names: List[str] = []
    for e in data.elements:
        k = e.key()
        if k in by_key:
            names.append(by_key[k])
            continue
        base = re.sub(r'[^A-Za-z0-9_.$]', '_', e.name) or 'e'
        if not re.match(r'[A-Za-z_]', base):
            base = '_' + base
        if base.lower() in _RESERVED:
            base = base + '_'
        nm, i = base, 1
        while nm.lower() in used:
            i += 1
            nm = '%s_%d' % (base, i)
        used[nm.lower()] = k
        by_key[k] = nm
        defs[nm] = e
        names.append(nm)
    return names, defs


def _attrs(e: Elem) -> str:
    p = e.p
    parts = []
    if e.kind in ('drift', 'quad', 'bend', 'sext', 'oct', 'cavity', 'monitor') and e.L:
        parts.append('l=' + _num(e.L))
    if e.kind == 'quad':
        if p.get('k1'):
            parts.append('k1=' + _num(p['k1']))
    elif e.kind == 'bend':
        parts.append('angle=' + _num(p.get('angle', 0.0)))
        for key in ('k1', 'k2', 'e1', 'e2', 'hgap'):
            if p.get(key):
                parts.append('%s=%s' % (key, _num(p[key])))
        if p.get('hgap') and p.get('fint') is not None:
            parts.append('fint=' + _num(p['fint']))
    elif e.kind == 'sext':
        if p.get('k2'):
            parts.append('k2=' + _num(p['k2']))
    elif e.kind == 'oct':
        if p.get('k3'):
            parts.append('k3=' + _num(p['k3']))
    elif e.kind == 'mult':
        knl, ksl = list(p.get('knl') or []), list(p.get('ksl') or [])
        if any(knl):
            parts.append('knl={' + ', '.join(_num(v) for v in knl) + '}')
        if any(ksl):
            parts.append('ksl={' + ', '.join(_num(v) for v in ksl) + '}')
    elif e.kind == 'cavity':
        if p.get('volt'):
            parts.append('volt=' + _num(p['volt'] * 1e-6))                # [MV]
        if p.get('freq'):
            parts.append('freq=' + _num(p['freq'] * 1e-6))                # [MHz]
        # RF の位相の規約: SAD は δ += V/(p0 c) sin(k z − φ) (z > 0 が先行)、MAD-X は pt += V/(p0 c) sin(2π lag − k t) (t = −cΔt は先行が正)。
        # sin(k z − φ) = sin(π + φ − k z) なので、同じ kick にするには lag = 1/2 + φ/2π
        # (φ = 0 は lag = 0.5。MAD-X の「遷移エネルギーより上の電子リングの、放射なしの安定な位相は lag = 0.5」と同じ。
        #  MAD-X 5.09.01 の track で、φ = 0.1 の pt が SAD の Δδ と 8 桁一致)
        parts.append('lag=' + _num(0.5 + (p.get('phi') or 0.0) / (2 * math.pi)))
    return ', '.join(parts)


_CLASS = {'drift': 'drift', 'quad': 'quadrupole', 'bend': 'sbend', 'sext': 'sextupole', 'oct': 'octupole', 'mult': 'multipole',
          'cavity': 'rfcavity', 'marker': 'marker', 'monitor': 'monitor'}


def _wrap_line(name: str, items: List[str], width: int = 110) -> str:
    out = ['%s: line=(' % name]
    cur = '    '
    for i, it in enumerate(items):
        tok = it + (',' if i < len(items) - 1 else '')
        if len(cur) + len(tok) + 1 > width:
            out.append(cur.rstrip())
            cur = '    '
        cur += tok + ' '
    out.append(cur.rstrip() + ');')
    return '\n'.join(out)


def write_madx(data: LatticeData, path: Optional[str] = None, use: bool = False, line_name: Optional[str] = None, periods: bool = True) -> str:
    """Write a MAD-X deck. Returns the text (and writes it to `path` if given).
    MAD-X の deck を書く。use=True で `use, sequence=ring;` を付ける (pyAT の load_madx など、命令を嫌う読み手のために既定は付けない)。"""
    names, defs = _safe_names(data)
    ring = line_name or re.sub(r'[^A-Za-z0-9_]', '_', data.name or 'ring').lower() or 'ring'
    if ring.lower() in _RESERVED or ring[0].isdigit():
        ring = 'ring'
    nm_ascii = (data.name or 'ring').encode('ascii', 'replace').decode('ascii')
    L = ['! MAD-X deck written by pysad (pysad.lio_madx)', '! source lattice: %s, circumference %.6f m, %d elements' % (nm_ascii, data.length, len(data.elements))]
    if data.kdef == 'log':
        L.append("! BEND K1: converted from the SAD definition (log) to the MAD-X one (uniform B'), with k2 = -h*k1 added to the body")
    if data.warnings:
        L.append('! %d conversion warning(s): see the return value of export_lattice()' % len(data.warnings))
    if data.momentum_eV:
        L.append('beam, particle=%s, energy=%s;' % (data.particle, _num(data.energy_eV() * 1e-9)))
    else:
        L.append('! reference momentum unknown: no beam statement (add: beam, particle=electron, energy=<total energy in GeV>;)')
    L.append('')
    # 要素 (mult で L>0 のものは、前にドリフトを置く)
    extra_drift = {}
    for nm, e in defs.items():
        if e.kind == 'mult' and e.L > 0:
            extra_drift[nm] = nm + '_L'
            L.append('%s: drift, l=%s;' % (extra_drift[nm], _num(e.L)))
    for nm, e in defs.items():
        a = _attrs(e) if e.kind != 'mult' or True else ''
        if e.kind == 'mult':
            a = _attrs(Elem('mult', e.name, 0.0, e.p))
        L.append('%s: %s%s;' % (nm, _CLASS[e.kind], (', ' + a) if a else ''))
    L.append('')
    seq: List[str] = []
    for nm in names:
        if nm in extra_drift:
            seq.append(extra_drift[nm])
        seq.append(nm)
    per = find_period(data.elements) if periods else None
    if per:
        a, n_per, n_rep, b = per

        def expand(ns):
            r = []
            for nm in ns:
                if nm in extra_drift:
                    r.append(extra_drift[nm])
                r.append(nm)
            return r
        L.append(_wrap_line('cell', expand(names[a:a + n_per])))
        n = len(names)
        L.append(_wrap_line(ring, expand(names[:a]) + ['%d*cell' % n_rep] + expand(names[n - b:] if b else [])))
    else:
        L.append(_wrap_line(ring, seq))
    if use:
        L.append('use, sequence=%s;' % ring)
    text = '\n'.join(L) + '\n'
    if path:
        with open(path, 'w', encoding='utf-8', newline='\n') as f:
            f.write(text)
    return text


# ---------------------------------------------------------------------------------------------
# reader
# ---------------------------------------------------------------------------------------------
class MadxError(Exception):
    pass


_FUNCS = {'sqrt': math.sqrt, 'sin': math.sin, 'cos': math.cos, 'tan': math.tan, 'asin': math.asin, 'acos': math.acos, 'atan': math.atan,
          'exp': math.exp, 'log': math.log, 'log10': math.log10, 'abs': abs, 'sinh': math.sinh, 'cosh': math.cosh, 'tanh': math.tanh,
          'floor': math.floor, 'ceil': math.ceil, 'min': min, 'max': max, 'atan2': math.atan2}
_CONSTS = {'pi': math.pi, 'twopi': 2 * math.pi, 'degrad': 180.0 / math.pi, 'raddeg': math.pi / 180.0, 'e': math.e,
           'clight': 299792458.0, 'emass': 0.51099895e-3, 'pmass': 0.93827208816, 'true': 1.0, 'false': 0.0}


def _strip_comments(text: str) -> str:
    text = re.sub(r'/\*.*?\*/', ' ', text, flags=re.S)
    out = []
    for ln in text.split('\n'):
        ln = re.sub(r'(!|//).*$', '', ln)
        out.append(ln)
    return '\n'.join(out)


def _split_top(s: str, sep: str = ',') -> List[str]:
    parts, depth, cur, q = [], 0, [], False
    for ch in s:
        if ch == '"':
            q = not q
        if not q:
            if ch in '({[':
                depth += 1
            elif ch in ')}]':
                depth -= 1
            elif ch == sep and depth == 0:
                parts.append(''.join(cur))
                cur = []
                continue
        cur.append(ch)
    parts.append(''.join(cur))
    return [p.strip() for p in parts if p.strip() != '']


def _statements(text: str) -> List[str]:
    out, cur, q = [], [], False
    depth = 0
    for ch in text:
        if ch == '"':
            q = not q
        if ch == '{' and not q:
            depth += 1
        elif ch == '}' and not q:
            depth -= 1
        if ch == ';' and not q and depth <= 0:
            s = ''.join(cur).strip()
            if s:
                out.append(s)
            cur = []
            depth = 0
            continue
        cur.append(ch)
    s = ''.join(cur).strip()
    if s:
        out.append(s)
    return out


def _auto_statements(text: str) -> List[str]:
    """Split a deck into statements. MAD-X ends a statement with `;`. MAD-8 style decks (no `;`, a statement per line, `&` continues the line) are detected
    (very few `;` compared with the number of lines) and split by line.
    文に分ける。MAD-X は `;` で終わる。`;` がほとんどない deck は MAD-8 流 (1 行が 1 文、行末の `&` で継続) として、行で分ける。"""
    body = _strip_comments(text)
    lines = [ln for ln in body.splitlines() if ln.strip()]
    if body.count(';') * 5 >= len(lines):
        return _statements(body)
    out, cur = [], ''
    for ln in lines:
        s = ln.rstrip()
        if s.endswith('&'):
            cur += s[:-1] + ' '
            continue
        cur += s
        out.extend(_statements(cur))
        cur = ''
    if cur.strip():
        out.extend(_statements(cur))
    return out


class _Eval:
    """Safe expression evaluator for MAD-X expressions (variables are looked up lazily, case-insensitive)."""

    def __init__(self, variables: Dict[str, str]):
        self.raw = variables              # name (lower) -> expression text
        self.cache: Dict[str, float] = {}
        self.busy: set = set()

    def var(self, name: str) -> float:
        n = name.lower()
        if n in _CONSTS and n not in self.raw:
            return _CONSTS[n]
        if n in self.cache:
            return self.cache[n]
        if n not in self.raw:
            raise MadxError('未定義の変数: %s' % name)
        if n in self.busy:
            raise MadxError('変数の循環参照: %s' % name)
        self.busy.add(n)
        try:
            v = self.value(self.raw[n])
        finally:
            self.busy.discard(n)
        self.cache[n] = v
        return v

    def value(self, expr: str) -> float:
        e = expr.strip()
        e = re.sub(r'\^', '**', e)
        e = re.sub(r'(?<=\d)[dD](?=[+-]?\d)', 'e', e)
        try:
            tree = ast.parse(e, mode='eval')
        except SyntaxError as ex:
            raise MadxError('式を解析できない: %s' % expr) from ex
        return float(self._ev(tree.body))

    def _ev(self, n):
        if isinstance(n, ast.Constant) and isinstance(n.value, (int, float)):
            return n.value
        if isinstance(n, ast.Name):
            return self.var(n.id)
        if isinstance(n, ast.BinOp):
            a, b = self._ev(n.left), self._ev(n.right)
            if isinstance(n.op, ast.Add):
                return a + b
            if isinstance(n.op, ast.Sub):
                return a - b
            if isinstance(n.op, ast.Mult):
                return a * b
            if isinstance(n.op, ast.Div):
                return a / b
            if isinstance(n.op, ast.Pow):
                return a ** b
        if isinstance(n, ast.UnaryOp):
            v = self._ev(n.operand)
            if isinstance(n.op, ast.USub):
                return -v
            if isinstance(n.op, ast.UAdd):
                return v
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id.lower() in _FUNCS:
            return _FUNCS[n.func.id.lower()](*[self._ev(a) for a in n.args])
        raise MadxError('許可していない式の要素: %s' % ast.dump(n)[:60])


def _parse_args(s: str):
    """'a=1, b:=2, c={1,2}, d="x", e' -> list of (key, value-text, deferred)"""
    out = []
    for part in _split_top(s):
        m = re.match(r'^([A-Za-z_][A-Za-z0-9_.$]*)\s*(:=|=)\s*(.*)$', part, flags=re.S)
        if m:
            out.append((m.group(1).lower(), m.group(3).strip(), m.group(2) == ':='))
        else:
            out.append((part.strip().lower(), None, False))
    return out


class _Parser:
    def __init__(self):
        self.vars: Dict[str, str] = {}
        self.defs: Dict[str, dict] = {}         # name(lower) -> {'cls': str, 'args': {key: text}, 'order': int}
        self.lines: Dict[str, str] = {}         # name(lower) -> line body text
        self.seqs: Dict[str, dict] = {}         # name(lower) -> {'l': text, 'refer': str, 'members': [(name, args)]}
        self.beam: Dict[str, str] = {}
        self.use: Optional[str] = None
        self.last_line: Optional[str] = None
        self.warnings: List[str] = []
        self._cur_seq: Optional[str] = None
        self.base_dir = '.'

    def read(self, text: str, base_dir: str = '.'):
        self.base_dir = base_dir
        for st in _auto_statements(text):
            self.statement(st)

    # -- statements
    def statement(self, st: str):
        s = st.strip()
        low = s.lower()
        if self._cur_seq is not None:
            if low.startswith('endsequence'):
                self._cur_seq = None
                return
            m = re.match(r'^([A-Za-z_][A-Za-z0-9_.$]*)\s*:\s*(.*)$', s, flags=re.S)
            if m:
                name, rest = m.group(1).lower(), m.group(2)
                cls, _, argtxt = rest.partition(',')
                cls = cls.strip().lower()
                args = {k: v for k, v, _ in _parse_args(argtxt)}
                self.seqs[self._cur_seq]['members'].append((name, cls, args))
                if cls not in self.defs and cls in _KNOWN:
                    pass
                self.defs.setdefault(name, {'cls': cls, 'args': {k: v for k, v in args.items() if k not in ('at', 'from')}, 'order': len(self.defs)})
                self.seqs[self._cur_seq]['members'][-1] = (name, cls, args)
                return
            # 'name, at=...' (reference to an element already defined)
            m = re.match(r'^([A-Za-z_][A-Za-z0-9_.$]*)\s*,\s*(.*)$', s, flags=re.S)
            if m:
                name = m.group(1).lower()
                args = {k: v for k, v, _ in _parse_args(m.group(2))}
                self.seqs[self._cur_seq]['members'].append((name, None, args))
                return
            return
        m = re.match(r'^(?:const\s+)?(?:real\s+|int\s+)?(?:const\s+)?([A-Za-z_][A-Za-z0-9_.$]*)\s*(:=|=)\s*(.*)$', s, flags=re.S)
        if m and ':' not in m.group(1):
            self.vars[m.group(1).lower()] = m.group(3).strip()
            return
        m = re.match(r'^([A-Za-z_][A-Za-z0-9_.$]*)\s*:\s*(.*)$', s, flags=re.S)
        if m:
            name, rest = m.group(1).lower(), m.group(2).strip()
            mconst = re.match(r'^(constant|parameter|real|const)\s*=\s*(.*)$', rest, flags=re.S | re.I)       # MAD-8: `LQ25: CONSTANT = 0.25`
            if mconst:
                self.vars[name] = mconst.group(2).strip()
                return
            cls, _, argtxt = rest.partition(',')
            cls = cls.strip().lower()
            if cls.startswith('line'):
                mm = re.match(r'^line\s*=\s*\((.*)\)\s*$', rest.strip(), flags=re.S | re.I)
                if not mm:
                    raise MadxError('line の書き方を解析できない: %s' % s[:80])
                self.lines[name] = mm.group(1)
                self.last_line = name
            elif cls.startswith('sequence'):
                args = {k: v for k, v, _ in _parse_args(rest.partition(',')[2])}
                self.seqs[name] = {'l': args.get('l'), 'refer': (args.get('refer') or 'centre').lower(), 'members': []}
                self._cur_seq = name
            else:
                args = {k: v for k, v, _ in _parse_args(argtxt)}
                self.defs[name] = {'cls': cls, 'args': args, 'order': len(self.defs)}
            return
        mc = re.match(r'^([A-Za-z_][A-Za-z0-9_]*)\s*(?:,|\s)\s*(.*)$', s, flags=re.S)
        cmd, rest = (mc.group(1), mc.group(2)) if mc else (s, '')
        cmd = cmd.strip().lower()
        if cmd == 'beam':
            for k, v, _ in _parse_args(rest):
                self.beam[k] = v
        elif cmd == 'use':
            args = {k: v for k, v, _ in _parse_args(rest)}
            bare = [k for k, v, _ in _parse_args(rest) if v is None]          # MAD-8: `use name` (key=value なし)
            self.use = (args.get('sequence') or args.get('period') or (bare[0] if bare else '')).strip().lower() or self.use
        elif cmd == 'call':
            args = {k: v for k, v, _ in _parse_args(rest)}
            fn = (args.get('file') or '').strip().strip('"').strip("'")
            if not fn:                                                          # MAD-8: `call, "file"` / `call "file"`
                mq = re.search(r'"([^"]+)"', rest) or re.search(r"'([^']+)'", rest)
                fn = mq.group(1) if mq else ''
            if fn:
                p = fn if os.path.isabs(fn) else os.path.join(self.base_dir, fn)
                if os.path.exists(p):
                    self.read(open(p, encoding='utf-8', errors='replace').read(), os.path.dirname(os.path.abspath(p)))
                else:
                    self.warnings.append('call, file=%s が見つからない' % fn)
        elif cmd in ('title', 'option', 'twiss', 'select', 'value', 'stop', 'return', 'exit', 'survey', 'match', 'ptc_create_universe', 'ptc_create_layout',
                     'ptc_twiss', 'ptc_end', 'track', 'run', 'start', 'endtrack', 'save', 'seqedit', 'install', 'remove', 'flatten', 'cycle', 'assign',
                     'print', 'show', 'system', 'plot', 'resplot', 'setplot', 'endmatch', 'vary', 'constraint', 'global', 'jacobian', 'lmdif', 'simplex',
                     'migrad', 'bend_fringe', 'set', 'emit', 'ealign', 'eoption', 'efcomp', 'error', 'readtable', 'write', 'create', 'usekick', 'usemonitor'):
            return
        else:
            self.warnings.append('読み飛ばした命令: %s' % cmd[:30])


_KNOWN = {'marker', 'drift', 'sbend', 'rbend', 'quadrupole', 'sextupole', 'octupole', 'multipole', 'rfcavity', 'monitor', 'hmonitor', 'vmonitor',
          'instrument', 'placeholder', 'collimator', 'rcollimator', 'ecollimator', 'hkicker', 'vkicker', 'kicker', 'tkicker', 'solenoid', 'rfmultipole',
          'elseparator', 'beambeam', 'matrix', 'translation', 'srotation', 'yrotation', 'xrotation', 'dipedge', 'nllens', 'crabcavity', 'twcavity',
          'decapole', 'dodecapole'}


_ALIAS = {k[:8]: k for k in _KNOWN if len(k) > 8}


def _resolve(p: _Parser, ev: _Eval, name: str, seen=None):
    """Follow the inheritance chain: returns (base class, merged args)."""
    seen = seen or set()
    d = p.defs.get(name)
    if d is None:
        return None, {}
    if name in seen:
        raise MadxError('要素の継承の循環: %s' % name)
    seen = seen | {name}
    cls = _ALIAS.get(d['cls'], d['cls'])           # MAD-8 の 8 文字に切ったクラス名 (QUADRUPO など)
    if cls in _KNOWN:
        return cls, dict(d['args'])
    base, args = _resolve(p, ev, cls, seen)
    if base is None:
        return cls, dict(d['args'])
    merged = dict(args)
    merged.update(d['args'])
    return base, merged


def _elem_from(p: _Parser, ev: _Eval, name: str, warns: List[str]) -> Elem:
    cls, a = _resolve(p, ev, name)
    if cls is None:
        raise MadxError('未定義の要素: %s' % name)

    def num(key, default=0.0):
        v = a.get(key)
        if v is None:
            return default
        return ev.value(v)

    def arr(key):
        v = a.get(key)
        if v is None:
            return []
        s = v.strip()
        if s.startswith('{'):
            s = s[1:-1]
        return [ev.value(x) for x in _split_top(s)]

    L = num('l')
    disp = name
    if cls in ('marker', 'placeholder', 'instrument', 'beambeam', 'translation', 'srotation', 'yrotation', 'xrotation', 'dipedge', 'nllens', 'matrix'):
        if cls in ('srotation', 'translation', 'yrotation', 'xrotation', 'matrix', 'nllens'):
            warns.append('要素 %s (%s) はマーカーにした' % (disp, cls))
        return Elem('marker', disp, 0.0)
    if cls == 'drift':
        return Elem('drift', disp, L)
    if cls in ('monitor', 'hmonitor', 'vmonitor'):
        return Elem('monitor', disp, L)
    if cls in ('collimator', 'rcollimator', 'ecollimator', 'hkicker', 'vkicker', 'kicker', 'tkicker', 'elseparator', 'crabcavity', 'twcavity', 'solenoid', 'rfmultipole'):
        warns.append('要素 %s (%s) は%sにした (kick・場は入れない)' % (disp, cls, 'ドリフト' if L > 0 else 'マーカー'))
        return Elem('drift' if L > 0 else 'marker', disp, L)
    tilt = num('tilt')
    if tilt:
        warns.append('要素 %s: tilt = %g は入れていない' % (disp, tilt))
    if cls == 'quadrupole':
        if num('k1s'):
            warns.append('要素 %s: k1s (スキュー) は入れていない' % disp)
        if L == 0.0 and num('k1') != 0.0:
            return Elem('mult', disp, 0.0, {'knl': [0.0, num('k1')]})
        return Elem('quad', disp, L, {'k1': num('k1')})
    if cls in ('sbend', 'rbend'):
        ang = num('angle')
        e1, e2 = num('e1'), num('e2')
        if cls == 'rbend':
            # 矩形磁石: l は直線の長さ。扇形にすると、弧の長さ = l (angle/2)/sin(angle/2)、端の角 = angle/2 + e
            if abs(ang) > 1e-15:
                L = L * (ang / 2.0) / math.sin(ang / 2.0)
            e1 += ang / 2.0
            e2 += ang / 2.0
        k2 = num('k2')
        if num('k1s') or num('k2s'):
            warns.append('要素 %s: スキュー成分は入れていない' % disp)
        fint = a.get('fint')
        pp = {'angle': ang, 'k1': num('k1'), 'k2': k2, 'e1': e1, 'e2': e2, 'hgap': num('hgap'),
              'fint': ev.value(fint) if fint is not None else 0.0}
        if num('hgap') and fint is None:
            pp['fint'] = 0.0
        if num('kick') or num('hkick'):
            warns.append('要素 %s: BEND の kick は入れていない' % disp)
        return Elem('bend', disp, L, pp)
    if cls == 'sextupole':
        if L == 0.0:
            return Elem('mult', disp, 0.0, {'knl': [0.0, 0.0, num('k2l', num('k2'))]})
        return Elem('sext', disp, L, {'k2': num('k2')})
    if cls == 'octupole':
        if L == 0.0:
            return Elem('mult', disp, 0.0, {'knl': [0.0, 0.0, 0.0, num('k3l', num('k3'))]})
        return Elem('oct', disp, L, {'k3': num('k3')})
    if cls in ('decapole', 'dodecapole'):
        warns.append('要素 %s (%s) は未対応。%s にした' % (disp, cls, 'ドリフト' if L > 0 else 'マーカー'))
        return Elem('drift' if L > 0 else 'marker', disp, L)
    if cls == 'multipole':
        return Elem('mult', disp, 0.0, {'knl': arr('knl'), 'ksl': arr('ksl')})
    if cls == 'rfcavity':
        return Elem('cavity', disp, L, {'volt': num('volt') * 1e6, 'freq': num('freq') * 1e6, 'phi': (num('lag') - 0.5) * 2 * math.pi, 'harm': int(num('harmon'))})
    warns.append('要素 %s: 未対応のクラス %s。%s にした' % (disp, cls, 'ドリフト' if L > 0 else 'マーカー'))
    return Elem('drift' if L > 0 else 'marker', disp, L)


def _expand_line(p: _Parser, body: str, depth: int = 0, rev: bool = False, stack=()) -> List[str]:
    """Expand a line body into the list of element names (lower case)."""
    if depth > 50:
        raise MadxError('line の入れ子が深すぎる')
    out: List[str] = []
    for tok in _split_top(body):
        t = tok.strip()
        rep = 1
        neg = False
        m = re.match(r'^(\d+)\s*\*\s*(.*)$', t, flags=re.S)
        if m:
            rep, t = int(m.group(1)), m.group(2).strip()
        else:
            m = re.match(r'^(.*?)\s*\*\s*(\d+)$', t, flags=re.S)
            if m:
                t, rep = m.group(1).strip(), int(m.group(2))
        if t.startswith('-'):
            neg, t = True, t[1:].strip()
        if t.startswith('(') and t.endswith(')'):
            sub = _expand_line(p, t[1:-1], depth + 1, False, stack)
        else:
            n = t.lower()
            if n in p.lines:
                if n in stack:
                    raise MadxError('line の循環参照: %s' % n)
                sub = _expand_line(p, p.lines[n], depth + 1, False, stack + (n,))
            elif n in p.defs:
                sub = [n]
            else:
                raise MadxError('line の中の未定義の名前: %s' % t)
        if neg:
            sub = list(reversed(sub))
        out.extend(sub * rep)
    return out


def _sequence_elems(p: _Parser, ev: _Eval, name: str, warns: List[str]) -> List[Elem]:
    seq = p.seqs[name]
    items = []
    for (en, cls, args) in seq['members']:
        el = _elem_from(p, ev, en, warns)
        at = ev.value(args['at']) if 'at' in args else None
        if at is None:
            continue
        if 'from' in args:
            fr = args['from'].strip().lower()
            ref = next((it for it in items if it['name'] == fr), None)
            if ref is None:
                raise MadxError('sequence %s: from=%s が見つからない' % (name, fr))
            at += ref['at']
        items.append({'name': en, 'el': el, 'at': at})
    refer = seq['refer']
    out: List[Elem] = []
    pos = 0.0
    total = ev.value(seq['l']) if seq.get('l') else None
    items.sort(key=lambda it: it['at'])
    for it in items:
        el = it['el']
        if refer == 'entry':
            s0 = it['at']
        elif refer == 'exit':
            s0 = it['at'] - el.L
        else:
            s0 = it['at'] - el.L / 2.0
        gap = s0 - pos
        if gap > 1e-9:
            out.append(Elem('drift', 'D_%d' % len(out), gap))
        elif gap < -1e-6:
            warns.append('sequence %s: 要素 %s が前の要素と %.3g m 重なっている' % (name, el.name, -gap))
        out.append(el)
        pos = s0 + el.L
    if total is not None and total - pos > 1e-9:
        out.append(Elem('drift', 'D_end', total - pos))
    return out


def read_madx(source: str, line: Optional[str] = None, is_text: bool = False, base_dir: Optional[str] = None) -> LatticeData:
    """Read a MAD-X deck (file path or text). `line`: name of the line / sequence to expand (default: the one given by `use`, else the last line).
    MAD-X の deck を読む (ファイルのパスか、is_text=True なら文字列)。line: 展開するライン・シーケンスの名前 (省略すると `use` のもの、なければ最後のライン)。"""
    if is_text:
        text, base = source, base_dir or '.'
    else:
        with open(source, encoding='utf-8', errors='replace') as f:
            text = f.read()
        base = os.path.dirname(os.path.abspath(source))
    p = _Parser()
    p.read(text, base)
    ev = _Eval(p.vars)
    name = (line or p.use or '').lower()
    if not name:
        name = p.last_line or (list(p.seqs)[-1] if p.seqs else '')
    if not name:
        raise MadxError('展開する line・sequence が見つからない (line= で名前を指定する)')
    warns = list(p.warnings)
    if name in p.lines:
        names = _expand_line(p, p.lines[name], 0, False, (name,))
        cache: Dict[str, Elem] = {}
        elems: List[Elem] = []
        for n in names:
            if n not in cache:
                cache[n] = _elem_from(p, ev, n, warns)
            e = cache[n]
            elems.append(Elem(e.kind, e.name, e.L, dict(e.p)))
    elif name in p.seqs:
        elems = _sequence_elems(p, ev, name, warns)
    else:
        raise MadxError('line・sequence %s が定義されていない' % name)
    data = LatticeData(name=name, elements=elems, kdef='lin', warnings=warns)
    b = p.beam
    try:
        if 'pc' in b:
            data.momentum_eV = ev.value(b['pc']) * 1e9
        elif 'energy' in b:
            data.momentum_eV = momentum_from_energy(ev.value(b['energy']) * 1e9)
        elif 'gamma' in b:
            g = ev.value(b['gamma'])
            data.momentum_eV = M_ELECTRON_EV * math.sqrt(max(g * g - 1.0, 0.0))
    except MadxError as ex:
        warns.append('beam の読み取りに失敗: %s' % ex)
    pt = (b.get('particle') or 'electron').strip().strip('"').lower()
    data.particle = pt
    if pt not in ('electron', 'positron'):
        warns.append('粒子 %s: 運動量の換算は電子の質量で行う (未確認)' % pt)
    return data
