# -*- coding: utf-8 -*-
"""Ocelot lattice (a Python file): writer and reader (for `ImportLattice[]` / `ExportLattice[]`, `pysad.latticeio`).
Ocelot のラティス (Python のファイル) の書き出し (`write_ocelot`) と読み込み (`read_ocelot`)。

書き出し: `from ocelot import *`、`E_TOT` (全エネルギー [GeV])、要素の定義 `qf = Quadrupole(l=0.3, k1=2.33, eid='QF')` (同じ内容は 1 回)、
  周期が見つかれば `cell = (...)` と `ring = (ORIGIN, 24*cell)`、最後に `lat = MagneticLattice(ring)`。
  対応: Drift・Quadrupole・SBend (angle・k1・k2・e1・e2・gap・fint)・Sextupole・Octupole・Multipole (薄い)・Cavity・Marker・Monitor。
読み込み: **ファイルを実行しない**。`ast` で、`name = Class(キーワード引数)` の定義、`name = (a, b, 2*c)` の並び (タプル・リスト・`n*seq`・`+`)、
  数値の変数 (`E_TOT = 3.0`、`pi`)、`lat = MagneticLattice(seq)` だけを解釈する (許可した要素のクラスだけ。それ以外の文は警告して無視する)。

単位 (Ocelot 24.12 のコンストラクタで確認): k1 [1/m²]・k2 [1/m³] は局所の強さ、angle・e1・e2 [rad]、`gap` は全ギャップ [m]、Cavity の `v` [GV]・`phi` [度]・`freq` [Hz]。
BEND の K1 の定義は 'lin' (B' 一様) と仮定する (未確認)。Multipole の `kn` の規約・RBend の長さ・端の角は未確認 (警告を出す)。
RF の位相: Ocelot の Cavity の `phi` は、電圧の山からの角度 [度] (phi = 0 で V だけ加速)。SAD は δ += V/(p0 c) sin(k z − φ) (φ = 0 は加速なし) なので、phi = 90° + φ。
  Ocelot 24.12 の track で、φ = 0.1 (phi = 95.7296°) の Δp が SAD と 7 桁一致。phi がちょうど 90° (φ = 0) の Cavity は、Ocelot 24.12 の track が NaN を返す
  (行列は有限)。書き出しのときに警告を出す。
限界・未確認は docs/37_lattice_io.md。
"""
from __future__ import annotations

import ast
import math
import re
from typing import Dict, List, Optional

from .lio_model import Elem, LatticeData, find_period, momentum_from_energy

_CTORS = {'Drift', 'Quadrupole', 'SBend', 'RBend', 'Bend', 'Sextupole', 'Octupole', 'Multipole', 'Cavity', 'Marker', 'Monitor', 'Hcor', 'Vcor', 'Solenoid',
          'Undulator', 'Matrix', 'UnknownElement', 'Aperture', 'Edge', 'TDCavity', 'TWCavity', 'XYQuadrupole', 'Coil', 'Septum', 'Pulse'}


def _num(x: float) -> str:
    if x == 0:
        return '0'
    s = repr(float(x))
    return s[:-2] if s.endswith('.0') else s


def _var(nm: str, used: Dict[str, object], key) -> str:
    base = 'e_' + re.sub(r'[^A-Za-z0-9_]', '_', nm).lower()
    cand, i = base, 1
    while cand in used and used[cand] != key:
        i += 1
        cand = '%s_%d' % (base, i)
    used[cand] = key
    return cand


def write_ocelot(data: LatticeData, path: Optional[str] = None, periods: bool = True) -> str:
    """Write an Ocelot lattice (Python file). Returns the text (and writes it to `path` if given)."""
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
        v = _var(e.name, used, k)
        eid = repr(e.name.encode('ascii', 'replace').decode('ascii'))
        p = e.p
        names = [v]
        if e.kind == 'drift':
            defs.append("%s = Drift(l=%s, eid=%s)" % (v, _num(e.L), eid))
        elif e.kind == 'quad':
            defs.append("%s = Quadrupole(l=%s, k1=%s, eid=%s)" % (v, _num(e.L), _num(p.get('k1', 0.0)), eid))
        elif e.kind == 'bend':
            parts = ['l=%s' % _num(e.L), 'angle=%s' % _num(p.get('angle', 0.0))]
            for key in ('k1', 'k2', 'e1', 'e2'):
                if p.get(key):
                    parts.append('%s=%s' % (key, _num(p[key])))
            if p.get('hgap'):
                parts.append('gap=%s' % _num(2.0 * p['hgap']))
                parts.append('fint=%s' % _num(p.get('fint', 0.0) or 0.0))
            defs.append("%s = SBend(%s, eid=%s)" % (v, ', '.join(parts), eid))
        elif e.kind == 'sext':
            defs.append("%s = Sextupole(l=%s, k2=%s, eid=%s)" % (v, _num(e.L), _num(p.get('k2', 0.0)), eid))
        elif e.kind == 'oct':
            defs.append("%s = Octupole(l=%s, k3=%s, eid=%s)" % (v, _num(e.L), _num(p.get('k3', 0.0)), eid))
        elif e.kind == 'mult':
            names = []
            if e.L > 0:
                dn = v + '_l'
                defs.append("%s = Drift(l=%s, eid=%s)" % (dn, _num(e.L), repr(e.name + '_L')))
                names.append(dn)
            knl = list(p.get('knl') or [])
            if any(knl[1:]):
                defs.append("%s = Multipole(kn=[%s], eid=%s)" % (v, ', '.join(_num(x) for x in knl), eid))
            else:
                defs.append("%s = Marker(eid=%s)" % (v, eid))
            names.append(v)
        elif e.kind == 'cavity' and e.L <= 0:
            defs.append("%s = Marker(eid=%s)" % (v, eid))
            msg = 'RF 空洞 %s は L=0。Ocelot の Cavity は長さ 0 を扱えない (0 で割る) ので、マーカーにした (線形の光学には影響しない)' % e.name
            if msg not in data.warnings:
                data.warnings.append(msg)
        elif e.kind == 'cavity':
            ph_oc = 90.0 + math.degrees(p.get('phi') or 0.0)          # Ocelot の phi は山からの角度。SAD の φ = 0 (加速なし) は 90°
            if abs(math.cos(math.radians(ph_oc))) < 1e-12:
                msg = 'RF 空洞 %s は加速なしの位相 (Ocelot の phi = 90°)。Ocelot 24.12 の track は、この位相の Cavity で NaN を返す (行列・twiss は有限)' % e.name
                if msg not in data.warnings:
                    data.warnings.append(msg)
            defs.append("%s = Cavity(l=%s, v=%s, phi=%s, freq=%s, eid=%s)" % (v, _num(e.L), _num(p.get('volt', 0.0) * 1e-9), _num(ph_oc),
                                                                              _num(p.get('freq', 0.0)), eid))
        elif e.kind == 'monitor':
            defs.append("%s = Monitor(l=%s, eid=%s)" % (v, _num(e.L), eid))
        else:
            defs.append("%s = Marker(eid=%s)" % (v, eid))
        by_key[k] = names
        seq.append(names)
    out = ['# Ocelot lattice written by pysad (pysad.lio_ocelot)',
           '# source lattice: %s, circumference %.6f m, %d elements' % (nm_ascii, data.length, len(data.elements))]
    if data.kdef == 'log':
        out.append("# BEND k1: converted from the SAD definition (log) to the uniform-B' one, with k2 = -h*k1 added to the body")
    if data.warnings:
        out.append('# %d conversion warning(s): see the return value of export_lattice()' % len(data.warnings))
    out.append('from ocelot import *')
    out.append('')
    if data.momentum_eV:
        out.append('E_TOT = %s   # total energy [GeV]' % _num(data.energy_eV() * 1e-9))
        out.append('')
    out.extend(defs)
    out.append('')
    per = find_period(data.elements) if periods else None

    def tup(items):
        return '(' + ', '.join(items) + (',' if len(items) == 1 else '') + ')'
    if per:
        a, n_per, n_rep, b = per
        n = len(data.elements)
        cell = [x for ns in seq[a:a + n_per] for x in ns]
        pre = [x for ns in seq[:a] for x in ns]
        suf = [x for ns in seq[n - b:] for x in ns] if b else []
        out.append('cell = ' + tup(cell))
        parts = ([tup(pre)] if pre else []) + ['%d * cell' % n_rep] + ([tup(suf)] if suf else [])
        out.append('ring = ' + ' + '.join(parts))
    else:
        out.append('ring = ' + tup([x for ns in seq for x in ns]))
    out.append('lat = MagneticLattice(ring)')
    text = '\n'.join(out) + '\n'
    if path:
        with open(path, 'w', encoding='utf-8', newline='\n') as f:
            f.write(text)
    return text


# ---------------------------------------------------------------------------------------------
# reader (no execution: ast only)
# ---------------------------------------------------------------------------------------------
class OcelotError(Exception):
    pass


class _Reader:
    def __init__(self):
        self.nums: Dict[str, float] = {'pi': math.pi}
        self.elems: Dict[str, Elem] = {}
        self.seqs: Dict[str, List[str]] = {}
        self.lat_seq: Optional[List[str]] = None
        self.warns: List[str] = []
        self.energy_gev: Optional[float] = None

    def ev(self, n):
        """Evaluate a number / list expression."""
        if isinstance(n, ast.Constant) and isinstance(n.value, (int, float)):
            return float(n.value)
        if isinstance(n, ast.Name):
            if n.id in self.nums:
                return self.nums[n.id]
            raise OcelotError('未定義の数値の変数: %s' % n.id)
        if isinstance(n, ast.Attribute) and n.attr in ('pi',):
            return math.pi
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.USub, ast.UAdd)):
            v = self.ev(n.operand)
            return -v if isinstance(n.op, ast.USub) else v
        if isinstance(n, ast.BinOp):
            a, b = self.ev(n.left), self.ev(n.right)
            ops = {ast.Add: lambda x, y: x + y, ast.Sub: lambda x, y: x - y, ast.Mult: lambda x, y: x * y, ast.Div: lambda x, y: x / y, ast.Pow: lambda x, y: x ** y}
            if type(n.op) in ops:
                return ops[type(n.op)](a, b)
        if isinstance(n, (ast.List, ast.Tuple)):
            return [self.ev(x) for x in n.elts]
        raise OcelotError('許可していない式: %s' % ast.dump(n)[:60])

    def seq(self, n) -> List[str]:
        """Evaluate a sequence expression into a list of element variable names."""
        if isinstance(n, (ast.Tuple, ast.List)):
            out: List[str] = []
            for x in n.elts:
                out.extend(self.seq(x) if not (isinstance(x, ast.Name) and x.id in self.elems) else [x.id])
            return out
        if isinstance(n, ast.Name):
            if n.id in self.elems:
                return [n.id]
            if n.id in self.seqs:
                return list(self.seqs[n.id])
            raise OcelotError('未定義の名前: %s' % n.id)
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Add):
            return self.seq(n.left) + self.seq(n.right)
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Mult):
            for a, b in ((n.left, n.right), (n.right, n.left)):
                try:
                    k = int(self.ev(a))
                except OcelotError:
                    continue
                return self.seq(b) * k
        raise OcelotError('並びの式を解析できない: %s' % ast.dump(n)[:60])

    def element(self, var: str, call: ast.Call):
        ctor = call.func.id
        kw = {k.arg: k.value for k in call.keywords if k.arg}
        pos = list(call.args)

        def num(key, default=0.0, idx=None):
            if key in kw:
                return self.ev(kw[key])
            if idx is not None and len(pos) > idx:
                return self.ev(pos[idx])
            return default
        eid = var
        if 'eid' in kw and isinstance(kw['eid'], ast.Constant):
            eid = str(kw['eid'].value)
        L = num('l', 0.0, 0)
        w = self.warns
        if ctor == 'Drift':
            e = Elem('drift', eid, L)
        elif ctor == 'Quadrupole':
            if num('tilt'):
                w.append('要素 %s: tilt は入れていない' % eid)
            e = Elem('quad', eid, L, {'k1': num('k1', 0.0, 1)})
        elif ctor in ('SBend', 'Bend', 'RBend'):
            ang = num('angle', 0.0, 1)
            e1, e2 = (kw['e1'] if 'e1' in kw else None), (kw['e2'] if 'e2' in kw else None)
            e1v = self.ev(e1) if e1 is not None and not (isinstance(e1, ast.Constant) and e1.value is None) else 0.0
            e2v = self.ev(e2) if e2 is not None and not (isinstance(e2, ast.Constant) and e2.value is None) else 0.0
            if ctor == 'RBend':
                e1v += ang / 2.0
                e2v += ang / 2.0
                w.append('要素 %s: RBend は、扇形の端の角 = angle/2 + e として読んだ (長さの扱いは未確認)' % eid)
            if num('tilt'):
                w.append('要素 %s: tilt は入れていない' % eid)
            gap = num('gap')
            e = Elem('bend', eid, L, {'angle': ang, 'k1': num('k1'), 'k2': num('k2'), 'e1': e1v, 'e2': e2v, 'hgap': gap / 2.0, 'fint': num('fint')})
        elif ctor == 'Sextupole':
            e = Elem('sext', eid, L, {'k2': num('k2', 0.0, 1)})
        elif ctor == 'Octupole':
            e = Elem('oct', eid, L, {'k3': num('k3', 0.0, 1)})
        elif ctor == 'Multipole':
            kn = self.ev(kw['kn']) if 'kn' in kw else (self.ev(pos[0]) if pos else [])
            kn = kn if isinstance(kn, list) else [kn]
            w.append('要素 %s: Multipole の kn の規約 (MAD-X の knl と同じとした) は未確認' % eid)
            e = Elem('mult', eid, 0.0, {'knl': [float(x) for x in kn]})
        elif ctor in ('Cavity', 'TWCavity', 'TDCavity'):
            if ctor != 'Cavity':
                w.append('要素 %s: %s を RF 空洞として読んだ (位相の規約は Cavity と同じとした。未確認)' % (eid, ctor))
            e = Elem('cavity', eid, L, {'volt': num('v') * 1e9, 'freq': num('freq'), 'phi': math.radians(num('phi') - 90.0)})      # phi = 90° + φ
        elif ctor == 'Monitor':
            e = Elem('monitor', eid, L)
        elif ctor == 'Marker':
            e = Elem('marker', eid, 0.0)
        else:
            w.append('要素 %s (%s) は%sにした' % (eid, ctor, 'ドリフト' if L > 0 else 'マーカー'))
            e = Elem('drift' if L > 0 else 'marker', eid, L)
        self.elems[var] = e

    def statement(self, st):
        if isinstance(st, (ast.Import, ast.ImportFrom)):
            return
        if isinstance(st, ast.Expr) and isinstance(st.value, ast.Constant):
            return
        if isinstance(st, ast.Assign) and len(st.targets) == 1 and isinstance(st.targets[0], ast.Name):
            var, val = st.targets[0].id, st.value
            try:
                if isinstance(val, ast.Call) and isinstance(val.func, ast.Name):
                    fn = val.func.id
                    if fn in _CTORS:
                        self.element(var, val)
                        return
                    if fn == 'MagneticLattice':
                        self.lat_seq = self.seq(val.args[0]) if val.args else None
                        self.seqs[var] = list(self.lat_seq or [])
                        return
                    self.warns.append('許可していない呼び出し %s() は読み飛ばした' % fn)
                    return
                try:
                    self.nums[var] = self.ev(val) if not isinstance(val, (ast.Tuple, ast.List)) else None
                    if self.nums[var] is None:
                        del self.nums[var]
                        raise OcelotError('seq')
                    if var in ('E_TOT', 'E', 'energy', 'ENERGY'):
                        self.energy_gev = self.nums[var]
                    return
                except OcelotError:
                    pass
                self.seqs[var] = self.seq(val)
            except OcelotError as ex:
                self.warns.append('%s の文を読み飛ばした: %s' % (var, ex))
            return
        self.warns.append('許可していない文は読み飛ばした (%s)' % type(st).__name__)


def read_ocelot(source: str, sequence: Optional[str] = None, is_text: bool = False) -> LatticeData:
    """Read an Ocelot lattice file without executing it. `sequence`: variable name of the sequence to use (default: the one given to MagneticLattice, else `cell`/`ring`/`lat`).
    Ocelot のラティスのファイルを、実行せずに読む。sequence: 使う並びの変数名 (省略すると MagneticLattice に渡したもの、なければ ring・cell・lat の順)。"""
    if is_text:
        text = source
    else:
        with open(source, encoding='utf-8', errors='replace') as f:
            text = f.read()
    try:
        tree = ast.parse(text)
    except SyntaxError as ex:
        raise OcelotError('Python の構文エラー: %s' % ex) from ex
    r = _Reader()
    for st in tree.body:
        r.statement(st)
    names = None
    if sequence:
        names = r.seqs.get(sequence)
    elif r.lat_seq:
        names = r.lat_seq
    else:
        for k in ('ring', 'cell', 'lat', 'lattice'):
            if k in r.seqs:
                names = r.seqs[k]
                break
    if not names:
        raise OcelotError('並び (MagneticLattice に渡したもの・ring・cell) が見つからない')
    elems = [Elem(r.elems[n].kind, r.elems[n].name, r.elems[n].L, dict(r.elems[n].p)) for n in names]
    out = LatticeData(name=sequence or 'ring', elements=elems, kdef='lin', warnings=r.warns)
    if r.energy_gev:
        out.set_energy_eV(r.energy_gev * 1e9)
    return out
