# -*- coding: utf-8 -*-
"""AT (Accelerator Toolbox: Matlab AT and pyAT) lattice: writer and reader of `.m`, `.json` and `.mat` (for `ImportLattice[]` / `ExportLattice[]`).
AT (Matlab 版・pyAT) のラティスの書き出し (`write_at`) と読み込み (`read_at`)。拡張子で形式を決める。
  .m     Matlab の関数 `function ring = name()` の中に `atquadrupole('QF', 0.3, 2.33)` などを並べた text (pyAT の save_m と同じ形)。Matlab 版 AT で実行して使う
  .json  pyAT の JSON (`{"atjson": 1, "properties": {...}, "elements": [...]}`)
  .mat   Matlab の変数 `RING` (要素の構造体の cell 配列。先頭は RingParam)。scipy が要る

規約 (pyAT 0.9.0 と Matlab AT 2.6 で確認): PolynomB[n] = k_n / n! (四極 k1 = PolynomB[1]、六極 K2 = 2 PolynomB[2]、八極 k3 = 6 PolynomB[3])、
  BEND は BendingAngle・EntranceAngle・ExitAngle [rad] (MAD-X の angle・e1・e2 と同じ)、FullGap = 2 hgap、FringeInt1・FringeInt2 = fint、
  RF は Voltage [V]・Frequency [Hz]・HarmNumber・Energy [eV]・TimeLag [m] (AT は δ += −V/E sin(2π f (ct − TimeLag)/c)、ct は遅れが正。SAD は δ += V/(p0 c) sin(k z − φ)、z = −ct は先行が正。
  同じ kick にするには TimeLag = −(φ/2π) c/f。φ = 0 は TimeLag = 0。pyAT 0.9.0 の RFCavity で φ = 0.1 の Δδ が SAD と 7 桁一致)。
  Energy は全エネルギー [eV] (電子)。積分は 4 次の対称積分 (PassMethod = StrMPoleSymplectic4Pass など) で、刻み数 NumIntSteps (既定 10) を細かくすると、
  解析的な行列の方式 (MAD-X・pysad) との差が減る (FODO のチューンで 刻み 10: 3e-6、100: 5e-10)。
限界・未確認は docs/37_lattice_io.md。
"""
from __future__ import annotations

import json
import math
import os
import re
from typing import Dict, List, Optional

from .lio_model import Elem, LatticeData, find_period, momentum_from_energy

C_LIGHT = 299792458.0
_PARTICLE = {'name': 'relativistic', 'rest_energy': 0.0, 'charge': -1.0}


def _matname(path: str) -> str:
    n = re.sub(r'[^A-Za-z0-9_]', '_', os.path.splitext(os.path.basename(path))[0]) or 'ring'
    return n if re.match(r'[A-Za-z]', n) else 'r_' + n


# ---------------------------------------------------------------------------------------------
# LatticeData -> AT element dictionaries
# ---------------------------------------------------------------------------------------------
def _poly(vals: Dict[int, float], n: int) -> List[float]:
    out = [0.0] * (n + 1)
    for i, v in vals.items():
        out[i] = float(v)
    return out


def to_at_elements(data: LatticeData, steps: int = 10, exact: bool = False):
    """Return (list of AT element dicts, energy [eV], circumference [m]). exact=True: BEND の PassMethod を ExactSectorBendPass にする。"""
    E = data.energy_eV() or 0.0
    C = data.length
    out = []
    for e in data.elements:
        p = e.p
        d: Dict[str, object] = {'FamName': e.name, 'Length': float(e.L)}
        if e.kind == 'drift':
            d.update(PassMethod='DriftPass', Class='Drift')
        elif e.kind == 'quad':
            k1 = float(p.get('k1', 0.0))
            d.update(PassMethod='StrMPoleSymplectic4Pass', MaxOrder=1, NumIntSteps=steps, PolynomA=[0.0, 0.0], PolynomB=[0.0, k1], K=k1, Class='Quadrupole')
        elif e.kind == 'bend':
            k1, k2 = float(p.get('k1', 0.0)), float(p.get('k2', 0.0))
            order = 2 if k2 else 1
            pb = [0.0, k1] + ([k2 / 2.0] if k2 else [])
            d.update(PassMethod='ExactSectorBendPass' if exact else 'BndMPoleSymplectic4Pass', BendingAngle=float(p.get('angle', 0.0)), EntranceAngle=float(p.get('e1', 0.0)),
                     ExitAngle=float(p.get('e2', 0.0)))
            if p.get('hgap'):
                d.update(FringeInt1=float(p.get('fint', 0.0) or 0.0), FringeInt2=float(p.get('fint', 0.0) or 0.0), FullGap=2.0 * float(p['hgap']))
            d.update(MaxOrder=order, NumIntSteps=steps, PolynomA=[0.0] * (order + 1), PolynomB=pb, K=k1, Class='Bend')
        elif e.kind == 'sext':
            d.update(PassMethod='StrMPoleSymplectic4Pass', MaxOrder=2, NumIntSteps=steps, PolynomA=[0.0] * 3, PolynomB=[0.0, 0.0, float(p.get('k2', 0.0)) / 2.0],
                     Class='Sextupole')
        elif e.kind == 'oct':
            d.update(PassMethod='StrMPoleSymplectic4Pass', MaxOrder=3, NumIntSteps=steps, PolynomA=[0.0] * 4,
                     PolynomB=[0.0, 0.0, 0.0, float(p.get('k3', 0.0)) / 6.0], Class='Octupole')
        elif e.kind == 'mult':
            knl, ksl = list(p.get('knl') or []), list(p.get('ksl') or [])
            n = max(len(knl), len(ksl), 1) - 1
            pb = [(knl[i] if i < len(knl) else 0.0) / math.factorial(i) for i in range(n + 1)]
            pa = [(ksl[i] if i < len(ksl) else 0.0) / math.factorial(i) for i in range(n + 1)]
            if e.L > 0:
                out.append({'FamName': e.name + '_L', 'Length': float(e.L), 'PassMethod': 'DriftPass', 'Class': 'Drift'})
            d.update(Length=0.0, PassMethod='ThinMPolePass', MaxOrder=n, PolynomA=pa, PolynomB=pb, Class='ThinMultipole')
        elif e.kind == 'cavity':
            f = float(p.get('freq', 0.0))
            d.update(PassMethod='RFCavityPass', Voltage=float(p.get('volt', 0.0)), Frequency=f, HarmNumber=int(round(f * C / C_LIGHT)) if f and C else 0,
                     Energy=E, TimeLag=-(float(p.get('phi', 0.0) or 0.0) / (2 * math.pi)) * (C_LIGHT / f) if f else 0.0, Class='RFCavity')
        elif e.kind == 'monitor':
            d.update(PassMethod='IdentityPass', Class='Monitor')
        else:
            d.update(PassMethod='IdentityPass', Class='Marker')
        out.append(d)
    return out, E, C


def _fmt(v) -> str:
    if isinstance(v, str):
        return "'%s'" % v.encode('ascii', 'replace').decode('ascii').replace("'", "''")       # 書き出すファイルは ASCII だけ
    if isinstance(v, (list, tuple)):
        return '[' + ' '.join(_fmt(x) for x in v) + ']'
    if isinstance(v, bool):
        return 'true' if v else 'false'
    if isinstance(v, int):
        return str(v)
    s = repr(float(v))
    return s[:-2] if s.endswith('.0') else s


def _m_call(d: Dict[str, object]) -> str:
    c = d['Class']
    nm = _fmt(d['FamName'])
    L = _fmt(d['Length'])
    ns = ", 'NumIntSteps', %d" % d['NumIntSteps'] if d.get('NumIntSteps', 10) != 10 else ''
    if c == 'Drift':
        return 'atdrift(%s, %s)' % (nm, L)
    if c == 'Quadrupole':
        return 'atquadrupole(%s, %s, %s%s)' % (nm, L, _fmt(d['K']), ns)
    if c == 'Bend':
        extra = ns
        if d['PassMethod'] != 'BndMPoleSymplectic4Pass':
            extra += ", 'PassMethod', '%s'" % d['PassMethod']
        for k in ('FringeInt1', 'FringeInt2', 'FullGap'):
            if k in d:
                extra += ", '%s', %s" % (k, _fmt(d[k]))
        if d['MaxOrder'] >= 2:
            extra += ", 'MaxOrder', %d, 'PolynomA', %s, 'PolynomB', %s" % (d['MaxOrder'], _fmt(d['PolynomA']), _fmt(d['PolynomB']))
        return "atsbend(%s, %s, %s, %s, 'EntranceAngle', %s, 'ExitAngle', %s%s)" % (nm, L, _fmt(d['BendingAngle']), _fmt(d['K']), _fmt(d['EntranceAngle']),
                                                                                      _fmt(d['ExitAngle']), extra)
    if c == 'Sextupole':
        return 'atsextupole(%s, %s, %s%s)' % (nm, L, _fmt(d['PolynomB'][2]), ns)
    if c == 'Octupole':
        # Matlab 版 AT 2.6 には atoctupole がない (pyAT の save_m は atoctupole と書くが、Matlab で動かない)。atmultipole で書く
        return "atmultipole(%s, %s, %s, %s, 'StrMPoleSymplectic4Pass'%s)" % (nm, L, _fmt(d['PolynomA']), _fmt(d['PolynomB']), ns)
    if c == 'ThinMultipole':
        return 'atthinmultipole(%s, %s, %s)' % (nm, _fmt(d['PolynomA']), _fmt(d['PolynomB']))
    if c == 'RFCavity':
        s = 'atrfcavity(%s, %s, %s, %s, %d, %s' % (nm, L, _fmt(d['Voltage']), _fmt(d['Frequency']), d['HarmNumber'], _fmt(d['Energy']))
        if d.get('TimeLag'):
            s += ", 'TimeLag', %s" % _fmt(d['TimeLag'])
        return s + ')'
    if c == 'Monitor':
        return 'atmonitor(%s)' % nm
    return 'atmarker(%s)' % nm


def write_at(data: LatticeData, path: str, steps: int = 10, name: Optional[str] = None, exact: bool = False) -> str:
    """Write an AT lattice (.m, .json or .mat, from the extension). Returns the path.
    steps: 積分の刻み数 NumIntSteps (既定 10。AT の既定と同じ)。
    exact: BEND を ExactSectorBendPass にする (AT の既定の BndMPoleSymplectic4Pass は、δ 依存が近似的で、FODO のクロマティシティが 4.5% 違う。
    ExactSectorBendPass は垂直が pysad・PTC と 6 桁一致、水平は 0.2% 違う)。"""
    els, E, C = to_at_elements(data, steps, exact)
    ext = os.path.splitext(path)[1].lower()
    nm = name or (data.name or 'ring')
    if ext == '.json':
        props = {'name': nm, 'energy': E, 'particle': dict(_PARTICLE), 'periodicity': 1, 'beam_current': 0.0, 'nbunch': 1}
        harm = [int(d['HarmNumber']) for d in els if d.get('Class') == 'RFCavity' and d.get('HarmNumber')]
        if harm:
            props['harmonic_number'] = harm[0]
        with open(path, 'w', encoding='utf-8', newline='\n') as f:
            json.dump({'atjson': 1, 'at_version': 'pysad', 'properties': props, 'elements': els}, f, indent=2)
            f.write('\n')
    elif ext == '.m':
        lines = ['function ring = %s()' % _matname(path), '%% AT lattice written by pysad (pysad.lio_at): %d elements, circumference %.6f m' % (len(els), C), 'ring = {...']
        lines.append("    atringparam(%s, %s, 1, 'Particle', struct('name', 'relativistic', 'rest_energy', 0.0, 'charge', -1.0), 'beam_current', 0.0);..." % (_fmt(nm), _fmt(E)))
        for d in els:
            lines.append('    %s;...' % _m_call(d))
        lines.append('};')
        lines.append('end')
        with open(path, 'w', encoding='utf-8', newline='\n') as f:
            f.write('\n'.join(lines) + '\n')
    elif ext == '.mat':
        import numpy as np
        from scipy.io import savemat
        rp = {'FamName': nm, 'Length': 0.0, 'PassMethod': 'IdentityPass', 'Energy': E, 'Periodicity': 1.0, 'Particle': 'relativistic',
              'beam_current': 0.0, 'Class': 'RingParam'}
        arr = np.empty((len(els) + 1, 1), dtype=object)
        arr[0, 0] = rp
        for i, d in enumerate(els):
            m = {}
            for k, v in d.items():
                m[k] = np.array(v, dtype=float).reshape(1, -1) if isinstance(v, list) else v
            arr[i + 1, 0] = m
        savemat(path, {'RING': arr})
    else:
        raise ValueError('AT の拡張子は .m・.json・.mat: %s' % path)
    return path


# ---------------------------------------------------------------------------------------------
# reader
# ---------------------------------------------------------------------------------------------
class ATError(Exception):
    pass


def _arr(v) -> List[float]:
    if v is None:
        return []
    try:
        import numpy as np
        a = np.asarray(v, dtype=float).ravel()
        return [float(x) for x in a]
    except Exception:
        return [float(v)]


def from_at_element(d: Dict[str, object], warns: List[str]) -> Optional[Elem]:
    nm = str(d.get('FamName', 'E'))
    L = float(d.get('Length', 0.0) or 0.0)
    pm = str(d.get('PassMethod', ''))
    cls = str(d.get('Class', ''))
    pb, pa = _arr(d.get('PolynomB')), _arr(d.get('PolynomA'))
    if cls == 'RingParam' or 'Periodicity' in d and 'Energy' in d and L == 0 and pm == 'IdentityPass' and cls in ('RingParam', ''):
        return None
    if 'BendingAngle' in d or pm.startswith('Bnd') or pm.startswith('BendLinear') or pm.startswith('Exact') and 'Bend' in pm or cls in ('Bend', 'Dipole'):
        k1 = pb[1] if len(pb) > 1 else float(d.get('K', 0.0) or 0.0)
        k2 = 2.0 * pb[2] if len(pb) > 2 else 0.0
        if any(abs(x) > 0 for x in pa[1:]):
            warns.append('要素 %s: BEND の PolynomA (スキュー成分) は入れていない' % nm)
        if len(pb) > 3 and any(pb[3:]):
            warns.append('要素 %s: BEND の高次の多極成分 (PolynomB[3:]) は入れていない' % nm)
        gap = float(d.get('FullGap', 0.0) or 0.0)
        return Elem('bend', nm, L, {'angle': float(d.get('BendingAngle', 0.0) or 0.0), 'k1': k1, 'k2': k2, 'e1': float(d.get('EntranceAngle', 0.0) or 0.0),
                                    'e2': float(d.get('ExitAngle', 0.0) or 0.0), 'hgap': gap / 2.0, 'fint': float(d.get('FringeInt1', 0.0) or 0.0)})
    if pm in ('RFCavityPass', 'CavityPass') or cls in ('RFCavity', 'Cavity'):
        f = float(d.get('Frequency', 0.0) or 0.0)
        return Elem('cavity', nm, L, {'volt': float(d.get('Voltage', 0.0) or 0.0), 'freq': f, 'phi': -2 * math.pi * f * float(d.get('TimeLag', 0.0) or 0.0) / C_LIGHT if f else 0.0,
                                      'harm': int(d.get('HarmNumber', 0) or 0)})
    if pm == 'ThinMPolePass' or cls == 'ThinMultipole':
        n = max(len(pb), len(pa), 1) - 1
        knl = [(pb[i] if i < len(pb) else 0.0) * math.factorial(i) for i in range(n + 1)]
        ksl = [(pa[i] if i < len(pa) else 0.0) * math.factorial(i) for i in range(n + 1)]
        return Elem('mult', nm, 0.0, {'knl': knl, 'ksl': ksl})
    if pm in ('DriftPass', 'ExactDriftPass') or cls == 'Drift':
        return Elem('drift', nm, L)
    if 'Mpole' in pm or 'MPole' in pm or cls in ('Quadrupole', 'Sextupole', 'Octupole', 'Multipole', 'Corrector'):
        if cls == 'Corrector' or pm == 'CorrectorPass':
            warns.append('要素 %s: コレクター (kick) は%sにした' % (nm, 'ドリフト' if L > 0 else 'マーカー'))
            return Elem('drift' if L > 0 else 'marker', nm, L)
        nz = [i for i, v in enumerate(pb) if v and i >= 1]
        if any(abs(x) > 0 for x in pa[1:]):
            warns.append('要素 %s: PolynomA (スキュー成分) は入れていない' % nm)
        if L == 0 and nz:
            return Elem('mult', nm, 0.0, {'knl': [(pb[i] if i < len(pb) else 0.0) * math.factorial(i) for i in range(len(pb))]})
        if not nz:
            return Elem('drift' if L > 0 else 'marker', nm, L)
        if nz == [1]:
            return Elem('quad', nm, L, {'k1': pb[1]})
        if nz == [2]:
            return Elem('sext', nm, L, {'k2': 2.0 * pb[2]})
        if nz == [3]:
            return Elem('oct', nm, L, {'k3': 6.0 * pb[3]})
        warns.append('要素 %s: 複数の次数を持つ多極 (次数 %s) は、最低次の成分だけにした' % (nm, nz))
        i = nz[0]
        return Elem({1: 'quad', 2: 'sext', 3: 'oct'}.get(i, 'drift'), nm, L, {'k1': pb[1] if i == 1 else 0.0, 'k2': 2.0 * pb[2] if i == 2 else 0.0, 'k3': 6.0 * pb[3] if i == 3 else 0.0})
    if cls == 'Monitor':
        return Elem('monitor', nm, L)
    if pm == 'IdentityPass' or cls in ('Marker', ''):
        return Elem('drift' if L > 0 else 'marker', nm, L)
    warns.append('要素 %s: 未対応の PassMethod %s。%s にした' % (nm, pm, 'ドリフト' if L > 0 else 'マーカー'))
    return Elem('drift' if L > 0 else 'marker', nm, L)


_M_CALL = re.compile(r'\bat([a-z0-9]+)\s*\(', re.I)


def _split(s: str) -> List[str]:
    parts, depth, cur, q = [], 0, [], False
    for ch in s:
        if ch == "'":
            q = not q
        if not q:
            if ch in '([{':
                depth += 1
            elif ch in ')]}':
                depth -= 1
            elif ch == ',' and depth == 0:
                parts.append(''.join(cur))
                cur = []
                continue
        cur.append(ch)
    parts.append(''.join(cur))
    return [p.strip() for p in parts if p.strip()]


def _marg(a: str):
    s = a.strip()
    if s.startswith("'"):
        return s.strip("'")
    if s.startswith('['):
        inner = s[1:-1].replace(';', ' ').replace(',', ' ')
        return [float(x) for x in inner.split()] if inner.strip() else []
    if s.startswith('struct'):
        return None
    if s.lower() in ('true', 'true()'):
        return True
    if s.lower() in ('false', 'false()'):
        return False
    try:
        return float(s)
    except ValueError:
        return s


def _read_m(text: str, warns: List[str]):
    text = re.sub(r'%[^\n]*', '', text)
    els: List[Dict[str, object]] = []
    energy = None
    pos = 0
    while True:
        m = _M_CALL.search(text, pos)
        if not m:
            break
        fn = m.group(1).lower()
        i, depth, q = m.end(), 1, False
        while i < len(text) and depth > 0:
            ch = text[i]
            if ch == "'":
                q = not q
            elif not q:
                if ch == '(':
                    depth += 1
                elif ch == ')':
                    depth -= 1
            i += 1
        args = [_marg(a) for a in _split(text[m.end():i - 1])]
        pos = i
        pos_args = []
        kw: Dict[str, object] = {}
        k = 0
        while k < len(args):
            a = args[k]
            if isinstance(a, str) and a.endswith('Pass') and k > 0:           # atmultipole(name, L, A, B, 'PassMethod') の位置引数
                kw['PassMethod'] = a
                k += 1
            elif isinstance(a, str) and k > 0 and k + 1 < len(args) and re.match(r'^[A-Za-z_]\w*$', a) and len(pos_args) >= 1 and fn in _KW_AFTER and len(pos_args) >= _KW_AFTER[fn]:
                kw[a] = args[k + 1]
                k += 2
            else:
                pos_args.append(a)
                k += 1
        d = _from_call(fn, pos_args, kw, warns)
        if fn == 'ringparam':
            energy = float(pos_args[1]) if len(pos_args) > 1 else None
            continue
        if d is not None:
            els.append(d)
    return els, energy


_KW_AFTER = {'drift': 2, 'quadrupole': 3, 'sbend': 4, 'rbend': 4, 'sextupole': 3, 'octupole': 4, 'multipole': 4, 'thinmultipole': 3, 'rfcavity': 6,
             'marker': 1, 'monitor': 1, 'corrector': 3, 'ringparam': 3}


def _from_call(fn: str, a: list, kw: dict, warns: List[str]):
    def pa(i, default=0.0):
        return a[i] if len(a) > i else default
    if fn == 'drift':
        return {'FamName': a[0], 'Length': pa(1), 'PassMethod': 'DriftPass', 'Class': 'Drift'}
    if fn == 'quadrupole':
        k = pa(2)
        return dict({'FamName': a[0], 'Length': pa(1), 'PassMethod': 'StrMPoleSymplectic4Pass', 'PolynomB': [0.0, k], 'K': k, 'Class': 'Quadrupole'}, **kw)
    if fn in ('sbend', 'rbend', 'bend'):
        d = {'FamName': a[0], 'Length': pa(1), 'BendingAngle': pa(2), 'K': pa(3), 'PassMethod': 'BndMPoleSymplectic4Pass', 'Class': 'Bend'}
        d.update(kw)
        if 'PolynomB' not in d:
            d['PolynomB'] = [0.0, d['K']]
        if fn == 'rbend':
            warns.append('要素 %s: atrbend は、扇形の端の角 = angle/2 + 指定値として読んだ (未確認)' % a[0])
            d['EntranceAngle'] = d.get('EntranceAngle', 0.0) + d['BendingAngle'] / 2
            d['ExitAngle'] = d.get('ExitAngle', 0.0) + d['BendingAngle'] / 2
        return d
    if fn == 'sextupole':
        return dict({'FamName': a[0], 'Length': pa(1), 'PassMethod': 'StrMPoleSymplectic4Pass', 'PolynomB': [0.0, 0.0, pa(2)], 'Class': 'Sextupole'}, **kw)
    if fn in ('octupole', 'multipole'):
        return dict({'FamName': a[0], 'Length': pa(1), 'PassMethod': 'StrMPoleSymplectic4Pass', 'PolynomA': pa(2, []), 'PolynomB': pa(3, []), 'Class': 'Multipole'}, **kw)
    if fn == 'thinmultipole':
        return {'FamName': a[0], 'Length': 0.0, 'PassMethod': 'ThinMPolePass', 'PolynomA': pa(1, []), 'PolynomB': pa(2, []), 'Class': 'ThinMultipole'}
    if fn == 'rfcavity':
        return dict({'FamName': a[0], 'Length': pa(1), 'Voltage': pa(2), 'Frequency': pa(3), 'HarmNumber': pa(4), 'Energy': pa(5), 'PassMethod': 'RFCavityPass', 'Class': 'RFCavity'}, **kw)
    if fn == 'marker':
        return {'FamName': a[0], 'Length': 0.0, 'PassMethod': 'IdentityPass', 'Class': 'Marker'}
    if fn == 'monitor':
        return {'FamName': a[0], 'Length': 0.0, 'PassMethod': 'IdentityPass', 'Class': 'Monitor'}
    if fn in ('corrector',):
        return {'FamName': a[0], 'Length': pa(1), 'PassMethod': 'CorrectorPass', 'Class': 'Corrector'}
    if fn in ('ringparam',):
        return None
    warns.append('未対応の at%s() は読み飛ばした' % fn)
    return None


def read_at(path: str, name: Optional[str] = None) -> LatticeData:
    """Read an AT lattice (.m, .json or .mat) into `LatticeData`. AT 形式 (.m・.json・.mat) のラティスを読む。"""
    ext = os.path.splitext(path)[1].lower()
    warns: List[str] = []
    energy = None
    dicts: List[Dict[str, object]]
    if ext == '.json':
        with open(path, encoding='utf-8') as f:
            j = json.load(f)
        dicts = j['elements']
        energy = (j.get('properties') or {}).get('energy')
    elif ext == '.m':
        with open(path, encoding='utf-8', errors='replace') as f:
            dicts, energy = _read_m(f.read(), warns)
    elif ext == '.mat':
        from scipy.io import loadmat
        m = loadmat(path, squeeze_me=True, struct_as_record=False)
        ring = None
        for k, v in m.items():
            if not k.startswith('__') and hasattr(v, '__len__'):
                ring = v
                break
        if ring is None:
            raise ATError('.mat に RING が見つからない')
        dicts = []
        for el in ring:
            dicts.append({f: getattr(el, f) for f in el._fieldnames})
        for d in dicts:
            if d.get('Class') == 'RingParam' or ('Energy' in d and 'Periodicity' in d):
                energy = float(d['Energy'])
                break
    else:
        raise ATError('AT の拡張子は .m・.json・.mat: %s' % path)
    elems = []
    for d in dicts:
        e = from_at_element(d, warns)
        if e is not None:
            elems.append(e)
        elif energy is None and 'Energy' in d:
            energy = float(d['Energy'])
    out = LatticeData(name=name or _matname(path), elements=elems, kdef='lin', warnings=warns)
    if energy:
        out.momentum_eV = momentum_from_energy(float(energy))
    return out
