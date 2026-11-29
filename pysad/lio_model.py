# -*- coding: utf-8 -*-
"""Neutral lattice model for converting between pysad and other codes (MAD-X, elegant, Ocelot, AT).
他のコード (MAD-X・elegant・Ocelot・AT) との変換に使う、中立なラティスの表現と、pysad の `Lattice` との変換。

読み書きの各モジュール (`lio_madx.py`・`lio_elegant.py`・`lio_at.py`・`lio_ocelot.py`) は、この `LatticeData` だけを相手にする。
単位は MAD-X に合わせる: 長さ [m]、`k1` [1/m²]・`k2` [1/m³]・`k3` [1/m⁴] は局所の強さ、`angle`・`e1`・`e2` [rad]、
`knl`・`ksl` は MAD-X の規約 (積分値。`knl[n]` は n! で割る前の係数)、`volt` [V]、`freq` [Hz]、`phi` [rad]。

SAD との対応 (pysad の要素は、すでに SAD の積分値を局所値に直して持っている: parser.py):
  QUAD  K1 [1/m²] = SAD の K1 / L          BEND  E1・E2 [rad] = SAD の E1・E2 × ANGLE (SAD の E1・E2 は ANGLE との比)
  SEXT  K2 [1/m³] = SAD の K2 / L          (L = 0 の薄い要素は積分値のまま = `knl`)

BEND の K1 の定義 (docs/29 A59・B160): SAD (k64・v2 の既定) の K1 は (1 + hx)∂b/∂x が一様 ('log')、MAD-X・elegant・AT・Ocelot の K1 は
B' が一様 ('lin')。'lin' = 'log' + 本体に 6 極 K2 = +h K1 の成分。そこで 'log' の BEND を他のコードに書くときは `k2 = −h k1` を足し (`kdef`)、
他のコードから読んだ BEND は 'lin' のまま持つ (`LatticeData.kdef`)。
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional

M_ELECTRON_EV = 0.51099895000e6        # 電子の静止エネルギー [eV]
C_LIGHT = 299792458.0

KINDS = ('drift', 'quad', 'bend', 'sext', 'oct', 'mult', 'cavity', 'marker', 'monitor')


@dataclass
class Elem:
    """One element. `p` holds the parameters in MAD-X units; keys depend on `kind`.
    要素 1 個。`p` は MAD-X の単位のパラメータ (キーは kind による)。
      drift: -                    marker・monitor: -
      quad : k1, tilt             bend : angle, k1, k2, e1, e2, hgap, fint, tilt
      sext : k2, tilt             oct  : k3, tilt
      mult : knl (list), ksl (list), tilt            cavity: volt [V], freq [Hz], phi [rad], harm"""
    kind: str
    name: str
    L: float = 0.0
    p: Dict[str, object] = field(default_factory=dict)

    def key(self):
        """Key for the definition of the element (same name and same parameters = same definition)."""
        def fr(v):
            if isinstance(v, (list, tuple)):
                return tuple(fr(x) for x in v)
            if isinstance(v, float):
                return round(v, 14)
            return v
        return (self.kind, self.name, round(self.L, 14), tuple(sorted((k, fr(v)) for k, v in self.p.items() if v not in (0, 0.0, None, [], ()))))


@dataclass
class LatticeData:
    """A lattice: a flat list of elements with the reference momentum.
    ラティス: 要素の平らな並びと、基準運動量。"""
    name: str = 'RING'
    momentum_eV: Optional[float] = None          # p0 c [eV] (SAD の MOMENTUM と同じ)
    particle: str = 'electron'
    elements: List[Elem] = field(default_factory=list)
    kdef: str = 'lin'                            # BEND の K1 の定義: 'lin' (B' 一様。MAD-X など) か 'log' (SAD の既定)
    warnings: List[str] = field(default_factory=list)
    cell: Optional[Dict[str, object]] = None     # 読み込んだ deck のライン構造 (任意)

    @property
    def length(self) -> float:
        return sum(e.L for e in self.elements)

    def energy_eV(self) -> Optional[float]:
        """Total energy [eV] of the electron with momentum `momentum_eV`."""
        if self.momentum_eV is None:
            return None
        return math.hypot(self.momentum_eV, M_ELECTRON_EV)

    def set_energy_eV(self, e_tot: float):
        """Set the momentum from the total energy [eV] (electron)."""
        self.momentum_eV = math.sqrt(max(e_tot * e_tot - M_ELECTRON_EV ** 2, 0.0))


def momentum_from_energy(e_tot_eV: float) -> float:
    return math.sqrt(max(e_tot_eV * e_tot_eV - M_ELECTRON_EV ** 2, 0.0))


# ---------------------------------------------------------------------------------------------
# pysad Lattice -> LatticeData
# ---------------------------------------------------------------------------------------------
def _flt(el, attr, default=0.0):
    v = getattr(el, attr, default)
    try:
        return float(v or 0.0)
    except (TypeError, ValueError):
        return default


def _misalign_warn(el, warns):
    bad = [a for a in ('DX', 'DY', 'ROTATION', 'ROTATE', 'K0') if abs(_flt(el, a)) > 0.0]
    if bad:
        warns.append('要素 %s: %s は書き出さない (誤差・補正の kick)' % (el.name, '・'.join(bad)))


def from_pysad(lat, momentum_eV: Optional[float] = None, kdef: Optional[str] = None, name: Optional[str] = None) -> LatticeData:
    """Convert a pysad `Lattice` to `LatticeData`.
    pysad の Lattice を LatticeData にする。momentum_eV: 基準運動量 [eV] (省略すると lat.momentum_eV)。
    kdef: pysad の BEND の K1 の定義 (省略すると compat.bend_k1_def())。'log' の BEND は、本体に k2 = −h k1 を足した 'lin' の BEND にして書く"""
    from . import compat
    from . import elements as E
    if kdef is None:
        kdef = getattr(lat, 'bend_k1_def', None) or compat.bend_k1_def()
    if momentum_eV is None:
        momentum_eV = getattr(lat, 'momentum_eV', None)
    data = LatticeData(name=name or getattr(lat, 'name', 'RING') or 'RING', momentum_eV=momentum_eV, kdef='lin')
    w = data.warnings
    for el in lat.elements:
        tn = type(el).__name__
        L = _flt(el, 'L')
        nm = el.name
        _misalign_warn(el, w)
        if tn == 'Drift':
            data.elements.append(Elem('drift', nm, L))
        elif tn == 'Quadrupole':
            p = {'k1': _flt(el, 'K1')}
            if _flt(el, 'K1S'):
                w.append('要素 %s: スキュー成分 K1S は書き出さない' % nm)
            data.elements.append(Elem('quad', nm, L, p))
        elif tn == 'Bend':
            ang = _flt(el, 'ANGLE')
            k1 = _flt(el, 'K1')
            p = {'angle': ang, 'k1': k1, 'e1': _flt(el, 'E1'), 'e2': _flt(el, 'E2'), 'hgap': _flt(el, 'HGAP'), 'fint': _flt(el, 'FINT', 0.5)}
            if k1 != 0.0 and kdef == 'log' and L > 0 and ang != 0.0:
                p['k2'] = -(ang / L) * k1            # 'log' → 'lin': 本体に k2 = −h k1 を足す (docs/29 A59)
            if _flt(el, 'ROTATE') and L > 0 and ang == 0.0:
                w.append('要素 %s: 垂直ステアリング (ROTATE) の BEND は書き出さない' % nm)
            if L == 0.0:
                data.elements.append(Elem('marker', nm, 0.0))
                if ang != 0.0:
                    w.append('要素 %s: L=0 で ANGLE≠0 の BEND (薄い偏向) はマーカーにした' % nm)
            else:
                data.elements.append(Elem('bend', nm, L, p))
        elif tn == 'Sextupole':
            k2 = _flt(el, 'K2')
            if L > 0:
                data.elements.append(Elem('sext', nm, L, {'k2': k2}))
            else:
                data.elements.append(Elem('mult', nm, 0.0, {'knl': [0.0, 0.0, k2]}))
        elif tn == 'Octupole':
            k3 = _flt(el, 'K3')
            if L > 0:
                data.elements.append(Elem('oct', nm, L, {'k3': k3}))
            else:
                data.elements.append(Elem('mult', nm, 0.0, {'knl': [0.0, 0.0, 0.0, k3]}))
        elif tn == 'Multipole':
            knl = getattr(el, 'KnL', {}) or {}
            ksl = getattr(el, 'KsL', {}) or {}
            if L > 0:
                w.append('要素 %s: L>0 の MULT は、長さをドリフトにして薄い多極の kick を入れた' % nm)
            n = max([int(k) for k in list(knl) + list(ksl)] + [0])
            # SAD の MULT の K_n・SK_n は n! で割らない積分強度 (K1 = 四極の kL, K2 = 六極の K2L、薄い SEXT の K2 と同じ規約)
            # → MAD の knl[n] (キックは knl[n]/n! (x+iy)^n) と同じ
            data.elements.append(Elem('mult', nm, L, {'knl': [float(knl.get(i, 0.0)) for i in range(n + 1)],
                                                      'ksl': [float(ksl.get(i, 0.0)) for i in range(n + 1)]}))
        elif tn == 'Cavity':
            phi = _flt(el, 'PHI')
            data.elements.append(Elem('cavity', nm, L, {'volt': _flt(el, 'VOLT'), 'freq': _flt(el, 'FREQ'), 'phi': phi,
                                                        'harm': int(getattr(el, '_harm', 0) or 0)}))
        elif tn in ('Monitor',):
            data.elements.append(Elem('monitor', nm, L))
        elif tn in ('Marker', 'Coord', 'PhsRot', 'Map', 'BeamBeam'):
            data.elements.append(Elem('marker', nm, 0.0))
            if tn != 'Marker':
                w.append('要素 %s (%s) はマーカーにした' % (nm, tn))
        else:
            data.elements.append(Elem('drift' if L > 0 else 'marker', nm, L))
            w.append('要素 %s (%s) は未対応。%s にした' % (nm, tn, 'ドリフト' if L > 0 else 'マーカー'))
    # 同じ警告の重複を畳む
    seen, out = set(), []
    for x in w:
        if x not in seen:
            seen.add(x)
            out.append(x)
    data.warnings = out
    return data


# ---------------------------------------------------------------------------------------------
# LatticeData -> pysad Lattice
# ---------------------------------------------------------------------------------------------
def _bend_k1_def_of(data: LatticeData) -> str:
    """K1 の定義を決める。'lin' のデータでも、K1 != 0 の BEND がすべて k2 = -h K1 ('log' の BEND を書き出した形) なら、
    pysad に取り込んだ K1 は 'log' の値になる ('log' を返す)。そうでなければ data.kdef (外部の 'lin' の K1 のまま)。"""
    if data.kdef == 'log':
        return 'log'
    found = False
    for e in data.elements:
        if e.kind != 'bend':
            continue
        k1, k2 = float(e.p.get('k1', 0.0)), float(e.p.get('k2', 0.0))
        ang = float(e.p.get('angle', 0.0))
        if k1 == 0.0 and k2 == 0.0:
            continue
        if k1 != 0.0 and ang != 0.0 and e.L > 0 and abs(k2 + (ang / e.L) * k1) < 1e-9 * max(abs(k2), 1e-30):
            found = True
            continue
        return data.kdef
    return 'log' if found else data.kdef


def to_pysad(data: LatticeData):
    """Convert `LatticeData` to a pysad `Lattice` (the result has `.momentum_eV`, `.bend_k1_def` and `.io_warnings`).
    LatticeData から pysad の Lattice を作る。`.bend_k1_def` はこの格子の BEND の K1 の定義 ('lin' なら compat.set_bend_k1_def('lin') (v2 のみ) で使う)。"""
    from . import elements as E
    from .lattice import Lattice
    out = []
    w = list(data.warnings)
    for e in data.elements:
        p = e.p
        if e.kind == 'drift':
            out.append(E.Drift(name=e.name, L=e.L))
        elif e.kind == 'quad':
            out.append(E.Quadrupole(name=e.name, L=e.L, K1=float(p.get('k1', 0.0))))
        elif e.kind == 'bend':
            k1, k2 = float(p.get('k1', 0.0)), float(p.get('k2', 0.0))
            ang = float(p.get('angle', 0.0))
            if k2 != 0.0 and not (ang != 0.0 and e.L > 0 and abs(k2 + (ang / e.L) * k1) < 1e-9 * max(abs(k2), 1e-30)):
                w.append('要素 %s: BEND の本体の六極成分 k2 = %g は、pysad の BEND に持てないので入れていない' % (e.name, k2))
            out.append(E.Bend(name=e.name, L=e.L, ANGLE=ang, K1=k1, E1=float(p.get('e1', 0.0)), E2=float(p.get('e2', 0.0)),
                              HGAP=float(p.get('hgap', 0.0)), FINT=float(p.get('fint', 0.5) if p.get('fint') is not None else 0.5)))
        elif e.kind == 'sext':
            out.append(E.Sextupole(name=e.name, L=e.L, K2=float(p.get('k2', 0.0))))
        elif e.kind == 'oct':
            out.append(E.Octupole(name=e.name, L=e.L, K3=float(p.get('k3', 0.0))))
        elif e.kind == 'mult':
            knl = list(p.get('knl') or [])
            ksl = list(p.get('ksl') or [])
            if e.L > 0:
                out.append(E.Drift(name=e.name + '_L', L=e.L))
            # 次数 n ≥ 1 を MULT にする (n=0 の偏向 kick は K0 として持たせる)
            kd = {i: float(v) for i, v in enumerate(knl) if i >= 1 and v}
            sd = {i: float(v) for i, v in enumerate(ksl) if i >= 1 and v}
            if (len(knl) > 0 and knl[0]) or (len(ksl) > 0 and ksl[0]):
                w.append('要素 %s: 次数 0 の kick (knl[0]・ksl[0]) は入れていない' % e.name)
            m = E.Multipole(name=e.name, L=0.0)
            if kd:
                m.KnL = kd
            if sd:
                m.KsL = sd
            out.append(m)
        elif e.kind == 'cavity':
            out.append(E.Cavity(name=e.name, L=e.L, VOLT=float(p.get('volt', 0.0)), FREQ=float(p.get('freq', 0.0))))
        elif e.kind == 'monitor':
            out.append(E.Monitor(name=e.name, L=e.L))
        else:
            out.append(E.Marker(name=e.name))
    lat = Lattice(out, name=data.name)
    lat.momentum_eV = data.momentum_eV
    lat.bend_k1_def = _bend_k1_def_of(data)
    lat.io_warnings = w
    return lat


def find_period(elems: List[Elem], min_repeat: int = 2, max_edge: int = 4):
    """Find the repeated block in the element sequence: returns (n_prefix, n_per_period, n_repeat, n_suffix) or None.
    要素の並びのうち、同じ内容 (kind・name・長さ・パラメータ) が繰り返される部分を探す。前 (n_prefix 個) と後ろ (n_suffix 個、それぞれ max_edge 個まで) は
    繰り返しに含めない (ORIGIN・RF など)。繰り返す要素の数がいちばん多くなる組を返す。"""
    keys = [e.key() for e in elems]
    n = len(keys)
    best = None
    for a in range(0, max_edge + 1):
        for b in range(0, max_edge + 1):
            m = n - a - b
            if m < min_repeat:
                continue
            core = keys[a:a + m]
            for per in range(1, m // min_repeat + 1):
                if m % per == 0 and core[:per] * (m // per) == core:
                    if best is None or m > best[0]:
                        best = (m, a, per, m // per, b)
                    break
    if best is None:
        return None
    _, a, per, rep, b = best
    return a, per, rep, b
