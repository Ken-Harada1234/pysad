# -*- coding: utf-8 -*-
"""SAD's EPICS functions (CaGet, CaPut, CaRead, CaWrite, CaOpen, CaClose) implemented with pyepics, for SAD scripts run by pysad.
SAD の EPICS の関数 (CaGet・CaPut・CaRead・CaWrite・CaOpen・CaClose) を、pyepics で動かす。台本はそのまま、土台だけが pyepics。

    import pysad.epicssad as ep
    ep.install()                                   # 読み取りだけ。書き込みは記録だけで、実行しない
    ep.install(write=True, allow=('DEMO:MAG:',))   # 書き込みを許す。allow は、書いてよい PV の前置き (省くと全部)

SAD (K64 の `CaSad.n` と Fortran 側の `tfefun2.f`) に合わせた戻り値:
- `CaGet[PV]` は**リスト**を返す。数値の PV (float・double・short・int・long) は実数のリスト (スカラーは長さ 1。台本の `CaGet[...][1]`)、
  文字列・char・enum の PV は文字列のリスト (enum は選択肢の文字列)。PV のリストを渡すと、リストのリスト。
- `CaPut[PV, 値]` は、書いたあとに読み直した値 (`CaGet` と同じ形) を返す。値は、実数・文字列・実数のリスト (配列の PV)。`CaPut[PVのリスト, 値のリスト]` は 1 つずつ。
- 失敗 (つながらない・書き込めない・型が合わない) は、例外 → pysad の `???Python::error` と `$Failed`。台本は続く。

安全 (制御系に書き込む前に必ず読むこと):
- **書き込みは既定で実行しない。** `write=False` の間は、`CaPut` は `[EPICS 書き込みなし] CaPut[PV, 値]` を表示して、`LOG` に記録し、現在の値を返す。
  書くには、`install(write=True)` か、環境変数 `PYSAD_EPICS_WRITE=1`。`allow=` で、書いてよい PV の前置きを絞れる。
- ネットワーク: pyepics は、環境変数 `EPICS_CA_ADDR_LIST`・`EPICS_CA_AUTO_ADDR_LIST` で相手を探す。試験の IOC のときは `127.0.0.1` に閉じる (試験は pysad/tests/script_tests/test_epics_pyepics.py)。
- pyepics は必須の依存ではない (`install()` のときに import する)。

限界: SAD の C・Fortran の組み込み (`CaOpen2`・`CaRead2`・`CaWrite2`) は翻訳していない (pyepics で、同じ使い方になるように作った)。戻り値の型は、古い SAD のソース (tfefun2.f) と `CaSad.n` から。
本物の制御系では確認していない (偽の IOC (caproto) での試験だけ)。監視 (`CaMonitor`)・文字列の配列の書き込み・alarm の重大度は未対応。
"""
from __future__ import annotations

import os
import re
from typing import Any, Dict, Iterable, List, Optional, Sequence

LOG: List[tuple] = []                       # 書き込みなしのときに記録した (PV, 値)、書き込んだときも (PV, 値) を入れる
STATE: Dict[str, Any] = {'write': None, 'allow': None, 'timeout': 2.0}
_HANDLES: List[str] = []                    # CaOpen のハンドル (0 始まりの番号 + 1 = SAD のハンドル。PV 名の表)
_PVS: Dict[str, Any] = {}                   # PV 名 → epics.PV
_NUMERIC = ('float', 'double', 'short', 'int', 'long', 'ushort', 'uint', 'ulong', 'int64', 'uint64', 'uchar', 'byte')


class EpicsSadError(RuntimeError):
    pass


def _epics():
    try:
        import epics
    except ImportError as e:                # pyepics が無い
        raise EpicsSadError('pyepics が入っていません (pip install pyepics)') from e
    return epics


def _write_allowed(pv: str) -> bool:
    w = STATE['write']
    if w is None:
        w = os.environ.get('PYSAD_EPICS_WRITE', '') not in ('', '0')
    if not w:
        return False
    allow = STATE['allow']
    return True if not allow else any(pv.startswith(a) for a in allow)


def _pv(name: str):
    if not isinstance(name, str) or not name:
        raise EpicsSadError('PV の名前 (文字列) が要ります: %r' % (name,))
    p = _PVS.get(name)
    if p is None:
        epics = _epics()
        p = epics.PV(name, auto_monitor=False)
        _PVS[name] = p
    if not p.wait_for_connection(timeout=STATE['timeout']):
        raise EpicsSadError('CA::open: PV につながりません: %s' % name)
    return p


def _base_type(p) -> str:
    t = str(p.type or '')
    for pre in ('time_', 'ctrl_', 'gr_'):
        if t.startswith(pre):
            t = t[len(pre):]
    return t


def _resolve(ch) -> str:
    """文字列の PV 名か、CaOpen のハンドル (実数) から、PV の名前にする"""
    if isinstance(ch, str):
        return ch
    if isinstance(ch, (int, float)) and not isinstance(ch, bool):
        i = int(round(ch)) - 1
        if 0 <= i < len(_HANDLES):
            return _HANDLES[i]
    raise EpicsSadError('CA::open: PV の名前かハンドルではありません: %r' % (ch,))


def _read_one(name: str):
    p = _pv(name)
    t = _base_type(p)
    if t in ('string', 'char', 'enum'):
        v = p.get(as_string=True, timeout=STATE['timeout'])
        if v is None:
            raise EpicsSadError('CA::read: 読めません: %s' % name)
        return [str(v)]
    v = p.get(timeout=STATE['timeout'])
    if v is None:
        raise EpicsSadError('CA::read: 読めません: %s' % name)
    if hasattr(v, 'tolist'):
        v = v.tolist()
    return [float(x) for x in v] if isinstance(v, (list, tuple)) else [float(v)]


def CaOpen(*chs):
    """Return handles (real numbers) for the PV names. PV の名前から、ハンドル (実数) を返す (リスト・複数の名前も可)。"""
    flat: List[str] = []
    for c in chs:
        flat.extend(c if isinstance(c, (list, tuple)) else [c])
    out = []
    for name in flat:
        _pv(name)
        if name not in _HANDLES:
            _HANDLES.append(name)
        out.append(float(_HANDLES.index(name) + 1))
    return out if (len(chs) != 1 or isinstance(chs[0], (list, tuple))) else out[0]


def CaRead(ch, *more):
    """Read PV(s): list of reals, or list of strings (string/char/enum). PV を読む。数値は実数のリスト、文字列・char・enum は文字列のリスト。"""
    if more:
        return [CaRead(c) for c in (ch,) + more]
    if isinstance(ch, (list, tuple)):
        return [CaRead(c) for c in ch]
    return _read_one(_resolve(ch))


def _put_value(p, name: str, val):
    t = _base_type(p)
    if isinstance(val, bool):
        val = float(val)
    if isinstance(val, str):
        p.put(val, wait=True, timeout=STATE['timeout'])
        return
    if isinstance(val, (int, float)):
        if t == 'enum' or t in _NUMERIC or t in ('string', 'char'):
            p.put(float(val) if t in _NUMERIC else val, wait=True, timeout=STATE['timeout'])
            return
    if isinstance(val, (list, tuple)):
        if val and isinstance(val[0], str):
            raise EpicsSadError('CA::write: 文字列の配列は書けません (SAD も未対応): %s' % name)
        p.put([float(x) for x in val], wait=True, timeout=STATE['timeout'])
        return
    raise EpicsSadError('CA::write: 実数・文字列・実数のリストだけ書けます: %r' % (val,))


def CaWrite(ch, val=None, interp=None):
    """Write value(s) (only when writing is allowed), then return the value read back. 書いたあと、読み直した値を返す (書き込みを許していなければ、記録だけ)。"""
    if isinstance(ch, (list, tuple)):
        if val is None:
            vals = [1.0] * len(ch)                                 # SAD の CaWrite[chs_List] は {1} を書く (CaWrite@@[chs,{1}])
        else:
            if not isinstance(val, (list, tuple)) or len(val) != len(ch):
                raise EpicsSadError('CA::write: PV のリストと値のリストの長さが違います')
            vals = list(val)
        return [CaWrite(c, v, interp=interp) for c, v in zip(ch, vals)]
    name = _resolve(ch)
    p = _pv(name)
    if _write_allowed(name):
        _put_value(p, name, val)
        LOG.append((name, val, 'written'))
    else:
        msg = '[EPICS 書き込みなし] CaPut[%s, %r]\n' % (name, val)
        if interp is not None:
            interp.out.write(msg)                                  # 台本の出力の流れ (notebook ではセルの出力)
        else:
            print(msg, end='')
        LOG.append((name, val, 'skipped'))
    return _read_one(name)


CaGet = CaRead


def CaPut(ch, val=None, interp=None):
    """Same as CaWrite. CaWrite と同じ。"""
    return CaWrite(ch, val, interp=interp)


def CaClose(*chs):
    """Does nothing (like SAD). SAD と同じで、何もしない (Null)。"""
    return None


FUNCTIONS = {'CaOpen': CaOpen, 'CaRead': CaRead, 'CaGet': CaGet, 'CaWrite': CaWrite, 'CaPut': CaPut, 'CaClose': CaClose}


def install(write: Optional[bool] = None, allow: Optional[Sequence[str]] = None, timeout: float = 2.0, interps: Iterable = ()) -> None:
    """Register the Ca* functions in pysad (pyepics is imported here).
    Ca* の関数を pysad に登録する (ここで pyepics を import する)。write: 書き込みを許すか (None なら環境変数 PYSAD_EPICS_WRITE)。
    allow: 書いてよい PV の前置きの並び (省くと、write のとき全部)。timeout: 接続・読み書きの待ち時間 [s]。interps: すでにある解釈器。"""
    _epics()
    from . import pyfunc
    STATE['write'] = write
    STATE['allow'] = tuple(allow) if allow else None
    STATE['timeout'] = float(timeout)
    for name, fn in FUNCTIONS.items():
        pyfunc.register(name, fn, override=True, interps=interps)


def uninstall(interps: Iterable = ()) -> None:
    """Unregister the Ca* functions. 登録を外す。"""
    from . import pyfunc
    for name in FUNCTIONS:
        pyfunc.unregister(name, interps=interps)
    _PVS.clear()
    del _HANDLES[:]
