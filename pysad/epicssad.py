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

安全と速度:
- NaN・無限大は書かない (拒否)。書き込みの完了が `timeout` より遅いときは、エラー (pyepics は例外でなく -1 を返す)。
- PV のリストは、接続を並列に、数値の PV を一括で読む (300 個で 0.4 秒。1 つずつだと 17 秒)。1 つずつの `CaGet` は、1 回 約 15 ms (手元の Windows)。

限界: SAD の C・Fortran の組み込み (`CaOpen2`・`CaRead2`・`CaWrite2`) は翻訳していない (pyepics で、同じ使い方になるように作った)。戻り値の型は、古い SAD のソース (tfefun2.f) と `CaSad.n` から。
本物の制御系では確認していない (偽の IOC (caproto) での試験だけ)。監視 (`CaMonitor`)・文字列の配列の書き込み・alarm の重大度は未対応。
"""
from __future__ import annotations

import math
import os
import re
import time
from typing import Any, Dict, Iterable, List, Optional, Sequence

READ_ONLY_BUILD = False                     # True: 読み取り専用版 (tools/build_epicssad_readonly.py が作る。書き込みの処理 (put) を持たない)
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


def _connect_all(names):
    """PV を、並列に接続する (先に全部を作ってから、共通の期限 (timeout) まで待つ)。300 個でも、1 つずつ待つ (17 秒) より速い (0.3 秒、手元の偽の IOC)。"""
    epics = _epics()
    pvs = []
    for name in names:
        if not isinstance(name, str) or not name:
            raise EpicsSadError('PV の名前 (文字列) が要ります: %r' % (name,))
        p = _PVS.get(name)
        if p is None:
            p = epics.PV(name, auto_monitor=False)
            _PVS[name] = p
        pvs.append(p)
    deadline = time.time() + STATE['timeout']
    for name, p in zip(names, pvs):
        if not p.wait_for_connection(timeout=max(0.01, deadline - time.time())):
            raise EpicsSadError('CA::open: PV につながりません: %s' % name)
    return pvs


def _pv(name: str):
    return _connect_all([name])[0]


def _base_type(p) -> str:
    t = str(p.type or '')
    for pre in ('time_', 'ctrl_', 'gr_'):
        if t.startswith(pre):
            t = t[len(pre):]
    return t


def _is_text(t: str) -> bool:
    return t in ('string', 'char', 'enum')


def _resolve(ch) -> str:
    """文字列の PV 名か、CaOpen のハンドル (実数) から、PV の名前にする"""
    if isinstance(ch, str):
        return ch
    if isinstance(ch, (int, float)) and not isinstance(ch, bool):
        i = int(round(ch)) - 1
        if 0 <= i < len(_HANDLES):
            return _HANDLES[i]
    raise EpicsSadError('CA::open: PV の名前かハンドルではありません: %r' % (ch,))


def _as_list(v, name: str):
    if v is None:
        raise EpicsSadError('CA::read: 読めません: %s' % name)
    if hasattr(v, 'tolist'):
        v = v.tolist()
    return [float(x) for x in v] if isinstance(v, (list, tuple)) else [float(v)]


def _read_pv(p, name: str):
    if _is_text(_base_type(p)):
        v = p.get(as_string=True, timeout=STATE['timeout'])
        if v is None:
            raise EpicsSadError('CA::read: 読めません: %s' % name)
        return [str(v)]
    return _as_list(p.get(timeout=STATE['timeout']), name)


def _read_one(name: str):
    return _read_pv(_pv(name), name)


def _read_many(names):
    """PV のリストを読む。接続は並列、数値の PV は `caget_many` で一括 (SAD の CaOpen2・CaRead2 と同じく 1 往復に近い。300 個で 0.04 秒、1 つずつ読むと 5 秒)。"""
    pvs = _connect_all(names)
    out = [None] * len(names)
    num = [i for i, p in enumerate(pvs) if not _is_text(_base_type(p))]
    if num:
        vals = _epics().caget_many([names[i] for i in num], timeout=STATE['timeout'])
        for i, v in zip(num, vals):
            out[i] = _as_list(v, names[i])
    for i, p in enumerate(pvs):
        if out[i] is None:
            out[i] = _read_pv(p, names[i])
    return out


def CaOpen(*chs):
    """Return handles (real numbers) for the PV names. PV の名前から、ハンドル (実数) を返す (リスト・複数の名前も可)。"""
    flat: List[str] = []
    for c in chs:
        flat.extend(c if isinstance(c, (list, tuple)) else [c])
    _connect_all(flat)
    out = []
    for name in flat:
        if name not in _HANDLES:
            _HANDLES.append(name)
        out.append(float(_HANDLES.index(name) + 1))
    return out if (len(chs) != 1 or isinstance(chs[0], (list, tuple))) else out[0]


def _ca_error(op: str, e: Exception) -> EpicsSadError:
    return EpicsSadError('CA::%s: %s: %s' % (op, type(e).__name__, e))


def CaRead(ch, *more):
    """Read PV(s): list of reals, or list of strings (string/char/enum). PV を読む。数値は実数のリスト、文字列・char・enum は文字列のリスト。
    PV のリスト (または複数の引数) は、リストのリスト (接続は並列、数値の PV は一括で読む)。"""
    try:
        if more or isinstance(ch, (list, tuple)):
            names = [_resolve(c) for c in (list(ch) if isinstance(ch, (list, tuple)) else [ch]) + list(more)]
            return _read_many(names)
        return _read_one(_resolve(ch))
    except EpicsSadError:
        raise
    except Exception as e:                                      # pyepics の例外 (ChannelAccessGetFailure など) を、SAD 流のメッセージにする
        raise _ca_error('read', e) from e


def _finite(x, name: str):
    if isinstance(x, float) and not math.isfinite(x):
        raise EpicsSadError('CA::write: NaN・無限大は書けません (安全のため拒否): %s' % name)
    return x


def _put(p, name: str, value):
    r = p.put(value, wait=True, timeout=STATE['timeout'])
    if r != 1:                                                  # pyepics は、時間切れで -1 を返す (例外ではない)
        raise EpicsSadError('CA::write: 書き込みが完了しません (時間切れ。IOC には届いていて、あとで反映される可能性があります): %s' % name)


def _put_value(p, name: str, val):
    if isinstance(val, bool):
        val = float(val)
    if isinstance(val, str):
        _put(p, name, val)
        return
    if isinstance(val, (int, float)):
        val = _finite(float(val), name)
        _put(p, name, val)
        return
    if isinstance(val, (list, tuple)):
        if val and isinstance(val[0], str):
            raise EpicsSadError('CA::write: 文字列の配列は書けません (SAD も未対応): %s' % name)
        _put(p, name, [_finite(float(x), name) for x in val])
        return
    raise EpicsSadError('CA::write: 実数・文字列・実数のリストだけ書けます: %r' % (val,))


def CaWrite(ch, val=None, interp=None):
    """Write value(s) (only when writing is allowed), then return the value read back. 書いたあと、読み直した値を返す (書き込みを許していなければ、記録だけ)。
    NaN・無限大・時間切れ・型の合わない値は、書かずに (または書けずに) エラー。"""
    if READ_ONLY_BUILD:
        raise EpicsSadError('CA::write: 読み取り専用版です (書き込みの処理を持ちません)')
    if isinstance(ch, (list, tuple)):
        if val is None:
            vals = [1.0] * len(ch)                                 # SAD の CaWrite[chs_List] は {1} を書く (CaWrite@@[chs,{1}])
        else:
            if not isinstance(val, (list, tuple)) or len(val) != len(ch):
                raise EpicsSadError('CA::write: PV のリストと値のリストの長さが違います')
            vals = list(val)
        return [CaWrite(c, v, interp=interp) for c, v in zip(ch, vals)]
    try:
        name = _resolve(ch)
        p = _pv(name)
        if _write_allowed(name):
            _put_value(p, name, val)
            LOG.append((name, val, 'written'))
        else:
            msg = '[EPICS 書き込みなし] CaPut[%s, %r]\n' % (name, val)
            if interp is not None:
                interp.out.write(msg)                              # 台本の出力の流れ (notebook ではセルの出力)
            else:
                print(msg, end='')
            LOG.append((name, val, 'skipped'))
        return _read_pv(p, name)
    except EpicsSadError:
        raise
    except Exception as e:                                          # 型の合わない値 (enum に無い文字列など)・pyepics の例外
        raise _ca_error('write', e) from e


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
    if READ_ONLY_BUILD and write:
        raise ValueError('読み取り専用版では write=True にできません (書き込みの処理を持ちません)')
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
