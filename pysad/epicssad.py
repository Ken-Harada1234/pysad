# -*- coding: utf-8 -*-
"""SAD's EPICS functions (CaGet, CaPut, CaRead, CaWrite, CaOpen, CaClose) implemented with pyepics, for SAD scripts run by pysad.
SAD の EPICS の関数 (CaGet・CaPut・CaRead・CaWrite・CaOpen・CaClose) を、pyepics で動かす。台本はそのまま、土台だけが pyepics。

    import pysad.epicssad as ep
    ep.install()                                   # 読み取りだけ。書き込みは記録だけで、実行しない
    ep.install(write=True, allow=('DEMO:MAG:',))   # 書き込みを許す。allow は、書いてよい PV の前置き (省くと全部)

SAD の `CaSad.n`・C の `CaSearch_.c` (`cagetrealfinish_`・`cagetstringfinish_`) と、サーバの gs の出力に合わせた戻り値:
- `CaGet[PV]` は、4 要素のリスト **`{値, 状態, 重大度, 時刻}`** を返す (現在の SAD (gs) の出力と同じ形)。値は、要素数 1 の PV は数値 (文字列・enum は文字列。enum は選択肢の文字列)、
  2 以上の PV は、そのリスト (配列の PV では `CaGet[PV][1]` が配列全体)。状態・重大度は EPICS のアラームの状態・重大度、時刻は EPICS の基準時 (1990 年) からの秒。PV のリストを渡すと、リストのリスト。
- `CaPut[PV, 値]` は、書いたあとに読み直した値 (`CaGet` と同じ 4 要素の形) を返す。値は、実数・文字列・実数のリスト (配列の PV)。`CaPut[PVのリスト, 値のリスト]` は 1 つずつ。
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
本物の制御系では確認していない (偽の IOC (caproto) での試験だけ)。監視 (`CaMonitor`) は `epicsmon.py` (SAD の `CaSad2c.n` を使う。画面の接点が要る)。文字列の配列の書き込み・alarm の重大度は未対応。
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
    except Exception as e:                  # 読み込めるが壊れている (libca が見つからない・CA の初期化に失敗、など)
        raise EpicsSadError('pyepics を読み込めません (libca が見つからない・環境変数の誤りなど): %s: %s' % (type(e).__name__, e)) from e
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


def _char_array(p) -> bool:
    """要素数が 2 以上の char の PV (gs は、1 文字の文字列のリストで返す。文字列ではない)"""
    return _base_type(p) == 'char' and (p.count or 1) > 1


def _char_list(v, count: int) -> list:
    """char の配列を、gs と同じ形 (1 文字の文字列のリスト。コード 0 は空文字列) にして、PV の要素数まで、空文字列で埋める"""
    if hasattr(v, 'tolist'):
        v = v.tolist()
    if isinstance(v, (bytes, str)):
        v = [ord(c) for c in (v.decode('latin-1') if isinstance(v, bytes) else v)]
    out = [chr(int(x) & 0xFF) if int(x) != 0 else '' for x in v]
    return out + [''] * max(0, count - len(out))


def _resolve(ch) -> str:
    """文字列の PV 名か、CaOpen のハンドル (実数) から、PV の名前にする"""
    if isinstance(ch, str):
        return ch
    if isinstance(ch, (int, float)) and not isinstance(ch, bool):
        i = int(round(ch)) - 1
        if 0 <= i < len(_HANDLES):
            return _HANDLES[i]
    raise EpicsSadError('CA::open: PV の名前かハンドルではありません: %r' % (ch,))


EPICS_EPOCH_OFFSET = 631152000.0            # EPICS の基準時 (1990-01-01) と UNIX の基準時 (1970-01-01) の差 [s]


def _scalar_or_list(v, count, text: bool, name: str, chars: bool = False):
    """値の形: 要素数 1 の PV は数値 (文字列は str)、2 以上は、そのリスト (gs の CaGet と同じ)。
    配列は、PV の要素数 (count) まで 0 で埋める (gs は、PV の要素数の配列を作って、サーバが返した分だけ入れる。返ってこなかった分は 0)。
    char の配列は、1 文字の文字列のリスト (gs と同じ)"""
    if v is None:
        raise EpicsSadError('CA::read: 読めません: %s' % name)
    if chars:
        return _char_list(v, int(count or 0))
    if text:
        return str(v)
    if hasattr(v, 'tolist'):
        v = v.tolist()
    if isinstance(v, (list, tuple)):
        if count == 1 and len(v) == 1:
            return float(v[0])
        out = [float(x) for x in v]
        return out + [0.0] * max(0, int(count or 0) - len(out))
    return float(v)


def _pack(md, count, text: bool, name: str, chars: bool = False):
    """pyepics のメタデータ付きの値 (dict) を、gs の CaGet と同じ `[値, 状態 (alarm status), 重大度 (alarm severity), 時刻 (EPICS の基準時からの秒)]` にする"""
    if md is None:
        raise EpicsSadError('CA::read: 読めません: %s' % name)
    st = float(md.get('status', 0) or 0)
    sv = float(md.get('severity', 0) or 0)
    if md.get('posixseconds') is not None:
        ts = float(md['posixseconds']) - EPICS_EPOCH_OFFSET + float(md.get('nanoseconds', 0) or 0) * 1e-9
    elif md.get('timestamp') is not None:
        ts = float(md['timestamp']) - EPICS_EPOCH_OFFSET
    else:
        ts = 0.0
    return [_scalar_or_list(md.get('value'), count, text, name, chars), st, sv, ts]


def _read_pv(p, name: str):
    """1 つの PV を読む: `[値, 状態, 重大度, 時刻]`。値は、要素数 1 なら数値・文字列、2 以上ならリスト (string・char・enum は文字列)"""
    chars = _char_array(p)
    text = _is_text(_base_type(p)) and not chars
    try:
        md = p.get_with_metadata(as_string=text, use_monitor=False, timeout=STATE['timeout'])
    except (AttributeError, TypeError):                   # メタデータ付きの読み出しが無い古い pyepics: 値だけ読む (状態・重大度・時刻は 0)
        md = {'value': p.get(as_string=text, timeout=STATE['timeout'])}
    return _pack(md, p.count, text, name, chars)


def _read_one(name: str):
    return _read_pv(_pv(name), name)


def _read_many(names):
    """PV のリストを読む。接続は並列、読み出しも、先に全部を送ってから受け取る (SAD の CaOpen2・CaRead2 と同じく 1 往復に近い。300 個で 0.1 秒、1 つずつ読むと 5 秒)。
    pyepics の低水準の API が使えないときは、1 つずつ読む"""
    pvs = _connect_all(names)
    out = [None] * len(pvs)
    # enum は、選択肢の文字列 (enum_strs) を別に引く必要があるので、一括から外して、1 つずつ読む (低水準の API は、選択肢の番号の文字列 '0' を返す)
    batch = [i for i, p in enumerate(pvs) if _base_type(p) != 'enum' and not _char_array(p)]
    try:
        from epics import ca
        texts = {i: _is_text(_base_type(pvs[i])) for i in batch}
        ftypes = {i: ca.promote_type(pvs[i].chid, use_time=True) for i in batch}
        for i in batch:
            ca.get_with_metadata(pvs[i].chid, ftype=ftypes[i], as_string=texts[i], wait=False)
        ca.poll()
        for i in batch:
            md = ca.get_complete_with_metadata(pvs[i].chid, ftype=ftypes[i], timeout=STATE['timeout'], as_string=texts[i])
            out[i] = _pack(md, pvs[i].count, texts[i], names[i])
    except EpicsSadError:
        raise
    except Exception:                                      # 低水準の API の違い・失敗: 1 つずつ読み直す (遅いが、確実)
        for i in batch:
            out[i] = None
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


_INT_RANGE = {'short': (-32768, 32767), 'int': (-2 ** 31, 2 ** 31 - 1), 'long': (-2 ** 31, 2 ** 31 - 1),
              'char': (-128, 255), 'uchar': (0, 255), 'ushort': (0, 65535), 'uint': (0, 2 ** 32 - 1), 'ulong': (0, 2 ** 32 - 1)}
_MAX_STRING = 39                                           # EPICS の文字列 (DBF_STRING) は、40 バイト (終端の 0 を含む)。gs も 39 文字で切る


def _convert_number(p, name: str, x: float):
    """実数を、PV の型に合わせる (gs は、実数で送って、サーバが PV の型に直す)。整数の PV には、0 の方へ切り捨てる (12.7 → 12。gs と同じ)。
    型の範囲の外・enum の選択肢の外は、書かずにエラー (gs は書かない・または、落ちる (K64 の enum の範囲外は gs が異常終了する))。
    文字列の PV には、Python の表記 ('12.0'・'0.1'。gs が相手にした IOC (caproto) の変換と同じ。本物の IOC の変換とは、書き方が違うことがある)"""
    t = _base_type(p)
    if t == 'string':
        return repr(float(x))
    if t == 'enum':
        n = int(x)
        strs = list(getattr(p, 'enum_strs', None) or [])
        if n != x or n < 0 or (strs and n >= len(strs)):
            raise EpicsSadError('CA::write: enum の選択肢の番号の外です (0〜%d): %s = %r' % (max(len(strs) - 1, 0), name, x))
        return n
    if t in _INT_RANGE:
        lo, hi = _INT_RANGE[t]
        n = int(x)                                         # 0 の方へ切り捨て
        if n < lo or n > hi:
            raise EpicsSadError('CA::write: %s の範囲 (%d〜%d) の外です: %s = %r' % (t, lo, hi, name, x))
        return n
    return float(x)


def _put_value(p, name: str, val):
    t = _base_type(p)
    n = int(p.count or 1)
    if isinstance(val, bool):
        val = float(val)
    if isinstance(val, str):
        if t == 'string':
            b = val.encode('utf-8')[:_MAX_STRING]          # 39 バイトで切る (gs と同じ。長い文字列は、黙って切られる)
            val = b.decode('utf-8', errors='ignore')
        _put(p, name, val)
        return
    if isinstance(val, (int, float)):
        x = _finite(float(val), name)
        v = _convert_number(p, name, x)
        if n > 1 and t != 'string':
            v = [v]                                        # 配列の PV に実数 1 つ: 先頭の 1 要素だけ書く (gs と同じ)
        _put(p, name, v)
        return
    if isinstance(val, (list, tuple)):
        if val and isinstance(val[0], str):
            raise EpicsSadError('CA::write: 文字列の配列は書けません (SAD も未対応): %s' % name)
        _put(p, name, [_convert_number(p, name, _finite(float(x), name)) for x in val][:n])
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
    from . import epicsmon                                       # CaMonitor の下の組み込み関数 (EPICS$CaOpen など。docs/38)
    interps = list(interps)
    for name, fn in epicsmon.FUNCTIONS.items():
        pyfunc.register(name, fn, override=True, interps=interps)
    for I in interps:
        for nm in pyfunc.EPICS_UNIMPLEMENTED:                    # 「未実装」の案内を外す (CaMonitor は CaSad2c.n が定義する)
            I.builtins.pop(nm, None)
        from . import pkgload
        pk = pkgload.packages_dir()
        if pk and 'CaMonitor' not in I.downvalues:
            I.autoload.setdefault('CaMonitor', pk + 'CaSad2c.n')


def uninstall(interps: Iterable = ()) -> None:
    """Unregister the Ca* functions. 登録を外す。"""
    from . import pyfunc
    for name in FUNCTIONS:
        pyfunc.unregister(name, interps=interps)
    from . import epicsmon
    for name in epicsmon.FUNCTIONS:
        pyfunc.unregister(name, interps=interps)
    _PVS.clear()
    del _HANDLES[:]
