# -*- coding: utf-8 -*-
"""EPICS の監視 (`CaMonitor`) を、pyepics で動かす。SAD の `Packages/CaSad2c.n` (CaMonitor のクラス) をそのまま使い、
その下の組み込み関数 `EPICS$CaOpen`・`EPICS$CaAddEvent`・`EPICS$CaPendIO` など (K64 では C・Fortran の `CaSearch_.c`・`tfepicsconstatcb.f`) を pyepics で作る。

    import pysad.epicssad_readonly as ep
    ep.install()                       # CaGet などと一緒に、監視の組み込み関数も登録される

台本 (K64 と同じ使い方):

    mon = CaMonitor["DEMO:CNT", ValueCommand:>Print[mon@Value[], mon@Severity[]], ConStatCommand:>Print[mon@ConStat[]]];
    mon@WaitValue[5];                  (* 最初の値が来るまで、最長 5 秒待つ *)
    After[10, TkReturn[]]; TkWait[];   (* 待つあいだ、値が変わるたびに ValueCommand が走る *)
    mon@Stop[];                        (* 監視をやめる。mon@Start[] で再開 *)

動かす条件: **`After`・`TkWait`・`TkReturn` が要る**。これらは SAD の `Tkinter.n` (Tcl/Tk) の関数なので、画面の接点を有効にする (環境変数 `PYSAD_GUI=1`、
または `PYSAD_SAD_PACKAGES`。docs/20)。画面が無い計算機では、Tk を開けないので、監視は動かない (`CaMonitor[...]` は作れるが、値が届かない)。
値の通知は、pyepics の別のスレッドから届くので、いったん待ち行列に入れ、`CaSad2c.n` の `DoPeriodicIO` が 5 ms ごとに呼ぶ `EPICS$CaPendIO` で、
台本のスレッドから `EPICS$ValueCB`・`EPICS$ConStatCB` を呼んで渡す (台本の変数は、台本のスレッドからだけ触る)。

K64 との違い・限界:
- 書き込みの処理 (`mon@Put[...]`・`PutCB`) は無い (`EPICS$CaPut`・`EPICS$CaPutCB` は「未対応」を表示するだけ)。読み取り専用版と同じ方針。
- 接続の状態の数は、`CaSad2c.n` の定数と同じ: 0 = 一度もつながらない、1 = つながっていた (切れた)、2 = つながっている、3 = 閉じた。
- 値の形は `CaGet` と同じ規則 (配列は PV の要素数まで 0 で埋める、char の配列は 1 文字の文字列のリスト)。`ValueType->String` を指定すると文字列で届く。
  enum の PV は、選択肢の文字列でなく数 (添え字) で届く (K64 の `ValueType` 省略 (= −1、元の型) の動作を、偽の IOC では確かめていない)。
- 重大度・時刻: `Severity[]` は EPICS の alarm の重大度 (0〜3)、`TimeStamp[]` は EPICS の基準時 (1990 年) からの秒に `CaSad2c.n` が 2840173210 を足した値 (1900 年基準)。
- 本物の制御系では確認していない (偽の IOC (caproto) での試験と、K64 の gs の出力との照合だけ)。

K64 (gs) との照合 (偽の IOC、WSL のビルド): `K64_EPICS_build_test_20261130/gs_tests/monitor_test2.sad` と同じ台本の出力が、pysad と一致する (試験 `test_epics_monitor.py`)。
K64 の癖で、pysad も同じにしたもの: 複数の PV の `CaMonitor` の `PositionL[]` は 0 を返す (K64 は `pos` を `n` に設定しない)。
"""
from __future__ import annotations

import collections
import threading
from typing import Any, Deque, Dict, List, Optional

from . import epicssad as _es

_NAME_PREFIX = 'EPICS$'
_CHAN: Dict[int, Dict[str, Any]] = {}          # chid → {'pv', 'name', 'cb' (添え字の表)}
_EVENTS: Dict[int, tuple] = {}                 # evid → (chid, pyepics の callback の添え字)
_QUEUE: Deque[tuple] = collections.deque()     # pyepics の別スレッドからの通知 ('con', chid, 状態) / ('val', chid, 値, [状態, 重大度, 時刻])
_LOCK = threading.Lock()
_NEXT = {'chid': 0, 'evid': 0}


def _sym_call(interp, name: str, *args):
    S = _es_sad()
    return interp.eval_expr(S.Expr(S.Sym(name), [S._Lit(a) for a in args]))


def _es_sad():
    from . import sadscript
    return sadscript


def _on_conn(chid: int):
    def cb(pvname=None, conn=None, **kw):
        _QUEUE.append(('con', chid, 2 if conn else 1))
    return cb


_PUMP = {'on': False}
PUMP_MS = 5                                    # 通知を台本のスレッドに渡す間隔 [ms] (K64 の CaSad2c.n の DoPeriodicIO の 0.005 秒に合わせた)


def _start_pump(interp) -> None:
    """Tk の事象の待ち (TkWait) の中で、PUMP_MS ごとに届いた通知を台本に渡す (`CaSad2c.n` の DoPeriodicIO は `After[5, ...]` = 5 秒ごとで遅すぎる。
    K64 は C の側が直接呼ぶ)。Tk の窓 (tclbridge) が無いとき・すでに動いているときは何もしない"""
    br = getattr(interp, 'tclbridge', None)
    if br is None or _PUMP['on']:
        return
    if br.root is None:                         # まだ Tk の窓が無い (TkWait の前に CaMonitor を作った) ので作る。空の窓は隠す
        br.create_interp([])
        try:
            br.root.withdraw()
        except Exception:
            pass
    root = br.root
    _PUMP['on'] = True

    def tick():
        try:
            _deliver(interp)
        except Exception as e:                  # 台本のエラーで止めない (表示して続ける)
            interp.out.write('???EPICS::monitor: %s: %s\n' % (type(e).__name__, e))
        if _CHAN:
            root.after(PUMP_MS, tick)
        else:
            _PUMP['on'] = False
    root.after(PUMP_MS, tick)


def ca_open(name, interp=None):
    """EPICS$CaOpen[name]: チャンネルを開き、ハンドル (正の実数) を返す。つながると `EPICS$ConStatCB[chid, 2]` が呼ばれる"""
    ep = _es._epics()
    if interp is not None:
        _start_pump(interp)
    with _LOCK:
        _NEXT['chid'] += 1
        chid = _NEXT['chid']
    pv = ep.PV(str(name), connection_callback=_on_conn(chid), auto_monitor=True)
    _CHAN[chid] = {'pv': pv, 'name': str(name)}
    return chid


def ca_add_event(chid, vtype, evflag):
    """EPICS$CaAddEvent[chid, vtype, evflag]: 値の監視を始める (すぐに現在の値の通知が来る)。vtype = 0: 文字列、6: 実数、−1: 元の型"""
    c = _CHAN.get(int(chid))
    if c is None:
        return 0
    pv = c['pv']
    count0 = int(getattr(pv, 'count', 1) or 1)
    text = (int(vtype) == 0) or _es._is_text(_es._base_type(pv))
    chars = _es._char_array(pv)
    cid = int(chid)

    def cb(pvname=None, value=None, count=None, status=None, severity=None, timestamp=None, **kw):
        md = {'value': value, 'status': status, 'severity': severity, 'timestamp': timestamp}
        n = int(count if count else count0)
        pk = _es._pack(md, max(n, count0), text, c['name'], chars)
        _QUEUE.append(('val', cid, pk[0], [pk[1], pk[2], pk[3]]))

    idx = pv.add_callback(cb, run_now=True)
    with _LOCK:
        _NEXT['evid'] += 1
        evid = _NEXT['evid']
    _EVENTS[evid] = (cid, idx)
    return evid


def ca_clear_event(evid):
    """EPICS$CaClearEvent[evid]: 監視をやめる"""
    ev = _EVENTS.pop(int(evid), None)
    if ev is not None:
        c = _CHAN.get(ev[0])
        if c is not None:
            c['pv'].remove_callback(ev[1])
    return None


def ca_clear_channel(chid):
    """EPICS$CaClearChannel[chid]: チャンネルを閉じる (そのハンドルの未配達の通知は捨てる)"""
    c = _CHAN.pop(int(chid), None)
    if c is not None:
        for e, (ci, idx) in list(_EVENTS.items()):
            if ci == int(chid):
                _EVENTS.pop(e, None)
        try:
            c['pv'].disconnect()
        except Exception:
            pass
    return None


def ca_host_name(chid):
    c = _CHAN.get(int(chid))
    return str(getattr(c['pv'], 'host', '') or '') if c else ''


def _deliver(interp) -> int:
    n = 0
    while True:
        try:
            item = _QUEUE.popleft()
        except IndexError:
            break
        if item[1] not in _CHAN:
            continue
        n += 1
        if item[0] == 'con':
            _sym_call(interp, 'EPICS$ConStatCB', float(item[1]), float(item[2]))
        else:
            _sym_call(interp, 'EPICS$ValueCB', float(item[1]), item[2], [float(x) for x in item[3]])
    return n


def ca_pend_io(t=0.0, interp=None):
    """EPICS$CaPendIO[t]・EPICS$CaPendEvent[t]: 届いている通知を、台本のスレッドで、`EPICS$ConStatCB`・`EPICS$ValueCB` に渡す"""
    _deliver(interp)
    return None


def ca_noop(*a):
    return None


def ca_put_unsupported(*a, interp=None):
    if interp is not None:
        interp.out.write('???EPICS::notimplemented: CaMonitor の Put (書き込み) は、pysad では対応しません (読み取りだけ)\n')
    return None


FUNCTIONS = {
    'EPICS$CaOpen': ca_open, 'EPICS$CaAddEvent': ca_add_event, 'EPICS$CaClearEvent': ca_clear_event,
    'EPICS$CaClearChannel': ca_clear_channel, 'EPICS$CaHostName': ca_host_name, 'EPICS$CaPendIO': ca_pend_io,
    'EPICS$CaPendEvent': ca_pend_io, 'EPICS$CaInit': ca_noop, 'EPICS$CaFlushIO': ca_noop,
    'EPICS$CaPut': ca_put_unsupported, 'EPICS$CaPutCB': ca_put_unsupported,
}
