# -*- coding: utf-8 -*-
"""Call Python functions from SAD scripts: register a Python function under a SAD name, and call it as `Name[args]` in the script.
SAD の台本から Python の関数を呼ぶ。Python の関数を SAD の関数の名前で登録すると、台本の中で `名前[引数]` と書いて呼べる。

使い方 (notebook では `sad.register`、マジックを使わないときは `pysad.register_function`):

    import epics
    sad.register('CaGet', lambda pv: epics.caget(pv))          # SAD の台本の CaGet[...] が、この Python の関数になる

    @sad.function('ShowOrbit')                                 # デコレータの形
    def show_orbit(pos, title='orbit'):
        import matplotlib.pyplot as plt
        plt.plot(pos); plt.title(title); plt.show()

    %%sad --continue
    Do[ v = CaGet["DEMO:BPM:X"][1];
        If[v > 0.5, ShowOrbit[i, title->"over"]; Break[], Null], {i, 1, 10}];

- **式の単位**で呼ぶので、`Do[]`・`If[]`・`Module[]` の中でも、SAD の構造と評価の順序は、そのまま。
- 値の変換: SAD の数 (`True` は 1.0)・文字列・リスト・複素数は、そのまま Python の `float`・`str`・`list`・`complex`。`Null` は `None`。
  Python の戻り値は、`None`→`Null`、`bool`・`int`→`float`、numpy の配列・スカラー→リスト・`float`、`tuple`→リスト。
- 引数の最後の `名前->値` は、Python のキーワード引数 (`name=値`) になる。関数が `interp` という名前の引数を持つときは、今の解釈器が渡る。
- Python の関数が例外を出すと、`???Python::error: 名前[...]: 型: 内容` を表示して `$Failed` を返し、台本は続く (SAD のエラーと同じ流儀)。
- `PythonEval["式"]`: 登録せずに、文字列の Python の式を評価する (notebook の名前空間で)。式でなければ文として実行して `Null` を返す。
- SAD がすでに持つ名前 (`Print` など) の登録は、`override=True` でない限り拒否する。SAD のパッケージが自動で読み込む名前 (`CaGet` など) は、登録できる (登録が優先)。

登録は、プロセスの中で 1 つの表 (`REGISTRY`) に持つ。`%%sad` は実行のたびに新しい解釈器を作るので、`Interp.__init__` の最後で、その表の関数を入れる (`attach`)。
限界: 任意の Python のコードが動く (notebook に自分で書くコードと同じ。信頼できない台本を `PythonEval[...]` で動かさない)。EPICS・matplotlib などは、この機能の使い方の例で、pysad の依存ではない。
"""
from __future__ import annotations

import inspect
import re
import sys
from typing import Any, Callable, Dict, Iterable, Optional

REGISTRY: Dict[str, Callable] = {}          # 名前 → Python の関数 (プロセスで 1 つ)
NAMESPACE: Dict[str, Any] = {}              # PythonEval["式"] を評価する名前空間 (notebook では IPython の user_ns に差し替える)
_NAME_RE = re.compile(r'^[A-Za-z$][A-Za-z0-9$]*$')
_RESERVED = {'PythonEval'}
TRACEBACK = False                           # True のとき、例外の Python のトレースバックも出す (`sad.debug = True`)
_BASE: Optional[frozenset] = None           # SAD が自分で持つ名前 (組み込み関数・SAD で書かれた関数)。衝突の検査に使う


def _sad():
    from . import sadscript
    return sadscript


# ---------------------------------------------------------------------- 値の変換
def to_py(x):
    """Convert a SAD value to a Python value: Null -> None, lists recursively, numbers/strings/symbols/Rules as they are.
    SAD の値を Python の値にする。Null は None、リストは中身も、数・文字列・記号・Rule はそのまま。"""
    S = _sad()
    if isinstance(x, S._Null):
        return None
    if isinstance(x, list):
        return [to_py(i) for i in x]
    return x


def to_sad(v):
    """Convert a Python return value to a SAD value: None -> Null, bool/int -> float, numpy -> list/float, tuple -> list.
    Python の戻り値を SAD の値にする。None は Null、bool・int は float (SAD の True は 1.0)、numpy は list・float、tuple は list。"""
    S = _sad()
    if v is None:
        return S.Null
    if isinstance(v, bool):
        return 1.0 if v else 0.0
    if isinstance(v, (int, float, complex)):
        return float(v) if not isinstance(v, complex) else v
    if isinstance(v, str):
        return v
    if isinstance(v, (S.Sym, S._Null, S.Rule)):
        return v
    if hasattr(v, 'tolist'):                             # numpy の配列・スカラー
        return to_sad(v.tolist())
    if isinstance(v, (list, tuple)):
        return [to_sad(i) for i in v]
    raise TypeError('SAD の値にできない型です: %s' % type(v).__name__)


def _failed():
    return _sad().Sym('$Failed')


# ---------------------------------------------------------------------- 呼び出しの包み
def _wants_interp(fn: Callable) -> bool:
    try:
        return 'interp' in inspect.signature(fn).parameters
    except (TypeError, ValueError):
        return False


def _split_args(args):
    """引数の並びを (位置引数, キーワード引数) に分ける。最後にまとまった `名前->値` (Rule) は、キーワード引数 `名前=値` にする。"""
    S = _sad()
    pos = list(args)
    kw = {}
    while pos and isinstance(pos[-1], S.Rule):
        r = pos.pop()
        key = r.lhs.name if isinstance(r.lhs, S.Sym) else str(r.lhs)
        kw[key] = to_py(r.rhs)
    kw = dict(reversed(list(kw.items())))                 # 書いた順に戻す
    return [to_py(a) for a in pos], kw


def _write_traceback(interp) -> None:
    """TRACEBACK が True のとき、今の例外の Python のトレースバックを、SAD の出力の流れに書く"""
    if TRACEBACK:
        import traceback
        interp.out.write(traceback.format_exc())


def _make(interp, name: str) -> Callable:
    def call(args):
        fn = REGISTRY.get(name)
        if fn is None:
            interp.out.write('???Python::unregistered: %s[...]: 登録が外されています\n' % name)
            return _failed()
        try:
            pos, kw = _split_args(args)
            if _wants_interp(fn) and 'interp' not in kw:
                kw['interp'] = interp
            return to_sad(fn(*pos, **kw))
        except Exception as e:                            # SAD のエラーと同じ流儀: 表示して $Failed を返し、台本は続く (中断の KeyboardInterrupt は通す)
            interp.out.write('???Python::error: %s[...]: %s: %s\n' % (name, type(e).__name__, e))
            _write_traceback(interp)
            return _failed()
    return call


def _make_python_eval(interp) -> Callable:
    def call(args):
        try:
            if not args or not isinstance(args[0], str):
                raise TypeError('PythonEval[...] の引数は、Python の式の文字列です')
            code = args[0]
            ns = NAMESPACE
            try:
                value = eval(code, ns)
            except SyntaxError:
                exec(code, ns)                            # 式でなければ文として実行 (代入など)。値は Null
                return _sad().Null
            return to_sad(value)
        except Exception as e:
            interp.out.write('???Python::error: PythonEval[...]: %s: %s\n' % (type(e).__name__, e))
            _write_traceback(interp)
            return _failed()
    return call


EPICS_NAMES = ('CaGet', 'CaPut', 'CaRead', 'CaWrite', 'CaOpen', 'CaClose')       # SAD の EPICS の関数 (pysad は、登録されるまで、これらを持たない)


EPICS_UNIMPLEMENTED = ('CaMonitor', 'CaOpenMonitor')                               # SAD の EPICS の監視 (値が変わると ValueCommand を実行する。pysad では未実装)


def _make_epics_unimplemented(interp, name: str) -> Callable:
    """EPICS の監視の関数が呼ばれたとき、未実装であることと、代わりの方法を表示して `$Failed` を返す (何も言わずに、式がそのまま返るのを防ぐ)"""
    def call(args):
        interp.out.write('???EPICS::notimplemented: %s[...]: EPICS の監視 (CaMonitor) は、`import pysad.epicssad_readonly as ep; ep.install()` のあとで、'
                         '画面の接点 (環境変数 PYSAD_GUI=1) があるときに使えます (CaOpenMonitor は未実装)。'
                         '値の読み出しだけなら `CaGet[PV][1]` (docs/38 §6.1)\n' % name)
        return _failed()
    return call


def _make_epics_hint(interp, name: str) -> Callable:
    """EPICS の関数を登録する前に呼ばれたとき、使い方を表示して `$Failed` を返す (何も言わずに、式がそのまま返るのを防ぐ)"""
    def call(args):
        interp.out.write('???EPICS::notinstalled: %s[...]: pysad の EPICS の関数は、`import pysad.epicssad_readonly as ep; ep.install()` のあとで使えます '
                         '(pyepics が要ります。書き込みを許す版は `pysad.epicssad`。docs/38 §6.1)\n' % name)
        return _failed()
    return call


def attach(interp) -> None:
    """Put the registered Python functions and `PythonEval[...]` into an interpreter's builtins (called at the end of Interp.__init__).
    登録した Python の関数と `PythonEval[...]` を、解釈器の builtins に入れる (Interp.__init__ の最後に呼ぶ)。"""
    for name in REGISTRY:
        interp.builtins[name] = _make(interp, name)
    for name in EPICS_NAMES:                                  # EPICS の関数が登録されていないとき: 黙って式が返るのでなく、使い方を案内する
        if name not in REGISTRY:
            interp.builtins[name] = _make_epics_hint(interp, name)
    for name in EPICS_UNIMPLEMENTED:
        if name not in REGISTRY and 'EPICS$CaOpen' not in REGISTRY:       # 監視の組み込み (epicsmon) が登録されていれば、CaMonitor は CaSad2c.n が定義する
            interp.builtins[name] = _make_epics_unimplemented(interp, name)
    interp.builtins['PythonEval'] = _make_python_eval(interp)
    interp._pyfunc_names = set(REGISTRY) | _RESERVED | set(EPICS_NAMES) | set(EPICS_UNIMPLEMENTED)


def _base_names() -> frozenset:
    """SAD が自分で持つ名前 (組み込み関数・SAD で書かれた関数)。登録した名前と `Python` は除く。一度だけ、使い捨ての解釈器で調べる。"""
    global _BASE
    if _BASE is None:
        probe = _sad().Interp()
        ours = getattr(probe, '_pyfunc_names', set())
        _BASE = frozenset((set(probe.builtins) | set(probe.downvalues)) - ours)
    return _BASE


# ---------------------------------------------------------------------- 登録
def register(name: str, fn: Optional[Callable] = None, override: bool = False, interps: Iterable = ()):
    """Register Python function `fn` as SAD function `name` (use as a decorator when `fn` is omitted). `interps`: existing interpreters to add it to too.
    SAD の関数 `name` として Python の関数 `fn` を登録する (`fn` を省くとデコレータ)。`interps`: すでにある解釈器にも入れる。
    SAD がすでに持つ名前は、override=True でない限り ValueError (自分が登録した名前の再登録は、置き換える)。"""
    if fn is None:
        def deco(f):
            register(name, f, override=override, interps=interps)
            return f
        return deco
    if not isinstance(name, str) or not _NAME_RE.match(name):
        hint = ' (`_` は SAD ではパターンの記号なので、名前に使えません。`sad.register("ShiftUp", 関数)` のように SAD の名前を指定してください)' if isinstance(name, str) and '_' in name else ''
        raise ValueError('SAD の名前は、英字か $ で始まる、英数字と $ だけです: %r%s' % (name, hint))
    if name in _RESERVED:
        raise ValueError('%s は pysad の予約の名前です' % name)
    if not callable(fn):
        raise TypeError('登録するものは呼べる関数です: %r' % (fn,))
    if name not in REGISTRY and name in _base_names() and not override:
        raise ValueError('%s は SAD にある名前です (置き換えるなら override=True)' % name)
    REGISTRY[name] = fn
    for I in interps:
        I.builtins[name] = _make(I, name)
        names = getattr(I, '_pyfunc_names', None)
        if names is not None:
            names.add(name)
    return fn


def unregister(name: str, interps: Iterable = ()) -> bool:
    """Remove a registered function (and from the given interpreters). Returns True if it was registered.
    登録した関数を外す (渡した解釈器からも)。登録されていたら True。"""
    found = REGISTRY.pop(name, None) is not None
    for I in interps:
        if name in getattr(I, '_pyfunc_names', ()):
            I.builtins.pop(name, None)
            I._pyfunc_names.discard(name)
    return found


def registered() -> Dict[str, Callable]:
    """Return a copy of the registry (name -> Python function).
    登録の表 (名前 → Python の関数) の写しを返す。"""
    return dict(REGISTRY)
