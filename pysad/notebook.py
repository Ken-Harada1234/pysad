# -*- coding: utf-8 -*-
"""Run SAD lattice and command text pasted into a Jupyter / IPython notebook (the `%%sad` cell magic).
Jupyter / IPython のセルに貼った SAD のラティスとコマンドを実行する (`%%sad` セルのマジック)。

使い方 (Jupyter・VS Code・JupyterLab の notebook):

    %load_ext pysad.notebook          # 最初に 1 回。`sad` (Session) が名前空間に入る

    %%sad lattice                     # ラティスファイルの中身をそのまま貼る (実行せず保存。同じ名前のセルを再実行すると置き換わる)
    ...

    %%sad                             # コマンドファイルの中身をそのまま貼る。保存したラティス + このセルを、最初から実行する
    FFS; USE RING; CELL; CALC; ...    # (SAD の `gs ラティス コマンド` と同じ)

    %%sad --continue                  # 前の実行の状態の続きに、FFS の文を流す (FIT のあとに Twiss、など)

マジックを使わずに Python から書くとき (`r'''...'''` なら引用符とバックスラッシュをそのまま書ける):

    import pysad
    pysad.run(r'''...ラティスとコマンド...''')

実行のあとの状態は `sad.ffs` (FFS)・`sad.interp` (インタプリタ)。SAD の式の値は `sad.value('Twiss["NX","$$$"]')` で Python の値として取れる。

注意: `--continue` で流せるのは FFS 部の文 (USE・CALC・FIT・GO・Twiss[] など)。要素・LINE の定義は、新しい `%%sad` のセル (最初からの実行) に書く。
`stop;` のあとでも `--continue` は使える (停止の印を解除する)。
IPython の仕様で、セルのマジックの本文は変換されずに渡る (`!` で始まる行の SAD のコメントも、そのまま SAD に届く)。
"""
from __future__ import annotations

import os
import re
import shlex
import sys
from typing import Dict, Optional


_TABLE_ROW = re.compile(r'^\S+\s+[f ]\s*[A-Z][A-Z0-9]{0,5}\s+(?:#+|[-+]?[0-9][0-9.eE+-]*)\s+[#0-9]\s+[-+]?[0-9]')
_MATCHED = re.compile(r'^\s*Matched\.')


def _is_table_line(line: str) -> bool:
    """CALC・GO のあとに出る光学の表の行 (` Matched. (…)` の行と、`名前 f 関数 目標 点数 現在値` の行) か。Print の出力・エラー (???)・FIT の経過は、含まない"""
    return bool(_MATCHED.match(line) or _TABLE_ROW.match(line))


class _QuietOut:
    """Wrap an output stream and drop only the optics-table lines of CALC/GO (everything else, including Print output and `???` errors, passes through).
    出力の流れを包んで、CALC・GO の光学の表の行だけを捨てる (`%%sad -q`)。Print の出力・エラー・FIT の経過は、そのまま通す。行ごとに見るので、
    1 行に満たない出力は、改行が来るまで持ち、`finish()` で出す。"""

    def __init__(self, out) -> None:
        self._out = out
        self._buf = ''

    def write(self, s):
        self._buf += s
        *lines, self._buf = self._buf.split('\n')
        for ln in lines:
            if not _is_table_line(ln):
                self._out.write(ln + '\n')
        return len(s)

    def flush(self) -> None:
        if hasattr(self._out, 'flush'):
            self._out.flush()

    def finish(self) -> None:
        """改行で終わっていない残りを出す"""
        if self._buf:
            if not _is_table_line(self._buf):
                self._out.write(self._buf)
            self._buf = ''

    def __getattr__(self, name):
        return getattr(self._out, name)


class Session:
    """Holds the stored lattice texts and the state of the last run.
    保存したラティスの文字列と、最後の実行の状態 (FFS・インタプリタ) を持つ。"""

    def __init__(self) -> None:
        self.lattices: Dict[str, str] = {}      # 名前 → ラティスの文字列 (挿入順に連結する。同じ名前は置き換える)
        self.ffs = None
        self.interp = None
        self.quiet = False                      # True なら、`%%sad` の CALC の光学の表を、セルごとの -q なしでも隠す (`sad.quiet = True`)

    def __repr__(self) -> str:
        return '<pysad.notebook.Session lattices=%s, ran=%s>' % (list(self.lattices), self.interp is not None)

    # ------------------------------------------------------------------ ラティス
    def add_lattice(self, text: str, name: str = 'main') -> None:
        """Store (or replace) a lattice text under `name`.
        ラティスの文字列を名前 `name` で保存する。同じ名前なら置き換える (セルを再実行しても重ならない)。"""
        self.lattices[name or 'main'] = text

    def clear_lattices(self) -> None:
        """Forget the stored lattices (the last run is kept).
        保存したラティスだけを捨てる (最後の実行の状態は残す)。"""
        self.lattices.clear()

    def reset(self) -> None:
        """Forget the stored lattices and the last run.
        保存したラティスと、最後の実行の状態を捨てる。"""
        self.clear_lattices()
        self.ffs = None
        self.interp = None

    # ------------------------------------------------------------------ 実行
    def run(self, src: str, cont: bool = False, out=None, quiet: Optional[bool] = None) -> None:
        """Run `src`: from scratch (stored lattices + src, like `gs lattice command`), or with cont=True in the state of the previous run (FFS statements only; RuntimeError if there is none).
        `src` を実行する。
        cont=False: 保存したラティス + src を連結して、最初から実行する (gs の `ラティス コマンド` と同じ。FFS の文の前に `FFS;` が要る)。
        cont=True: 前の実行の状態に、src の FFS の文を流す。まだ実行していなければ RuntimeError。"""
        out = out if out is not None else sys.stdout
        q = self.quiet if quiet is None else quiet           # quiet=True: CALC の光学の表の行だけを隠す (Print の出力とエラーは残す)
        qout = _QuietOut(out) if q else None
        use = qout if qout is not None else out
        try:
            if cont:
                if self.interp is None:
                    raise RuntimeError('--continue: 続きにする実行がまだありません。先に `%%sad` のセルを (--continue なしで) 実行してください')
                self._resume_state(use)
                try:
                    self.interp.run(src, 'ffs')
                except SystemExit:
                    pass
                return
            from .ffscmd import run_sad_string
            text = ''.join(t.rstrip('\n') + '\n' for t in self.lattices.values()) + src
            ffs, interp = run_sad_string(text, out=use)
            self.ffs, self.interp = ffs, interp
        finally:
            if qout is not None:
                qout.finish()

    def _resume_state(self, out) -> None:
        """出力先を今のセルに向け、`stop;` の印を解除する。"""
        I, F = self.interp, self.ffs
        I.out = out
        if F is not None:
            F.out = out
            if hasattr(F, 'stopped'):
                F.stopped = False
        if hasattr(I, 'stopped'):
            I.stopped = False

    def help(self, name: Optional[str] = None, search: Optional[str] = None, full: bool = False, kind: Optional[str] = None, out=None) -> None:
        """Show help for a SAD/FFS/SADScript name (`sad.help('Twiss')`) or search by keyword (`search='tune'`); no argument: overview.
        SAD の名前のヘルプを出す (`sad.help('Twiss')`)。`search=` でキーワード検索、引数なしで概要。`full=True` で手元の SADHelp.html の全文も出す。
        中身は `pysad.sad_help` (pysad/sadhelp.py)。"""
        from .sadhelp import sad_help
        sad_help(name, search, full, kind, out)

    def value(self, expr: str):
        """Evaluate a SAD expression in the last run and return a Python value (float, list, or None for Null).
        最後の実行の状態で SAD の式を評価し、Python の値を返す (数は float、並びは list、Null は None)。"""
        if self.interp is None:
            raise RuntimeError('まだ SAD を実行していません')
        import io
        saved_out, saved_echo = self.interp.out, getattr(self.interp, 'echo_out', False)
        self._resume_state(io.StringIO())
        self.interp.echo_out = False
        try:
            r = self.interp.run(expr.rstrip().rstrip(';') + ';', 'ffs')
        finally:
            self.interp.out = saved_out
            self.interp.echo_out = saved_echo
            if self.ffs is not None:
                self.ffs.out = saved_out
        if r.__class__.__name__ == '_Null':
            return None
        return r

    def explore(self, params, command: str, **kw):
        """Sliders for SAD variables: each change sets them, runs `command` (SAD statements, CALC table hidden) and redraws. See `pysad.widgets.explore` (needs ipywidgets).
        スライダーで SAD の変数を動かし、`command` (SAD の文) を流して、チューンと図を更新する。`sad.explore({'kqf': (0.6, 0.8, 0.005, 0.7)}, 'LINE["K1","QF"] = kqf; CALC;')`。ipywidgets が要る。"""
        from . import widgets
        return widgets.explore(self, params, command, **kw)

    def zoom(self, spec: str = 'BX BY & EX', **kw):
        """Optics plot with the magnet layout whose range you can zoom/pan (range slider, buttons, element names). See `pysad.widgets.zoom` (needs ipywidgets and matplotlib).
        磁石配置つきの光学関数の図 (`DRAW` と同じ書き方) の、見たい範囲だけを拡大・縮小・移動する。`sad.zoom('DX DY & BX BY')`。ipywidgets と matplotlib が要る。"""
        from . import widgets
        return widgets.zoom(self, spec, **kw)

    def table(self, names=None, element: bool = True, kind: bool = False):
        """Return the optics of all elements as a table: a pandas DataFrame (a dict of lists if pandas is not installed). Columns: NAME, then `names`.
        全要素の光学関数を表にして返す。pandas があれば `DataFrame`、無ければ列名 → リストの辞書。列は NAME と `names` (既定は S・BX・BY・EX・QX・QY)。
        `names` は Twiss の関数名 (S・BX・BY・AX・AY・EX・EPX・EY・EPY・NX・NY など)。`QX`・`QY` は位相進み NX・NY を 2π で割ったチューン (NX・NY は位相進み [rad])。
        `kind=True` で要素の種類 (QUAD など) の列も付ける。まだ実行していなければ RuntimeError。"""
        if self.interp is None:
            raise RuntimeError('まだ SAD を実行していません (先に `%%sad` のセルで USE・CALC を実行してください)')
        import math
        names = list(names) if names is not None else ['S', 'BX', 'BY', 'EX', 'QX', 'QY']
        cols: Dict[str, object] = {}
        if element:
            cols['NAME'] = self.value('LINE["NAME","*"]')
        if kind:
            cols['TYPE'] = self.value('LINE["TYPENAME","*"]')
        for n in names:
            key = str(n).upper()
            if not re.match(r'^[A-Z][A-Z0-9]*$', key):
                raise ValueError('光学関数の名前が不正です: %r' % (n,))
            if key in ('QX', 'QY'):
                v = self.value('Twiss["N%s","*"]' % key[1])
                v = [x / (2 * math.pi) for x in v] if isinstance(v, list) else v
            else:
                v = self.value('Twiss["%s","*"]' % key)
            if not isinstance(v, list):
                raise ValueError('光学関数 %r を全要素について取り出せません (名前を確かめてください)' % (n,))
            cols[key] = v
        sizes = {len(v) for v in cols.values()}
        if len(sizes) != 1:
            raise RuntimeError('列の長さが揃いません: %s' % {k: len(v) for k, v in cols.items()})
        try:
            import pandas as pd
        except ImportError:
            return cols
        return pd.DataFrame(cols)

    @property
    def debug(self) -> bool:
        """True なら、登録した Python の関数の例外で、Python のトレースバックも出す。`sad.debug = True`。"""
        from . import pyfunc
        return pyfunc.TRACEBACK

    @debug.setter
    def debug(self, on: bool) -> None:
        from . import pyfunc
        pyfunc.TRACEBACK = bool(on)

    def set(self, name: str, value) -> None:
        """Set SAD variable `name` to a Python value in the last run (like `name = value;` in a script; the reverse of `sad.value`).
        最後の実行の状態で、SAD の変数 `name` に Python の値を入れる (台本の `name = 値;` と同じ経路。`sad.value` の反対)。
        値の変換は `pysad.pyfunc.to_sad` (None→Null、bool・int→float、numpy・tuple→リスト)。まだ実行していなければ RuntimeError。
        `%%sad` を (--continue なしで) 実行し直すと、解釈器が新しくなるので、入れた値は消える。"""
        if self.interp is None:
            raise RuntimeError('まだ SAD を実行していません (先に `%%sad` のセルを実行してください)')
        from . import pyfunc
        import io
        if not isinstance(name, str) or not re.match(r'^[A-Za-z$][A-Za-z0-9$]*$', name):
            raise ValueError('SAD の変数の名前は、英字か $ で始まる、英数字と $ だけです: %r' % (name,))
        v = pyfunc.to_sad(value)
        I = self.interp
        saved_out, saved_echo = I.out, getattr(I, 'echo_out', False)
        buf = io.StringIO()
        self._resume_state(buf)
        I.echo_out = False
        I.globals['$PySet$'] = v                      # 値は一時の変数に入れて渡す (文字列にしない)。代入は台本の `name = $PySet$;` と同じ経路を通る
        try:
            I.run('%s = $PySet$;' % name, 'ffs')
        finally:
            I.globals.pop('$PySet$', None)
            I.out = saved_out
            I.echo_out = saved_echo
            if self.ffs is not None:
                self.ffs.out = saved_out
        msgs = [l for l in buf.getvalue().split('\n') if l.startswith('???')]
        if msgs:
            raise RuntimeError('%s に代入できません: %s' % (name, ' '.join(msgs)))

    # ------------------------------------------------------------------ Python の関数を SAD の台本から呼ぶ (pyfunc.py)
    def register(self, name: str, fn=None, override: bool = False):
        """Register Python function `fn` as SAD function `name`, so that `name[args]` in a `%%sad` cell calls it (decorator form when `fn` is omitted).
        Python の関数 `fn` を SAD の関数 `name` として登録する。`%%sad` のセルの中の `name[引数]` が、その関数を呼ぶ (`fn` を省くとデコレータ)。
        例: `sad.register('CaGet', lambda pv: epics.caget(pv))`。SAD がすでに持つ名前は override=True でない限り拒否。詳しくは `pysad/pyfunc.py`。"""
        from . import pyfunc
        interps = [self.interp] if self.interp is not None else []         # 実行ずみの解釈器 (--continue の続き) にも入れる
        return pyfunc.register(name, fn, override=override, interps=interps)

    def function(self, name: Optional[str] = None, override: bool = False):
        """Decorator: `@sad.function('ShowOrbit')` registers the function under that SAD name (default: the function's own name).
        デコレータ: `@sad.function('ShowOrbit')` で、その SAD の名前で登録する (名前を省くと関数自身の名前)。"""
        def deco(f):
            self.register(name or f.__name__, f, override=override)
            return f
        return deco

    def unregister(self, name: str) -> bool:
        """Remove a registered Python function. 登録した Python の関数を外す (登録されていたら True)。"""
        from . import pyfunc
        return pyfunc.unregister(name, [self.interp] if self.interp is not None else [])

    def functions(self) -> Dict[str, object]:
        """Registered Python functions (name -> function). 登録した Python の関数の一覧 (名前 → 関数)。"""
        from . import pyfunc
        return pyfunc.registered()


session = Session()


def run(src: str, lattice: Optional[str] = None, cont: bool = False, reset: bool = False, out=None, sess: Optional[Session] = None,
        quiet: Optional[bool] = None) -> Session:
    """Run SAD text from Python (a string), without the magic: optional lattice text, cont (continue the previous state), reset (forget stored lattices first).
    文字列の SAD のテキストを実行する (マジックなしの書き方)。
    lattice: ラティスの文字列 (任意。無ければ src にラティスも書く)、cont: 前の状態の続き、reset: 保存を捨ててから。"""
    s = sess or session
    if reset:
        s.reset()
    if lattice:
        s.add_lattice(lattice)
    s.run(src, cont=cont, out=out, quiet=quiet)
    return s


# ---------------------------------------------------------------------- IPython のマジック
_USAGE = ('使い方: `%%sad` (保存したラティス + このセルを最初から実行) / `%%sad lattice [名前]` (ラティスを保存。実行しない) / '
          '`%%sad --continue` (前の状態の続きに FFS の文を流す) / `%%sad --reset` (保存を捨ててから実行) / `%%sad --quiet` (CALC の光学の表を隠す)')


def _parse_line(line: str):
    """`%%sad` の行から (モード, 名前, cont, reset) を取り出す。"""
    cont = reset = False
    words = []
    for t in shlex.split(line or ''):
        if t in ('--continue', '-c'):
            cont = True
        elif t in ('--reset', '-r'):
            reset = True
        elif t in ('--quiet', '-q', '--verbose', '-v'):
            pass                                                    # 出力の量。_quiet_option が読む
        elif t.startswith('-'):
            raise ValueError('不明なオプション %s。%s' % (t, _USAGE))
        else:
            words.append(t)
    if words and words[0].lower() == 'lattice':
        if len(words) > 2:
            raise ValueError(_USAGE)
        if cont:
            raise ValueError('`lattice` と --continue は同時に使えません。%s' % _USAGE)
        return 'lattice', (words[1] if len(words) > 1 else 'main'), cont, reset
    if words:
        raise ValueError('不明な指定 %r。%s' % (words[0], _USAGE))
    return 'run', 'main', cont, reset


def _quiet_option(line: str) -> Optional[bool]:
    """`%%sad` の行の `-q`・`--quiet` なら True、`-v`・`--verbose` なら False、どちらもなければ None (Session.quiet に従う)"""
    q = None
    for t in shlex.split(line or ''):
        if t in ('--quiet', '-q'):
            q = True
        elif t in ('--verbose', '-v'):
            q = False
    return q


def sad_magic(line: str, cell: Optional[str] = None):
    """Run SAD lattice/command text pasted into a cell. セルに貼った SAD のラティスとコマンドを実行する。

    %%sad lattice [name]   save the cell as a lattice (not run; the same name replaces). ラティスを保存する (実行しない。同じ名前は置き換える)
    %%sad                  run the stored lattices + this cell from scratch (like `gs lattice command`). 保存したラティス + このセルを最初から実行する
    %%sad --continue (-c)  run FFS statements in the state of the previous run. 前の実行の状態の続きに FFS の文を流す
    %%sad --quiet (-q)     hide the optics tables printed by CALC (Print output and errors stay); --verbose (-v) shows them. CALC の光学の表を隠す (Print の出力とエラーは残す)。-v で出す
    %%sad --reset (-r)     forget stored lattices and the last run (then run this cell). 保存したラティスと実行の状態を捨てる (そのあと、このセルを実行)
    %sad --reset           forget them without running anything. 実行せずに捨てる

    The first line of the cell is the magic; the rest is passed to SAD as it is (`!` comments, quotes and backslashes are not changed).
    After a run, `sad.value('Twiss["NX","$$$"]')` returns a Python value; `sad.help('Twiss')` / `%sad_help Twiss` shows help for SAD names.
    セルの 1 行目がマジックで、2 行目以降はそのまま SAD に渡る。実行のあと `sad.value('式')` で Python の値を取り出せる。
    SAD の名前の説明は `sad.help('Twiss')` か `%sad_help Twiss`。FFS 部の文だけが --continue で流せる (要素・LINE の定義は新しい `%%sad` のセルに書く)。
    """
    from IPython.core.error import UsageError
    try:
        mode, name, cont, reset = _parse_line(line)
    except ValueError as e:
        raise UsageError(str(e))
    if cell is None:                    # 行のマジック `%sad --reset` だけで、保存を捨てる
        if reset:
            session.reset()
            print('(pysad) 保存したラティスと実行の状態を捨てました')
            return None
        raise UsageError('`%sad` は `--reset` だけに使えます。セルは `%%sad` で書きます。' + _USAGE)
    if reset:
        session.reset()
    if mode == 'lattice':
        session.add_lattice(cell, name)
        print('(pysad) ラティス %r を保存しました (%d 行。保存中: %s)。コマンドは `%%%%sad` のセルに書きます' % (
            name, cell.count('\n') + 1, ', '.join(session.lattices)))
        return None
    try:
        session.run(cell, cont=cont, quiet=_quiet_option(line))
    except RuntimeError as e:
        raise UsageError(str(e))
    return None


def sad_help_magic(line: str):
    """Show help for SAD/FFS/SADScript names: `%sad_help Twiss`, `%sad_help --search tune`, `%sad_help FIT --full`.
    SAD の FFS コマンド・関数・特別変数・フラグ・要素の説明を出す。`%sad_help Twiss`、`%sad_help --search tune`、`%sad_help FIT --full`。

    Options: --search/-s KEYWORD (search names, first lines and notes), --kind/-k KIND (ffs-command, function, special-variable, flag, element, ...),
    --full/-f (also print the full SADHelp text if your own SADHelp.html is found; set SADHELP_HTML to its path).
    オプション: --search/-s キーワード、--kind/-k 種類 (ffs-command・function・special-variable・flag・element など)、
    --full/-f (手元の SADHelp.html があれば全文も出す。環境変数 SADHELP_HTML にそのパス)。引数なしで概要。
    """
    from IPython.core.error import UsageError
    from .sadhelp import sad_help
    srch = None
    full = False
    kind = None
    toks = shlex.split(line or '')
    k = 0
    words = []
    while k < len(toks):
        t = toks[k]
        if t in ('--full', '-f'):
            full = True
        elif t in ('--search', '-s'):
            k += 1
            if k >= len(toks):
                raise UsageError('--search にはキーワードが要ります')
            srch = toks[k]
        elif t in ('--kind', '-k'):
            k += 1
            if k >= len(toks):
                raise UsageError('--kind には種類が要ります')
            kind = toks[k]
        elif t.startswith('-'):
            raise UsageError('不明なオプション %s。`%%sad_help?` で使い方を見られます' % t)
        else:
            words.append(t)
        k += 1
    name = None
    if words:
        name = words[0] if len(words) == 1 else ' '.join(words)       # `BEND AE1` (要素 キーワード) も引ける
    sad_help(name, srch, full, kind)
    return None


_NAMES = None


def _sad_names():
    """タブ補完に使う SAD の名前 (FFS コマンド・関数・特別変数・フラグ・要素)。"""
    global _NAMES
    if _NAMES is None:
        from .sadhelp import entries
        names = set()
        for e in entries():
            if e['kind'] in ('ffs-command', 'function', 'special-variable', 'flag', 'element'):
                n = re.sub(r'\(.*$', '', e['name'])
                if re.match(r'^[A-Za-z$][A-Za-z0-9$]*$', n):
                    names.add(n)
        _NAMES = sorted(names, key=str.lower)
    from . import pyfunc
    extra = [n for n in pyfunc.REGISTRY if n not in _NAMES]          # `sad.register` で登録した名前も補完する
    return sorted(_NAMES + extra, key=str.lower) if extra else _NAMES


def _complete_sad_help(self, event):
    """`%sad_help <Tab>` の補完 (IPython の complete_command フック)。"""
    tok = (event.symbol or '').lower()
    return [n for n in _sad_names() if n.lower().startswith(tok)]


def _make_cell_matcher():
    """`%%sad` のセルの中で、SAD の名前をタブ補完するマッチャー (IPython 8.6 以降の context_matcher)。使えない IPython では None。"""
    try:
        from IPython.core.completer import SimpleCompletion, context_matcher
    except ImportError:
        return None

    @context_matcher(identifier='pysad.sad_names')
    def matcher(ctx):
        none = {'completions': [], 'suppress': False}
        if not ctx.full_text.lstrip().startswith('%%sad') or getattr(ctx, 'cursor_line', 1) == 0:
            return none                      # %%sad のセルの 2 行目以降だけ (1 行目はマジックの指定)
        m = re.search(r'[A-Za-z$][A-Za-z0-9$]*$', ctx.line_with_cursor[:ctx.cursor_position])     # cursor_position はその行の中の位置
        if not m:
            return none
        tok = m.group(0).lower()
        return {'completions': [SimpleCompletion(text=n, type='SAD') for n in _sad_names() if n.lower().startswith(tok)],
                'suppress': False}
    return matcher


_CELL_MATCHER = None
_NO_CELL_COMPLETION = ('(pysad) IPython {version} は 8.6 より古いので、`%%sad` のセルの中のタブ補完は使えません '
                       '(`%sad_help ` の後の補完は使えます)。')


def _ipython_version() -> str:
    """IPython's version string. IPython の版。"""
    try:
        import IPython
        return IPython.__version__
    except Exception:
        return '?'


def load_ipython_extension(ip) -> None:
    """`%load_ext pysad.notebook`。`%%sad`・`%sad`・`%sad_help` を登録し、名前空間に `sad` (Session) を入れる。SAD の名前のタブ補完も入れる。
    Register `%%sad`, `%sad` and `%sad_help`, put `sad` (Session) into the namespace, and add tab completion of SAD names."""
    global _CELL_MATCHER
    ip.register_magic_function(sad_magic, magic_kind='line_cell', magic_name='sad')
    ip.register_magic_function(sad_help_magic, magic_kind='line', magic_name='sad_help')
    ip.user_ns.setdefault('sad', session)
    from . import pyfunc
    pyfunc.NAMESPACE = ip.user_ns            # PythonEval["式"] を、notebook の名前空間で評価する (SAD の台本から Python を呼ぶ。pyfunc.py)
    from . import banner, draw_mpl, mpl_display
    banner.COMPACT = True                    # バナーを 1 行にして標準出力に出す (赤い枠の 5 行を避ける)
    draw_mpl.INLINE_DISPLAY = True           # DRAW・Plot・OpticsPlot の図を、セルの出力に出す (inline の backend のとき)
    import importlib.util
    if importlib.util.find_spec('matplotlib') is not None:
        mpl_display.DEFAULT_MODE = 'mpl'     # Plot 系の出口を、Tk でなく matplotlib にする (環境変数 PYSAD_DISPLAY が優先。環境は変えない)
    try:
        ip.set_hook('complete_command', _complete_sad_help, str_key='%sad_help')
    except Exception:
        pass
    if _CELL_MATCHER is None:
        _CELL_MATCHER = _make_cell_matcher()
        if _CELL_MATCHER is None:            # 古い IPython: 使えないことだけ知らせる (`%load_ext` のたびに。`%sad_help ` の後の補完は使える)
            print(_NO_CELL_COMPLETION.format(version=_ipython_version()))
    comp = getattr(ip, 'Completer', None)
    if _CELL_MATCHER is not None and comp is not None and _CELL_MATCHER not in comp.custom_matchers:
        comp.custom_matchers.append(_CELL_MATCHER)


def unload_ipython_extension(ip) -> None:
    """`%unload_ext pysad.notebook`: remove the `%%sad`, `%sad` and `%sad_help` magics and the name completer.
    `%unload_ext pysad.notebook`: マジックと名前の補完を外す。"""
    for kind, name in (('cell', 'sad'), ('line', 'sad'), ('line', 'sad_help')):
        try:
            del ip.magics_manager.magics[kind][name]
        except KeyError:
            pass
    comp = getattr(ip, 'Completer', None)
    if _CELL_MATCHER is not None and comp is not None and _CELL_MATCHER in comp.custom_matchers:
        comp.custom_matchers.remove(_CELL_MATCHER)
    from . import pyfunc
    if pyfunc.NAMESPACE is ip.user_ns:
        pyfunc.NAMESPACE = {}               # PythonEval["式"] の名前空間を元に戻す (登録した関数は、そのまま残る)
    from . import banner, draw_mpl, mpl_display
    banner.COMPACT = False
    draw_mpl.INLINE_DISPLAY = False
    mpl_display.DEFAULT_MODE = None
