# -*- coding: utf-8 -*-
"""notebook の便利・見やすさの機能の試験: `%%sad -q` (CALC の光学の表を隠す)、起動のバナーを 1 行に、`sad.table`、`sad.debug`・登録した関数のヘルプ、
DRAW・Plot の図をセルの出力に出す、`%load_ext` の設定、ipywidgets の部品 (`sad.explore` のスライダー・`sad.zoom` の範囲の拡大縮小)。

ipywidgets が無い環境でも、小さな偽物 (`_Stub`) で、部品の論理 (スライダーを動かすと SAD に値が入り、再計算して出し直す、範囲を変えると図を描き直す) を試験する。
本物の ipywidgets があるときは、同じことを本物でも試験する。matplotlib は Agg。
"""
from __future__ import annotations

import contextlib
import io
import os
import sys

import pytest

import pysad
from pysad import banner, draw_mpl, mpl_display, notebook, pyfunc, sadhelp, widgets
from pysad.notebook import Session

LAT = '''MOMENTUM = 3GEV;
DRIFT D1 = (L=1.0) D2 = (L=0.5) DS = (L=0.1);
QUAD QF = (L=0.3 K1=0.7) QD = (L=0.3 K1=-0.6);
SEXT SF = (L=0.2 K2=0) SD = (L=0.2 K2=0);
BEND B = (L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);
MARK ORIGIN = ();
LINE CELL = (SF DS QF D2 B D2 QD DS SD D1);
LINE RING = (ORIGIN 24*CELL);
'''
CALC = 'FFS;\nUSE RING; CELL; CALC;\n'


@pytest.fixture(autouse=True)
def _clean():
    """登録の表・設定値を、試験の前後で元に戻す"""
    saved = dict(pyfunc.REGISTRY)
    flags = (banner.COMPACT, draw_mpl.INLINE_DISPLAY, mpl_display.DEFAULT_MODE, pyfunc.TRACEBACK, pyfunc.NAMESPACE, banner._shown)
    pyfunc.REGISTRY.clear()
    yield
    pyfunc.REGISTRY.clear()
    pyfunc.REGISTRY.update(saved)
    banner.COMPACT, draw_mpl.INLINE_DISPLAY, mpl_display.DEFAULT_MODE, pyfunc.TRACEBACK, pyfunc.NAMESPACE, banner._shown = flags


@pytest.fixture
def ring():
    """USE・CALC までしたセッション"""
    s = Session()
    s.add_lattice(LAT)
    s.run(CALC, out=io.StringIO(), quiet=True)
    return s


def _run(s, src, cont=False, quiet=None):
    buf = io.StringIO()
    s.run(src, cont=cont, out=buf, quiet=quiet)
    return buf.getvalue()


# ---------------------------------------------------------------------- 1. -q
def test_table_line_detector_hides_only_the_optics_table():
    """光学の表の行 (` Matched.`・`名前 f 関数 目標 点数 現在値`) だけを隠す。Print の出力・エラー・FIT の経過・Python の ??? は隠さない"""
    hide = [' Matched. (  0.000    ) DP = 0.01000  DP0 = 0.00000  ExponentOfResidual = 2.0  OffMomentumWeight =   1.000  CALEXP  ',
            '$$$       f AX    #######  #  -2.166305 $$$       f BX    #######  #   5.025185 $$$       f NX    #######  #   6.696329',
            '$$$       f LENG  #######  #  105.60000']
    keep = ['NX=42.07427561351298', 'i=1 r=2', '???Python::error: Boom[...]: RuntimeError: x', 'iter 1   K1=.72   Qx=6.99', '', 'done',
            '???line 1: unexpected token \']\'']
    assert all(notebook._is_table_line(l) for l in hide)
    assert not any(notebook._is_table_line(l) for l in keep)


def test_quiet_run_hides_the_calc_table_but_keeps_print_and_errors():
    """`quiet=True`: CALC の表の行 (6 行 → 0 行) が消え、Print の出力は残る。`--continue` の CALC も。SAD のエラー (???) は残る"""
    s = Session()
    s.add_lattice(LAT)
    src = CALC + 'Print["NX=", Twiss["NX","$$$"]];\nPrint["done"];\n'
    loud = _run(s, src, quiet=False)
    quiet = _run(s, src, quiet=True)
    assert '$$$' in loud and 'Matched.' in loud
    assert '$$$' not in quiet and 'Matched.' not in quiet
    assert quiet.strip().split('\n') == [l for l in loud.strip().split('\n') if l.startswith(('NX=', 'done'))]
    q2 = _run(s, 'CALC; Print["again"];', cont=True, quiet=True)
    assert q2 == 'again\n'
    q3 = _run(s, 'Print[Undefined1 + ];\nPrint["next"];', cont=True, quiet=True)
    assert '???' in q3 and 'next' in q3                                  # エラーの行は残る


def test_session_quiet_default_and_verbose_override():
    """`sad.quiet = True` で、セルごとに -q を付けなくても隠す。`quiet=False` (`-v`) はそれを上書きする"""
    s = Session()
    s.add_lattice(LAT)
    s.quiet = True
    assert 'Matched.' not in _run(s, CALC)
    assert 'Matched.' in _run(s, CALC, quiet=False)
    s.quiet = False
    assert 'Matched.' in _run(s, CALC)


def test_magic_flags_quiet_and_verbose():
    """`%%sad` の行の `-q`・`--quiet`・`-v`・`--verbose` を読む。`_parse_line` は、これらを受け付けて、これまでの 4 つ組みを返す"""
    assert notebook._quiet_option('') is None
    assert notebook._quiet_option('-q') is True and notebook._quiet_option('--quiet') is True
    assert notebook._quiet_option('-v') is False and notebook._quiet_option('--verbose') is False
    assert notebook._quiet_option('--continue -q') is True
    assert notebook._parse_line('-q') == ('run', 'main', False, False)
    assert notebook._parse_line('--continue --quiet') == ('run', 'main', True, False)
    with pytest.raises(ValueError):
        notebook._parse_line('--bogus')
    assert '--quiet' in notebook._USAGE and '-q' in notebook.sad_magic.__doc__


def test_quiet_out_keeps_incomplete_lines_until_finish():
    """行の途中までの出力は、改行が来るまで持ち、`finish()` で出す。落とすのは、表の行だけ"""
    sink = io.StringIO()
    q = notebook._QuietOut(sink)
    q.write('NX=4')
    q.write('2\n Matched. (0)\n')
    q.write('no newline at the end')
    assert sink.getvalue() == 'NX=42\n'
    q.finish()
    assert sink.getvalue() == 'NX=42\nno newline at the end'


# ---------------------------------------------------------------------- 2. バナー
def test_banner_compact_is_one_line_on_stdout(monkeypatch, capsys):
    """notebook では、バナーを 1 行にして標準出力に出す (赤い枠の 5 行 (標準エラー出力) を避ける)。PYSAD_QUIET=1 では出さない"""
    monkeypatch.delenv('PYSAD_QUIET', raising=False)
    monkeypatch.setattr(banner, '_shown', False)
    monkeypatch.setattr(banner, 'COMPACT', True)
    assert banner.show() is True
    cap = capsys.readouterr()
    assert cap.err == '' and len(cap.out.strip().split('\n')) == 1
    assert pysad.__version__ in cap.out and 'KEK' in cap.out and 'PYSAD_QUIET=1' in cap.out
    monkeypatch.setattr(banner, '_shown', False)
    monkeypatch.setattr(banner, 'COMPACT', False)
    assert banner.show() is True
    cap = capsys.readouterr()
    assert cap.out == '' and len(cap.err.strip().split('\n')) >= 4          # 従来の形 (標準エラー出力に数行)
    monkeypatch.setattr(banner, '_shown', False)
    monkeypatch.setenv('PYSAD_QUIET', '1')
    assert banner.show() is False


# ---------------------------------------------------------------------- 3. sad.table
def test_table_returns_a_dataframe_with_names_and_optics(ring):
    """`sad.table()`: pandas があれば DataFrame (NAME・S・BX・BY・EX・QX・QY の列。全要素の行)。QX・QY は位相進みを 2π で割ったチューン"""
    pd = pytest.importorskip('pandas')
    t = ring.table()
    assert isinstance(t, pd.DataFrame) and list(t.columns) == ['NAME', 'S', 'BX', 'BY', 'EX', 'QX', 'QY']
    assert len(t) == len(ring.value('Twiss["S","*"]')) and t['NAME'].iloc[0] == 'ORIGIN' and t['S'].iloc[0] == 0.0
    assert t['QX'].iloc[-1] == pytest.approx(ring.value('Twiss["NX","$$$"]') / (2 * 3.141592653589793), abs=1e-3) or t['QX'].iloc[-1] > 6.0
    assert (t['BX'] > 0).all()
    t2 = ring.table(['S', 'AX', 'NX'], kind=True)
    assert list(t2.columns) == ['NAME', 'TYPE', 'S', 'AX', 'NX'] and t2['TYPE'].iloc[0] == 'MARK'
    t3 = ring.table(['BX'], element=False)
    assert list(t3.columns) == ['BX']


def test_table_falls_back_to_a_dict_without_pandas_and_checks_names(ring, monkeypatch):
    """pandas が無いときは、列名 → リストの辞書。名前が不正・無い関数は ValueError。実行前は RuntimeError"""
    monkeypatch.setitem(sys.modules, 'pandas', None)                     # import pandas が ImportError になる
    t = ring.table(['S', 'BX'])
    assert isinstance(t, dict) and list(t) == ['NAME', 'S', 'BX'] and len(t['S']) == len(t['NAME']) > 100
    with pytest.raises(ValueError, match='不正'):
        ring.table(['B X'])
    with pytest.raises(ValueError, match='取り出せません'):
        ring.table(['XX'])
    with pytest.raises(RuntimeError, match='まだ SAD を実行していません'):
        Session().table()


# ---------------------------------------------------------------------- 5. トレースバックとヘルプ
def test_debug_adds_the_python_traceback(ring):
    """`sad.debug = True` で、登録した Python の関数の例外に、Python のトレースバックが付く。既定は 1 行だけ"""
    def boom(pv, scale=1.0):
        """PV の値を読む (偽の関数)。\nもう 1 行。"""
        raise RuntimeError('boom')
    ring.register('CaGet', boom)
    plain = _run(ring, 'x = CaGet["A"];\nPrint["after"];', cont=True, quiet=True)
    assert plain.strip().split('\n') == ['???Python::error: CaGet[...]: RuntimeError: boom', 'after']
    ring.debug = True
    try:
        deb = _run(ring, 'x = CaGet["A"];\nPrint["after"];', cont=True, quiet=True)
    finally:
        ring.debug = False
    assert 'Traceback (most recent call last)' in deb and 'RuntimeError: boom' in deb and deb.strip().endswith('after')


def test_help_for_a_registered_function_and_completion_names(ring):
    """`sad_help('登録した名前')` が、署名・説明文・登録元を出し、SAD 側に同じ名前の項目があれば、続けて出す。補完の名前にも入る"""
    def caget(pv, scale=1.0):
        """PV の値を読む (偽の関数)。\nもう 1 行。"""
        return 0.0
    ring.register('CaGet', caget)
    ring.register('MyOwnFunc', lambda x: x)
    out = io.StringIO()
    sadhelp.sad_help('CaGet', out=out)
    t = out.getvalue()
    assert 'CaGet  [function / Python の関数 (sad.register で登録)]' in t and '署名    : caget(pv, scale=1.0)' in t
    assert '説明    : PV の値を読む (偽の関数)。' in t and 'もう 1 行。' in t and '登録元  :' in t
    assert 'SAD 側の項目:' in t and 'CaSad.n' in t                       # SAD 自身の CaGet の項目も続けて出る
    out2 = io.StringIO()
    sadhelp.sad_help('MyOwnFunc', out=out2)
    assert 'MyOwnFunc' in out2.getvalue() and '(説明文なし)' in out2.getvalue() and 'SAD 側の項目' not in out2.getvalue()
    notebook._NAMES = None
    names = notebook._sad_names()
    assert 'MyOwnFunc' in names and 'Twiss' in names
    notebook._NAMES = None


# ---------------------------------------------------------------------- 4. 図をセルの出力に出す
def test_draw_and_plot_are_shown_inline_in_a_notebook(monkeypatch):
    """notebook (inline の backend) の設定のとき、`DRAW` と `Plot`・`ListPlot` (MatplotlibDrawer) の図を、セルの出力に出す。設定がなければ、従来どおり出さない"""
    pytest.importorskip('matplotlib')
    import matplotlib
    matplotlib.use('Agg', force=True)
    shown = []
    monkeypatch.setattr(draw_mpl, '_inline_backend', lambda mpl: draw_mpl.INLINE_DISPLAY)         # Agg を inline に見立てる
    monkeypatch.setattr(draw_mpl, '_show_inline', lambda fig: (shown.append(fig), __import__('matplotlib.pyplot').pyplot.close(fig)))
    monkeypatch.setattr(mpl_display, 'DEFAULT_MODE', 'mpl')
    s = Session()
    s.add_lattice(LAT)
    src = CALC + 'DRAW BX BY & EX LAT;\n'
    _run(s, src)
    assert shown == []                                                  # INLINE_DISPLAY が False: 何も出さない (従来どおり)
    monkeypatch.setattr(draw_mpl, 'INLINE_DISPLAY', True)
    _run(s, src)
    assert len(shown) == 1 and len(shown[0].axes) == 3                  # DRAW: 枠 2 つ + 磁石配置
    n0 = len(shown)
    _run(s, 'ListPlot[{{1,1},{2,4},{3,9}}, PlotJoined->True];\n', cont=True)
    assert len(shown) == n0 + 1                                         # Plot 系 (DisplayFunction は notebook の既定の MatplotlibDrawer)


def test_render_returns_the_figure_without_showing_it_inline(monkeypatch):
    """`mpl_display.render` は、Figure を返すだけで、inline の設定でも、その場では出さない (戻り値を最後の式にして 1 枚だけ出る)。
    Python の `False` を「不明」と見て既定の True にしていた `_truth` の誤りの再発防止"""
    pytest.importorskip('matplotlib')
    import matplotlib
    matplotlib.use('Agg', force=True)
    assert mpl_display._truth(False, True) is False and mpl_display._truth(True, False) is True
    shown = []
    monkeypatch.setattr(draw_mpl, '_inline_backend', lambda mpl: draw_mpl.INLINE_DISPLAY)
    monkeypatch.setattr(draw_mpl, '_show_inline', lambda fig: shown.append(fig))
    monkeypatch.setattr(draw_mpl, 'INLINE_DISPLAY', True)
    s = Session()
    s.add_lattice(LAT)
    _run(s, CALC + 'g = OpticsPlot[{{"BX","BY"},{"EX"}}, PlotLabel->"x", DisplayFunction->Identity];\n')
    fig = mpl_display.render(s.interp, s.interp.get('g'))
    assert fig is not None and len(fig.axes) >= 2 and shown == []


def test_load_ext_sets_notebook_defaults_without_touching_the_environment():
    """`%load_ext pysad.notebook`: バナーを 1 行に、図の inline 表示を有効に、Plot 系の既定を matplotlib に。環境変数は変えない。`%unload_ext` で戻る"""
    pytest.importorskip('IPython')
    from IPython.core.interactiveshell import InteractiveShell
    ip = InteractiveShell.instance()
    env_before = dict(os.environ)
    with contextlib.suppress(Exception):
        ip.run_line_magic('unload_ext', 'pysad.notebook')
    ip.run_line_magic('load_ext', 'pysad.notebook')
    try:
        assert banner.COMPACT is True and draw_mpl.INLINE_DISPLAY is True
        try:
            import matplotlib  # noqa: F401
            assert mpl_display.DEFAULT_MODE == 'mpl'
        except ImportError:
            assert mpl_display.DEFAULT_MODE is None
        assert dict(os.environ) == env_before                           # 環境変数は変えない
    finally:
        ip.run_line_magic('unload_ext', 'pysad.notebook')
    assert banner.COMPACT is False and draw_mpl.INLINE_DISPLAY is False and mpl_display.DEFAULT_MODE is None
    ip.run_line_magic('load_ext', 'pysad.notebook')                     # 後の試験のために戻す


# ---------------------------------------------------------------------- 6. ipywidgets の部品
class _Obs:
    def __init__(self):
        self.__dict__['_obs'] = []

    def observe(self, fn, names=None):
        self._obs.append(fn)


class _Val(_Obs):
    """value を持ち、変わると observe した関数を呼ぶ (ipywidgets の FloatSlider・Text などの、論理だけの偽物)"""
    def __init__(self, **kw):
        _Obs.__init__(self)
        self.__dict__['_value'] = kw.pop('value', None)
        self.__dict__.update(kw)

    @property
    def value(self):
        return self._value

    @value.setter
    def value(self, new):
        old = self._value
        self.__dict__['_value'] = new
        if new != old:
            for f in list(self._obs):
                f({'new': new, 'old': old, 'name': 'value'})


class _Button:
    def __init__(self, description='', layout=None):
        self.description = description
        self._cb = []

    def on_click(self, fn):
        self._cb.append(fn)

    def click(self):
        for f in self._cb:
            f(self)


class _Output:
    def __init__(self):
        self.chunks = []

    def __enter__(self):
        self._buf = io.StringIO()
        self._cm = contextlib.redirect_stdout(self._buf)
        self._cm.__enter__()
        return self

    def __exit__(self, *a):
        self._cm.__exit__(*a)
        self.chunks.append(self._buf.getvalue().replace('\x1b[2K', '').replace('\r', ''))
        return False

    @property
    def text(self):
        return ''.join(self.chunks)


class _Box:
    def __init__(self, children=None, **kw):
        self.children = list(children or [])


class _Stub:
    FloatSlider = FloatRangeSlider = Text = Label = _Val
    Button = _Button
    Output = _Output
    HBox = VBox = _Box
    Layout = staticmethod(lambda **kw: kw)


@pytest.fixture
def stub_widgets(monkeypatch):
    """ipywidgets の偽物を使い、`_show_figure` で出す図を記録する (軸の数と、最初の軸の x の範囲)"""
    pytest.importorskip('IPython')
    plt = pytest.importorskip('matplotlib.pyplot')
    import matplotlib
    matplotlib.use('Agg', force=True)
    shown = []

    def rec(fig):
        shown.append((len(fig.axes), tuple(fig.axes[0].get_xlim())))
        plt.close(fig)
    monkeypatch.setattr(widgets, '_widgets', lambda: _Stub)
    monkeypatch.setattr(widgets, '_show_figure', rec)
    return shown


def _qx(box):
    line = [l for l in box.output.text.split('\n') if l.startswith('Qx = ')][-1]
    return float(line.split()[2])


def test_explore_moves_the_sad_variable_and_updates_the_tune(ring, stub_widgets):
    """`sad.explore`: 作った直後に 1 回計算して出す。スライダーを動かすと、SAD の変数に値が入り、CALC して、Qx が更新され、図を描き直す"""
    box = ring.explore({'kqf': (0.60, 0.80, 0.005, 0.70)}, 'LINE["K1","QF"] = kqf; CALC;')
    sl = box.sliders['kqf']
    assert sl.value == 0.70 and ring.value('kqf') == 0.70
    q1 = _qx(box)
    assert 6.0 < q1 < 7.5 and len(stub_widgets) == 1 and 'Qy = ' in box.output.text
    sl.value = 0.72                                                       # スライダーを動かす
    assert ring.value('kqf') == 0.72 and ring.value('LINE["K1","QF"]') == 0.72
    assert _qx(box) > q1 + 0.2 and len(stub_widgets) == 2
    assert '$$$' not in box.output.text and 'Matched.' not in box.output.text      # CALC の表は出さない
    box.update()
    assert len(stub_widgets) == 3


def test_explore_options_expressions_custom_plot_and_errors(ring, stub_widgets):
    """`expressions`・`plot=関数`・`plot=None`・`tunes=False`、SAD のエラー・更新の失敗は、画面に出して、続ける。引数の誤りは ValueError"""
    calls = []

    def myplot(sad):
        calls.append(sad.value('kqf'))
        return None                                                       # None なら、自分で表示した扱い
    box = ring.explore({'kqf': (0.6, 0.8, 0.005, 0.7)}, 'LINE["K1","QF"] = kqf; CALC;', plot=myplot, tunes=False,
                       expressions=['kqf * 2'])
    assert calls == [0.7] and 'kqf * 2 = 1.4' in box.output.text and 'Qx = ' not in box.output.text and stub_widgets == []
    box.sliders['kqf'].value = 0.65
    assert calls == [0.7, 0.65]
    box2 = ring.explore({'kqf': (0.6, 0.8, 0.005, 0.7)}, 'x = 1;', plot=None)
    assert stub_widgets == [] and 'Qx = ' in box2.output.text
    box3 = ring.explore({'kqf': (0.6, 0.8, 0.005, 0.7)}, 'Print[Undefined1 + ];', plot=None, tunes=False)
    assert '???' in box3.output.text
    box4 = ring.explore({'kqf': (0.6, 0.8, 0.005, 0.7)}, 'x = 1;', plot=lambda sad: 1 / 0, tunes=False)
    assert '更新できません: ZeroDivisionError' in box4.output.text
    with pytest.raises(ValueError, match='params が空'):
        ring.explore({}, 'x = 1;')
    with pytest.raises(ValueError, match='4 つ'):
        ring.explore({'k': (0.6, 0.8)}, 'x = 1;')
    with pytest.raises(ValueError, match='不正'):
        ring.explore({'k_1': (0.6, 0.8, 0.1, 0.7)}, 'x = 1;')
    with pytest.raises(RuntimeError, match='まだ SAD を実行していません'):
        Session().explore({'k': (0.6, 0.8, 0.1, 0.7)}, 'x = 1;')


def test_zoom_redraws_the_optics_with_the_layout_for_the_range(ring, stub_widgets):
    """`sad.zoom`: 磁石配置つきの図 (枠 2 つ + 配置 = 軸 3) を、範囲を変えるたびに描き直す。範囲が狭いと x の範囲が狭くなる"""
    box = ring.zoom('BX BY & EX')
    s_all = ring.value('Twiss["S","*"]')
    assert box.range.value == (s_all[0], s_all[-1]) and len(stub_widgets) == 1
    n_axes, xl = stub_widgets[-1]
    assert n_axes == 3 and xl[1] - xl[0] > 100                           # 全周 (周長 105.6 m)
    assert box.label.value.startswith('範囲: s = 0.00 〜 105.60 m (要素 ORIGIN 〜 ') and '個)' in box.label.value
    box.set_range(20, 40)
    n_axes, xl = stub_widgets[-1]
    assert len(stub_widgets) == 2 and n_axes == 3 and 15 < xl[1] - xl[0] < 30 and xl[0] < 22 and xl[1] > 38
    assert 's = 20.40 〜 39.90 m' in box.label.value                       # 20 m 以上の最初の要素から、40 m 以下の最後の要素まで


def test_zoom_buttons_names_and_spec(ring, stub_widgets):
    """全周・拡大・縮小・◀ ▶ のボタン、要素の名前での範囲、関数の入力 (`DX DY`)、最初の範囲 (`region=`)。名前が無いと、画面に出して、続ける"""
    box = ring.zoom('BX BY')
    hbox, rng_row, names_row = box.children[0], box.children[1], box.children[2]
    btn = {b.description: b for b in hbox.children if isinstance(b, _Button)}
    assert set(btn) == {'全周', '拡大', '縮小', '◀', '▶'}
    box.set_range(30, 50)
    a, b = box.range.value
    btn['拡大'].click()
    a2, b2 = box.range.value
    assert (b2 - a2) == pytest.approx((b - a) / 2, abs=0.1)              # 拡大: 範囲の幅が半分
    btn['縮小'].click()
    a3, b3 = box.range.value
    assert (b3 - a3) == pytest.approx(2 * (b2 - a2), abs=0.2)           # 縮小: 範囲の幅が 2 倍
    lo = box.range.value[0]
    btn['▶'].click()
    assert box.range.value[0] > lo                                        # 右へ
    btn['◀'].click()
    btn['全周'].click()
    s_all = ring.value('Twiss["S","*"]')
    assert box.range.value == (s_all[0], s_all[-1])
    # 要素の名前で範囲を決める
    f_from, f_to, b_names = names_row.children
    elem = ring.value('LINE["NAME","*"]')
    f_from.value, f_to.value = 'QF.3', 'QF.6'
    b_names.click()
    sa, sb = box.range.value
    assert sa == pytest.approx(s_all[elem.index('QF.3')]) and sb == pytest.approx(s_all[elem.index('QF.6')])
    assert 'QF.3' in box.label.value and 'QF.6' in box.label.value
    f_from.value = 'NOSUCH.1'
    b_names.click()
    assert '見つかりません' in box.output.text and "'NOSUCH.1'" in box.output.text
    f_from.value = 'ORIGIN.1'                                             # ORIGIN は 1 つだけなので、名前は ORIGIN (.1 は付かない)。似た名前を示す
    b_names.click()
    assert "'ORIGIN.1'" in box.output.text and '似た名前: ORIGIN' in box.output.text
    # 関数の入力を変える → 描き直す
    n = len(stub_widgets)
    box.spec.value = 'DX DY & BX BY'
    assert len(stub_widgets) == n + 1 and stub_widgets[-1][0] == 3        # DX・DY の枠と BX・BY の枠 + 配置
    # 最初の範囲
    box2 = ring.zoom('BX BY', region=('QF.10', 'QF.20'))
    assert box2.range.value[0] == pytest.approx(s_all[elem.index('QF.10')]) and box2.range.value[1] == pytest.approx(s_all[elem.index('QF.20')])
    box3 = ring.zoom('BX BY', region=(20.0, 40.0), lattice=False)
    assert stub_widgets[-1][0] == 1                                       # lattice=False: 枠だけ (BX BY の 1 枠。配置なし)
    with pytest.raises(ValueError, match="'QFX.1'.*似た名前"):          # 名前が違うと、分かりやすいエラー (SAD は複数あるときだけ .1 を付ける)
        ring.zoom('BX BY', region=('QFX.1', 'QF.3'))
    z4 = ring.zoom('BX BY', region=('ORIGIN', 'QF.3'))                    # 1 つだけの要素は、名前そのまま
    assert z4.range.value[0] == 0.0
    with pytest.raises(RuntimeError, match='まだ SAD を実行していません'):
        Session().zoom('BX')


def test_real_ipywidgets_explore_and_zoom(ring):
    """本物の ipywidgets があるとき (カーネルの外): スライダーの値を変えると、SAD に値が入り、更新される (state で成否を見る)。
    Output に出る内容は、カーネルの中でないと、ためられないので、ここでは見ない (下の本物のカーネルの試験で、エラーなく動くことを見る)"""
    w = pytest.importorskip('ipywidgets')
    pytest.importorskip('IPython')
    plt = pytest.importorskip('matplotlib.pyplot')
    import matplotlib
    matplotlib.use('Agg', force=True)
    box = ring.explore({'kqf': (0.60, 0.80, 0.005, 0.70)}, 'LINE["K1","QF"] = kqf; CALC;')
    assert isinstance(box, w.VBox) and isinstance(box.sliders['kqf'], w.FloatSlider)
    assert box.state == {'count': 1, 'error': None}
    box.sliders['kqf'].value = 0.72
    assert ring.value('kqf') == 0.72 and box.state == {'count': 2, 'error': None}
    z = ring.zoom('BX BY & EX')
    assert isinstance(z.range, w.FloatRangeSlider) and z.state == {'count': 1, 'error': None}
    z.set_range(20, 40)
    assert z.range.value[0] == pytest.approx(20, abs=0.5) and z.state == {'count': 2, 'error': None}
    plt.close('all')


def test_widgets_work_in_a_real_kernel():
    """本物のカーネル (nbclient) で、`sad.explore`・`sad.zoom` が、エラーなく動き、スライダー・範囲を変えると更新される (ipywidgets・nbclient・ipykernel があるとき)"""
    pytest.importorskip('ipywidgets')
    nbformat = pytest.importorskip('nbformat')
    nbclient = pytest.importorskip('nbclient')
    pytest.importorskip('ipykernel')
    pytest.importorskip('matplotlib')
    from nbformat.v4 import new_code_cell, new_notebook
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    cells = [
        new_code_cell("import os, sys\nsys.path.insert(0, %r)\nos.environ['PYSAD_QUIET'] = '1'\n%%load_ext pysad.notebook" % root),
        new_code_cell('%%sad lattice\n' + LAT),
        new_code_cell('%%sad -q\nFFS;\nUSE RING; CELL; CALC;'),
        new_code_cell("box = sad.explore({'kqf': (0.60, 0.80, 0.005, 0.70)}, 'LINE[\"K1\",\"QF\"] = kqf; CALC;')\n"
                      "box.sliders['kqf'].value = 0.72\n"
                      "print('RESULT explore', box.state['count'], box.state['error'], sad.value('kqf'))"),
        new_code_cell("z = sad.zoom('DX DY & BX BY')\nz.set_range(20, 40)\nz.spec.value = 'BX BY'\n"
                      "print('RESULT zoom', z.state['count'], z.state['error'], '%.1f' % z.range.value[0])"),
    ]
    nb = new_notebook(cells=cells)
    nbclient.NotebookClient(nb, timeout=180, kernel_name='python3', resources={'metadata': {'path': root}}).execute()
    res = {}
    for c in nb.cells:
        for o in c.get('outputs', []):
            assert o.output_type != 'error', o
            if o.output_type == 'stream' and 'RESULT' in o.text:
                line = [l for l in o.text.split('\n') if l.startswith('RESULT')][0].split()
                res[line[1]] = line[2:]
    assert res['explore'] == ['2', 'None', '0.72'], res
    assert res['zoom'][1] == 'None' and int(res['zoom'][0]) >= 3 and res['zoom'][2] == '20.0', res


def test_figures_are_images_even_when_the_kernel_backend_is_not_inline(monkeypatch):
    """カーネルの matplotlib の backend が inline でない (Agg。サーバの設定で起きる) ときも、`DRAW` の図と、`sad.zoom`・`sad.explore` の図は、
    文字 (`<Figure size ...>`) でなく画像 (image/png) で出る (本物のカーネル)"""
    nbformat = pytest.importorskip('nbformat')
    nbclient = pytest.importorskip('nbclient')
    pytest.importorskip('ipykernel')
    pytest.importorskip('matplotlib')
    from nbformat.v4 import new_code_cell, new_notebook
    monkeypatch.setenv('MPLBACKEND', 'Agg')
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    cells = [
        new_code_cell("import os, sys\nsys.path.insert(0, %r)\nos.environ['PYSAD_QUIET'] = '1'\nimport matplotlib\nprint('RESULT backend', matplotlib.get_backend())\n%%load_ext pysad.notebook" % root),
        new_code_cell('%%sad lattice\n' + LAT),
        new_code_cell('%%sad -q\nFFS;\nUSE RING; CELL; CALC;'),
        new_code_cell('%%sad --continue\nDRAW BX BY LAT;'),
        new_code_cell("from IPython.utils.capture import capture_output\nfrom pysad import widgets\nfig = widgets._beta_plot(sad)\n"
                      "with capture_output() as cap:\n    widgets._show_figure(fig)\n"
                      "print('RESULT widget', [sorted(o.data.keys()) for o in cap.outputs])"),
    ]
    nb = new_notebook(cells=cells)
    nbclient.NotebookClient(nb, timeout=180, kernel_name='python3', resources={'metadata': {'path': root}}).execute()
    text = ''
    for o in nb.cells[0].get('outputs', []) + nb.cells[4].get('outputs', []):
        assert o.output_type != 'error', o
        if o.output_type == 'stream':
            text += o.text
    assert 'RESULT backend agg' in text.replace('Agg', 'agg'), text                   # matplotlib の版で 'agg' と 'Agg' がある
    assert "RESULT widget [['image/png', 'text/plain']]" in text, text
    draw_out = nb.cells[3].get('outputs', [])
    assert [o for o in draw_out if o.output_type == 'display_data' and 'image/png' in o.data], draw_out     # DRAW の図が画像で出る
