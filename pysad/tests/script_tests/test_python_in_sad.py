# -*- coding: utf-8 -*-
"""SAD の台本から Python の関数を呼ぶ機能 (`pysad/pyfunc.py`、`sad.register`・`pysad.register_function`・`PythonEval["式"]`) の試験。

偽の関数だけで試験する (EPICS・matplotlib は要らない。matplotlib の例は Agg で、無ければ skip)。
`Do[]`・`If[]` の構造のまま呼べること、値の変換、例外の扱い (`???Python::error` を出して `$Failed`、台本は続く)、`--continue` と最初からの実行の両方に効くこと、
名前の衝突の拒否、`interp` の受け渡し、`名前->値` のキーワード引数、登録の取り消し、IPython の名前空間を試験する。
"""
from __future__ import annotations

import io
import sys

import pytest

import pysad
from pysad import pyfunc
from pysad.notebook import Session
from pysad.sadscript import Interp, Null, Rule, Sym

LAT = '''MOMENTUM = 3GEV;
DRIFT D1 = (L=1.0) D2 = (L=0.5);
QUAD QF = (L=0.3 K1=0.7) QD = (L=0.3 K1=-0.6);
BEND B = (L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);
LINE CELL = (QF D2 B D2 QD D1);
LINE RING = (24*CELL);
'''


@pytest.fixture(autouse=True)
def _clean_registry():
    """登録の表と名前空間を、試験の前後で元に戻す (プロセスで 1 つの表なので、試験が互いに影響しない)"""
    saved, ns = dict(pyfunc.REGISTRY), pyfunc.NAMESPACE
    pyfunc.REGISTRY.clear()
    yield
    pyfunc.REGISTRY.clear()
    pyfunc.REGISTRY.update(saved)
    pyfunc.NAMESPACE = ns


def _script(src: str):
    """SADScript だけ (FFS なし) を実行して、(出力, 解釈器) を返す"""
    buf = io.StringIO()
    I = Interp(out=buf)
    I.run(src, 'script')
    return buf.getvalue(), I


def _line(out: str, prefix: str) -> str:
    return [l for l in out.split('\n') if l.startswith(prefix)][0]


# ---------------------------------------------------------------------- 値の変換
def test_to_py_and_to_sad_conversions():
    """SAD → Python: Null→None、リストは中身も。Python → SAD: None→Null、bool・int→float、tuple→リスト、numpy→リスト・float、複素数はそのまま"""
    assert pyfunc.to_py(Null) is None and pyfunc.to_py([1.0, [2.0, Null]]) == [1.0, [2.0, None]] and pyfunc.to_py('s') == 's'
    assert pyfunc.to_sad(None) is Null
    assert pyfunc.to_sad(True) == 1.0 and type(pyfunc.to_sad(True)) is float and pyfunc.to_sad(False) == 0.0
    assert pyfunc.to_sad(3) == 3.0 and type(pyfunc.to_sad(3)) is float
    assert pyfunc.to_sad((1, [2, None])) == [1.0, [2.0, Null]]
    assert pyfunc.to_sad(1 + 2j) == 1 + 2j
    sym = Sym('abc')
    assert pyfunc.to_sad(sym) is sym
    np = pytest.importorskip('numpy')
    assert pyfunc.to_sad(np.array([0.1, 0.2])) == [0.1, 0.2] and type(pyfunc.to_sad(np.float64(2.5))) is float
    with pytest.raises(TypeError):
        pyfunc.to_sad(object())


def test_values_pass_between_script_and_python():
    """数・文字列・リスト・Null・bool・numpy が、台本と Python の間で受け渡される"""
    np = pytest.importorskip('numpy')
    pyfunc.register('Py1', lambda x: x * 2)
    pyfunc.register('PyList', lambda: [1, 2, [3, 4]])
    pyfunc.register('PyNone', lambda: None)
    pyfunc.register('PyStr', lambda t: t + '!')
    pyfunc.register('PyArr', lambda: np.array([0.1, 0.2, 0.3]))
    pyfunc.register('PyBool', lambda: True)
    pyfunc.register('PyIn', lambda a, b, c: [type(a).__name__, type(b).__name__, type(c).__name__, a, b, c])
    out, I = _script('Print["A=", Py1[2.5], " B=", PyList[], " C=", PyNone[], " D=", PyStr["ab"], " E=", PyArr[], " F=", PyBool[]];'
                     'r = PyIn[{1,2}, "s", Null];')
    assert _line(out, 'A=') == 'A=5 B={1,2,{3,4}} C=Null D=ab! E={.1,.2,.3} F=1'
    assert I.get('r') == ['list', 'str', 'NoneType', [1.0, 2.0], 's', Null]


# ---------------------------------------------------------------------- Do・If の構造
def test_called_inside_do_and_if_keeps_the_sad_structure():
    """Do[] の中で呼び、If[] で Break[]: 構造と評価の順序は SAD のまま (i=4 で止まる)"""
    log = []
    pyfunc.register('Probe', lambda i: log.append(i) or i * 2.0)
    out, I = _script('res = {};\nDo[ v = Probe[i]; If[v > 6, Break[], Null]; res = Append[res, v], {i, 1, 10}];\nPrint["res=", res];')
    assert log == [1.0, 2.0, 3.0, 4.0] and 'res={2,4,6}' in out and I.get('res') == [2.0, 4.0, 6.0]


def test_index_on_the_result_like_caget_scripts():
    """`関数[...][1]` の形 (戻り値のリストの 1 番目)。SAD の自動読み込みの名前 (CaGet など) も登録できる (登録が優先)"""
    pyfunc.register('CaGet', lambda pv: [0.11, 0.22, 0.33] if pv.endswith(':X') else 500.1234)
    out, I = _script('f = CaGet["DEMO:BPM:X"][1]; g = CaGet["DEMO:RF:FREQ"]; Print["f=", f, " g=", g];')
    assert _line(out, 'f=') == 'f=.11 g=500.1234'


def test_scripts_defined_in_sad_override_nothing_and_python_function_works_in_module():
    """Module[] の中・SAD で定義した関数の中からも呼べる"""
    pyfunc.register('Py1', lambda x: x + 1)
    out, I = _script('f[x_] := Module[{y}, y = Py1[x]; y * 10];\nr = f[2];')
    assert I.get('r') == 30.0


# ---------------------------------------------------------------------- 例外・引数
def test_exception_prints_message_returns_failed_and_script_continues():
    """Python の関数が例外 → `???Python::error: …` を出し、`$Failed` を返す。Do[] は続く"""
    def sometimes(i):
        if i == 2:
            raise RuntimeError('boom')
        return i
    pyfunc.register('Boom', sometimes)
    out, I = _script('res = {};\nDo[ res = Append[res, Boom[i]], {i, 1, 3}];\nPrint["res=", res];')
    assert '???Python::error: Boom[...]: RuntimeError: boom' in out and 'res={1,$Failed,3}' in out


def test_wrong_number_of_arguments_is_an_error_not_a_crash():
    """引数の数が違う → TypeError を表示して `$Failed`"""
    pyfunc.register('Py1', lambda x: x)
    out, I = _script('x = Py1[1, 2];\nPrint["x=", x];')
    assert 'TypeError' in out and 'x=$Failed' in out


def test_keyboard_interrupt_is_not_swallowed():
    """セルの中断 (KeyboardInterrupt) は、`$Failed` にせず、そのまま通す"""
    def interrupted():
        raise KeyboardInterrupt()
    pyfunc.register('Stopit', interrupted)
    with pytest.raises(KeyboardInterrupt):
        _script('x = Stopit[];')


def test_trailing_rules_become_keyword_arguments():
    """引数の最後の `名前->値` は、Python のキーワード引数になる"""
    seen = {}
    def f(pos, title='t', scale=1.0):
        seen.update(pos=pos, title=title, scale=scale)
        return 0
    pyfunc.register('Show', f)
    _script('r = Show[{1,2}, title->"over", scale->2];')
    assert seen == {'pos': [1.0, 2.0], 'title': 'over', 'scale': 2.0}


def test_function_that_asks_for_interp_gets_the_interpreter():
    """`interp` という名前の引数を持つ関数には、今の解釈器が渡る。SAD の変数を読み書きできる"""
    def touch(interp):
        interp.assign('fromPy', 7.0)
        return interp.get('k0var')
    pyfunc.register('Touch', touch)
    out, I = _script('k0var = 3.5;\nr = Touch[];\nPrint["r=", r, " fromPy=", fromPy];')
    assert _line(out, 'r=') == 'r=3.5 fromPy=7'


def test_python_prints_go_to_stdout_not_to_sad_output(capsys):
    """Python の print は標準出力に出る (SAD の出力の流れとは別)"""
    pyfunc.register('Noisy', lambda i: print('py-print', i) or i)
    out, I = _script('Do[Noisy[i], {i, 1, 2}];')
    cap = capsys.readouterr().out
    assert 'py-print 1.0' in cap and 'py-print 2.0' in cap and 'py-print' not in out


# ---------------------------------------------------------------------- PythonEval["式"]
def test_python_expression_uses_the_namespace_and_falls_back_to_exec():
    """`PythonEval["式"]`: 名前空間の値を使って評価。式でなければ文として実行 (代入。値は Null)。エラーは `$Failed`"""
    pyfunc.NAMESPACE = {'pv': {'DEMO:MAG:CUR': 12.5}}
    out, I = _script('a = PythonEval["pv[\\"DEMO:MAG:CUR\\"] * 2"];\nb = PythonEval["z = 41"];\nc = PythonEval["z + 1"];\nd = PythonEval["1/0"];\ne = PythonEval[3];\n'
                     'Print["a=", a, " b=", b, " c=", c, " d=", d, " e=", e];')
    assert _line(out, 'a=') == 'a=25 b=Null c=42 d=$Failed e=$Failed' and pyfunc.NAMESPACE['z'] == 41
    assert 'ZeroDivisionError' in out and 'PythonEval[...] の引数は' in out


# ---------------------------------------------------------------------- 登録の規則
def test_registering_existing_sad_names_is_refused_unless_override():
    """SAD がすでに持つ名前 (Print・Twiss など) は拒否。override=True で置き換え。予約名・不正な名前・呼べないものも拒否"""
    with pytest.raises(ValueError, match='SAD にある名前'):
        pyfunc.register('Print', lambda *a: None)
    with pytest.raises(ValueError, match='予約'):
        pyfunc.register('PythonEval', lambda *a: None)
    for bad in ('1abc', 'a b', 'a-b', ''):
        with pytest.raises(ValueError):
            pyfunc.register(bad, lambda: 0)
    with pytest.raises(TypeError):
        pyfunc.register('NotCallable', 42)
    pyfunc.register('Twice', lambda x: x * 2)
    pyfunc.register('Twice', lambda x: x * 3)                      # 自分が登録した名前の再登録は置き換え
    _, I = _script('r = Twice[2];')
    assert I.get('r') == 6.0
    pyfunc.register('Print', lambda *a: 99.0, override=True)       # override=True
    _, I = _script('r = Print[1];')
    assert I.get('r') == 99.0


def test_unregister_removes_the_function():
    """登録を外すと、台本の `Name[...]` は評価されないまま残る (SAD の未定義の関数と同じ)"""
    pyfunc.register('Gone', lambda: 1)
    assert pyfunc.unregister('Gone') is True and pyfunc.unregister('Gone') is False and 'Gone' not in pyfunc.registered()
    out, I = _script('Print["x=", Gone[1]];')
    assert _line(out, 'x=') == 'x=Gone[1]'


def test_decorator_forms():
    """`register(名前)` と `@register('名前')` のデコレータ。関数自身は、そのまま返る"""
    @pyfunc.register('Deco')
    def f(x):
        return x + 100
    assert f(1) == 101 and 'Deco' in pyfunc.registered()
    _, I = _script('r = Deco[1];')
    assert I.get('r') == 101.0


# ---------------------------------------------------------------------- Session (notebook)・pysad.register_function
def test_session_registered_function_works_in_continue_and_in_fresh_runs():
    """`sad.register`: 実行のあとで登録しても、`--continue` の解釈器と、最初からの実行 (新しい解釈器) の両方で呼べる"""
    s = Session()
    s.add_lattice(LAT)
    buf = io.StringIO()
    s.run('FFS;\nUSE RING; CELL; CALC;\n', out=buf)
    s.register('Late', lambda: 42)                                 # 実行のあとで登録 (今ある解釈器にも入る)
    buf = io.StringIO()
    s.run('Print["L=", Late[]];\n', cont=True, out=buf)
    assert 'L=42' in buf.getvalue()
    buf = io.StringIO()
    s.run('FFS;\nPrint["L=", Late[]];\n', out=buf)
    assert 'L=42' in buf.getvalue()
    assert 'Late' in s.functions() and s.unregister('Late') is True
    buf = io.StringIO()
    s.run('Print["L=", Late[]];\n', cont=True, out=buf)           # 今ある解釈器からも外れている
    assert 'L=Late[]' in buf.getvalue()


def test_session_function_decorator_and_default_name():
    """`@sad.function()` は関数自身の名前、`@sad.function('名前')` は指定の名前で登録する。`_` を含む Python の名前は、SAD の名前にできない (指定を促す)"""
    s = Session()
    @s.function()
    def shiftup(x):
        return x + 1
    @s.function('Named')
    def other(x):
        return x * 2
    assert set(s.functions()) >= {'shiftup', 'Named'}
    _, I = _script('a = shiftup[1]; b = Named[4];')
    assert (I.get('a'), I.get('b')) == (2.0, 8.0)
    with pytest.raises(ValueError, match='ShiftUp'):
        @s.function()
        def shift_up(x):
            return x


def test_pysad_register_function_works_with_pysad_run():
    """`pysad.register_function` (マジックなし) で登録し、`pysad.run` の台本から呼ぶ"""
    pysad.register_function('RunDouble', lambda x: x * 2)
    buf = io.StringIO()
    pysad.run('FFS;\nPrint["V=", RunDouble[21]];\n', lattice=LAT, reset=True, out=buf)
    assert 'V=42' in buf.getvalue()
    assert pysad.unregister_function('RunDouble') is True


def test_matplotlib_figure_from_inside_a_sad_loop():
    """台本の `Do[]` の中から、matplotlib を直接呼んで図を作る (Agg。notebook では、その出力に図が出る)"""
    plt = pytest.importorskip('matplotlib.pyplot')
    import matplotlib
    matplotlib.use('Agg', force=True)
    made = []
    def show_orbit(pos, title='orbit'):
        fig = plt.figure()
        ax = fig.add_subplot(111)
        ax.plot(pos)
        ax.set_title(title)
        made.append((len(ax.lines[0].get_ydata()), ax.get_title()))
        plt.close(fig)
        return 0
    pysad.register_function('ShowOrbit', show_orbit)
    try:
        buf = io.StringIO()
        pysad.run('FFS;\nDo[ShowOrbit[{1, 2, 3, i}, title->"step"], {i, 1, 2}];\n', lattice=LAT, reset=True, out=buf)
    finally:
        pysad.unregister_function('ShowOrbit')
    assert made == [(4, 'step'), (4, 'step')]


def test_ipython_namespace_is_used_by_python_expression():
    """`%load_ext pysad.notebook` で、`PythonEval["式"]` の名前空間が、notebook (IPython) の名前空間になる。`%unload_ext` で元に戻る"""
    pytest.importorskip('IPython')
    from IPython.core.interactiveshell import InteractiveShell
    ip = InteractiveShell.instance()
    ip.extension_manager.unload_extension('pysad.notebook')      # 他の試験で読み込み済みでも、読み込み直して確かめる
    ip.run_line_magic('load_ext', 'pysad.notebook')
    try:
        assert pyfunc.NAMESPACE is ip.user_ns
        ip.user_ns['nb_value'] = 123.5
        out, I = _script('v = PythonEval["nb_value + 1"];')
        assert I.get('v') == 124.5
    finally:
        ip.run_line_magic('unload_ext', 'pysad.notebook')
    assert pyfunc.NAMESPACE is not ip.user_ns
    ip.run_line_magic('load_ext', 'pysad.notebook')             # 後の試験のために戻す (他の試験の期待は読み込み済み)


def test_new_module_keeps_python39_compatibility():
    """pyfunc.py は、3.9 でも import できる (先頭に `from __future__ import annotations`)"""
    import inspect
    src = inspect.getsource(pyfunc)
    assert 'from __future__ import annotations' in src
    assert sys.version_info >= (3, 9)


def test_session_set_is_the_reverse_of_value():
    """`sad.set('名前', 値)`: Python の値を SAD の変数に入れ、`sad.value` と台本から読める。FFS の変数 (LOSSAMPL) にも効く"""
    np = pytest.importorskip('numpy')
    s = Session()
    s.add_lattice(LAT)
    with pytest.raises(RuntimeError, match='まだ SAD を実行していません'):
        s.set('x', 1.0)
    s.run('FFS;\nUSE RING; CELL; CALC;\n', out=io.StringIO())
    s.set('k0', 3.5)
    s.set('lst', [1, 2, [3, 4]])
    s.set('arr', np.array([0.1, 0.2]))
    s.set('flag', True)
    s.set('nothing', None)
    s.set('label', 'abc')
    assert s.value('k0') == 3.5 and s.value('lst') == [1.0, 2.0, [3.0, 4.0]] and s.value('arr') == [0.1, 0.2]
    assert s.value('flag') == 1.0 and s.value('nothing') is None and s.value('label') == 'abc'
    buf = io.StringIO()
    s.run('Print["k0*2=", k0*2, " lst=", lst];', cont=True, out=buf)
    assert 'k0*2=7 lst={1,2,{3,4}}' in buf.getvalue()
    s.set('LOSSAMPL', 0.05)                                          # FFS の変数も、台本の `LOSSAMPL = 0.05;` と同じ経路
    assert s.value('LOSSAMPL') == 0.05
    for bad in ('a_b', '1x', 'a b', ''):
        with pytest.raises(ValueError, match='英字か'):
            s.set(bad, 1.0)
    with pytest.raises(TypeError):
        s.set('obj', object())                                       # SAD の値にできない型
    assert '$PySet$' not in s.interp.globals                         # 一時の変数は残らない
