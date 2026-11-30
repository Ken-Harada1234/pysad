# -*- coding: utf-8 -*-
"""同梱の読み取り専用版 `pysad/epicssad_readonly.py` の試験 (pyepics・caproto が無い環境でも走る)。

- 元の `pysad/epicssad.py` から、`tools/build_epicssad_readonly.py` で作った内容と一致する (元を直したのに、読み取り専用版が古いままにならない)。
- テキストに書き込み (put) の処理が無い。どんな設定でも書けない (`install(write=True)` は ValueError、`CaPut`・`CaWrite` は必ずエラー)。
- SAD の台本の `CaPut[...]` は、`???Python::error` と `$Failed` になり、台本は続く (pyepics の代わりに、空の `epics` で登録できる範囲)。
偽の IOC と pyepics を使った試験 (読み出しができること、IOC の値が変わらないこと) は `test_epics_pyepics.py`。
"""
from __future__ import annotations

import importlib.util
import io
import os
import sys
import types

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
TOOL = os.path.join(ROOT, 'tools', 'build_epicssad_readonly.py')
PACKAGED = os.path.join(ROOT, 'pysad', 'epicssad_readonly.py')


def _load_tool():
    if not os.path.exists(TOOL):
        pytest.skip('tools/ が無い (pip のパッケージには入らない)')
    spec = importlib.util.spec_from_file_location('build_epicssad_readonly', TOOL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _read(path):
    return open(path, encoding='utf-8', newline='').read().replace('\r\n', '\n')


def test_packaged_readonly_is_in_sync_with_the_source(tmp_path):
    """同梱の読み取り専用版は、いまの `pysad/epicssad.py` から作った内容と、一致する。
    ずれていたら、`py -3.12 tools/build_epicssad_readonly.py pysad/epicssad_readonly.py` で作り直す"""
    tool = _load_tool()
    out = tool.build(out=str(tmp_path / 'epicssad_readonly.py'))
    assert _read(out) == _read(PACKAGED), '同梱の epicssad_readonly.py が古い: tools/build_epicssad_readonly.py で作り直してください'


def test_packaged_readonly_has_no_write_code():
    """テキストに書き込みの処理が無い (put・caput・put_complete)。読み取り専用版であることの印がある"""
    t = _read(PACKAGED)
    for bad in ('.put(', 'caput(', '.caput', 'put_complete'):
        assert bad not in t, bad
    assert 'READ_ONLY_BUILD = True' in t and 'import pysad.epicssad_readonly as ep' in t


def test_readonly_module_cannot_write_with_any_setting(monkeypatch):
    """環境変数・write=True・allow のどれでも、書けない。書き込みの関数を直接呼んでも、エラー"""
    from pysad import epicssad_readonly as ro
    assert ro.READ_ONLY_BUILD is True
    monkeypatch.setenv('PYSAD_EPICS_WRITE', '1')
    with pytest.raises(ValueError, match='読み取り専用'):
        ro.install(write=True)
    with pytest.raises(ValueError, match='読み取り専用'):
        ro.install(write=True, allow=('DEMO:',))
    assert ro._write_allowed('DEMO:MAG:CUR') is False
    for call in (lambda: ro.CaWrite('X:Y', 1.0), lambda: ro.CaPut('X:Y', 1.0), lambda: ro.CaWrite(['X:Y'], [1.0]),
                 lambda: ro._put(None, 'X:Y', 1.0), lambda: ro._put_value(None, 'X:Y', 1.0)):
        with pytest.raises(Exception, match='読み取り専用'):
            call()


def test_unpackaged_and_readonly_modules_share_the_read_api():
    """読み出しの関数 (CaGet・CaRead・CaOpen・CaClose) と install・uninstall は、読み書きの版と同じ形 (import の 1 行で切り替えられる)"""
    from pysad import epicssad as rw
    from pysad import epicssad_readonly as ro
    for name in ('CaGet', 'CaRead', 'CaOpen', 'CaClose', 'CaPut', 'CaWrite', 'install', 'uninstall', 'EpicsSadError', 'FUNCTIONS', 'STATE', 'LOG'):
        assert hasattr(rw, name) and hasattr(ro, name), name
    assert sorted(rw.FUNCTIONS) == sorted(ro.FUNCTIONS)
    assert rw.READ_ONLY_BUILD is False and ro.READ_ONLY_BUILD is True


def test_sad_script_capput_fails_and_script_continues(monkeypatch):
    """台本の `CaPut` は `???Python::error ... 読み取り専用` と `$Failed`。台本は続く (空の epics で登録する。接続はしない)"""
    from pysad import epicssad_readonly as ro
    from pysad import pyfunc
    from pysad.sadscript import Interp
    monkeypatch.setitem(sys.modules, 'epics', types.ModuleType('epics'))          # install() が import できればよい (読み出しはしない)
    saved = dict(pyfunc.REGISTRY)
    try:
        ro.install()
        buf = io.StringIO()
        I = Interp(out=buf)
        I.run('r = CaPut["X:Y", 1.0]; w = CaWrite["X:Y", 2.0]; Print["after"];', 'script')
        out = buf.getvalue()
        assert out.count('???Python::error') == 2 and out.count('読み取り専用') == 2 and 'after' in out
        assert str(I.get('r')) == '$Failed' and str(I.get('w')) == '$Failed'
    finally:
        ro.uninstall()
        pyfunc.REGISTRY.clear()
        pyfunc.REGISTRY.update(saved)


# ---- pyepics が無い・壊れている・install() を呼んでいないとき: 分かりやすいメッセージ --------------------------------------------------
def test_hint_is_shown_when_epics_functions_are_used_before_install():
    """install() を呼ぶ前に、台本で CaGet・CaPut を使うと、何も言わずに式が返るのでなく、使い方を案内して $Failed (台本は続く)"""
    from pysad import pyfunc
    from pysad.sadscript import Interp
    saved = dict(pyfunc.REGISTRY)
    for n in pyfunc.EPICS_NAMES:
        pyfunc.REGISTRY.pop(n, None)
    try:
        buf = io.StringIO()
        I = Interp(out=buf)
        I.run('r = CaGet["X:Y"]; w = CaPut["X:Y", 1.0]; Print["after r=", r];', 'script')
        out = buf.getvalue()
        assert out.count('???EPICS::notinstalled') == 2 and 'epicssad_readonly' in out and 'after r=$Failed' in out
    finally:
        pyfunc.REGISTRY.clear()
        pyfunc.REGISTRY.update(saved)


def test_user_can_still_register_epics_names_without_override():
    """案内の関数があっても、利用者が `register('CaGet', 関数)` と登録できる (override なし。docs/38 の使い方)"""
    from pysad import pyfunc
    from pysad.sadscript import Interp
    saved = dict(pyfunc.REGISTRY)
    try:
        pyfunc.register('CaGet', lambda pv: [1.0])
        buf = io.StringIO()
        I = Interp(out=buf)
        I.run('v = CaGet["X:Y"][1]; Print["v=", v];', 'script')
        assert 'v=1' in buf.getvalue() and 'notinstalled' not in buf.getvalue()
    finally:
        pyfunc.REGISTRY.clear()
        pyfunc.REGISTRY.update(saved)


def test_install_message_when_pyepics_is_missing_or_broken(monkeypatch):
    """pyepics が無いと『入っていません (pip install pyepics)』、読み込めるが壊れている (libca が見つからない等) と『読み込めません (...)』。どちらも、素の例外でなく EpicsSadError"""
    import builtins
    from pysad import epicssad as rw
    from pysad import epicssad_readonly as ro
    for mod in (rw, ro):
        monkeypatch.setitem(sys.modules, 'epics', None)                  # ImportError
        with pytest.raises(mod.EpicsSadError, match='pyepics が入っていません'):
            mod.install()
        monkeypatch.delitem(sys.modules, 'epics', raising=False)
        real = builtins.__import__

        def broken(name, *a, **k):
            if name == 'epics':
                raise OSError('libca が見つかりません')
            return real(name, *a, **k)
        monkeypatch.setattr(builtins, '__import__', broken)
        with pytest.raises(mod.EpicsSadError, match='読み込めません.*libca が見つかりません'):
            mod.install()
        monkeypatch.setattr(builtins, '__import__', real)


def test_monitor_functions_say_they_are_not_implemented():
    """CaMonitor・CaOpenMonitor (EPICS の監視) は、pysad では未実装: 何も言わずに式が返るのでなく、未実装であることと代わりの方法を表示して $Failed (台本は続く)"""
    from pysad import pyfunc
    from pysad.sadscript import Interp
    saved = dict(pyfunc.REGISTRY)
    for n in pyfunc.EPICS_UNIMPLEMENTED:
        pyfunc.REGISTRY.pop(n, None)
    try:
        buf = io.StringIO()
        I = Interp(out=buf)
        I.run('m = CaMonitor["X:Y", ValueCommand :> Print["changed"]]; n = CaOpenMonitor["X:Y"]; Print["after ", m];', 'script')
        out = buf.getvalue()
        assert out.count('???EPICS::notimplemented') == 2 and 'CaGet[PV][1]' in out and 'after $Failed' in out
    finally:
        pyfunc.REGISTRY.clear()
        pyfunc.REGISTRY.update(saved)


def test_user_can_register_monitor_names_too():
    """利用者が `register('CaMonitor', 関数)` と登録すれば、案内でなく、その関数が呼ばれる"""
    from pysad import pyfunc
    from pysad.sadscript import Interp
    saved = dict(pyfunc.REGISTRY)
    try:
        pyfunc.register('CaMonitor', lambda pv, *a: 'mon:' + pv)
        buf = io.StringIO()
        I = Interp(out=buf)
        I.run('m = CaMonitor["X:Y"]; Print[m];', 'script')
        assert 'mon:X:Y' in buf.getvalue() and 'notimplemented' not in buf.getvalue()
    finally:
        pyfunc.REGISTRY.clear()
        pyfunc.REGISTRY.update(saved)
