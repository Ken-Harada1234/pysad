# -*- coding: utf-8 -*-
"""SAD の台本の EPICS の関数 (CaGet・CaPut・CaRead・CaWrite・CaOpen) を pyepics で動かす (`pysad/epicssad.py`) の試験。

偽の IOC (caproto。`epics_demo_ioc.py`。PV は偽の `DEMO:` の名前だけ) を、手元 (127.0.0.1) の空いているポートで別のプロセスに立てて、
pysad の `CaGet`・`CaPut` (pyepics) で読み書きする。pyepics と caproto が無い環境では skip する。
pyepics・caproto が別の仮想環境にあるときは、環境変数 `PYSAD_EPICS_SITE` にその `site-packages` を指定する (sys.path の最後に足す。
IOC は `PYSAD_EPICS_PYTHON` の python (既定は今の python) で起こす)。
確認すること: 戻り値の形 (SAD の `CaSad.n`・`tfefun2.f` と同じ: リスト・文字列・enum)、別の実装 (caproto のクライアント) との値の一致、
書き込みが既定で実行されないこと・`allow` の前置き・読み取り専用の PV・つながらない PV の失敗、`Do[]` の中の読み書き。
"""
from __future__ import annotations

import io
import os
import socket
import subprocess
import sys
import time

import pytest

_SITE = os.environ.get('PYSAD_EPICS_SITE')
if _SITE and _SITE not in sys.path:
    sys.path.append(_SITE)                       # 末尾に足す (今の環境の numpy などを優先する)

pytest.importorskip('epics')
pytest.importorskip('caproto')

HERE = os.path.dirname(os.path.abspath(__file__))


def _free_port() -> int:
    s = socket.socket()
    s.bind(('127.0.0.1', 0))
    port = s.getsockname()[1]
    s.close()
    return port


@pytest.fixture(scope='module')
def ioc():
    """偽の IOC を別のプロセスで起こす。pyepics は、手元の、この IOC だけを探す (職場の本物の制御系と混ざらない)。"""
    port = _free_port()
    env = dict(os.environ)
    env.update({'EPICS_CA_ADDR_LIST': '127.0.0.1', 'EPICS_CA_AUTO_ADDR_LIST': 'NO', 'EPICS_CA_SERVER_PORT': str(port),
                'EPICS_CA_REPEATER_PORT': str(port + 1), 'PYTHONUNBUFFERED': '1'})
    if _SITE:
        env['PYTHONPATH'] = _SITE + os.pathsep + env.get('PYTHONPATH', '')
    py = os.environ.get('PYSAD_EPICS_PYTHON') or sys.executable
    proc = subprocess.Popen([py, os.path.join(HERE, 'epics_demo_ioc.py'), str(port)], env=env, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    saved = {k: os.environ.get(k) for k in env if k.startswith('EPICS_')}
    os.environ.update({k: v for k, v in env.items() if k.startswith('EPICS_')})
    try:
        import epics
        t0 = time.time()
        while time.time() - t0 < 20:
            if proc.poll() is not None:
                pytest.skip('偽の IOC が起動しない: %s' % proc.stderr.read().decode(errors='replace')[-300:])
            if epics.caget('DEMO:CNT', timeout=1.0) is not None:
                break
        else:
            pytest.skip('偽の IOC につながらない')
        yield port
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=10)
        except Exception:
            proc.kill()
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


@pytest.fixture(autouse=True)
def _clean():
    """登録の表・記録・既定の設定を、試験の前後で元に戻す"""
    from pysad import epicssad, pyfunc
    saved = dict(pyfunc.REGISTRY)
    epicssad.LOG.clear()
    yield
    epicssad.uninstall()
    pyfunc.REGISTRY.clear()
    pyfunc.REGISTRY.update(saved)
    epicssad.STATE.update({'write': None, 'allow': None, 'timeout': 2.0})
    os.environ.pop('PYSAD_EPICS_WRITE', None)


def _run(src: str):
    from pysad.sadscript import Interp
    buf = io.StringIO()
    I = Interp(out=buf)
    I.run(src, 'script')
    return buf.getvalue(), I


def _lines(out: str):
    return [l for l in out.split('\n') if l.strip()]


def test_caget_return_forms_match_sad(ioc):
    """CaGet は、数値の PV は実数のリスト (スカラーは長さ 1)、文字列・char・enum は文字列のリスト。PV のリストはリストのリスト"""
    from pysad import epicssad
    epicssad.install()
    out, I = _run('a = CaGet["DEMO:BPM:X"]; b = CaGet["DEMO:BPM:ORBIT"]; c = CaGet["DEMO:CNT"]; d = CaGet["DEMO:NAME"];'
                  ' e = CaGet["DEMO:MODE"]; f = CaGet["DEMO:DESC"]; g = CaGet[{"DEMO:BPM:X", "DEMO:CNT"}];')
    assert out.strip() == ''
    assert I.get('a') == [0.25] and I.get('b') == [0.1, 0.2, 0.3, 0.4] and I.get('c') == [7.0]
    assert I.get('d') == ['demo'] and I.get('e') == ['Off'] and I.get('f') == ['beam position']
    assert I.get('g') == [[0.25], [7.0]]


def test_values_match_independent_caproto_client(ioc):
    """別の実装 (caproto の純 Python のクライアント) で読んだ値と一致する (pyepics は C のライブラリ、caproto は別の実装)"""
    from caproto.sync.client import read
    from pysad import epicssad
    epicssad.install()
    out, I = _run('x = CaGet["DEMO:BPM:X"][1]; o = CaGet["DEMO:BPM:ORBIT"]; n = CaGet["DEMO:CNT"][1];')
    assert out.strip() == ''
    assert I.get('x') == pytest.approx(float(read('DEMO:BPM:X', timeout=5).data[0]))
    assert I.get('o') == pytest.approx([float(v) for v in read('DEMO:BPM:ORBIT', timeout=5).data])
    assert I.get('n') == float(read('DEMO:CNT', timeout=5).data[0])


def test_caput_does_not_write_by_default(ioc):
    """書き込みは既定で実行しない: 表示と記録だけで、現在の値を返す。IOC の値は変わらない"""
    import epics
    from pysad import epicssad
    epicssad.install()
    before = epics.caget('DEMO:MAG:CUR')
    out, I = _run('r = CaPut["DEMO:MAG:CUR", 99.0];')
    assert '[EPICS 書き込みなし] CaPut[DEMO:MAG:CUR, 99.0]' in out
    assert I.get('r') == [before]
    assert epics.caget('DEMO:MAG:CUR') == before
    assert epicssad.LOG == [('DEMO:MAG:CUR', 99.0, 'skipped')]


def test_caput_writes_when_allowed_and_returns_readback(ioc):
    """write=True で書く。戻り値は書いたあとに読み直した値。電源の応答を模した読み戻しの PV も変わる"""
    import epics
    from pysad import epicssad
    epicssad.install(write=True, allow=('DEMO:MAG:',))
    out, I = _run('r = CaPut["DEMO:MAG:CUR", 12.5]; rb = CaGet["DEMO:MAG:CUR_RB"][1];')
    assert out.strip() == ''
    assert I.get('r') == [12.5] and I.get('rb') == 12.5
    assert epics.caget('DEMO:MAG:CUR') == 12.5
    assert epicssad.LOG[-1] == ('DEMO:MAG:CUR', 12.5, 'written')
    out, I = _run('r = CaPut["DEMO:MAG:CUR", 10.0];')
    assert I.get('r') == [10.0]                          # 元に戻す


def test_write_by_environment_variable(ioc):
    import epics
    from pysad import epicssad
    epicssad.install()                                    # write=None のとき、環境変数 PYSAD_EPICS_WRITE
    os.environ['PYSAD_EPICS_WRITE'] = '1'
    try:
        _run('r = CaPut["DEMO:MAG:CUR", 11.0];')
        assert epics.caget('DEMO:MAG:CUR') == 11.0
        _run('r = CaPut["DEMO:MAG:CUR", 10.0];')
    finally:
        os.environ.pop('PYSAD_EPICS_WRITE', None)


def test_allow_prefix_refuses_other_pvs(ioc):
    """allow の前置きに合わない PV は、write=True でも書かない"""
    import epics
    from pysad import epicssad
    epicssad.install(write=True, allow=('DEMO:OTHER:',))
    before = epics.caget('DEMO:MAG:CUR')
    out, I = _run('r = CaPut["DEMO:MAG:CUR", 55.0];')
    assert '[EPICS 書き込みなし]' in out and epics.caget('DEMO:MAG:CUR') == before


def test_array_write_and_list_forms(ioc):
    """実数のリストは配列の PV に書ける。CaPut[PVのリスト, 値のリスト] は 1 つずつ"""
    import epics
    from pysad import epicssad
    epicssad.install(write=True, allow=('DEMO:MAG:',))
    out, I = _run('r = CaPut["DEMO:MAG:VEC", {4, 5, 6}]; s = CaPut[{"DEMO:MAG:CUR", "DEMO:MAG:VEC"}, {13.0, {7, 8}}];')
    assert out.strip() == ''
    assert I.get('r') == [4.0, 5.0, 6.0] and I.get('s') == [[13.0], [7.0, 8.0]]
    _run('CaPut["DEMO:MAG:CUR", 10.0]; CaPut["DEMO:MAG:VEC", {1, 2, 3}];')
    assert epics.caget('DEMO:MAG:CUR') == 10.0


def test_string_and_enum_write(ioc):
    """文字列の PV には文字列を、enum の PV には選択肢の文字列を書ける"""
    from pysad import epicssad
    epicssad.install(write=True, allow=('DEMO:',))
    out, I = _run('a = CaPut["DEMO:NAME", "abc"]; b = CaPut["DEMO:MODE", "On"];')
    assert out.strip() == ''
    assert I.get('a') == ['abc'] and I.get('b') == ['On']
    _run('CaPut["DEMO:NAME", "demo"]; CaPut["DEMO:MODE", "Off"];')


def test_read_only_pv_fails_and_script_continues(ioc):
    """書き込み禁止の PV への書き込みは、$Failed と ???Python::error で、台本は続く (SAD のエラーと同じ流儀)"""
    from pysad import epicssad
    epicssad.install(write=True, allow=('DEMO:',))
    out, I = _run('r = CaPut["DEMO:MAG:CUR_RB", 1.0]; Print["after"];')
    assert '???Python::error: CaPut' in out and 'after' in out
    assert str(I.get('r')) == '$Failed'


def test_unconnected_pv_fails(ioc):
    from pysad import epicssad
    epicssad.install(timeout=0.5)
    out, I = _run('r = CaGet["DEMO:NO:SUCH:PV"]; Print["after"];')
    assert '???Python::error: CaGet' in out and 'CA::open' in out and 'after' in out
    assert str(I.get('r')) == '$Failed'


def test_caopen_handles(ioc):
    """CaOpen のハンドル (実数) で CaRead・CaWrite できる (SAD の使い方)"""
    from pysad import epicssad
    epicssad.install()
    out, I = _run('h = CaOpen["DEMO:CNT"]; r = CaRead[h]; hs = CaOpen["DEMO:BPM:X", "DEMO:CNT"]; q = CaRead[hs];')
    assert out.strip() == ''
    assert I.get('r') == [7.0] and I.get('q') == [[0.25], [7.0]] and isinstance(I.get('h'), float)


def test_script_structure_stays_sad(ioc):
    """Do[]・If[]・Break[] は SAD のまま、CaGet・CaPut の部分だけが pyepics。読んで、書いて、読み戻しを確かめる繰り返し"""
    import epics
    from pysad import epicssad
    epicssad.install(write=True, allow=('DEMO:MAG:',))
    out, I = _run('Do[ x = CaGet["DEMO:BPM:X"][1]; r = CaPut["DEMO:MAG:CUR", x * 10 + i][1];'
                  ' rb = CaGet["DEMO:MAG:CUR_RB"][1];'
                  ' If[Abs[rb - r] > 1e-9, Print["mismatch ", i]; Break[], Print["i=", i, " cur=", r]], {i, 1, 4}];')
    assert _lines(out) == ['i=1 cur=3.5', 'i=2 cur=4.5', 'i=3 cur=5.5', 'i=4 cur=6.5']
    _run('CaPut["DEMO:MAG:CUR", 10.0];')
    assert epics.caget('DEMO:MAG:CUR') == 10.0


def test_install_without_pyepics_message(monkeypatch):
    """pyepics が無いと、install() は分かりやすいエラーを出す"""
    from pysad import epicssad
    monkeypatch.setitem(sys.modules, 'epics', None)
    with pytest.raises(epicssad.EpicsSadError, match='pyepics'):
        epicssad.install()
