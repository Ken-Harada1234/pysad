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


class _Ioc:
    """偽の IOC のプロセス。止める・起こし直す (接続が切れる・戻る試験用)。`int(ioc)` はポート番号"""

    def __init__(self, port, env, py):
        self.port, self.env, self.py, self.proc = port, env, py, None

    def __int__(self):
        return self.port

    def start(self, timeout=20.0):
        import epics
        self.proc = subprocess.Popen([self.py, os.path.join(HERE, 'epics_demo_ioc.py'), str(self.port)], env=self.env,
                                     stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
        t0 = time.time()
        while time.time() - t0 < timeout:
            if self.proc.poll() is not None:
                pytest.skip('偽の IOC が起動しない: %s' % self.proc.stderr.read().decode(errors='replace')[-300:])
            if epics.caget('DEMO:CNT', timeout=1.0) is not None:
                return
        pytest.skip('偽の IOC につながらない')

    def stop(self):
        if self.proc is not None and self.proc.poll() is None:
            self.proc.terminate()
            try:
                self.proc.wait(timeout=10)
            except Exception:
                self.proc.kill()


@pytest.fixture(scope='module')
def ioc():
    """偽の IOC を別のプロセスで起こす。pyepics は、手元の、この IOC だけを探す (職場の本物の制御系と混ざらない)。"""
    port = _free_port()
    env = dict(os.environ)
    env.update({'EPICS_CA_ADDR_LIST': '127.0.0.1', 'EPICS_CA_AUTO_ADDR_LIST': 'NO', 'EPICS_CA_SERVER_PORT': str(port),
                'EPICS_CA_REPEATER_PORT': str(port + 1), 'PYTHONUNBUFFERED': '1'})
    if _SITE:
        env['PYTHONPATH'] = _SITE + os.pathsep + env.get('PYTHONPATH', '')
    saved = {k: os.environ.get(k) for k in env if k.startswith('EPICS_')}
    os.environ.update({k: v for k, v in env.items() if k.startswith('EPICS_')})
    handle = _Ioc(port, env, os.environ.get('PYSAD_EPICS_PYTHON') or sys.executable)
    try:
        handle.start()
        yield handle
    finally:
        handle.stop()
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


def V(x):
    """CaGet の戻り値 `{値, 状態, 重大度, 時刻}` の、値の部分 (gs の `CaGet[...][1]`)"""
    return x[0]


def _lines(out: str):
    return [l for l in out.split('\n') if l.strip()]


def test_caget_return_forms_match_sad(ioc):
    """CaGet は 4 要素のリスト {値, 状態, 重大度, 時刻} (gs と同じ)。値は、要素数 1 なら数値 (文字列・char・enum は文字列)、2 以上ならリスト。PV のリストはリストのリスト"""
    from pysad import epicssad
    epicssad.install()
    out, I = _run('a = CaGet["DEMO:BPM:X"]; b = CaGet["DEMO:BPM:ORBIT"]; c = CaGet["DEMO:CNT"]; d = CaGet["DEMO:NAME"];'
                  ' e = CaGet["DEMO:MODE"]; f = CaGet["DEMO:DESC"]; g = CaGet[{"DEMO:BPM:X", "DEMO:CNT"}];')
    assert out.strip() == ''
    assert V(I.get('a')) == 0.25 and V(I.get('b')) == [0.1, 0.2, 0.3, 0.4, 0.0, 0.0, 0.0, 0.0] and V(I.get('c')) == 7.0          # 配列は PV の要素数 (8) まで 0 で埋める (gs と同じ)
    assert V(I.get('d')) == 'demo' and V(I.get('e')) == 'Off'
    assert V(I.get('f'))[:13] == list('beam position') and len(V(I.get('f'))) == 40 and set(V(I.get('f'))[13:]) == {''}      # char の配列は 1 文字の文字列のリスト (gs と同じ)
    assert [V(x) for x in I.get('g')] == [0.25, 7.0]


def test_caget_has_the_same_four_element_form_as_gs(ioc):
    """サーバの gs の出力と同じ形: {値, 状態, 重大度, 時刻} の 4 要素。スカラーは `[1]` が数値、配列は `[1]` が配列全体 (Length は 4 のまま)。
    時刻は EPICS の基準時 (1990 年) からの秒。状態・重大度は、アラームなしで 0"""
    import time
    from pysad import epicssad
    epicssad.install()
    out, I = _run('s = CaGet["DEMO:BPM:X"]; a = CaGet["DEMO:BPM:ORBIT"]; t = CaGet["DEMO:NAME"]; e = CaGet["DEMO:MODE"]; '
                  'ls = Length[s]; la = Length[a]; s1 = CaGet["DEMO:BPM:X"][1]; a1 = CaGet["DEMO:BPM:ORBIT"][1]; a11 = CaGet["DEMO:BPM:ORBIT"][1][1];')
    assert out.strip() == ''
    assert I.get('ls') == 4.0 and I.get('la') == 4.0                                    # 配列でも、4 要素 (値の中に配列が入る)
    assert I.get('s1') == 0.25 and I.get('a1') == [0.1, 0.2, 0.3, 0.4, 0.0, 0.0, 0.0, 0.0] and I.get('a11') == 0.1
    now = time.time() - epicssad.EPICS_EPOCH_OFFSET
    for k in 'sate':
        x = I.get(k)
        assert len(x) == 4 and x[1] == 0.0 and x[2] == 0.0
        assert abs(x[3] - now) < 24 * 3600, (k, x[3], now)                            # EPICS の基準時からの秒 (1.16e9 ほど)


def test_list_read_equals_reading_one_by_one(ioc):
    """PV のリストを一括で読んだ結果は、1 つずつ読んだ結果と、同じ (enum は選択肢の文字列、文字列・配列・整数・short も)。一括の読みは、メタデータ (状態・重大度・時刻) も含む"""
    from pysad import epicssad
    epicssad.install()
    names = ['DEMO:BPM:X', 'DEMO:NAME', 'DEMO:MODE', 'DEMO:BPM:ORBIT', 'DEMO:CNT', 'DEMO:SHORT', 'DEMO:DESC', 'DEMO:FWAVE']
    lst = '{' + ', '.join('"%s"' % n for n in names) + '}'
    out, I = _run('many = CaGet[%s];' % lst + ''.join(' one%d = CaGet["%s"];' % (i, n) for i, n in enumerate(names)))
    assert out.strip() == ''
    many = I.get('many')
    assert len(many) == len(names)
    for i, n in enumerate(names):
        one = I.get('one%d' % i)
        assert len(many[i]) == 4 and many[i][:3] == one[:3], (n, many[i][:3], one[:3])       # 値・状態・重大度は同じ (時刻は、読んだ時刻で、少し違いうる)
    assert V(many[2]) == 'Off' and V(many[1]) == 'demo' and V(many[3]) == [0.1, 0.2, 0.3, 0.4, 0.0, 0.0, 0.0, 0.0]


def test_alarm_status_and_severity_are_in_gs_order(ioc):
    """アラームのある PV: 2 番目が状態 (alarm status)、3 番目が重大度 (alarm severity)。gs の `cagetrealfinish_` と同じ順序 (HIHI = 3、MAJOR = 2)。
    ほかの試験の PV は、アラームなしで 0 なので、入れ替わっていても気づけない"""
    import epics
    from pysad import epicssad
    epicssad.install()
    out, I = _run('a = CaGet["DEMO:ALARM:X"]; l = CaGet[{"DEMO:ALARM:X", "DEMO:BPM:X"}];')
    a = I.get('a')
    md = epics.PV('DEMO:ALARM:X', auto_monitor=False).get_with_metadata(use_monitor=False)
    assert out.strip() == '' and V(a) == 1.5
    assert (a[1], a[2]) == (3.0, 2.0) and (md['status'], md['severity']) == (3, 2)             # 状態 = HIHI (3)、重大度 = MAJOR (2)
    assert [x[1:3] for x in I.get('l')] == [[3.0, 2.0], [0.0, 0.0]]                            # リストの一括読みでも、同じ順序


def test_values_match_independent_caproto_client(ioc):
    """別の実装 (caproto の純 Python のクライアント) で読んだ値と一致する (pyepics は C のライブラリ、caproto は別の実装)"""
    from caproto.sync.client import read
    from pysad import epicssad
    epicssad.install()
    out, I = _run('x = CaGet["DEMO:BPM:X"][1]; o = CaGet["DEMO:BPM:ORBIT"][1]; n = CaGet["DEMO:CNT"][1];')
    assert out.strip() == ''
    assert I.get('x') == pytest.approx(float(read('DEMO:BPM:X', timeout=5).data[0]))
    assert I.get('o')[:4] == pytest.approx([float(v) for v in read('DEMO:BPM:ORBIT', timeout=5).data]) and I.get('o')[4:] == [0.0] * 4     # 4 要素 + 0 で埋めた分
    assert I.get('n') == float(read('DEMO:CNT', timeout=5).data[0])


def test_caput_does_not_write_by_default(ioc):
    """書き込みは既定で実行しない: 表示と記録だけで、現在の値を返す。IOC の値は変わらない"""
    import epics
    from pysad import epicssad
    epicssad.install()
    before = epics.caget('DEMO:MAG:CUR')
    out, I = _run('r = CaPut["DEMO:MAG:CUR", 99.0];')
    assert '[EPICS 書き込みなし] CaPut[DEMO:MAG:CUR, 99.0]' in out
    assert V(I.get('r')) == before
    assert epics.caget('DEMO:MAG:CUR') == before
    assert epicssad.LOG == [('DEMO:MAG:CUR', 99.0, 'skipped')]


def test_caput_writes_when_allowed_and_returns_readback(ioc):
    """write=True で書く。戻り値は書いたあとに読み直した値。電源の応答を模した読み戻しの PV も変わる"""
    import epics
    from pysad import epicssad
    epicssad.install(write=True, allow=('DEMO:MAG:',))
    out, I = _run('r = CaPut["DEMO:MAG:CUR", 12.5]; rb = CaGet["DEMO:MAG:CUR_RB"][1];')
    assert out.strip() == ''
    assert V(I.get('r')) == 12.5 and I.get('rb') == 12.5
    assert epics.caget('DEMO:MAG:CUR') == 12.5
    assert epicssad.LOG[-1] == ('DEMO:MAG:CUR', 12.5, 'written')
    out, I = _run('r = CaPut["DEMO:MAG:CUR", 10.0];')
    assert V(I.get('r')) == 10.0                          # 元に戻す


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
    assert V(I.get('r')) == [4.0, 5.0, 6.0] + [0.0] * 5 and [V(x) for x in I.get('s')] == [13.0, [7.0, 8.0] + [0.0] * 6]
    _run('CaPut["DEMO:MAG:CUR", 10.0]; CaPut["DEMO:MAG:VEC", {1, 2, 3}];')
    assert epics.caget('DEMO:MAG:CUR') == 10.0


def test_string_and_enum_write(ioc):
    """文字列の PV には文字列を、enum の PV には選択肢の文字列を書ける"""
    from pysad import epicssad
    epicssad.install(write=True, allow=('DEMO:',))
    out, I = _run('a = CaPut["DEMO:NAME", "abc"]; b = CaPut["DEMO:MODE", "On"];')
    assert out.strip() == ''
    assert V(I.get('a')) == 'abc' and V(I.get('b')) == 'On'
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
    assert V(I.get('r')) == 7.0 and [V(x) for x in I.get('q')] == [0.25, 7.0] and isinstance(I.get('h'), float)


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


def test_numeric_types_and_large_values(ioc):
    """short・float (32 ビット)・long の大きな値も、実数のリストで読める"""
    from pysad import epicssad
    epicssad.install()
    out, I = _run('a = CaGet["DEMO:SHORT"]; b = CaGet["DEMO:FLT"]; c = CaGet["DEMO:BIGINT"];')
    assert out.strip() == '' and V(I.get('a')) == 5.0 and V(I.get('b')) == 1.5 and V(I.get('c')) == 2000000000.0


@pytest.mark.parametrize('pv,n', [('DEMO:WAVE', 4000), ('DEMO:WAVE2', 20000)])
def test_large_arrays(ioc, pv, n):
    """大きな配列 (32 kB・160 kB。CA の既定の配列の上限 16 kB より大きい) も、欠けずに読める"""
    from pysad import epicssad
    epicssad.install()
    out, I = _run('w = CaGet["%s"];' % pv)
    w = V(I.get('w'))
    assert out.strip() == '' and len(w) == n
    if pv == 'DEMO:WAVE':
        assert w[1234] == pytest.approx(1.234) and w[-1] == pytest.approx(3.999)


def test_float32_array_with_nonzero_values(ioc):
    """float (32 ビット) の配列で、0 でない値 (130 点): pyepics の値と全点で一致し、32 ビットの丸めのまま (double に直した値) で届く。
    (実際の制御系で確認できた float の配列は、値が全部 0 だったので、値の中身は、この試験で確かめる)"""
    import numpy as np
    import epics
    from pysad import epicssad
    epicssad.install()
    out, I = _run('w = CaGet["DEMO:FWAVE"];')
    w = V(I.get('w'))
    raw = epics.caget('DEMO:FWAVE')
    assert out.strip() == '' and len(w) == 130 and raw.dtype == np.float32
    assert w == [float(x) for x in raw]                                                  # pyepics の値 (float32) を、そのまま double にした値
    assert sum(1 for x in w if x != 0.0) == 129 and min(w) == pytest.approx(-3.0, abs=1e-6) and max(w) == pytest.approx(9.9, abs=1e-5)


def test_every_read_is_a_fresh_read(ioc):
    """読むたびに IOC に問い合わせる (監視の値のキャッシュを使わない): 読むたびに増える PV が、1・2・3 と増える"""
    from pysad import epicssad
    epicssad.install()
    out, I = _run('a = CaGet["DEMO:TICK"][1]; b = CaGet["DEMO:TICK"][1]; c = CaGet["DEMO:TICK"][1];')
    assert [I.get('a'), I.get('b'), I.get('c')] == [I.get('a'), I.get('a') + 1, I.get('a') + 2]


def test_slow_read_times_out_with_sad_style_error(ioc):
    """読み出しが timeout より遅いと、CA::read のエラー (台本は続く)。timeout が長ければ読める"""
    from pysad import epicssad
    epicssad.install(timeout=0.5)
    with pytest.warns(UserWarning):
        out, I = _run('r = CaGet["DEMO:SLOW:RD"]; Print["after"];')
    assert '???Python::error: CaGet' in out and 'CA::read' in out and 'after' in out and str(I.get('r')) == '$Failed'
    epicssad.install(timeout=4.0)
    out, I = _run('r = CaGet["DEMO:SLOW:RD"];')
    assert V(I.get('r')) == 2.0


def test_write_timeout_is_an_error_not_silent(ioc):
    """書き込みの完了が timeout より遅いとき、pyepics は例外でなく -1 を返す。成功と取り違えず、エラーにする"""
    from pysad import epicssad
    epicssad.install(write=True, allow=('DEMO:',), timeout=4.0)
    _run('r = CaGet["DEMO:SLOW:CUR"];')                       # 先に接続しておく (遅い応答の PV のまま、書き込みの待ちだけを見る)
    epicssad.STATE['timeout'] = 0.5
    out, I = _run('r = CaPut["DEMO:SLOW:CUR", 3.0]; Print["after"];')
    assert '???Python::error: CaPut' in out and 'CA::write' in out and '時間切れ' in out and 'after' in out
    assert str(I.get('r')) == '$Failed'
    epicssad.STATE['timeout'] = 4.0
    out, I = _run('r = CaPut["DEMO:SLOW:CUR", 4.0];')
    assert V(I.get('r')) == 4.0


def test_nan_and_inf_are_refused_on_write(ioc):
    """NaN・無限大は、安全のため書かない (電源の設定などに入ると危険)。配列の中にあっても拒否"""
    import epics
    from pysad import epicssad
    epicssad.install(write=True, allow=('DEMO:MAG:',))
    before = epics.caget('DEMO:MAG:CUR')
    out, I = _run('a = CaPut["DEMO:MAG:CUR", Infinity]; b = CaPut["DEMO:MAG:VEC", {1, Infinity}]; Print["after"];')
    assert out.count('???Python::error') == 2 and 'NaN・無限大' in out and 'after' in out
    assert epics.caget('DEMO:MAG:CUR') == before
    with pytest.raises(epicssad.EpicsSadError, match='NaN'):
        epicssad.CaWrite('DEMO:MAG:CUR', float('nan'))
    assert epics.caget('DEMO:MAG:CUR') == before


def test_bad_values_give_sad_style_errors(ioc):
    """enum にない文字列・数に直せない文字列は、pyepics の素の例外でなく CA::write のエラー。長い文字列は、gs と同じく 39 文字で切って書く (エラーにしない)"""
    from pysad import epicssad
    epicssad.install(write=True, allow=('DEMO:',), timeout=10.0)          # 全試験を並列で動かして CPU が混んでも、読み戻しが時間切れにならないように
    out, I = _run('a = CaPut["DEMO:MODE", "Bogus"]; b = CaPut["DEMO:MAG:CUR", "abc"]; c = CaPut["DEMO:NAME", "%s"]; Print["after"];' % ('x' * 60))
    assert out.count('CA::write') == 2 and 'after' in out
    assert all(str(I.get(k)) == '$Failed' for k in 'ab')
    assert V(I.get('c')) == 'x' * 39                                     # 長い文字列は 39 文字で切られる (gs と同じ。EPICS の文字列は 40 バイト)


def test_write_conversions_match_gs(ioc):
    """gs と同じ変換 (K64 の gs を、同じ偽の IOC に対して動かして比べた。K64_EPICS_build_test の compare_pysad_v001): 実数は整数の PV に 0 の方へ切り捨て、
    配列の PV に実数 1 つは先頭の 1 要素、実数は文字列の PV に Python の表記 ('12.0')、char の PV に数 (1 文字の文字列で読める)。
    pysad が gs と違うのは、型の範囲の外・enum の選択肢の外・NaN・無限大・書けない PV を、書かずにエラーにすること (gs は、書かないか異常終了するか NaN を書く)"""
    import epics
    from pysad import epicssad
    epicssad.install(write=True, allow=('DEMO:',), timeout=10.0)
    out, I = _run('a = CaPut["DEMO:CNT", 12.7]; b = CaPut["DEMO:MAG:VEC", 7.5]; c = CaPut["DEMO:NAME", 12]; d = CaPut["DEMO:CHAR1", 66];'
                  ' e = CaPut["DEMO:SHORT", 70000]; f = CaPut["DEMO:MODE", 9]; g = CaPut["DEMO:MODE", 2]; h = CaPut["DEMO:SHORT", -3.9];')
    assert V(I.get('a')) == 12.0 and V(I.get('b')) == [7.5] + [0.0] * 7 and V(I.get('c')) == '12.0' and V(I.get('d')) == 'B'
    assert str(I.get('e')) == '$Failed' and str(I.get('f')) == '$Failed' and out.count('CA::write') == 2       # 範囲外は、書かずにエラー
    assert V(I.get('g')) == 'Auto' and V(I.get('h')) == -3.0
    assert epics.caget('DEMO:SHORT') == -3 and epics.caget('DEMO:MODE', as_string=True) == 'Auto'
    _run('CaPut["DEMO:CNT", 7]; CaPut["DEMO:SHORT", 5]; CaPut["DEMO:MODE", 0]; CaPut["DEMO:NAME", "demo"]; CaPut["DEMO:CHAR1", 65]; CaPut["DEMO:MAG:VEC", {1, 2, 3}];')


def test_char_array_is_a_list_of_one_character_strings(ioc):
    """char の配列は、gs と同じく 1 文字の文字列のリスト (コード 0 は空文字列、PV の要素数まで空文字列で埋める)。要素数 1 の char は 1 文字の文字列"""
    from pysad import epicssad
    epicssad.install()
    out, I = _run('a = CaGet["DEMO:CHARARR"][1]; b = CaGet["DEMO:CHAR1"][1]; la = Length[a];')
    assert out.strip() == ''
    assert I.get('a') == [chr(1), chr(2), chr(3), '', chr(5), '', '', ''] and I.get('b') == 'A' and I.get('la') == 8.0


def test_many_pvs_are_read_in_parallel(ioc):
    """運転用の台本のように数百の PV を 1 つのリストで読んでも、速い (並列の接続 + 一括の読み出し。1 つずつ読むと数十秒)"""
    from pysad import epicssad
    epicssad.install(timeout=5.0)
    names = ['DEMO:MANY:%03d' % i for i in range(300)]
    pyl = '{' + ', '.join('"%s"' % n for n in names) + '}'
    t0 = time.time()
    out, I = _run('v = CaGet[%s];' % pyl)
    dt = time.time() - t0
    v = I.get('v')
    assert out.strip() == '' and len(v) == 300 and [x[0] for x in v] == [float(i) for i in range(300)]
    assert dt < 8.0, dt                                         # 手元では 0.4 秒 (1 つずつだと 17 秒)


def test_reconnects_after_ioc_restart(ioc):
    """IOC が止まると読み書きは失敗 (台本は続く)。戻ると、つなぎ直さずに、そのまま読める"""
    from pysad import epicssad
    epicssad.install(write=True, allow=('DEMO:MAG:',), timeout=1.5)
    out, I = _run('a = CaGet["DEMO:BPM:X"][1];')
    assert I.get('a') == 0.25
    ioc.stop()
    try:
        out, I = _run('b = CaGet["DEMO:BPM:X"]; c = CaPut["DEMO:MAG:CUR", 9.0]; Print["after"];')
        assert out.count('???Python::error') == 2 and 'after' in out
        assert str(I.get('b')) == '$Failed' and str(I.get('c')) == '$Failed'
    finally:
        ioc.start()
    time.sleep(1.0)
    epicssad.STATE['timeout'] = 6.0
    out, I = _run('d = CaGet["DEMO:BPM:X"][1];')
    assert out.strip() == '' and I.get('d') == 0.25


def test_readonly_build_has_no_write_code_and_cannot_write(ioc, tmp_path, monkeypatch):
    """制御系に近い計算機に渡す読み取り専用版 (tools/build_epicssad_readonly.py): テキストに書き込み (put) の処理が無く、
    環境変数・write=True・allow のどれでも書けない (CaPut はエラー、IOC の値は変わらない)。読み出しはできる"""
    import importlib.util
    import epics
    tools = os.path.join(HERE, '..', '..', '..', 'tools', 'build_epicssad_readonly.py')
    if not os.path.exists(tools):
        pytest.skip('tools/ が無い (pip のパッケージには入らない)')
    spec = importlib.util.spec_from_file_location('build_epicssad_readonly', tools)
    bld = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bld)
    out = bld.build(out=str(tmp_path / 'epicssad.py'))
    text = open(out, encoding='utf-8').read()
    assert '.put(' not in text and 'caput(' not in text and 'put_complete' not in text      # 書き込みの処理そのものが無い
    spec = importlib.util.spec_from_file_location('pysad.epicssad_ro', out)
    ro = importlib.util.module_from_spec(spec)
    sys.modules['pysad.epicssad_ro'] = ro
    spec.loader.exec_module(ro)
    assert ro.READ_ONLY_BUILD is True
    with pytest.raises(ValueError, match='読み取り専用'):
        ro.install(write=True)
    with pytest.raises(ValueError, match='読み取り専用'):
        ro.install(write=True, allow=('DEMO:',))
    monkeypatch.setenv('PYSAD_EPICS_WRITE', '1')                 # 環境変数で許しても書けない
    ro.install()
    before = epics.caget('DEMO:MAG:CUR')
    out_, I = _run('a = CaPut["DEMO:MAG:CUR", 99.0]; b = CaWrite["DEMO:MAG:VEC", {1, 2}]; c = CaGet["DEMO:MAG:CUR"]; Print["after"];')
    assert out_.count('???Python::error') == 2 and out_.count('読み取り専用') == 2 and 'after' in out_
    assert str(I.get('a')) == '$Failed' and str(I.get('b')) == '$Failed'
    assert V(I.get('c')) == before and epics.caget('DEMO:MAG:CUR') == before        # 読み出しはできて、値は変わらない
    for call in (lambda: ro.CaWrite('DEMO:MAG:CUR', 1.0), lambda: ro.CaPut('DEMO:MAG:CUR', 1.0), lambda: ro._put(None, 'x', 1.0),
                 lambda: ro._put_value(None, 'x', 1.0)):
        with pytest.raises(Exception, match='読み取り専用'):
            call()
    assert ro._write_allowed('DEMO:MAG:CUR') is False
    assert epics.caget('DEMO:MAG:CUR') == before
    sys.modules.pop('pysad.epicssad_ro', None)


def test_packaged_readonly_module_reads_but_cannot_write(ioc, monkeypatch):
    """同梱の `pysad.epicssad_readonly` を import して使う: CaGet で読めて、環境変数を付けても CaPut はエラー、IOC の値は変わらない"""
    import epics
    from pysad import epicssad_readonly as ro
    monkeypatch.setenv('PYSAD_EPICS_WRITE', '1')
    ro.install(timeout=10.0)                                              # CPU が混んでも、時間切れにならないように
    before = epics.caget('DEMO:MAG:CUR')
    out, I = _run('a = CaGet["DEMO:MAG:CUR"]; b = CaPut["DEMO:MAG:CUR", 77.0]; c = CaGet["DEMO:BPM:ORBIT"]; Print["after"];')
    assert V(I.get('a')) == before and V(I.get('c')) == [0.1, 0.2, 0.3, 0.4, 0.0, 0.0, 0.0, 0.0]
    assert str(I.get('b')) == '$Failed' and '読み取り専用' in out and 'after' in out
    assert epics.caget('DEMO:MAG:CUR') == before


def test_install_without_pyepics_message(monkeypatch):
    """pyepics が無いと、install() は分かりやすいエラーを出す"""
    from pysad import epicssad
    monkeypatch.setitem(sys.modules, 'epics', None)
    with pytest.raises(epicssad.EpicsSadError, match='pyepics'):
        epicssad.install()
