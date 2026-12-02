# -*- coding: utf-8 -*-
"""EPICS の監視 `CaMonitor` (`pysad/epicsmon.py` + SAD の `Packages/CaSad2c.n`) の試験。偽の IOC (caproto、`DEMO:` の名前だけ) に対して、
初期値・値の更新の通知 (`ValueCommand`)・接続の通知 (`ConStatCommand`)・`WaitValue`・PV のリスト・`Stop`/`Start`・クラスのメソッドの呼び出し (`CaMonitor@CheckConStat[]`) を確かめる。
K64 の gs (WSL のビルド) の同じ台本の出力と同じ形 (`K64_EPICS_build_test_20261130/gs_tests/monitor_test2.sad`)。
`After`・`TkWait` が要るので、Tk の窓が開けるときだけ走る (無ければ skip)。pyepics・caproto が無いときも skip。
pyepics の CA の文脈 (ポートは最初の接続で決まる) と Tk の窓はプロセスごとに 1 つなので、台本は 1 本ずつ別のプロセス (`epics_monitor_driver.py`) で走らせる
(同じ通しの中の `test_epics_pyepics.py` など、別のポートの偽の IOC を使う試験と混ざらないようにする)。
"""
from __future__ import annotations

import os
import socket
import subprocess
import sys
import tempfile
import time

import pytest

_SITE = os.environ.get('PYSAD_EPICS_SITE')
if _SITE and _SITE not in sys.path:
    sys.path.append(_SITE)

pytest.importorskip('epics')
pytest.importorskip('caproto')

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))


def _free_port() -> int:
    s = socket.socket()
    s.bind(('127.0.0.1', 0))
    port = s.getsockname()[1]
    s.close()
    return port


def _tk_ok() -> bool:
    for _ in range(6):                                 # Windows の Tcl は、まれに起動直後の Tk の初期化に失敗する
        try:
            import tkinter
            r = tkinter.Tk()
            r.destroy()
            return True
        except Exception:
            time.sleep(0.3)
    return False


@pytest.fixture(scope='module')
def ioc():
    port = _free_port()
    env = dict(os.environ)
    env.update({'EPICS_CA_ADDR_LIST': '127.0.0.1', 'EPICS_CA_AUTO_ADDR_LIST': 'NO', 'EPICS_CA_SERVER_PORT': str(port),
                'EPICS_CA_REPEATER_PORT': str(port + 1), 'PYTHONUNBUFFERED': '1', 'PYSAD_QUIET': '1'})
    if _SITE:
        env['PYTHONPATH'] = _SITE + os.pathsep + env.get('PYTHONPATH', '')
    py = os.environ.get('PYSAD_EPICS_PYTHON') or sys.executable
    proc = subprocess.Popen([py, os.path.join(HERE, 'epics_demo_ioc.py'), str(port)], env=env,
                            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    try:
        t0 = time.time()
        probe = "import epics,sys; sys.exit(0 if epics.caget('DEMO:CNT', timeout=1.0) is not None else 1)"
        while True:
            if proc.poll() is not None:
                pytest.skip('偽の IOC が起動しない')
            if subprocess.run([sys.executable, '-c', probe], env=env, capture_output=True).returncode == 0:
                break
            if time.time() - t0 > 30:
                pytest.skip('偽の IOC につながらない')
        yield env
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=10)
        except Exception:
            proc.kill()


def _run(env, src, writer=False, timeout=90):
    """台本を別のプロセスで走らせて、その出力の (空でない) 行を返す。Tk が開けなければ skip"""
    if not _tk_ok():
        pytest.skip('tkinter が使えない')
    with tempfile.NamedTemporaryFile('w', suffix='.sad', delete=False, encoding='utf-8') as f:
        f.write(src)
        path = f.name
    try:
        env2 = dict(env)
        env2['PYTHONPATH'] = ROOT + os.pathsep + env2.get('PYTHONPATH', '')
        cmd = [sys.executable, os.path.join(HERE, 'epics_monitor_driver.py'), path] + (['writer'] if writer else [])
        r = subprocess.run(cmd, env=env2, capture_output=True, timeout=timeout)
        out = r.stdout.decode('utf-8', errors='replace')
        assert r.returncode == 0, (r.returncode, out[-400:], r.stderr.decode('utf-8', errors='replace')[-400:])
        return [ln for ln in out.splitlines() if ln.strip()]
    finally:
        os.unlink(path)


def test_initial_value_constat_and_waitvalue(ioc):
    out = _run(ioc, '''
mon = CaMonitor["DEMO:CNT", ValueCommand:>Print["V=", mon@Value[], " S=", mon@Severity[]], ConStatCommand:>Print["C=", mon@ConStat[]]];
Print["cs0=", mon@ConStat[], " name=", mon@Name[]];
r = mon@WaitValue[10];
Print["r=", r, " v=", mon@Value[]];
''')
    assert out[0] == 'cs0=0 name=DEMO:CNT'                 # つながる前は 0 (CS$NeverConn)
    assert 'C=2' in out and out.index('C=2') < out.index([x for x in out if x.startswith('V=')][0])   # 接続が先、値はそのあと
    assert any(x.startswith('V=') and x.endswith('S=0') for x in out)
    assert out[-1].startswith('r=1 v=')


def test_updates_stop_start_and_list_monitor(ioc):
    out = _run(ioc, '''
mon = CaMonitor["DEMO:CNT", ValueCommand:>Print["MON=", mon@Value[]]];
ml = CaMonitor[{"DEMO:CNT", "DEMO:BPM:X", "DEMO:NOSUCH"}, ValueCommand:>Print["ML ", ml@PositionL[], " ", ml@NameL[], " ", ml@ValueL[]]];
mon@WaitValue[10];
After[2.0, mon@Stop[]; Print["stopped"]];
After[4.0, mon@Start[]; Print["started"]];
After[5.5, TkReturn[]];
TkWait[];
Print["end v=", mon@Value[], " ml=", ml@Value[]];
''', writer=True)
    assert 'MON=41' in out and out.index('MON=41') < out.index('stopped')       # 更新は届く
    k0, k1 = out.index('stopped'), out.index('started')
    assert 'MON=42' not in out[k0:k1]                                             # Stop のあいだの更新 (42) は mon に届かない
    assert 'MON=42' in out[k1:]                                                   # Start で再開すると、今の値が届く
    assert any(x.startswith('ML 1 DEMO:CNT') for x in out)                       # PV のリスト: 位置 (1 始まり)・名前・値 (K64 の gs は位置が 0 を返す癖。pysad は CaSad2c.n のとおり n)
    assert 'ML 1 DEMO:CNT 42' in out                                              # ml は Stop していないので、Stop のあいだも 42 が届く
    last = out[-1]
    assert last.startswith('end v=42') and 'Undefined' in last                    # つながらない PV の値は Undefined のまま


def test_class_level_method_call_checkconstat(ioc):
    out = _run(ioc, 'x = CaMonitor@CheckConStat[]; Print["x=", x];')
    assert out[-1] == 'x={}'                                                      # K64 の gs と同じ (監視の登録がなければ空)


def test_put_is_not_supported(ioc):
    out = _run(ioc, 'mon = CaMonitor["DEMO:CNT"]; mon@WaitValue[10]; mon@Put[3];')
    assert any('notimplemented' in x for x in out), out
