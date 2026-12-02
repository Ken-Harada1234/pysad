# -*- coding: utf-8 -*-
"""test_epics_monitor.py が別のプロセスで動かす台本の実行器 (CaMonitor の試験用)。pyepics の CA の文脈と Tk の窓は、プロセスごとに 1 つなので、
他の試験 (別のポートの偽の IOC) と混ざらないよう、1 本ずつ別のプロセスで走らせる。

usage: python epics_monitor_driver.py <台本のファイル> [writer]
  writer: 1.5 秒あとに DEMO:CNT に 41 を書き、さらに 1.6 秒あとに 42 を書く (偽の IOC への書き込み。pysad の外の試験の道具)
環境変数: PYSAD_EPICS_SITE (pyepics の site-packages)、EPICS_CA_* (偽の IOC に閉じる)。出力: 台本の出力。
"""
import io
import os
import sys
import threading
import time

os.environ['PYSAD_GUI'] = '1'
os.environ.setdefault('PYSAD_QUIET', '1')
site = os.environ.get('PYSAD_EPICS_SITE')
if site and site not in sys.path:
    sys.path.append(site)

src = open(sys.argv[1], encoding='utf-8').read()

import epics                                    # noqa: E402
import pysad.epicssad_readonly as ep            # noqa: E402
from pysad.sadscript import Interp              # noqa: E402

I = Interp()
I.out = io.StringIO()
ep.install(interps=[I])


def writer():
    time.sleep(1.5)
    epics.caput('DEMO:CNT', 41)
    time.sleep(1.6)
    epics.caput('DEMO:CNT', 42)


if len(sys.argv) > 2 and sys.argv[2] == 'writer':
    threading.Thread(target=writer, daemon=True).start()
I.run(src, 'script')
sys.stdout.write(I.out.getvalue())
sys.stdout.flush()
os._exit(0)                                     # Tk と CA のスレッドが残っても、すぐに終える
