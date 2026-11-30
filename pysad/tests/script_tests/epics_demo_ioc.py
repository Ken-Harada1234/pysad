# -*- coding: utf-8 -*-
"""Fake EPICS IOC for tests (caproto). Every PV name is a fake `DEMO:` name. It listens on the loopback only.
試験用の偽の IOC (caproto)。PV の名前は偽の `DEMO:` だけ。手元 (127.0.0.1) の、専用のポートだけで待つ。

usage: python epics_demo_ioc.py [port]       (既定 5164。環境変数 EPICS_CA_SERVER_PORT と同じ値にする)
"""
from __future__ import annotations

import os
import sys

PORT = int(sys.argv[1]) if len(sys.argv) > 1 else 5164
# caproto は import のときに環境変数を読む。手元に閉じる (職場の本物の制御系と混ざらないように)。
os.environ['EPICS_CAS_INTF_ADDR_LIST'] = '127.0.0.1'
os.environ['EPICS_CAS_AUTO_BEACON_ADDR_LIST'] = 'NO'
os.environ['EPICS_CAS_BEACON_ADDR_LIST'] = '127.0.0.1'
os.environ['EPICS_CAS_SERVER_PORT'] = str(PORT)
os.environ['EPICS_CA_SERVER_PORT'] = str(PORT)

from caproto import ChannelType                                 # noqa: E402
from caproto.server import PVGroup, pvproperty, run             # noqa: E402


class DemoIOC(PVGroup):
    """スカラー (double・long)・配列・文字列・enum・書き込み禁止の PV。"""
    bpm_x = pvproperty(name='BPM:X', value=0.25, dtype=float, precision=6)                       # スカラー (double)
    orbit = pvproperty(name='BPM:ORBIT', value=[0.1, 0.2, 0.3, 0.4], dtype=float, max_length=8)  # 配列 (double)
    cur = pvproperty(name='MAG:CUR', value=10.0, dtype=float, precision=4)                       # 書ける PV (磁石電源の設定を模す)
    cur_rb = pvproperty(name='MAG:CUR_RB', value=10.0, dtype=float, read_only=True)               # 読み戻し (書き込み禁止)
    cnt = pvproperty(name='CNT', value=7, dtype=int)                                              # 整数 (long)
    label = pvproperty(name='NAME', value='demo', dtype=ChannelType.STRING)                       # 文字列 (DBF_STRING)
    desc = pvproperty(name='DESC', value='beam position', dtype=ChannelType.CHAR, max_length=40)  # char の配列 (文字列として読む)
    mode = pvproperty(name='MODE', value='Off', dtype=ChannelType.ENUM, enum_strings=['Off', 'On', 'Auto'])   # enum
    vec = pvproperty(name='MAG:VEC', value=[1.0, 2.0, 3.0], dtype=float, max_length=8)           # 書ける配列

    @cur.putter
    async def cur(self, instance, value):
        await self.cur_rb.write(value)                       # 書いたら読み戻しの値も変わる (電源の応答を模す)
        return value


if __name__ == '__main__':
    ioc = DemoIOC(prefix='DEMO:')
    run(ioc.pvdb, interfaces=['127.0.0.1'], log_pv_names=False, startup_hook=None)
