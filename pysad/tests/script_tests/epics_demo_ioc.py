# -*- coding: utf-8 -*-
"""Fake EPICS IOC for tests (caproto). Every PV name is a fake `DEMO:` name. It listens on the loopback only.
試験用の偽の IOC (caproto)。PV の名前は偽の `DEMO:` だけ。手元 (127.0.0.1) の、専用のポートだけで待つ。

usage: python epics_demo_ioc.py [port]       (既定 5164。環境変数 EPICS_CA_SERVER_PORT と同じ値にする)
"""
from __future__ import annotations

import asyncio
import os
import sys

PORT = int(sys.argv[1]) if len(sys.argv) > 1 else 5164
# caproto は import のときに環境変数を読む。手元に閉じる (職場の本物の制御系と混ざらないように)。
os.environ['EPICS_CAS_INTF_ADDR_LIST'] = '127.0.0.1'
os.environ['EPICS_CAS_AUTO_BEACON_ADDR_LIST'] = 'NO'
os.environ['EPICS_CAS_BEACON_ADDR_LIST'] = '127.0.0.1'
os.environ['EPICS_CAS_SERVER_PORT'] = str(PORT)
os.environ['EPICS_CA_SERVER_PORT'] = str(PORT)

from caproto import AlarmSeverity, AlarmStatus, ChannelType   # noqa: E402
from caproto.server import PVGroup, pvproperty, run             # noqa: E402


class DemoIOC(PVGroup):
    """スカラー (double・long・short・float)・配列・文字列・enum・書き込み禁止・遅い応答・大きな配列の PV。"""
    bpm_x = pvproperty(name='BPM:X', value=0.25, dtype=float, precision=6)                       # スカラー (double)
    orbit = pvproperty(name='BPM:ORBIT', value=[0.1, 0.2, 0.3, 0.4], dtype=float, max_length=8)  # 配列 (double)
    cur = pvproperty(name='MAG:CUR', value=10.0, dtype=float, precision=4)                       # 書ける PV (磁石電源の設定を模す)
    cur_rb = pvproperty(name='MAG:CUR_RB', value=10.0, dtype=float, read_only=True)               # 読み戻し (書き込み禁止)
    cnt = pvproperty(name='CNT', value=7, dtype=int)                                              # 整数 (long)
    label = pvproperty(name='NAME', value='demo', dtype=ChannelType.STRING)                       # 文字列 (DBF_STRING)
    desc = pvproperty(name='DESC', value='beam position', dtype=ChannelType.CHAR, max_length=40)  # char の配列 (文字列として読む)
    chr1 = pvproperty(name='CHAR1', value=[65], dtype=ChannelType.CHAR, max_length=1)                        # char の要素数 1 (DBR_CHAR のスカラー)
    uchr = pvproperty(name='CHARARR', value=[1, 2, 3, 0, 5], dtype=ChannelType.CHAR, max_length=8)           # char の配列 (数値 + 0 を含む)
    mode = pvproperty(name='MODE', value='Off', dtype=ChannelType.ENUM, enum_strings=['Off', 'On', 'Auto'])   # enum
    vec = pvproperty(name='MAG:VEC', value=[1.0, 2.0, 3.0], dtype=float, max_length=8)           # 書ける配列
    short = pvproperty(name='SHORT', value=5, dtype=ChannelType.INT)                              # DBF_SHORT
    flt = pvproperty(name='FLT', value=1.5, dtype=ChannelType.FLOAT)                              # DBF_FLOAT (32 ビット)
    big_int = pvproperty(name='BIGINT', value=2000000000, dtype=ChannelType.LONG)                 # DBF_LONG の大きな値
    wave = pvproperty(name='WAVE', value=[0.001 * i for i in range(4000)], dtype=float, max_length=4000)        # 大きな配列 (32 kB)
    wave2 = pvproperty(name='WAVE2', value=[0.5] * 20000, dtype=float, max_length=20000)                         # さらに大きな配列 (160 kB)
    fwave = pvproperty(name='FWAVE', value=[0.1 * i - 3.0 for i in range(130)], dtype=ChannelType.FLOAT, max_length=130)   # float (32 ビット) の配列。0 でない値 (130 点)
    alarmed = pvproperty(name='ALARM:X', value=1.5, dtype=float, alarm_group='alarmed')                                  # アラームのある PV (HIHI・MAJOR)。状態と重大度の順序の確認用
    slow_cur = pvproperty(name='SLOW:CUR', value=1.0, dtype=float)                                # 書き込みの応答が遅い PV (1.5 秒)
    slow_rd = pvproperty(name='SLOW:RD', value=2.0, dtype=float, read_only=True)                  # 読み出しの応答が遅い PV (1.5 秒)
    tick = pvproperty(name='TICK', value=0, dtype=int, read_only=True)                            # 読むたびに増える (キャッシュされていないことの確認)

    @alarmed.startup
    async def alarmed(self, instance, async_lib):
        await instance.write(1.5, status=AlarmStatus.HIHI, severity=AlarmSeverity.MAJOR_ALARM)

    @cur.putter
    async def cur(self, instance, value):
        await self.cur_rb.write(value)                       # 書いたら読み戻しの値も変わる (電源の応答を模す)
        return value

    @slow_cur.putter
    async def slow_cur(self, instance, value):
        await asyncio.sleep(1.5)
        return value

    @slow_rd.getter
    async def slow_rd(self, instance):
        await asyncio.sleep(1.5)
        return instance.value

    @tick.getter
    async def tick(self, instance):
        self._n = getattr(self, '_n', 0) + 1
        return self._n


def make_many(n: int = 300):
    """多数の PV (`DEMO:MANY:000` ...): 運転用の台本は数百の PV を読むので、その速度の試験用"""
    attrs = {'p%03d' % i: pvproperty(name='MANY:%03d' % i, value=float(i)) for i in range(n)}
    return type('Many', (PVGroup,), attrs)


if __name__ == '__main__':
    ioc = DemoIOC(prefix='DEMO:')
    many = make_many(300)(prefix='DEMO:')
    pvdb = dict(ioc.pvdb)
    pvdb.update(many.pvdb)
    run(pvdb, interfaces=['127.0.0.1'], log_pv_names=False, startup_hook=None)
