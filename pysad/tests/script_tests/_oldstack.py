# -*- coding: utf-8 -*-
"""試験用: 古い構成 (Python 3.9。3.9 を使っているサーバに対応するため、NumPy 1.20・SciPy 1.7・Numba 0.54 などの古い版で確認した) の印。

pysad の主な対象は Python 3.10 以降で、3.9 は「動作確認を一応した」範囲。3.9 の古いライブラリでは、次の試験が、数値の精度や浮動小数点の違いで一致しないことを確認した。
- 特殊関数 (SciPy 1.7.1 の hyp2f1・erfinv・複素引数の関数など): 1e-10〜1e-7 ずれる
- 乱数を使う追跡の最終 seed を gs と厳密に比べる試験: 損失の境界の粒子が 1 周違う
それらを 3.9 では「期待される失敗」(xfail、strict でない) にする。3.10 以降では、これまでどおり、一致を要求する。
"""
import sys

import pytest

OLD_STACK = sys.version_info < (3, 10)


def xfail_old(reason):
    """3.9 (古いライブラリ) では失敗してよい (xfail、strict でない。通ったらそのまま通る)"""
    return pytest.mark.xfail(OLD_STACK, reason='Python 3.9 の古いライブラリ: ' + reason, strict=False)
