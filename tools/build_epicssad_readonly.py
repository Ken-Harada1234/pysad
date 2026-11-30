# -*- coding: utf-8 -*-
"""Build the read-only version of pysad/epicssad.py: the write (put) code is removed from the text, so no setting can write.
pysad/epicssad.py から、読み取り専用版を作る。書き込みの処理 (put) を、テキストから取り除くので、どんな設定でも書き込めない。
usage: py -3.12 tools/build_epicssad_readonly.py [出力のパス]      (既定: 一時フォルダの epicssad.py)
制御系に近い計算機 (サーバ) に渡すのは、この読み取り専用版。出力に `.put(` が無いことを、作るたびに確かめる。"""
from __future__ import annotations

import os
import re
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, '..', 'pysad', 'epicssad.py')
MSG = "CA::write: 読み取り専用版です (書き込みの処理を持ちません)"
HEADER = '''# *** 読み取り専用版 (tools/build_epicssad_readonly.py が pysad/epicssad.py から作った。書き込みの処理 (put) を持たない) ***
# CaPut・CaWrite は、どんな設定でもエラーになる。install(write=True) もできない。この文書の下の説明のうち、書き込みの部分は、この版には当てはまらない。
'''


def build(src: str = SRC, out: str = None) -> str:
    t = open(src, encoding='utf-8').read()
    t = t.replace('READ_ONLY_BUILD = False', 'READ_ONLY_BUILD = True', 1)
    # 1) 書き込みの処理 (_finite・_put・_put_value) を取り除き、呼ばれたらエラーにする
    i = t.index('def _finite(')
    j = t.index('def CaWrite(')
    stub = ('def _put(p, name, value):\n    raise RuntimeError(%r)\n\n\n'
            'def _put_value(p, name, val):\n    raise RuntimeError(%r)\n\n\n') % (MSG, MSG)
    t = t[:i] + stub + t[j:]
    # 2) 書き込みの許可の判定は、常に False
    i = t.index('def _write_allowed(')
    j = t.index('def _connect_all(')
    t = t[:i] + 'def _write_allowed(pv: str) -> bool:\n    return False\n\n\n' + t[j:]
    # 3) 先頭に注意書き
    k = t.index('"""', t.index('"""') + 3) + 3                 # 先頭の docstring の終わり
    t = t[:k] + '\n' + HEADER.rstrip('\n') + t[k:]
    for bad in ('.put(', 'caput(', '.caput', 'put_complete'):
        if bad in t:
            raise RuntimeError('読み取り専用版に書き込みの処理が残っています: %r' % bad)
    out = out or os.path.join(tempfile.gettempdir(), 'epicssad.py')
    with open(out, 'w', encoding='utf-8', newline='\n') as f:
        f.write(t)
    return out


if __name__ == '__main__':
    path = build(out=sys.argv[1] if len(sys.argv) > 1 else None)
    print(path)
