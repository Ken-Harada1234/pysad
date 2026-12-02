# -*- coding: utf-8 -*-
"""FFS の PUSHSEED・POPSEED・EXCGSEED・PEEKSEED (PKSEED)・DELWAVE・LTRACK (tffsa.f:696-716, 985)。参照は K64 の gs (WSL のビルド) の出力。
乱数の種のスタックは `Packages/NISTACK.n` (NISTACK$OBJ@Push[]・Pop[]・Exchange[]・Peek[n]) を呼ぶ。これまで、これらのコマンドは式として評価されて何もしなかった。
確認 (gs と同じ表示): Push で深さ 1、Pop で 0、空のスタックの Peek は `?No data in Nistack`、範囲外の Peek は `?Invalid argument for Nistack`、PKSEED に引数が無いと `?Missing parameter for PKSEED`。
限界: SADScript の SeedRandom[] の状態の保存・復元 (NISTACK.n の GetSeed・SetSeed) は、gs も pysad も種を戻さない (Pop のあとの Random[] が Push のときの続きにならない。K64 の癖のとおり)。
DELWAVE・LTRACK は未対応 (警告を出して無視)。"""
import io

SRC = '''FFS;
SeedRandom[5];
PUSHSEED;
r1 = Random[];
Print["d1 ", NISTACK$OBJ@Depth[]];
POPSEED;
Print["d2 ", NISTACK$OBJ@Depth[]];
PUSHSEED; EXCGSEED; PEEKSEED 1; POPSEED; PKSEED;
DELWAVE 1 2 3 4;
Print["after"];
Exit;
'''


def test_seed_stack_commands_match_gs():
    from pysad.ffscmd import run_sad_string
    buf = io.StringIO()
    run_sad_string(SRC, out=buf)
    lines = [l.strip() for l in buf.getvalue().splitlines() if l.strip()]
    keep = [l for l in lines if l.startswith(('d1 ', 'd2 ', '?', 'after', '[pysad]'))]
    assert keep[0] == 'd1 1' and keep[1] == 'd2 0'
    assert '?Invalid argument for Nistack' in keep
    assert '?Missing parameter for PKSEED' in keep and '?No data in Nistack' in keep
    assert any(l.startswith('[pysad] FFS command DELWAVE') for l in keep)
    assert keep[-1] == 'after'
