# SAD の EPICS の関数を pyepics で動かす: 経緯 (2026-11-30)

目的: 運転用の SAD の台本 (`CaGet[PV]`・`CaPut[PV, 値]` だけを使う) を、SAD の C・Fortran の組み込みの代わりに pyepics で動かし、別の原理 (pyepics = C の `libca`) で動作を確かめる。

## 環境
専用の仮想環境 (`venvs\epics_test312`、Python 3.12): pyepics 3.5.10 (wheel 5.33 MB)・caproto 1.3.0 (0.41 MB。純 Python の CA のクライアントとサーバ = ソフトウェア IOC)・numpy・pytest。既存の環境には入れない。
pysad は numba を要るので、通常の `py -3.12` で試験を走らせ、pyepics・caproto は環境変数 `PYSAD_EPICS_SITE` (その `site-packages`。sys.path の最後に足す) で渡す。IOC は `PYSAD_EPICS_PYTHON` の python で起こす。
ネットワークは手元に閉じる (`EPICS_CA_ADDR_LIST=127.0.0.1`・`EPICS_CA_AUTO_ADDR_LIST=NO`・空いているポート)。

## SAD 側の仕様 (古い SAD のソース `tfefun2.f` と `CaSad.n`)
- `CaRead2` は、PV の型で分ける: DBF_STRING・CHAR・ENUM は文字列 (`CaGetStringNoWait`)、それ以外は実数 (`CaGetRealNoWait`)。どちらもリストで返る (スカラーは長さ 1)。台本の `CaGet[...][1]` の理由。
- `CaWrite2` は、実数・文字列・実数のリスト (文字列のリストは未対応) を、待たずに書く。`CaWrite` は、書いたあとで `CaRead` した値を返す。`CaPut` = `CaWrite`、`CaGet` = `CaRead`、`CaClose` は何もしない。
- つながらない PV は `CA::open`・`CA::unconnected` のメッセージ。

## 見つけたこと
- pyepics の `caget` は、スカラーを `float`、配列を `ndarray`、enum を整数 (`as_string=True` で選択肢の文字列)、char の配列を `uint8` の配列で返す。SAD の形 (リスト・文字列) にそろえるために、型で分けて `as_string=True` で読む。
- 書き込み禁止の PV に書くと、pyepics は例外 (`Write access denied`)。pysad では `$Failed` と `???Python::error` になり、台本は続く。
- 試験の最初の失敗: 「書き込みなし」の表示が、解釈器の出力ではなく標準出力に出ていた → `interp` を受け取って、その出力に書く。
- 偽の IOC の最初の定義で、文字列の PV が char の配列として見えた (caproto の `dtype=str`) → `ChannelType.STRING` を明示した。

## 追加の確認 (2026-11-30、この PC の中だけ)
偽の IOC に PV を足して (short・float・大きな long・4000 点・20000 点の配列・遅い応答・読むたびに増える PV・300 個の PV)、挙動を調べた。
- 大きな配列 (160 kB) は、そのまま読めた。読むたびに IOC に問い合わせる (キャッシュなし)。IOC が止まると失敗し、戻ると、つなぎ直さずに読める。
- **書き込みの時間切れ**: pyepics の `put(wait=True, timeout=)` は、時間切れで例外でなく `-1` を返す。戻り値を見ていなかったので、成功と取り違えていた → 見て、エラーにした。
- **NaN・無限大**: pyepics は、そのまま IOC に書く → 拒否した (電源の設定などに入ると危険)。
- **例外**: enum にない文字列は `ValueError: invalid literal for int()`、IOC 停止後の読み出しは `ChannelAccessGetFailure`。素の例外では分かりにくいので、`CA::read`・`CA::write` のエラーに包んだ。
- **速度**: 300 個の PV を 1 つずつ接続して読むと 17.5 秒 (接続を 1 つずつ待っていた)。全部を作ってから待つと 0.32 秒、数値の PV を `caget_many` で読むと 0.04 秒 (1 つずつ `get` だと 5.3 秒)。1 回ごとの `get` は約 15〜17 ms (手元の Windows の `libca`。`epics.caget` も同じ)。
- Windows のファイアウォールの確認画面: pyepics (`libca`) が、UDP のソケットを全アドレス (`0.0.0.0`) の一時ポートに開くため。IOC の待ち受け (TCP・探索の UDP) は `127.0.0.1` だけ。許可しなくても、ループバックの通信は通る (試験は、`python.exe` の受信がブロックされた状態で通った)。
- Python 3.9.6 (NumPy 1.20.3、サーバと同じ版) で、23 件とも通った (pyepics・caproto は別の環境の 3.12 用の wheel をそのまま使った。サーバの pyepics の版は未確認)。

## 読み取り専用版 (2026-11-30)
制御系に近い計算機 (サーバ) に渡すものには、「書き込みは絶対に不可」の要望があった。`write=False` の既定や `allow` は、設定で守るだけで、間違えれば書ける。そこで、`tools/build_epicssad_readonly.py` が、書き込みの処理 (`_finite`・`_put`・`_put_value`) をテキストから取り除き、`CaWrite` を常にエラー、`_write_allowed` を常に False にした版を作る。出力に `.put(` が残っていないことを、作るたびに確かめる。のちに、生成した内容を `pysad/epicssad_readonly.py` として同梱し (`import pysad.epicssad_readonly as ep`)、元との一致を試験で確かめるようにした。サーバ用のノートブックも、読み込みのセルで、ファイルに `.put(` が無いことを確かめて、あれば止まる。

## 本物の制御系での確認 (2026-11-30、読み取りだけ)
読み取り専用版 (`tools/build_epicssad_readonly.py`) を、実際の EPICS の制御系に届く Linux の計算機の Jupyter (Python 3.9.6・pysad 2.6.4・pyepics 3.5.0) で、確認用のノートブック (セルを貼って実行) で試した。実在の PV (`cainfo` で型を確かめた: DBF_DOUBLE のスカラー・DBF_DOUBLE の配列 78 点・DBF_FLOAT の配列 260 点と 130 点・DBF_SHORT・DBF_STRING・DBF_ENUM)。
- 型を探すとき、`レコード名.フィールド名` (`.PREC`・`.DESC`) が使えた (フィールドも、1 つの PV として読める)。
- `CaGet` の値が `epics.caget` と一致 (配列は全点)、`CaGet[...][1]`・`Length[]`・`Do[]` の中での読み出し、存在しない PV の `CA::open` のエラーと台本の継続、`CaPut` の `CA::write` のエラーと値の不変、が、手元の偽の IOC と同じ。サーバの pyepics は 3.5.0 (手元の試験は 3.5.10) だが、差は出なかった。
- 最初の確認の弱い点: `.DESC` が空文字、float の配列が全部 0。そこで、別の記録に替えて確かめ直した: `.DESC` は中身のある文字列 (`Output current`)、`.RTYP` は `['ai']`、enum (`.SEVR`) は `['NO_ALARM']` (pyepics の `0` を、選択肢の文字列に直す)、double の配列 (78 点) は、76 点が 0 でない値 (最小 -1.81・最大 2.61) で、pyepics との全点の最大の差が 0 (別のホストの IOC)。float の配列 (260 点・130 点) は、どちらも値が全部 0 で、一致はしたが、値の中身の確認にはならなかった。
- まだ: 0 でない値の float の配列・char の配列・多数の PV の速さ。

## 限界
本物で未確認: 0 でない値の float の配列・char の配列・多数の PV の速さ・レコードの機能・`CaMonitor`・接続が切れるときの動作・現在の SAD (gs) の `CaGet` との戻り値の照合。
