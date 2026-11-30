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

## 戻り値の形の修正 (2.7.1。サーバの gs の出力から)
サーバの gs (SAD Ver.1.0.10.5.14a5、2017 年のビルド) で、読み取りだけの台本を動かした出力と、C のソース (`CaSearch_.c` の `cagetrealfinish_`・`cagetstringfinish_`) から、`CaGet` の戻り値が **4 要素 `{値, 状態, 重大度, 時刻}`** だと分かった。値は要素数 1 なら数値・文字列、2 以上ならリスト (配列の PV では、`CaGet[PV][1]` が配列全体)。時刻は `secPastEpoch + nsec*1e-9` (EPICS の基準時 (1990 年) からの秒。UNIX 時刻との差 631152000 s)。
2.7.0 の `[値]` は、古い SAD のソース (`tfefun2.f`) が、`CaGetRealNoWait` で 4 要素のリストを作る (`itaaloc(0,4)`) 部分を、「値のリスト」と読み違えたもの。スカラーの `[1]` は偶然同じ値で、配列の `[1]` が違った。
- gs の出力で分かった違い: 存在しない PV では、gs は `CA.Client.Exception` の警告 (タイムアウト 3 回、約 3 秒) と `???CA::open`・`???CA::unconnected`・`???CA::read`・`???General::abort` を出して、その文を中断する (台本は続く)。pysad は `???Python::error ... CA::open` を出して `$Failed` を返し、文を続ける。
- 低水準の一括読み (`ca.get_with_metadata(wait=False)` と `get_complete_with_metadata`) は、enum で選択肢の番号の文字列 (`'0'`) を返し、`'Off'` にならない (選択肢の文字列を別に引くため)。enum は、一括から外して、1 つずつ読む。この不一致は、一括と 1 つずつの値の比較で見つかった。

## サーバでの 2.7.1 の確認 (2026-11-30、読み取りだけ)
サーバの `pysad_lib_v005` を 2.7.1 に更新し (退避して作り直す手順)、ノートブックで、`3.9.6 2.7.1` を確認 (ターミナルの `python3` は別の環境で numpy が無い。コマンドラインとノートブックは環境が違う)。読み取り専用版で、実在の PV 5 つ (double のスカラー・double の配列 78 点・float の配列 130 点 (全部 0)・short・文字列) に対して:
- `CaGet` が `epics.caget` と一致。状態・重大度は 0、時刻は `1164872…` (EPICS の基準時からの秒)。
- 台本の出力が、前回 gs で動かした台本の出力と同じ形: スカラー `{449.998111,0,0,1164872234.08…}`、配列は `Length[v]=4`・`Length[v[1]]=78`・`v[2]=0`、整数 `{5,0,0,時刻}`、文字列 `{"Output current",0,0,時刻}`。配列の `CaGet[PV][1]` が配列全体 (2.7.0 の誤りは直った)。
- `CaPut` は `CA::write: 読み取り専用版です` のエラーで、値は変わらない。
- つまずき: 貼り付け用の文書 (`paste_cells_v004.md`) の説明の文章や、コードを囲む ``` の行まで、コードのセルに貼って、構文エラーになった (貼るのは、囲みの中のコードだけ。アップロードが確実)。
- まだ: アラームのある PV (実際の制御系で。状態・重大度の順序は偽の IOC で確認済み)、0 でない値の float の配列、char の配列。

## CA 関連のソースの確認 (2.7.1 の前に、読み残しがないか調べた。2026-11-30)
読んだもの: `Packages/CaSad.n` (CaOpen・CaRead・CaWrite・CaGet・CaPut)、`CaSad2.n` (CaOpenMonitor)、`CaSad2c.n` (CaMonitor のクラス)、`CursorEntry.n`・`EPICSComponents1.n`・`CaBinaryIndicator.n` (画面の部品)、`CreatePVname.n`、`src/CaSearch_.c` (古い版と K64 版)、`src/CaSearch2.c` (監視の C 層)、`src/tfepicsconstatcb.f` (監視のコールバック)、`src/tfefun2.f` (CaOpen2・CaRead2・CaWrite2)。
- `CaSearch_.c` の読み出し (`cagetrealfinish_`・`cagetstringfinish_`)・`tfefun2.f` の再試行は、古い版と K64 版で、意味が同じ (K64 は 64 ビット化の書き換え)。戻り値は `{値, 状態, 重大度, 時刻}`。
- 監視 (`CaMonitor`): SAD のクラスで、`Value[]`・`Severity[]`・`TimeStamp[]` などのメンバーを、C のコールバック (`cavalue`・`cachange`) が書き換え、`ValueCommand :> …` を、画面のイベントループの中で実行する。値は、要素数 1 ならスカラー、2 以上ならリスト (`CaGet` と違い、4 要素ではない。char は数のリスト)。pysad では未実装 (呼ぶと案内)。GUI の台本では、古い版の 2 ファイルが 13 回使うだけ。
- 台本が使う CA の関数は、`CaGet`・`CaPut`・`CaMonitor` だけ (`CaOpen`・`CaRead`・`CaWrite`・`CaConStatus` などは使われていない)。
- 見つけた足りない点 2 つ: 監視の関数が、黙って未定義だった (案内を足した)。状態と重大度の順序を、アラームのある PV で試験していなかった (足した)。
- K64 の EPICS 部分は、利用者の話では、メモリリークやエラー処理に問題があるとされ、運転に使われていない。WSL の K64 (2026-10-19 のビルド) は EPICS なしで、`libca` へのリンクも、`CaOpen2` も、含まない。EPICS ありでビルドして通るかは未確認。

## 限界
本物で未確認 (alarm のある PV を含む): 0 でない値の float の配列・char の配列・多数の PV の速さ・レコードの機能・`CaMonitor`・接続が切れるときの動作。
