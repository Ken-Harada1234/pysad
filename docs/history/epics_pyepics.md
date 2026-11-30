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

## 限界
本物の制御系・レコードの機能・`CaMonitor`・接続が切れるときの動作・現在の SAD のビルドとの照合は、していない。
