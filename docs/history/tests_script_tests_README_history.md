# pysad/tests/script_tests/README.md の履歴 (整理で書き換えた行の変更前の全文)


## 2026-11-29 の整理 (文書の点検で書き換えた行の変更前の全文)


### 元の節: script_tests/ (スクリプトテスト)

pysad の機能ごとの自動試験 (pytest)。198 本の試験ファイル `test_*.py`、収集 2534 件 (`PYSAD_SAD_PACKAGES` を設定し、旧式の 3 本を `--ignore` した `--collect-only` の値)。


### 元の節: 目次

16. [部品・データ・scripts/](#部品データscripts)
17. [試験の足し方](#試験の足し方)


### 元の節: 区分 2: 要素ごとの試験 (BEND・MULT・SEXT・COORD・MAP・UND・TCAV・APERT・CAVI)

合計 27 ファイル 442 件。


### 元の節: 区分 14: ツール・測定

合計 6 ファイル 70 件。

| [`test_tools_md_to_html.py`](test_tools_md_to_html.py) | 21 | md→HTML 変換ツール (tools/md_to_html.py・build_html.py。数式の KaTeX 変換を含む。描画の試験は Node.js がなければ skip) |
| [`test_packaging_cli.py`](test_packaging_cli.py) | 5 | 配布の内容: `pysad-run`・`pysad-share`、文書・例・物理ガイドを pip に入れない設定 (`setup.py` に `data_files` が無い、`MANIFEST.in` に `graft` が無い) と、clone でない (pip の) ときの `pysad-share` の URL 表示、版番号の一貫性 |


### 元の節: scripts/ (1100 ファイル)

### scripts/ (1100 ファイル)

