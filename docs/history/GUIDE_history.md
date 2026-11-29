# GUIDE.md の履歴 (整理で書き換えた行の変更前の全文)


## 2026-11-29 の整理 (文書の点検で書き換えた行の変更前の全文)


### 元の節: pysad ガイド: SAD のラティスとコマンドを notebook にコピペして動かす

最終更新: 2026-11-28 (現状のスナップショット)。

> **注意 (公開版との関係)**: `%%sad` は GitHub の `main` に入っていますが、PyPI の最新の公開版 (2.5.3) には、まだ入っていません。PyPI の版を `pip install` しただけでは `%load_ext pysad.notebook` が見つからないので、下の §1 のとおり、GitHub のソースを使ってください。次の公開のあとは、この注意は不要になります。


### 元の節: 1. 準備

必要なもの: Python 3.12、`numpy`・`numba`・`scipy` (pysad の依存)、`matplotlib` (図を描くとき)、`jupyterlab`・`ipykernel`。

GitHub のソースを使う手順 (PowerShell):

`PYTHONPATH` に、`pysad` のフォルダが入ったリポジトリのルートを指定すると、notebook のカーネルが `import pysad` できます。同じ PowerShell から JupyterLab を起動してください (環境変数がカーネルに引き継がれます)。


### 元の節: 手順 3: コマンドファイルの中身を、そのまま貼って実行する

画面の赤い枠は、pysad の起動時の案内です。標準エラー出力に、プロセスの最初の 1 回だけ出ます。エラーではありません (`PYSAD_QUIET=1` を環境変数に設定すると、出ません)。


### 元の節: 4. うまくいかないとき

| `ModuleNotFoundError: No module named 'pysad'` | カーネルの Python から `pysad` が見えません。`PYTHONPATH` を設定した PowerShell から JupyterLab を起動したか、確認してください |
| `%load_ext pysad.notebook` が見つからない | `pysad.notebook` が入っていない版です。冒頭の注意のとおり、GitHub のソースを使ってください |


### 元の節: 5. 確認した範囲と限界

- **制限**: `--continue` で流せるのは、FFS 部の文だけです。`%%sad` のセルごとに、最初から実行するので、重い計算は毎回走ります。Tk の GUI は、notebook では動きません。SAD の描画関数 (Plot 系) の notebook 内の表示は、未確認です。
- **ヘルプ**: SAD の関数・コマンドの説明は `%sad_help 名前` (手順 6)。説明の最初の行 (英語) は、SADHelp 由来の 538 項目のうち 537 項目に、pysad の状態は 258 項目 (FFS コマンド・関数・特別変数・フラグ・要素の型) にあります。全文は、538 項目のうち 363 項目を、同梱の SAD の `HelpMessages.n` から出せます (要素のキーワードなど、残りは手元の `SADHelp.html` が要ります。環境変数 `SADHELP_HTML`)。`.n` の関数と Tkinter のウィジェットには、説明はありません (署名とファイル名だけ)。Python の関数 (`pysad.run`、`sad.value` など) の説明は、Jupyter の `?` と `help()` で読めます (英語と日本語の 2 行。公開の関数・クラス・メソッド 1160 個のうち、両方があるのは 1072 個で、説明のないもの (数値計算の核や登録用の内部の関数など) が 82 個あります)。詳しくは [`docs/12_pysad_api.md`](docs/12_pysad_api.md) §11c。

