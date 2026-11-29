# 17. Jupyter の notebook から SAD を実行する

SAD のラティスファイルとコマンドファイルの中身を、notebook のセルにそのまま貼って実行する例です。説明と限界は [`docs/12_pysad_api.md`](../../docs/12_pysad_api.md) §11b。

| ファイル | 内容 |
|---|---|
| [`sad_in_notebook.ipynb`](sad_in_notebook.ipynb) | 6 つの使い方の例 (出力つきで保存してあります): (1) `%%sad lattice` でラティスを貼る、(2) `%%sad` でコマンドを貼って実行する、(3) `sad.value()` で結果を Python に取り出して matplotlib で描く、(4) `%%sad --continue` で前の状態の続きを流す、(5) マジックを使わずに `pysad.run()` に文字列で渡す、(6) `%sad_help` で SAD の関数・コマンドの説明を引く (名前のタブ補完・`--search`・`--full`) |
| [`sad_and_python.ipynb`](sad_and_python.ipynb) | **SAD の中で Python、Python の中で SAD** を行き来する、あらすじのある例 (出力つきで保存してあります。説明は `docs/38_sad_and_python.md`): 題材は、水平チューンを 7.0 に合わせること。A (Python の中で SAD): `%%sad`・`sad.value`・`sad.set`・`sad.run(..., cont=True)` で、結果を受け取って図にし、K1 を Python のループで振る。B (SAD の中で Python): 台本の `Do[]`・`If[]` の中から、Python の割線法 (`Secant`)・記録 (`LogStep`) を呼んで合わせ、`interp` 引数で SAD の変数を読み書きする。C: 合った K1 を、電流に直して、(偽の) 制御系に書く (dry-run)。制御系と PV の名前は偽です |
| [`notebook_convenience.ipynb`](notebook_convenience.ipynb) | 表示まわりの便利機能の例 (出力つきで保存。ボタン・滑り棒は保存した画面では動かない): `%%sad -q` (CALC の長い表を隠す)、`sad.table` (表)、`DRAW` の図をセルの下に残す、`sad.zoom` (磁石配置つきの図の、見たい区間だけの拡大・縮小。例は据え付け誤差のある 2 台の四極磁石の近傍だけの閉軌道)、`sad.explore` (滑り棒)。説明は `docs/12_pysad_api.md` §11b |
| [`python_in_sad.ipynb`](python_in_sad.ipynb) | SAD の台本の途中の 1 か所だけを Python の関数にする例 (出力つきで保存してあります。仕様は `docs/12_pysad_api.md` §11e): (1) `sad.register` で `CaGet`・`CaPut` を (偽の制御系の) Python の関数にして、`Do[]`・`If[]`・`Break[]` の中から呼ぶ、(2) `Do[]` の中から matplotlib を直接呼んで図を出す (引数の最後の `title->"..."` は Python のキーワード引数)、(3) 登録せずに `PythonEval["式"]`、(4) Python の関数が例外を出したとき (`???Python::error`・`$Failed`、台本は続く)、(5) `OpticsPlot[..., DisplayFunction->Identity]` の図を `mpl_display.render` で notebook に残す |

実在のリングの例 (ラティスを冒頭で読み込み、例のコマンドを `%%sad --continue` で順に流す): [`pf/PF_in_notebook.ipynb`](../pf/PF_in_notebook.ipynb)・[`astrid/ASTRID2_in_notebook.ipynb`](../astrid/ASTRID2_in_notebook.ipynb)・[`kek_ls/KEKLS_in_notebook.ipynb`](../kek_ls/KEKLS_in_notebook.ipynb)。

## 動かし方

```
pip install pysad-k64 ipykernel jupyterlab
```

notebook の最初のセルで `%load_ext pysad.notebook` を実行します。そのあと、セルの先頭に `%%sad lattice` (ラティス) または `%%sad` (コマンド) を書いて、中身を貼ります。

## 確認した範囲と限界

- 出力は、Windows・Python 3.12・IPython 9.19.1・ipykernel 7.4.0・nbclient 0.11.0 で、本物のカーネルを起動して notebook を実行して作りました。JupyterLab・VS Code の notebook・Colab・他の OS は未確認です。
- 例のラティスは `example/00_lattice/FODO_ring.sad` の中身 (3 GeV、24 セル、周長 105.6 m) です。(4) は QF の K1 を 0.7 から 0.75 に変えた計算で、水平チューンは 42.07 から 46.19 に変わりました。この値の物理的な意味は、この例では見ていません (使い方の例です)。
- (5) の格子は、(1) と別の簡単な FODO リング (1 セルに偏向磁石 1 台、24 セル) です。
- `--continue` で流せるのは FFS 部の文だけです。要素・LINE の定義は、新しい `%%sad` のセルに書きます。
- (6) の `%sad_help` の全文 (`--full`) は、同梱の SAD のコピーの `HelpMessages.n` から出る分だけです (SADHelp 由来の 538 項目のうち 363 項目)。タブ補完の候補の見え方 (JupyterLab の画面) は確認していません。
- `python_in_sad.ipynb` の「制御系」は、辞書で作った偽のものです。本物の EPICS・pyepics では確認していません。登録した Python の関数は、任意の Python のコードが動く (信頼できない台本で呼ばない) ことと、カーネルの再起動で消えることに注意。
- Tk の GUI は notebook では動きません。SAD の描画関数 (Plot 系) の notebook 内の表示は未確認です。
- notebook を開き直したときは、`%load_ext pysad.notebook` と、ラティスのセルを、もう一度実行してください (保存したラティスは、カーネルの中にあります)。
