- 本リポジトリ（作業メモ、解説文書、実例を含む）は、生出さんのソースをもとに、Claude Code で全自動生成したものです。
- それっぽいexampleや説明も、個人のsadフォルダと職場の情報共有wikiにまとめた計算情報のURLを教えて手順説明を作ってと指示しただけです。（正確さは保証しません。）
- 動作確認は、基本的に自分で書いた SAD スクリプトに対してしかしていません。
- うまくいかない場合は、そのまま AI に渡して、作業メモや SAD メモを読ませると、修正を続けられます。（随時修正しています。サンプルの SAD スクリプト（それも自動生成）も載せました。）
- 以下の README も AI による自動生成です。

> **注意 / Notice**: PyPI のパッケージ名は `pysad-k64` です。PyPI にある異常検知ライブラリ `pysad` (Streaming anomaly detection) とは**無関係の別物**です。import 名はどちらも `pysad` なので、**同じ Python 環境に両方をインストールしないでください** (仮想環境を分けてください)。 / The PyPI package `pysad-k64` is **unrelated** to the streaming anomaly-detection library `pysad`. Both use the import name `pysad`; do not install both into the same environment.

> **SAD のコピーを同梱 / Bundled copy of SAD files**: この pysad には、**SAD のソースからコピーした `Packages/*.n` (71 本) と KBFrame の設定・画像 (44 本)** が `pysad/sad_copy/` に同梱されています (`pysad/sad_copy/` 全体で 118 ファイル、約 1.4 MB。中身は変更していません)。KEK Accelerator Laboratory の著作物で、SAD と同じ BSD 3 条項で再配布しています。出所・コピーしたもの・しなかったものは [`pysad/sad_copy/README.md`](pysad/sad_copy/README.md)、ライセンスは `LICENSE` (末尾の節も) を参照してください。 This package bundles unmodified copies of SAD's `Packages/*.n` (71 files) and KBFrame resources (44 files) under `pysad/sad_copy/` (118 files, about 1.4 MB in total). They are the work of KEK Accelerator Laboratory and are redistributed under SAD's BSD 3-clause license; see `LICENSE` and `pysad/sad_copy/README.md` for provenance and for what was and was not copied.

# pysad — SAD (K64 版) の Python 版

加速器設計コード SAD (Strategic Accelerator Design) の K64 版 ([KatsOide/SAD](https://github.com/KatsOide/SAD)) の光学計算・エミッタンス・マッチング・粒子追跡・ダイナミックアパーチャを Python に書き直したものです。SADScript のインタプリタと FFS のコマンド層を持ち、**SAD の台本をそのまま実行できます**。SAD 本体 (`gs`) は要りません。

- **v1 系は直訳、現在の v2 系 (既定) は直訳ではありません。** v2 は K64 のバグ・物理の誤りを直し、機能を足したので、**gs と結果が変わる箇所があります** ([`docs/28_v2_vs_k64.md`](docs/28_v2_vs_k64.md))。gs と同じ結果が要るときは、環境変数 `PYSAD_COMPAT=k64` (互換モード) を指定してください。
- 基準は、SAD の数値 (印字精度 1e-10〜1e-11) を再現すること。SAD 本体はこのリポジトリに含みません (参照先は K64 のソースと CERN の SADHelp)。
- **はじめての方へ**: SAD のラティスとコマンドを Jupyter の notebook にコピペして動かす手順を、画面つきで [`GUIDE.md`](GUIDE.md) にまとめました。

> このページは要点だけです。**詳しい説明・表・一覧は [`README_detail.md`](README_detail.md)** (と、各節の末尾のリンク先) にあります。数式・図つきの HTML は <https://ken-harada1234.github.io/pysad/> (全文検索つき) で、ダウンロードなしで読めます。

## インストール (PyPI)

```
pip install pysad-k64
```

- import 名は `pysad` です (パッケージ名と違います)。版は `pysad.__version__` で確認できます。PyPI: <https://pypi.org/project/pysad-k64/>。ソースに忠実な翻訳 (v1 系) は `pip install pysad-k64==1.0.0`。
- **初回の待ち時間**: 計算の核は numba で書いてあり、最初の実行のときに機械語へ変換します (CPU を使い、約 1〜1.5 分。2 回目以降は保存した結果を読むだけ)。インストール直後に `pysad-warmup` を 1 回実行すると、先に済ませられます。
- **pip で入るもの**: 本体 `pysad/` (`import pysad`)、コマンド (`pysad-run`・`pysad-help`・`pysad-convert`・`pysad-warmup`・`pysad-share`)、同梱の SAD のコピー。
  **入らないもの**: 文書 `docs/`・例 `example/`・物理ガイド `physics_guide/`・試験・`tools/` (大きいので省いています。GitHub <https://github.com/Ken-Harada1234/pysad> と GitHub Pages で読めます。試験を動かすときは clone してください)。SAD の Fortran のソースと `gs` も含みません。
- 詳しい一覧 (入る・入らないの表、同梱の SAD のコピーの扱い) は [`README_detail.md`](README_detail.md) の「pip で入るもの・入らないもの」。

## 動作環境

- **Python 3.12** で全試験を実施しています。依存は `numpy`・`scipy`・`numba` (pip が自動で入れます)。`matplotlib` は任意 (`pip install pysad-k64[plot]`)。
- Python 3.10 以降が主な対象です。3.9 でも `pip install` できます (一応の確認で、公式の対応ではありません。古い NumPy・SciPy・Numba で、特殊関数の精度と乱数を使う追跡の最終 seed の一致だけが違いました)。3.10 は全試験が通ることを確認 (2026-11-17)、3.14 は GUI 系と D2 の試験だけ確認、3.13 は未確認。
- 確認した OS は Windows が中心です (WSL の gs との比較を含む)。Jupyter は JupyterLab 4 と Notebook 6 で確認し、VS Code・Colab・他の OS は未確認です。
- 詳細は [`README_detail.md`](README_detail.md) の「必要なもの」。

## 使い方 (最小)

SAD の `gs` に渡すのと同じ順にファイルを並べて実行します。

```
pysad-run lattice.sad script.sad > script.pysad.out        ← pip で入れた場合
py -3.12 run_sad.py lattice.sad script.sad                 ← リポジトリを clone した場合
```

Python から:

```python
from pysad.ffscmd import run_sad_string
ffs, I = run_sad_string(open('script.sad', encoding='utf-8').read(), cwd='.')
print(I.get('EMITX'), ffs.rows[-1].betx)
```

Jupyter の notebook では、SAD のファイルの中身をそのまま貼れます (書き直し不要)。

```
%load_ext pysad.notebook     ← 最初のセル
%%sad lattice                ← ラティスの中身を貼る
%%sad                        ← コマンドの中身を貼る
```

- 画面つきの手順は [`GUIDE.md`](GUIDE.md)。仕様と限界は [`docs/12_pysad_api.md`](docs/12_pysad_api.md) §11b、出力つきの notebook は [`example/17_notebook/`](example/17_notebook/README.md)。
- 下位の API (Lattice・Matcher・TrackParticles など) は [`docs/12_pysad_api.md`](docs/12_pysad_api.md)。

## できること (あらすじ)

| 項目 | 一言 | 詳しくは |
|---|---|---|
| SAD の台本の実行 | SADScript・FFS のコマンド (光学・エミッタンス・マッチング・追跡・DA・集団効果・スピンなど) | [`docs/01_overview.md`](docs/01_overview.md) |
| notebook での実行 | `%%sad` で貼って実行、表・図・滑り棒 (2.6.3 以降) | [`docs/12_pysad_api.md`](docs/12_pysad_api.md) §11b、[`GUIDE.md`](GUIDE.md) |
| 他のコードのラティスの読み書き | MAD-X・elegant・Ocelot・AT (`pysad.import_lattice`・`pysad-convert`。2.6.1 以降) | [`docs/37_lattice_io.md`](docs/37_lattice_io.md) |
| pysad ヘルプ | SAD の関数・コマンドの説明を名前で引く (`pysad-help`・`%sad_help`) | [`docs/12_pysad_api.md`](docs/12_pysad_api.md) §11c |
| SAD と Python の連携 | 台本の途中を Python に (`sad.register`)・EPICS の `CaGet`・`CaPut` (pyepics) | [`docs/38_sad_and_python.md`](docs/38_sad_and_python.md) |
| K64 にない解析機能 (pysad のみ) | 周波数マップ・局所運動量アクセプタンスと Touschek 寿命・共鳴駆動項・ADTS・数値の正規形・DRAW (matplotlib)・DXF 出力など | [`docs/24_adts_rdt_primer.md`](docs/24_adts_rdt_primer.md) (入門)・[`README_detail.md`](README_detail.md) の表 |
| v2 での K64 との違い | バグ・物理の誤りの修正と追加機能 (`PYSAD_COMPAT=k64` で K64 の動作) | [`docs/28_v2_vs_k64.md`](docs/28_v2_vs_k64.md)・[`docs/30_sad_bug_report.md`](docs/30_sad_bug_report.md) |
| K64 と main trunk の違い | 運転用の SAD (main trunk) と K64 で結果が違う所、どちらが正しいか、pysad の両モードの値 | [`docs/39_k64_vs_main_trunk.md`](docs/39_k64_vs_main_trunk.md) |

K64 にない解析機能は **pysad のみ**で、gs では走りません。

## 構成 (あらすじ)

| 場所 | 内容 |
|---|---|
| [`pysad/`](pysad/) | 本体 (約 120 モジュール。一覧は [`README_detail.md`](README_detail.md)・[`docs/01_overview.md`](docs/01_overview.md)) |
| [`docs/`](docs/) (38 本の解説文書) | 要素・機能ごとの解説、API、v2 と k64 の違い、SAD の癖、未対応・未確認の一覧 (最初は [`docs/01_overview.md`](docs/01_overview.md)) |
| [`example/`](example/README.md) | 機能・関数ごとの短い例 (台本・gs と pysad の出力・説明) と、PF・ASTRID2・KEK-LS・DDBA の例集 |
| [`physics_guide/`](physics_guide/00_overview.md) | 物理ガイド (ハミルトニアンから転送行列・追跡までの式の導出。途中式を省かない) |
| [`pysad/tests/`](pysad/tests/README.md) | 試験 (機能ごとの pytest と、SAD (K64) との照合ベンチ 50 本) |
| [`tools/`](tools/README.md) | md から HTML を作る道具など |
| [`docs/history/`](docs/history/INDEX.md) | 作業履歴 (引き継ぎメモ [`00_RESUME.md`](docs/history/00_RESUME.md) ほか) |
| [`CHANGELOG.md`](CHANGELOG.md) | 変更履歴 |

## gs との一致度・検証 (要点)

- `PYSAD_COMPAT=k64` で、gs と同じ台本の出力が SAD の印字精度 (1e-10〜1e-11) で一致することを基準にしています。回帰ベンチ 50 本 (保存した K64 の出力との照合) は FAIL 0、全試験は約 3000 件 (gs の出力との比較を含む) です。`example/` の 267 例は、○ 221・△ 45・× 1 (△・× の理由は各例の `.md`)。
- 既定の `v2` は K64 のバグを直すので、一部の結果が gs と違います。gs が落ちる・誤る箇所、一致しないもの、未対応・未確認は [`docs/31_unimplemented_and_unverified.md`](docs/31_unimplemented_and_unverified.md)。
- 動作確認は基本的に自分で書いた SAD 台本に対してです。gs は KatsOide/SAD の `master` (2026-02-18) と同じ内容のソースを WSL でビルドしたものです。
- 件数の内訳・試験の動かし方は [`README_detail.md`](README_detail.md) の「オリジナルの SAD (gs) との一致度」「検証」と [`pysad/tests/README.md`](pysad/tests/README.md)。

## ライセンス

`LICENSE` は SAD の利用条件 (Copyright (c) 1986-2016, KEK Accelerator Laboratory。https://acc-physics.kek.jp/SAD/how-to-get-sources/licensing/ と K64 版の LICENSE に同じ文面) をそのまま置いたもので、文面は BSD 3 条項ライセンスと同じ。pysad は SAD の派生物として、この著作権表示と条件をそのまま適用する。
