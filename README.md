- 本リポジトリ（作業メモ、解説文書、実例を含む）は、生出さんのソースをもとに、Claude Code で全自動生成したものです。
- それっぽいexampleや説明も、個人のsadフォルダと職場の情報共有wikiにまとめた計算情報のURLを教えて手順説明を作ってと指示しただけです。（正確さは保証しません。）
- 動作確認は、基本的に自分で書いた SAD スクリプトに対してしかしていません。
- うまくいかない場合は、そのまま AI に渡して、作業メモや SAD メモを読ませると、修正を続けられます。（随時修正しています。サンプルの SAD スクリプト（それも自動生成）も載せました。）
- 以下の README も AI による自動生成です。

> **注意 / Notice**: PyPI のパッケージ名は `pysad-k64` です。PyPI にある異常検知ライブラリ `pysad` (Streaming anomaly detection) とは**無関係の別物**です。import 名はどちらも `pysad` なので、**同じ Python 環境に両方をインストールしないでください** (仮想環境を分けてください)。 / The PyPI package `pysad-k64` is **unrelated** to the streaming anomaly-detection library `pysad`. Both use the import name `pysad`; do not install both into the same environment.

> **SAD のコピーを同梱 / Bundled copy of SAD files**: この pysad には、**SAD のソースからコピーした `Packages/*.n` (71 本) と KBFrame の設定・画像 (44 本)** が `pysad/sad_copy/` に同梱されています (`pysad/sad_copy/` 全体で 118 ファイル、約 1.4 MB。中身は変更していません)。KEK Accelerator Laboratory の著作物で、SAD と同じ BSD 3 条項で再配布しています。出所・コピーしたもの・しなかったものは [`pysad/sad_copy/README.md`](pysad/sad_copy/README.md)、ライセンスは `LICENSE` (末尾の節も) を参照してください。 This package bundles unmodified copies of SAD's `Packages/*.n` (71 files) and KBFrame resources (44 files) under `pysad/sad_copy/` (118 files, about 1.4 MB in total). They are the work of KEK Accelerator Laboratory and are redistributed under SAD's BSD 3-clause license; see `LICENSE` and `pysad/sad_copy/README.md` for provenance and for what was and was not copied.

# pysad — SAD (K64 版) の Python 直訳

**はじめての方へ**: SAD のラティスとコマンドを Jupyter の notebook にコピペして動かす手順を、画面つきで [`GUIDE.md`](GUIDE.md) にまとめました。

> **直訳と v2 の違い (注釈)**: 以下の「直訳」は、K64 に忠実な翻訳 (v1 系) の方針です。**現在の pysad (v2 系) は直訳ではありません。** v2 は K64 を出発点に、K64 のバグの修正、物理の誤りの修正、機能の追加を行ったもので、**gs (K64) と結果が変わる箇所があります** ([`docs/28_v2_vs_k64.md`](docs/28_v2_vs_k64.md))。gs と同じ結果が要るときは、環境変数 `PYSAD_COMPAT=k64` (互換モード。K64 と同じ動作) を指定してください。なお、v2 でも、K64 の式・分割数・反復順序を写したコードの大部分は、そのままです。

加速器設計コード SAD (Strategic Accelerator Design) の K64 版 ([KatsOide/SAD](https://github.com/KatsOide/SAD)) の
光学計算・エミッタンス・マッチング・粒子追跡・ダイナミックアパーチャを Python に書き直したもの (v1 系は直訳。現在の v2 系は、K64 のバグを直した動作が既定)。
SAD の Fortran の式・分割数・反復順序・乱数の引き方を写し、SAD の数値 (印字精度 1e-10〜1e-11) を再現することを基準にしている。
SADScript のインタプリタと FFS のコマンド層を持ち、SAD のスクリプトをそのまま実行できる。

- 文書は [`docs/`](docs/) ([`docs/01_overview.md`](docs/01_overview.md) から。作業メモは [`docs/history/00_RESUME.md`](docs/history/00_RESUME.md) と `docs/history/work_*.md`)。
- SAD の仕様と癖の一覧は [`docs/29_sad_quirks.md`](docs/29_sad_quirks.md)、SADHelp との対応は [`docs/35_pysad_vs_sadhelp.md`](docs/35_pysad_vs_sadhelp.md)。
- 要素・機能別の文書は [`docs/13_wake.md`](docs/13_wake.md) (WAKE)、`14_beambeam.md`、`15_csr.md`、`16_spin_pol.md`、`17_sol.md`、`18_radlight.md`、`19_other_elements.md` (COORD・TCAVI・UND・MULT・MAP)、`20_tcltk_gui.md`、`21_graphics.md`、`22_lattice_dxf.md`。DELCOR・FFS の小コマンドは `04_ffs_small_commands.md`、特殊関数・Fit・GaussianCoulomb・BBBrem・SAD パッケージは `06_sadscript_library.md`。
- 現状: 試験・回帰の件数は下の「オリジナルの SAD (gs) との一致度」の節。gs と合わない箇所・未対応は [`docs/history/work_unimpl.md`](docs/history/work_unimpl.md) と [`docs/history/00_RESUME.md`](docs/history/00_RESUME.md) §6 (例: SOL 領域内の四極 + RAD (gs の疑い)、最初の `Window[]` の親 (gs は Toplevel)、`Polarization` の追跡との比 (4.2 GeV・12 MV の 1 点)、偏向磁石の本体の B∥ (B136)、B108 の残る 2.7%)。未対応・未確認・要判断の最新の一覧は [`docs/31_unimplemented_and_unverified.md`](docs/31_unimplemented_and_unverified.md)。解析機能 (周波数マップ・局所運動量アクセプタンス・Touschek の Piwinski 型の式・共鳴駆動項・ADTS・数値の正規形。K64 にない追加) の解説は [`docs/26_frequency_map_lma.md`](docs/26_frequency_map_lma.md)・[`docs/25_resonance_terms_adts.md`](docs/25_resonance_terms_adts.md) (入門は [`docs/24_adts_rdt_primer.md`](docs/24_adts_rdt_primer.md))。
- **互換モード**: 既定は `v2` (K64 のバグを直した動作)。gs (K64) と同じ結果が要るときは環境変数 `PYSAD_COMPAT=k64` (または `pysad.compat.set_mode('k64')`)。既存の試験と回帰は gs との比較なので k64 モードで走る。v2 と k64 の違いの一覧は [`docs/28_v2_vs_k64.md`](docs/28_v2_vs_k64.md)、K64 側のバグは [`docs/30_sad_bug_report.md`](docs/30_sad_bug_report.md)、変更履歴は [`CHANGELOG.md`](CHANGELOG.md)。
- SAD 本体はこのリポジトリに含まない。参照先は K64 版のソース (`src/*.f`, `Packages/*.n`) と CERN の SADHelp。

## インストール (PyPI)

```
pip install pysad-k64
```

**初回の待ち時間**: 計算の核は numba で書いてあり、最初の実行のときに機械語へ変換する (CPU を使い、全体で約 1〜1.5 分。2 回目以降は保存した結果を読むだけ)。インストールの直後に `pysad-warmup` を 1 回実行すると、小さなラティスで全種類の計算を走らせて先に変換を済ませる (`--check` で有効か確認、`--clear` で消す)。

### pip で入るもの・入らないもの

| | 内容 | pip |
|---|---|---|
| パッケージ本体 | `pysad/` (`import pysad`。約 120 モジュール) | **入る** |
| コマンド | `pysad-run lattice_file [script_file ...]` (SAD の台本の実行。リポジトリの `run_sad.py` と同じ)、`pysad-share` (文書・例・物理ガイドの場所の表示。pip では入っていないので、GitHub と GitHub Pages の URL を表示する)、`pysad-warmup` (numba のカーネルの事前コンパイル)、`pysad-help` (SAD の関数・コマンドの説明を引く)、`pysad-convert` (他のコードのラティスの変換。docs/37)。`python -m pysad <help|run|share|warmup|convert>` でも同じ | **入る** |
| 文書・例・物理ガイド | `docs/` (38 本の解説文書)、`example/` (機能別の台本・出力・図。約 2500 ファイル)、`physics_guide/` (ハミルトニアンから運動方程式、各要素の写像、K64 の Fortran、pysad までの導出。00〜18 章と付録 C) | **省かれる** (大きい (展開後 約 170 MB) ので、pip には入れない。GitHub (<https://github.com/Ken-Harada1234/pysad>) と GitHub Pages (<https://ken-harada1234.github.io/pysad/>) で読める。起動時の案内と `pysad-share` が URL を表示する。数式を描画した HTML は GitHub Pages で読める) |
| `run_sad.py` | リポジトリの直下の台本の実行 script | **省かれる** (pip では `pysad-run` を使う) |
| 依存ライブラリ | `numpy`・`scipy`・`numba` (自動)。`matplotlib` は `pip install pysad-k64[plot]` のときだけ | 自動 / 任意 |
| 試験 | `pysad/tests/` (`script_tests/` の pytest 約 2500 件、`regression_tests/` の SAD との照合ベンチ 50 本) | **省かれる** (GitHub にだけある) |
| 道具 | `tools/` (md から HTML を作る `build_html.py`・図を作るスクリプト) | **省かれる** |
| 変更履歴・ライセンス | `CHANGELOG.md` (GitHub にある)。`LICENSE` は配布物のメタデータに入る | CHANGELOG は省かれる |
| 作業用のファイル | `example/_deletable/` (削除してよい作業ファイル)・`local/`・ビルドの中間物 | **省かれる** |
| SAD の `Packages/*.n` と `KBFrame` | KEK の SAD のソースからコピーした SADScript の補助スクリプト (CorrectOrbit・Steer・Monitor・MakeBump・OptimizeOptics・Couple・Tkinter.n・KBFrame.n など。`Packages` 71 本、`KBFrame` 44 本)。`pysad/sad_copy/` (118 ファイル、約 1.4 MB: `Packages` 71・`KBFrame` 44・`LICENSE`・`README.md`・`MANIFEST.sha256`)。SAD の `LICENSE` (BSD 3 条項、KEK Accelerator Laboratory) つき | **入る** (SAD からのコピー。中身は変えていない。出所・省いたものは [`pysad/sad_copy/README.md`](pysad/sad_copy/README.md)。環境変数なしで使える) |
| SAD の Fortran のソース (`src/*.f`)・実行ファイル `gs` | K64 版のソースと実行ファイル | **含まれない** (別に入手。pysad は `gs` なしで動く。gs との比較の試験は、保存した gs の出力と比べる) |

全体で約 5 MB です (展開後。ダウンロードは約 2 MB。うち、同梱の SAD のコピーが約 1.2 MB)。例・文書・物理ガイド・試験・`tools/` を使うとき、試験と回帰を動かすとき、HTML を作り直すとき、変更履歴を見るときは、リポジトリを clone してください (clone すると、`docs/`・`example/`・`physics_guide/` が、リポジトリの直下にあります)。

**同梱の SAD のコピー** (`pysad/sad_copy/`): `CorrectOrbit`・`Steer`・`Monitor`・`MakeBump` などの SADScript のパッケージは、環境変数なしで、このコピーの `Packages/*.n` が最初に使われたときに読まれます。コピーは SAD (KEK Accelerator Laboratory、K64 版のソース配布) のファイルをそのまま (バイト単位で同じに) 置いたもので、pysad が書いたものではありません。ライセンスは SAD の `LICENSE` (BSD 3 条項) で、`pysad/sad_copy/LICENSE` にあります。出所・コピーした日・コピーしていないもの (`init.local.n`、バックアップ、`*.py`、`CVS`、Fortran のソース、`gs`) は [`pysad/sad_copy/README.md`](pysad/sad_copy/README.md) に書いてあります。別の SAD の `Packages` を使うときは、環境変数 `PYSAD_SAD_PACKAGES` にそのフォルダを指定します (指定があれば最優先)。Tcl/Tk の GUI (Plot などを画面に描く) は、画面を勝手に開かないよう、`PYSAD_GUI=1` か `PYSAD_SAD_PACKAGES` があるときだけ有効になります (`PYSAD_GUI=1` なら環境変数なしで同梱のコピーを使う)。**未確認・限界**: 同梱の SAD のコピー (`pysad/sad_copy`) を元の SAD と比べたのは、3 つの例 (`fn_CorrectOrbit_Monitor_Steer`・`fn_CorrectLocal`・`fn_CSROYMatrix`) の出力の一致だけ。SAD の最新版との差は確認していない。GUI の接点を同梱のコピーだけ (環境変数なし、`PYSAD_GUI=1`) で動かした確認は、1 つの試験 (Tk のバージョンとフォント系の取得) だけ。

PyPI: <https://pypi.org/project/pysad-k64/>。import 名は `pysad` です (パッケージ名と違います)。K64 のバグの修正と機能の追加を含み、互換モード `PYSAD_COMPAT=k64` で K64 と同じ動作をします (直訳ではありません)。インストールした版は `pysad.__version__` で確認できます。ソースに忠実な翻訳 (v1 系) は `pip install pysad-k64==1.0.0` で入ります。

図入りの HTML (数式・コードの色分けつき) は、ダウンロードなしでブラウザから読めます: <https://ken-harada1234.github.io/pysad/> (入口)。全文検索は <https://ken-harada1234.github.io/pysad/search.html>。公開の設定は [`tools/README.md`](tools/README.md) の「GitHub Pages で公開する」。

## 必要なもの

Python 3.12 と numpy, scipy, numba, pytest (`py -3.12 -m pip install numpy scipy numba pytest`)。
Python 3.10 以降が主な対象です。**3.9 でも `pip install` できます** (動作確認を一応した範囲です。公式の対応ではありません)。3.9 を使っているサーバに対応するため、3.9 では、古い NumPy 1.20.3・SciPy 1.7.1・Numba 0.54.0 で、全試験 (223 ファイル) を動かし、SciPy 1.7.1 の特殊関数の精度 (1e-10〜1e-7) と、乱数を使う追跡の最終 seed の一致だけが、3.10 以降と違いました。IPython 7.x では `%%sad` のセルの中のタブ補完が使えません。

確認した Python の版: **3.12** は全試験を実施 (件数は「オリジナルの SAD (gs) との一致度」の節)。**3.10** は全試験が通ることを確認 (937 通過・4 skip、2026-11-17 の試験。現在の全試験は未実施)。**3.14** は GUI 系と D2 の試験 (計 115 件) が通ることを確認 (3.14 に同梱の Tcl/Tk は 9.0。全試験は未実施。詳細は [`docs/31_unimplemented_and_unverified.md`](docs/31_unimplemented_and_unverified.md) §3)。3.13 は未確認。

## 使い方

SAD の `gs` に渡すのと同じ順にファイルを並べる (複数ファイルは連結される。`Get[]` は最後のファイルのフォルダ基準)。

```
py -3.12 run_sad.py lattice.sad script.sad > script.pysad.out
py -3.12 run_sad.py lattice_and_script.sad              # ラティスとコマンドを 1 ファイルにしてあれば 1 つ
```

Python から:

```python
from pysad.ffscmd import run_sad_string
ffs, I = run_sad_string(open('script.sad', encoding='utf-8').read(), cwd='.')
print(I.get('EMITX'), ffs.rows[-1].betx)
ffs.run_text('fit NX 47.3; free QF* K1; go;')
```

下位の API (Lattice, Matcher, emittance6d, TrackParticles など) は [`docs/12_pysad_api.md`](docs/12_pysad_api.md)。

### Jupyter の notebook (ipynb) で、ファイルを丸ごとコピペして実行する

SAD のラティスファイルとコマンドファイルの中身を、notebook のセルに**そのまま貼って**実行できます (引用符・バックスラッシュ・`!` のコメントを書き直す必要はありません)。画面つきの手順は [`GUIDE.md`](GUIDE.md)。

```
%load_ext pysad.notebook          ← 最初のセル (1 回だけ)
```
```
%%sad lattice                     ← 1 行目にこれを書き、2 行目以降にラティスファイルの中身を全部貼る
(ラティスファイルの中身)
```
```
%%sad                             ← 1 行目にこれを書き、2 行目以降にコマンドファイルの中身を全部貼る
FFS;
USE RING; CELL; CALC;
...
```

| こうしたい | こう書く |
|---|---|
| ラティスとコマンドが 1 つのファイル | ファイル全体を 1 つの `%%sad` セルに貼る |
| 前の状態のまま、FFS の文を足す | `%%sad --continue` のセル |
| 結果を Python で使う | `sad.value('Twiss["NX","$$$"]')` (数は `float`、並びは `list`) |
| マジックを使わずに Python の文字列で渡す | `pysad.run(r'''...''')` |

- 確認した環境は Windows・Python 3.12・JupyterLab 4.6.6 (ipykernel 7.4.0・ipywidgets 8.1.9) と、Python 3.9.6・Notebook 6.4.3 (ipywidgets 7.6.3。3.9 を使っているサーバと同じ構成の手元の環境)。VS Code の notebook・Colab・他の OS、実際のサーバの画面は未確認です。
- `%%sad` は、PyPI の公開版 (`pip install pysad-k64`) では 2.6.0 から入っています (2.5.3 以前には入っていません)。
- 表示まわりの便利機能 (**2.6.3 以降**): `%%sad -q` (CALC の長い表を隠す)、`sad.table([...])` (光学関数を表に)、`DRAW` の図はセルの下に残る、`sad.zoom('DX DY', region=('QFX', 'QD.4'))` (磁石配置つきの図の、見たい区間だけを拡大・縮小。ipywidgets が要る)、`sad.explore` (滑り棒で変数を動かす)。例は `example/17_notebook/notebook_convenience.ipynb`。
- 仕様と限界は [`docs/12_pysad_api.md`](docs/12_pysad_api.md) §11b、出力つきの notebook は [`example/17_notebook/`](example/17_notebook/README.md)。
- `%%sad` のセルの中では、SAD の名前 (`Twi` → `Twiss`) がタブ補完できます (IPython 8.6 以降。それより前では `%sad_help ` の後だけ)。説明は `%sad_help Twiss` (下の「pysad ヘルプ」)。

### 他のコードのラティスを読み書きする (MAD-X・elegant・Ocelot・AT)

他のコードのラティスを pysad に読み込み、pysad のラティスを他のコードの形式で書き出します。同じラティスの光学を他のコードで計算して比べる (互換チェック) ために使います (2.6.1 以降)。

```python
import pysad
lat = pysad.import_lattice('ring.madx', line='ring')     # pysad の Lattice
lat.export('ring.lte', momentum_eV=3e9)                  # 他の形式で書く
```
```
pysad-convert ring.sad ring.madx --momentum 3e9          ← コマンド (台本の関数は ImportLattice[]・ExportLattice[])
```

- 対応する要素は、ドリフト・四極・偏向磁石・六極・八極・薄い多極 (MULT)・RF 空洞・マーカー・モニター。それ以外 (キッカー・ソレノイドなど) はドリフトかマーカーにして警告します。K1 の定義 (B160) と単位の変換に注意が要ります。
- 仕様・規約・限界は [`docs/37_lattice_io.md`](docs/37_lattice_io.md)。

### pysad ヘルプ (SAD の関数・コマンドの説明)

SAD の FFS コマンド・関数・特別変数・フラグ・要素と、同梱の SAD の `.n` の関数・Tkinter のウィジェットを、名前で引けます (オリジナルの SAD の `Help` に当たります)。

```
pysad-help Twiss                       ← コマンド (python -m pysad help Twiss でも)
pysad-help --search tune               ← キーワードで探す
pysad-help CAL --full                  ← 全文も出す (同梱の SAD の HelpMessages.n から)
%sad_help Twiss                        ← notebook (sad.help('Twiss') でも。名前はタブ補完できます)
pysad.sad_help('Twiss')                ← Python
```

- 表示するもの: SADHelp の説明の最初の行 (英語)、pysad の状態と注記 (日本語)、SAD 側の定義場所、詳しい文書の場所。`.n` の関数は署名と定義されているファイル。
- 全文は、同梱の SAD のコピーの `HelpMessages.n` から出せるものと出せないものがあります (SADHelp 由来の 538 項目のうち 363 項目)。出せないものは、手元の `SADHelp.html` (環境変数 `SADHELP_HTML`) があれば出ます。
- Python の関数・クラスの説明は、Python の `help()`・Jupyter の `?` で読めます (英語と日本語)。
- 仕様と限界は [`docs/12_pysad_api.md`](docs/12_pysad_api.md) §11c。

### SAD の台本の途中を Python にする (EPICS・matplotlib など。2.6.3 以降)

SAD の台本の `名前[引数]` の 1 か所だけを、Python の関数にできます。`Do[]`・`If[]` の中でも、SAD の構造はそのままです (式の単位で呼ぶため)。

```python
import epics
sad.register('CaGet', lambda pv: epics.caget(pv))     # 台本の CaGet[...] が、この Python の関数になる
```
```
%%sad --continue
Do[ v = CaGet["DEMO:BPM:X"][1]; If[v > 0.5, Break[], Null], {i, 1, 10}];
```

- Python の関数の中で matplotlib を呼べば、図はそのセルの出力に出ます (X サーバは要りません)。`PythonEval["式"]` は、登録せずに Python の式を評価します。
- 例外は `???Python::error` を出して `$Failed` を返し、台本は続きます。値の変換・名前の規則・限界は [`docs/12_pysad_api.md`](docs/12_pysad_api.md) §11e。**本物の EPICS では確認していません** (偽の関数での試験だけ)。


## オリジナルの SAD にない機能 (pysad で追加)

pysad は直訳に加えて、**オリジナルの SAD (K64) にない解析機能**を持ちます。入門は [`docs/24_adts_rdt_primer.md`](docs/24_adts_rdt_primer.md)、台本ごとの数値のまとめは [`ADTS_summary.md`](example/14_nonlinear_dynamics/adts_rdt/ADTS_summary.md)・[`FMAP_summary.md`](example/14_nonlinear_dynamics/frequency_map/FMAP_summary.md)、例の索引は [`example/14_nonlinear_dynamics/README.md`](example/14_nonlinear_dynamics/README.md)・[`example/15_lma_touschek/README.md`](example/15_lma_touschek/README.md) です。

| 機能 | 何を求めるか | 使い方 (SAD の台本 / Python) | 解説・例 |
|---|---|---|---|
| 周波数マップ | 初期条件の格子ごとのチューンの拡散 D の地図と共鳴線 | `FrequencyMap[]` / `pysad.freqmap` (NAFF ベース) | [docs/26](docs/26_frequency_map_lma.md)、[FMAP_summary](example/14_nonlinear_dynamics/frequency_map/FMAP_summary.md) |
| 局所運動量アクセプタンス (LMA) と Touschek 寿命 | 位置ごとの δ+(s)・δ−(s) (RF バケットとアパーチャを区別。`check_every` の既定は 1) と、それを使った Touschek 寿命 | `MomentumAcceptance[]`・`TouschekLifetimeLMA[]` / `pysad.lma`・`pysad.lmabucket` | [docs/26](docs/26_frequency_map_lma.md)、[L2](example/15_lma_touschek/lma/lma_reliability.md)、[T1](example/15_lma_touschek/touschek_elegant/elegant_comparison.md) |
| Touschek 寿命の独立な式 (Piwinski 型) | 結合・丸いビームまで正しい損失率。K64 の式との差は結合 1% で +0.1〜+6%、丸いビームで ±20% (B162)。v2 の `TouschekLifetime[INF, INF, nz]`・`TouschekLifetimeLMA[]` の既定 (`Formula->"K64"` で K64 の表) | `touschek.touschek_piwinski` | [docs/26 §4.4](docs/26_frequency_map_lma.md)、[T2](example/15_lma_touschek/touschek_elegant/touschek_formula.md) |
| 共鳴駆動項 (RDT) | 6 極 (1 次・2 次の 4 次の h_jklm)・8 極・偏向磁石の項。厚いレンズと薄レンズの両方 | `ResonanceDrivingTerms[]` / `pysad.resdrive`・`pysad.rdt2nd` | [docs/25](docs/25_resonance_terms_adts.md)、[ADTS_summary](example/14_nonlinear_dynamics/adts_rdt/ADTS_summary.md) |
| 振幅依存チューンシフト (ADTS) | 6 極の 2 次・8 極・運動学・フリンジ・偏向磁石の項の ADTS (既定は物理的な項だけ。精密版は `fourth='r6'`・`optics='tracked'`) | `AmplitudeTuneShift[]` / `pysad.resdrive.adts` | [docs/25](docs/25_resonance_terms_adts.md)、[ADTS_summary](example/14_nonlinear_dynamics/adts_rdt/ADTS_summary.md) |
| クロマティシティの項 | 自然クロマティシティ、6 極と偏向磁石の寄与 | `ChromaticityTerms[]` / `pysad.resdrive` | [docs/25](docs/25_resonance_terms_adts.md) |
| 数値の正規形 | 追跡の 1 周の写像から ADTS を取り出す | `pysad.nform` | [docs/25 §10](docs/25_resonance_terms_adts.md) |
| 振幅・δ に依る ν のべき級数 (J²・δ 依存・交差項) | ν(Jx, Jy, δ) を J・δ のべき級数 Σ c_abp Jx^a Jy^b δ^p として (J¹ = ADTS、J²、ξ の高次、振幅と δ の交差項)。模型の 1 周の写像を TPSA で作り Birkhoff の正規形で求める。線形 + 6 極・8 極に、オプションで偏向磁石の曲率の項・運動学的な項・端部のフリンジ (FODO・ASTRID2・大きなリング A で追跡と 1e-6 前後。入れていない効果は docs/25 §13.3) | `NormalFormTune[]` / `pysad.ampnf` | [docs/25 §13](docs/25_resonance_terms_adts.md)、[example/14_nonlinear_dynamics/normal_form/](example/14_nonlinear_dynamics/README.md) |
| ν(J) の J の次数・5・6 次の駆動項・1 本の共鳴の島 | `ampnf` の J² (D ≥ 5)・J³ (D ≥ 7) を J の次数ごとに追跡と比較 (`nu(jorder=)`・`d2nu`)。純粋な 3〜6 次の共鳴の駆動項の表 (`drive_table`)。1 本の共鳴を残した正規形から固定点の作用と島の半幅 (`island_theory`。6 次で追跡と 0.04〜1.5%・島の端 0.3〜1.3%、5 次以下は島が広く外れる。対称性で禁止された共鳴にも有限の幅を返す)。K0≠0 の磁石の非線形の切り替え `k0_nonlinear` | `pysad.ampnf_ext`・`pysad.ampnf` | [docs/25 §15](docs/25_resonance_terms_adts.md)、[example/14_nonlinear_dynamics/normal_form/](example/14_nonlinear_dynamics/README.md) |
| Touschek のバンチ内の δ の分布 (オプション) | 散乱される粒子の δ の分布 (対の重心の δ_c と相対運動量の縦成分 q_s) を入れた損失率。既定は入れない (K64・elegant・Piwinski と同じ δ=0 の基準)。ASTRID2 で受容が σδ の 9 倍のとき損失率が +4%。対のモンテカルロと 0.3% 以内 | `TouschekLifetimeLMA[BunchDelta->True, BunchQs->True]` / `pysad.touschek_bunch` | [docs/26 §4.4](docs/26_frequency_map_lma.md)、[example/14_nonlinear_dynamics/normal_form/](example/14_nonlinear_dynamics/README.md) |
| `DynamicApertureSurvey` の `ExpandElementValues`・`ReferenceOrbit` | `ExpandElementValues->False` で成分ごとの値 (補正磁石の K0・位置ずれ) を揃えない。既定 (True) は gs と同じく揃えるので、補正した状態の DA は `False` を書く (DDBA v07_14 の誤差の例で gs と pysad が 29〜36σ で一致)。`ReferenceOrbit->{x0,px0,y0,py0,z0,dp0}` はその軌道のまわりで追跡 | `DynamicApertureSurvey[…, ExpandElementValues->False]` / `pysad.dapert` | [docs/11](docs/11_dynamic_aperture.md)、[`docs/history/v24_A.md`](docs/history/v24_A.md) |
| FFS の `DRAW` (matplotlib) | `DRAW [r1 [r2]] BX BY & EX LAT;` を Tk でなく matplotlib に描く (領域・`&` で枠を分ける・ラティス図と名前・クリックの InfoLabel)。保存は `PYSAD_DRAW_FILE` か `Draw$Option`。`OpticsPlot` の Graphics と点列が一致 (gs の Graphics と 1e-13 台)。matplotlib は任意 (`pip install pysad-k64[plot]`) | `DRAW …;` / `pysad.draw_mpl.draw` | [docs/21 §5](docs/21_graphics.md)、[example/11_graphics/fn_DRAW](example/11_graphics/fn_DRAW.md) |
| `$DisplayFunction` の matplotlib 出口 (`MatplotlibDrawer`) | `Plot`・`ListPlot`・`OpticsPlot`・`GeometryPlot` などが作る `Graphics[…]` を Tk でなく matplotlib に描く (色・線の太さ・破線・点の記号・誤差棒・文字の位置揃え・`PlotRange`・`Scale`・`Frame`・`FrameTicks`・`GridLines`・`FrameLabel`・`PlotLabel`・凡例)。保存は `PYSAD_DISPLAY_FILE` (2 回目以降は番号つき)。未対応の要素は警告して飛ばす。Graphics の要素数・座標が matplotlib 側のデータと一致 (試験)。見た目は Tk の窓と比べていない。matplotlib は任意 | `PYSAD_DISPLAY=mpl` / `$DisplayFunction=MatplotlibDrawer;` / `pysad.mpl_display.render` | [docs/21 §6](docs/21_graphics.md)、[example/11_graphics/fn_OpticsPlot_mpl](example/11_graphics/fn_OpticsPlot_mpl.md) |
| ラティスの CAD 図 (DXF) | ラティスの平面図 (基準軌道・偏向磁石・四極・6 極などの外形・MARK・要素名) を、テキストの DXF (R12 相当、外部ライブラリなし) に書き出す。レイヤーと色・`Region`・単位 (m・mm)・`Spec` (磁石の寸法)。gs でも pysad でも走る台本の関数と Python 関数の出力が一致 (gs と 8 本全行一致)。立体は未対応 | `DrawMagnetsDXF[]` / `pysad.dxf_lattice.write_dxf` | [docs/22](docs/22_lattice_dxf.md)、[example/dxf_lattice](example/dxf_lattice/README.md) |
| 6 極の検討 (試作) | 6 極の K2L の最適化の試作と、解析式による検証の可否 (結論: 検証には条件つきで使える。最適化は最終設定より DA の広い解を出せなかった) | `pysad.sxtopt` | [example/ddba/v07_14/sextupole](example/ddba/v07_14/sextupole/README.md) |
| 6 極の最適化の項の指定 | 項ごとに objective/constraint/ignore・重み・目標値を指定して K2L を計算 (`SxtSpec`・`design_k2l`)、誤差感度の項、作動点の周りの共鳴の一覧。HLS ring v07_14 の例: K2L のランダム誤差 (3%・10%) の DA で評価 (ADTS だけの最適化は完成版の 0.6 倍、h00201 を 0 にした候補は誤差なしで 1.30 倍・3% で 1.17 倍、10% で同じ。gs で確認、LMA は未了) | `pysad.sxtopt` (`design_k2l`・`near_resonances`) | [example/ddba/v07_14/sextupole_v2](example/ddba/v07_14/sextupole_v2/README.md)、[docs/31](docs/31_unimplemented_and_unverified.md) |

<p>
<img src="example/14_nonlinear_dynamics/frequency_map/fmap_astrid2.png" alt="ASTRID2 の周波数マップ" width="48%">
<img src="example/14_nonlinear_dynamics/adts_rdt/adts_bend.png" alt="ADTS の追跡と解析式の比較 (偏向磁石の項)" width="48%">
</p>

**v2 の K64 との主な違いと追加機能** (一覧と条件は [`docs/28_v2_vs_k64.md`](docs/28_v2_vs_k64.md)):
- NAFF ([`pysad/naff.py`](pysad/naff.py))、複素の特殊関数の追加 (`specfn_cx.py`・`specfn_cx2.py`)。
- 偏極: n が傾く・非平面のリングの Polarization (`spin.ST_EXACT`・`KINETIC`・`STEP_RATE`)、スピン軌道の側帯のクロマティックな式 (`spin.CHROMATIC`)。
- 放射・エミッタンス: SynchroBeta・tradke の符号 (B111) などの修正、K1≠0 の BEND の端のオプション `compat.set_bend_k1_edge('face')`。
- TrackParticles: MULT・ANGLE=0 の BEND の F1・FB1・FB2・FRINGE と AE1・AE2、光子 (PhotonList)、DAPWIDTH の窓 (既定 7)。
- 空間電荷: PSPAC の K64 の形状関数 (`spch_k64.py`)、`WSPACSC` (追跡の WSPAC に空間電荷つきのビーム行列)。
- そのほか: 成分ごとの `FREE`、`Parallelize`、K64 のバグの修正 (B72〜B342。番号は欠番あり、[`docs/30_sad_bug_report.md`](docs/30_sad_bug_report.md))。
- パーサ・評価器・FIT の修正 (ユーザー定義の関数名 `At`、`FitFunction` を併用する `fit`、`ElementValues` とフィット変数の連動など)、放射・エミッタンス (tcod が収束しないときの Emittance[] (B163)、RADINT の ANGLE=0・K0≠0 の極、v2 の EMITDIV の既定を 4 に)、`DynamicApertureSurvey` の `ExpandElementValues`・`ReferenceOrbit`、`ampnf` (J²・δ 依存)。v2 と k64 の違いの一覧は [`docs/28_v2_vs_k64.md`](docs/28_v2_vs_k64.md)、変更の経緯は [`CHANGELOG.md`](CHANGELOG.md)。

- 例のラティス: PF の履歴ラティス ([`example/pf/lattice/PF_history.md`](example/pf/lattice/PF_history.md))、KEK-LS の例集 ([`example/kek_ls/`](example/kek_ls/README.md)。参考: KEK-LS Conceptual Design Report (CDR)、KEK、2017 年 5 月 22 日)、DDBA (HLS ring の系列) の複雑なセルの設計手順の例集 ([`example/ddba/`](example/ddba/README.md)・最終版 [`v07_14/`](example/ddba/v07_14/README.md)・6 極の検討 (試作) [`v07_14/sextupole/`](example/ddba/v07_14/sextupole/README.md)。参考: K. Harada et al., *Conceptual design of the Hybrid Ring with superconducting linac*, J. Synchrotron Rad. 29, 118–124 (2022)、DOI 10.1107/S1600577521012753)、ASTRID2 の例集 ([`example/astrid/`](example/astrid/README.md)。参考: *ASTRID2 Preliminary Design Report*、Aarhus University、ISA、2009 年 8 月)。
- パーサ (pysad 自身の不具合の修正を含む): 逆向きの文脈の `-LINE` は二重に反転しない、k64 モードでも `1.7MV` などの数に隣接する単位を読む (gs は読む)。

**解析式の位置づけ**: RDT・ADTS・共鳴線の予想などの解析式は、摂動論の定義された次数と、入れた効果の範囲で原理的に作ります。追跡 (全非線形) とは入れている効果が違うので、厳密な一致は目的ではなく、追跡に合わせるための補正項・当てはめは足していません。追跡との一致の数値は、入れた効果と次数の検証の結果として載せ、入れていない効果と差の主因は [`docs/25`](docs/25_resonance_terms_adts.md) §11.9 にあります (原因が分からないものは「未特定」)。追跡から係数を取り出す唯一の部分 (偏向磁石の生成関数) の原理は、写像の 2 次のテイラー係数が生成関数を一意に決める、です ([`docs/25`](docs/25_resonance_terms_adts.md) §8.1、[`docs/24`](docs/24_adts_rdt_primer.md))。

**注意**
- これらは **pysad のみ**で、gs (SAD 本体) では走りません。上の表の機能 (K64 にない新機能) は互換モード (`PYSAD_COMPAT=k64`) によらず同じ動作です。K64 の動作と変えたもの (互換モードで切り替わる) は [`docs/28_v2_vs_k64.md`](docs/28_v2_vs_k64.md) に区別して書いてあります。
- PyPI で公開している版は、リポジトリの最新と同じとは限りません (リポジトリの版は `pysad.__version__`)。SAD の台本は、pip で入れた場合は `pysad-run lattice.sad script.sad`、リポジトリでは `py -3.12 run_sad.py lattice.sad script.sad` で動かせます (PyPI のパッケージには `run_sad.py`・`example/`・`docs/`・`physics_guide/` は入りません。それらと、試験・`tools/` は、clone するか、GitHub Pages (<https://ken-harada1234.github.io/pysad/>) で読んでください)。
- 検証の範囲と未確認は [`docs/31_unimplemented_and_unverified.md`](docs/31_unimplemented_and_unverified.md)・[`docs/28_v2_vs_k64.md`](docs/28_v2_vs_k64.md)・docs/24〜26・[`example/14_nonlinear_dynamics/`](example/14_nonlinear_dynamics/README.md) の各まとめを参照してください。

## 構成

Git で追跡するのは [`pysad/`](pysad/)、[`docs/`](docs/)、[`example/`](example/)、[`physics_guide/`](physics_guide/)、[`tools/`](tools/)、`guide_images/`、`run_sad.py`、`README.md`・`GUIDE.md`・`CHANGELOG.md`・`CLAUDE.md` と各 md の HTML、`LICENSE`、`pyproject.toml`・`setup.py`・`MANIFEST.in`、`.gitignore` ([`docs/history/00_RESUME.md`](docs/history/00_RESUME.md) §9)。
試験 (`pysad/tests/script_tests/`) と回帰ベンチ (`pysad/tests/regression_tests/`) も入れる。回帰の実行ごとの出力 (`regression_out/`)、ログは入れない (`.gitignore`)。以下の一覧は現在の作業ツリー。

### トップ

| ファイル | 内容 |
|---|---|
| [`run_sad.py`](run_sad.py) | SAD スクリプトの実行 (`gs` と同じ引数: `py -3.12 run_sad.py lattice.sad script.sad`) |
| [`README.md`](README.md) | この文書 |
| [`GUIDE.md`](GUIDE.md)・`guide_images/` | はじめてのガイド (notebook にラティスとコマンドを貼って動かす。実際の画面つき)。pip のパッケージには入らない |
| [`CLAUDE.md`](CLAUDE.md) | AI アシスタント向けの読み順と要点 |
| [`CHANGELOG.md`](CHANGELOG.md) | 変更履歴 (リリースごとの内容、未対応・未確認の要点) |
| [`LICENSE`](LICENSE) | SAD の利用条件 (KEK Accelerator Laboratory) |
| [`.gitignore`](.gitignore) | 追跡しないもの (出力、ログ、キャッシュ) |
| [`pysad/`](pysad/) | 本体 (下の表) |
| [`pysad/tests/`](pysad/tests/README.md) | 試験。[`script_tests/`](pysad/tests/script_tests/README.md) (機能ごとの pytest) と [`regression_tests/`](pysad/tests/regression_tests/README.md) (SAD (K64) との照合ベンチ) |
| [`physics_guide/`](physics_guide/00_overview.md) | 物理ガイド (SAD ヘルプのハミルトニアンから転送行列・追跡までの式の導出。途中式を省かない) |
| [`example/`](example/) | 機能・関数ごとの短い例 (gs と pysad の画面表示つき。下の表) |
| [`docs/`](docs/) | 解説文書 (下の表。現状のスナップショット) |
| [`tools/`](tools/) | md から HTML への変換 (`py -3.12 tools/build_html.py --changed`)、ヘルプのデータ・ラティス図などを作るスクリプト |
| [`index.html`](index.html)・[`search.html`](search.html) | 文書の HTML 版の入口と全文検索 (GitHub Pages。`tools/build_html.py` で作る) |
| 各 md の HTML | md と同じフォルダに同名の `.html` (`tools/build_html.py` で作る。図入り・版なし) |
| [`docs/history/`](docs/history/) | 作業履歴 (下の表) |

### `pysad/` (本体)

**SADScript と FFS**

| ファイル | 内容 |
|---|---|
| [`__init__.py`](pysad/__init__.py) | パッケージの入口 |
| [`parser.py`](pysad/parser.py) | SAD の MAIN レベル (ラティス定義、要素、LINE) と SADScript の読み取り |
| [`sadscript.py`](pysad/sadscript.py) | SADScript (SAD の Mathematica 風言語) のインタプリタ |
| [`sadlist.py`](pysad/sadlist.py) | SADScript のリスト・式の操作関数 |
| [`sadclass.py`](pysad/sadclass.py) | SAD の Class (`Class[...]`、`obj@member`、Constructor / Destructor) |
| [`sadelem.py`](pysad/sadelem.py) | 要素とビームラインに関する FFS 用の関数 (`LINE[...]`、`Element[...]` など) |
| [`sadkw.py`](pysad/sadkw.py) | 要素型ごとのキーワード一覧 |
| [`sadrandom.py`](pysad/sadrandom.py) | SAD の既定の乱数 (random_plugin_sad.c の直訳) |
| [`vecfn.py`](pysad/vecfn.py) | `Vector` / `ReleaseVector` |
| [`miscfn.py`](pysad/miscfn.py) | 小さな組み込み関数と `Packages/optimize.n` の翻訳 |
| [`specfn.py`](pysad/specfn.py) | 特殊関数・数学関数 |
| [`specfn_cx.py`](pysad/specfn_cx.py) | 複素の `Zeta`・`HurwitzZeta`・`PolyLog`・`HypergeometricU` |
| [`specfn_cx2.py`](pysad/specfn_cx2.py) | 複素の `ExpIntegralE`・`ExpIntegralEi`・`PolyGamma`・`WhittakerM/W`・`ProductLog`・`CosIntegral`・`FresnelS/C`・`GammaRegularized`・`Beta`・`Factorial`・`BesselJ` (複素の次数) など 15 関数 |
| [`fitroot.py`](pysad/fitroot.py) | `FindRoot`・`Fit`・`FitGaussian`・`FitEmit`・`NIntegrate` |
| [`fileops.py`](pysad/fileops.py) | ファイル・ディレクトリ関数 (`Packages/FileSystem.n` の置き換え) |
| [`pkgload.py`](pysad/pkgload.py) | SAD の `Packages/*.n` を SADScript のまま読み込む仕組み |
| [`ffscmd.py`](pysad/ffscmd.py) | FFS のコマンド層 (`tffsa.f` の再現) と FFS 系の組み込み関数。`TrackParticles` もここ |
| [`ffsextra.py`](pysad/ffsextra.py) | FFS の小さなコマンド (VARIABLES・ATTRIBUTE・MATRIX・SHOW など) |
| [`maintrack.py`](pysad/maintrack.py) | MAIN レベルの `TRACK` コマンド |
| [`fourier_fit.py`](pysad/fourier_fit.py) | MAIN の `TRACK` の FOURIER 解析 (作用変数の多項式 + 共鳴項の最小二乗フィット。FFS からは呼べない) |
| [`radint.py`](pysad/radint.py) | `RADINT` (放射積分) |
| [`nbcache.py`](pysad/nbcache.py) | numba のキャッシュの無効化 (`py -3.12 -m pysad.nbcache`。kernel を編集したら試験の前に走らせる)。docs/12 §16.7 |
| [`compat.py`](pysad/compat.py) | 互換モード (`v2` が既定、`PYSAD_COMPAT=k64` か `compat.set_mode('k64')` で K64 (gs) の動作)。docs/28 |
| [`elements.py`](pysad/elements.py) | 要素の定義 |
| [`constants.py`](pysad/constants.py) | 物理定数 |

**光学・エミッタンス・マッチング**

| ファイル | 内容 |
|---|---|
| [`lattice.py`](pysad/lattice.py) | CELL/INS の光学計算 (qcell・qcod・qtwiss の直訳) |
| [`teigen.py`](pysad/teigen.py)、[`tsvd.py`](pysad/tsvd.py) | 固有値・固有ベクトル (teigen.f)、特異値分解ソルバ (tsvd) |
| [`turnkern.py`](pysad/turnkern.py)、[`perfkern.py`](pysad/perfkern.py)、[`perfkern_bend.py`](pysad/perfkern_bend.py)、[`elkern.py`](pysad/elkern.py) | 性能用の numba カーネル (結果は Python 版と同じ演算順) |
| [`emit6d.py`](pysad/emit6d.py) | `Emittance[]` (6 次元の平衡エミッタンス) |
| [`emit_extra.py`](pysad/emit_extra.py) | `Emittance[]` の戻り規則 (OneTurnInformation・Orbit・Matrix) |
| [`synchrobeta.py`](pysad/synchrobeta.py) | `SynchroBetaEmittance` (始点の分散による過大は v2 にはない) |
| [`calc6d.py`](pysad/calc6d.py) | `CALC6D` (6 次元 CALC) |
| [`match6.py`](pysad/match6.py)、[`match6d.py`](pysad/match6d.py) | `FIT`/`FREE`/`GO` と解析微分 (tdgeo の GX.. を含む) |
| [`touschek.py`](pysad/touschek.py) | `INTRA`・`TouschekTable`・`TouschekLifetime` |
| [`trptacc.py`](pysad/trptacc.py) | TRPT (輸送線) の加速 |
| [`geo.py`](pysad/geo.py)、[`sgeo.py`](pysad/sgeo.py) | 要素の幾何 (GX・GY・GZ・CHI)、SOL 領域の幾何 |
| [`optics_fn.py`](pysad/optics_fn.py) | 光学・追跡の補助関数 (TransferMatrix など) |
| [`corr.py`](pysad/corr.py) | 軌道補正の組み込み (`ResponseMatrix`・`LinearSolveConditioned`) |

**追跡と物理の機能**

| ファイル | 内容 |
|---|---|
| [`track6.py`](pysad/track6.py) | `TrackParticles` の Python 版 (tturn の直訳)。POL のスピン追跡もここ |
| [`track6n.py`](pysad/track6n.py)、[`track6n_ext.py`](pysad/track6n_ext.py) | 同じ追跡の numba 版、MULT・SOL 領域の numba カーネル |
| [`dapert.py`](pysad/dapert.py) | `DynamicApertureSurvey` (DAPWIDTH の窓は `trackd.f` の直訳。既定 7) |
| [`wake.py`](pysad/wake.py)、[`wakeopt.py`](pysad/wakeopt.py) | ウェイク場 (追跡と光学) |
| [`beambeam.py`](pysad/beambeam.py)、[`bbbrem.py`](pysad/bbbrem.py)、[`gausscoul.py`](pysad/gausscoul.py) | BEAMBEAM 要素、BBBrem1、GaussianCoulomb |
| [`csr.py`](pysad/csr.py) | CSR (CSRTrack・CSRHaissin・CSRInit・CSRMatrix ほか) |
| [`spin.py`](pysad/spin.py) | POL (スピンと偏極。シンクロトロン側帯の項・厳密な緩和率・運動論的偏極・クロマティックな変調を含む) |
| [`radbeta.py`](pysad/radbeta.py) | 放射の β の因子 (β < 1 の粒子: 陽子・イオン・低い γ の放射の補正係数。v2 モード) |
| [`naff.py`](pysad/naff.py) | NAFF 風のチューン抽出 (`naff`・`naff_real`・`tune_xp`・`tunes_from_coords`)。docs/12 §16.7 |
| [`trksetup.py`](pysad/trksetup.py) | 追跡の設定の共通部分 (`TrackSetup`・`find_periodicity`・`select_locations`、閉軌道の求め直し、RF バケット) |
| [`quadbody.py`](pysad/quadbody.py) | 四極の本体の積分器の共通部 (K64 の Strang 分割と、v2 モードの方式の切り替え) |
| [`freqmap.py`](pysad/freqmap.py) | 周波数マップ (`frequency_map`、共鳴線の表。台本 `FrequencyMap[]`) |
| [`fmapcheck.py`](pysad/fmapcheck.py) | 周波数マップの信頼性の確認 (誤差の統計、警告、D の周回数の換算、6 極のフィードダウンの見積もり)。docs/26 |
| [`lma.py`](pysad/lma.py) | 局所運動量アクセプタンス (`momentum_acceptance`、`touschek_lifetime_local`。台本 `MomentumAcceptance[]`・`TouschekLifetimeLMA[]`) |
| [`lmabucket.py`](pysad/lmabucket.py) | RF バケットの限界とアパーチャの限界の区別 (解析式の δ_rf、縦方向の 1 次元の写像)。docs/26 §4.5 |
| [`q1cmd.py`](pysad/q1cmd.py) | 周波数マップ・LMA の台本の関数の登録 |
| [`resdrive.py`](pysad/resdrive.py) | 6 極の共鳴駆動項 (偏向磁石の 3 次の項つき)・ADTS・クロマティシティ (台本 `ResonanceDrivingTerms[]`・`AmplitudeTuneShift[]`・`ChromaticityTerms[]`) |
| [`adtsdirect.py`](pysad/adtsdirect.py) | 実際の強さの追跡 + NAFF + 多項式フィットで ADTS・チューンの δ 依存を直接求める (解析値 `resdrive.adts` の検証・基準値。`direct_adts`・`paraxial_tracker`) |
| [`bendnl.py`](pysad/bendnl.py) | 偏向磁石の 3 次の項 (曲率・硬い端・複合機能の本体・E1/E2) のリー生成関数を K64 の追跡の写像の 2 次のテイラー展開から取り出し、`resdrive.adts` の 2 次の摂動に渡す (K64 にない新機能) |
| [`rdttrack.py`](pysad/rdttrack.py) | 追跡から共鳴駆動項 (RDT) を取り出す (1 周の写像の 2 次のテイラー展開、閉軌道のヤコビ行列の δ 微分、3νx の近くの不動点。`resdrive.resonance_terms` の検証。K64 にない新機能) |
| [`fmapres.py`](pysad/fmapres.py) | 周波数マップの D の大きい領域を、RDT・ADTS から予想した共鳴の領域と比べる (台本ごとのまとめ [`example/14_nonlinear_dynamics/frequency_map/FMAP_summary.md`](example/14_nonlinear_dynamics/frequency_map/FMAP_summary.md)) |
| [`fmappred.py`](pysad/fmappred.py) | 周波数マップの共鳴線の予想 (3 次・4 次の h と非共鳴の正規形の補正、線形の ADTS、振り子の島の幅)。docs/25 §12 |
| [`rdt2nd.py`](pysad/rdt2nd.py) | 4 次の共鳴駆動項 h_jklm (6 極の 2 次・8 極・運動学・端のフリンジ・偏向磁石の項。`resonance_terms` の 4 次の名前、台本 `Order2->`。K64 にない新機能) |
| [`nform.py`](pysad/nform.py) | 追跡の 1 周の写像の 3 次のテイラー展開からの数値の正規形 (J の 1 次の ADTS) |
| [`sxtopt.py`](pysad/sxtopt.py) | 6 極の K2L の最適化の**試作** (K2L の多項式モデル + 解析的な勾配 + SLSQP。結論: 検証には条件つきで使えるが、最終設定より DA の広い解は出せなかった。例 [`example/ddba/v07_14/sextupole/`](example/ddba/v07_14/sextupole/README.md)) |
| [`ampnf.py`](pysad/ampnf.py) | 振幅・δ に依る ν(Jx, Jy, δ) のべき級数 (1 周の写像の TPSA + Birkhoff の正規形。J²・ξ の高次・振幅と δ の交差項。台本 `NormalFormTune[]`) |
| [`ampnf_ext.py`](pysad/ampnf_ext.py) | ampnf の拡張: 5・6 次の共鳴の駆動項の表 `drive_table`、1 本の共鳴を残した正規形 `resonance_normal_form` と島の理論 `island_theory`、追跡の島 `track_island` (検証用) |
| [`ampnf_coupled.py`](pysad/ampnf_coupled.py) | ampnf の拡張: 結合した光学 (ROTATE した磁石)・DX/DY/DZ/DROTATE の誤差・4 次の共鳴駆動項 |
| [`ampnf_k0.py`](pysad/ampnf_k0.py) | ampnf の拡張: K0≠0 の偏向磁石 (挿入光源・逆曲げ・MPW) の取り込み |
| [`touschek_bunch.py`](pysad/touschek_bunch.py) | Touschek の損失率にバンチ内の δ の分布 (対の重心の δ_c と相対運動量の縦成分 q_s) を入れるオプション (`touschek_piwinski_bunch`・`qs_ratio`) |
| [`radfield.py`](pysad/radfield.py) | `RadiationField`・`RadiationSpectrum` |
| [`measure.py`](pysad/measure.py) | `tlum`・`tluma`、MEASURE・TRCOD・LOGMEASURE・MAIN の `TRACK TURNS=-1` (v2 モード)、TRCOD FIXCOD など |
| [`coord.py`](pysad/coord.py) | COORD (座標変換) |
| [`tcav.py`](pysad/tcav.py) | TCAVI (横偏向空洞) |
| [`und.py`](pysad/und.py) | UND (アンジュレータ。v2 は磁場 `FBX`・`FBY` を含む) |
| [`phsrot.py`](pysad/phsrot.py) | PHSROT (位相の回転・減衰・拡散。v2 モード) |
| [`radtaper.py`](pysad/radtaper.py) | RADTAPER (閉軌道の局所の運動量に磁石の強さを合わせる) |
| [`spch.py`](pysad/spch.py) | 空間電荷 SPAC・PSPAC (SPCH)・WSPAC (v2 モード) |
| [`spch_k64.py`](pysad/spch_k64.py) | PSPAC の K64 の形状関数 (k64 モード。NPARA = 1 で gs と rms が 12 桁以上) |
| [`multa.py`](pysad/multa.py)、[`multae.py`](pysad/multae.py) | MULT (ANGLE≠0) の追跡、COD 写像と行列 |
| [`solmap.py`](pysad/solmap.py)、[`solemit.py`](pysad/solemit.py) | SOL 領域の Twiss と Emittance |

**GUI・描画**

| ファイル | 内容 |
|---|---|
| [`tclbridge.py`](pysad/tclbridge.py) | SAD の Tcl/Tk 接点を Python の tkinter で実装 |
| [`tkcanvas.py`](pysad/tkcanvas.py) | Tk の Canvas の組み込み関数 |
| [`draw_mpl.py`](pysad/draw_mpl.py) | FFS の `DRAW` コマンドを matplotlib で実装 (磁石配置つきの光学図。notebook ではセルの下に出す)。docs/21 |
| [`mpl_display.py`](pysad/mpl_display.py) | `$DisplayFunction` の `MatplotlibDrawer` (Plot・ListPlot・OpticsPlot・GeometryPlot などを matplotlib に描く)。docs/21 |
| [`dxf_lattice.py`](pysad/dxf_lattice.py) | ラティスの平面図 (と立体の外形) をテキストの DXF で書き出す。docs/22 |

**notebook・Python 連携・ヘルプ・ラティスの読み書き・コマンド**

| ファイル | 内容 |
|---|---|
| [`notebook.py`](pysad/notebook.py) | Jupyter の notebook に貼った SAD のラティスとコマンドの実行 (`%%sad`・`pysad.run()`・`sad.value`・`sad.set`・`sad.table`、`%sad_help`・タブ補完)。docs/12 §11b |
| [`widgets.py`](pysad/widgets.py) | notebook の ipywidgets 部品: `sad.zoom` (磁石配置つきの光学図の区間の拡大・縮小)・`sad.explore` (滑り棒)。docs/12 §11b |
| [`pyfunc.py`](pysad/pyfunc.py) | SAD の台本から Python の関数を呼ぶ (`sad.register`・`PythonEval["式"]`)。docs/12 §11e、docs/38 |
| [`epicssad.py`](pysad/epicssad.py)、[`epicssad_readonly.py`](pysad/epicssad_readonly.py) | SAD の EPICS の関数 (`CaGet`・`CaPut` など) を pyepics で動かす。`epicssad_readonly.py` は書き込みの処理を持たない読み取り専用版。docs/38 §6.1 |
| [`sadhelp.py`](pysad/sadhelp.py) | pysad ヘルプ (`pysad.sad_help`・`%sad_help`・`pysad-help`)。docs/12 §11c |
| [`latticeio.py`](pysad/latticeio.py)、`lio_model.py`・`lio_madx.py`・`lio_elegant.py`・`lio_ocelot.py`・`lio_at.py`・`lio_sad.py` | 他のコード (MAD-X・elegant・Ocelot・AT) のラティスの読み書き (`pysad.import_lattice`・`export_lattice`、台本の `ImportLattice[]`・`ExportLattice[]`)。docs/37 |
| [`cli.py`](pysad/cli.py)、[`__main__.py`](pysad/__main__.py)、[`banner.py`](pysad/banner.py)、[`warmup.py`](pysad/warmup.py) | コマンド (`pysad-run`・`pysad-share`・`pysad-warmup`・`pysad-help`・`pysad-convert`。`python -m pysad`)、起動の案内 (notebook では 1 行)、numba のカーネルの事前コンパイル |

**旧 API (SAD と未照合の独自実装。文書の表の対象外)**: `ffs.py`、`matching.py`、`optics.py`、`tracking.py`。診断用: `diag_fit.py`、`diag_trace.py`。

### `example/` (SAD の機能・関数ごとの短い例)

SAD の機能・関数を 1 つずつ短い例にしたものです。1 つの例は 4 ファイルで、`NAME.sad` (台本。サンプルのラティスを先頭に含み、そのまま走る)、`NAME.gs.txt` (gs で走らせた画面表示のリダイレクト)、`NAME.pysad.txt` (pysad で走らせた画面表示のリダイレクト)、`NAME.md` (説明。式と数値の照合、gs と pysad の比較、未確認・限界) です。ファイル名は SAD の機能・関数の名前そのままで、接頭辞は `FFS_` (コマンド)、`fn_` (関数)、`flag_` (フラグ)、`elem_` (要素)、`var_` (特殊変数)、`syntax_` (文法) です。図は同じフォルダの PNG を `.md` から埋め込んでいます。一覧と読み方は [`example/README.md`](example/README.md)。走らせ方: `py -3.12 example/tools/run_example.py example/02_optics_cod/FFS_CALCULATE.sad` (gs は WSL、pysad は `PYSAD_SAD_PACKAGES` つき)。例は既定の v2 モードで走らせた。gs と同じ結果が要るときは `PYSAD_COMPAT=k64`。

| フォルダ | 内容 |
|---|---|
| [`example/00_lattice/`](example/00_lattice/) | サンプルのラティス (`FODO_ring`: 24 セル、3 GeV、周長 105.6 m ほか) |
| [`example/01_lattice_elements/`](example/01_lattice_elements/) | ラティスと要素定義 (要素、LINE、USE、SPLIT、TYPE、ワイルドカード) |
| [`example/02_optics_cod/`](example/02_optics_cod/) | 線形光学と COD (CALCULATE、チューン、クロマティシティ、転送行列、ジオメトリ) |
| [`example/03_matching/`](example/03_matching/) | マッチング (FIT・FREE・FIX・GO、フラグ、OptimizeOptics) |
| [`example/04_emittance_radiation/`](example/04_emittance_radiation/) | エミッタンスと放射 (EMITTANCE、RADINT、RFSW・RAD・FLUC) |
| [`example/05_tracking/`](example/05_tracking/) | トラッキング (TrackParticles、DA、APERT、TRPT、JITTER) |
| [`example/06_collective/`](example/06_collective/) | 集団効果 (WAKE、BEAMBEAM、CSR、Touschek、IBS) |
| [`example/07_spin_solenoid_special/`](example/07_spin_solenoid_special/) | スピン・ソレノイド・特殊要素 (POL、SOL、MULT ANGLE、COORD、RADLIGHT) |
| [`example/08_scripting/`](example/08_scripting/) | SADScript (制御構文、反復子、`;`、リスト・文字列、関数定義、Module・Class、乱数) |
| [`example/09_io_system/`](example/09_io_system/) | 入出力・システム (Print・Write・Read、ファイル、`$FORM`、時間) |
| [`example/10_math_data/`](example/10_math_data/) | 数値・データ処理 (Fit、Spline、NIntegrate、特殊関数、行列、定数) |
| [`example/11_graphics/`](example/11_graphics/) | 描画 (Plot 系、OpticsPlot、BeamPlot、LaTeX) |
| [`example/12_gui_tkinter/`](example/12_gui_tkinter/) | Tkinter・GUI (`Tkinter.n`、`KBFrame.n`) |
| [`example/13_packages/`](example/13_packages/) | `Packages/*.n` (CorrectOrbit、MakeBump、optimize、D.n、TableForm) |
| [`example/17_notebook/`](example/17_notebook/README.md) | Jupyter の notebook から実行 (`%%sad`・`sad.value`・`sad.register`・`PythonEval`・`sad.table`・`sad.zoom`・`sad.explore`)。出力つきの notebook 4 本 |
| [`example/18_lattice_io/`](example/18_lattice_io/README.md) | 他のコード (MAD-X・elegant・Ocelot・AT) のラティスの読み書きと、光学の互換チェック (docs/37) |
| [`example/pf/`](example/pf/) | PF (2.5 GeV) のラティスでの例集 (光学、マッチング、チューンシフト、放射積分、トラッキング、入射軌道)と、PF の履歴ラティス 4 本 (1981・1986・1997・2005 年。説明は [`example/pf/lattice/PF_history.md`](example/pf/lattice/PF_history.md))。索引は [`example/pf/README.md`](example/pf/README.md) |
| [`example/astrid/`](example/astrid/) | ASTRID2 (0.58 GeV) のラティスでの例集 (チューンサーベイ、MPW、位相空間、ラティスの作り方)。索引は [`example/astrid/README.md`](example/astrid/README.md) |
| [`example/kek_ls/`](example/kek_ls/README.md) | KEK-LS (3 GeV、20 セル、ESRF 型 HMBA) のラティス v03_68 の例集。設計 (セルのチューン・6 極・入射セル・リングを閉じる・縮小・セル数・チューンサーベイ)、パラメータ表示 (εx・ξ・オプティクス・チューンシフト)、誤差入りの COD の補正。元の設計用スクリプトを整えた一式。元との対応は [`example/kek_ls/ORIGINAL_MAP.md`](example/kek_ls/ORIGINAL_MAP.md) |
| [`example/ddba/`](example/ddba/README.md) | 複雑なセルのラティスを設計する手順の例 (DDBA、HLS ring の系列。5 GeV・2.5 GeV、周長 731〜757 m)。28 本のラティス `DDBA_01`〜`DDBA_28` を、基本セルの構想・セルのマッチング・チューン点・6 極・等時性セル・リングへの展開・誤差と補正・最終の版の段階に並べ直したもの。最終の版 v07_14 のチューンのマッチング・チューンサーベイ・誤差の計算 (補正しながら誤差を大きくする手法) の一式は [`example/ddba/v07_14/`](example/ddba/v07_14/README.md)、6 極の最適化を RDT・ADTS で検証・代替できるかの検討 (試作) は [`example/ddba/v07_14/sextupole/`](example/ddba/v07_14/sextupole/README.md) |
| [`example/14_nonlinear_dynamics/`](example/14_nonlinear_dynamics/README.md) | 非線形ダイナミクス: 周波数マップ (`frequency_map/`)、6 極の共鳴駆動項・ADTS・クロマティシティ (`adts_rdt/`)、1 周の写像の正規形 ν(J, δ)・K0≠0 の偏向磁石・共鳴の島 (`normal_form/`)、入門の図 (`primer/`、[`docs/24_adts_rdt_primer.md`](docs/24_adts_rdt_primer.md))。台本ごとのまとめは [`adts_rdt/ADTS_summary.md`](example/14_nonlinear_dynamics/adts_rdt/ADTS_summary.md)・[`frequency_map/FMAP_summary.md`](example/14_nonlinear_dynamics/frequency_map/FMAP_summary.md) |
| [`example/15_lma_touschek/`](example/15_lma_touschek/README.md) | 局所運動量アクセプタンス (LMA) と Touschek 寿命: LMA の計算・信頼性・誤差と補正 (`lma/`)、elegant との比較と Touschek の式 (`touschek_elegant/`) |
| [`example/16_spin_polarization/`](example/16_spin_polarization/README.md) | スピン追跡・偏極度・緩和率 (Polarization・側帯・クロマティックな変調・領域内のスピン) |
| [`example/11_graphics/fn_DRAW`](example/11_graphics/fn_DRAW.md) | `DRAW` (matplotlib): FODO と ASTRID2 の `DRAW BX BY & EX LAT;` の図 |
| [`example/11_graphics/fn_OpticsPlot_mpl`](example/11_graphics/fn_OpticsPlot_mpl.md) | `MatplotlibDrawer`: `OpticsPlot`・`Plot`・`ListPlot` の `Graphics[…]` を matplotlib に描いた図 (`$DisplayFunction=MatplotlibDrawer;`) |
| [`example/dxf_lattice/`](example/dxf_lattice/README.md) | `DrawMagnetsDXF[]` (ラティスの平面図の DXF): FODO・ASTRID2・KEK-LS の 1 セルと全周。台本・DXF・図・gs との一致 |
| [`example/tools/`](example/tools/) | `.sad` の作成と、gs・pysad での実行 (`mk.py`、`run_example.py` ほか) |

pysad の試験が走らせる台本と、その gs・pysad の画面表示は [`pysad/tests/script_tests/scripts/`](pysad/tests/script_tests/scripts/) にあります (対応表は [`pysad/tests/script_tests/OUTPUTS.md`](pysad/tests/script_tests/OUTPUTS.md))。`example/` とは別のスクリプトなので、それぞれのフォルダに、それぞれの結果を置いています。

### `docs/` (解説文書。現状のスナップショットで、履歴は書かない)

| 文書 | 何の説明文書か |
|---|---|
| [`01_overview.md`](docs/01_overview.md) | pysad の全体像、モジュールの地図、性能、文書の案内。最初に読む |
| [`02_lattice_main.md`](docs/02_lattice_main.md) | SAD の MAIN レベル (ラティス定義) と `parser.py` |
| [`03_ffs_commands.md`](docs/03_ffs_commands.md) | FFS のコマンドの解釈 (`tffsa.f`) と `ffscmd.py` |
| [`04_ffs_small_commands.md`](docs/04_ffs_small_commands.md) | FFS の小さなコマンド (`ffsextra.py`) と DELCOR (相関のあるずれ) |
| [`05_sadscript.md`](docs/05_sadscript.md) | SADScript 言語と `sadscript.py` |
| [`06_sadscript_library.md`](docs/06_sadscript_library.md) | SADScript の部品集: 特殊関数、Fit・FindRoot・NIntegrate、GaussianCoulomb、SAD の `Packages/*.n` |
| [`07_calc_optics.md`](docs/07_calc_optics.md) | CELL/INS の光学計算 (CALC) と `lattice.py` |
| [`08_matching.md`](docs/08_matching.md) | マッチング (FIT/FREE/GO)、解析微分、幾何の条件 |
| [`09_emittance.md`](docs/09_emittance.md) | `Emittance[]` と EMIT (`emit6d.py`) |
| [`10_tracking.md`](docs/10_tracking.md) | `TrackParticles` の粒子追跡 (`track6.py`・`track6n.py`) |
| [`11_dynamic_aperture.md`](docs/11_dynamic_aperture.md) | `DynamicApertureSurvey` (`dapert.py`) |
| [`12_pysad_api.md`](docs/12_pysad_api.md) | pysad の公開 API のリファレンス |
| [`13_wake.md`](docs/13_wake.md) | ウェイク場 (WakeFunction、LWAKE/TWAKE、WAKEOPT): 使い方、式、K64 の癖、限界 |
| [`14_beambeam.md`](docs/14_beambeam.md) | BEAM-BEAM (BEAMBEAM、BSTRL、光子、ルミノシティ、BBBrem) |
| [`15_csr.md`](docs/15_csr.md) | CSR (`CSR.n` と組み込み関数の使い方、物理、限界) |
| [`16_spin_pol.md`](docs/16_spin_pol.md) | POL (スピンと偏極、TrackParticles のスピン追跡) |
| [`17_sol.md`](docs/17_sol.md) | ソレノイド (SOL 領域の仕組みと対応範囲、Twiss・Emittance・幾何) |
| [`18_radlight.md`](docs/18_radlight.md) | RADLIGHT と放射場 (RadiationField・RadiationSpectrum) |
| [`19_other_elements.md`](docs/19_other_elements.md) | その他の要素: COORD・TCAVI・UND・MULT (ANGLE≠0)・MAP |
| [`20_tcltk_gui.md`](docs/20_tcltk_gui.md) | Tcl/Tk の GUI (`Tkinter.n`・`KBFrame.n`) を pysad で動かす仕組みと使い方 |
| [`21_graphics.md`](docs/21_graphics.md) | グラフィック描画 (Plot 系、OpticsPlot、Tk のキャンバス、DRAW、matplotlib) |
| [`22_lattice_dxf.md`](docs/22_lattice_dxf.md) | ラティスの CAD 図 (DXF)。平面図・磁石の立体の書き出し `DrawMagnetsDXF[]` / `pysad.dxf_lattice` |
| [`23_physics_guide.md`](docs/23_physics_guide.md) | K64 の計算の式 (SAD 物理計算ガイド) |
| [`24_adts_rdt_primer.md`](docs/24_adts_rdt_primer.md) | **入門**: ADTS・RDT・周波数マップ・LMA を何をどうやって求めたか (25・26 の前に読む。図と数値は `example/14_nonlinear_dynamics/primer/primer_*`) |
| [`25_resonance_terms_adts.md`](docs/25_resonance_terms_adts.md) | 6 極の共鳴駆動項・ADTS・クロマティシティ。台本の関数 `ResonanceDrivingTerms[]`・`AmplitudeTuneShift[]`・`ChromaticityTerms[]` |
| [`26_frequency_map_lma.md`](docs/26_frequency_map_lma.md) | 周波数マップと局所運動量アクセプタンス (LMA)。台本の関数 `FrequencyMap[]`・`MomentumAcceptance[]`・`TouschekLifetimeLMA[]` |
| [`27_benchmarks.md`](docs/27_benchmarks.md) | SAD (K64) との照合ベンチマーク一覧と回帰・試験の現状 |
| [`28_v2_vs_k64.md`](docs/28_v2_vs_k64.md) | pysad v2 (既定) と k64 (`PYSAD_COMPAT=k64`) の違いの一覧 (機能・動作ごとの表: v2 の動作、k64 の動作、K64 のバグの番号) |
| [`29_sad_quirks.md`](docs/29_sad_quirks.md) | SAD の癖・仕様・ビルド依存の挙動と pysad での扱い |
| [`30_sad_bug_report.md`](docs/30_sad_bug_report.md) | pysad の移植中に見つかった SAD K64 のバグ・癖の報告 (B 番号) |
| [`31_unimplemented_and_unverified.md`](docs/31_unimplemented_and_unverified.md) | オリジナル SAD (K64) に対する pysad の未対応・未確認の一覧 (未翻訳、一部未対応、未確認、既知の差、gs 側の問題、優先度) |
| [`32_source_analysis.md`](docs/32_source_analysis.md) | SAD ソースの構造 (ツリー、アーキテクチャ、コールスタック、デッドコード) |
| [`33_fortran_status.md`](docs/33_fortran_status.md) | SAD のソース (ファイル・ルーチン・機能) 対 pysad の翻訳状況 |
| [`34_sad_help_index.md`](docs/34_sad_help_index.md) | SADHelp (CERN 版) から機械的に抽出したコマンド・関数・変数の一覧 |
| [`35_pysad_vs_sadhelp.md`](docs/35_pysad_vs_sadhelp.md) | SADHelp の項目と pysad の対応表 |
| [`36_sadhelp_purpose_policy.md`](docs/36_sadhelp_purpose_policy.md) | SADHelp の項目の目的別分類と翻訳方針 |
| [`37_lattice_io.md`](docs/37_lattice_io.md) | MAD-X・elegant・Ocelot・AT・SAD のラティスの読み書きと互換チェック (`pysad.import_lattice`・`export_lattice`・`pysad-convert`) |
| [`38_sad_and_python.md`](docs/38_sad_and_python.md) | SAD と Python を行き来する (SAD の中で Python: `sad.register`・`PythonEval`、Python の中で SAD: `%%sad`・`sad.value`・`sad.set`)。実例つき |
| [`sadhelp_summary.html`](docs/sadhelp_summary.html) | SADHelp 対応文書 (34・35・36) の要約 (リポジトリ外の `perf_work/sadhelp_html.py` で md から生成) |
| 各 md の HTML | md と同じフォルダに同名の `.html` (`tools/build_html.py` で作る。追跡しない)。K64 の wake まわりの SIGSEGV 3 件 (B31〜B33) の修正の差分は [`docs/history/sad_patch/wake_sigsegv_fixes.patch`](docs/history/sad_patch/wake_sigsegv_fixes.patch) |

## オリジナルの SAD (gs) との一致度

**基準**: `PYSAD_COMPAT=k64` (互換モード) で gs (SAD 本体) と同じ台本を走らせ、物理計算の出力 (光学・エミッタンス・追跡・DA・偏極など) が SAD の印字精度 (1e-10〜1e-11) で一致すること。既定の `v2` モードは K64 のバグを直すので、一部の結果が gs と違います (下の「v2 で意図的に違うもの」)。

| 集計 | 結果 |
|---|---|
| 回帰ベンチ (gs の出力との比較、`pysad/tests/regression_tests/run_regression.py`、`QUICK=1`、k64) | **50 ベンチ FAIL 0 (`QUICK=1`、247 s、k64。2026-11-29)** |
| 全試験 (`pytest pysad/tests`、gs の出力との比較を含む、k64 が既定) | **2992 通過・34 skip・失敗 0 (3026 件収集。2026-11-30、ファイルを 2 組に分けた 2 並列 (各 約 55 分・37 分) と、遅い `test_v2_P5_micado_fitp_oy.py` (12 件。約 54 分) の単独の実行の合計)** (skip 34 件のうち、理由を確かめたのは 24 件: IPython・nbformat・ipykernel・ipywidgets が通しの環境に無いために skip する notebook 系の 17 件 (`test_notebook_magic.py`・`test_notebook_convenience.py`・`test_python_in_sad.py`。この 3 ファイルは、IPython などのある Python 3.12 と 3.9 の環境で別に通した)、`PYSAD_SLOW=1` が要る 2 件、`PYSAD_ERR_LATTICE` が要る 2 件、POSIX だけの 1 件、`ezdxf` が無い 1 件、pyepics・caproto が無いために skip する `test_epics_pyepics.py` の 1 件 (この 24 件は、pyepics・caproto のある環境で別に通した) (残りの 10 件は個別には確かめていない)。回帰 `QUICK=1` は 50 ベンチ FAIL 0。`PYSAD_SAD_PACKAGES` なし、k64 が既定) |
| `example/` の例 (下の表。gs と pysad の画面表示の比較。判定は各フォルダの README の ○△×) | 267 例中 ○ 221・△ 45・× 1 |

`example/` の例のフォルダごとの内訳 (○ 一致、△ 差あり (理由は各例の `.md`)、× gs 失敗または pysad 未対応)。判定は、v2 で違うものも含めて `PYSAD_COMPAT=k64` で gs と一致するものを ○ としています。数えたスクリプトは [`example/tools/count_match.py`](example/tools/count_match.py)。

| フォルダ | ○ | △ | × | 計 |
|---|---|---|---|---|
| 01_lattice_elements | 27 | 4 | 0 | 31 |
| 02_optics_cod | 18 | 1 | 0 | 19 |
| 03_matching | 10 | 4 | 0 | 14 |
| 04_emittance_radiation | 11 | 6 | 0 | 17 |
| 05_tracking | 14 | 6 | 0 | 20 |
| 06_collective | 8 | 0 | 0 | 8 |
| 07_spin_solenoid_special | 5 | 1 | 0 | 6 |
| 08_scripting | 31 | 2 | 0 | 33 |
| 09_io_system | 7 | 3 | 0 | 10 |
| 10_math_data | 11 | 4 | 1 | 16 |
| 11_graphics | 12 | 2 | 0 | 14 |
| 12_gui_tkinter | 5 | 1 | 0 | 6 |
| 13_packages | 9 | 0 | 0 | 9 |
| astrid | 7 | 2 | 0 | 9 |
| ddba | 6 | 0 | 0 | 6 |
| kek_ls | 12 | 8 | 0 | 20 |
| pf | 28 | 1 | 0 | 29 |
| **合計** | 221 | 45 | 1 | 267 |

- **gs が落ちる・誤る** (`docs/31` §5 の 6 項目、B 番号は `docs/30`): `For` の本体を実行しない (B71)、Bessel・HermiteH・Ei などの誤値 (B43〜B47、B53、B54)、複素の PolyLog・HypergeometricU・HurwitzZeta の誤値 (B118〜B120)、`RadiationField`・`TRCOD`・`ON FOURIER` の TRACK の SIGSEGV (B49、B42)、SPAC の力・領域内の BEND・SOL 内の四極 + RAD・WSPAC のチューンシフトの誤り (B89、B69、B68、B127)、`draw` コマンド。pysad は、特殊関数は真値を返し、`For` は k64 で gs と同じ・v2 で本体を実行し、落ちるものは値を返すか (RadiationField)、先頭の MARK の位置だけ動かします (MEASURE・TRCOD)。
- **一致しないもの** (未対応・差が残る主なもの。`docs/31` の既知の差、[`docs/history/work_unimpl.md`](docs/history/work_unimpl.md)): SOL 領域内の四極 + RAD (gs の欠陥の疑い、B68) と領域内の BEND・MULT・CAVI (k64 は未対応)、K3 が強くずれの大きい MULT リング (`pm1.sad`) の CALC の閉軌道 (gs と別の解、原因未調査)、`LOSSAMPL`・RAD・FLUC つきの TRPT・MAIN の TRACK の損失報告・DAPERT の APERT (gs と未比較)、Tkinter の Widget の値 (gs は `Widget[…]`、pysad は裸のシンボル)・最初の `Window[]` の親、`MEASURE`・`TRCOD` (先頭の MARK の位置だけ)、偏向磁石の本体の B∥ (B136)・B108 の残る 2.7%、ASTRID2 + MPW (K0≠0 の極) の RADINT と Emittance[] の差 (B115)。
- **v2 で意図的に gs と違うもの**: v2 は K64 のバグ・物理の誤りを直した動作なので結果が変わります ([`docs/28_v2_vs_k64.md`](docs/28_v2_vs_k64.md)。K64 側のバグは [`docs/30_sad_bug_report.md`](docs/30_sad_bug_report.md) の B 番号つきの一覧。B160 は誤りではなく K1 の暗黙の定義、B161 は CALC の行列の dk の不整合 (v2 は直してある)、B162 は Touschek の損失率の式の適用範囲 (v2 は Piwinski 型が既定))。新機能 (上の節) は互換モードによらず同じ動作です。`TouschekLifetime[INF, INF, nz]` の既定 (Piwinski 型。`Formula->"K64"` で K64 の表) と CALC の BEND の行列の dk (B161) は、v2 と k64 で結果が違います。gs と同じ結果が要るときは `PYSAD_COMPAT=k64`。
- **検証の限界**: 動作確認は基本的に自分で書いた SAD 台本に対してです。gs は KatsOide/SAD の `master` (2026-02-18) と同じ内容のソースを WSL でビルドしたもの (現在の `bin/gs` は 2026-10-19 ビルド) で、保存済みの参照値 (2026-10-14 など) と現在の gs の値が違うことがあります (SOL 内の四極 + RAD など。[`docs/history/00_RESUME.md`](docs/history/00_RESUME.md) §8)。

詳細は [`docs/31_unimplemented_and_unverified.md`](docs/31_unimplemented_and_unverified.md)・[`docs/28_v2_vs_k64.md`](docs/28_v2_vs_k64.md)・[`example/README.md`](example/README.md)・[`pysad/tests/script_tests/OUTPUTS.md`](pysad/tests/script_tests/OUTPUTS.md)。

## 検証

- 試験: `py -3.12 -m pytest pysad/tests -q -p no:cacheprovider --ignore=pysad/tests/script_tests/test_bend_feeddown.py --ignore=pysad/tests/script_tests/test_coord.py --ignore=pysad/tests/script_tests/test_sext_radiation.py` (`--ignore` する旧式の 3 本)。
  回帰ベンチ: リポジトリのルートから `QUICK=1 py -3.12 -u pysad/tests/regression_tests/run_regression.py` (遅い 4 本を省略。目安 約 7 分。省略しないと約 17 分。SAD の実行は不要)。
  説明は [`pysad/tests/README.md`](pysad/tests/README.md)・[`script_tests/README.md`](pysad/tests/script_tests/README.md)・[`regression_tests/README.md`](pysad/tests/regression_tests/README.md)。
  GUI 系 ([`test_plot.py`](pysad/tests/script_tests/test_plot.py)、[`test_tclbridge.py`](pysad/tests/script_tests/test_tclbridge.py)) は、試験の `conftest.py` が環境変数 `PYSAD_SAD_PACKAGES` の既定を同梱のコピー (`pysad/sad_copy/Packages`) にするので、環境変数なしでも走る (別の SAD の `Packages` を試すときだけ環境変数で指定。画面が無く `tkinter.Tk()` が作れないときは skip)。`PYSAD_SLOW=1` で遅い試験 (CSR MakeZL、約 7 分) も走る。
  回帰ベンチの基準結果 (`bench/*.result`) は、あらかじめ SAD (K64) で取って保存したもの。
  誤差入りラティスを使う [`test_elkern.py`](pysad/tests/script_tests/test_elkern.py) の 2 件は環境変数 `PYSAD_ERR_LATTICE` (SAD スクリプトのパス) を指定したときだけ走る (無ければ skip)。

## [`pysad/tests/`](pysad/tests/README.md) (試験)

`pysad/tests/` は 2 つに分かれる。[`script_tests/`](pysad/tests/script_tests/README.md) は機能ごとの自動試験 (ファイルごとの説明と件数は `script_tests/README.md`)。[`regression_tests/`](pysad/tests/regression_tests/README.md) は SAD (K64) の保存した基準結果との照合ベンチ 50 本。共有のラティスは `pysad/tests/kek-ls_v03_12.lat` (clone のリポジトリにだけある)。

全試験の件数と skip の内訳は「オリジナルの SAD (gs) との一致度」の節の表。参照は多くが SAD K64 (`gs`) の出力で、既存の試験は互換モード k64 で走る ([`conftest.py`](pysad/tests/script_tests/conftest.py) が既定を `k64` にする。v2 の動作の試験は `test_v2_*.py` で `v2` を明示)。試験ファイルは名前で分類できる: `test_v2_*`・`test_v2next_*` (v2 の動作)、`test_v23_*`〜`test_v26*` (版ごとの機能。周波数マップ・LMA・共鳴駆動項・ヘルプ・ラティスの読み書きなど)、要素・機能ごと (`test_wake*`・`test_beambeam*`・`test_csr*`・`test_sol_*`・`test_spin*`・`test_radlight*`・`test_plot*`・`test_tclbridge*` など)、notebook と Python 連携 (`test_notebook_magic.py`・`test_notebook_convenience.py`・`test_python_in_sad.py`)、同梱の SAD のコピー (`test_v250_bundled_sad_copy.py`)。

## [`docs/history/`](docs/history/) (作業履歴)

作業の経緯と照合の記録 (現状の説明は `docs/` の本体、ここには書かない)。全ファイルの一覧は [`INDEX.md`](docs/history/INDEX.md)。

| 文書 | 内容 |
|---|---|
| [`00_RESUME.md`](docs/history/00_RESUME.md) | 引き継ぎメモ (方針・構成・環境・現状・残課題・手順・落とし穴)。最初に読む。旧い版は `00_RESUME_20261121.md` |
| [`INDEX.md`](docs/history/INDEX.md) | `docs/history/` の全ファイルの索引 (先頭の見出しつき) |
| [`work_unimpl.md`](docs/history/work_unimpl.md) | 未実装要素の実装と、未解決の差 (最新) |
| `work_*.md` | 要素別・機能別の実装の経緯と照合 (WAKE・BEAMBEAM・GUI・解析微分・CALC6D・emit・幾何・Touschek・性能など) |
| `v2_*`・`v2next_*`・`v23_*`・`v24_*`・`B3xx_*`・`V250_*` | 版ごと・バグ番号ごとの作業の記録 (v2.0〜v2.5) |
| `*_history.md` | 各解説文書の履歴 (旧い番号の名前。対応は [`docs_renumbering.md`](docs/history/docs_renumbering.md)) |
| `*_merge_check.md`・`*_validation.md` | 文書の整理の照合の記録 |
| `sad_patch/` | 元の SAD の SIGSEGV を直す差分 |

## ライセンス

`LICENSE` は SAD の利用条件 (Copyright (c) 1986-2016, KEK Accelerator Laboratory。https://acc-physics.kek.jp/SAD/how-to-get-sources/licensing/ と K64 版の LICENSE に同じ文面) をそのまま置いたもので、文面は BSD 3 条項ライセンスと同じ。pysad は SAD の派生物として、この著作権表示と条件をそのまま適用する。
