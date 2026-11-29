# 引き継ぎメモ (pull した人と AI アシスタント向け)

最終更新: 2026-11-29 (v2.6.2 公開後。「未公開 (次の版)」の機能まで反映。§1〜§2・§7〜§9 の知識は 2026-11-16〜21 のものを、文書番号と場所だけ現状に直して残した。§3〜§6・§10 は作り直した。旧い版は `00_RESUME_20261121.md`)

このリポジトリを clone / pull して作業を始めるときに最初に読む文書。時系列の詳細ログは置かない。
AI アシスタント (Claude Code など) は、リポジトリ直下の `CLAUDE.md` からここに来る。`CLAUDE.md` は現状の要点 (版・試験・モジュール・方針)、この文書は経緯のある注意と手順、`CHANGELOG.md` は版ごとの変更、`docs/` は現状の解説、`docs/history/` は経緯と照合の記録 (索引は `docs/history/INDEX.md`)。
未対応・未翻訳・未解決の差の最新の一覧は `docs/history/work_unimpl.md` と `docs/31_unimplemented_and_unverified.md`。この文書の §6 はその要約 (2026-11-16 の時点)。

## 0. 文書中の記号

文書 (特に `docs/history/`) の `<repo>` はこのリポジトリのルート、`<SAD>` は K64 版 SAD のソースツリー (`src/`、`Packages/`、`bin/gs`、`Documents/` がある所)、`<work-…>` は作業者がローカルに持つ作業フォルダ (ベンチ、デバッグ用など) で、このリポジトリには含まれない。`bench_level*` などの名前は SAD の参照値付きベンチを指すが、リポジトリには入っていない。`local/wake/` なども作業者のローカルで、リポジトリには入っていない。

## 1. これは何か

pysad は加速器設計コード SAD (K64 版、https://github.com/KatsOide/SAD) の Python への翻訳 (v1 系は直訳。**v2 系 (現在) は K64 のバグを直した動作が既定**で、`PYSAD_COMPAT=k64` で K64 と同じ動作)。目的は、SAD のスクリプト (MAIN のラティス + FFS + SADScript) を
そのまま実行して、SAD と同じ数値を出すこと。一致の基準は SAD の印字精度 (1e-10〜1e-11)。物理を再導出せず、Fortran / C の式・分割数・反復順序・乱数の引き方を写す。
SAD の癖 (バグに見えるものも) は再現する (`docs/29_sad_quirks.md`)。SAD 自身のバグは再現せず `docs/30_sad_bug_report.md` (B01〜B162。2026-11-16 の時点では B1〜B62) に集める。

## 2. 方針 (作業者の指示。守ること)

- **翻訳の対象**: Fortran / C で書かれた物理計算は直接翻訳する。SADScript (`Packages/*.n`) は Python で書き直す (直訳ではない)。ただし GUI と、SAD の `Packages/*.n` のうち SADScript のまま動かせるもの (CorrectOrbit・MakeBump・D など) は、pysad のインタプリタでそのまま実行する (`docs/20_tcltk_gui.md`、`docs/06_sadscript_library.md`)。
  ファイル操作・リスト操作・描画は Python のライブラリ (open、list/numpy、matplotlib、tkinter) に任せ、翻訳しない (`docs/36_sadhelp_purpose_policy.md`)。
- **照合の基準**: 「物理量が SAD と有意に一致する」。1e-10 以下の雑音、表示の桁・空白、丸めカオス後の乱数 seed は追わない。検証の基準は SAD (WSL の gs) の出力。
- **SAD の参照先**: コマンドや関数の意味は CERN の SADHelp (https://hep-project-sad.web.cern.ch/SADHelp/SADHelp.html) か K64 版ソース同梱の `Documents/SADHelp.html`。
  KEK 公式サイトの SAD は別系統なので、ヘルプとしては参照しない (ライセンスの出典だけは KEK のページ)。数値の最終根拠は K64 版のソース (`src/*.f`、`src/*.c`、`Packages/*.n`)。
- **文書の書き方**: 解説文書 (`docs/*.md`) は履歴なしの現状のスナップショット。「最初 X だったが直した」のような経緯・日付付きの追記は `docs/history/` にだけ書く。
  未確認・限界・使った制約条件 (エネルギー、磁場、周長) は必ず書く。数値だけ引用しない。
- **版**: 成果物・html・ZIP は加算式で上書きしない。
- **計算資源**: 他の計算と同居することが多いので、長い実行は 1 本ずつ・最低優先度で。動作テストでは誤差の実現数・チューンサーベイの格子・DA の周回数を間引く。

## 3. 構成 (2026-11-29)

| 場所 | 内容 |
|---|---|
| `pysad/` | 本体。モジュールの地図は `docs/01_overview.md`、要点は `CLAUDE.md` の「主なモジュール」 |
| `pysad/tests/` | `script_tests/` (機能ごとの pytest。SAD (gs) から取った参照値を埋め込み、または `data_*.npz`) と `regression_tests/` (保存した SAD (K64) の基準結果との照合ベンチ 50 本)。説明は `pysad/tests/README.md` |
| `run_sad.py` | `py -3.12 run_sad.py lattice.sad script.sad` (SAD の `gs` と同じ引数、複数ファイルは連結) |
| `docs/` | 解説 (現状のスナップショット)。`01_overview.md` から。番号と主題の対応は `README.md` の「docs/」の節と `CLAUDE.md` |
| `docs/history/` | この文書、`work_*.md` (項目ごとの経緯・照合の記録)、版ごとの記録 (`v2_*`・`v2next_*`・`v23_*`・`v24x`・`v25`・`v26`…)、`*_history.md` (各文書の履歴)、`*_merge_check.md`・`*_validation.md` (文書の整理の照合)、`docs_renumbering.md` (旧い文書番号の対応)、`sad_patch/` (元の SAD の SIGSEGV を直す差分) |
| `example/` | SAD の機能・関数ごとの短い例と、実機に近い大きな例 (`example/README.md`)。notebook の例は `example/17_notebook/` |
| `physics_guide/` | 物理ガイド (式の導出。SAD ヘルプのハミルトニアンから転送行列・追跡まで) |
| `GUIDE.md`・`guide_images/` | はじめてのガイド (notebook にラティスとコマンドを貼って動かす) |
| `CHANGELOG.md` | 版ごとの変更。先頭の「未公開 (次の版)」が、まだ公開していない分 |
| `tools/` | 文書 (html・索引)・ヘルプのデータ・ラティス図などを作るスクリプト (`build_html.py`・`build_help_data.py` など) |
| `index.html`・`search.html`・`search_index.json`・`docs/*.html` | 文書の html 版 (`py -3.12 tools/build_html.py --changed` で作る生成物。手で編集しない) |

使わない旧モジュール: `pysad/ffs.py`, `matching.py`, `tracking.py`, `optics.py` (SAD 未照合の独自実装、非推奨)。新しいコードでは使わない。

## 4. 環境と実行 (2026-11-29)

- Python 3.12 (`py -3.12`) に numpy、scipy、numba、pytest。Python 3.9 でも `pip install` できる (一応確認した範囲。主な対象は 3.10 以降)。出力に日本語や記号が入るので `PYTHONIOENCODING=utf-8`。
- 試験の実行コマンド・現在の通しの件数・skip の内訳・遅い試験は `CLAUDE.md` の「要点」に書いてある (2947 通過・23 skip・失敗 0。2026-11-29)。回帰は `QUICK=1 py -3.12 -u pysad/tests/regression_tests/run_regression.py`。
  - GUI 系は `PYSAD_SAD_PACKAGES` が無くても、`script_tests/conftest.py` が同梱の SAD のコピーを既定にして走る。画面が無いと skip。評価器 (`sadscript.py` など) を変えたら、全試験と回帰を回す。
  - 全体実行では GUI 系が数回に 1 回、窓の更新待ちで失敗することがある (単独なら通る)。`test_plot.py::test_fitgaussian_plot_matches_gs` は回帰と同時だと PermissionError で落ちることがある。
  - 試験が走らせる SAD スクリプトと gs・pysad の画面表示は `pysad/tests/script_tests/scripts/`、対応表は `pysad/tests/script_tests/OUTPUTS.md` (`make_outputs_md.py` で作る。取り出し方は `docs/history/work_test_outputs.md`)。
  - `PYSAD_SLOW=1` で遅い試験 (CSR の MakeZL、約 7 分) も走る。
- notebook の機能 (`%%sad`・`sad.register`・`sad.zoom` など) の画面確認は、Notebook 6.4.3 + ipywidgets 7.6.3 (3.9 の環境) と JupyterLab 4.6.6 + ipywidgets 8.1.9 (3.12 の環境) で行った。試験は IPython・ipykernel・nbclient・ipywidgets・matplotlib が無いと、その分が skip する。
- SAD 本体 (参照値を新しく取るとき): K64 版をビルドした `bin/gs` が必要 (このリポジトリには含まない)。WSL で `gs file.sad > file.out`。ラティスとスクリプトは**1 ファイルに連結**して渡す
  (`gs lat script` の 2 引数は標準入力待ちで止まる)。`NPARA = 1;` を入れる。WSL の SAD は `draw` / `TkWait` で落ちる・止まるので、描画の行は外す。lattice 台本の先頭に `FFS;` を付けない (SADScript の台本は逆に必要)。
- 参照値は多くがテストに埋め込み済みなので、SAD 本体が無くても `pytest` は通る。SAD 本体が必要なのは、新しい機能を SAD と照合するときだけ。
- 元の SAD は SIGSEGV で落ちる場合が 3 つある (wake・SOL・tapert)。直す差分は `docs/history/sad_patch/wake_sigsegv_fixes.patch` (経緯は `work_wake.md`)。

## 5. 現状 (2026-11-29)

- **公開済み**: v2.6.2 (PyPI・GitHub)。v2.6.0 = pysad ヘルプ・notebook (`%%sad`)、v2.6.1 = 他のコードのラティスの読み書き (MAD-X・elegant・Ocelot・AT)、v2.6.2 = Python 3.9 対応。版ごとの内容は `CHANGELOG.md`。
- **未公開 (次の版。版の番号は未決)**: (1) SAD の台本から Python の関数を呼ぶ (`pysad/pyfunc.py`、`sad.register`・`PythonEval`・`sad.set`、`docs/38_sad_and_python.md`)。(2) notebook の便利機能 (`%%sad -q`・短い案内・`sad.table`・図のインライン表示・登録した関数の help と traceback・`pysad/widgets.py` の `sad.zoom`・`sad.explore`、`docs/12_pysad_api.md` §11b)。例は `example/17_notebook/`。
- **SAD (K64) との一致度**: 一致するもの・しないものの一覧は `README.md` の「オリジナルの SAD (gs) との一致度」と `docs/31_unimplemented_and_unverified.md`。2026-11-16〜21 の細かい現状は `00_RESUME_20261121.md` の §5・§5a。
- **未着手・未確認 (2026-11-29)**: VS Code・Colab での表示、実際の 3.9 のサーバでの画面確認、本物の pyepics・EPICS との接続、`Return[]`・`Catch[]`・`Hold` 系と登録した関数の組み合わせ、`strict` の例外モード、plotly 版の `sad.zoom` (マウスでの拡大縮小)、VS Code の色分け拡張。EPICS の包み (`CaGet`・`CaPut` の Python 版) は保留。
- **公開の手順**: 版の番号を決める → `pyproject.toml`・`pysad/__init__.py`・`CHANGELOG.md`・`CLAUDE.md`・`README.md` の版を更新 → 全試験と回帰 → コミット・タグ・push → 配布物 (wheel・sdist) の作成 → PyPI へのアップロードと GitHub のリリースは、ユーザーが行う (認証情報は入力しない。`twine upload` は `RELEASE_NOTES.md` を除き、wheel・sdist のファイル名を明示する)。

## 6. 残課題 (2026-11-29)

最新・詳細の一覧は **`docs/31_unimplemented_and_unverified.md`** (§1 未翻訳、§2 一部未対応、§3 未確認、§4 既知の差、§5 gs 側の問題) と `docs/history/work_unimpl.md`。2026-11-16 時点の旧い残課題 (BEND の F1・FRINGE + RAD、`pm1.sad` の NaN など) は、その後ほとんど解決している。旧版 `00_RESUME_20261121.md` の §6 は現行の根拠にしない。

2026-11-29 に、docs/31 から拾った主な未対応・未確認 (スピンは省く):

- **曲がる `MULT` (ANGLE≠0)**: 追跡・Twiss・Emittance[] が `VOLT` (RF)・`F1`・`TAPER`・スキュー双極 `SK0`・`L=0` で `NotImplementedError`。Twiss・Emittance[] の `FB1`/`FB2` (`tblfre`) と、追跡の光子 (PHOTONS) も未対応。`DROTATE≠0` の Emittance[] は ε が 5e-6 ずれる。`K0` + `DX DY` + `ROTATE` を同時に与えたリングの Emittance[] は gs と一致しない (docs/19 §4)。
- **CALC の解析行列**: `MULT`・`ANGLE=0` の BEND・`F1` 付き BEND・`DROTATE≠0` の BEND・空洞は数値微分 (eps=1e-7)。RADINT は `MULT`・SOL を積分に入れない (表示は出る)。
- **SOL 領域内の `BEND`・`MULT`・`CAVI`・`APERT`**: k64 は未対応 (v2 は実装。gs と比べていない)。
- **空間電荷**: 追跡では QUAD・BEND の中の SPAC、複数バンチ、MAIN の TRACK・DA が未対応 (現状のコードでの再確認は未実施)。
- **v2 の機能の多く** (MEASURE・TRCOD など) は、gs が動かない・K64 が誤っているので、gs と比べていない。
- **gs 側の問題**で比べられないもの: SOL (BZ≠0) 領域内の四極 + RAD (B68)、領域内の BEND (B69) など (docs/31 §5)。現在の gs と保存済みの参照 (bench_level9) の値が違う (§8)。
- **notebook・Python 連携**: VS Code・Colab・実際のサーバでの画面、本物の EPICS・pyepics、`Return[]`・`Catch[]`・`Hold` 系との組み合わせは未確認 (docs/31 §9.7)。
- 保留: EPICS の包み (`CaGet`・`CaPut` の Python 版)、VS Code の色分け、plotly 版の `sad.zoom`。

## 7. 新しい機能を足す・直すときの手順

1. 新しく書く前に、該当の `docs/NN_*.md` を読み、既存のコードをコピーして直す。
2. SAD のソース (`src/*.f`、`src/*.c`、`Packages/*.n`) で、実際に通るルーチンを特定する (itfunaloc、`word=='…'`、`REGn("Name")` で登録を辿る。ビルドに使われるファイルは `mk/sad.obj.mk` で確かめる。例: BEAMBEAM は `bbstrhl.f` で `bb.f` は未使用)。
3. 式・分割数・反復順序・乱数の引き方を Python に写す。数値微分や厳密な式への置き換えをしない (SAD の解析行列は厳密微分と 2e-8 ずれる)。
4. 小さなラティス (7 セル + RFC 程度) と短い SAD スクリプトを書き、SAD の `gs` で実行して pysad の出力と照合する。差が出たら SAD のソースに戻る。gs が SIGSEGV で落ちる・何も出さない場合 (B35、B42) は原因を特定して記録する。
5. 照合したケースを `pysad/tests/` に参照値付きで足す。GUI 系の試験は `PYSAD_SAD_PACKAGES` を設定して回す。
6. 文書: 解説文書の主題の節に現状として書く (未確認と限界、使った条件も)。SAD の癖は `docs/29_sad_quirks.md` に、SAD の誤りは `docs/30_sad_bug_report.md` に番号付きで足す。経緯と照合の記録は `docs/history/work_*.md` に書く。
7. 未実装のものを黙ってドリフトや 0 にしない。`SADError` / `NotImplementedError` で拒否する (過去に COORD・TCAVI・UND・BEAMBEAM は黙ってドリフトに、SOL は無視されて結合 0 になっていた)。

## 8. 落とし穴

- SAD の FFS の `ON` / `OFF` は FFS 内では無効 (`INTRA;` / `NOINTRA;` と書く)。EMIT コマンドは GAUSS を立てる。SADScript の `1GEV` は SAD では `1*GEV` (=1)、pysad は単位として読む (意図的な拡張)。
- FFS[] の中のコマンドがエラーを出すと最上位の文 (Do など) が打ち切られる。LINE[…]= の未定義要素も同じ (`docs/29_sad_quirks.md` C25)。
- qcod が溢れても SAD は止まらず壊れた値で続行する。pysad は直前の値か NaN (C26)。
- 乱数: 既定の "SAD" 乱数 (合同法 + Box–Muller) を int64 で写してある。FLUC は要素外側・粒子内側の順に引く。損失周の最終 seed はカオスで一致しない。
- INTRA ON の EMIT 報告は 2 段 (零電流 → Touschek の表 → IBS 込み)、PBUNCH の既定は 1e10 (A40, A41)。
- 4D の CALC では空洞はドリフト、TRPT かつ RFSW のときだけ加速する。TRPT の放射は ndivrad が 10 倍 (tffs.f。四極の分割 gs 4)。
- 数値の丸めに強く依存する比較 (ゼロ同然の値、1e-17 など) は一致を求めない。
- **gs のビルドと保存済み参照の食い違い (2026-11-16)**: 現在の `bin/gs` は 2026-10-19 ビルドで、10-14 に保存した参照 (bench_level9 など) と同じ入力で別の値を返すことがある (SOL BZ≠0 内の四極 + RAD の追跡: S R T1 P1 の x が -.0027867898 から -.0014539780)。pysad は保存した参照と一致し、現在の gs とは合わない。保存した参照と現在の gs のどちらが正しいかは、11/16 夜の調査で現在の gs の疑いが強い (SOL 領域内の四極の力が入らない。未確定)。参照を新しく取るときは gs のビルド日付を記録し、保存済みの参照と食い違ったら、NORAD など差の出ない条件で両方が一致するかをまず見る。
- 初期の MOMENTUM は 30 GeV (K64 initb1.f)。以前の文書は 1 GeV と書いていた。エネルギーを書かないスクリプトでは効く。
- SOL (BOUND≠0) の長さは K64 では周長 (周回周波数・空洞の位相・MomentumCompaction・偏極時間) に入らない。`emit6d._emit_circ` と追跡の `circ` が同じ扱いにしてある。
- GEO のない SOL では K64 の S 座標が途切れ、周長が狂う (MomentumCompaction が 100 倍、偏極時間が約半分)。pysad は GEO を見ないので影響を受けず、再現しない。
- クラスのメンバーでない名前の `obj@name[...]` は式のまま (gs に合わせた)。`MessageName` の `f::usage` の形は一致、関数形は不一致。
- RADLIGHT の軌道: K64 は BEND の中を記録せず、横方向の座標も入れない。`example.oide.sad` の流れ (B を ANGLE 0 の STEER にする) でないと意味のある場にならない (`docs/18_radlight.md`)。
- **gs は開けない OpenRead で入力行を打ち切る**: ファイルが無いと gs はメッセージを出して、その行の残りを捨てる (`Read[h,…]`・`Close[h]` は wrongtype)。pysad も同じにしてある (FileNotFoundError で落とさない)。
- **l_track=0 の最初の tapert**: K64 の tapert は落とす印に `kptbl(i,4)=l_track` を書く。l_track はセッション最初の TrackParticles では 0 (CALC をしても変わらない) なので、最初の要素では粒子が落ちず (座標は 3·LOSSAMPL に頭打ち)、後の tapert で落ちる。2 回目の TrackParticles からは最初の要素で落ちる。pysad は `TrackRun.l_track0` で再現。同じセッションで比べるときは、gs の何回目の呼び出しかを揃える (B33)。
- RAD=1 は「その要素は放射しない」(K64 の仕様、B29 はバグではない: `krad = (RAD_QUAD==0) .and. al/=0`)。MON・MCOD・TCOD のコマンドは K64 に無い。
- 元の gs は、SOL 領域始点の wake、光学の片方だけの表、TRPT で最初から LOSSAMPL の外の粒子、で SIGSEGV (`sad_patch`)。「SOL 領域内で粒子が落ちると SIGSEGV」は誤りだった (LOSSAMPL が初期振幅より小さかっただけ)。
- TrackParticles の第 2 引数は終点の要素番号 (周回数ではない)。呼び出し形式: `TrackParticles[{loc, {{x..},{px..},{y..},{py..},{z..},{dp..},{flg..}}}, 終点, 始点, 終点]`。POL のスピン追跡では 9〜11 列。
- 文字化け: WSL の heredoc 内の python は `\` などが壊れる。ファイルに書く。gs に `Total` は無い (`Plus@@`)。
- **(2026-11-29 に足した注意)** リポジトリのフォルダ名に空白がある (`Claude outputs`)。pytest の引数のファイルは、フルパスでなく相対パスで渡す (空白で分かれて「file or directory not found」になる)。
- 台本の `Python[...]` は、SAD 自身の `Tkinter.n` が定義している名前と衝突するので、式の評価は `PythonEval["式"]` にした。登録する Python の関数の名前は、英字で始まる英数字だけ (`_` は不可)、SAD が持つ名前 (`Print` など) は `override=True` でない限り拒否。
- CALC のチューンには約 1e-8 の雑音がある。割線法などの収束の許容を 1e-9 にすると飛ぶ (例は 1e-6)。
- 要素の名前は、同じ名前が複数あるときだけ `.1`・`.2` が付く (SAD の決まり)。1 つだけの要素 (`QFX`・`ORIGIN`) に `.1` を付けると見つからない (`sad.zoom` は似た名前を添えたエラーを出す)。
- 文書・例・コード・試験に、実在の EPICS のレコード名 (PV 名) を書かない。偽の `DEMO:` の名前を使う。
- PyPI へのアップロード (`twine upload`) は、`dist/*` ではなく wheel と sdist のファイル名を明示する (`RELEASE_NOTES.md` が混ざると失敗する)。アップロードと GitHub のリリースはユーザーが行う。
- 生成物の html は、各 md と同じフォルダの同名の `.html`。md を直したら `py -3.12 tools/build_html.py --changed` で作り直す。手で編集しない (`tools/README.md`)。

## 9. リポジトリの扱い

- 追跡するのは `pysad/`、`docs/`、`example/`、`physics_guide/`、`tools/`、`guide_images/`、`run_sad.py`、`README.md`・`GUIDE.md`・`CHANGELOG.md`・`CLAUDE.md` と、その html、`LICENSE`、`pyproject.toml`・`setup.py`・`MANIFEST.in`、`.gitignore`。作業用の出力・中間ファイル・`local/` は含めない。`pysad/sad_copy/` は SAD からのコピーで、中身を変えない。
- ライセンスは SAD 同梱の LICENSE と同じ文面 (Copyright (c) 1986-2016, KEK Accelerator Laboratory)。pysad は SAD の派生物としてこの条件に従う。

## 10. 履歴文書 (`docs/history/`) の索引

全ファイルの一覧 (先頭の見出しつき) は **`docs/history/INDEX.md`**。主なまとまり:

- **版ごと**: `v2_changes_*.md` (v2.0.0)、`v2next_*` (v2.1.0・v2.2.0)、`v23_*` (v2.3.0)、v2.4 系・v2.5 系・v2.6 系は `CHANGELOG.md` と、`B3xx_*.md`・`V250_*.md`・`v24*`・`v25*`・`v26*` の個別の記録。
- **作業ごと**: `work_*.md` (要素別・機能別の経緯と照合。最新は `work_unimpl.md`・`work_session_20261116.md`・`work_example_fixes_20261117.md`)、`review_notes.md`。
- **各文書の履歴**: `<文書名>_history.md` (旧い番号の名前のものがある。対応は `docs_renumbering.md`)、`CLAUDE_history.md`・`README_history.md`。
- **文書の整理の記録**: `*_merge_check.md`・`*_validation.md`。
- **SAD への差分**: `sad_patch/`。
