# SADHelp (1.4.4.2k64 Updated: 10/19/2026) の項目の目的別分類と翻訳方針

**この文書で分かること**: SADHelp の各項目を目的別 (物理計算、マッチング、ファイル・入出力、GUI・描画など) に分類し、pysad での扱い方針 (直接翻訳、Python で書き直し、Python のライブラリで代替) を示す。
**前提**: 項目の一覧は docs/34_sad_help_index.md、実装状況は docs/35_pysad_vs_sadhelp.md。
**読む順**: 先頭の方針の一覧 → 自分の関心のある分類の表 → 末尾の補足。

最終更新: 2026-12-03 (pysad の列の旧い注記を docs/35 と同じに直した。ほかの pysad の列は 2026-11-16 の照合のまま。現状のスナップショット。pysad の列は docs/35_pysad_vs_sadhelp.md の 2026-11-16 の照合による。RENUMBER・ElementValues の 2 行は手で直してある。MEASURE・Fork・OpenShared・Shared・SharedSize・System の行と「現状の補足」は v2 の実装に合わせている)

ユーザー方針 (2026-11-06): **直接翻訳するのは、ソースが Fortran/C で内容が物理計算のもの**。**ソースが .n のものは Python で書き直す** (直訳ではない)。**ファイル操作・リスト操作・GUI・描画は Python のライブラリ (open, list/numpy, matplotlib 等) に置き換える**ので翻訳対象外 (必要なら Python で書き直す)。

分類と SAD 側・pysad の列は docs/35_pysad_vs_sadhelp.md と同じ機械照合 (生成: `perf_work/sadhelp_purpose.py`、分類は手で割り当て)。

**「方針」の列の読み方**: 「方針」の列と件数の表 (方針別) は、2026-11-06 の分類のままで、今の扱いと違う行がある。今は、SAD のパッケージ (`Packages/*.n`。`OptimizeOptics`・`CorrectOrbit`・`CSR.n`・Plot 系・GUI など) は Python で書き直さず、SAD 自身の `.n` を pysad のインタプリタで解釈して動かす (docs/06_sadscript_library.md、docs/20_tcltk_gui.md)。各行の今の扱いは「pysad」の列に書いてある: 「方針」の列が「Python で書き直し (.n)」でも、「pysad」の列が「SAD の … を pysad のインタプリタで動かす」となっている行は、解釈で動かしている。

## 方針の一覧

| 分類 | 方針 | 具体的に |
|---|---|---|
| 物理計算 (26) | 直接翻訳 | Fortran/C の式・分割・反復順序を写す (pysad の本体)。ソースが .n のものは Python で書き直す |
| マッチング・最適化の仕組み (21) | 直接翻訳 | tffsmatch/tffscalc/qdcell の直訳 (フックの呼び出しを含む)。.n のもの (OptimizeOptics, DownhillSimplex) は Python で書き直す |
| 要素・ビームラインの操作 (7) | Python で書き直し | pysad のデータ構造 (Element, Lattice, Env) の上で同じ意味になるよう書く。直訳ではない |
| 乱数 (6) | 直接翻訳 | FLUC の照合に SAD と同じ乱数列が要るので C (tfRandom_.c) を写す (sadrandom.py) |
| 数値計算・フィット (6) | Python ライブラリで代替 | numpy/scipy (curve_fit, integrate, interpolate, optimize) に置き換える。翻訳対象外、必要なら Python で書き直す |
| リスト・関数型 (言語機能) (21) | Python で書き直し (インタプリタ) | SADScript を走らせるために sadscript.py が Python のリスト演算で実装する。pysad を Python から直接使うときは list/numpy |
| 文字列・式 (言語機能) (13) | Python で書き直し (インタプリタ) | sadscript.py が Python の str で実装。直接使うときは str |
| ファイル・入出力 (15) | Python ライブラリで代替 | open/print/csv/json に置き換える。翻訳対象外 (OpenRead の失敗の扱いは gs に合わせた: 開けなければ入力行を打ち切る。11-16) |
| GUI・描画 (14) | Python ライブラリで代替 | 2026-11-06 の方針は matplotlib への置き換え。**現状 (2026-11-16) は例外**: GUI (Tkinter.n・KBFrame.n など) と描画 (ListPlot・Plot・OpticsPlot など) は SAD 自身の .n を pysad のインタプリタで解釈し、tkinter に表示する (docs/20・21)。matplotlib の描画 (`plot_optics.py`) は別に残る |
| システム・プロセス・並列 (7) | Python ライブラリで代替 | subprocess / multiprocessing / tempfile に置き換える。翻訳対象外 |
| ユーティリティ (時刻・計測・デバッグ) (5) | Python ライブラリで代替 | time / datetime / logging に置き換える。翻訳対象外 |
| 表示 (表・一覧) (9) | Python で書き直し | DISP/TYPE のように SAD と同じ文字列を出すものは照合のため書き直す。それ以外 (SHOW, STATUS, MATRIX 等) は ffsextra.py に実装 (docs/04) |
| 制御・入出力 (FFS コマンド) (19) | Python ライブラリで代替 | 入力の切り替え・停止・中断は Python の制御構造とファイル操作で置き換える。翻訳対象外 |
| 要素編集・変数 (FFS コマンド) (12) | Python で書き直し | FREE/FIX/SAVE/RESET/COUPLE 等は pysad の要素値の仕組みで書く |
| 誤差 (FFS コマンド) (1) | 直接翻訳 | terror.f の乱数の引き方まで写す (照合済み) |
| FFS フラグ・物理パラメータ (変数) (30) | 直接翻訳 | tfsetparam/tffsa が読む意味のとおりに使う |
| 表示・書式 (変数) (4) | Python で書き直し | `$FORM`/PageWidth/TITLE/CASE は出力の書式。照合に要る `$FORM`/PageWidth は書き直し済み、描画用は対象外 |
| フック・特殊 (変数) (6) | 直接翻訳 | FitFunction/MatchingAmplitude/InitialOrbits/OpticsProlog 等は SAD が評価する仕組みごと写す |

## 件数 (方針別)

| 方針 | 項目数 | うち pysad 実装・参照あり |
|---|---|---|
| Python ライブラリで代替 | 66 | 57 |
| Python で書き直し | 32 | 29 |
| 直接翻訳 | 77 | 73 |
| Python で書き直し (インタプリタ) | 34 | 33 |
| Python で書き直し (.n) | 13 | 13 |

## 物理計算 (26) — 方針: 直接翻訳

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| コマンド | `BEAMSIZE(BEAM)` | Fortran tffsa.f | 実装 | 直接翻訳 |
| コマンド | `CALCULATE(CAL)` | Fortran tffsa.f | 実装 | 直接翻訳 |
| コマンド | `CHROMATICITY(CHRO)` | Fortran tffsa.f | 実装 | 直接翻訳 |
| コマンド | `EMITTANCE(EMIT)` | Fortran tffsa.f | 実装 | 直接翻訳 |
| コマンド | `MEASURE(MEA)` | Fortran tffsa.f | v2 モードで実装 ([`pysad/measure.py`](../pysad/measure.py)。K64 のソースの読み。受け取ったままの gs は無出力 (B42)。呼び出しを直したビルドの gs とは、統計のブロックが表示の全桁で一致。先頭の MARK の DP を使う。docs/03)。k64 モードは、先頭の MARK の位置の MEASURE だけ実装 (gs と統計が 4 桁一致。それ以外の位置は警告して無視。docs/31 §1a) | 直接翻訳 |
| コマンド | `ORG` | Fortran tffsa.f | 実装 | 直接翻訳 |
| コマンド | `RADINT` | Fortran tffsa.f | 実装 | 直接翻訳 |
| 関数 | `AccelerateParticles` | .n dapert.n | 実装 | Python で書き直し (.n) |
| 関数 | `BeamMatrix` | .n Optics.n | 実装 | Python で書き直し (.n) |
| 関数 | `DynamicApertureSurvey` | .n dapert.n | 実装 | Python で書き直し (.n) |
| 関数 | `Emittance` | .n emit.n | 実装 | Python で書き直し (.n) |
| 関数 | `ExternalMap` | .n init.n | 実装 (MAP 要素が呼ぶユーザー定義のフック `ExternalMap["TRACK"/"EMIT"/"OPTICS"]` を pysad が評価。docs/19) | Python で書き直し (.n) |
| 関数 | `GaussianCoulomb` | Fortran tfinitn.f | 実装 (`GaussianCoulombFitted`・`GaussianCoulombU` も。pysad/gausscoul.py、docs/06) | 直接翻訳 |
| 関数 | `GeoBase` | .n Optics.n | 実装 | Python で書き直し (.n) |
| 関数 | `LINE` | Fortran tfinitn.f; .n OpticsPlot.n,OpticsPlot_230724a.n,correction.n,… | 実装 | 直接翻訳 |
| 関数 | `OrbitGeo` | .n Optics.n | 実装 | Python で書き直し (.n) |
| 関数 | `RadiationField` | Fortran tfinitn.f | 実装 (pysad/radfield.py。k64 は BEND の中を記録しない K64 の仕様のまま、v2 は BEND の中も記録する (B65)。gs の RadiationField は SIGSEGV (docs/30 B49) なので、値の照合は等速運動の場・Liénard-Wiechert の数値との比較と、`tlcalc` の 1 行を直した gs との 1 例 (1e-6)。docs/18) | 直接翻訳 |
| 関数 | `RadiationSpectrum` | Fortran tfinitn.f | 実装 (pysad/radfield.py。docs/18) | 直接翻訳 |
| 関数 | `SurvivedParticles` | Fortran tfinitn.f | 実装 | 直接翻訳 |
| 関数 | `SymplecticJ` | .n emit.n | 実装 | Python で書き直し (.n) |
| 関数 | `SynchroBetaEmittance` | .n emit.n | 実装 (pysad/synchrobeta.py。gs と相対 1e-5、24 セルの平面リング + CAVI で emitx が 1.4e-7〜1.4e-6。24 セル FODO + skew 四極の結合のあるリングは gs と 7 桁一致。大きなリング A で Emittance[] と 40 倍違うのは K64 の式の誤り (B128)。v2 は直してあり、k64 は K64 のまま。組み込みの登録ではなく emit.n の呼び出しを置き換える) | Python で書き直し (.n) |
| 関数 | `TouschekLifetime` | .n emit.n | 実装 | Python で書き直し (.n) |
| 関数 | `TrackParticles` | Fortran tfinitn.f | 実装 (POL かつ RAD ON でスピン追跡、RADLIGHT で `{結果, 軌道{t,x,y,z}}` を返す。docs/16) | 直接翻訳 |
| 関数 | `TransferMatrix` | .n Optics.n | 実装 (Optics.n の TransferMatrix・BeamMatrix・NormalCoordinates・OrbitGeo が gs と表示桁で一致。gs は 1e-16 の雑音の要素を出し pysad は 0。11-16) | Python で書き直し (.n) |
| 関数 | `Twiss` | Fortran tfinitn.f; .n correction.n,corutility.n,optimize.n | 実装 | 直接翻訳 |
| 関数 | `WakeFunction` | Fortran txwake.f, tffswake.f | 実装 (ユーザー定義の表 `WakeFunction[Longitudinal/Transverse, 要素名]` を pysad が読み、ウェイク追跡と WAKEOPT に使う。docs/13) | 直接翻訳 |

## マッチング・最適化の仕組み (21) — 方針: 直接翻訳

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| コマンド | `FIT` | Fortran tffsa.f | 実装 | 直接翻訳 |
| コマンド | `FITPOINTS(FITP)` | Fortran tffsa.f | 実装 | 直接翻訳 |
| コマンド | `FIX` | Fortran tffsa.f | 実装 | 直接翻訳 |
| コマンド | `FREE` | Fortran tffsa.f | 実装 | 直接翻訳 |
| コマンド | `GO` | Fortran tffsa.f | 実装 | 直接翻訳 |
| コマンド | `REJECT(REJ)` | Fortran tffsa.f | 実装 | 直接翻訳 |
| 関数 | `FFS` | Fortran tfinitn.f | 実装 | 直接翻訳 |
| 関数 | `FFS$SHOW` | Fortran tfinitn.f | 実装 | 直接翻訳 |
| 関数 | `FitValue` | Fortran? qdcell.f,tdfun.f,tffsa.f | 実装 (ユーザー定義のフック (tfgetfitval) を pysad が呼ぶ) | 直接翻訳 |
| 関数 | `FitWeight` | Fortran? tffscalc.f | 実装 (ユーザー定義のフック (twfit) を pysad が呼ぶ) | 直接翻訳 |
| 関数 | `OptimizeOptics` | .n optimize.n | 実装 (SAD の optimize.n を pysad のインタプリタで動かす。K1・チューンは gs と 1e-10。docs/06) | Python で書き直し (.n) |
| 関数 | `VariableRange` | Fortran? tffsmatch.f,tfvars.f | 実装 (ユーザー定義のフック (tffsvarfun) を pysad が呼ぶ) | 直接翻訳 |
| 関数 | `VariableWeight` | Fortran? tffsmatch.f | 実装 (ユーザー定義のフック (tffsvarfun) を pysad が呼ぶ) | 直接翻訳 |
| 関数 | `DownhillSimplex` | .n optimize.n | 実装 | Python で書き直し (.n) |
| 変数 | `CONVERGENCE` | Fortran tffsa.f,tffsmatch.f | 参照あり (ffscmd.py, ffsextra.py) | 直接翻訳 |
| 変数 | `ExponentOfResidual` | Fortran tffsa.f,tffsmatch.f | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `FFS$NumericalDerivative` | Fortran tffsmatch.f | 参照あり (ffscmd.py, sadscript.py) | 直接翻訳 |
| 変数 | `MatchingResidual` | Fortran tffscalc.f | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `NetResidual` | Fortran tffscalc.f | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `OffMomentumWeight` | Fortran tffsmatch.f | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `UnstableLevel` | Fortran tffscalc.f | 参照あり (ffscmd.py) | 直接翻訳 |

## 要素・ビームラインの操作 (7) — 方針: Python で書き直し

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| 関数 | `Element` | .n element.n | 実装 | Python で書き直し |
| 関数 | `SetElement` | .n element.n | 実装 | Python で書き直し |
| 関数 (言語機能の章) | `BeamLine` | Fortran (tfinitn.f) | 実装 | Python で書き直し |
| 関数 (言語機能の章) | `BeamLineName` | Fortran (tfinitn.f) | 実装 | Python で書き直し |
| 関数 (言語機能の章) | `ExtractBeamLine` | Fortran (tfinitn.f) | 実装 | Python で書き直し |
| 関数 (言語機能の章) | `PrintBeamLine` | Fortran (tfinitn.f) | 実装 | Python で書き直し |
| 関数 (言語機能の章) | `WriteBeamLine` | Fortran (tfinitn.f) | 実装 | Python で書き直し |

## 乱数 (6) — 方針: 直接翻訳

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| コマンド | `SEED` | Fortran? initb1.f,tfinitn.f | 未対応 (K64 でも obsolete。docs/04) | 直接翻訳 |
| 関数 | `Random` | C tfRandom_.c | 実装 | 直接翻訳 |
| 関数 | `GaussRandom` | C tfRandom_.c | 実装 | 直接翻訳 |
| 関数 | `ParabolaRandom` | C tfRandom_.c | 実装 | 直接翻訳 |
| 関数 | `SeedRandom` | C tfRandom_.c | 実装 | 直接翻訳 |
| 関数 | `ListRandom` | C tfRandom_.c | 実装 (限定: `{"SAD"}` を返すだけ) | 直接翻訳 |

## 数値計算・フィット (6) — 方針: Python ライブラリで代替

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| 関数 | `Fit` | .n Fit.n | 実装 (pysad/fitroot.py。導関数は数値微分。docs/06) | Python ライブラリで代替 |
| 関数 | `FitEmit` | .n Fit.n | 実装 | Python ライブラリで代替 |
| 関数 | `FitGaussian` | .n Fit.n | 実装 | Python ライブラリで代替 |
| 関数 | `NIntegrate` | .n D.n,OpticsPlot_230724b.n | 実装 | Python ライブラリで代替 |
| 関数 | `PolynomialFit` | .n Fit.n | 実装 (SAD の Fit.n の定義を評価し、内部で `PolynomialFit$numpy`。xa=0 のとき xl=1 になる SAD の癖もそのまま) | Python ライブラリで代替 |
| 関数 | `Spline` | .n D.n,OpticsPlot_230724b.n | 実装 (自然スプライン・`Spline[data,0,0]` の形が gs と全桁一致。後者は gs も pysad も未評価のまま。11-16) | Python ライブラリで代替 |

## リスト・関数型 (言語機能) (21) — 方針: Python で書き直し (インタプリタ)

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| 関数 | `Apply` | Fortran tfinitn.f | 実装 | Python で書き直し (インタプリタ) |
| 関数 | `Cases` | Fortran tfinitn.f | 実装 | Python で書き直し (インタプリタ) |
| 関数 | `DeleteCases` | Fortran tfinitn.f | 実装 | Python で書き直し (インタプリタ) |
| 関数 | `Difference` | Fortran tfinitn.f | 実装 | Python で書き直し (インタプリタ) |
| 関数 | `FixedPoint` | .n Misc.n | 実装 | Python で書き直し (インタプリタ) |
| 関数 | `FixedPointList` | .n Misc.n | 実装 | Python で書き直し (インタプリタ) |
| 関数 | `Map` | Fortran tfinitn.f; .n correction.n | 実装 | Python で書き直し (インタプリタ) |
| 関数 | `MapThread` | Fortran tfinitn.f; .n Canvas.n,bump.n | 実装 | Python で書き直し (インタプリタ) |
| 関数 | `Position` | Fortran tfinitn.f; .n functions.n | 実装 | Python で書き直し (インタプリタ) |
| 関数 | `Scan` | Fortran tfinitn.f; .n Canvas.n,Canvas3D.n,CheckEntryList.n,… | 実装 (Sort[list, Greater] と共に gs と全桁一致。11-16) | Python で書き直し (インタプリタ) |
| 関数 | `ScanThread` | Fortran tfinitn.f; .n correction.n | 実装 | Python で書き直し (インタプリタ) |
| 関数 | `SelectCases` | Fortran tfinitn.f | 実装 | Python で書き直し (インタプリタ) |
| 関数 | `SwitchCases` | Fortran tfinitn.f | 実装 | Python で書き直し (インタプリタ) |
| 関数 | `Thread` | Fortran tfinitn.f | 実装 | Python で書き直し (インタプリタ) |
| 関数 | `Class` | .n Class.n | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `Extract` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `Head` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `Length` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `List` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `Part` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `MatchQ` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |

## 文字列・式 (言語機能) (13) — 方針: Python で書き直し (インタプリタ)

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| 関数 (言語機能の章) | `FromCharacterCode` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `StringFill` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `StringJoin` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `StringLength` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `StringMatchQ` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `StringPart` | Fortran (tfinitn.f) | 未対応 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `StringPosition` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `StringReplace` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `StringTrim` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `Symbol` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `ToCharacterCode` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `ToExpression` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |
| 関数 (言語機能の章) | `ToString` | Fortran (tfinitn.f) | 実装 | Python で書き直し (インタプリタ) |

## ファイル・入出力 (15) — 方針: Python ライブラリで代替

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| 関数 | `$FORM` | .n KBFrame.n,KBMainFrame.n,Plots.n,… | 文字列参照あり | Python ライブラリで代替 |
| 関数 | `$Input` | .n init.n | 文字列参照あり | Python ライブラリで代替 |
| 関数 | `$Output` | .n init.n | 文字列参照あり | Python ライブラリで代替 |
| 関数 | `Close` | .n KBFrame.n,init.n | 実装 | Python ライブラリで代替 |
| 関数 | `OpenAppend` | Fortran tfinitn.f | 実装 | Python ライブラリで代替 |
| 関数 | `OpenRead` | Fortran tfinitn.f | 実装 (開けないファイルでは gs と同じに入力行を打ち切る。11-16) | Python ライブラリで代替 |
| 関数 | `OpenWrite` | Fortran tfinitn.f | 実装 | Python ライブラリで代替 |
| 関数 | `PageWidth` | .n latex.n | 文字列参照あり | Python ライブラリで代替 |
| 関数 | `Print` | Fortran tfinitn.f; .n Class.n | 実装 | Python ライブラリで代替 |
| 関数 | `Read` | Fortran tfinitn.f | 実装 (型は gs に合わせた。docs/06) | Python ライブラリで代替 |
| 関数 | `ReadString` | Fortran tfinitn.f | 実装 | Python ライブラリで代替 |
| 関数 | `StandardForm` | Fortran tfinitn.f; .n KBMainFrame.n | 実装 (sadscript.py。HoldAll の表示形) | Python ライブラリで代替 |
| 関数 | `StringToStream` | Fortran tfinitn.f | 実装 | Python ライブラリで代替 |
| 関数 | `Write` | Fortran tfinitn.f | 実装 | Python ライブラリで代替 |
| 関数 | `WriteString` | Fortran tfinitn.f | 実装 | Python ライブラリで代替 |

## GUI・描画 (14) — 方針: Python ライブラリで代替

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| コマンド | `DRAW` | Fortran tffsa.f | 実装 (v2.4.1 から。matplotlib で描く: `pysad/draw_mpl.py`。`DRAW [r1 [r2]] BX BY & EX LAT;`。docs/21) | Python ライブラリで代替 |
| 関数 | `BeamPlot` | .n OpticsPlot.n,OpticsPlot_230724a.n | .n は読み込めるが gs との比較はしていない (未確認。docs/21) | Python ライブラリで代替 |
| 関数 | `ColumnPlot` | .n Plots.n | .n は読み込めるが動作は未確認 | Python ライブラリで代替 |
| 関数 | `FitPlot` | .n Plots.n | 実装 (SAD の .n を動かし tkinter に描く。43 項目。当てはめの値は 1e-8 相対。docs/21) | Python ライブラリで代替 |
| 関数 | `GeometryPlot` | .n GeometryPlot.n | 実装 (SAD の .n を動かし tkinter に描く。線 74・多角形 37 が gs と一致。docs/21) | Python ライブラリで代替 |
| 関数 | `HistoPlot` | .n Plots.n | 実装 (SAD の .n を動かし tkinter に描く。38 項目が全部一致。docs/21) | Python ライブラリで代替 |
| 関数 | `LaTeX` | .n latex.n | 未確認 (`$HaveLaTeX` は gs と同じく `""`) | Python ライブラリで代替 |
| 関数 | `ListContourPlot` | .n Plots.n | 実装 (SAD の .n を動かし tkinter に描く。種類と数は一致、等高線の始点・向きが違う。docs/21) | Python ライブラリで代替 |
| 関数 | `ListDensityPlot` | .n Plots.n | 実装 (SAD の .n を動かし tkinter に描く。全項目が gs と一致。docs/21) | Python ライブラリで代替 |
| 関数 | `ListPlot` | .n ListPlot.n | 実装 (SAD の .n を動かし tkinter に描く。キャンバスの 43 項目が gs と全部一致。オプション (PlotRange・Scale・PlotLabel・GridLines・Frame・Legend・FontScale・Prolog・Epilog・Background・Plot->False・AspectRatio) を与えた戻りの Graphics 式も gs と文字列で完全に一致 (10 例。窓の見た目ではなく式の比較。`Options[g]` は gs が全オプションを返し pysad は {} の差)。docs/21) | Python ライブラリで代替 |
| 関数 | `OpticsPlot` | .n OpticsPlot.n,OpticsPlot_230724a.n | 実装 (SAD の .n を動かし tkinter に描く。枠・矩形・線は一致、文字の数は Tk のフォントで違う。docs/21) | Python ライブラリで代替 |
| 関数 | `ParametricPlot` | .n Plots.n | 実装 (SAD の .n を動かし tkinter に描く。全項目が gs と一致。docs/21) | Python ライブラリで代替 |
| 関数 | `Plot` | .n Plots.n | 実装 (SAD の .n を動かし tkinter に描く。全項目が gs と一致。ListPlot と同じオプションを与えた戻りの Graphics 式も gs と文字列で一致。docs/21) | Python ライブラリで代替 |
| 関数 | `PointSymbol` | .n? CSR.n,Canvas.n,ListPlot.n,… | ListPlot が内部で使う (`CanvasSymbolDirect`)。単独では未確認 | Python ライブラリで代替 |

## システム・プロセス・並列 (7) — 方針: Python ライブラリで代替

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| 関数 | `Fork` | C tfProcess_.c | 実装。v2 モード: POSIX では `os.fork` で本当に分ける、Windows はエラー。k64 モード: 本当には fork せず自分のプロセス番号を返す (限定) | Python ライブラリで代替 |
| 関数 | `OpenShared` | .n shared.n | 実装 (無名の mmap に値を符号化して書く。fork した子と共有する) | Python ライブラリで代替 |
| 関数 | `Shared` | .n CSR.n,shared.n | 実装 (同上) | Python ライブラリで代替 |
| 関数 | `SharedSize` | Fortran tfinitn.f | 実装 (K64 と同じ式) | Python ライブラリで代替 |
| 関数 | `System` | C tfProcess_.c | 実装。既定では実行しない (`PYSAD_ALLOW_SYSTEM=1` で許可。docs/05 §6) | Python ライブラリで代替 |
| 関数 | `TemporaryName` | Fortran tfinitn.f | 実装 | Python ライブラリで代替 |
| 変数 | `NPARA` | Fortran initb1.f,tfefun1.f,tfsetparam.f,…; .n init.kekb.n,init.n,init.skekb.n | 参照あり (ffscmd.py, ffsextra.py, parser.py) | Python ライブラリで代替 |

## ユーティリティ (時刻・計測・デバッグ) (5) — 方針: Python ライブラリで代替

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| 関数 | `DateString` | .n init.n | 実装 | Python ライブラリで代替 |
| 関数 | `MemoryCheck` | Fortran tfinitn.f | 実装 (限定: `{0,0,0,0}` を返すだけ) | Python ライブラリで代替 |
| 関数 | `TimeUsed` | Fortran tfinitn.f | 実装 | Python ライブラリで代替 |
| 関数 | `Timing` | .n functions.n | 実装 | Python ライブラリで代替 |
| 関数 | `TracePrint` | Fortran tfinitn.f | 実装 (限定: 何もしない) | Python ライブラリで代替 |

## 表示 (表・一覧) (9) — 方針: Python で書き直し

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| コマンド | `ATTRIBUTE(ATTR)` | Fortran tffsa.f | 実装 | Python で書き直し |
| コマンド | `DISPLAY(DISP)` | Fortran tffsa.f,tracke.f | 実装 | Python で書き直し |
| コマンド | `MATRIX(MAT)` | Fortran tffsa.f | 実装 (pysad/ffsextra.py、docs/04。表の書式は gs と同じ) | Python で書き直し |
| コマンド | `PRINT(PRI)` | Fortran tffsa.f | 実装 | Python で書き直し |
| コマンド | `REFERENCE(REF)` | Fortran tfdisp.f,tffsa.f | 実装 | Python で書き直し |
| コマンド | `SHOW` | Fortran tffsa.f | 実装 (pysad/ffsextra.py、docs/04。表の書式は gs と同じ) | Python で書き直し |
| コマンド | `STATUS(STAT)` | Fortran tffsa.f | 実装 (pysad/ffsextra.py、docs/04。表の書式は gs と同じ) | Python で書き直し |
| コマンド | `TYPE(T)` | Fortran tffsa.f | 実装 | Python で書き直し |
| コマンド | `VARIABLES(VAR)` | Fortran tffsa.f | 実装 | Python で書き直し |

## 制御・入出力 (FFS コマンド) (19) — 方針: Python ライブラリで代替

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| コマンド | `ABORT` | Fortran tffsa.f | 実装 | Python ライブラリで代替 |
| コマンド | `APPEND(APP)` | Fortran phdrw.f,pstati.f,tffile.f | 実装 | Python ライブラリで代替 |
| コマンド | `CLOSE(CLO)` | Fortran tffile.f | 実装 | Python ライブラリで代替 |
| コマンド | `ELSE` | Fortran tfif.f | 実装 | Python ライブラリで代替 |
| コマンド | `ELSEIF` | Fortran tfif.f | 実装 (sadscript.py の制御文 IF/ELSEIF/ELSE/ENDIF。対応する IF がなければ gs と同じ `???-FFS-Error-?ELSEIF without IF`) | Python ライブラリで代替 |
| コマンド | `END` | Fortran tffile.f | 実装 | Python ライブラリで代替 |
| コマンド | `ENDIF` | Fortran tfif.f | 実装 | Python ライブラリで代替 |
| コマンド | `EXECUTE(EXEC)` | Fortran tffile.f | 実装 | Python ライブラリで代替 |
| コマンド | `IF` | Fortran tfif.f | 実装 | Python ライブラリで代替 |
| コマンド | `INPUT(IN)` | Fortran tffile.f | 実装 | Python ライブラリで代替 |
| コマンド | `OUTPUT(OUT)` | Fortran phdrw.f,pstati.f,tffile.f | 実装 | Python ライブラリで代替 |
| コマンド | `QUIT` | Fortran tffsa.f | 実装 | Python ライブラリで代替 |
| コマンド | `READ` | Fortran tffile.f | 実装 (ファイルの文を続けて実行。関数 `Read` の型は §2) | Python ライブラリで代替 |
| コマンド | `REPEAT(REP)` | Fortran tffsa.f | 実装 | Python ライブラリで代替 |
| コマンド | `RESUME(RES)` | Fortran tffile.f | 実装 | Python ライブラリで代替 |
| コマンド | `STOP` | Fortran pstati.f,tffsa.f | 実装 | Python ライブラリで代替 |
| コマンド | `SUSPEND(SUSP)` | Fortran tffile.f | 実装 | Python ライブラリで代替 |
| コマンド | `TERMINATE(TERM)` | Fortran tffile.f | 実装 | Python ライブラリで代替 |
| コマンド | `UNTIL` | Fortran tffsa.f | 実装 | Python ライブラリで代替 |

## 要素編集・変数 (FFS コマンド) (12) — 方針: Python で書き直し

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| コマンド | `BYE` | Fortran tffsa.f | 実装 | Python で書き直し |
| コマンド | `COUPLE(COUP)` | Fortran tffsa.f | 実装 | Python で書き直し |
| コマンド | `EXPAND` | Fortran tffsa.f,tftwiss.f | 実装 | Python で書き直し |
| コマンド | `RECOVER(REC)` | Fortran tffsa.f | 実装 (pysad/ffsextra.py、docs/04。表の書式は gs と同じ) | Python で書き直し |
| コマンド | `RENUMBER(RENUM)` | Fortran tffsa.f | 実装 (tffsrenumber の直訳。gs と一致) | Python で書き直し |
| コマンド | `RESET` | Fortran tffsa.f | 実装 | Python で書き直し |
| コマンド | `REVERSE(REV)` | Fortran tffsa.f | 実装 (pysad/ffsextra.py、docs/04。表の書式は gs と同じ) | Python で書き直し |
| コマンド | `SAVE` | Fortran tffsa.f,tracke.f | 実装 | Python で書き直し |
| コマンド | `SPLIT` | Fortran tffsa.f | 実装 | Python で書き直し |
| コマンド | `USE` | Fortran tffsa.f | 実装 | Python で書き直し |
| コマンド | `VARY` | Fortran tffsa.f | 実装 (pysad/ffsextra.py、docs/04。表の書式は gs と同じ) | Python で書き直し |
| コマンド | `VISIT` | Fortran tffsa.f | 実装 | Python で書き直し |

## 誤差 (FFS コマンド) (1) — 方針: 直接翻訳

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| コマンド | `DUMP` | Fortran terror.f | 実装 | 直接翻訳 |

## FFS フラグ・物理パラメータ (変数) (30) — 方針: 直接翻訳

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| 変数 | `CHARGE` | Fortran initb1.f,tfsetparam.f,track.f | 参照あり (ffscmd.py, ffsextra.py, parser.py…) | 直接翻訳 |
| 変数 | `DP` | Fortran tffs.f,tfsetparam.f,tftwiss.f | 参照あり (beambeam.py, emit_extra.py, ffscmd.py…) | 直接翻訳 |
| 変数 | `DP0` | 不明 | 参照あり (ffscmd.py, parser.py) | 直接翻訳 |
| 変数 | `DTSYNCH` | Fortran initb1.f,track.f,tturne.f | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `EFFRFFREQ` | Fortran initb1.f,tturne.f | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `EFFVC` | Fortran initb1.f,tturne.f | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `EFFVCRATIO` | Fortran initb1.f,track.f,tturne.f | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `EMITX` | Fortran initb1.f,temit.f,tffs.f,…; .n emit.n | 参照あり (ffscmd.py, ffsextra.py, maintrack.py…) | 直接翻訳 |
| 変数 | `EMITXE` | Fortran initb1.f,temit.f | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `EMITY` | Fortran initb1.f,temit.f,tffs.f,… | 参照あり (ffscmd.py, ffsextra.py, maintrack.py…) | 直接翻訳 |
| 変数 | `EMITYE` | Fortran initb1.f,temit.f | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `EMITZ` | Fortran initb1.f,temit.f,tffs.f,… | 参照あり (ffscmd.py, ffsextra.py, maintrack.py…) | 直接翻訳 |
| 変数 | `EMITZE` | Fortran initb1.f,temit.f | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `FSHIFT` | Fortran ActTra.f,initb1.f,temitf.f,… | 参照あり (ffscmd.py, ffsextra.py, parser.py) | 直接翻訳 |
| 変数 | `GCUT` | Fortran initb1.f; C tfRandom_.c,tgauss_.c | 参照あり (csr.py, ffscmd.py, ffsextra.py) | 直接翻訳 |
| 変数 | `LOSSAMPL` | Fortran initb1.f,tfsetparam.f,track.f | 参照あり (ffscmd.py, maintrack.py, parser.py) | 直接翻訳 |
| 変数 | `LOSSDZ` | Fortran initb1.f,tfsetparam.f,track.f | 参照あり (ffscmd.py, maintrack.py, parser.py) | 直接翻訳 |
| 変数 | `MASS` | Fortran initb1.f,tfsetparam.f,track.f | 参照あり (ffscmd.py, ffsextra.py, optics_fn.py…) | 直接翻訳 |
| 変数 | `MINCOUP` | Fortran initb1.f,tfbeam.f,tffs.f,… | 参照あり (ffscmd.py, ffsextra.py, parser.py) | 直接翻訳 |
| 変数 | `MOMENTUM` | Fortran ActTra.f,bb.f,bbstrhl.f,…; .n dapert.n | 参照あり (ffs.py, ffscmd.py, optics_fn.py)。初期値は K64 の initb1.f で 30 GeV (docs/30 B67) | 直接翻訳 |
| 変数 | `NBUNCH` | Fortran initb1.f,tfsetparam.f,track.f | 参照あり (ffscmd.py, ffsextra.py, parser.py) | 直接翻訳 |
| 変数 | `NP` | Fortran initb1.f,tfdapert.f,tffsa.f,…; .n dapert.n | 参照あり (beambeam.py, ffscmd.py, ffsextra.py…) | 直接翻訳 |
| 変数 | `OMEGA0` | Fortran ActTra.f,initb1.f,tfgeo.f,… | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `PBUNCH` | Fortran initb1.f,tfsetparam.f,track.f | 参照あり (ffscmd.py, ffsextra.py, parser.py) | 直接翻訳 |
| 変数 | `PhotonList` | Fortran photons.f | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `PHICAV` | Fortran initb1.f,tturne.f | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `SIGE` | Fortran initb1.f,temit.f,tffs.f,… | 参照あり (ffscmd.py, ffsextra.py, maintrack.py…) | 直接翻訳 |
| 変数 | `SIGZ` | Fortran initb1.f,temit.f,tffs.f,… | 参照あり (beambeam.py, ffscmd.py, ffsextra.py…) | 直接翻訳 |
| 変数 | `SpeedOfLight` | Fortran tfinitn.f | 参照あり (__init__.py, parser.py, sadscript.py) | 直接翻訳 |
| 変数 | `Track$Excitation` | Fortran tffs.f | 未対応 (参照なし) | 直接翻訳 |

## 表示・書式 (変数) (4) — 方針: Python で書き直し

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| 変数 | `$Line` | Fortran tfinitn.f; .n SADTerminal.n,init.n | 参照あり (sadscript.py) | Python で書き直し |
| 変数 | `CASE` | Fortran tffsa.f | 未対応 (参照なし) | Python で書き直し |
| 変数 | `DAPWIDTH` | Fortran initb1.f,tfdapert.f,trackd.f | 参照あり (ffscmd.py) | Python で書き直し |
| 変数 | `TITLE` | Fortran tffsa.f,twsdrw.f | 参照あり (draw_mpl.py。`DRAW` の図の題に使う。docs/21 §5) | Python で書き直し |

## フック・特殊 (変数) (6) — 方針: 直接翻訳

| 種別 | 名前 | SAD 側 | pysad | 方針 |
|---|---|---|---|---|
| 変数 | `ElementValues` | Fortran tffsa.f | Couple.n (SetCoupledElements) を CALC の前に実行 (gs と一致)。VISIT の退避・BYE の復元は実装 (docs/05) | 直接翻訳 |
| 変数 | `FitFunction` | Fortran qdcell.f,tdfun.f,tffsa.f | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `InitialOrbits` | Fortran tffsa.f | 実装 (INS。参照 ffscmd.py) | 直接翻訳 |
| 変数 | `MatchingAmplitude` | Fortran tffamsetup.f | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `OpticsEpilog` | Fortran tffsa.f,tffscalc.f | 参照あり (ffscmd.py) | 直接翻訳 |
| 変数 | `OpticsProlog` | Fortran tffsa.f,tffscalc.f | 参照あり (ffscmd.py) | 直接翻訳 |

## 現状 (2026-11-17) の補足

- 上の方針は 2026-11-06 のユーザー方針で、GUI・描画だけは実際には SAD の .n を pysad のインタプリタで動かす (上の表のとおり)。
- 実装している項目 (docs/33): Fit・FitEmit・FitGaussian・NIntegrate・PolynomialFit、GaussianCoulomb 系、
  RadiationField・RadiationSpectrum、SynchroBetaEmittance、OptimizeOptics、ExternalMap・VariableRange・VariableWeight・WakeFunction (ユーザー定義のフックを呼ぶ)、
  Difference・FixedPointList・SelectCases・SwitchCases・StringToStream・TemporaryName、Plot 系の描画、MATRIX・SHOW・STATUS・VARY・RECOVER・REVERSE、RENUMBER、ELSEIF、LogGamma1。
- ListRandom・MemoryCheck・TracePrint は登録だけの限定版 (値は固定)。翻訳対象外の方針どおり。
- v2 モードで実装している: `Fork` (POSIX で本当に分ける)・`OpenShared`・`Shared`・`SharedSize` (fork した子と共有)、`System` (既定では実行せず、許可があれば実行)、`MessageName` の関数形、MEASURE・TRCOD ほか (K64 のソースの読み。gs が動かない B42)、`Polarization` (K64 が NaN)、PHSROT (K64 で動作しない)。k64 モードでは限定・未対応。docs/33、docs/28。
- 件数の「実装・参照あり」は名前の登録と参照があるという意味で、挙動の一致は要素ごとの文書による (docs/33)。

