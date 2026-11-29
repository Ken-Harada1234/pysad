# 他のコードのラティスの読み書き: 実装と検証の経緯 (2026-11-29)

目的: pysad のラティスを MAD-X・elegant・Ocelot・AT の形式で書き、他のコードで同じラティスの光学を計算して比べる (互換チェック)。逆向きの読み込みも。
結果の表・規約・限界は `docs/37_lattice_io.md`。ここは、どう確かめたか・何が見つかったかの記録。

## 検証の環境
Windows。MAD-X 5.09.01 (`madx-win64-gnu.exe`、CERN 公式。PTC つき。GitHub のリリースには実行ファイルの添付がなく、5.09.03 の Windows 版は公式配布なし)・elegant 2026.4.0 (WSL)・pyAT 0.9.0 (PyPI の最新、2026-10-15)・
Matlab R2026a + Accelerator Toolbox 2.6 (`.mltbx` には MEX がなく、MinGW-w64 14.2.0 で `atmexall` (58 秒、55 個))・Ocelot 24.12.0・Xsuite 0.118.4 (WSL)。
リング: FODO (3 GeV、105.6 m)・ASTRID2 (0.58 GeV)・PF (2.5 GeV)・KEK-LS v03_68 (3 GeV)。再現は `example/18_lattice_io/compare_codes.py`。

## 見つかったこと
1. **最初のチューンの不一致は単位だった**: MAD-X に SAD の値をそのまま渡すと 1.8132 対 5.4135。SAD の QUAD の K1 は積分値 (MAD の k1 = K1/L)、BEND の E1・E2 は ANGLE との比 (MAD の e1 = E1 × ANGLE)。pysad の要素は変換済みの局所値で持つので、書き出しは値をそのまま使う。
2. **MAD-X の通常の `twiss` のクロマティシティは pysad と違う** (FODO で 1〜2%、PF で 0.15・0.8)。端の角を 0 にすると 1e-5 で一致。PTC (`exact=true`) は pysad と 9 桁一致 → 端の非線形効果 (閉軌道のずれ ηδ で効く) を含まないため。KEK-LS の PTC は `nst=10` で閉軌道が求まらず、`nst=40` で収束。
3. **elegant の `CSBEND` の垂直のクロマティシティは違う** (FODO で 3.7%、ASTRID2 で 3.6)。`SBEN` にすると pysad・PTC と一致 (4 リング)。`N_KICKS`・`default_order`・端の効果によらない。`default_order = 1` ではクロマティシティが 0 (2 次の行列から計算している)。Xsuite (xtrack の既定) の値は `CSBEND` と同じ。原因は未特定。
4. **AT の既定の BEND (`BndMPoleSymplectic4Pass`) のクロマティシティが 4.5% 違う**。四極とドリフトだけのリングでは pysad と 1e-6 で一致 → 偏向磁石の模型の違い。`ExactSectorBendPass` は垂直が一致するが、水平のチューンが 1e-7〜8e-5 ずれ、参照にならない。
   AT のチューンの差 (3e-6) は積分の刻み数 (`NumIntSteps` = 10): 20・50・100 で 1.7e-7・4.6e-9・4.9e-10 と 4 次の精度で収束。
5. **RF の位相の規約**: 最初に MAD-X の `lag = 0` で書くと、KEK-LS の PTC が「縦方向が不安定」で閉軌道を求められなかった。SAD の φ = 0 (放射なしの安定) は MAD-X の `lag = 0.5`。AT の `RFCavityPass` のソース (`δ += −V sin(2πf((z − lag)/c))`) と elegant の `V sin(2πft + PHASE)` から、
   elegant `PHASE = 180° − φ`、AT `TimeLag = (φ/2π) c/f` と整合させた。φ ≠ 0 の符号は未確認。Ocelot の `Cavity` は `l = 0` で 0 割りになる。
6. **pyAT の `save_m` は `atoctupole` と書くが、Matlab 版 AT 2.6 にはその関数がない** (`atmultipole` を使う)。`.m` に `NumIntSteps` を書き忘れると、チューンが 4e-6 ずれた (刻み数の既定 10 になる)。
7. **MAD-8 流の deck が実際に使われている**: 文の終わりが行末 (`;` なし)、`&` で継続、`use name`・`call,"file"`・`LQ25: CONSTANT = 0.25`・8 文字のクラス名 (`QUADRUPO`)。読めるようにして、元の MAD の出力 (`.print`) のチューン (47.600000・17.600003) と一致した。
8. **コメントは ASCII にする**: 書き出すファイルに日本語のコメントがあると、他のコードの読み込み (文字コード) で壊れうるので、英語の ASCII にした (警告は戻り値で返す)。
9. 往復 (書く → 読む) は 4 リング × 6 形式で完全一致。K1 の定義の変換 (k2 = −h K1) を経由して、複合機能磁石が元の SAD の K1 に戻る。

## 六極 K2 の確認 (2026-11-29)
`bend_k1_def` の誤りを見つけたきっかけ: 六極の有無の差 Δξ を各コードで比べていると、読み込んで作った ASTRID2 の格子を再び書いたものだけ、MAD-X・elegant の自然クロマティシティが 0.8 違った。`to_pysad` が `lin` と記録し、再び書くと k2 = −h K1 が落ちていた (往復の試験は pysad 内のクロマティシティだけを比べていて、見逃していた)。直して、試験を足した。
Δξ は、行列 (pysad・PTC・elegant `SBEN`・pyAT) で 1e-5 以内。追跡 + FFT は、MAD-X (`track` は薄レンズが要るので PTC の `ptc_track`)・elegant (`WATCH`、SDDS の入力)・pyAT・Ocelot で、1e-3〜3e-3 以内。
Ocelot の既定の `TransferMap` は線形で δ にも六極にも依らないので、`SecondTM` を使った。Ocelot の自然クロマティシティは ASTRID2 の垂直が 3% 違う (原因未特定)。PF の水平は FFT の符号が反転して見える (端数 > 0.5)。

## 使ったもの・判断
- pyAT は変換のハブとして使える (MAD-X・elegant・Xsuite の読み書き) が、pysad の読み書きは pyAT に依存しない自前の実装にした (pyAT は検証だけで使う)。
- 比較の基準: チューン = 全コード。クロマティシティ = MAD-X は PTC、elegant は `SBEN`。通常の `twiss`・`CSBEND`・AT の既定は、模型の違いとして表に残した (pysad の書き出しの誤りではない。四極だけのリングで一致、`SBEN`・PTC で一致、で切り分けた)。
- `exact=True` (AT) と `bend_type='SBEN'` (elegant) は、検証のためのオプションとして残した。

## 未確認として残したもの
Ocelot の `Multipole` の `kn` の規約・`RBend`、elegant の `MULT` の `KNL`・`RBEN`、RF の φ ≠ 0、Matlab 版 AT 2.7 以降 (物理定数 CODATA 2022)、`.mat` を Matlab で読むこと、KEK-LS の Xsuite、他の OS、陽子・イオン。
