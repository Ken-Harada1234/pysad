# ラティスの読み書き (MAD-X・elegant・Ocelot・AT・SAD)

この文書で分かること: 他のコードのラティスを pysad に読み込み、pysad のラティスを他のコードの形式で書き出します。他のコードで同じラティスの光学を計算して比べる (互換チェック) ために使います。
SAD の台本の関数 `ImportLattice[]`・`ExportLattice[]`、Python の `pysad.import_lattice()`・`export_lattice()`・`convert_lattice()`・`Lattice.export()`、コマンド `pysad-convert` が同じ機能です。
実装は `pysad/latticeio.py` (入口) と `lio_model.py` (中立の表現)・`lio_madx.py`・`lio_elegant.py`・`lio_ocelot.py`・`lio_at.py`・`lio_sad.py` (形式ごと)。

前提: pysad でラティスを読んで光学を計算できること ([`12_pysad_api.md`](12_pysad_api.md))。比べる相手のコード (MAD-X・elegant・AT・Ocelot・Xsuite) は、変換そのものには要りません (互換チェックを自分で走らせるときだけ要ります)。
読む順: §1 (対応する形式) → §2 (使い方) → §3 (規約の違い: K1 の定義・単位・RF の位相) → §4 (確認したこと) → §5 (限界・未確認)。

## 1. 対応する形式

| 形式 (`format=`) | 拡張子 | 読み | 書き | 中身 |
|---|---|---|---|---|
| `madx` | `.madx` `.mad` `.seq` | ○ | ○ | MAD-X の deck (`line`・`sequence`)。MAD-8 流 (文の終わりが行末) も読める |
| `elegant` | `.lte` | ○ | ○ | elegant のラティス |
| `ocelot` | `.py` | ○ (実行しない) | ○ | Ocelot のラティス (Python のファイル) |
| `at` | `.m` `.mat` `.json` | ○ | ○ | AT (Accelerator Toolbox。Matlab 版・pyAT) の `.m` (text)・`.mat`・`.json` |
| `sad` | `.sad` | ○ | ○ | SAD のラティス |

形式は拡張子で判定します (`format=` で指定もできます)。対応する要素は、ドリフト・四極・偏向磁石 (K1・E1・E2・ギャップ・FINT つき)・六極・八極・薄い多極 (MULT)・RF 空洞・マーカー・モニターです。
それ以外の要素 (キッカー、ソレノイド、コリメーターなど) は、長さがあればドリフト、なければマーカーにして警告します。

## 2. 使い方

Python:

```python
import pysad
lat = pysad.import_lattice('ring.madx', line='ring')                # pysad の Lattice。lat.momentum_eV に基準運動量、lat.io_warnings に警告
lat.export('ring.lte', momentum_eV=3e9)                              # 戻り値は警告の一覧
pysad.export_lattice(lat, 'ring.json', format='at', momentum_eV=3e9, steps=100)
pysad.convert_lattice('ring.madx', 'ring.m')                         # ファイルからファイル
```

SAD の台本 (FFS):

```
FFS;
ImportLattice["ring.madx", Format->"MADX", Line->"ring", Name->"RING", Use->True];    ! 要素とビームラインを定義して USE
CELL; CALC;
ExportLattice["ring.lte", Momentum->3e9];                                              ! いま USE しているラインを書く
```

コマンド:

```
pysad-convert ring.sad ring.madx --momentum 3e9
pysad-convert ring.madx ring.json --line ring
```

`momentum_eV` (台本では `Momentum->`) は基準運動量 p0 c [eV] です (SAD の `MOMENTUM`)。pysad の `Lattice` はこれを持たないので、書き出すときに渡します (台本では `MOMENTUM` が使われます)。
MAD-X・Ocelot・AT のファイルは、エネルギーを全エネルギー (電子) として持つので、運動量に換算して `lat.momentum_eV` に入れます。elegant の `.lte` は運動量を持たない (`.ele` の `p_central_mev`) ので、渡します。

主なオプション: `line=` (展開するライン・シーケンスの名前)、`kdef='log'|'lin'` (pysad の BEND の K1 の定義。省略すると `compat.bend_k1_def()`)、
elegant の `bend_type='CSBEND'|'SBEN'`、AT の `steps=` (積分の刻み数 NumIntSteps。既定 10)・`exact=True` (BEND を ExactSectorBendPass にする)、MAD-X の `use=True` (`use, sequence=ring;` を付ける)。

## 3. 規約と変換

pysad の要素は、SAD のファイルの積分値を局所値に直して持っています (`parser.py`)。MAD-X・elegant・AT・Ocelot の値も局所値なので、書き出しと読み込みで次の変換をします。

| 量 | SAD のファイル | pysad の要素・他のコード |
|---|---|---|
| 四極の K1 | 積分値 K1 [1/m] | 局所 k1 = K1 / L [1/m²] |
| 六極の K2 | 積分値 [1/m²] | 局所 k2 = K2 / L [1/m³] (L = 0 は MULT)。MAD-X の `k2`・elegant の `K2`・Ocelot の `k2` は同じ規約 (k2 = (1/Bρ) ∂²By/∂x²。符号も同じ)。AT の `PolynomB[2]` は k2/2 (pysad が書き出すときに変換) |
| 偏向磁石の E1・E2 | ANGLE との比 | 角度 e1 = E1 × ANGLE [rad] |
| 薄い多極 | MULT の K_n | MAD-X の `knl[n]` と同じ規約 (n! で割らない積分強度) |

**BEND の K1 の定義** (docs/29 A59、docs/25 §11.7): SAD の K1 (k64・v2 の既定) は (1 + hx) ∂b/∂x が一様 (`log`)、MAD-X・elegant・AT・Ocelot の K1 は B' が一様 (`lin`) です。
`lin` = `log` + 本体に六極成分 k2 = +h K1 なので、pysad の BEND を書くときは本体に **k2 = −h K1** を足します。読み込むときに k2 = −h K1 なら、pysad の `log` の K1 にそのまま戻ります
(書き出して読み直した BEND は元と同じで、読み込んだ格子の `bend_k1_def` は `log` になります。読み込んだ格子をもう一度書いても、k2 = −h K1 が付きます)。それ以外の `lin` の BEND (K1 ≠ 0 で k2 が −h K1 でない) は、K1 だけを持ち、警告します。pysad で使うときは `compat.set_bend_k1_def('lin')` (v2 のみ) を設定します。

**RF 空洞の位相**: SAD の空洞のキックは Δδ = (V/p₀c) sin(kz − φ) です (k = 2πf/c。z > 0 が先行)。φ = 0 は放射なしの安定な位相 (遷移エネルギーより上)、φ > 0 は基準の粒子がエネルギーを失う向きです。同じキックになる位相は次のとおりです。

| 形式 | SAD の φ [rad] に当たる値 | φ = 0 | 山に乗って V だけ加速する位相 (SAD では φ = −π/2) |
|---|---|---|---|
| MAD-X | `lag = 0.5 + φ/2π` | 0.5 | `lag = 0.25` |
| elegant | `PHASE = 180° + φ` | 180° | `PHASE = 90°` |
| AT | `TimeLag = −(φ/2π) c/f` [m] | 0 | `TimeLag = c/(4f)` |
| Ocelot | `phi = 90° + φ` (Ocelot の `phi` は、電圧の山からの角度) | 90° | `phi = 0°` |

確認: 3 GeV、V = 1 MV、500 MHz、L = 0 (Ocelot は L = 0.1 m)、φ = 0.1 の空洞に、z = 0・+1 mm・−1 mm の粒子を 1 回通しました。

- SAD (pysad と、受け取ったままの gs): Δδ = −3.32778e-5・−2.98004e-5・−3.67515e-5 (pysad と gs は表示の全桁で同じ)。
- MAD-X 5.09.01 (`track`)・elegant (`RFCA`)・pyAT 0.9.0 (`RFCavity`)・Ocelot 24.12 (`track`) は、上の表の値で、SAD と 6〜8 桁で同じ Δδ になります (MAD-X は 8 桁、ほかは表示の 6〜7 桁)。φ の符号を逆にすると、エネルギーの増減が逆になります。
- 試験 `test_lattice_io_rf_phase.py` が、書き出した値・読み直した値と、MAD-X・pyAT・Ocelot での同じ比較 (実行ファイル・モジュールがあるとき) を固定しています。elegant は試験に入れていません (手で確かめた値は [history/lattice_io_rf_phase_20261203.md](history/lattice_io_rf_phase_20261203.md))。
- pysad 2.7.5 までは、φ の符号が逆でした (MAD-X・elegant・AT。φ = 0 は同じ)。Ocelot は `phi` = φ としていて、φ = 0 でも山の位相になっていました。2.7.5 までの版で書いたファイルに φ ≠ 0 の空洞があるとき (Ocelot は RF 空洞があるとき) は、書き直してください。

Ocelot の `Cavity` は長さ 0 を扱えない (0 で割る) ので、L = 0 の RF はマーカーにして警告します (線形の光学には入りません)。Ocelot 24.12 の `track` は、エネルギーの増減がちょうど 0 の位相 (`phi = 90°` = SAD の φ = 0) の `Cavity` で NaN を返します (行列は有限です)。この位相の空洞を書くときも警告します。

**書き出すファイルのコメント**は、他のコードの読み込みで文字コードの問題が出ないよう、ASCII の英語にしてあります。

## 4. 確認したこと

**クロマティシティが合わないときの読み方**: 偏向磁石のあるリングのクロマティシティ (とくに垂直) は、コードの偏向磁石の模型によって値が変わります。pysad は、厳密な写像を使う MAD-X の PTC と elegant の `SBEN` に 2e-5 以内で一致します。MAD-X の通常の `twiss`・elegant の `CSBEND`・Xsuite・AT の既定の BEND とは差が出ますが、これは変換の誤りではなく模型の違いです (下の表。elegant の `CSBEND`・Xsuite の差の原因は未特定)。

条件: Windows、MAD-X 5.09.01 (PTC つき)・elegant 2026.4.0 (WSL)・pyAT 0.9.0・Matlab AT 2.6 (Matlab R2026a、MEX は MinGW-w64 14.2.0 でコンパイル)・Ocelot 24.12.0・Xsuite 0.118.4 (WSL、CPU)。
リング: FODO (3 GeV、周長 105.6 m、24 セル、QUAD + BEND)、ASTRID2 (0.58 GeV、45.7 m。30° の複合機能磁石)、PF (2.5 GeV、187.0 m)、KEK-LS v03_68 (3 GeV、570.7 m。ESRF 型の HMBA。勾配つき偏向磁石)。
pysad のラティスを各形式で書き、各コードで光学を計算して、pysad (`twiss_table`・`chromaticity()`) と比べました。

| コード | チューン (4 リング) | クロマティシティ |
|---|---|---|
| MAD-X の通常の `twiss` | 3e-8 以内 (FODO・ASTRID2・PF は 5e-10 以内) | 端の角があるリングで違う (FODO で 0.09・0.12、PF で 0.15・0.80)。端の非線形効果 (閉軌道のずれ ηδ で効く) を含まないため。端の角を 0 にすると 1e-5 で一致 |
| MAD-X の PTC (厳密な写像、`nst=40`) | — | FODO 2e-7、ASTRID2 3e-6、PF 6e-6、KEK-LS 2e-5 で一致 (`nst=10` では KEK-LS の閉軌道が求まらない) |
| elegant の `SBEN` | 4e-10 以内 (KEK-LS 3e-8) | FODO 3e-7、ASTRID2 3e-6、PF 6e-6、KEK-LS 2.5e-5 で一致 |
| elegant の `CSBEND` | 同上 | 水平は一致するが、**垂直が違う** (FODO で 0.245 = 3.7%、ASTRID2 で 3.6)。`N_KICKS`・`default_order`・端の効果によらない。原因は未特定。pysad は `SBEN` と PTC に一致する |
| Xsuite (xtrack、MAD-X の deck を `xt.load`。FODO・ASTRID2・PF) | pysad と 8 桁で一致 | pysad・PTC と違う。値は elegant の `CSBEND` と同じ (FODO: −7.51326・−6.31988、ASTRID2: +0.094・+3.74)。差の原因は未特定 (厳密な写像の PTC・pysad と、正準な偏向磁石の模型 (elegant の `CSBEND`・Xsuite) の違いと推測) |
| pyAT・Matlab AT (`steps=100`) | 1e-9 以内 (KEK-LS 2e-8)。`.json`・`.m`・`.mat` は同じ値 | AT の既定の BEND (`BndMPoleSymplectic4Pass`) は FODO で 4.5% 違う。`exact=True` (ExactSectorBendPass) にすると垂直は FODO・PF で一致するが、水平のチューンが 1e-7〜8e-5 ずれる |
| Ocelot | 1e-14 以内 | 六極の寄与 Δξ は追跡で一致 (下)。自然クロマティシティは、水平は一致、ASTRID2 の垂直は 3% 違う (Ocelot の 2 次の写像 `SecondTM`) |

- **六極 K2 の符号と大きさ** (運動量偏差ありの色収差。再現は `example/18_lattice_io/k2_tracking/`): 六極をすべて 0 にしたリングと比べた、六極だけの寄与 Δξ = ξ(六極あり) − ξ(六極なし) で確かめました (ASTRID2: 24 台、PF: 64 台)。
  Δξ は偏向磁石・四極の自然クロマティシティの模型の違い (上の表) を打ち消すので、AT・Ocelot でも比べられます。
  追跡は、RF なしの 4 次元で、δ = ±2e-3 の粒子を、それぞれの閉軌道 (pyAT で求めた値) から 1e-5 m ずらして出発させ、2048 周、窓つき FFT のチューンの傾き (ν(+δ) − ν(−δ))/(4e-3) を ξ とします。

  | 方法 | ASTRID2 Δξ (水平・垂直) | PF Δξ (水平・垂直) |
  |---|---|---|
  | 行列 (pysad・MAD-X PTC・elegant `SBEN`・pyAT) | +6.2414・+11.8407 (1e-5 以内で一致) | +13.2989・+17.2531 (同) |
  | MAD-X PTC の追跡 (`ptc_track`、`nst = 40`) | +6.2428・+11.8440 | 13.3043・+17.2576 |
  | elegant `SBEN` の追跡 | +6.2212・+11.8336 | 13.3177・+17.2137 |
  | pyAT の追跡 (`steps = 100`) | +6.2425・+11.8422 | 13.3042・+17.2583 |
  | Ocelot の追跡 (`SecondTM`) | +6.2422・+11.8437 | 13.3042・+17.2576 |

  行列の値との差は、追跡で 1e-3 (MAD-X PTC・pyAT・Ocelot)〜3e-3 (elegant) 程度です (有限の δ と振幅、elegant は 2 次の写像による)。
  PF の水平はチューンの端数が 0.5 を超えるので FFT の符号は反転して見えます (大きさは一致)。符号が逆なら Δξ の符号が逆になるので、K2 の符号と大きさは、MAD-X・elegant・AT・Ocelot で合っています。
  Ocelot の既定の線形の写像 (`TransferMap`) はチューンが δ にも六極にも依らないので、2 次の写像 (`SecondTM`) を使います (`MagneticLattice(ring, method=MethodTM({'global': SecondTM}))`)。
  Ocelot の自然クロマティシティ (六極なし) は、水平が pysad と 1e-3 で一致、垂直は ASTRID2 で −12.169 対 −11.806 (3%) と違います (PF の垂直は 1e-3 で一致)。Ocelot の写像の模型の違いで、K2 の規約の問題ではありません (原因は未特定)。
  八極 (K3)・薄い MULT の `knl[2]` の符号は、クロマティシティでは確認していません (往復では一致)。振幅依存のチューンシフトは確認していません (振幅 1e-5 m)。
- AT の刻み数: FODO のチューンの MAD-X・pysad との差は、`steps = 10` で 3e-6、20 で 2e-7、50 で 5e-9、100 で 5e-10 と、4 次の精度で減ります。pyAT と Matlab AT (どちらも `steps = 10`) は同じ値です。
- 四極とドリフトだけのリングでは、pyAT のクロマティシティは pysad と 1e-6 で一致するので、差は AT の偏向磁石の模型の違いです。
- Matlab 版 AT 2.6 は、pysad が書いた `.m` を 4 リングとも読めて、チューンが 3e-8 以内で一致しました。Matlab 版 AT 2.6 には `atoctupole` がないので、八極は `atmultipole` で書きます (pyAT の `save_m` は `atoctupole` と書き、Matlab 版では動きません)。
- 書いて読み直す (往復): 4 リング × 6 形式 (`.madx`・`.lte`・`.py`・`.json`・`.m`・`.mat`) で、チューンの差は 0、クロマティシティの差は 1e-11 以内 (勾配つき偏向磁石は `k2 = −h K1` を経由して元の `log` の K1 に戻る)。
- 他のコードが書いたファイルの読み込み: pyAT の `save_madx` (`sequence`・`at=`)・`save_elegant` (`&` の継続行) が読めて、チューンが厳密な値と一致。
  実在の MAD-8 流の deck (3 GeV、周長 523.5 m、2404 要素、`call`・`use name`・`CONSTANT`・8 文字のクラス名) が読めて、元の MAD の出力のチューン (47.600000・17.600003) と一致 (1 セルのクロマティシティ 0.1377 の 10 倍 1.377 に対して +1.37)。
- pysad が書いた MAD-X の deck は、Xsuite (`xt.load`) でも読めます (定義だけの deck。KEK-LS は未実施)。

## 5. 限界・未確認

- **対応しないもの**: 要素の誤差 (DX・DY・ROTATION・ROTATE・K0 の kick)、スキュー成分、tilt、ソレノイド、キッカー・コリメーター (長さだけ残す)、L > 0 の複合多極 (厚い MULT はドリフト + 薄い多極)、
  elegant の rpn 式・`&load_parameters`、MAD-X のマクロ・`if`・`while`・`seqedit` (読み飛ばして警告)。書き出しは要素の「定義」と「並び」だけで、解析の命令 (`twiss` など) は書かない。
- **Ocelot**: `Multipole` の `kn` の規約 (MAD-X の `knl` と同じとした)、`RBend` の長さと端の角、自然クロマティシティの垂直の 3% の差 (§4) は未確認 (RF の位相は確認済み: §3)。六極の `k2` は追跡で確認 (§4)。読み込みは `ast` で定義だけを解釈し、許可した要素のクラスと数値の式以外は警告して読み飛ばします (実行しない)。
- **elegant**: `MULT` の `KNL` の規約、`RBEN` (弧の長さ = L、端の角 = ANGLE/2 + E とした) は未確認。`CSBEND` の垂直のクロマティシティの違い (§4)。値は数値だけ (rpn 式は読めない)。
- **AT**: Matlab 版は AT 2.6 だけ確認 (最新の 2.7 は物理定数が CODATA 2022 になるなどの変更あり。未確認)。`atrbend`・厚い多極 (複数の次数) は未確認。`.mat` を Matlab で読むことは未確認 (pyAT と scipy では読める)。
- **MAD-X**: PTC を使わない通常の `twiss` のクロマティシティは、端の非線形効果を含まず pysad と違う (検証は PTC で)。`rbend` は、直線の長さを弧の長さに直し、端の角 = angle/2 + e として扇形にした (MAD-8 流の deck の実リングで使われ、チューンは一致)。
  MAD-X の `sbend` の `fint` の既定は 0 (pysad の `FINT` の既定は 0.5) ですが、`hgap = 0` なら効きません。
- **K1 の定義**: 外部のコードから読んだ `lin` の BEND を pysad で正しく使うには `compat.set_bend_k1_def('lin')` (v2 のみ) が要ります。k64 モードでは使えません。
- **確認の範囲**: 上の 4 リング (電子、E = 0.58〜3 GeV) と、定義だけの deck です。他の OS、陽子・イオン (運動量の換算は電子の質量)、RF・放射・スピンを使う解析は未確認です。
- 積分器の違い (AT の刻み数、elegant の `N_KICKS`) による光学の差は、各コードの設定で変わります。pysad の書き出しの誤りとの切り分けは、§4 の方法 (刻み数を増やす・PTC と比べる) で行ってください。
