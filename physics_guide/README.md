# 物理ガイド: ハミルトニアンから転送行列・追跡、Fortran・Python まで

SAD のヘルプには、各要素の転送や計算の元になるハミルトニアンが書いてある。しかし、ハミルトニアンから実際の転送行列・追跡の写像にどう至るのか、その途中は書かれていない。この「物理ガイド」は、その隙間を埋め、**ハミルトニアン → 運動方程式 → 厳密解または分割 → 追跡の写像と転送行列 → K64 の Fortran → pysad の Python** を、要素ごとに 1 章ずつ説明する。

- **読み手**: 加速器物理は知っているが、SAD の内部は知らない人。
- **各章の約束**: 結論を先に書く。記号と単位を表にする (SAD・K64 の Fortran・pysad の 3 列)。導出は途中の式を省かず、式に番号を付ける。Fortran と Python の対応表は、式番号で引ける。確認スクリプトと出力を付ける。未確認・限界・使った条件 (エネルギー、磁場、周長など) を書く。
- **物理が主役**: ヘルプの式を導き直し、K64 の実装との違い (癖・バグの可能性) は、各章の「Fortran の対応」「限界」に分けて書く。v2 (既定) と k64 (K64 と同じ動作) の違いは、結果が変わるものだけを現在の仕様として書く。
- ほかの文書との分担: 使い方と SAD の機能の仕様は `docs/`、物理の導出はこのガイド。K64 の式の早見表は [docs/23_physics_guide.md](../docs/23_physics_guide.md)、K64 のバグは [docs/30_sad_bug_report.md](../docs/30_sad_bug_report.md)、v2 と k64 の違いは [docs/28_v2_vs_k64.md](../docs/28_v2_vs_k64.md)。

## 目次

✓ は書けているもの。各章の冒頭の「要約と目次」に、この章で分かること・導出の流れ・読み方・未確認の所在がある。前提の列は、その章を読む前に読んでおくとよい章 (ガイド内で完結する範囲)。

| 章 | 内容 (各章の「この章で分かること」の要約) | 前提 (先に読む章) | 状態 |
|---|---|---|---|
| [00_overview.md](00_overview.md) | **全体像**。ハミルトニアンから Fortran・Python までの流れ (表と箇条書き)、3 系統の実装 (追跡 `t*.f`・行列 `t*e.f`・解析微分 `q*`)、要素ルーチンの命名則、章の読み方、**ガイド全体の確認の一覧**、**ガイド全体の未確認・K64 とヘルプの誤りの疑いの一覧** (K64 の誤りは確定・取り下げ・未決に分ける。付録 A は章ごとの総覧) | 加速器物理の基礎のみ。最初に読む | ✓ |
| [01_variables_and_conventions.md](01_variables_and_conventions.md) | **変数と約束**。SAD の正準変数 $(x, p_x, y, p_y, z, \delta)$ (先頭が $z>0$、$p_{x,y}$ は設計運動量で規格化) をヘルプのラグランジアンから省かずに導く。ハミルトニアン (1.1)、$z$ の運動方程式 (1.8)、速度の差 $dv$ (1.9)、追跡の内部変数 $q = p_x/(1+\delta)$、K1 の約束、変数名の注釈の規約 (§8)。ヘルプの式の誤りの確定を含む | 00 (古典力学の知識があれば飛ばしてよい) | ✓ (四極に必要な範囲。曲率が効く導出・ソレノイド・加速は各要素の章) |
| [01a_hamiltonian_derivation.md](01a_hamiltonian_derivation.md) | **ハミルトニアンの導出**。ラグランジアン (速度依存のポテンシャル)、一般化運動量、ルジャンドル変換 (1a.34)、正準変換で Frenet–Serret 座標へ、$t \to s$ の入れ替え (1a.51)、2 次の展開と偏向・四極の運動方程式。sympy で途中式を確認。コードとの対応は書かない (物理の導出に限る) | 01 (導出を詳しく追うときに読む。結果だけなら飛ばしてよい) | ✓ |
| [02_drift.md](02_drift.md) | **ドリフト**。$H$ から厳密な写像 $x \to x + (p_x/p_z)L$ と $z$ の更新 ($dv$ の項、(2.6))、厳密 = 近軸 × $D$ (2.10)、近軸 (DISKIN)、COD のまわりの 6×6 (`tdrife1`、(2.11)〜(2.13))、最短の例 ($R_{56} = L/\gamma_0^2$)。ヘルプの $E/v_0$ の符号の矛盾を確定 | 01 (§1〜§2、§4、§5、§8)。導出を詳しく追うなら 01a | ✓ |
| [03_symplectic_integrators.md](03_symplectic_integrators.md) | **シンプレクティックな分割の一般論**。BCH と Strang (2 次、(3.2))、Yoshida (4 次、(3.5)(3.6))、後方誤差解析、分割した写像のシンプレクティック性 (3.8)、力勾配型の係数 $\alpha, \beta, \gamma$、K64 の刻みの数の式の一覧。CALC の厚い 6 極が 2 次の分割であること (B326) | 付録 C (ポアソン括弧、$\exp(:f:)$、BCH) | ✓ |
| [04_quad.md](04_quad.md) | **四極**。$H = H_2 + \Delta H$ の各部分の厳密解と合成 (分割) による追跡の写像、同じ段を微分した転送行列 (CALC・Emittance[])、Yoshida の重みと刻みの数、非線形・線形フリンジ、行列と追跡の関係。K64 の線形フリンジが F1 の符号を捨てること (B323) | 01a (§9.5)、01 (§1〜§2、§8)。分割の一般論は 03 (後から読んでよい) | ✓ |
| [05_bend.md](05_bend.md) | **偏向磁石**。追跡の写像を (面までの直進) → (線形フリンジ F1) → (Maxwell フリンジ) → (円弧の本体) → (出口側) の合成として導く。$H_2$ の厳密解、円弧と端面角の厳密解、複合機能 (K1 ≠ 0) の分割、行列と追跡の関係。CALC の Maxwell フリンジの COD の更新が因子 $p$ を落とすこと (B324)、K1 ≠ 0 の `xsxkx` の符号 (B250) | 01a (§9.4)、01 (§1〜§2、§8)、04 (四極と同じ構成) | ✓ |
| [06_edge_fringe.md](06_edge_fringe.md) | **端部 (フリンジ)**。Maxwell 方程式から端の縦磁場と高次の項、ベクトルポテンシャルと $H$ の展開、階段の端のリー生成関数 $f$ (偏向・四極・多極・ソレノイドが同じ手順)、母関数による閉じた写像、偏向の Maxwell フリンジの因子 $p$ の再確認、CAVI・SOL・MULT の端、FRINGE・DISFRIN の表。CAVI の端の $1/\beta$ の欠落 (B330・B332) | 01、01a、付録 C。四極・偏向の個別の端は 04・05 の該当節 | ✓ |
| [07_thin_multipole.md](07_thin_multipole.md) | **薄い多極 (SEXT・OCT・DECA・DODECA)**。ポテンシャルと積分強度、薄いキックの厳密解 ($\exp(:f:)$ の級数が 2 項で止まる、(7.8))、7 因子の BCH と 4 次の力勾配型 (`tthin`) の補正キック (7.9)、CALC の 2 次の分割 (`tthine`)、フィードダウン、非線形フリンジ (Maxwell から) | 03 (§8 の力勾配型の係数)、付録 C、02 | ✓ |
| [08_mult.md](08_mult.md) | **多極 MULT**。ポテンシャルの展開と K・SK の意味 (8.3)(8.4)、基準面、ANGLE = 0 の分割 (厳密な四極 + 双極の本体と薄いキックの対称な 2 次分割、(8.7)(8.8))、刻みの数、フリンジ、ずれ、ANGLE ≠ 0 の $A_s$ を Maxwell 方程式から導く ((8.13)、ヘルプの $g_{kn}$ との食い違い) | 04、07 (03) | ✓ (CHI1・CHI2・DZ は `tsolrot` の式を剛体変換と数値で比べ、CHI1・CHI2 の符号は gs で確認。DZ の符号の gs での確認と、RF・放射・ソレノイドつきは範囲外) |
| [09_solenoid.md](09_solenoid.md) | **ソレノイド**。縦磁場 $b_z$ の中の四極の本体: $H_2$ の厳密解 ($w_1$、$w_2$、固有モード、(9.1)〜(9.7))、$z$ の更新 (9.8)、$\Delta H$ のラーモア回転 (9.9)、Strang 分割、領域の端の座標の切替、端部 (DISFRIN)、ヘルプ ↔ `tzparams` の対応表 | 04、03、06 (§4・§9.3) | ✓ (領域の端 `trots` と取り付け誤差 `tsolrot` の $B_z = 0$ の枝は、剛体回転 + 面への戻しと数値で一致。傾いた枝の符号の誤り B337 は gs で確認。`tsgeo` の幾何・放射・スピンは範囲外) |
| [10_cavity.md](10_cavity.md) | **加速空洞 (CAVI)・TCAVI**。$\Delta E$ から $\delta$・$z$・$p_x$ の更新 (時間を保つ、(10.1)〜(10.6))、同期位相と `offset`、横方向の依存 (V1・V20・V11・V02) と Panofsky–Wenzel、非相対論の補正 ($I_0$)、長い空洞の分割 (重み `ws`)、$p_0(s)$ の変化、端の効果 $H_f$ (Maxwell から)、TCAVI | 01、02、06 (端) | ✓ (TRPT の写像・CALC は読みだけ) |
| [11_misalignment_and_coord.md](11_misalignment_and_coord.md) | **取り付け誤差と COORD**。誤差が力学でなく座標の正準変換であることを、剛体運動 + 直線の面への戻し (11.1)〜(11.5) から導く。`tcoord`・`tcoorde` の 6×6 (11.6)(11.7)、COORD の DIR (積の順序がヘルプと逆。gs で K64 の形が逆変換を作ることを確認)、DX・DY・ROTATE の順序と符号、偏向磁石のロール (`tbrot`)、MARK・APERT・MAP は力学でないこと | 01、02 | ✓ (`tsolrot` の DZ・CHI3 の符号は読みだけ。CHI1・CHI2 の符号は gs で確認) |
| [12_linear_optics.md](12_linear_optics.md) | **行列から光学へ**。閉軌道の Newton 法 (`tcod`、2 次収束、(12.1))、周期解と分散 $(1-M_4)^{-1}m_6$ (12.2)、x–y 結合の分解 (`qmdiag`: ヘルプの $R$ と K64 の閉じた式、(12.3)〜(12.7))、Twiss と伝搬 (12.9)、色収差、拡張 Twiss の $H$ | 02、04、05 (要素の行列)、11 | ✓ (`qmdiag` の特別な場合・RADCOD・`tecalc` の $V$ は読みだけ。偏向ありの色収差は gs・追跡と一致 (B325)) |
| [13_radiation.md](13_radiation.md) | **放射 (kinematical method)**。曲げ角 $\phi$ と $\rho_r$、スペクトルの積分 (13.1) と光子 1 個の平均・2 次モーメント $8/(15\sqrt3)$・$11/27$ (13.2)、光子の発生率 (13.3) と `anrad`・`cuc`・`cave`・`cuu`、追跡の 1 スライス (`tradk1`: 運動量の縮み、$-\tfrac12dp_x\,dg$ と $al/3$)、FLUC のポアソン過程と `drndsr`、CALC の励起 (`tradke` の `dee`)、放射積分 | 01、10 ($z$ の更新で時間を保つ)、05 (偏向) | ✓ (RADCOD・RADTAPER・`tr1` の導出・分割の定数は未確認) |
| [14_emittance.md](14_emittance.md) | **平衡エミッタンス**。$\Sigma = M\Sigma M^\top + \Delta$ の導出 (14.2) と解の存在、$\Delta$ と $D$ の組み立て (14.3) (`tmulbs`)、`tecalc` (正規座標、減衰率 (14.5)(14.6)、分配数)、各モード $\varepsilon_k = \bar\Delta_k/(1-e^{-2a_k})$ (14.7)、21 成分の連立方程式 `btr` (14.8)、同期運動 (14.9)(14.10) と RFSW・MINCOUP、有限の $\nu_s$ の補正、結合のあるリングの $\varepsilon_y$。K64 の誤りの疑いなし | 12 (1 周の行列)、13 (励起 $\Delta_i$) | ✓ (`tnorm` の縮退・`btr` のスケーリング・IBS・SynchroBeta の閉じた式は未確認) |
| [15_spin.md](15_spin.md) | **スピンと偏極**。Thomas-BMT (静止系の歳差 + Thomas 歳差、(15.5)、縦・横の係数 $(1+a)$・$(1+a\gamma)$)、1 スライスの回転 `sprot` (15.9)(15.10)、軌道との結合 $D$ (15.12)、`spnorm`、SLIM の $N$ (15.13) と脱偏極率 (15.15)、平衡偏極度 (15.16)、Sokolov-Ternov の定数が `anrad`・`cuc`・`cave`・`cuu` から出ること (15.20)、DK の $11/18$ (15.21)。K64 の誤り: B336・B56 (確定)、B55・B125 (原因は推定) | 13、14、12 | ✓ (ST・DK の QED の導出、`spdepol` の級数の係数、高次共鳴は未確認) |
| [16_undulator_beambeam.md](16_undulator_beambeam.md) | **アンジュレータ (UND) とビーム・ビーム (BEAMBEAM)**。ヘルプに節がないのでソースから。UND: $A_x, A_y$ の模型と $\nabla\times B = 0$ の条件 (16.2c)(16.2e)、傍軸の $H$、陰的な 1 次のシンプレクティック写像 (16.4)(16.5)。BEAMBEAM: 2 次元ガウス分布のキック (16.6)〜(16.8)、$\delta$ のキック (16.9)、スライスの 6 次元写像 (16.10)、強ビームの包絡とスライス (16.11)、交差角の写像 (16.12) の導出、ビームストラールング (16.13)。K64 の誤り: B334・B335 (確定)、B37・B34 (gs で再現)、B78 (読み) | 13、03、02、付録 C | ✓ (交差角の幾何の読みと密度の変換との整合は未確認。UND の磁場つきの $z$ の絶対値は未確認) |
| [17_collective.md](17_collective.md) | **集団効果**。ヘルプに式が無いので、標準の物理から導いてソースと対応させる。空間電荷 WSPAC ($1/(\beta^2\gamma^3)$、ガウス分布のキック、線形のレンズ、チューンシフト)、ウェイク (自己項の 1/2、K64 の切片の方法)、SPAC・PSPAC (連続の式)、Touschek の損失率 (17.30)〜(17.33)、IBS の拡散行列、CSR の自由空間の定常ウェイク、Haissinski 方程式 (17.49)。**導出した範囲とソースの対応表だけの範囲は、章の冒頭の表と §12 に明記**。gs を走らせた比較は、WSPAC の縦のキックの基準と B133 の NaN の再現だけ | 16 (2 次元ガウス分布の電場)、14、13 | ✓ (WSPAC の縦の力の基準は未決。B127・B89 など。SPAC・PSPAC のメッシュの離散化、IBS の Coulomb 対数、CSR のダクトは未導出) |
| [18_nonlinear_bridge.md](18_nonlinear_bridge.md) | **非線形への橋渡し**。要素の写像の合成 = 1 周の写像、リー表現 $F = -h_3 - h_4$ (18.18)、共鳴駆動項 $h_{jklmp}$ (18.19)〜(18.22)、ADTS は 1 次で 8 極・運動学・フリンジから (18.24)〜(18.27)、6 極は 2 次の正規形で (18.32)〜(18.36)、クロマティシティ (18.37)、共鳴の近く、周波数マップ・LMA の式、追跡の写像から係数を取り出す方法 (18.46)(18.47)。§3〜§4 は導出と sympy・追跡の確認。pysad との比較 (§6 の第 2 表) は docs/24〜26 からの転記 | 02〜11 の各要素の章、付録 C、03 (BCH) | ✓ (導出は薄い 6 極・8 極まで。厚い要素の閉形式、偏向磁石の 3 次の生成関数、$\delta \ne 0$ は未導出) |
| [C_poisson_lie.md](C_poisson_lie.md) | 付録 C: ポアソン括弧 (C.1) と $\exp(:f:)$ (C.7)、ドリフト・集束四極・6 極の例 (C.8)〜(C.12)、合成の順序、BCH の導出 (C.14)、SAD のヘルプの記法との対応 (§8) | なし (03・07・16・18 章の前に読むとよい) | ✓ |
| (独立した章なし) | 付録 A: ヘルプの式と K64 のソースの食い違い・誤植。各章の付録 A と、[00_overview.md](00_overview.md) §7.1 の集約にある | | |
| (独立した章なし) | 付録 B: 確認スクリプトの一覧。下の「確認スクリプトの実行方法」 | | |

読む順の目安: **00 (全体像) → 01 → 01a (導出を詳しく追うとき) → 02 → 04 → 05**。ヘルプの $\exp(:H:)$ の記法は付録 C、分割の一般論は 03。そのあと、要素別に拾い読みしてよい。(06 端部、07 多極、08 MULT、09 ソレノイド、10 空洞、11 取り付け誤差。)リング全体の話は **12 (光学) → 13 (放射) → 14 (エミッタンス) → 15 (スピン)**、挿入光源・衝突は 16、集団効果は 17 (16 の 2 次元ガウス分布の電場が前提)、非線形 (共鳴・ADTS) は 18 (02〜11 と付録 C が前提)。

## 共通の記号の表 (最小限)

詳しくは各章の「記号と単位」の表。

| 量 | 意味 | 単位・約束 |
|---|---|---|
| $(x, p_x, y, p_y, z, \delta)$ | SAD の正準変数 | $x, y, z$ は m。$p_x, p_y$ は $p_0$ で規格化した正準運動量。$\delta = p - 1$。先頭が $z > 0$ |
| $p = 1 + \delta$ | 全運動量の規格化値 (設計運動量 $p_0$ に対して) | 無次元 |
| $q_x = p_x/(1+\delta)$ | 追跡の内部変数 (角度に近い) | 追跡 (`tquad` など) だけ。行列 (CALC) は正準運動量 |
| $dv = 1 - v/v_0$ | 速度の差 | $z' = -dv$ (01 章 §4) |
| K1、K2 … | 積分強度 ($K1 = B'L/B\rho$ など) | 1/m、1/m² …。K1 > 0 は水平収束 |
| $\rho$、$\rho_b$ | 曲率半径 | 偏向磁石の章で定義 |
| cod | 閉軌道 | 正準運動量の 6 成分 |
| `trans(6,12)` | CALC・Emittance[] の行列。1:6 列が $T$、7:12 列が放射による微分 (減衰の行列 $D$。Emittance[] のとき。14 章 §2)。量子励起は別の配列 `beam` に持つ | |

## ヘルプの原文

各章が「ヘルプ」と言うのは、K64 版に同梱の `Documents/SADHelp.html` (画像は同じフォルダの `SADHelp_img`。CERN 版と同系統) の原文で、式・係数・記号を読んで照合してある。ヘルプの式は、TeX 版 (`EquAlign` の 1 つめ) と平文版 (2 つめ) が併記されていて、**両者が食い違う箇所がある** (BEND の線形フリンジ $V$、本体の $p_{x2}$、SEXT〜DODECA の説明文)。各章の付録 A に、原文の式を引いて「原文で確認」「確定した食い違い」「疑い」に分けて書いた。ヘルプには、ポアソン括弧・$\exp(:H:)$ の向き・積の順序の定義が無い。向きは式どうしの整合から確定した ([C_poisson_lie.md](C_poisson_lie.md) §8.2。$\exp(:H:)$ は $H$ (長さをかけた量) を時間 1 のハミルトニアンとする流れ)。

## 確認スクリプトの実行方法

**前提**: 確認 script は、このリポジトリの pysad で動かす (`scripts/_common.py` がリポジトリのルートを読む)。別の場所の pysad を使うときは、環境変数 `PYSAD_SRC` にそのルートを指定する。v2 の結果は、四極の線形フリンジの F1 の符号を直した pysad (B323。v2 の追跡が CALC と一致する) のもので、それより前の版では `quad_04_matrix_vs_map.py` の (f) の v2 の行が k64 と同じ値になる。

**k64 と v2 の結果**: K64 の誤りを測る script は、k64 (K64 と同じ動作) と v2 (誤りを直した動作) の結果を分けて出す。`cav_01`・`cav_02_derivations`・`mult_03`・`mult_06`・`sol_03`・`bb_01`・`und_01`・`coll_01` は 1 回の実行で両方 (出力の `k64`・`v2` の行)。`bend_03`・`bend_04`・`bend_07`・`edge_03` は、既定が k64 (`outputs/<名前>.out.txt`)、環境変数 `GUIDE_MODE=v2` で v2 (`outputs/<名前>.v2.out.txt`)。再実行は `outputs/` の保存した出力と照らすこと (数値は、数値微分の刻みと丸めの範囲で変わる)。

スクリプトは `physics_guide/scripts/` にあり、リポジトリのルートから実行する (Python 3.12。pysad は同じフォルダのものを使うので、インストールや `PYTHONPATH` は要らない。numpy・scipy・matplotlib が要る):

```
py -3.12 physics_guide/scripts/quad_01_h2_exact.py
py -3.12 physics_guide/scripts/quad_02_dh_drift.py
py -3.12 physics_guide/scripts/quad_03_integrator_order.py      # 図 physics_guide/figures/quad_integrator_order.png も作る
py -3.12 physics_guide/scripts/quad_04_matrix_vs_map.py
py -3.12 physics_guide/scripts/quad_05_fringe.py
py -3.12 physics_guide/scripts/quad_06_invariants.py
py -3.12 physics_guide/scripts/drift_01_h_to_map.py             # 02 章 (ドリフト) の確認 (drift_01〜drift_03)
py -3.12 physics_guide/scripts/integ_01_bch_force_gradient.py   # 03 章 (分割の一般論) の確認 (integ_01、integ_02)
py -3.12 physics_guide/scripts/thin_01_potential_kick.py        # 07 章 (薄い多極) の確認 (thin_01〜thin_03)
py -3.12 physics_guide/scripts/bend_01_h2_body.py               # 05 章 (偏向磁石) の確認 (bend_01〜bend_04)
py -3.12 physics_guide/scripts/edge_01_gauge_generators.py       # 06 章 (端部) の確認 (edge_01〜edge_04)
py -3.12 physics_guide/scripts/sol_01_h2_exact.py               # 09 章 (ソレノイド) の確認 (sol_01、sol_02)
py -3.12 physics_guide/scripts/drift_04_help_convention.py     # ヘルプ原文の確認 (drift_04、quad_07、bend_05、thin_04。各章の付録 A)
py -3.12 physics_guide/scripts/mult_01_as_expansion.py          # 08 章 (MULT) の確認 (mult_01、mult_02)
py -3.12 physics_guide/scripts/cav_01_energy_map.py            # 10 章 (空洞) の確認
py -3.12 physics_guide/scripts/mis_01_coord_geometry.py        # 11 章 (取り付け誤差・COORD) の確認 (mis_01、mis_02)
py -3.12 physics_guide/scripts/opt_01_linear_optics.py          # 12 章 (行列から光学へ) の確認
py -3.12 physics_guide/scripts/rad_01_kinematical.py            # 13 章 (放射) の確認
py -3.12 physics_guide/scripts/emit_01_equilibrium.py           # 14 章 (平衡エミッタンス) の確認
py -3.12 physics_guide/scripts/spin_01_thomas_bmt.py            # 15 章 (スピン) の確認
py -3.12 physics_guide/scripts/und_01_field_map.py              # 16 章 (UND・BEAMBEAM) の確認 (und_01、bb_01。bb_01 は -W ignore を付けると scipy の警告が出ない)
py -3.12 -W ignore physics_guide/scripts/bb_01_kick_slice.py
py -3.12 -W ignore physics_guide/scripts/coll_01_spacecharge_wake.py   # 17 章 (集団効果) の確認
py -3.12 physics_guide/scripts/ham_01_lorentz_potential.py      # 01a、付録 C の sympy の確認 (ham_01〜ham_07)
```

結果は標準出力と `physics_guide/outputs/<スクリプト名>.out.txt` に出る (UTF-8)。本文に引用した数字は、この出力のもの。スクリプトは、どれも数十秒以内。`physics_guide/scripts/_common.py` が共通部 (リポジトリのルートを `sys.path` に足す、出力の保存、日本語フォントの設定、四極 1 台のラティスの作成)。

| スクリプト | 章 | 確認すること |
|---|---|---|
| `quad_01_h2_exact.py` | 04 | $H_2$ の厳密解 (行列、$z$ の更新) と pysad の本体・`transfer_matrix` との一致 |
| `quad_02_dh_drift.py` | 04 | $\Delta H$ の解 (運動学的ドリフト) |
| `quad_03_integrator_order.py` | 04 | Strang (2 次)・Yoshida (4 次) の誤差の次数、刻みの数の表、図 |
| `quad_04_matrix_vs_map.py` | 04 | CALC の行列と追跡の写像の微分の一致、$z$ の行、シンプレクティック性 |
| `quad_05_fringe.py` | 04 | フリンジ (母関数、Maxwell の場の端の積分、F1・F2、シンプレクティック性) |
| `quad_06_invariants.py` | 04 | 保存量と分割の誤差 |
| `quad_07_help_checks.py` | 04 | ヘルプ原文: 線形フリンジの $b$ の $1/p$、solution-H2 の $z$ の式、F1 の符号 |
| `drift_01_h_to_map.py` | 02 | $H$ の偏微分・$z'$ の整理・$dv$ (sympy)、閉じた式と DOP853・pysad の追跡の比較、厳密 = 近軸 × $D$、DISKIN (pysad は未実装) |
| `drift_02_linearization.py` | 02 | 6×6 の偏微分 (sympy) と `tdrife1` の式、pysad の行列と追跡の数値微分、シンプレクティック性と $z$ の行 |
| `drift_03_r56_example.py` | 02 | 最短の例: ドリフトを 1〜4 回通った後の $z$ (3 GeV・10 MeV)、4 つのドリフトの $T_{56}$ |
| `drift_04_help_convention.py` | 02、付録 C | ヘルプの $\exp(:H:)$ の向きの確定、DRIFT の $E/v_0$ の符号の食い違い (sympy) |
| `integ_01_bch_force_gradient.py` | 03 | 自由代数の BCH (sympy): Strang・Yoshida の 3 次の係数、力勾配型の $t$・$c_3$・$c_5$ ($\alpha, \beta, \gamma$)、K64 の `tthin` の補正キックと記号的に一致、`tthine` の分割 |
| `integ_02_order_symplectic.py` | 03 | 1 自由度の系で、Strang・Yoshida・力勾配型・RK4 の誤差の次数、シンプレクティック性、長時間の $H$ の誤差 |
| `thin_01_potential_kick.py` | 07 | 多極のポテンシャル (調和・規格化)、$\exp(:f:)$ の級数が 2 項で止まる、pysad の薄い多極と閉じた式、フィードダウン (DX・DY) |
| `thin_02_fourth_order.py` | 07 | 長さのある多極の `tthin` (4 次) を厳密な積分と比較: 誤差の次数 (L を 2 倍にした比)、$\gamma$ の項の効果、CALC の `tthine` (2 次) とのヤコビアンの違い |
| `thin_03_fringe.py` | 07 | 多極 ($m = 2$〜6) の非線形フリンジの位置のずれ (Maxwell から導いた式と `ttfrin`)、運動量・$z$・シンプレクティック性、6 極・8 極のローレンツ力の数値積分との比較 |
| `thin_04_help_order.py` | 03、07 | ヘルプ原文: SEXT〜DODECA の並び (原文は非対称で 2 次、対称形は 4 次以上)、$V_n$ の符号 |
| `mult_01_as_expansion.py` | 08 | ANGLE ≠ 0 の $A_s$: ヘルプと K64 の $g_{kn}$、Maxwell 方程式の残差 (sympy) |
| `mult_02_tracking.py` | 08 | MULT の追跡と厳密な ODE の比較 (`ndiv` の式・2 次の誤差、SK$n$ と ROTATE、DX・DY、ANGLE ≠ 0 の K2) |
| `cav_01_energy_map.py` | 10 | CAVI の薄い写像 (追跡との一致)、シンプレクティック性、非相対論の補正と $I_0$、重み `ws`、TCAVI、端の収束の $1/\beta$ |
| `cav_02_edge_lorentz.py` | 10 | CAVI の端の収束・エネルギー変化の $1/\beta$ を、Maxwell の場のローレンツ力の数値積分と gs の保存した出力で確認 (K64 の誤り、v2 は修正) |
| `mis_01_coord_geometry.py` | 11 | ヘルプの回転行列と `tcoord.f` の $r_{ij}$ (DIR ≠ 0 は不一致)、独立な剛体運動 + 面への戻しと追跡・CALC の一致、6×6 の解析式と数値微分、シンプレクティック性、DIR の非可逆 |
| `mis_02_element_misalign.py` | 11 | QUAD の DX・DY・ROTATE の順序と符号、BEND の `tbrot` (DROTATE・CHI2) と支点まわりの剛体回転、直線の MULT の CHI1・CHI2・DZ の追跡と `tsolrot` の書き写しの合成の一致、MARK・APERT |
| `opt_01_linear_optics.py` | 12 | 閉軌道の Newton 法の収束、分散 $(1-M_4)^{-1}m_6$ と追跡の差分、$BAB^{-1}=P(\mu)$ と Twiss の伝搬 (sympy)、`qmdiag` の式で $RMR^{-1}$ がブロック対角、色収差、ヘルプの $H$ のシンプレクティック性 |
| `rad_01_kinematical.py` | 13 | 定数 `anrad`・`cuc`・`cave`・`cuu`、放射スペクトルのモーメント、`drndsr` のモーメント、偏向磁石 1 台の平均・分散、ずれた四極の損失、$-\tfrac12dp_x\,dg$ と $al/3$ の数値積分、$U_0 = C_\gamma E^4I_2/2\pi$ |
| `emit_01_equilibrium.py` | 14 | `calc6d` (`tecalc`) の結果と放射積分の式 ($U_0$・$J_x$・$\varepsilon_x$・$\sigma_\delta$・$\alpha_p$・$\nu_s$)、$\Delta = \Sigma - M\Sigma M^\top$ と 13 章の励起、正規座標の $\Sigma_n$、各モードの $\varepsilon_k$ の式 |
| `spin_01_thomas_bmt.py` | 15 | Thomas + 静止系 = BMT (sympy)、らせん軌道の BMT の DOP853 と 1 ステップ回転の積 (2 次)、平面の偏向 $a\gamma\theta$・縦磁場 $(1+a)\psi$、K64 の弦、定数 $c_{\rm ave}a_{\rm nrad}c_{\rm uc}^2 = r_e\bar\lambda_C$ と DK の 11/18、$NM = R_0N + [n_0]_\times D$、平面リングの SpinTune・PolarizationTime・Polarization |
| `und_01_field_map.py` | 16 | $\nabla\times\vec B = 0$ (sympy)・軸上の磁場、スライスの写像と DOP853 (1 次)、最大角 $F_0/K_z$、UND と DRIFT の $z$ の差 $= dv\,L$ |
| `bb_01_kick_slice.py` | 16 | Bassetti-Erskine のキックと $\delta$ のキック (ポテンシャルの数値積分、3 通りの楕円)、k64 の傾きの誤り (B34)、6 次元写像のシンプレクティック性・往復の恒等、ビームストラールングの定数と光子エネルギーの表 |
| `coll_01_spacecharge_wake.py` | 17 | 実験室系の力 $= eE'/\gamma$ (sympy)、WSPAC のキック (横・$\delta$・線形のレンズ) と 2 次元ポテンシャルの数値積分、ウェイク (ガウス + 指数関数の平均の損失の解析式、横ウェイクの平均キック) |
| `bend_01_h2_body.py` | 05 | $H_2$ の展開・運動方程式・厳密解、$z$ の更新 (K64 の `xsxkx` の符号)、分散・$R_{56}$ |
| `bend_02_arc_faces.py` | 05 | K1 = 0 の円弧と端面角の厳密解 (実験室系の幾何・曲線座標の $H$ の ODE との比較)、端面の行列 |
| `bend_03_fringe.py` | 05 | 端の磁場、Maxwell フリンジ、F1 (線形フリンジ)、CALC の `tbedgemaxwell` のシンプレクティック性 |
| `bend_04_matrix_vs_map.py` | 05 | CALC の行列と追跡の写像の関係、段ごとの比較、端面の 2×2 行列 |
| `bend_05_help_checks.py` | 05 | ヘルプ原文: 線形フリンジ $V$ の TeX 版・平文版、本体の $s$・$p_{x2}$、非線形フリンジの $p_{y2}$ |
| `edge_01_gauge_generators.py` | 06 | $\nabla\times\vec A = \vec b$ (偏向・四極・$2m$ 極・ソレノイド)、端の生成関数 $f = \int H_1ds$ から (4.27)・(7.17)・(5.35)・DISFRIN の $H$ が出る (sympy)、偏向の $y^4$ の項 |
| `edge_02_generating_function.py` | 06 | 母関数 $G$ = 点変換 $x + V + \frac12V\cdot\nabla V$ (sympy)、厳密な $\exp(:f:)$ との差 ($K^3$)、$z$ の更新 ($\partial G/\partial p$) |
| `edge_03_bend_maxwell_recheck.py` | 06 | 偏向の Maxwell フリンジの因子 $p$ (ローレンツ力の積分、CALC の COD の更新と解析行列の比較) |
| `edge_04_solenoid_fringe.py` | 06 | `tsfrin` = $f$ の厳密な流れ、Maxwell の端の場のローレンツ力の積分との比較 |
| `sol_01_h2_exact.py` | 09 | 特性方程式と $w_1$・$w_2$ (sympy)、ヘルプの式・K64 (`_TZ`) と行列指数の一致、$z$ の更新、$\Delta H$ の解 (ヘルプの $1/B_z$ の欠落)、固有モード |
| `sol_02_chain.py` | 09 | SOL + QUAD + SOL の追跡と、端の流れ + 全 $H$ の ODE の基準の比較、DISFRIN |
| `ham_01_lorentz_potential.py` | 01a | ベクトル恒等式、$dA/dt$、一般化力 (追加項)、$\vec p = \gamma m_0\vec v + e\vec A$、ラグランジュ方程式 |
| `ham_02_legendre.py` | 01a | ルジャンドル変換、$H = c\sqrt{(\vec p - e\vec A)^2 + m_0^2c^2} + e\phi$ |
| `ham_03_frenet_f3.py` | 01a | 母関数 $F_3$ の $\vec P$、ポアソン括弧、$A_s$ と磁場 |
| `ham_04_t_to_s.py` | 01a | $t \to s$: $P_t = -H$、$\tilde H = -p_s$、陰関数の微分 |
| `ham_05_expansion.py` | 01a | 2 次の展開、偏向磁石・四極の運動方程式、展開の誤差の振幅依存性 |
| `ham_06_series.py` | 01a、04 | 展開の途中式 (series)、偏微分の 1 項ずつの表、$\Delta H$ の展開 |
| `ham_07_lie_operator.py` | 付録 C | ポアソン括弧、$\exp(:f:)$ の例、合成の順序、BCH、線形写像 |
| `bb_02_crossing_angle.py` | 16 | BEAMBEAM の交差角の写像 (16_undulator_beambeam.md §8、(16.12)) の導出の確認 |
| `bb_03_kick_derivations.py` | 16 | BEAMBEAM の途中式の確認 (16_undulator_beambeam.md §6〜§9) |
| `bb_04_gap_fills.py` | 16 | 16 章の補足の途中式の確認 (§3.3 の 1 次精度、§6.1 の遠方の U、§6.3 の K と z、§7.2 の Schur 補行列、§8.2 の ct = -z) |
| `bend_06_derivations.py` | 05 | BEND の章 (05_bend.md) で、途中式を足した箇所の確認 (sympy・mpmath。pysad は使わない) |
| `bend_07_b1_estimate.py` | 05 | 付録 B-1 (CALC の tbedgemaxwell の COD の更新が因子 p を落とす疑い) の大きさの見積りと、差し替えの試験 (05_bend.md §9、付録 B-1) |
| `bend_08_lprime_general.py` | 05 | BEND の章 (05_bend.md) §6.4 (5.43) の L' の補正を、一般の ψ1 ≠ ψ2・斜め入射・出口まで広げて確かめる (numpy・scipy・mpmath・sympy。pysad は使わない) |
| `bend_09_algebra_steps.py` | 05 | BEND の章 (05_bend.md) で、紙の上で 1 段ずつ追う導出の各行を sympy・mpmath (40 桁) で確かめる (pysad は使わない) |
| `bend_10_k1_bend_exact_and_fringe.py` | 05 | K1 ≠ 0 の偏向磁石 1 台の写像を、独立なローレンツ力の積分と比べる: 本体の合成、追跡の端の四極のフリンジ、v2 の CALC の写像と行列、F1 つきのときの K1 の配り方 (05_bend.md §8) |
| `cav_02_derivations.py` | 10 | 空洞の章 (10_cavity.md) の補完 |
| `cav_03_symplectic_proofs.py` | 10 | 空洞の章 (10_cavity.md) の補完: シンプレクティック性の議論に出る式の確認 |
| `coll_02_touschek.py` | 17 | Touschek 効果の導出の確認 (17_collective.md §10) |
| `coll_03_laslett.py` | 17 | WSPAC のチューンシフトと Laslett の式 ((17.9) の離散和) の再確認 (17_collective.md §4.4) |
| `coll_04_csr_haissinski.py` | 17 | CSR (自由空間・定常) と Haissinski 方程式の導出の確認 (17_collective.md §11、§12) |
| `coll_05_spac_pspac.py` | 17 | 空間電荷 SPAC・PSPAC の導出の確認 (17_collective.md §9、§10) |
| `coll_06_ibs.py` | 17 | IBS (INTRA) の導出の確認 (17_collective.md §12) |
| `coll_07_wake_slices.py` | 17 | ウェイクの切片の方法 (txwake の直訳 wake.WakeKick) の粗視化の誤差の粒子数依存 (17_collective.md §6.3) |
| `coll_08_derivation_steps.py` | 17 | 17_collective.md の途中式の確認 (本文は紙の上で追える形に書いてある。ここは検算) |
| `coll_09_touschek_closed.py` | 17 | Touschek の式の補足の確認 (17_collective.md §8.2・§8.5): H(ε) の閉じた形と D(ε)、同種の電子の断面積、Rutherford 散乱の b と θ、修正 Bessel 関数のロンスキアン |
| `coll_10_sr_spectrum_steps.py` | 17、13 | シンクロトロン放射のスペクトルの導出の各段の確認 (17_collective.md §10.1、13_radiation.md §3.1): 放射積分の恒等式、Larmor・Liénard、Airy 関数の 2 乗の角度の積分、F(y) の 3 つの形、ψ 積分 |
| `coll_11_csr_duct_operator.py` | 17 | ダクトの中の CSR の場の方程式 (K64 の CSRMatrix の差分行列) の確認 (17_collective.md §10.5): 導波管のモードの固有値、曲がったダクトの係数、E_r と結合の係数 |
| `coll_12_spac_gaussian_pipe.py` | 17 | 3 次元ガウス束の空間電荷の蹴りの平均 (自由空間と導体の管の中) と、pysad (v2) の SPAC の追跡の確認 (17_collective.md §7.5)。粒子ごとの数値積分の落とし穴の例を含む |
| `drift_05_expansions.py` | 02 | 02 章 (ドリフト) の途中式を sympy で確かめる (本文に書き足した展開の確認) |
| `drift_06_steps.py` | 02 | 02 章の途中式の確認 (本文に書き足した展開) |
| `edge_05_derivation_steps.py` | 06 | 端部 (06_edge_fringe.md) の途中式の確認 (sympy) |
| `edge_06_derivations.py` | 06 | 端部 (06_edge_fringe.md) の第 2 回監査で足した途中式の確認 (sympy / numpy / scipy) |
| `edge_07_mult_gs.py` | 06 | MULT の端部 (06_edge_fringe.md §9.2) の、SAD 本体 (gs) との比較 |
| `emit_02_syncbeta.py` | 14 | 平衡エミッタンス (14_emittance.md) の補足の確認: 有限のシンクロトロンチューンの補正、tnorm・tsymp、btr、結合のあるリング |
| `emit_03_derivations.py` | 14 | 14_emittance.md の補足の代数 (sympy): tsymp の収束、btr の対角の置き換え、縦 2x2 の κ と νs、有限の νs の効果で使う 1 次の摂動の式 |
| `emit_04_gaps.py` | 14 | 14_emittance.md の途中式の補足 (sympy・numpy。pysad は使わない) |
| `emit_05_damping_sum.py` | 14 | `tecalc` の減衰率 (1 次の摂動) と厳密な対数減衰率、Robinson の和 2U0/E0。1 周の励起の δδ 成分が局所の励起の和より $J_zU_0/E_0$ 小さいこと (14_emittance.md §3.2・§4.2) |
| `ham_08_bch_jacobi.py` | 付録 C | 付録 C の途中式の確認 (本文に書き足した展開) |
| `ham_09_derivation_steps.py` | 01a | 01a 章の途中式の確認 (本文に書き足した展開) |
| `ham_10_audit_steps.py` | 付録 C | 付録 C の途中式の確認 (本文に書き足した展開) |
| `ham_11_curvilinear_steps.py` | 01a | 01a 章 §9 の途中式の確認 (本文に書き足した展開) |
| `integ_03_expansions.py` | 03 | 03 章の途中式の確認 (本文に書き足した展開) |
| `integ_04_bch5_steps.py` | 03 | 03 章 §5・§8.3 の 5 次の BCH を、手で追える形に展開した確認 (自由 Lie 代数) |
| `mis_03_derivations.py` | 11 | 取り付け誤差と COORD の章 (11_misalignment_and_coord.md) の補完 |
| `mis_04_gaps.py` | 11 | 11 章 (11_misalignment_and_coord.md) の途中式の確認。本文の各中間式を sympy で 1 つずつ確かめる |
| `mult_03_Lprime.py` | 08 | ANGLE != 0 の MULT の L' (フリンジ長さの補正) の二重適用の疑い (08_mult.md §6.4 項 4) |
| `mult_04_derivations.py` | 08 | 08_mult.md の途中式の確認 (sympy / numpy) |
| `mult_05_edge_v2_vs_k64.py` | 08 | MULT の端面の角 (AE1) の kick: K64 の tmulk (08_mult.md の式 (8.9)) と、pysad v2 の厳密な面の幾何 (_mult_edge_exact + 縦の蹴り) の比較 (§4.4) |
| `mult_06_gaps.py` | 08 | 08_mult.md の第 2 回監査で足した途中式の確認 (sympy / numpy / scipy) |
| `nl_01_lie_rdt_adts_derivations.py` | 18 | 非線形への橋渡し (18_nonlinear_bridge.md) の式の導出を sympy で確かめる |
| `nl_02_adts_formula_vs_tracking.py` | 18 | 1 周の写像の 2 次の摂動 (18_nonlinear_bridge.md §3.7〜3.8) の式を、薄い 6 極・8 極の列の写像の追跡と比べる |
| `nl_03_gap_fills.py` | 18 | 18 章の補足の途中式の確認 (§3.4 のヤコビ恒等式と 3 つの指数の積、§3.8 の起点の独立性、§3.10 の共鳴近傍のハミルトニアン、§3.12 の Hann 窓の裾) |
| `opt_02_chromaticity.py` | 12 | 偏向磁石のあるリングの色収差 (12_linear_optics.md §7、付録 B) |
| `opt_03_qmdiag_etwiss.py` | 12 | 12 章 (12_linear_optics.md) の補完: qmdiag の代数的な証明、特別な場合、拡張 Twiss (etwiss2ri・tfetwiss) |
| `opt_04_gaps.py` | 12 | 12 章 (12_linear_optics.md) の導出の途中式の確認 (本文の補足の式 (12.10)〜(12.12)と、§3.2・§5・§6・§7・§8 の途中式) |
| `opt_05_bend_edge_chromaticity.py` | 12 | 偏向磁石の硬い端の縦磁場による垂直の蹴り $\Delta p_y = \mp h\,y\,p_x/p_z$ と、垂直の色収差への寄与 (12_linear_optics.md §7 の (12.12a))。追跡とフリンジなしの写像の差 0.044 の内訳 |
| `opt_06_bend_k1_fringe_tune.py` | 12 | $K_1 \ne 0$ の偏向磁石の両端の四極のフリンジによる、$\delta^2$ に比例するチューンのずれ (12_linear_optics.md §7 の (12.12b))。式・フリンジの有無の CALC の差・追跡との差の比較 (ASTRID2) |
| `quad_08_derivations.py` | 04 | 04_quad.md の途中式を sympy・数値で確かめる (本文の「展開」の各行に対応) |
| `quad_09_fringe_noise.py` | 04 | 04_quad.md §7.2 の検証: 非線形フリンジと Maxwell の場の端の ODE の差 (相対 0.1〜3%) の中身を調べる |
| `quad_10_gaps.py` | 04 | 04_quad.md の第 2 回の監査で足した途中式 (Q-01〜Q-12) を sympy・mpmath で確かめる |
| `rad_02_derivations.py` | 13 | 放射の章 (13_radiation.md) の補完 |
| `rad_03_gaps.py` | 13 | 放射の章 (13_radiation.md) の途中式の確認 (本文の各式を 1 行ずつ確かめる) |
| `rad_04_fringe_f1_ramp.py` | 13 | フリンジ F1 のある BEND・QUAD の放射。線形の立ち上がりの模型の式と、pysad の追跡・`Emittance[]` の比較 (13_radiation.md §4.7)。図 `figures/rad_fringe_f1_u0.png` |
| `rad_05_edge_angle_damping.py` | 13 | 端の角のある偏向磁石の、放射積分 $I_4$ の端の項と減衰分配 $J_x$。v2 は式と 5e-5、k64 は端の項を 2 倍にした値と 3e-4 (13_radiation.md §4.8) |
| `rad_06_quad_f1_tracking_vs_emit.py` | 13 | F1 つきの QUAD 1 台の放射損失を、追跡と `Emittance[]` の経路で比べる (両方とも F1 による減りが無い。docs/30 の B344) |
| `rad_07_photon_sampler_moments.py` | 13 | 追跡の量子励起の光子の抽出: エネルギーの抽出の式のモーメント (厳密な値と 5 桁)、偏向磁石 1 台の FLUC の追跡の平均の損失と励起 (13_radiation.md §4.9。docs/30 の B347) |
| `rad_08_bend_excitation_matrix_closed_form.py` | 13 | 扇形の偏向磁石 1 台の励起の行列の閉じた式と、`Emittance[]` の経路 (刻みの 1 次の偏り)・追跡の統計 (v2・k64) の比較 (13_radiation.md §6.4。docs/30 の B76) |
| `rad_09_emitdiv_convergence_ring.py` | 13 | リングの `Emittance[]` の εx の EMITDIV への依存 (刻みの 2 次)。v2 の既定で残る差 (13_radiation.md §6.4) |
| `rad_10_one_turn_excitation_tracking_vs_emit.py` | 13 | リング 1 周の追跡 (FLUC ON) の共分散と `Emittance[]` の励起の行列。v2・k64・gs (13_radiation.md §6.4) |
| `rad_11_k64_random_generator_fluc_statistics.py` | 13 | K64 の乱数の周期 (2^30、数列 2 本) と、追跡と同じ手順で抽出した光子のエネルギーの和の統計 (13_radiation.md §6.4 の (8)。docs/29 の B8) |
| `rad_12_fluc_tracking_beyond_rng_period.py` | 13 | FLUC ON の 1 周の追跡の ⟨δ²⟩ を、粒子数と乱数の列を変えて比べる (周期を超えると精度が上がらない。13_radiation.md §6.4 の (8)) |
| `rad_13_tracking_damping_rates_vs_emit.py` | 13 | 追跡の 1 周の写像のヤコビアンの固有値から出した減衰率と `Emittance[]`。v2・k64・gs。K64 の追跡で作る平衡の水平エミッタンスの比 (13_radiation.md §6.4 の (9)。docs/30 の B76) |
| `rad_14_one_turn_excitation_pf_k1_zero_bends.py` | 13 | 勾配なしの偏向磁石のリング (PF) の 1 周の追跡 (FLUC ON) の共分散と `Emittance[]` の励起の行列。v2・k64 とも合う (13_radiation.md §6.4 の (7)) |
| `rad_15_kekls_tracking_excitation_and_damping.py` | 13 | 大きなリング A の、追跡の減衰と 1 周の励起を `Emittance[]` と比べる。v2 は一致、K64 の追跡は平衡の水平エミッタンスが 1.054 倍の計算 (13_radiation.md §6.4 の (9)。docs/30 の B76) |
| `sol_03_derivations.py` | 09 | ソレノイドの章 (09_solenoid.md) の展開の補完 |
| `sol_04_rotation_branches.py` | 09 | 領域と座標の切替 (09_solenoid.md §8、11_misalignment_and_coord.md §7) の式の確認 |
| `sol_05_gaps.py` | 09 | 09 章 (09_solenoid.md) の途中式の確認 (本文に書いた中間式を 1 つずつ確かめる) |
| `spin_02_derivations.py` | 15 | スピン (15_spin.md) の途中式の確認 (sympy・数値) |
| `spin_03_slim_mc.py` | 15 | SLIM の脱偏極率 (15.15) のモンテカルロ確認 (15_spin.md §6.2) |
| `spin_04_handwork_checks.py` | 15 | スピン (15_spin.md) の、紙の上で追う途中式の検算 (sympy・数値)。本文の手導出の各行を確かめる |
| `spin_05_sideband_steps.py` | 15 | スピンの側帯の項 (位相の変調を入れた脱偏極率) の導出の各段の確認 (15_spin.md §8.1): 1 要素の式、不変な場、勾配、模型の追跡との比較 (実行に数分) |
| `thin_05_derivations.py` | 07 | 07_thin_multipole.md の途中式の補完 (sympy) |
| `thin_06_seven_stage_bch.py` | 07 | 07_thin_multipole.md の §5・§6.2・§7・§9.1 の途中式の補完 (sympy、軽い常微分方程式) |
| `und_02_derivations.py` | 16 | UND の途中式の確認 (16_undulator_beambeam.md §3) |
| `var_01_expansions.py` | 01 | 01 章 (変数と約束) の途中式を sympy で確かめる |
| `var_02_steps.py` | 01 | 01 章の途中式の確認 (本文に書き足した展開) |

**環境の注意**: 四極の章の検算は数値 (numpy・scipy) で行う。導出の章 (01a と付録 C) の検算は sympy (`ham_*.py`。`py -3.12` に sympy 1.14 が入っていること。数秒) で行う。numba のキャッシュが古いときは `py -3.12 -m pysad.nbcache --force`。台本の実行 (`run_sad_string`) を使うので、SAD の Packages は要らない。

## 数式の書き方と HTML の注意

- 数式は md の中に TeX で書く: インラインは `$x_1$`、独立した行は `$$ ... $$`、式番号は `\tag{4.7}`。文字の `$` は `\$`。インラインの `$` の内側の前後は空白にしない (閉じる `$` の直後に数字を置かない)。コードブロックと、バッククォートの中の `$` は数式にならない。
- HTML は `py -3.12 tools/build_html.py --include-untracked physics_guide` で作る (md と同じ名前の `.html`)。数式 (TeX) は、HTML を作るときに KaTeX (Node.js が要る。`tools/katex/`・`tools/mathtex.py`・`tools/katex_render.js`) で HTML の部品にして埋め込む (`tools/README.md` の「数式」)。できた HTML は、開くときに JavaScript も外部通信も要らない。Node.js が見つからないときは、数式は TeX の文字のまま HTML に入り、警告が 1 回出る (`--require-math` を付けるとエラーで止まる)。変換できない数式は赤字の TeX のまま残り、文書名と行が警告に出る。
- 図は `physics_guide/figures/` に置き、md から相対パスで参照する (300 KB 以下の png。日本語のラベルは、スクリプトの `_common.font()` の設定で描く)。
- 文書間のリンクは `[04_quad.md](04_quad.md)` のような相対リンク。docs への参照は、`docs/<名前>` の形で統一する (docs の番号が変わったときの一括置換のため)。

## 書き方の約束 (章を足すときの手本)

四極の章 ([04_quad.md](04_quad.md)) の構成: 冒頭に「この章で分かること・前提・読む順」→ 1 結論 (数字つき) → 2 記号と単位 (SAD・K64・pysad の 3 列) → 3 ハミルトニアン → 導出 (4〜7) → 行列 (8) → 追跡の写像 (9) → 行列と追跡の関係の表 (10) → 放射などほかの章への参照 (11) → Fortran の対応表 (12。ファイル:行、サブルーチン、変数) → pysad の対応表 (13。関数、対応する Fortran、添字・符号・単位の注意) → 確認スクリプトと出力 (14) → 未確認・限界・使った条件 (15) → 付録 A (ヘルプとの違い)。

- 数式の番号は章ごとに (章番号.通し番号)。本文・Fortran の対応表・pysad の対応表の列に式番号を書く。
- 導出で、本質でない代数は確認スクリプトに回し、スクリプトの出力 (誤差の数字) を本文に引用する。独立な基準 (DOP853 の数値積分、複素ステップ微分、行列指数) で確かめる。
- ヘルプの誤植・省略は、本文では正しい形で書き、付録 A に集める。
- 履歴・版番号は書かない。K64 と v2 の違いは、結果が変わるものだけ。
