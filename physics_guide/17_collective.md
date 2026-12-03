# 17. 集団効果: 空間電荷、ウェイク、Touschek・IBS、CSR

**この章で分かること**: SAD の集団効果の機能 (空間電荷 `WSPAC`・`SPAC`・`PSPAC`、ウェイク `LWAKE`・`TWAKE`、バンチ内散乱 `INTRA` と Touschek 寿命、CSR と定常分布の方程式) が、何をどういう式で計算しているか。ヘルプには機能の説明しかなく、式は無い。そこで、標準的な出発点 (Lorentz 力、Gauss の法則、Poisson 方程式、クーロン散乱の断面積、シンクロトロン放射のスペクトル、Fokker-Planck 方程式) から式を導き、K64 のソースと対応させ、数値で確かめる。

**前提**: [16_undulator_beambeam.md](16_undulator_beambeam.md) (2 次元ガウス分布の電場 (16.6)〜(16.8))、[14_emittance.md](14_emittance.md) (ビーム行列、MINCOUP)、[13_radiation.md](13_radiation.md) (放射の減衰・励起)。

**範囲 (先に明記)**: 導出の深さは次のとおり。どの効果も、導出したのは式の構造と係数で、K64 の数値と一致するかの確認は、K64 のソースの式との照合 (読み) と、独立な数値 (数値積分・モンテカルロ・追跡) との比較で行った。gs を走らせた比較は、WSPAC の縦のキックの基準 (§4.2・§17) と B133 の NaN の再現だけで、ほかの効果は行っていない。

| 効果 | 導出 | 確認 | 節 |
|---|---|---|---|
| 空間電荷 (WSPAC) | Lorentz 力から $1/(\beta^2\gamma^3)$、ガウス分布のキック、$\delta$ のキックと壁の基準、条件付き分散、線形のレンズ、チューンシフト | 数値積分・sympy・追跡のチューンシフト | §3〜§4 |
| ウェイク (LWAKE・TWAKE) | ウェイク関数から $\delta$・横のキック、自己項の 1/2、K64 の切片の方法、解析式 | 追跡と解析式、切片の粗視化の粒子数依存 | §5〜§6 |
| 空間電荷 (SPAC・PSPAC) | 静止系の Poisson 方程式、実験室系のキック、円筒の壁の Green 関数 (フーリエ変換・加法定理・像の項・一意性)、3 次元ガウス分布の電位 (平方完成)、矩形の箱の級数解、長いバンチの極限 | 数値 (Poisson 方程式、箱と自由空間、加法定理、壁での消滅) | §7 |
| Touschek 寿命 | クーロン散乱の断面積から、損失の立体角、運動量の平均、寿命の式、平坦ビームの極限 | モンテカルロ、pysad の式との一致、K64 の当てはめ関数との比較 | §8 |
| IBS (INTRA) | 小角散乱の拡散と摩擦、拡散行列の構造 | モンテカルロと K64 の積分の比較 | §9 |
| CSR (自由空間の定常ウェイク) | 点電荷の放射場 (入力) から放射積分、単一電子のスペクトル (Airy 積分・角度分布・$\psi$ 積分) と、インピーダンス、時間領域のウェイク (Γ 関数の解析接続) | 数値積分 ($\psi$ 積分と (17.37)、周波数領域と時間領域) | §10 |
| 定常分布の方程式 (Haissinski) | Fokker-Planck の定常解 | K64 の Newton 解・追跡との比較 | §11 |

**読む順**: §1 (結論) → §3 → §5 → §8 (Touschek) → §13 (確認)。空間電荷だけなら §3、§4、§7。

**ヘルプの状況**: ヘルプに式は無い。あるのは機能の説明だけ: `WSPAC` (「strong-weak モードの空間電荷。ビームの大きさは `EMIT` + `CODPLOT` で求める。すべての次元でガウス分布を仮定、バンチあたりの粒子数は `PBUNCH`」)、`LWAKE` (縦ウェイクつきの光学)、`INTRA` (バンチ内散乱)、`TouschekLifetime` の使い方、`MINCOUP` の式。式・単位は K64 のソースと標準の物理から起こした。

## 要約と目次

**この章で分かること**

- **何を導くか**: SAD の集団効果 (空間電荷 `WSPAC`・`SPAC`・`PSPAC`、ウェイク `LWAKE`・`TWAKE`、バンチ内散乱 `INTRA` と Touschek 寿命、CSR、定常分布の方程式) の式。ヘルプには機能の説明しかなく式がないので、Lorentz 力・Poisson 方程式・クーロン散乱の断面積・シンクロトロン放射のスペクトル・Fokker-Planck 方程式から式を導き、K64 のソースと対応させる。
- **主な結果**: 空間電荷のキックは $A(z) = \dfrac{Nr_eL\,e^{-(z-z_c)^2/2\sigma_z^2}}{\beta^2\gamma^3\sqrt{2\pi}\,\sigma_z}$ を係数とする (17.5)・(17.9)。ウェイクは (17.16)〜(17.19) と K64 の切片の方法 (17.20)・(17.21)。SPAC は静止系から実験室系への変換 (17.23)。Touschek の損失率は (17.30)〜(17.32) で、平坦ビームの極限が `touckf` (17.33)。IBS の拡散行列は (17.34)〜(17.36)。CSR の自由空間のウェイクは (17.37)〜(17.46)、定常分布の方程式は Haissinski 方程式 (17.49)。
- **対応する SAD の機能・Fortran・pysad**: `tintrb.f` (`twspac`・`twspace`・`touckf`・`tintrb`)、`txwake.f`、`spkick.f`・`spch.c`、`csrtrack.f` (`csrhaissin`)。pysad は `WSpace.kick`、`WakeKick`、`spch.Solver3D`・`Solver2D`、`touschek_piwinski`、`csr.py` (§12・§14・§15 の表)。
- **確かめ方**: 数値積分・sympy・モンテカルロ・pysad の追跡との比較で行った。K64 のソースの式との照合は読み。**gs を走らせた比較は、本章では WSPAC の縦のキックの基準 (軸上の粒子で 1% 一致、§4.2・§17) と B133 の NaN の再現だけ**で、ほかの効果は gs と比べていない (B89 の gs の実測は docs/10 の記載で、本章では取り直していない)。
- **導出した範囲とソースの対応表だけの範囲**: 本章の上の表 (範囲) と §12 が一覧。導出した範囲は、WSPAC の力・条件付き分散・線形のレンズ・チューンシフト (§3〜§4)、ウェイクの $\delta$・横キックと切片の方法 (§5〜§6)、SPAC・PSPAC の連続系の式 (静止系から実験室系への変換、円筒の壁の Green 関数、3 次元ガウス分布の電位、矩形の箱の級数解、長いバンチの極限。§7)、Touschek の損失率 (§8)、IBS の拡散行列の構造と係数 (§9)、CSR の自由空間の定常ウェイク (§10)、Haissinski 方程式 (§11)。**ソースの対応表だけ** (式との対応を読んだが導出していない) は、SPAC・PSPAC のメッシュ上の離散化、`touckf` の当てはめ定数、`emit.n` の `TouschekLifetime` の絶対値の換算、IBS の Coulomb 対数の定数と `trans1`・`trans2`、CSR のダクトのインピーダンス (`CSR.n`) と `csroy.f`。
- **K64 の誤りの確定・疑い** (§17 と同じ): 確定は B127 (WSPAC の最後のスライスでレンズが 8 倍)、B89 (SPAC の力が $1/\gamma$ 倍)。gs で再現は B133 (WSPAC ON の CALC で Twiss が NaN、原因は未調査)。ほかに B90〜B92・B98、B93〜B96、B97、ウェイクの癖 4 点、B162 (`touckf` は平坦ビームの極限の近似)。疑い (未決) は、WSPAC の縦の力の電位の基準 (壁の半径の $\ln(b/\sigma)$ の項がない。仕様か誤りか未決) と IBS の係数の $h_0^4$ (導出は $(\beta\gamma)^4$)。

**導出の流れ**

1. [§1 結論](#1-結論)、[§2 記号と単位](#2-記号と単位)。
2. [§3 空間電荷の力 (WSPAC の物理)](#3-空間電荷の力-wspac-の物理)
    - [§3.1 Lorentz 力](#31-lorentz-力): 電場と磁場の打ち消しから $1/(\beta^2\gamma^3)$ を出す (17.1)〜(17.5)。
    - [§3.2 強-弱モデルであること](#32-強-弱モデルであること)。
3. [§4 WSPAC のキックと行列](#4-wspac-のキックと行列)
    - [§4.1 $z$ を固定した横の分散](#41-z-を固定した横の分散) (17.6)・(17.7)、[§4.2 追跡のキック `twspac` と縦のキックの基準](#42-追跡のキック-twspac-と縦のキックの基準) (17.8)〜(17.12)。
    - [§4.3 線形のレンズ `twspace`](#43-線形のレンズ-twspace) (17.13)、[§4.4 チューンシフト](#44-チューンシフト-標準の式) (17.14)・(17.15)。
4. [§5 ウェイク](#5-ウェイク): [§5.1](#51-ウェイク関数の定義と-1-個の源のキック) 定義と 1 個の源のキック (17.16)、[§5.2](#52-バンチ全体のキック) バンチ全体のキック (17.17)〜(17.19)、[§5.3 K64 の `txwake`: 切片と補間](#53-k64-の方法-txwake-切片と補間) (17.20)・(17.21)。
5. [§6 ウェイクの確認](#6-ウェイクの確認): 横ウェイクと、切片の粗視化による過大評価 (17.22)。
6. [§7 空間電荷 SPAC・PSPAC](#7-空間電荷-spacpspac): [§7.1](#71-静止系の-poisson-方程式から実験室系のキックへ) 静止系から実験室系へ (17.23)、[§7.2](#72-一様な円柱とペルビアンス縦の電場) 円柱とペルビアンス (17.24)、[§7.3](#73-長いバンチの極限-3-次元ガウス分布) 長いバンチの極限 (17.25)、[§7.4](#74-pspac-接地した矩形の箱の中の-2-次元-poisson-方程式) 矩形の箱の 2 次元 Poisson 方程式、[§7.5](#75-ガウス束の蹴りの平均とspac-の確認) ガウス束の蹴りの平均 (自由空間と導体の管の中) と pysad の SPAC の確認 (17.25a)〜(17.25f)。
7. [§8 Touschek 効果](#8-touschek-効果): [§8.1](#81-静止系での散乱と損失の条件) 損失の条件 (17.26)、[§8.2](#82-クーロン散乱の断面積-出発点) 断面積 (17.27)、[§8.3](#83-損失の立体角の積分-wkappa) 立体角の積分 (17.28)・(17.29)、[§8.4](#84-損失率-数え上げと運動量の平均) 損失率 (17.30)〜(17.32)、[§8.5](#85-平坦ビームの極限と-k64-の-touckf) 平坦ビームの極限と `touckf` (17.33)、[§8.6](#86-条件と限界) 条件と限界。
8. [§9 バンチ内多重散乱 (IBS、`INTRA`)](#9-バンチ内多重散乱-ibsintra): 拡散と摩擦 (17.34)、Coulomb 対数 (17.35)、K64 の拡散行列 (17.36)、限界 (§9.4)。
9. [§10 CSR: 自由空間の定常ウェイク](#10-csr-自由空間の定常ウェイク): [§10.1](#101-出発点-単一電子のパワースペクトル) 単一電子のスペクトル (17.37)〜(17.39)、[§10.2](#102-コヒーレントな放射とインピーダンス) インピーダンス (17.40)〜(17.42)、[§10.3](#103-因果律と時間領域のウェイク) 因果律と時間領域のウェイク (17.43)〜(17.46)、[§10.4](#104-k64-の-csr-の追跡との関係と限界) K64 の追跡との関係と限界、[§10.5](#105-ダクトの中の場の方程式-k64-の-csrmatrix) ダクトの中の場の方程式 (17.46a)〜(17.46c)。
10. [§11 定常分布の方程式 (Haissinski 方程式)](#11-定常分布の方程式-haissinski-方程式): Fokker-Planck の定常解 (17.47)・(17.48)、Haissinski 方程式 (17.49)、K64 との比較 (§11.3)、限界 (§11.4)。
11. [§12 式とソースの対応表](#12-式とソースの対応表)、[§13 確認スクリプトと出力](#13-確認スクリプトと出力)、[§14 Fortran の対応](#14-fortran-の対応)、[§15 pysad の対応](#15-pysad-の対応)、[§16 使った条件](#16-使った条件)、[§17 未確認・限界・K64 の疑い](#17-未確認限界k64-の疑い)、[付録 A](#付録-a-ヘルプの記述k64-との違い)・[付録 B](#付録-b-この章で使う-fortran-の変数名)。

主な式の連鎖: 空間電荷 (17.1) → (17.5) → (17.9) → (17.13) → (17.15)。ウェイク (17.16) → (17.17) → (17.18)・(17.19) → (17.20) → (17.21)。SPAC (17.23) → (17.24) → (17.25)。Touschek (17.26) → (17.27) → (17.28) → (17.29) → (17.30) → (17.31) → (17.32) → (17.33) → (17.33a)〜(17.33c)。IBS (17.34) → (17.35) → (17.36)。CSR (17.37) → (17.38)・(17.39) → (17.40) → (17.41)・(17.42) → (17.43) → (17.44)・(17.45) → (17.46)。ダクトの中の場 (17.46a) → (17.46b)・(17.46c)。定常分布 (17.47) → (17.48) → (17.49)。

**読み方**

- 前提は [16 章](16_undulator_beambeam.md) (2 次元ガウス分布の電場 (16.6)〜(16.8))、[14 章](14_emittance.md) (MINCOUP)、[13 章](13_radiation.md)。効果ごとに独立なので、必要な節だけ読んでよい。最短は §1 → §3 → §5 → §8 → §13。空間電荷だけなら §3・§4・§7。
- 各効果の導出の深さは冒頭の表 (範囲) にある。§7.1 以降の長い導出は、結果の式 ((17.23)・(17.24)・(17.46) など) だけ先に読んでもよい。記号の規約は [01 章](01_variables_and_conventions.md) §8。

**未確認・限界の所在**: [§17](#17-未確認限界k64-の疑い) (効果ごとの未確認と K64 の疑い)。確認の範囲は [§16](#16-使った条件) と [§12](#12-式とソースの対応表) の状態の列。

## 1. 結論

- **空間電荷**: 長さ $L$ の区間で、粒子 ($z$、$(x, y)$) がバンチの電磁場から受けるキックは

$$
\Delta\vec p_\perp/p_0 = A(z)\,\nabla U(x,y),\qquad A(z) = \frac{N r_e L\,e^{-(z-z_c)^2/2\sigma_z^2}}{\beta^2\gamma^3\sqrt{2\pi}\,\sigma_z},\qquad \Delta\delta = \frac{z-z_c}{\sigma_z^2}\,A(z)\,\bigl(U_{\rm ref} - U(x,y)\bigr)
$$

 ($U$ は 2 次元ガウス分布のポテンシャル (16.6)。式 (17.5)、(17.9))。$1/(\beta^2\gamma^3)$ は、電場 ($\propto\gamma$ 倍) と磁場の引力の打ち消し ($1-\beta^2 = \gamma^{-2}$)、通過時間 $L/\beta c$、慣性 $\gamma$ から出る (§3)。K64 の `twspac` の係数は、ソースの読み (`tintrb.f:420` の `f=pbunch*rclassic*al/(p1**2*h1*sqrt(2π sigzsq))`、$p_1^2h_1 = \beta^2\gamma^3$) と (17.5) が一致する。数値の確認 ([coll_01_spacecharge_wake.out.txt](outputs/coll_01_spacecharge_wake.out.txt) (b)) は、pysad の `WSpace.kick` を、ポテンシャルの数値積分から作った式と比べたもの (K64 の Fortran を走らせた比較ではない): 横のキックで絶対差 $5\times10^{-12}$ 以下 (値 $\sim7\times10^{-6}$。内部変数 $p/(1+\delta)$ のため相対 $|\Delta\delta| \sim 7\times10^{-7}$ の差が残る)、$\delta$ のキックで $3\times10^{-16}$ 以下。線形のレンズ $k_x = 2f/(\sigma_x(\sigma_x+\sigma_y))$ は式と $10^{-10}$ 以内。**縦のキック $\Delta\delta$ の基準** $U_{\rm ref}$ は、壁の半径 $b$ を入れると標準の縦の空間電荷の式 $2\ln(b/\sigma)$ の項を再現する。K64 は $U_{\rm ref}=0$ (§4.2)。
- **チューンシフト**: 各要素の入口のレンズの和 $\Delta Q = -\frac1{4\pi}\sum\beta k$ (§4.4)。pysad の追跡のチューンシフトは、0.5 GeV・周長 35.3 m のリングで、この和と $\Delta\nu_x$ で 0.9%、$\Delta\nu_y$ で 0.25% で一致した ([coll_03_laslett.out.txt](outputs/coll_03_laslett.out.txt))。
- **ウェイク**: 縦ウェイク $W_L(s)$ [V/C] ($s$ = 試験粒子の前方の源までの距離) による $\delta$ の変化は $\Delta\delta(z) = -\dfrac{eN}{mc^2p_0}\displaystyle\int\lambda(z')\,W_L(z'-z)\,dz'$ (自己項は $W(0)$ の 1/2)。横ウェイク $W_T(s)$ [V/C/m] は源の位置 $x(z')$ に比例: $\Delta p_x = +\dfrac{eN}{mc^2p_0}\displaystyle\int\lambda(z')\,x(z')\,W_T(z'-z)\,dz'$。ガウス分布のバンチ + 指数関数のウェイク $W_0e^{-s/\ell}$ の平均の損失は $k = \tfrac12e^{\sigma^2/\ell^2}\mathrm{erfc}(\sigma/\ell)$ に比例し、`txwake` の直訳 (pysad の `WakeKick`) は $\ell = 2, 5, 20$ mm で解析式の $1.027$、$1.0115$、$1.0073$ 倍。この差は切片の粗視化で、$1/(2n_sk)$ ($n_s \simeq \sqrt{n_p}$) と粒子数 2500〜160000 で合う (§6.2)。横ウェイクは $1.0115$ 倍。
- **SPAC・PSPAC** (§7): 静止系の Poisson 方程式の解を、実験室系の力 $\vec F_\perp = e\vec E'_\perp/\gamma$、$F_z = eE'_z$ に変換する。一様な円柱で $x'' = Kx/a^2$、$K = 2r_e\lambda/(\beta^2\gamma^3)$。長いバンチの 3 次元ガウス分布の場は、$\sigma_\zeta/\sigma_x = 3, 10, 30, 100$ で 2 次元の場 $\times\lambda(0)$ の $0.89, 0.979, 0.9965, 0.9996$ 倍に近づく (WSPAC・PSPAC の近似の条件)。接地した矩形の箱の級数解は、$a/\sigma \ge 20$ で自由空間の解と $r = 4\sigma$ でも 0.8% 以内。
- **Touschek 寿命** (§8): 静止系のクーロン散乱 (非相対論的な Møller の断面積) と、散乱後の縦運動量が運動量アクセプタンスを超える条件から、$1/\tau = r_e^2cN\,J/(\gamma\,V^*\sqrt{\lambda_1\lambda_2})$ ($J$ は 1 次元積分)。モンテカルロと 1.2σ 以内、pysad の損失率の式 (`touschek_piwinski`、v2 の既定) と係数まで一致 (比 1.000000)。横の運動量が 1 方向だけの極限は K64 の `touckf` (当てはめ関数) の関数形と $\varepsilon = 10^{-3}$〜$10$ で 1% 以内で一致する。
- **IBS** (§9): 小角クーロン散乱の拡散と摩擦から、静止系の運動量の共分散の増加率は $\propto\langle(q^2\delta_{ij}-3q_iq_j)/|q|^3\rangle$。K64 の `tintrb` の係数 $e_i = f_j+f_k-2f_i$ は、モンテカルロの平均と、固有値 12 個を比べて統計誤差の範囲で一致する (1 個だけ比 1.027 で約 $2\sigma$。§9.3)。
- **CSR** (§10): 単一電子のシンクロトロン放射の低周波のスペクトルと因果律から、自由空間の定常ウェイクは $dE/ds = \dfrac{2Ne^2}{4\pi\epsilon_0\,3^{1/3}R^{2/3}}\displaystyle\int_0^\infty\lambda_z(z+s)\,s^{-1/3}ds$ (符号は §10 の約束)。ガウス分布の平均の損失は $-\dfrac{\Gamma(2/3)}{3^{1/3}\Gamma(1/3)}\dfrac{Ne^2}{4\pi\epsilon_0R^{2/3}\sigma_z^{4/3}}$ ($=-0.3505\ldots$)。周波数領域と時間領域の数値積分が 8 桁で一致する。
- **定常分布の方程式** (§11): $\rho(z) = K\exp[-z^2/(2\sigma_{z0}^2) - a_wV(z)]$。K64 の `csrhaissin` の解は、独立に書いた Newton 解と $\sigma_z$ で $0.5\%$ 以内 (強い結合で $10^{-4}$)、K64 の追跡の平衡と、ウェイクの強さ $a_{wH} \le 1.25$ で $\sigma_z$ が $0.4\%$ 以内で一致する (§11.3 の表)。$a_{wH} = 2.5$ では追跡の $\sigma_z$ が時間変動し (15%)、$\sigma_\delta$ も 24% 増えて、$\sigma_z$ は定常解より 3% 大きい。定常解が不安定で、追跡は揺らぐ状態になっている可能性がある (安定性は未解析。§11.3)。
- **K64 の疑い・誤り** (§17): WSPAC の縦の力の電位が壁の半径に依る $\ln(b/\sigma)$ の項を持たない (基準は軸上で $\ln\frac{1+r}{2}$。仕様か誤りか**未決**)、WSPAC の Emittance[] の最後のスライスでレンズが 8 倍 (B127。確定)、SPAC の力が $1/\gamma$ 倍 (B89。確定)、IBS の係数の $\gamma^4$ (導出は $(\beta\gamma)^4$、§9.3。疑い)。

## 2. 記号と単位

| 量 | 意味 | K64 の Fortran の変数 | pysad |
|---|---|---|---|
| $N$ | バンチあたりの粒子数 | `pbunch` (`PBUNCH`、既定 $10^{10}$) | `PBUNCH` |
| $r_e$ | 古典半径 | `rclassic` | `ELRADI` |
| $\gamma$、$\beta$ | ローレンツ因子、速度 | `h1 = p2h(p1)`、$p_1 = \beta\gamma$ (`p1`) | `_p2h` |
| $\sigma_z$ | バンチ長 | `sigzsq` = $\sigma_z^2$ (`beam(ia(5,5))`) | `sigz2` |
| $\sigma_x,\sigma_y$ | 横のビームの大きさ ($z$ を固定した条件付き。主軸) | `sigx`、`sigy` (`xx1`、`yy1`、`xy1` から) | `sig1`、`sig2` |
| $f$ | レンズの係数 $N r_eL/(\beta^2\gamma^3\sqrt{2\pi}\sigma_z)$ | `f` | `f` |
| $A(z)$ | $f\,e^{-(z-z_c)^2/2\sigma_z^2}$ | `az` | `az` |
| $U,\ \nabla U$ | 2 次元ガウス分布のポテンシャル・場 | `twspfu`: `fu`、`fx`、`fy` | `gauss_potential`、`gauss_field` |
| $W_L,\ W_T$ | 縦 [V/C]・横 [V/C/m] のウェイク関数の表 | `wakel(2,*)`、`waket(2,*)` | `wl`、`wt` |
| `fw` | $|{\rm charge}|\,e\,N\,n_{\rm bunch}/m c^2/n_{p}\times\tfrac12$ | `fw` | `kick_factor` |
| `ws(n)` | 切片 $n$ の粒子数 | `ws` | |
| `zs(n)` | 切片 $n$ の重心 | `zs` | |
| `wz(n)`、`wx(n)`、`wy(n)` | 切片 $n$ が受ける縦・横の和 | `wz`、`wx`、`wy` | |
| $\lambda_i$ | 静止系の運動量 (単位 $p_0$) の共分散 $P$ の固有値 (IBS)。Touschek では $(mc)^2$ 単位 | `eig` (`tintrb`) | `l1`、`l2` (`touschek.py`) |
| `ci`、`cintrb` | IBS の拡散行列の係数 | `tintrb`、`temit.f:801` | |
| `aw`、`inten` | CSR のキックの強さ (`inten`) と、定常分布の方程式の係数 `aw = inten/r65/sigz**2` | `csrtrack.f` | `aw` |

## 3. 空間電荷の力 (WSPAC の物理)

### 3.1 Lorentz 力

バンチの静止系 (記号に $'$) で、粒子の線密度 (単位長さあたりの個数) は $\lambda' = \lambda/\gamma$ ($\lambda$: 実験室系の線密度。長さが $\gamma$ 倍に伸びるので密度は $1/\gamma$ 倍)。長いバンチ ($\sigma_\zeta \gg \sigma_\perp$。条件は §7.3) では $\zeta$ 方向の電場 $E'_\parallel$ は横の電場より小さいので無視し、横方向は 2 次元の電場とする。丸い分布 ($\sigma_x = \sigma_y = \sigma$) の横の密度は $\dfrac{\lambda'}{2\pi\sigma^2}e^{-r^2/2\sigma^2}$。

**Gauss の法則** (半径 $r$、単位長さの円筒): 円筒の中の電荷は、$\int_0^r\dfrac{\lambda'}{2\pi\sigma^2}e^{-s^2/2\sigma^2}\,2\pi s\,ds\cdot e = e\lambda'\left(1 - e^{-r^2/2\sigma^2}\right)$ ($s^2/2\sigma^2 = t$ と置くと $\int_0^{r^2/2\sigma^2}e^{-t}dt$)。円筒の側面の電場の面積分は $2\pi r\,E'_r$ なので、

$$
E'_r = \frac{e\lambda'}{2\pi\epsilon_0r}\left(1 - e^{-r^2/2\sigma^2}\right),\qquad \frac{eE'_r}{mc^2} = \frac{2r_e\,\lambda'}{r}\left(1 - e^{-r^2/2\sigma^2}\right)
\tag{17.1}
$$

(2 つ目の等号は $e^2/(4\pi\epsilon_0) = r_emc^2$、すなわち $e^2/(2\pi\epsilon_0) = 2r_emc^2$ による。)

**実験室系に戻す**: 横方向の電場は $E_\perp = \gamma E'_\perp$ (横成分は $\gamma$ 倍)、磁場は、バンチが速度 $\beta c$ で動く電流の作る $B_\perp = \beta\gamma E'_\perp/c$ ($\vec B = \vec v\times\vec E/c^2$ の $\gamma$ 倍の変換)。同じ速度で動く試験粒子が受ける力 ($B$ の向きは、同じ向きに動く電荷が引き合う向き) は

$$
F_\perp = e\,(E_\perp - \beta c\,B_\perp) = e\,\gamma E'_\perp\,(1 - \beta^2) = \frac{eE'_\perp}{\gamma}
\tag{17.2}
$$

($1-\beta^2 = \gamma^{-2}$。**確認** ([coll_01_spacecharge_wake.out.txt](outputs/coll_01_spacecharge_wake.out.txt) (a)): sympy で $F\gamma/(eE') - 1 = 0$。電場の反発 ($\propto\gamma$) を磁場の引力 ($\propto\beta^2\gamma$) がほぼ打ち消す。) 長さ $L$ を通る時間は $\Delta t = L/\beta c$、試験粒子の運動量は $p_0 = \gamma m\beta c$。キックは

$$
\frac{\Delta p_\perp}{p_0} = \frac{F_\perp\Delta t}{p_0} = \frac{eE'}{\gamma}\,\frac{L}{\beta c\,\gamma m\beta c} = \frac{eE'L}{\gamma^2\beta^2\,mc^2}
\tag{17.3}
$$

(確認 (a): sympy で $(\Delta p/p_0)\,\gamma^2\beta^2mc^2/E' - 1 = 0$)。(17.1) の $eE'/mc^2$ と $\lambda' = \lambda/\gamma$ を入れて

$$
\frac{\Delta p_\perp}{p_0} = \frac{2r_e\lambda\,L}{\beta^2\gamma^3}\,\frac{\vec r}{r^2}\left(1 - e^{-r^2/2\sigma^2}\right)
\tag{17.4}
$$

**$1/(\beta^2\gamma^3)$ の由来**: $\gamma^{-2}$ (電場と磁場の打ち消し) $\times\ \gamma^{-1}$ ($\lambda' = \lambda/\gamma$、静止系の密度) $\times\ \beta^{-2}$ ($\Delta t\propto1/\beta$、$p_0\propto\beta$)。式 (17.3) の $1/(\gamma^2\beta^2)$ に、$\lambda' = \lambda/\gamma$ の $1/\gamma$ が掛かって $1/(\beta^2\gamma^3)$ になる。バンチ内の位置 $z$ での線密度は $\lambda(z) = N e^{-(z-z_c)^2/2\sigma_z^2}/(\sqrt{2\pi}\sigma_z)$ なので、$A(z)$ は

$$
A(z) = \frac{Nr_eL}{\beta^2\gamma^3\sqrt{2\pi}\,\sigma_z}\,e^{-(z-z_c)^2/2\sigma_z^2}
\tag{17.5}
$$

(丸い場合の (17.4) = $A(z)\,\nabla U$、$U = \mathrm{Ein}(r^2/2\sigma^2)$、$\mathrm{Ein}(x) = \int_0^x(1-e^{-t})\,dt/t$。これは (16.6) の丸い場合: $\int_0^\infty dt\,[1 - e^{-r^2/(2\sigma^2+t)}]/(2\sigma^2+t)$ を $s = r^2/(2\sigma^2+t)$ で置換すると $\int_0^{r^2/2\sigma^2}(1-e^{-s})\,ds/s$ になる。$\nabla U = \dfrac{\vec r}{\sigma^2}\dfrac{1-e^{-x}}{x} = \dfrac{2\vec r}{r^2}(1-e^{-x})$、$x = r^2/2\sigma^2$ で (17.4) と一致する。) 楕円の分布は、(16.6)〜(16.8) の楕円ガウス分布の電位・場にそのまま置き換えればよい。ビーム・ビームでは電場と磁場が足し合って係数が $Nr_e/\gamma$ (対向)、ここでは打ち消し合って $1/(\beta^2\gamma^3)$ になる。

**この導出の条件**: (i) 長いバンチ ($\sigma_\zeta = \gamma\sigma_z \gg \sigma_\perp$。§7.3 で 3 次元の式との差を数値で示す)。(ii) 試験粒子の速度をバンチの速度と同じとする (試験粒子の $\delta$ による力の変化 $O(\delta/\gamma^2)$ を無視。K64 は `p1` に閉軌道の $\delta$ だけを使う)。(iii) 壁 (真空ダクト) は横のキックには効かない (中心のビームの場は壁の影響を受けない)。壁は縦のキックの基準に効く (§4.2)。

### 3.2 強-弱モデルであること

WSPAC は、ビームの 2 次モーメント (ビーム行列) を固定したガウス分布が、1 個の粒子に与える力だけを計算する (ヘルプの「strong-weak mode」)。粒子どうしの力、ビーム行列の自己無撞着な変化は入らない。ビーム行列は `Emittance[]` の結果 (放射平衡) か、pysad では `WSPACBEAM = {εx, εy, σz, σδ}` で与える。要素の入口ごとに力を入れる (区間の長さ分を一括して)。

## 4. WSPAC のキックと行列

### 4.1 $z$ を固定した横の分散

粒子が受けるキックは、粒子の位置 $z$ での横の分布で決まる。同じ $z$ にある粒子だけを集めた横の分布は、ビーム行列 $\Sigma$ (6×6) のガウス分布の**条件付き分布**。2 変数 $(x, z)$ の同時ガウス分布で、$x' = x - (\Sigma_{15}/\Sigma_{55})\,z$ を作ると、$\langle x'z\rangle = \Sigma_{15} - (\Sigma_{15}/\Sigma_{55})\Sigma_{55} = 0$。ガウス分布では無相関なら独立なので、$z$ を固定したときの $x$ の分散は $x'$ の分散に等しく

$$
\sigma_{xx}' = \Sigma_{11} - 2\frac{\Sigma_{15}}{\Sigma_{55}}\Sigma_{15} + \frac{\Sigma_{15}^2}{\Sigma_{55}^2}\Sigma_{55} = \Sigma_{11} - \frac{\Sigma_{15}^2}{\Sigma_{55}},\quad
\sigma_{yy}' = \Sigma_{33} - \frac{\Sigma_{35}^2}{\Sigma_{55}},\quad \sigma_{xy}' = \Sigma_{13} - \frac{\Sigma_{15}\Sigma_{35}}{\Sigma_{55}}
\tag{17.6}
$$

(`xx1`、`yy1`、`xy1`。$\sigma_{xy}'$ も同じ手順: $\langle x'y'\rangle$ を展開する。分散関数・クロマティックな項による $x$–$z$ の相関の影響を除く。$z$ に比例する平均のずれ $(\Sigma_{15}/\Sigma_{55})\,z$ は、K64 は入れない (中心は閉軌道か重心に固定)。平衡のバンチでは $\Sigma_{15} \approx 0$ なので影響は小さい。)

**主軸**: 2×2 の対称行列 $\begin{pmatrix}\sigma_{xx}'&\sigma_{xy}'\\\sigma_{xy}'&\sigma_{yy}'\end{pmatrix}$ を回転 $x_1 = x\cos\theta + y\sin\theta$、$y_1 = -x\sin\theta + y\cos\theta$ で対角にする。$\langle x_1y_1\rangle = \sigma_{xy}'\cos2\theta - \tfrac12(\sigma_{xx}'-\sigma_{yy}')\sin2\theta = 0$ から $\tan2\theta = 2\sigma_{xy}'/(\sigma_{xx}'-\sigma_{yy}')$ (K64: `theta = atan2(v,u)*.5`、$u = \sigma_{xx}'-\sigma_{yy}'$、$v = 2\sigma_{xy}'$)。このとき $\langle x_1^2\rangle = \tfrac12(\sigma_{xx}'+\sigma_{yy}') + \tfrac12(\sigma_{xx}'-\sigma_{yy}')\cos2\theta + \sigma_{xy}'\sin2\theta$ で、$(\cos2\theta,\sin2\theta) = (u,v)/a$、$a = \sqrt{u^2+v^2}$ を入れると

$$
\sigma_{x,y}^2 = \tfrac12(\sigma'_{xx}+\sigma'_{yy}) \pm\tfrac12\sqrt{(\sigma'_{xx}-\sigma'_{yy})^2 + 4\sigma_{xy}'^2}
\tag{17.7}
$$

($y_1$ は $-$ の側。固有値の公式と同じ。`sigx = (xx1+yy1)*.5`、`a = hypot(u,v)`。) 16 章 §7.2 の「$z$ を固定した条件付き包絡」と同じ操作。

### 4.2 追跡のキック (`twspac`) と縦のキックの基準

位置 $(x, y, z)$ の粒子について、主軸の座標 $(x_1, y_1) = R(\theta)(x - x_c, y - y_c)$ で、主軸のキックを (17.4) の楕円版で求める。実験室の座標に戻すには、回転を逆に ($\Delta p_x = \Delta p_{x_1}\cos\theta - \Delta p_{y_1}\sin\theta$、$\Delta p_y = \Delta p_{x_1}\sin\theta + \Delta p_{y_1}\cos\theta$。K64: `dpx = fx*c1 - fy*s1`、`dpy = fx*s1 + fy*c1`)。

$$
\Delta p_{x_1,y_1} = A(z)\,\nabla_{(x_1,y_1)}U(x_1,y_1;\sigma_x,\sigma_y)
\tag{17.8}
$$

(`fx = -az*fx` の符号は `twspfu` の戻り値の符号の約束。)

**$\delta$ のキックの導出**: (17.8) は力 $-\nabla V$ の形で、薄いキックの「相互作用エネルギー」$V(x_1,y_1,z) = -A(z)\,[U(x_1,y_1) - U_{\rm ref}]$ ($U_{\rm ref}$: ポテンシャルの基準 (定数)) から出る ($-\partial V/\partial x_1 = A\,\partial U/\partial x_1$)。$A$ は $z$ に依存するので、$V$ は $z$ にも依存する。SAD の $(z,\delta)$ は正準対 ($z$ が座標、$\delta$ が運動量) なので、薄いキックによる $\delta$ の変化は $\Delta\delta = -\partial V/\partial z = A'(z)\,[U - U_{\rm ref}]$。$A'(z) = -\frac{z-z_c}{\sigma_z^2}A(z)$ を入れて

$$
\Delta\delta = \frac{z - z_c}{\sigma_z^2}\,A(z)\,\bigl(U_{\rm ref} - U(x_1, y_1)\bigr)
\tag{17.9}
$$

(キック全体は、同じ $V$ から出るので、シンプレクティック。)

**基準 $U_{\rm ref}$ の物理**: $U_{\rm ref}$ は定数なので横の力には効かない。しかし $\Delta\delta$ には $x, y$ によらない項 $\frac{z-z_c}{\sigma_z^2}A\,U_{\rm ref}$ を足す。これは縦の電場の、横位置によらない部分で、**物理的には壁の半径で決まる**。丸いビームの電位を壁 ($r = b$、電位 0) から測ると、(17.1) を $r$ から $b$ まで積分して

$$
\phi'(r) = \int_r^b E'_rdr' = \frac{e\lambda'}{4\pi\epsilon_0}\bigl[\mathrm{Ein}(b^2/2\sigma^2) - \mathrm{Ein}(r^2/2\sigma^2)\bigr],\qquad
\mathrm{Ein}(b^2/2\sigma^2) \simeq \ln\frac{b^2}{2\sigma^2} + \gamma_E\ \ (b\gg\sigma)
\tag{17.10}
$$

($\gamma_E = 0.5772\ldots$ は Euler 定数。**確認** ([coll_05_spac_pspac.out.txt](outputs/coll_05_spac_pspac.out.txt) (b)): $\int_r^bE_rdr$ と $\tfrac12[\mathrm{Ein}(b^2/2\sigma^2)-\mathrm{Ein}(r^2/2\sigma^2)]$ が $r/\sigma = 0.5, 1.5, 3$、$b/\sigma = 20$ で 10 桁一致、$\mathrm{Ein}(b^2/2\sigma^2) - [\ln(b^2/2\sigma^2)+\gamma_E]$ は $10^{-15}$。) したがって $U_{\rm ref} = U(b)$ (壁の電位) と取るのが、物理的な縦の力に対応する。軸上 ($U = 0$) の縦の力は

$$
\Delta\delta\big|_{\rm axis} = -A_z(z)\,U(b) = -\frac{r_eL}{\beta^2\gamma^3}\,\lambda_z(z)\left[2\ln\frac b\sigma + \gamma_E - \ln2\right]
\tag{17.11}
$$

- **記号と導出の場所**: (ここで $A = r_eL\lambda(z)/(\beta^2\gamma^3)$ と、実験室系の線密度の $z$ 微分 $\lambda_z\equiv d\lambda/dz$、$A_z\equiv dA/dz = r_eL\lambda_z/(\beta^2\gamma^3)$ を使った。$\lambda_z$ は微分を表す記号で、静止系の線密度 $\lambda' = \lambda/\gamma$ (本節の (17.1) 以降) とは別のもの。) これは標準の縦の空間電荷の式、$E_z = -\dfrac{g\,e}{4\pi\epsilon_0\gamma^2}\dfrac{d\lambda}{dz}$ ($g \simeq 2\ln(b/\sigma)$ + 定数) と $\Delta\delta = eE_zL/(\beta^2\gamma mc^2)$ で一致する。 導出は §7.2 (静止系の縦の電場 $E'_z = -\partial\phi'/\partial\zeta$、$\partial/\partial\zeta = \gamma^{-1}\partial/\partial z$、$\lambda' = \lambda/\gamma$ から $\gamma^{-2}$)。
- **符号の物理**: $U_{\rm ref} = U(b)$ のとき、先頭 ($z > z_c$) の $\Delta\delta$ は正 (加速)、後尾は負 (減速) で、縦の空間電荷の向き (先頭が前へ押され、後尾が後ろへ押される) になる。
- **K64 の基準**: K64 の `fu` (`twspfu`) の基準は軸上で 0 ではなく、$-U_{\rm ref} = \ln\frac{1+r}{2}$ ($r = \sigma_2/\sigma_1$。`twspu` の $\log(0.5+0.5r)$ の項。遠方で丸いビームの形に合う基準): $\Delta\delta = \frac{z-z_c}{\sigma_z^2}A\,\bigl(-\ln\frac{1+r}{2} - U\bigr)$ ((17.9) の $U_{\rm ref}$ を $-\ln\frac{1+r}{2}$ にしたもの)。 丸いビーム ($r = 1$) では軸上 0。
- **gs で確認**: 0.5 GeV の結合のあるリング ($r \approx 0.06$) の軸上の粒子も縦のキックを受け ($z = \sigma_z$ で $+9.7\times10^{-10}$)、$-\frac{z}{\sigma_z^2}A\ln\frac{1+r}{2}$ と 1% で合う。
- **pysad の扱い**: pysad (v2) は K64 のこの基準を使う。 K64 の基準 ($U_{\rm ref} \ne U(b)$) では、丸いビームの軸上の縦の力が 0 になり、軸外 ($U > 0$) で先頭が減速される向きになるが、これは基準の取り方の違い (壁の半径に依る定数 $U(b)$ の項を落とした) である。 K64 がこの定数を意図して落としたのか誤りかは、ソースだけでは決まらない (§17。**未決**)。 pysad (v2) は `WSPACRADIUS` ($> 0$) で $U_{\rm ref} = U(b)$ にする (K64 にないオプション)。
- **確認** (b): pysad の $\Delta\delta$ は、(17.9) を K64 の基準 ($-U_{\rm ref} = \ln\frac{1+r}{2}$) として数値積分の $U$ から作った値と、**絶対差 $2\times10^{-16}$ 以下** (値 $\sim10^{-6}$。丸いビームは $r = 1$ で $U_{\rm ref} = 0$) で一致する。

**運動量の更新** (`twspac` の末尾): SAD の内部変数 $p_x$ は $P_x/(p_0(1+\delta))$。キックの前の正準運動量は $p_xp_r$ ($p_r = 1+\delta_{\rm old}$)、キック後は $\delta_{\rm new} = \delta_{\rm old} + \Delta\delta$ なので

$$
p_x \leftarrow \frac{p_xp_r + \Delta p_x}{1+\delta_{\rm new}}
\tag{17.12}
$$

($\Delta p_x$ は $p_0$ で規格化した正準運動量の変化)。$dv$ も更新する (`dv = -dpr*(1+pr1)/h1/(h1+pr1*h0) + dvfs`、$h_1 = p2h(p_0\,pr_1)$)。

### 4.3 線形のレンズ (`twspace`)

小振幅 ($r \ll \sigma$) のキックは、(16.6) の $U$ を原点のまわりで展開して得る。被積分関数の $1 - \exp(-x^2/(2\sigma_x^2+t) - y^2/(2\sigma_y^2+t))$ は 2 次まで $x^2/(2\sigma_x^2+t) + y^2/(2\sigma_y^2+t)$ なので、

$$
\frac{\partial U}{\partial x} = 2x\int_0^\infty\frac{dt}{(2\sigma_x^2+t)^{3/2}(2\sigma_y^2+t)^{1/2}},\qquad
\int_0^\infty\frac{dt}{(A+t)^{3/2}(B+t)^{1/2}} = \frac{2}{\sqrt A(\sqrt A+\sqrt B)}
$$

($A = 2\sigma_x^2$、$B = 2\sigma_y^2$ とおくと、$\sqrt A\,(\sqrt A+\sqrt B) = 2\sigma_x(\sigma_x+\sigma_y)$ なので $\partial U/\partial x = 2x/(\sigma_x(\sigma_x+\sigma_y))$。積分公式は sympy で確認 ([coll_05_spac_pspac.out.txt](outputs/coll_05_spac_pspac.out.txt) (e))。丸い場合は $x/\sigma^2$ で、(17.4) の小振幅の極限 $2r_e\lambda L\cdot r/(2\sigma^2)$ と一致。) $y$ も同様 ($x\leftrightarrow y$)。中心 ($z = z_c$) のレンズは

$$
k_x = \frac{f'}{\sigma_x},\quad k_y = \frac{f'}{\sigma_y},\qquad f' = \frac{2Nr_eL}{\beta^2\gamma^3\sqrt{2\pi}\,\sigma_z\,(\sigma_x+\sigma_y)}
\tag{17.13}
$$

($\Delta p_x = k_xx$、$\Delta p_y = k_yy$。`akx = f/sx`、`aky = f/sy`、`f = 2 pbunch rclassic al/(p1**2 h1 (sx+sy) sqrt(2π sigzsq))`。) 主軸が傾いていれば、レンズの行列は $x_1,y_1$ で対角なので、回転して戻す: $k_{xx} = k_x\cos^2\theta + k_y\sin^2\theta$ など。`trans(2,1) = aks + akd c2` は $aks = (k_x+k_y)/2$、$akd = (k_x-k_y)/2$、$c_2 = \cos2\theta$ とした同じ式 ($\cos^2\theta = (1+c_2)/2$ から $k_{xx} = aks + akd\,c_2$)。**確認** (b): `WSpace.linear_k` は (17.13) と $10^{-10}$ 以内。

### 4.4 チューンシフト (標準の式)

薄いレンズ ($x'' $ に $+kx$ の発散。空間電荷は発散) をリングの 1 点に入れる。その点の Twiss パラメータで、1 周の行列は $M_0 = \begin{pmatrix}\cos\mu+\alpha\sin\mu & \beta\sin\mu\\-\gamma_T\sin\mu & \cos\mu-\alpha\sin\mu\end{pmatrix}$、レンズは $L = \begin{pmatrix}1&0\\k&1\end{pmatrix}$。積の跡は $\tfrac12\mathrm{tr}(M_0L) = \cos\mu + \tfrac12\beta k\sin\mu$ (sympy で確認、[coll_05_spac_pspac.out.txt](outputs/coll_05_spac_pspac.out.txt) (e))。レンズを入れたあとの位相 $\mu'$ は $\cos\mu' = \cos\mu + \tfrac12\beta k\sin\mu$。$k$ が小さいとき $\cos\mu' \simeq \cos\mu - \sin\mu\,\Delta\mu$ から $\Delta\mu = -\beta k/2$、

$$
\Delta Q = \frac{\Delta\mu}{2\pi} = -\frac{\beta k}{4\pi}
\tag{17.14}
$$

(要素の入口ごとのレンズの和 $\Delta Q_x = -\frac1{4\pi}\sum\beta_xk_x$ ($\beta_x$: Twiss)。$k$ が小さいので、位相の増分は足し合わせられる。) (17.13) の $k_x = f'/\sigma_x$ を入れ、レンズの長さ $L \to ds$ の連続分布の極限をとると

$$
\Delta Q_x = -\frac{1}{4\pi}\oint\beta_x\,\frac{2r_e\lambda_0}{\beta^2\gamma^3\,\sigma_x(\sigma_x+\sigma_y)}\,ds = -\frac{r_e\,\lambda_0}{2\pi\beta^2\gamma^3}\oint\frac{\beta_x\,ds}{\sigma_x(\sigma_x+\sigma_y)},\qquad \lambda_0 = \frac{N}{\sqrt{2\pi}\sigma_z}
\tag{17.15}
$$

(バンチ中心の粒子。$f'/L = 2r_e\lambda_0/(\beta^2\gamma^3(\sigma_x+\sigma_y))$ で、係数 $\frac{1}{4\pi}\times2 = \frac1{2\pi}$。標準の空間電荷チューンシフトの式。)

**確認** ([coll_03_laslett.out.txt](outputs/coll_03_laslett.out.txt)): 例 `example/05_tracking/flag_WSPAC_tune_shift.sad` の前半 (0.5 GeV の電子、8 セルのリング、周長 35.3 m、$N = 2\times10^{10}$、弱いスキュー四極 QS で結合を入れて $\varepsilon_y \neq 0$ にしてある。$\varepsilon_x = 1.98\times10^{-7}$、$\sigma_z = 18.4$ mm) を走らせた。WSPAC を入れた追跡の 1 周の行列から求めたチューンシフトは $\Delta\nu_x = -2.992\times10^{-5}$、$\Delta\nu_y = -1.203\times10^{-3}$。各要素の入口の $(17.13)$ のレンズ ($\Delta p = kx$ の $k$、(17.8) の主軸の傾き込み) と Twiss から作った (17.14) の和は $\Delta\nu_x = -3.018\times10^{-5}$、$\Delta\nu_y = -1.200\times10^{-3}$。比は $0.9913$ ($x$)、$1.0025$ ($y$)。$y$ は垂直のエミッタンスが小さく ($\sigma_y = 21\ \mu$m)、空間電荷が強い方向で、一致は 0.25%。$x$ は 0.9% で、$\Delta\nu_x$ の絶対値は $\Delta\nu_y$ の 1/40 しかなく、結合 (QS) による $x$–$y$ の混合や試験粒子の差分の誤差が相対的に効く可能性がある (原因は確認していない)。K64 は、一周の最後のスライスで `gammab(nlat+1)` が配列の外で 0 になり、$p_1$ が半分、レンズが 8 倍強い (B127。$p_1^2h_1$ が 1/8 になる)。

## 5. ウェイク

### 5.1 ウェイク関数の定義と 1 個の源のキック

電荷 $q$ の点源が $z_s$ にあるとき、$z$ ($< z_s$、後方) の試験粒子 (電荷 $e$) が受けるエネルギーの変化は、ウェイク関数 $W_L$ [V/C] で

$$
\Delta E(z) = -e\,q\,W_L(z_s - z)
\tag{17.16}
$$

($W_L > 0$ は損失。SAD の約束は `dz = zs(m) - zs(n)` = 源 ($m$) の位置 $-$ 試験粒子 ($n$) の位置。$z > 0$ が先頭なので、因果的なウェイクは $dz > 0$ だけで 0 でない。) 横方向の力は、源の横のずれ $x_s$ に比例する (双極子ウェイク)。横ウェイク $W_T$ [V/C/m] で $\Delta p_xc = +e\,q\,W_T(z_s - z)\,x_s$ (これも $W_T > 0$ が「後続を源のずれの向きに引く」符号の約束)。

### 5.2 バンチ全体のキック

$N$ 個の粒子のバンチ (密度 $\lambda(z)$、$\int\lambda = 1$) は、各源のキックの和。電荷 $q = e$ の源が $N\lambda(z')dz'$ 個あるので、試験粒子のエネルギーの変化は $\Delta E(z) = -e\cdot eN\int\lambda(z')\,W_L(z'-z)\,dz'$。運動量の変化は $\Delta E = \beta c\,\Delta p$ より $\Delta\delta = \Delta p/p_0 = \Delta E/(\beta c\,p_0\,mc) = \Delta E/(\beta\,p_0\,mc^2)$ なので、$\beta\to1$ とすると

$$
\Delta\delta(z) = -\frac{eN}{mc^2\,p_0}\int\lambda(z')\,W_L(z'-z)\,dz',\qquad
\Delta p_x(z) = +\frac{eN}{mc^2\,p_0}\int\lambda(z')\,x(z')\,W_T(z'-z)\,dz'
\tag{17.17}
$$

(2 つ目は、$\Delta p_xc = e\cdot eN\int\lambda\,x\,W_T$ を同様に $p_0\,mc$ で割ったもの。K64 の式は $\beta\to1$ の近似で、厳密には $\Delta\delta$ に $1/\beta$ が掛かる。$e$ は C、$W$ は V/C、$mc^2$ は eV で、$eW$ が eV になる。)

**自己項**: 粒子自身が作るウェイクを自分が受ける項 ($z' = z$) は、ウェイクが $s = 0$ で飛び ($s < 0$ で 0、$s = 0^+$ で $W(0^+)$)、**$W_L(0)$ の 1/2** で数える (beam loading の基本定理)。理由を式で書く。粒子 1 個が点でなく、幅 $\varepsilon$ の対称な分布 $\rho_1(z)$ ($\rho_1(-u)=\rho_1(u)$、$\int\rho_1=1$) を持つとする。自分が作るウェイクを自分が受ける項は、源の位置 $z'$ と試験の位置 $z$ をそれぞれ $\rho_1$ で振って平均した

$$
\langle W\rangle_{\rm self} = \iint\rho_1(z)\rho_1(z')\,W_L(z'-z)\,dz\,dz' = \int_{-\infty}^{\infty}p(s)\,W_L(s)\,ds,\qquad p(s) = \int\rho_1(z)\rho_1(z+s)\,dz
$$

(第 2 の等号は $s = z'-z$ と置いた)。$p(s)$ は 2 つの独立な対称な確率変数の差の分布なので、(i) 規格化 $\int p\,ds = 1$、(ii) 対称 $p(-s) = p(s)$。(ii) から $\int_{s>0}p\,ds = \int_{s<0}p\,ds$、これと (i) から (1 点の確率は 0 なので) $\int_{s>0}p\,ds = \tfrac12$。$W_L(s)$ は $s<0$ で 0、$s>0$ では $W_L(0^+)+O(s)$ なので、

$$
\langle W\rangle_{\rm self} = \int_0^\infty p(s)\bigl[W_L(0^+)+O(s)\bigr]ds = \tfrac12W_L(0^+) + O(\varepsilon)\qquad(\varepsilon\to0)
$$

($p(s)$ の幅は $\sim\varepsilon$ なので、$O(s)$ の項は $O(\varepsilon)$。数値: $W_L = W_0e^{-s/\ell}$、$s\sim\mathcal N(0,2\varepsilon^2)$ で $\langle W\rangle/W_0 = 0.4482,\ 0.4944,\ 0.4994$ ($\varepsilon/\ell = 0.1,\ 0.01,\ 0.001$。差は $-0.56\,\varepsilon/\ell$ で $O(\varepsilon)$ と一致): [coll_08_derivation_steps.out.txt](outputs/coll_08_derivation_steps.out.txt) (a)。これが「beam loading の基本定理」の 1/2 である。) (17.18) の $\sigma\to0$ の極限 $k\to1/2$ も同じ。K64 は、同じ切片の内部の対 ($n = m$) で、表の最初の点が $z \ge 0$ のとき $\tfrac12W(z_1)\,ws(n)$ を使う。表が負の $z$ から始まると、$n = m$ も補間で $W(0)$ (全重み) が使われる (`txwake.f` の `if(n /= m .or. zw0l < 0.d0)` の読み。§5.3)。

**解析式** (確認 (c) の基準): $W_L(s) = W_0e^{-s/\ell}$ ($s \ge 0$) とガウス分布 ($\sigma_z = \sigma$) の平均の損失。2 粒子の距離 $s = z'-z$ は、独立な 2 つの $N(0,\sigma^2)$ の差なので、分散 $2\sigma^2$ のガウス分布 $e^{-s^2/4\sigma^2}/(2\sigma\sqrt\pi)$。$s > 0$ の寄与だけ (源が先行):

$$
\langle W\rangle = W_0\int_0^\infty e^{-s/\ell}\,\frac{e^{-s^2/4\sigma^2}}{2\sigma\sqrt\pi}\,ds = \frac{W_0}{2}\,e^{\sigma^2/\ell^2}\,\mathrm{erfc}\!\left(\frac\sigma\ell\right)\equiv W_0\,k
\tag{17.18}
$$

**積分の計算**: $s = 2\sigma u$ とおくと $\int_0^\infty e^{-s/\ell-s^2/4\sigma^2}ds = 2\sigma\int_0^\infty e^{-u^2-2bu}du$、$b = \sigma/\ell$。平方完成 $-u^2-2bu = -(u+b)^2+b^2$ から $\int_0^\infty e^{-u^2-2bu}du = e^{b^2}\int_b^\infty e^{-v^2}dv = e^{b^2}\frac{\sqrt\pi}2\mathrm{erfc}(b)$。したがって $\langle W\rangle = W_0\,\frac1{2\sigma\sqrt\pi}\,2\sigma\,e^{b^2}\frac{\sqrt\pi}2\mathrm{erfc}(b) = \frac{W_0}2e^{\sigma^2/\ell^2}\mathrm{erfc}(\sigma/\ell)$。検算: $\sigma/\ell\to0$ で $k\to\frac12$ (自己項の 1/2 と同じ。源が先行する確率が 1/2)、$\ell\to\infty$ でも $\frac12$ ($W = W_0$ の定数で、$s>0$ の確率が 1/2)。$\sigma = 5$ mm で $\ell = 2, 5, 20$ mm の $k$ は $0.10540$、$0.21379$、$0.38517$ ([coll_01_spacecharge_wake.out.txt](outputs/coll_01_spacecharge_wake.out.txt) (c))。したがって、(17.17) の平均 (バンチ内の全粒子の平均) は

$$
\langle\Delta\delta\rangle = -\frac{eNW_0\,k}{mc^2\,p_0},\qquad\langle\Delta p_x\rangle = +\frac{eNW_{0t}\,x_0\,k}{mc^2\,p_0}
\tag{17.19}
$$

(2 つ目は、横ウェイクで全体を $x_0$ ずらしたとき。$x(z') = x_0$ が積分の外に出る。)

### 5.3 K64 の方法 (`txwake`): 切片と補間

粒子を $z$ で整列し (`spsort`)、$z$ の隣り合う間隔が閾値 $s_b$ ($\mathtt{nb} > 1$ のとき $(z_{\max}-z_{\min})/(2(n_b-1))$、そうでなければ全幅) を超えたところでバンチの境界とする (`txwdefslice`)。各バンチ ($n_m$ 個) を、$m_1 = \lfloor\sqrt{n_m}\rfloor$ として 1 切片あたり $\lceil n_m/m_1\rceil$ 個ずつの粒子の**切片**に分ける (`mb(m)=(nm+m1-1)/m1`。$n_m = 20000$ なら $m_1 = 141$、1 切片 143 個、切片の数 $n_s \simeq \sqrt{n_m}$)。切片 $n$ の粒子数 `ws(n)`、座標の和 `xs(n)`、`ys(n)`、重心 `zs(n)`。切片の組 ($n$, $m$) について

$$
\mathtt{wz}(n) = \sum_mW_L(z_m - z_n)\,\mathtt{ws}(m),\qquad \mathtt{wx}(n) = \sum_mW_T(z_m - z_n)\,\mathtt{xs}(m)
\tag{17.20}
$$

($W$ は表の線形補間。$\mathtt{xs}(m)$ は切片の $x$ の**和**で、切片内の平均 $\times$ `ws`。(17.17) の $\int\lambda\,x\,W$ に当たる。) 各粒子 ($k$) のキックは、切片の重心の間で**線形補間**: $dwz = (1-w)\mathtt{wz}(n) + w\,\mathtt{wz}(n+1)$、$w = (z_k - z_n)/(z_{n+1} - z_n)$。

$$
\delta_k \leftarrow \delta_k - \mathtt{fwp}\cdot dwz,\qquad p_{x,k} \leftarrow \frac{p_a\,p_{x,k} + \mathtt{fwp}\cdot dwx}{p_b},\quad \mathtt{fwp} = \mathtt{fw}/p_0,\quad \mathtt{fw} = \frac{|{\rm charge}|\,e\,N\,n_{\rm bunch}}{mc^2\,n_p}\cdot\frac12
\tag{17.21}
$$

($p_a = 1+\delta_{\rm old}$、$p_b = 1+\delta_{\rm new}$。**`fw` の導出**: (17.17) の $\Delta\delta = -\frac{eN}{mc^2p_0}\int\lambda W$ で、$\int\lambda(z')W\,dz'$ をマクロ粒子の和 $\frac1{n_p}\sum_mW\,\mathtt{ws}(m)$ にすると、$\mathtt{fwp}\cdot\mathtt{wz} = \frac{eN}{mc^2\,p_0\,n_p}\sum_m W\,\mathtt{ws}(m)$。$n_p$ は `TrackParticles` に渡した粒子数 ($\mathtt{ws}$ の和 = マクロ粒子の数) で、$1/n_p$ が $\lambda$ の規格化。$n_{\rm bunch}$ は同じバンチの数 (複数バンチの周回)、$|{\rm charge}|$ は粒子の電荷数。因子 $\tfrac12$ は、要素の前と後で 1 回ずつ同じ大きさのキックを入れるため (合計で (17.17) の 1 回分)。K64 は `tturn.f:259` で `fw=(abs(charge)*e*pbunch*anbunch/amass)/np0*.5d0`。) **確認** (c): この方法を直訳した pysad の `WakeKick` (20000 粒子、$\sigma_z = 5$ mm、$N = 10^{10}$、1.7 GeV、$W_0 = 10^{12}$ V/C) の $\langle\Delta\delta\rangle$ は、(17.18) の解析式の $1.027$ ($\ell = 2$ mm)、$1.0115$ (5 mm)、$1.0073$ (20 mm) 倍。符号 (損失)・規格化 $eN/(mc^2p_0)$・自己項の 1/2 が合う。差の原因は §6.2。

**光学 (`WAKEOPT`)**: `InitialOrbits` で与えた複数の軌道が互いにキックを受けるとして、軌道ごとの Twiss を作る (`tffswake.f`)。TRPT + INS の前提。本章では扱わない ([docs/13_wake.md](../docs/13_wake.md))。

## 6. ウェイクの確認

### 6.1 横ウェイク

[coll_01_spacecharge_wake.out.txt](outputs/coll_01_spacecharge_wake.out.txt) (c): 縦ウェイクの規格化・符号・自己項は上のとおり。横ウェイクは、バンチ全体を $x_0 = 1$ mm ずらして $W_T = 10^{13}e^{-s/5\,\mathrm{mm}}$ V/C/m を入れたとき、$\langle\Delta p_x\rangle = +2.038\times10^{-9}$ (解析式の $1.0115$ 倍、縦と同じ粗視化の差)、$\Delta\delta = 0$ (縦ウェイクなし)。

### 6.2 切片の粗視化による過大評価

切片の方法では、同じ切片の内部の対は、切片の重心の距離 0 で数えられる。表が負の $z$ から始まる (本確認の表。$-0.05$ m から) ので、$n = m$ の項も全重み $W(0) = W_0$ で入る。実際には、切片の中の 2 粒子の半分は先行、半分は後続で、平均は $W_0/2$ (自己項と同じ議論)。1 個の粒子にとって、同じ切片にいる源の割合は $m/n_p \simeq 1/n_s$ ($m$ は 1 切片の粒子数) なので、過大評価は $W_0(1 - \tfrac12)/n_s$。平均の損失 $W_0k$ との比で

$$
\frac{\langle\Delta\delta\rangle_{\rm K64}}{\langle\Delta\delta\rangle_{\rm exact}} - 1 \simeq \frac{1}{2\,n_s\,k},\qquad n_s\simeq\sqrt{n_p}
\tag{17.22}
$$

$n_p = 20000$ で $n_s = 141$: $\ell = 2, 5, 20$ mm で $3.4\%$、$1.7\%$、$0.9\%$ (観測の $2.7\%$、$1.15\%$、$0.73\%$ は、1 つの乱数の種の値で、有限個の標本の統計誤差 (下表の振れ、$\pm0.3$〜$0.4\%$) の範囲)。**粒子数を変えた確認** ([coll_07_wake_slices.out.txt](outputs/coll_07_wake_slices.out.txt)): $n_p = 2500$、10000、40000、160000 (3 つの種の平均) で、観測の過大評価は

| $\ell$ [mm] | $n_p = 2500$ | 10000 | 40000 | 160000 |
|---|---|---|---|---|
| 2 (観測 / (17.22)) | 0.101 / 0.095 | 0.046 / 0.047 | 0.026 / 0.024 | 0.0128 / 0.0119 |
| 5 | 0.049 / 0.047 | 0.022 / 0.023 | 0.013 / 0.012 | 0.0064 / 0.0058 |
| 20 | 0.027 / 0.026 | 0.012 / 0.013 | 0.0071 / 0.0065 | 0.0034 / 0.0032 |

と $1/\sqrt{n_p}$ で減り、(17.22) と 15% 以内で一致する (振れの範囲)。したがって差は切片の粗視化 (同じ切片の内部の対の重み) で説明される。切片の重心の間の線形補間の誤差は、$W$ が滑らか ($e^{-s/\ell}$ で切片の幅 $\sim0.1$ mm $\ll\ell$) なので、ここでは無視できる。**注意**: 表が $z = 0$ から始まるとき、$n = m$ の項は $\tfrac12W(z_1)\,ws$ になり、この過大評価は無い (K64 のソース `txwake.f` の `else` 枝の読み。数値では確認していない)。

## 7. 空間電荷 SPAC・PSPAC

K64 の SPAC (3 次元) と PSPAC (横 2 次元 × 縦の線密度) は、WSPAC と違って、粒子の分布そのものから場を作る (マクロ粒子の分布から Poisson 方程式を解く)。ここでは、場の定義とキックへの変換を導く。メッシュ上の離散化 (`spkick.f`、`spch.c` の差分と形状関数) は導出しない (§17)。

### 7.1 静止系の Poisson 方程式から実験室系のキックへ

バンチの静止系で、粒子の電荷分布 ($e\sum_j\delta^3(\vec r-\vec r_j)$) の静電ポテンシャル $\phi'$ は $\nabla'^2\phi' = -\rho'/\epsilon_0$。$e\phi'/mc^2 = r_e\sum_j1/|\vec r'-\vec r'_j|$ ($e^2/(4\pi\epsilon_0) = r_emc^2$)。実験室系の力は、(17.2) と同じ変換: 横の力は $e\vec E'_\perp/\gamma$、縦 ($z$) は電場の縦成分が不変なので $F_z = eE'_z$。バンチの座標 $\zeta = \gamma z$ (静止系の長さ)、$\vec E' = -\nabla'\phi'$ から、長さ $L$ のキックは

$$
\frac{\Delta p_{x}}{p_0} = -\frac{r_c\,w\,L}{\beta^2\gamma^2}\frac{\partial\varphi}{\partial x},\qquad
\Delta\gamma = -r_c\,w\,L\,\frac{\partial\varphi}{\partial\zeta},\qquad \varphi \equiv \sum_{j}\frac{1}{|\vec r'-\vec r'_j|}
\tag{17.23}
$$

($r_c$ = 粒子の古典半径、$w$ = マクロ粒子 1 個の実粒子数 ($\mathtt{PBUNCH}/n_{p0}$)。横は (17.3) の $eE'L/(\beta^2\gamma^2mc^2)$ に $E' = -\partial\phi'/\partial x$ を入れたもの。縦は $\Delta\gamma = eE_zL/(mc^2)$。$\Delta p/p_0 = \Delta\gamma/(\beta^2\gamma)$ なので縦の運動量の変化は $\Delta\delta = \Delta\gamma/(\beta^2\gamma)$。) $\varphi$ は静止系の座標の関数で、$\varphi\propto\lambda' = \lambda/\gamma$ を含むので、(17.4) の $1/(\beta^2\gamma^3)$ に戻る。pysad の `Solver3D` はこの式の係数 $C = r_cwL/(\beta_0^2\gamma_0^2)$ を使う (docstring)。**K64 の SPAC は電場が $\gamma$ 倍分、$1/\gamma$ 倍に弱い (B89)**: 例えば 5 MeV・$10^{11}$ 個・半径 1 mm の一様な円・長さ 0.1 m のバンチの 1 m のドリフトで、gs の rms $x$ 0.6226 mm に対し、包絡方程式 $a'' = K/a$ の式は 1.639 mm、pysad (v2) は 1.623 mm で、gs は $K/\gamma$ の式 (0.645 mm) に近い ([docs/10_tracking.md](../docs/10_tracking.md) §9.7 (c) の記載。本章では取り直していない)。

壁 (円筒、半径 $R$、電位 0) は、Green 関数に像の電荷 (内側で正則な調和関数) を足して入れる。以下 4 段で、Green 関数の形を作る。

**段 1: $\zeta$ 方向のフーリエ変換**。自由空間の Green 関数 $1/|\vec r-\vec r'| = 1/\sqrt{d^2+\zeta^2}$ ($d$ は横の距離、$\zeta$ は縦の距離) を $\zeta$ について $e^{-ik\zeta}$ で変換する。標準の積分表示 $K_0(x) = \int_0^\infty\dfrac{\cos(xt)}{\sqrt{1+t^2}}dt$ に $t = \zeta/d$ を入れると

$$
\int_{-\infty}^\infty\frac{e^{-ik\zeta}}{\sqrt{d^2+\zeta^2}}d\zeta = 2\int_0^\infty\frac{\cos k\zeta}{\sqrt{d^2+\zeta^2}}d\zeta = 2K_0(|k|d)
$$

(被積分関数が偶関数なので $\sin$ の部分は消え、$\cos$ だけが残る。数値: $d = 0.8$、$k = 1.7$ で $0.5137514413$ (積分) と $2K_0(kd) = 0.5137514413$。)

**この積分が $2K_0$ になる理由** (積分表示を引用せずに確かめる)。$K_0(x)$ は、修正 Bessel の方程式 $y''+y'/x-y = 0$ の解のうち、$x\to\infty$ で 0 に減衰し、$x\to0$ で $-\ln x$ のように振る舞うもの、と定義される。左辺の積分 $G(d)\equiv\int e^{-ik\zeta}(d^2+\zeta^2)^{-1/2}d\zeta$ が、この 3 つの性質を持つことを示す。

1. $1/|\vec r|$ は点電荷の電位で、$\nabla^2(1/|\vec r|) = -4\pi\delta^3(\vec r)$。$\nabla^2 = \nabla_\perp^2+\partial_\zeta^2$ と分けて両辺に $e^{-ik\zeta}$ を掛けて $\zeta$ で積分すると、$\partial_\zeta^2$ は部分積分 2 回で $-k^2$ になり、$(\nabla_\perp^2-k^2)G = -4\pi\delta^2(\vec r_\perp)$。
2. 原点以外では右辺は 0。$G$ は横の距離 $d$ だけの関数なので $\nabla_\perp^2G = G''+G'/d$、したがって $G''+G'/d-k^2G = 0$。$x = kd$ とおくと $y''+y'/x-y = 0$ (修正 Bessel の方程式、次数 0)。
3. $d\to\infty$ では、被積分関数の振動が打ち消し合って $G\to0$ (減衰する解)。増大する解 $I_0$ は含まれない。したがって $G = C\,K_0(kd)$。
4. 定数 $C$ は原点の近くで決まる。手順 1 の式を半径 $d$ の小さい円の内側で積分すると、$k^2G$ の項は面積とともに 0 に近づき、$\oint\nabla_\perp G\cdot\hat n\,dl = 2\pi d\,G'(d) = -4\pi$、すなわち $G'\simeq-2/d$、$G\simeq-2\ln d$。$K_0(kd)\simeq-\ln(kd)$ と比べて $C = 2$。

変換後の Green 関数は横 2 次元の方程式 $(\nabla_\perp^2-k^2)G = -4\pi\delta^2(\vec r_\perp-\vec r_\perp')$ ($G = 2K_0(k\,d)$ が解) の解で、遮蔽された 2 次元の Green 関数になる。

**段 2: 方位角の展開 (Graf の加法定理)**。円筒座標で $d = |\vec r_\perp-\vec r_\perp'| = \sqrt{r^2+r'^2-2rr'\cos(\theta-\theta')}$ とすると、標準の加法定理

$$
K_0(k\,d) = \sum_{m=0}^\infty\varepsilon_mK_m(kr_>)I_m(kr_<)\cos m(\theta-\theta')\qquad(\varepsilon_0 = 1,\ \varepsilon_{m\ge1} = 2)
$$

($r_>$、$r_<$ は $r$、$r'$ の大きい方・小さい方。数値: $kr = 1.02$、$kr' = 1.53$、$\Delta\theta = 0.7$ で左辺 $0.422814881402$、右辺 $0.422814881402$。[coll_05_spac_pspac.out.txt](outputs/coll_05_spac_pspac.out.txt) (f) と [coll_08_derivation_steps.out.txt](outputs/coll_08_derivation_steps.out.txt) (c)。)

**この展開の作り方** (加法定理を引用せずに、Green 関数の方程式から作る)。段 1 から、$u\equiv K_0(kd)$ は $(\nabla_\perp^2-k^2)u = -2\pi\delta^2(\vec r_\perp-\vec r_\perp')$ を満たす。

1. **方位角で展開する**。$u = \sum_m\varepsilon_m\,g_m(r)\cos m(\theta-\theta')$ とおく。円筒座標のデルタ関数は $\delta^2(\vec r_\perp-\vec r_\perp') = \dfrac{\delta(r-r')}{r}\cdot\dfrac1{2\pi}\sum_m\varepsilon_m\cos m(\theta-\theta')$ ($\delta(\theta-\theta')$ のフーリエ級数)。$\nabla_\perp^2 = \partial_r^2+\frac1r\partial_r+\frac1{r^2}\partial_\theta^2$ を入れて $\cos m(\theta-\theta')$ の係数を比べると
   $$g_m''+\frac{g_m'}{r}-\left(k^2+\frac{m^2}{r^2}\right)g_m = -\frac{\delta(r-r')}{r}$$
2. **$r\ne r'$ の解**。右辺が 0 のとき、$x = kr$ で $y''+y'/x-(1+m^2/x^2)y = 0$ (修正 Bessel の方程式、次数 $m$)。独立な 2 つの解が $I_m$ ($x = 0$ で有限、遠方で増大) と $K_m$ ($x = 0$ で発散、遠方で減衰)。$u$ は原点で有限、遠方で 0 なので、内側 ($r<r'$) は $I_m(kr)$、外側 ($r>r'$) は $K_m(kr)$ だけが使える。$r = r'$ で連続で、$r$ と $r'$ を入れ替えても同じ形になるものは $g_m = A_m\,I_m(kr_<)\,K_m(kr_>)$。
3. **デルタ関数から $A_m$ を決める**。手順 1 の式を $r'$ をはさむ短い区間で積分すると、$g_m'$ の飛びが $g_m'(r'+0)-g_m'(r'-0) = -1/r'$。手順 2 の形を入れると $A_m\,k\left[I_m(x)K_m'(x)-I_m'(x)K_m(x)\right]_{x = kr'} = -1/r'$。
4. **括弧の中 (ロンスキアン)**。同じ方程式の 2 つの解 $y_1$、$y_2$ の $W = y_1y_2'-y_1'y_2$ は、方程式を使うと $W' = y_1y_2''-y_1''y_2 = -W/x$ ($y''$ に方程式を代入すると、$y'/x$ の項だけが残る) を満たすので $W = C/x$。$C$ は $x\to0$ の形から決まる: $I_m\simeq(x/2)^m/m!$、$K_m\simeq\tfrac12(m-1)!\,(2/x)^m$ ($m\ge1$) を入れると $I_mK_m' = -\dfrac{1}{2x}$、$I_m'K_m = +\dfrac1{2x}$ で $W = -1/x$。$m = 0$ は $I_0\simeq1$、$K_0\simeq-\ln x$ で同じく $W = -1/x$。
5. 手順 3 に入れると $A_m\,k\cdot\left(-\dfrac1{kr'}\right) = -\dfrac1{r'}$ で $A_m = 1$。これが上の展開である (数値: ロンスキアン $x\,(I_mK_m'-I_m'K_m) = -1$ を $m = 0$〜$3$、$x = 0.3$〜$5$ で確認。[coll_09_touschek_closed.out.txt](outputs/coll_09_touschek_closed.out.txt) (f))。

**段 3: 像の項を $r = R$ で全体が 0 になるように決める**。壁の内側 ($r,r'<R$) で、自由空間の項に、$r = 0$ で正則で修正 Helmholtz 方程式 $(\nabla_\perp^2-k^2)H = 0$ を満たす項 $H = \sum_mc_mI_m(kr)I_m(kr')\cos m(\theta-\theta')$ ($c_m$ は未定) を足す。$H$ は $r'$ の源を含まない (内側で正則) ので、源の性質は変えない。全体 $G = 2K_0(kd)+H$ が $r = R$ で 0 になる条件を項ごとに書く。$r = R > r'$ なので $r_> = R$、$r_< = r'$ で

$$
2\varepsilon_mK_m(kR)I_m(kr')+c_mI_m(kR)I_m(kr') = 0\ \Longrightarrow\ c_m = -2\varepsilon_m\frac{K_m(kR)}{I_m(kR)}
$$

(各 $m$ で $\cos m(\theta-\theta')$ が独立な関数なので、項ごとに 0 にする必要がある。) 以上から

$$
G(r,r') = 2\sum_m\varepsilon_m\left[K_m(kr_>)I_m(kr_<)-\frac{K_m(kR)}{I_m(kR)}I_m(kr)I_m(kr')\right]\cos m(\theta-\theta')
$$

**段 4: $r = R$ での消滅の確認**。$r = R$ を代入すると、第 1 項は $K_m(kR)I_m(kr')$ ($r_> = R$)、第 2 項は $\dfrac{K_m(kR)}{I_m(kR)}I_m(kR)I_m(kr') = K_m(kR)I_m(kr')$ で、$K_m(kR)I_m(kr')-K_m(kR)I_m(kr') = 0$ が**すべての $m$ で項ごとに**成り立つ。数値 ($kR = 2.55$、$kr' = 1.53$、$\Delta\theta = 0.7$、60 項) で $G(R,r') = 2\times10^{-27}$ (打ち切りと桁落ちの範囲で 0)、各 $m$ の和は $3\times10^{-27}$ 以下。**一意性**: 壁の内側で $(\nabla_\perp^2-k^2)G = -4\pi\delta$ と $G|_{r=R} = 0$ を満たす 2 つの解の差は、$(\nabla_\perp^2-k^2)u = 0$ で壁の電位が 0 の関数。両辺に $u$ を掛けて内側で積分し、部分積分すると $\int(|\nabla u|^2+k^2u^2)dA = 0$ ($r=R$ の境界項は $u = 0$ で消える) になり $u\equiv0$ なので、この $G$ が唯一の解。pysad の `Solver3D` の docstring の式と同じ (確認: 式の形の突き合わせのみ。メッシュ上の離散化は導出しない)。

### 7.2 一様な円柱とペルビアンス、縦の電場

**一様な円柱** (半径 $a$、線密度 $\lambda$): 静止系で $E'_r = e\lambda'r/(2\pi\epsilon_0a^2)$ (Gauss の法則)。実験室系の力 $F = e\gamma E'(1-\beta^2)$、キックは長さあたり $\Delta p/p_0 = F/(\beta c\,\gamma m\beta c)$。$e^2/(4\pi\epsilon_0) = r_emc^2$ を入れると

$$
x'' = \frac{K\,x}{a^2},\qquad K = \frac{2r_e\,\lambda}{\beta^2\gamma^3}\quad(\text{ペルビアンス})
\tag{17.24}
$$

(sympy で $K - 2r_e\lambda/(\beta^2\gamma^3) = 0$、$\gamma = 1/\sqrt{1-\beta^2}$ を入れて確認: [coll_05_spac_pspac.out.txt](outputs/coll_05_spac_pspac.out.txt) (a)。ガウス分布の小振幅の (17.4) $\Delta p/p_0 = 2r_e\lambda L\,r/(2\sigma^2\beta^2\gamma^3)$ と、$a^2\to2\sigma^2$ で同じ形。)

**縦の電場**: 丸いガウス分布の壁を基準にした電位 (17.10) を、$\zeta$ で微分する。静止系の縦の電場 $E'_z = -\partial\phi'/\partial\zeta$、$\phi'\propto\lambda'(\zeta)$ (長いバンチで $\lambda'$ の変化がゆるやかなとき)。実験室系の縦の電場は $E_z = E'_z$ (縦成分は変わらない)。$\partial/\partial\zeta = \gamma^{-1}\partial/\partial z$、$\lambda' = \lambda/\gamma$ なので $E_z = -\dfrac{e}{4\pi\epsilon_0\gamma^2}\dfrac{\partial\lambda}{\partial z}\bigl[\mathrm{Ein}(b^2/2\sigma^2)-\mathrm{Ein}(r^2/2\sigma^2)\bigr]$。軸上 ($r=0$) の $\Delta\delta = eE_zL/(\beta^2\gamma mc^2)$ が (17.11) と一致する ($e^2/4\pi\epsilon_0 = r_emc^2$)。$\gamma^{-2}$ なので、縦の空間電荷は高エネルギーでは小さい。

### 7.3 長いバンチの極限: 3 次元ガウス分布

3 次元ガウス分布 (標準偏差 $\sigma_x,\sigma_y,\sigma_\zeta$、全電荷 $Q$、密度 $\rho = Q\prod_i\mathcal N(x_i;\sigma_i^2)$、$\mathcal N(x;\sigma^2) = e^{-x^2/2\sigma^2}/\sqrt{2\pi\sigma^2}$) の静電ポテンシャルを、次の 3 段で作る。

**段 1: $1/r$ の積分表示**。$\int_0^\infty e^{-r^2\tau^2}d\tau = \dfrac{\sqrt\pi}{2r}$ ($u = r\tau$ とおくとガウス積分 $\int_0^\infty e^{-u^2}du = \sqrt\pi/2$ を $r$ で割ったもの)。したがって $\dfrac1r = \dfrac2{\sqrt\pi}\displaystyle\int_0^\infty e^{-r^2\tau^2}d\tau$。$r^2 = \sum_i(x_i-x'_i)^2$ なので $e^{-r^2\tau^2}$ は 3 方向の積 $\prod_ie^{-(x_i-x_i')^2\tau^2}$ に分かれる。

**段 2: 電位は電荷分布との畳み込み**。$\phi(\vec x) = \dfrac1{4\pi\epsilon_0}\displaystyle\int\frac{\rho(\vec x')}{|\vec x-\vec x'|}d^3x'$ に段 1 を入れ、$\tau$ の積分を外に出すと

$$
\phi = \frac{Q}{4\pi\epsilon_0}\frac2{\sqrt\pi}\int_0^\infty d\tau\prod_{i}g_i(x_i),\qquad g(x) \equiv \int_{-\infty}^\infty\mathcal N(x';\sigma^2)\,e^{-(x-x')^2\tau^2}dx'
$$

**段 3: 1 方向の畳み込み $g(x)$ (平方完成)**。指数部は
$-\dfrac{x'^2}{2\sigma^2}-(x-x')^2\tau^2 = -a\,x'^2+2\tau^2x\,x'-\tau^2x^2$、$a \equiv \dfrac1{2\sigma^2}+\tau^2 = \dfrac{1+2\sigma^2\tau^2}{2\sigma^2}$。$x'$ について平方完成すると
$-a\left(x'-\dfrac{\tau^2x}a\right)^2+\dfrac{\tau^4x^2}a-\tau^2x^2$。定数項は $-\tau^2x^2\left(1-\dfrac{\tau^2}a\right)$ で、$\dfrac{\tau^2}a = \dfrac{2\sigma^2\tau^2}{1+2\sigma^2\tau^2}$ から $1-\dfrac{\tau^2}a = \dfrac1{1+2\sigma^2\tau^2}$。$x'$ の積分は中心 $\tau^2x/a$ のガウス積分 $\int e^{-a u^2}du = \sqrt{\pi/a}$ で、前因子 $1/\sqrt{2\pi\sigma^2}$ を掛けて $\sqrt{\pi/a}/\sqrt{2\pi\sigma^2} = 1/\sqrt{2\sigma^2a} = (1+2\sigma^2\tau^2)^{-1/2}$。よって

$$
g(x) = \frac{1}{\sqrt{1+2\sigma^2\tau^2}}\exp\!\left[-\frac{x^2\tau^2}{1+2\sigma^2\tau^2}\right]
$$

(平方完成の恒等式、$1-\tau^2/a$、前因子を sympy で、$g$ を数値積分 ($\sigma = 0.7$、$\tau = 0.9$、$x = 1.3$ で $0.348089136980$、閉じた式と 12 桁一致) で確認: [coll_08_derivation_steps.out.txt](outputs/coll_08_derivation_steps.out.txt) (b)。) 3 方向の積を段 2 に入れて

$$
\phi(x,y,\zeta) = \frac{Q}{4\pi\epsilon_0}\,\frac{2}{\sqrt\pi}\int_0^\infty d\tau\prod_{i=x,y,\zeta}\frac{\exp\!\bigl[-x_i^2\tau^2/(1+2\sigma_i^2\tau^2)\bigr]}{\sqrt{1+2\sigma_i^2\tau^2}}
\tag{17.25}
$$

**確認** ([coll_05_spac_pspac.out.txt](outputs/coll_05_spac_pspac.out.txt) (c)): (i) $\sigma\to0$ で $\phi\to1/r$ (点電荷: $r=3$ で $3\phi = 1.00000000$)。(ii) Poisson 方程式 $\nabla^2\phi = -4\pi\rho$ (単位 $Q/4\pi\epsilon_0 = 1$) を差分 ($h = 0.05\sigma$) で確認: 点 $(0.5, 0.3, 0.2)$ で $\nabla^2\phi = -0.60473$、$-4\pi\rho = -0.60501$ (差 0.05%、差分の誤差の範囲)。(iii) 長いバンチの極限: $\sigma_x = 1$、$\sigma_y = 0.6$、点 $(0.8, 0.4, 0)$ の $E_x$ が、(線密度 $\lambda(0) = 1/(\sqrt{2\pi}\sigma_\zeta)$) $\times$ (2 次元ガウス分布の場 (16.6)) に近づく割合は、$\sigma_\zeta/\sigma_x = 3, 10, 30, 100$ で $0.8901, 0.9794, 0.9965, 0.9996$。差 $1-$(比) は $0.110$、$0.0206$、$0.0035$、$0.00044$ と、$\sigma_\zeta$ が大きいほど急に小さくなる (べきの精密な評価はしていない)。WSPAC・PSPAC の長いバンチの近似の誤差は、静止系の長さ $\gamma\sigma_z$ と横の大きさの比で決まる。通常の電子のリング ($\gamma\sigma_z \gg\sigma_\perp$) では十分小さい。

### 7.4 PSPAC: 接地した矩形の箱の中の 2 次元 Poisson 方程式

PSPAC は、横 2 次元の Poisson 方程式を矩形の箱 (一辺 $a\times b$、境界で電位 0) で解き、縦の線密度 $\ell(z) = \lambda(z)/N$ ($\int\ell\,dz = 1$) を掛ける: すべての縦の位置の粒子の横の分布が同じ ($\rho(x,y,z) = \rho_\perp(x,y)\ell(z)$) という仮定。(17.4) の導出と同じ手順で ($\Lambda(z) = wN\ell(z)$ を実粒子の線密度として) $\Delta p_x/p_0 = -\dfrac{r_cwL}{\beta^2\gamma^3}\ell(z)\,\dfrac{\partial\Phi}{\partial x}$ ($\Phi = \sum_j(-2\ln d_j)$、$d_j$ は粒子 $j$ までの横の距離。$-\partial_x(-2\ln d) = 2(x-x_j)/d^2$ が単位線電荷の反発力)。

**箱の解**: 箱の固有関数 $\sin(m\pi x/a)\sin(n\pi y/b)$ で展開すると、$\nabla^2$ は $-\pi^2(m^2/a^2+n^2/b^2)$ を掛けることに当たる。したがって、電位 $\Phi = \sum\Phi_{mn}\sin\sin$、電荷分布 $\rho_{mn}$ の係数は $\Phi_{mn} = \rho_{mn}/[\epsilon_0\pi^2(m^2/a^2+n^2/b^2)]$ (単位電荷あたり $\epsilon_0 = 1$ なら $1/[\pi^2(m^2/a^2+n^2/b^2)]$)。中心 ($a/2$) の丸いガウス分布の係数は、各方向の射影から $g_m = \frac2a\sin\frac{m\pi}2\,e^{-m^2\pi^2\sigma^2/2a^2}$ (奇数の $m$ だけ)。**確認** ([coll_05_spac_pspac.out.txt](outputs/coll_05_spac_pspac.out.txt) (d)): 正方形の箱 (一辺 $a$) で、中心から $r = \sigma, 2\sigma, 4\sigma$ の点の電場を、級数 (奇数の $m,n$ を 401 まで) と自由空間の解 $(1-e^{-r^2/2\sigma^2})/(2\pi\epsilon_0 r)$ で比べる:

| $a/\sigma$ | $r = \sigma$ | $r = 2\sigma$ | $r = 4\sigma$ |
|---|---|---|---|
| 20 | 1.00008 | 1.00055 | 1.00757 |
| 40 | 1.00000 | 1.00003 | 1.00047 |
| 80 | 1.00000 | 1.00000 | 1.00003 |

(箱 / 自由空間の比)。像の電荷による差は、正方形の 4 回対称のため $(r/a)^4$ に比例する (表の差は、$a$ を 2 倍にすると約 16 分の 1)。規格化と係数が合っている。K64・pysad (`Solver2D`) はこの連続の固有値の代わりに、5 点差分の固有値 $(2-2\cos(\pi p/n_x))/\Delta x^2$ ($\simeq(p\pi/a)^2[1 - (p\pi/n_x)^2/12]$) を使う (メッシュが粗いと差が出る: [docs/10_tracking.md](../docs/10_tracking.md) の PSPAC の警告)。K64 の PSPAC の誤り (B93〜B96) は本節の式とは別。

### 7.5 ガウス束の蹴りの平均と、SPAC の確認

(17.25) の電位から、束の全粒子で平均した蹴りの傾き $\langle x\,\Delta p_x\rangle/\langle x^2\rangle$ (横) と $\langle z\,\Delta\delta\rangle/\langle z^2\rangle$ (縦) を閉じた形で出し、pysad の SPAC の追跡と比べる。条件は、丸い束 ($\sigma_x = \sigma_y = \sigma$)、長さ $L$ のドリフトの間に粒子が動かないとする近似。

**段 1: (17.25) の積分変数を取り替える**。$t = 1/\tau^2$ とおく。$d\tau = -\tfrac12t^{-3/2}dt$、$1 + 2\sigma_i^2\tau^2 = (t + 2\sigma_i^2)/t$、$\dfrac{x_i^2\tau^2}{1 + 2\sigma_i^2\tau^2} = \dfrac{x_i^2}{t + 2\sigma_i^2}$。3 方向の $1/\sqrt{1 + 2\sigma_i^2\tau^2}$ の積は $t^{3/2}/\sqrt{\prod_i(t + 2\sigma_i^2)}$ で、$d\tau$ の $t^{-3/2}$ と打ち消す。$a \equiv 2\sigma^2$、$c \equiv 2\sigma_\zeta^2 = 2(\gamma\sigma_z)^2$ と書くと

$$
\phi(x,y,\zeta) = \frac{Q}{4\pi\epsilon_0}\,\frac{1}{\sqrt\pi}\int_0^\infty dt\,\frac{\exp\!\bigl[-(x^2+y^2)/(a+t) - \zeta^2/(c+t)\bigr]}{(a+t)\sqrt{c+t}}
\tag{17.25a}
$$

**段 2: 蹴り**。静止系の場は $E'_x = -\partial\phi/\partial x$、$E'_\zeta = -\partial\phi/\partial\zeta$。(17.25a) の指数を微分して

$$
E'_x = \frac{Q}{4\pi\epsilon_0}\,f_x,\quad f_x = \frac{1}{\sqrt\pi}\int_0^\infty dt\,\frac{2x}{a+t}\,\frac{e^{-(\cdots)}}{(a+t)\sqrt{c+t}},\qquad
E'_\zeta = \frac{Q}{4\pi\epsilon_0}\,f_\zeta,\quad f_\zeta = \frac{1}{\sqrt\pi}\int_0^\infty dt\,\frac{2\zeta}{c+t}\,\frac{e^{-(\cdots)}}{(a+t)\sqrt{c+t}}
$$

実験室系で束と一緒に動く粒子の横の力は $eE'_x/\gamma$、縦の力は $eE'_\zeta$ (§7.1)。$L$ を進む時間は $L/(\beta c)$、$p_0 = \gamma m\beta c$、$Q = Ne$、$r_e = e^2/(4\pi\epsilon_0mc^2)$ なので

$$
\Delta p_x = \frac{eE'_x}{\gamma}\frac{L}{\beta c\,p_0} = \frac{Nr_eL}{\gamma^2\beta^2}\,f_x,\qquad
\Delta\delta = eE'_\zeta\,\frac{L}{\beta c\,p_0} = \frac{Nr_eL}{\gamma\beta^2}\,f_\zeta
$$

**段 3: ガウス分布での平均 (1 方向ずつ)**。$x$ は分散 $\sigma^2 = a/2$ のガウス分布。指数の和は $-x^2\left(\dfrac1{a+t} + \dfrac1a\right) = -x^2\dfrac{2a+t}{a(a+t)}$ で、これは分散 $s^2 = \dfrac{a(a+t)}{2(2a+t)} = \sigma^2\dfrac{a+t}{2a+t}$ のガウス関数。$\int x^2e^{-x^2/2s^2}dx = \sqrt{2\pi}\,s^3$、$\int e^{-x^2/2s^2}dx = \sqrt{2\pi}\,s$ を $\sqrt{2\pi}\,\sigma$ で割って

$$
\Bigl\langle x^2e^{-x^2/(a+t)}\Bigr\rangle = \frac{s^3}{\sigma} = \sigma^2\left(\frac{a+t}{2a+t}\right)^{3/2},\qquad
\Bigl\langle e^{-y^2/(a+t)}\Bigr\rangle = \frac{s}{\sigma} = \left(\frac{a+t}{2a+t}\right)^{1/2}
$$

$\zeta$ も同じ形で、$\bigl\langle e^{-\zeta^2/(c+t)}\bigr\rangle = \left(\dfrac{c+t}{2c+t}\right)^{1/2}$、$\bigl\langle\zeta^2e^{-\zeta^2/(c+t)}\bigr\rangle = \sigma_\zeta^2\left(\dfrac{c+t}{2c+t}\right)^{3/2}$。

**段 4: 横の傾き**。$\langle x f_x\rangle$ の被積分関数は、段 3 の 3 つの平均の積に $\dfrac{2}{(a+t)^2\sqrt{c+t}}$ を掛けたもの:
$\dfrac{2}{(a+t)^2\sqrt{c+t}}\cdot\sigma^2\dfrac{(a+t)^2}{(2a+t)^2}\cdot\dfrac{\sqrt{c+t}}{\sqrt{2c+t}} = \dfrac{2\sigma^2}{(2a+t)^2\sqrt{2c+t}}$。$\langle x^2\rangle = \sigma^2$ で割って

$$
\frac{\langle x\,\Delta p_x\rangle}{\langle x^2\rangle} = \frac{Nr_eL}{\gamma^2\beta^2}\,\frac{2}{\sqrt\pi}\int_0^\infty\frac{dt}{(2a+t)^2\sqrt{2c+t}}
\tag{17.25b}
$$

長い束 ($c \gg a$、つまり $\gamma\sigma_z \gg \sigma$) では、被積分関数が効くのは $t \lesssim a$ で、そこでは $\sqrt{2c+t} \simeq \sqrt{2c} = 2\gamma\sigma_z$。$\int_0^\infty dt/(2a+t)^2 = 1/(2a) = 1/(4\sigma^2)$ なので

$$
\frac{\langle x\,\Delta p_x\rangle}{\langle x^2\rangle} \simeq \frac{Nr_eL}{4\sqrt\pi\,\gamma^3\beta^2\,\sigma_z\sigma^2}
\tag{17.25c}
$$

これは 2 次元の式と同じである: (17.24) のペルビアンス $K = 2r_e\lambda/(\beta^2\gamma^3)$ で、丸いガウス分布の rms の意味の線形の力は $x'' = Kx/(4\sigma^2)$、線密度の束での平均は $\langle\lambda\rangle = N/(2\sqrt\pi\,\sigma_z)$ (ガウス分布の 2 乗の積分)。$K$ の $\lambda$ を $\langle\lambda\rangle$ に置き換えた $KL/(4\sigma^2)$ が (17.25c) になる。

**段 5: 縦の傾き (自由空間)**。同じく $\langle\zeta f_\zeta\rangle$ の被積分関数は $\dfrac{2}{(a+t)(c+t)^{3/2}}\cdot\dfrac{a+t}{2a+t}\cdot\sigma_\zeta^2\dfrac{(c+t)^{3/2}}{(2c+t)^{3/2}} = \dfrac{2\sigma_\zeta^2}{(2a+t)(2c+t)^{3/2}}$。$z = \zeta/\gamma$、$\langle z^2\rangle = \sigma_\zeta^2/\gamma^2$ なので、$\langle z\Delta\delta\rangle/\langle z^2\rangle = \gamma\langle\zeta\Delta\delta\rangle/\sigma_\zeta^2$ で

$$
\frac{\langle z\,\Delta\delta\rangle}{\langle z^2\rangle} = \frac{Nr_eL}{\beta^2}\,\frac{2}{\sqrt\pi}\int_0^\infty\frac{dt}{(2a+t)(2c+t)^{3/2}}
\tag{17.25d}
$$

この積分は初等関数で出る。$w = \sqrt{\beta_1 + t}$ ($\alpha_1 \equiv 2a$、$\beta_1 \equiv 2c$、$q^2 \equiv \beta_1 - \alpha_1$) とおくと $dt = 2w\,dw$ で、$\displaystyle\int_{\sqrt{\beta_1}}^\infty\frac{2\,dw}{(w^2 - q^2)w^2}$。部分分数 $\dfrac{1}{(w^2-q^2)w^2} = \dfrac1{q^2}\left[\dfrac1{w^2-q^2} - \dfrac1{w^2}\right]$、$\displaystyle\int_{\sqrt{\beta_1}}^\infty\frac{dw}{w^2-q^2} = \frac1{2q}\ln\frac{\sqrt{\beta_1}+q}{\sqrt{\beta_1}-q}$、$\displaystyle\int_{\sqrt{\beta_1}}^\infty\frac{dw}{w^2} = \frac1{\sqrt{\beta_1}}$ から

$$
\int_0^\infty\frac{dt}{(\alpha_1+t)(\beta_1+t)^{3/2}} = \frac{2}{q^2}\left[\frac{1}{2q}\ln\frac{\sqrt{\beta_1}+q}{\sqrt{\beta_1}-q} - \frac{1}{\sqrt{\beta_1}}\right]
\simeq \beta_1^{-3/2}\left[\ln\frac{4\beta_1}{\alpha_1} - 2\right]\quad(\alpha_1 \ll \beta_1)
$$

(近似は $q \simeq \sqrt{\beta_1}\,(1 - \alpha_1/2\beta_1)$ から $\sqrt{\beta_1} - q \simeq \alpha_1/(2\sqrt{\beta_1})$、$\sqrt{\beta_1} + q \simeq 2\sqrt{\beta_1}$。) $(2c)^{3/2} = 8\gamma^3\sigma_z^3$ なので

$$
\frac{\langle z\,\Delta\delta\rangle}{\langle z^2\rangle} \simeq \frac{Nr_eL}{4\sqrt\pi\,\gamma^3\beta^2\,\sigma_z^3}\left[\ln\frac{4c}{a} - 2\right]\qquad(\text{自由空間})
\tag{17.25e}
$$

**段 6: 半径 $b$ の導体の管の中**。静止系の束が管の半径より十分長い ($\gamma\sigma_z \gg b$) とき、各 $\zeta$ での電位は、壁で 0 になる 2 次元の解になる: $\phi = \dfrac{e\lambda'(\zeta)}{4\pi\epsilon_0}\,g(r)$、$g(r) = \mathrm{Ein}\!\left(\dfrac{b^2}{2\sigma^2}\right) - \mathrm{Ein}\!\left(\dfrac{r^2}{2\sigma^2}\right)$、$\mathrm{Ein}(u) = \displaystyle\int_0^u\frac{1-e^{-s}}{s}ds$ ((17.10) の壁を基準にした電位と同じ形。[coll_05_spac_pspac.out.txt](outputs/coll_05_spac_pspac.out.txt) (b))。横の場は壁に依らない (中心に置いた丸い束では、壁の像の電荷は内部に場を作らない)。縦は、静止系の線密度 $\lambda' = \lambda_N/\gamma$ ($\lambda_N$ は実験室系の個数の線密度) と $d/d\zeta = \gamma^{-1}d/dz$ から $E'_\zeta = -\dfrac{e\,g(r)}{4\pi\epsilon_0\gamma^2}\dfrac{d\lambda_N}{dz}$ で

$$
\Delta\delta = -\frac{r_eL}{\beta^2\gamma^3}\,g(r)\,\frac{d\lambda_N}{dz}
$$

平均は 2 つに分かれる。(i) $\lambda_N = \dfrac{N}{\sqrt{2\pi}\sigma_z}e^{-z^2/2\sigma_z^2}$、$d\lambda_N/dz = -z\lambda_N/\sigma_z^2$。段 3 の式で $t = 0$ とおくと $\langle z^2e^{-z^2/2\sigma_z^2}\rangle = \sigma_z^2/2^{3/2}$ なので $\langle z\,d\lambda_N/dz\rangle = -\dfrac{N}{\sqrt{2\pi}\sigma_z}\dfrac{1}{2^{3/2}} = -\dfrac{N}{4\sqrt\pi\,\sigma_z}$。(ii) $u = r^2/2\sigma^2$ は平均 1 の指数分布に従う。部分積分で $\langle\mathrm{Ein}(u)\rangle = \displaystyle\int_0^\infty e^{-u}\mathrm{Ein}(u)\,du = \int_0^\infty\frac{e^{-u} - e^{-2u}}{u}du = \ln2$ (最後は Frullani の積分)。したがって

$$
\frac{\langle z\,\Delta\delta\rangle}{\langle z^2\rangle} = \frac{Nr_eL}{4\sqrt\pi\,\gamma^3\beta^2\,\sigma_z^3}\,\langle g\rangle,\qquad \langle g\rangle = \mathrm{Ein}\!\left(\frac{b^2}{2\sigma^2}\right) - \ln2\qquad(\text{導体の管の中})
\tag{17.25f}
$$

(17.25e) の係数 $\ln(4c/a) - 2$ が $\langle g\rangle$ に替わるだけである。管の壁は縦の場を弱める: 遠くの電荷の作る場を、壁の像の電荷が打ち消す。

**数値** ([coll_12_spac_gaussian_pipe.out.txt](outputs/coll_12_spac_gaussian_pipe.out.txt)。電子、200 MeV/c ($\gamma = 391.39$)、$N = 10^{11}$、$\sigma = 1$ mm、$\sigma_z = 2$ mm、$L = 0.5$ m。$\gamma\sigma_z = 0.783$ m):

- 横: (17.25b) の積分 $1.657299\times10^{-4}$、(17.25c) $1.657317\times10^{-4}$ (比 0.999990)。
- 縦 (自由空間): (17.25d) の積分 $5.266968\times10^{-4}$、(17.25e) $5.266955\times10^{-4}$ (係数 $\ln(4c/a) - 2 = 12.712$)。
- 縦 (管の中): $b = 5$・20・50 mm で $\langle g\rangle = 2.410$・5.182・7.015、傾き $0.998\times10^{-4}$・$2.147\times10^{-4}$・$2.907\times10^{-4}$ (自由空間の 0.19・0.41・0.55 倍)。$\langle\mathrm{Ein}\rangle = \ln2$ は数値積分と 12 桁一致。

**pysad の SPAC との比較** (同じ出力の (d)。v2 モード、DRIFT の `RADIUS` $= b$、`RFSW`、10 万粒子、乱数の種は 1 つ):

| `RADIUS` [m] | 横の傾き (x・y) / (17.25c) | rms($\Delta p_x$) / 解析 | 縦の傾き / (17.25f) | rms($\Delta\delta$) / 解析 |
|---|---|---|---|---|
| 0.005 | 1.0045・1.0003 | 0.9999 | 1.0038 | 1.021 |
| 0.02 | 1.0044・1.0002 | 0.9999 | 1.0044 | 1.019 |
| 0.05 | 1.0044・1.0002 | 0.9999 | 1.0041 | 1.016 |

pysad の SPAC は、導体の管の中の式と、傾きが 0.5% 以内、rms が 2% 以内で合う (rms が 1 より大きいのは、粒子の数が有限であることによる雑音とみられる: `RADIUS` = 0.02 で、2 万粒子では 1.12 倍、10 万粒子では 1.02 倍)。縦の蹴りは `RADIUS` に依り、自由空間の値 (17.25e) の 0.19〜0.55 倍になる。pysad の SPAC が解いているのは管の中の場なので、自由空間の式と比べると縦だけが小さく見える。

**数値積分の注意**。(17.25a) の勾配を粒子ごとに数値積分して基準を作るとき、被積分関数には幅 $t \sim \sigma^2$ ($10^{-6}$ m²) の細い山と、$t \sim (\gamma\sigma_z)^2$ (1 m²) まで続く裾がある。$[0, \infty)$ を 1 回の求積 (`scipy.integrate.quad`) で積分すると、この例では横の傾きが $1.219\times10^{-4}$ (正しい値の 0.736 倍) と小さく出る (同じ出力の (b)。警告は出る)。積分の区間を尺度ごとに分けると $1.698\times10^{-4}$ (同じ 1500 粒子。正しい値との差 2.4% は粒子の数による揺らぎ) になる。平均を先に取った (17.25b)・(17.25d) は 1 次元の滑らかな積分で、この問題が起きない。

**限界**: 確かめたのは 1 つの条件 (上の値) と `RADIUS` の 3 通りだけ。粒子が $L$ の間に動かない近似、$\gamma\sigma_z \gg b$ (管の中の式)、$b \gg \sigma$ ((17.25f) の $\langle\mathrm{Ein}\rangle = \ln2$ は壁の外に粒子が無いことを使う) の範囲。偏平な束、中心からずれた束、短い束 ($\gamma\sigma_z \lesssim b$) は比べていない。K64 の SPAC (gs) との比較ではない。

## 8. Touschek 効果

同じバンチの 2 粒子が散乱して、一方の縦運動量が運動量アクセプタンスを超え、粒子が失われる損失率を導く。実験室系ではなく、バンチの静止系 (記号に $*$) で考える。

### 8.1 静止系での散乱と損失の条件

静止系の運動量 ($mc$ 単位) は、横方向が $p^*_\perp = p_0x'$ ($p_0 = \beta\gamma$、$x'\sim10^{-4}$ で $p^*\sim0.6$。非相対論的 ($p^*\ll1$) は粗い近似になりうる: §17)。2 粒子の運動量 $\vec p_1,\vec p_2$ の相対運動量を $\vec q = \vec p_1 - \vec p_2$ とする。質量中心系では各粒子の運動量は $\pm\vec q/2$、大きさ $|q|/2$ で、弾性散乱は方向 $\hat n$ だけを変える。**縦運動量の変化**: 縦 ($z$) 成分は $\Delta p^*_z = \tfrac{|q|}{2}(n_z - \hat q_z)\simeq\tfrac{|q|}2n_z$ ($\hat q_z\simeq0$: 静止系の縦の運動量の広がりを横に比べて無視する)。実験室系では $\Delta p_s = \gamma\Delta p^*_z$ (静止系の運動量の縦成分は $\gamma$ 倍、エネルギーの変化は非相対論で小さい: $\Delta E^*\sim p\Delta p/m$ が $\gamma\beta\,\Delta p^*_z$ の項に比べて $p^*/mc$ 倍) なので、

$$
\Delta\delta = \frac{\Delta p_s}{p_0\,mc} = \frac{\gamma\,\Delta p_z^*}{\beta\gamma\,mc} = \frac{\Delta p_z^*}{\beta} = \frac{|q|\,n_z}{2\beta}
\tag{17.26}
$$

($mc$ 単位)。粒子が失われる条件 $\Delta\delta > a_+$ (正の運動量アクセプタンス) は $|q|\,n_z > c_+$、$c_\pm \equiv 2\beta a_\pm$ (負側 $\Delta\delta < -a_-$ も同様で $n_z < -c_-/|q|$)。$|q| < c_\pm$ の衝突は、どう散乱しても失われない。

### 8.2 クーロン散乱の断面積 (出発点)

質量中心系の各粒子の速度 $\beta^* = |q|/2$。距離の遠い散乱は Rutherford の断面積: 換算質量 $\mu = m/2$、相対速度 $v_{\rm rel} = 2\beta^*c$、ポテンシャルの強さ $k = r_emc^2$ から $\dfrac{d\sigma}{d\Omega} = \left(\dfrac{k}{2\mu v_{\rm rel}^2}\right)^2\dfrac1{\sin^4(\chi/2)} = \dfrac{r_e^2}{16\beta^{*4}\sin^4(\chi/2)} = \dfrac{r_e^2}{|q|^4\sin^4(\chi/2)}$ ($\chi$: 散乱角、$16\beta^{*4} = |q|^4$)。2 粒子は同種のフェルミ粒子 (電子) なので、交換項とスピン平均を入れる (**入力として使う標準の結果**: 非相対論的な同種の電子の散乱の断面積、Born 近似 $\alpha/\beta^*\ll1$ で位相の因子を 1 とする):

$$
\frac{d\sigma}{d\Omega} = \frac{r_e^2}{|q|^4}\left[\frac1{s^4}+\frac1{c^4}-\frac1{s^2c^2}\right] = \frac{4r_e^2}{|q|^4}\,K(\chi),\quad K(\chi) = \frac{4}{\sin^4\chi}-\frac{3}{\sin^2\chi},\quad s = \sin\tfrac\chi2,\ c = \cos\tfrac\chi2
\tag{17.27}
$$

(**整理**: $s^2c^2 = \sin^2\chi/4$、$s^4+c^4 = 1-2s^2c^2 = 1-\sin^2\chi/2$ から $\dfrac1{s^4}+\dfrac1{c^4} = \dfrac{s^4+c^4}{s^4c^4} = \dfrac{16(1-\sin^2\chi/2)}{\sin^4\chi} = \dfrac{16}{\sin^4\chi}-\dfrac8{\sin^2\chi}$。$\dfrac1{s^2c^2} = \dfrac4{\sin^2\chi}$ を引くと $\dfrac{16}{\sin^4\chi}-\dfrac{12}{\sin^2\chi} = 4K(\chi)$。数値で確認: [coll_02_touschek.out.txt](outputs/coll_02_touschek.out.txt) (a)、$\chi = 0.3, 1.1, 2.5$ で差 $4\times10^{-13}$ 以下。)

**(17.27) の括弧の中の 3 項がどこから来るか**。量子力学の 2 つの結果 (Born 近似の散乱振幅の式と、同種のフェルミ粒子の波動関数の対称性) を使う。この 2 つは引用で、そこから先を順に書く。

1. **散乱振幅 (Born 近似)**。換算質量 $\mu$、相対運動量 $\mu v_{\rm rel}$ の粒子が、ポテンシャル $V(r)$ で角 $\chi$ だけ散乱する振幅は $f(\chi) = -\dfrac{\mu}{2\pi\hbar^2}\displaystyle\int V(r)\,e^{-i\vec\kappa\cdot\vec r}\,d^3r$ ($\hbar\vec\kappa$ は運動量の移行で、大きさは $\hbar\kappa = 2\mu v_{\rm rel}\sin(\chi/2)$: 長さ $\mu v_{\rm rel}$ の運動量ベクトルを角 $\chi$ だけ回したときの差)。断面積は $d\sigma/d\Omega = |f|^2$。
2. **クーロンポテンシャル $V = k/r$ の積分**。遠方を $e^{-\epsilon r}$ で弱めて計算し、最後に $\epsilon\to0$ とする: $\displaystyle\int\frac{e^{-\epsilon r}}{r}e^{-i\vec\kappa\cdot\vec r}d^3r = \frac{4\pi}{\kappa}\int_0^\infty e^{-\epsilon r}\sin\kappa r\,dr = \frac{4\pi}{\kappa^2+\epsilon^2}\to\frac{4\pi}{\kappa^2}$ (角度の積分で $e^{-i\kappa r\cos\vartheta}$ が $2\sin\kappa r/(\kappa r)$ になる。数値で確認: [coll_09_touschek_closed.out.txt](outputs/coll_09_touschek_closed.out.txt) (d))。したがって
   $$f(\chi) = -\frac{\mu}{2\pi\hbar^2}\cdot\frac{4\pi k}{\kappa^2} = -\frac{2\mu k}{\hbar^2\kappa^2} = -\frac{k}{2\mu v_{\rm rel}^2}\,\frac{1}{\sin^2(\chi/2)}$$
   ($\hbar^2\kappa^2 = 4\mu^2v_{\rm rel}^2\sin^2(\chi/2)$ を入れた。$\hbar$ は消える。) $|f|^2$ が上の Rutherford の断面積である。
3. **同種の 2 粒子**。質量中心系では、2 粒子は反対向きに出る。方向 $\chi$ の検出器に粒子が来るのは、「粒子 1 が角 $\chi$ だけ曲がった」場合と、「粒子 1 が角 $\pi-\chi$ だけ曲がり、粒子 2 が検出器に来た」場合の 2 通りで、同種の粒子ではこの 2 つを区別できない。量子力学では、区別できない 2 つの場合は**振幅を**足す (確率を足すのではない)。電子はフェルミ粒子で、全体の波動関数は 2 粒子の入れ替えで符号を変える。2 つのスピンの合成が 0 の状態 (スピンの部分が反対称、4 つの状態のうち 1 つ = 重み $\tfrac14$) では空間の部分が対称で、振幅は $f(\chi)+f(\pi-\chi)$。合成が 1 の状態 (スピンの部分が対称、3 つ = 重み $\tfrac34$) では空間の部分が反対称で、振幅は $f(\chi)-f(\pi-\chi)$。
4. **偏極していないビームの平均**。$f$ は実数なので
   $$\frac{d\sigma}{d\Omega} = \tfrac14\bigl[f(\chi)+f(\pi-\chi)\bigr]^2+\tfrac34\bigl[f(\chi)-f(\pi-\chi)\bigr]^2 = f(\chi)^2+f(\pi-\chi)^2-f(\chi)\,f(\pi-\chi)$$
   (展開すると、交差項の係数は $\tfrac14\cdot2-\tfrac34\cdot2 = -1$。) $f(\chi)\propto1/s^2$、$f(\pi-\chi)\propto1/\sin^2\bigl((\pi-\chi)/2\bigr) = 1/c^2$ を入れると、括弧の中は $\dfrac1{s^4}+\dfrac1{c^4}-\dfrac1{s^2c^2}$ になる。第 1 項が Rutherford、第 2 項が相手の粒子が来る場合、第 3 項が 2 つの場合の干渉 (交換項) である (数値で確認: 同 (c))。
5. **「位相の因子を 1 とする」の意味**。クーロン散乱の厳密な振幅は、Born 近似の $f$ に位相 $\exp[-i\eta\ln\sin^2(\chi/2)]$ ($\eta = \alpha/\beta_{\rm rel}$、$\alpha\simeq1/137$、$\beta_{\rm rel} = v_{\rm rel}/c$) が掛かったものである。$|f|^2$ には効かないが、交差項には $\cos[\eta\ln\tan^2(\chi/2)]$ が掛かる。$\eta\ll1$ ならこれを 1 としてよい (§8.6 の条件 (ii))。

### 8.3 損失の立体角の積分 $W(\kappa)$

$\hat q$ は横の面 ($x$-$y$ 面) にあるとし ($q_z = 0$)、$\hat q = \hat x$ とする。散乱方向 $\hat n$ に、$z$ 軸を極軸とする極角 $\theta$・方位角 $\psi$ をとる: $n_z = \cos\theta$、$\hat n\cdot\hat q = \sin\theta\cos\psi = \cos\chi$。したがって $\sin^2\chi = 1-\sin^2\theta\cos^2\psi$。損失の条件 $n_z > c/|q| \equiv 1/\kappa$ ($\kappa = |q|/c$) の領域で $K(\chi)$ を積分する ($d\Omega = d(\cos\theta)\,d\psi$、$u = \cos\theta$)。$\psi$ の積分は、$a = \sin^2\theta = 1-u^2$ として

$$
\int_0^{2\pi}\frac{d\psi}{1-a\cos^2\psi} = \frac{2\pi}{\sqrt{1-a}} = \frac{2\pi}{u},\qquad
\int_0^{2\pi}\frac{d\psi}{(1-a\cos^2\psi)^2} = \frac{\pi(2-a)}{(1-a)^{3/2}} = \frac{\pi(1+u^2)}{u^3}
$$

(1 つ目は $\int_0^{2\pi}\frac{d\psi}{1-a\cos^2\psi}$ の標準の積分。2 つ目は、$I(a) = \int\frac{d\psi}{1-a\cos^2\psi}$ とすると $\int\frac{d\psi}{(1-a\cos^2\psi)^2} = I+aI'$ ($\frac{1}{(1-a\cos^2)^2} = \frac1{1-a\cos^2}+\frac{a\cos^2}{(1-a\cos^2)^2}$ と $I' = \int\frac{\cos^2\psi}{(1-a\cos^2\psi)^2}$ から)、$I+aI' = \frac{2\pi}{\sqrt{1-a}}+\frac{\pi a}{(1-a)^{3/2}}$。数値確認: [coll_02_touschek.out.txt](outputs/coll_02_touschek.out.txt) (b)、$u = 0.2, 0.5, 0.9$ で一致。) よって $K = 4(1-\ldots)^{-2}-3(1-\ldots)^{-1}$ の $\psi$ 積分は $4\cdot\frac{\pi(1+u^2)}{u^3}-3\cdot\frac{2\pi}{u} = \frac{4\pi}{u^3}-\frac{2\pi}{u}$ (sympy: $2\pi(2-u^2)/u^3$)。$u$ について $1/\kappa$ から 1 まで積分して (片側)

$$
W(\kappa) = \int_{1/\kappa}^1\left(\frac{4\pi}{u^3}-\frac{2\pi}{u}\right)du = 2\pi\left[\kappa^2-1-\ln\kappa\right]\quad(\kappa>1),\qquad W = 0\ (\kappa\le1)
\tag{17.28}
$$

($\int4\pi u^{-3}du = -2\pi u^{-2}$ から $2\pi(\kappa^2-1)$、$\int2\pi u^{-1}du = 2\pi\ln\kappa$。) **確認** (b): sympy の積分が $2\pi(\kappa^2-\ln\kappa-1)$ と一致 (差 0)。独立に、極軸を入射方向にとった $(\chi,\phi)$ の 2 重積分の数値 (被積分関数 $\sin\chi\,K(\chi)$、$\sin\chi\sin\phi>1/\kappa$ の領域) は、$\kappa = 1.5, 3, 10$ で $5.30636922$、$43.36269787$、$607.56777659$ で (17.28) と 8 桁一致する。損失の断面積は

$$
\sigma_{\rm loss}(\vec q) = \frac{4r_e^2}{|q|^4}\left[W\!\left(\frac{|q|}{c_+}\right)+W\!\left(\frac{|q|}{c_-}\right)\right]
\tag{17.29}
$$

(正側と負側。散乱後の 2 粒子は $\hat n$ と $-\hat n$ に出るので、それぞれの $n_z$ の符号で、損失する粒子を 1 個ずつ数える。) $\kappa^2$ の項は、小角散乱 ($1/\sin^4\chi$ の裾) を $n_z>1/\kappa$ で切ったことから来る。

### 8.4 損失率: 数え上げと運動量の平均

**数え上げ**: 静止系の密度 $n(\vec r,\vec p) = n_s(\vec r)f(\vec p)$、$\int n_s d^3r = N$。損失する**粒子**の単位体積・単位時間あたりの数を、次の 3 段で書く。

1. **衝突の対**。運動量 $\vec p_1$ の粒子と $\vec p_2$ の粒子の組を、順序をつけて ($\vec p_1$ 側と $\vec p_2$ 側を区別して) $\iint n(\vec p_1)n(\vec p_2)\,d^3p_1d^3p_2$ と積分すると、同じ対 $\{a,b\}$ を ($a$ が 1 の側・$b$ が 2 の側)、($b$ が 1 の側・$a$ が 2 の側) の 2 回数える。対の数は $\tfrac12\iint nn'$。
2. **1 つの対の散乱**。(17.27) の同種粒子の $d\sigma/d\Omega$ は、「質量中心系で、$\hat n$ 方向の $d\Omega$ に**粒子が 1 個見つかる**」確率の断面積 (対称化した振幅の 2 乗で、粒子 $a$ が $\hat n$ に行く場合と $b$ が $\hat n$ に行く場合を区別しない)。1 回の衝突で出射粒子は $\hat n$ と $-\hat n$ の 2 個なので、全立体角の積分 $\int_{4\pi}\frac{d\sigma}{d\Omega}d\Omega$ は衝突の数の**2 倍** (衝突の数は $\tfrac12\int_{4\pi}\frac{d\sigma}{d\Omega}d\Omega$) に当たる。
3. **損失する粒子の数え方**。損失は出射粒子 1 個ごとの性質 ($|n_z|>1/\kappa$)。方向 $\hat n$ の出射粒子が損失なら 1、そうでなければ 0 とする関数 $\chi_{\rm loss}(\hat n)$ を掛けて $\int_{4\pi}\chi_{\rm loss}\frac{d\sigma}{d\Omega}d\Omega$ とすれば、衝突 1 回の 2 個の出射粒子 ($\hat n$ と $-\hat n$) がそれぞれ積分の 2 つの点 ($\hat n$ と $-\hat n$) として 1 回ずつ数えられ、**損失する粒子の数**そのものになる。これが $\sigma_{\rm loss} = \int_{4\pi}\chi_{\rm loss}\frac{d\sigma}{d\Omega}d\Omega$ ((17.29) の正側と負側の和。$K(\chi)$ は $\chi\to\pi-\chi$ で不変で、同じ衝突の 2 粒子を区別しない) で、**(2) の「衝突の数の 2 倍」の 2 は出射粒子を 1 個ずつ数えるので消える**。

したがって、対の重複 (1) の $\tfrac12$ だけが残り、$R^* = \tfrac12\iint nn'v_{\rm rel}\sigma_{\rm loss}$ (単位体積あたりの損失粒子の数/時間)。(衝突の数 ($\tfrac12\int d\sigma$) で数えて 1 衝突あたり 1 個だけが損失と数える、あるいは 2 個とも損失と数える、のどちらも (3) の書き方に含まれる。) 空間の積分は、ガウス分布 $n_s$ の $\int n_s^2d^3r = N^2/V^*$、$V^* = (4\pi)^{3/2}\sqrt{\det\Sigma^*}$ ($\Sigma^*$: 静止系の位置の共分散。$z^* = \gamma z$ なので $\Sigma^*_{zz} = \gamma^2\sigma_z^2$、$V^* = \gamma(4\pi)^{3/2}\sigma_x\sigma_y\sigma_z$)。粒子あたりの率は

$$
\frac1{\tau^*} = \frac{R^*}{N} = \frac{Nc}{2V^*}\Big\langle|q|\,\sigma_{\rm loss}(\vec q)\Big\rangle_{\vec q},\qquad v_{\rm rel} = c|q|\ (\text{非相対論})
\tag{17.30}
$$

**運動量の平均**: 2 粒子は同じ位置にいる。同時ガウス分布の位置を固定したときの運動量は、条件付き分布 (§4.1 と同じ): 共分散 $P = \Sigma_{pp}-\Sigma_{px}\Sigma_{xx}^{-1}\Sigma_{xp}$、平均 $\Sigma_{px}\Sigma_{xx}^{-1}\vec x$。同じ位置の 2 粒子は平均が同じなので、相対運動量 $\vec q = \vec p_1-\vec p_2$ では平均が相殺し、$\vec q\sim\mathcal N(0,2P)$。K64 の `pl` はこの $P$ ($p_0$ 単位) で、pysad は $p_0^2$ を掛けて $mc$ 単位にする (`P = pl[:2,:2]*p0**2`)。縦の広がりは無視し、$x$-$y$ の $2\times2$ のブロックの固有値を $\lambda_1\ge\lambda_2$ (添字つきの $\lambda_i$ は、この節と §9 では運動量の共分散の固有値。§4・§7・§10 の線密度 $\lambda$ とは別の量)、$\alpha_i = 1/(4\lambda_i)$ とする。$\vec q = k(\cos\varphi,\sin\varphi)$ の密度は $g = \dfrac{\exp[-k^2(\alpha_1\cos^2\varphi+\alpha_2\sin^2\varphi)]}{4\pi\sqrt{\lambda_1\lambda_2}}$ ($\det(2P) = 4\lambda_1\lambda_2$ から $2\pi\sqrt{4\lambda_1\lambda_2}$)。$\varphi$ の積分は、$\alpha_1\cos^2\varphi+\alpha_2\sin^2\varphi = \frac{\alpha_1+\alpha_2}{2}-\frac{\alpha_2-\alpha_1}{2}\cos2\varphi$ と $\int_0^{2\pi}e^{z\cos2\varphi}d\varphi = 2\pi I_0(z)$ から $2\pi e^{-k^2\alpha_1}I_{0e}(z)$、$z = k^2(\alpha_2-\alpha_1)/2$、$I_{0e}(z) = e^{-z}I_0(z)$ ($\frac{\alpha_1+\alpha_2}2 k^2 = \alpha_1k^2+z$)。(17.29) の $|q|\sigma_{\rm loss} = 4r_e^2k^{-3}[W+W]$ を入れ、$d^2q = k\,dk\,d\varphi$ で

$$
\Big\langle|q|\sigma_{\rm loss}\Big\rangle = \frac{4r_e^2}{4\pi\sqrt{\lambda_1\lambda_2}}\,2\pi\sum_\pm\int_{c_\pm}^\infty dk\,k^{-2}W(k/c_\pm)\,e^{-k^2\alpha_1}I_{0e}(z) = \frac{2r_e^2}{\sqrt{\lambda_1\lambda_2}}\sum_\pm J(c_\pm)
$$

$$
J(c) = \int_c^\infty dk\,k^{-2}\,W(k/c)\,e^{-k^2\alpha_1}\,I_{0e}\!\left(\frac{k^2(\alpha_2-\alpha_1)}2\right)
\tag{17.31}
$$

(積分の下限は $W = 0$ ($k<c$) による。) **確認** ([coll_02_touschek.out.txt](outputs/coll_02_touschek.out.txt) (c)): $\lambda_1 = 4\times10^{-6}$、$\lambda_2 = 10^{-6}$、$c = 1.2\times10^{-3}$ で、$\vec q$ を 400 万個サンプリングして $4W/|q|^3$ の平均をとると $2.87209\times10^9\pm7\times10^5$、(17.31) の $(2/\sqrt{\lambda_1\lambda_2})J$ は $2.87300\times10^9$ (差は 1.2σ)。

**実験室系の寿命**: (17.30) と (17.31) から、静止系の率は $1/\tau^* = r_e^2cN\sum_\pm J/(V^*\sqrt{\lambda_1\lambda_2})$。静止系の時間は実験室の時間の $1/\gamma$ (時間の遅れ) なので $1/\tau = (1/\gamma)(1/\tau^*)$:

$$
\frac1{\tau_{\rm inst}} = \frac{r_e^2\,c\,N}{\gamma\,V^*\sqrt{\lambda_1\lambda_2}}\sum_{\pm}J(2\beta a_\pm)
\tag{17.32}
$$

(1 点の瞬間の率。リング全体は、各区間 (長さ $\mathtt{al}$) の率を $\mathtt{al}/C$ で重みづけして足す: $1/\tau = \sum_{\rm slice}(\mathtt{al}/C)/\tau_{\rm inst}$。) $\lambda_1\lambda_2 = p_0^4\sigma_{x'}^2\sigma_{y'}^2$ (局所の角度の広がり) を入れると、$1/\tau\propto N/(\gamma^2\sigma_x\sigma_y\sigma_z\,p_0^2\sigma_{x'}\sigma_{y'})$ で、標準の式の $\gamma^{-2}$ の依存性。**確認** (d): 3 GeV の電子、$\sigma_x = 100\ \mu$m、$\sigma_y = 10\ \mu$m、$\sigma_z = 5$ mm、$\sigma_{x'}\ \sigma_{y'}$ = $10^{-4}$、$3\times10^{-5}$、$N = 10^{10}$、$a = 2\%$、長さ 1 m の 1 区間で、上の式を `scipy` の積分で組んだ値は $9.938313\times10^{-5}$ s$^{-1}$、pysad の `piwinski_slice_rate` は $9.938313\times10^{-5}$ s$^{-1}$ (比 $1.000000$)。(17.32) の係数 (数え上げの $\tfrac12$、$\tfrac1\gamma$、$V^*$、$I_{0e}$) まで、pysad の式と一致する。

### 8.5 平坦ビームの極限と K64 の `touckf`

横の運動量の広がりが 1 方向だけ ($\lambda_2\to0$、$z\to\infty$) の極限では $I_{0e}(z)\to1/\sqrt{2\pi z}\simeq2\sqrt{\lambda_2/\pi}/k$ なので、(17.32) は ($\sum_\pm$ の 1 つについて)

$$
\frac1{\tau_{\rm inst}} = \frac{2r_e^2cN}{\gamma V^*\sqrt{\pi\lambda_1}}\int_c^\infty dk\,k^{-3}W(k/c)\,e^{-k^2\alpha_1}
$$

$t = \alpha_1k^2$ (したがって $k^{-3}dk = \alpha_1dt/(2t^2)$、$\kappa = k/c = \sqrt{t/\varepsilon}$、$\varepsilon \equiv \alpha_1c^2 = \beta^2a^2/\lambda_1 = (a/\gamma\sigma')^2$) と置くと

$$
\frac1{\tau_{\rm inst}} = \frac{\sqrt\pi\,r_e^2\,c\,N}{2\gamma V^*\lambda_1^{3/2}}\,H(\varepsilon),\qquad
H(\varepsilon) = \int_\varepsilon^\infty\frac{dt}{t^2}\left[\frac t\varepsilon-1-\frac12\ln\frac t\varepsilon\right]e^{-t}
\tag{17.33}
$$

(1 方向の運動量の広がりの標準の式の形。$\varepsilon$ は、運動量アクセプタンスを静止系の運動量の広がりで割った量の 2 乗。)

**$H(\varepsilon)$ の閉じた形と、標準の関数 $D(\varepsilon)$**。$H$ の 3 つの項を順に積分する。指数積分 $E_1(\varepsilon) = \int_\varepsilon^\infty e^{-t}\,dt/t$ を使う。

- 第 1 項: $\dfrac1\varepsilon\displaystyle\int_\varepsilon^\infty\frac{e^{-t}}{t}dt = \frac{E_1(\varepsilon)}{\varepsilon}$。
- 第 2 項: 部分積分 ($\int e^{-t}t^{-2}dt = -e^{-t}/t-\int e^{-t}t^{-1}dt$) で $-\displaystyle\int_\varepsilon^\infty\frac{e^{-t}}{t^2}dt = -\frac{e^{-\varepsilon}}{\varepsilon}+E_1(\varepsilon)$。
- 第 3 項: $u = \ln(t/\varepsilon)\,e^{-t}$、$dv = t^{-2}dt$ ($v = -1/t$) の部分積分。端の項は、下端で $\ln1 = 0$、上端で $e^{-t}\to0$ なので 0。$du = \left[\dfrac{e^{-t}}{t}-\ln\dfrac t\varepsilon\,e^{-t}\right]dt$ から
  $$-\frac12\int_\varepsilon^\infty\ln\frac t\varepsilon\,\frac{e^{-t}}{t^2}dt = -\frac12\int_\varepsilon^\infty\frac{e^{-t}}{t^2}dt+\frac12\int_\varepsilon^\infty\ln\frac t\varepsilon\,\frac{e^{-t}}{t}dt = -\frac12\left[\frac{e^{-\varepsilon}}{\varepsilon}-E_1\right]+\frac12\int_\varepsilon^\infty\frac{\ln t}{t}e^{-t}dt-\frac{\ln\varepsilon}{2}E_1$$

3 つを足すと

$$
H(\varepsilon) = -\frac{3}{2}\,\frac{e^{-\varepsilon}}{\varepsilon}+\frac12\int_\varepsilon^\infty\frac{\ln t}{t}\,e^{-t}\,dt+E_1(\varepsilon)\left[\frac1\varepsilon+\frac32-\frac{\ln\varepsilon}{2}\right]
\tag{17.33a}
$$

両辺に $\varepsilon^{3/2}$ を掛けたものが、Touschek 寿命の標準の式に現れる関数

$$
D(\varepsilon) \equiv \varepsilon^{3/2}H(\varepsilon) = \sqrt\varepsilon\left[-\frac32e^{-\varepsilon}+\frac\varepsilon2\int_\varepsilon^\infty\frac{\ln t}{t}e^{-t}dt+\frac12\bigl(3\varepsilon-\varepsilon\ln\varepsilon+2\bigr)E_1(\varepsilon)\right]
\tag{17.33b}
$$

である。(17.33) を $D$ で書き直す: $\varepsilon = \beta^2a^2/\lambda_1$ から $H/\lambda_1^{3/2} = D/(\varepsilon\lambda_1)^{3/2} = D/(\beta a)^3$、$V^* = \gamma(4\pi)^{3/2}\sigma_x\sigma_y\sigma_z$、$\sqrt\pi/(4\pi)^{3/2} = 1/(8\pi)$ を入れ、正側と負側のアクセプタンスが同じ ($a_+ = a_- = a$。$\sum_\pm$ で 2 倍) とすると

$$
\frac1{\tau_{\rm inst}} = 2\cdot\frac{\sqrt\pi\,r_e^2cN}{2\gamma\cdot\gamma(4\pi)^{3/2}\sigma_x\sigma_y\sigma_z}\cdot\frac{D(\varepsilon)}{\beta^3a^3} = \frac{r_e^2\,c\,N}{8\pi\,\gamma^2\,\sigma_x\sigma_y\sigma_z\,\beta^3a^3}\,D(\varepsilon),\qquad\varepsilon = \left(\frac{\beta a}{p_0\sigma_{x'}}\right)^2 = \left(\frac{a}{\gamma\sigma_{x'}}\right)^2
\tag{17.33c}
$$

これは、平坦ビームの Touschek 寿命として教科書に載っている形 ($\beta\to1$ で $1/\tau = r_e^2cN\,D(\varepsilon)/(8\pi\gamma^2\sigma_x\sigma_y\sigma_za^3)$) と同じである。**確認** ([coll_09_touschek_closed.out.txt](outputs/coll_09_touschek_closed.out.txt) (a)(b)): (17.33a) は $H$ の数値積分と $\varepsilon = 10^{-3}$〜$3$ の 5 点で $10^{-14}$ 以内、(17.33b) の右辺と $\varepsilon^{3/2}H$ も同じ精度で一致。(17.33) の 2 倍と (17.33c) は、§8.4 の確認 (d) と同じ条件 (ただし $\sigma_{y'}\to0$ の極限) で $1.10165206\times10^{-4}$ s$^{-1}$ で一致する (3 GeV では $\beta^3$ と 1 の差は $4\times10^{-8}$)。

K64 の `tintrb`: `tf=al/vol/(ptrans*p0)**3` が $1/(V^*\lambda_1^{3/2})$ に当たり、`touckf(aez/eztrans)` が $H(\varepsilon)$ の当てはめ。**確認** (e): $H(\varepsilon)$ と `touckf`($=\ln(1/(x\varepsilon_E)+1)e^{-x}(b+\varepsilon_Ex)/(b+x(a+2x))/x$、$a = 5.62966$、$b = 0.75159$、$\varepsilon_E = 7.98221$) の比は、$\varepsilon = 10^{-3}, 10^{-2}, 0.03, 0.1, 0.3, 1, 3, 10$ で $1.0009$、$1.0018$、$0.9991$、$0.9957$、$1.0034$、$1.0070$、$0.9946$、$0.9904$ (1% 以内)。したがって K64 の `touckf` は (17.33) の $H(\varepsilon)$ の当てはめで、$\varepsilon\to0$ では $H\simeq\varepsilon^{-1}[\ln(1/\varepsilon)-\ln\varepsilon_E]$ の形になる (数値: $\varepsilon = 10^{-3}$ で $\varepsilon H(\varepsilon) = 4.853$、$\ln(1/\varepsilon)-\ln\varepsilon_E = 4.830$)。**この導出は、K64 の `touckf` の関数形が、静止系のクーロン散乱の損失断面積の平坦ビームの極限であることを示す**。K64 が `touckl`・`touckm` に積算した値を寿命に直す際の絶対値の係数 (`emit.n` の `TouschekLifetime`) は、本章では確かめていない (§17)。B162 (K64 の `touckf` の適用範囲): 平坦ビームの当てはめ (本節の極限) なので、2 方向の運動量の広がりがある場合 ((17.32) の $J$) は適用外。v2 は (17.32) の型が既定。

### 8.6 条件と限界

(i) 静止系で非相対論的 ($|q|\ll1$)。3 GeV で $p_0\sigma_{x'} = 0.6$ のように 1 に近い場合の相対論的な補正は入れていない。(ii) Born 近似 ($\alpha/\beta^*\ll1$)。しきい値付近 ($\beta^*\sim\beta a$) で $\alpha/\beta^*\sim1$ になりうる。(iii) 静止系の縦の運動量の広がりを無視 ($\sigma_\delta/\gamma\ll p_0\sigma_{x'}$)。(iv) 運動量アクセプタンス $a\gg\sigma_\delta$ (バンチ内の $\delta$ の分布の影響を無視。pysad の `touschek_piwinski` も同じ)。(v) 位置ごとの局所の値の $\mathtt{al}/C$ 平均 (局所運動量アクセプタンスは別: [docs/26](../docs/26_frequency_map_lma.md))。

## 9. バンチ内多重散乱 (IBS、`INTRA`)

IBS は、Touschek と同じクーロン散乱だが、損失ではなく、小角の散乱の累積による運動量の拡散と摩擦 (ビーム行列の成長) を扱う。

### 9.1 1 回の衝突の拡散と摩擦

静止系で、相対運動量 $\vec q$ の 2 粒子が、小さい角度 $\theta$ で散乱する。質量中心系で運動量が回転するので、$|q|$ は保存し、$\Delta\vec q = \Delta\vec q_\perp+\Delta q_\parallel\hat q$、$\Delta q_\parallel = -\frac12|\Delta\vec q_\perp|^2/|q|$ ($|q'|^2 = |q|^2$ から)。$|\Delta\vec q_\perp| = |q|\theta$ とし、$\Delta\vec q_\perp$ の方向は $\hat q$ に垂直な面で一様なので $\langle\Delta q_a\Delta q_b\rangle = w(\delta_{ab}-\hat q_a\hat q_b)$、$w = |q|^2\theta^2/2$、$\langle\Delta q_a\rangle = -(w/|q|)\hat q_a$。

粒子 1 の運動量は $\vec p_1 = \vec p_{\rm cm}+\vec q/2$、$\Delta\vec p_1 = \Delta\vec q/2$ ($\vec p_{\rm cm}$ は不変)。ビーム行列 $\langle p_ip_j\rangle$ の変化は、**拡散項** $\langle\Delta p_i\Delta p_j\rangle$ と**摩擦項** $\langle p_i\Delta p_j\rangle+\langle p_j\Delta p_i\rangle$ の和。$\vec p_{\rm cm}$ と $\vec q$ は独立で $\langle\vec p_{\rm cm}\rangle = 0$ なので、摩擦項は $\vec q/2$ だけが効いて $2\times\left(\tfrac{q_i}2\right)\left(-\tfrac{w}{2|q|}\hat q_j\right) = -\dfrac{w}{2}\dfrac{q_iq_j}{q^2}$。拡散項は $\tfrac w4(\delta_{ij}-\hat q_i\hat q_j)$。和は

$$
\frac{w}{4}\left(\delta_{ij}-\frac{q_iq_j}{q^2}\right)-\frac w2\frac{q_iq_j}{q^2} = \frac w4\left(\delta_{ij}-\frac{3q_iq_j}{q^2}\right)
\tag{17.34}
$$

(摩擦項は、2 つの粒子の運動量の差を縮める向き ($\Delta q_\parallel<0$) で、拡散項の $-2$ 倍の $q_iq_j$ を加える。)

### 9.2 小角の断面積と Coulomb 対数

小角の Rutherford (§8.2 の (17.27) 前の式): $d\sigma/d\Omega\simeq r_e^2/(|q|^4\sin^4(\theta/2))\simeq16r_e^2/(|q|^4\theta^4)$。$\int\theta^2d\sigma = 2\pi\int\theta^3\frac{16r_e^2}{|q|^4\theta^4}d\theta = \frac{32\pi r_e^2}{|q|^4}\ln\frac{\theta_{\max}}{\theta_{\min}}$ (対数発散を、最大・最小の角度で切る)。$\ln(\theta_{\max}/\theta_{\min})\equiv\ln\Lambda$。古典的な小角散乱の角度を、衝突係数 $b$ との関係として書く。クーロン斥力 $k/r$ ($k = r_emc^2$) の Rutherford 散乱の軌道から、散乱角 $\theta$ と衝突係数は $b = \dfrac{k}{\mu v_{\rm rel}^2}\cot\dfrac\theta2$ (導き方は下)。小角 ($\cot\frac\theta2\simeq2/\theta$) で $\theta\simeq\dfrac{2k}{\mu v_{\rm rel}^2b}$。$\mu = m/2$、$v_{\rm rel} = 2\beta^*c$、$k = r_emc^2$ を入れると $\mu v_{\rm rel}^2 = 2m\beta^{*2}c^2$ から

$$
\theta\simeq\frac{2r_emc^2}{2m\beta^{*2}c^2\,b} = \frac{r_e}{\beta^{*2}\,b}
$$

**$b$ と $\theta$ の関係の導き方** (力の時間積分 = 運動量の変化)。換算質量 $\mu$ の粒子が、原点の斥力 $k/r^2$ を受けて、速さ $v$ ($= v_{\rm rel}$)、衝突係数 $b$ で入ってくる。

1. 軌道は、最も近づく点と原点を結ぶ直線 (対称軸) について対称。散乱の前後で速さは同じ $v$ で、向きが $\theta$ だけ変わるので、運動量の変化は対称軸の方向で、大きさは $\Delta p = 2\mu v\sin(\theta/2)$ (長さ $\mu v$ の 2 つのベクトルの差)。
2. 対称軸から測った粒子の方位角を $\varphi$ とする。力の対称軸方向の成分は $(k/r^2)\cos\varphi$ なので $\Delta p = \displaystyle\int\frac{k}{r^2}\cos\varphi\,dt$。
3. 角運動量の保存 $\mu r^2\dot\varphi = \mu vb$ (無限遠での値) から $dt = r^2\,d\varphi/(vb)$。これで $r^2$ が消える: $\Delta p = \dfrac{k}{vb}\displaystyle\int\cos\varphi\,d\varphi$。
4. $\varphi$ の範囲。入射の向きと出射の向きのなす角が $\pi-\theta$ (向きが $\theta$ だけ変わる) で、対称軸はその真ん中なので、$\varphi$ は $-(\pi-\theta)/2$ から $+(\pi-\theta)/2$。$\displaystyle\int\cos\varphi\,d\varphi = 2\sin\frac{\pi-\theta}{2} = 2\cos\frac\theta2$。
5. 手順 1 と等しいとおく: $2\mu v\sin\dfrac\theta2 = \dfrac{2k}{vb}\cos\dfrac\theta2$、すなわち $b = \dfrac{k}{\mu v^2}\cot\dfrac\theta2$。

(数値: 運動方程式を直接積分した散乱角と、この式の $\theta = 2\arctan(k/(\mu v^2b))$ が、$b = 0.3$・$1$・$5$ で 6 桁以上一致 (差 $10^{-7}$〜$10^{-6}$ rad。出発点と到達点を有限の距離 2000 に置いたことによる)。[coll_09_touschek_closed.out.txt](outputs/coll_09_touschek_closed.out.txt) (e)。)

(整合の確認: 衝突係数が $b$ から $b+db$ の環の断面積 $d\sigma = 2\pi b\,|db|$ に $b = r_e/(\beta^{*2}\theta)$、$|db| = r_e\,d\theta/(\beta^{*2}\theta^2)$ を入れると $d\sigma = 2\pi r_e^2\,d\theta/(\beta^{*4}\theta^3)$。$d\Omega = 2\pi\theta\,d\theta$ で割って $d\sigma/d\Omega = r_e^2/(\beta^{*4}\theta^4) = 16r_e^2/(|q|^4\theta^4)$ ($\beta^* = |q|/2$)。上の小角の式と一致する: sympy、[coll_08_derivation_steps.out.txt](outputs/coll_08_derivation_steps.out.txt) (d)。) $\theta\propto1/b$ なので、$\theta_{\max}/\theta_{\min} = b_{\max}/b_{\min}$、すなわち $\ln\Lambda = \ln(b_{\max}/b_{\min})$ ($\theta_{\min}$ は $b_{\max}$ (遮蔽)、$\theta_{\max}$ は $b_{\min}$ に対応)。したがって $n$ を相手の密度として、$w$ の衝突率あたりの総和は $n\,v_{\rm rel}\int w\,d\sigma = nc|q|\cdot\frac{|q|^2}{2}\cdot\frac{32\pi r_e^2\ln\Lambda}{|q|^4} = \frac{16\pi r_e^2c\,n\ln\Lambda}{|q|}$ となり、(17.34) を掛けて

$$
\frac{d\langle p_ip_j\rangle}{dt^*} = 4\pi r_e^2\,c\,n\,\ln\Lambda\;\Big\langle\frac{q^2\delta_{ij}-3q_iq_j}{|q|^3}\Big\rangle_{\vec q}
\tag{17.35}
$$

($t^*$: 静止系の時間。$\langle\cdot\rangle$ は相対運動量 $\vec q\sim\mathcal N(0,2P)$ の平均。) 対角の和は $\sum_i(q^2-3q_i^2) = 0$ (トレースレス): 静止系の運動量空間の「エネルギー」$\sum\langle p_i^2\rangle$ はこの小角散乱で保存し、熱い方向 (大きな固有値) から冷たい方向へ移る。

**K64 の `bmin`・`bmax`** (`tintrb.f:223-231`): `bmax = min(bm, bn)`、`bm` = 最小のビームの大きさ (3 次元の主軸の最小)、`bn` = $(V/N)^{1/3}$ (粒子間の距離)。`bmin = max(rclassic/(ptrans*p0)**2, sqrt(vol/π/(ptrans*p0/h0*c)/pbunch/max(taurd)))`: 第 1 項は古典的な最小の衝突係数 $r_e/\beta^{*2}$、第 2 項は「減衰時間 (最大の $\tau_{\rm rd}$) の間に 1 回以上衝突する」断面積 $\pi b^2$ から決まる衝突係数 ($n\,v\,\tau\,\pi b^2 = 1$、$n = N/V$)。`log(2*bmax/bmin)` の定数 2 は K64 の取り方 (導出の $\ln(b_{\max}/b_{\min})$ との差は定数 $\ln2$ の取り方。未確認)。

### 9.3 K64 の拡散行列との対応

静止系の運動量の共分散 $P$ ($3\times3$、$p_0$ 単位。`pl`) の固有値を $\lambda_i$ (`eig`。§8 と同じく、線密度の $\lambda$ とは別の量)、固有ベクトルを $R$ とする。(17.35) の平均を主軸で書くと、$\vec q$ の成分は $\mathcal N(0,2\lambda_i)$。K64 は

$$
f_i = 2\lambda_i\int_0^1\mathrm{fintrbu}(u;\lambda_i/\lambda_j,\lambda_i/\lambda_k)\,du,\qquad e_i = f_j+f_k-2f_i,\qquad \mathtt{pl}\leftarrow R\,\mathrm{diag}(e)\,R^\top
\tag{17.36}
$$

を作る (`fintrbu`: `u21 = 1-u²`、被積分関数 $4u\,u_{21}\sqrt{u_{21}^4(1-u_{21}^4)/[(1-u_{21}^4+a_1u_{21}^4)(1-u_{21}^4+a_2u_{21}^4)]}$)。$f_i$ は $\langle q_i^2/|q|^3\rangle$ に比例する量 ($\sum f_i\propto\langle1/|q|\rangle$) で、$e_i = \sum_jf_j-3f_i\propto\langle(q^2-3q_i^2)/|q|^3\rangle$ が (17.35) の主軸の対角成分に当たる。**確認** ([coll_06_ibs.out.txt](outputs/coll_06_ibs.out.txt)): 固有値 $(\lambda_1,\lambda_2,\lambda_3)$ = (1, 0.3, 0.1)、(1, 1, 0.2)、(4, 1, 0.05)、(1, 0.01, 0.001) の 4 組で、$\tau_{ii}\equiv(4\pi)^{3/2}\sqrt{\lambda_1\lambda_2\lambda_3}\,\langle(q^2-3q_i^2)/|q|^3\rangle$ (600 万サンプル) と $4\pi e_i$ が一致するかを調べた。比 $e_i/(\tau_{ii}/4\pi)$ は 12 個のうち 11 個が 0.996〜1.003 (統計誤差の範囲)、1 個が 1.027 ($e_2 = 2.15\times10^{-2}$ で相対的に小さい成分、$2\sigma$ の統計誤差)。$\sum e_i$ は $10^{-17}$ 以下 (トレースレス)。符号は、最大の固有値の方向が負 (冷える)、最小が正 (熱くなる) で、静止系で熱い横方向から冷たい縦方向へ運動量が移る (縦方向のエミッタンスの成長)。

**係数**: ビーム行列の増加 (静止系の運動量が $p_0$ 単位、長さ $\mathtt{al}$ の間、時間 $dt^* = \mathtt{al}/(\gamma\beta c) = \mathtt{al}/(p_0c)$) は、(17.35) に $n\to N/V^*$、運動量を $p_0$ 単位にして ($T\to T/p_0$、共分散 $/p_0^2$)

$$
\Delta\Sigma_{p_ip_j} = \frac{4\pi r_e^2N\ln\Lambda\,\mathtt{al}}{V^*p_0^4}\,T_{ij},\qquad T_{ij} = \Big\langle\frac{q^2\delta_{ij}-3q_iq_j}{|q|^3}\Big\rangle = \frac{\tau_{ij}}{(4\pi)^{3/2}\sqrt{\lambda_1\lambda_2\lambda_3}}
$$

$V^* = (4\pi)^{3/2}\sqrt{\det\Sigma^*_{xx}}$ ($=(4\pi)^{3/2}\mathtt{vol1}$) を入れて $\dfrac{r_e^2N\ln\Lambda\,\mathtt{al}}{(4\pi)^2\,\mathtt{vol1}\,\mathtt{pvol}\,p_0^4}\tau_{ij}$ ($\mathtt{pvol} = \sqrt{\lambda_1\lambda_2\lambda_3}$)。K64 は `ci = cintrb*al*log(2*bmax/bmin)/vol1/pvol/h0**4` (`cintrb = r_e²/(4π) * pbunch`、`temit.f:801`) に `pl` ($=\tau/4\pi$) を掛ける: $\dfrac{r_e^2N}{4\pi}\dfrac{\mathtt{al}\ln}{\mathtt{vol1\,pvol}\,h_0^4}\cdot\dfrac{\tau}{4\pi}$。**導出の式と一致し、違いは $p_0^4 = (\beta\gamma)^4$ が K64 では $h_0^4 = \gamma^4$ になっていること**。電子 ($\beta\approx1-1/(2\gamma^2)$、$\beta^4\approx1-2/\gamma^2$) では 3 GeV で $10^{-7}$ の差で、ガイドでは確認していない (K64 が $\beta\to1$ の近似にしているのか、導出の時間の換算の取り方が違うのか)。低エネルギー (陽子など $\beta<1$) では差が出る。この拡散の増加は、静止系 → 実験室系の座標変換 (`trans2` の逆) をして励起 $\Delta$ に足される (`beam(1:21) = bmi+beam(1:21)`、14 章の (14.2)) ので、IBS は $\Sigma = M\Sigma M^\top+\Delta(\Sigma)$ の反復 (`tintraconv`) になる。

### 9.4 IBS の限界

(i) 小角散乱のみ (大角の損失は Touschek: §8)。(ii) Coulomb 対数の取り方 ($b_{\max}$、$b_{\min}$、定数 2) は近似。(iii) 摩擦項は上の平均で導出 (運動量の分布がガウス分布で、3 次元の共分散で表せる場合)。(iv) 結合・分散のある場合の $P$ の取り方 (`beamsize` との関係) は導出していない (`tintrb` が行列で計算する部分のソースの読みだけ)。(v) 静止系の座標変換 (`trans1`、`trans2` のローレンツ変換) の詳細は導出していない。

## 10. CSR: 自由空間の定常ウェイク

ここでは、円軌道 (半径 $R$) の電子バンチが自由空間で出す、コヒーレントシンクロトロン放射 (CSR) の縦のウェイクを、標準のシンクロトロン放射のスペクトルから導く。真空ダクトの遮蔽・過渡的な効果は含まない (K64 の `Packages/CSR.n` はダクトを含むインピーダンスを数値で作る。§17)。

### 10.1 出発点: 単一電子のパワースペクトル

円軌道 (半径 $R$) の超相対論的な電子の、角周波数 $\omega$ あたりの放射パワー ($\omega>0$ だけ) を、放射積分 (Jackson『Classical Electrodynamics』の放射の章) から出す。**入力として使う標準の結果**は、加速する点電荷の放射場 (下の (S0)) と、Airy 関数・修正 Bessel 関数の定義と漸化式である。放射積分 (S1) と $\psi$ 積分 (S2) は、そこから下で導く。

**(S1) 放射積分** (電子が 1 回通過するとき、方向 $\hat n$ の立体角 $d\Omega$、$\omega>0$ のエネルギー):

$$
\frac{d^2I}{d\omega\,d\Omega} = \frac{e^2\omega^2}{16\pi^3\epsilon_0c}\left|\int_{-\infty}^\infty\hat n\times(\hat n\times\vec\beta)\,e^{i\omega(t-\hat n\cdot\vec r(t)/c)}\,dt\right|^2
$$

**(S1) の導き方**。出発点は、加速する点電荷が遠方 (距離 $R_d$、方向 $\hat n$) に作る電場のうち、距離に反比例する項 (放射場) である。**これは引用する** (Maxwell 方程式の遅延ポテンシャルの解から出る、Liénard-Wiechert の場の $1/R_d$ の項):

$$
\vec E(t) = \frac{e}{4\pi\epsilon_0c}\left[\frac{\hat n\times\bigl((\hat n-\vec\beta)\times\dot{\vec\beta}\bigr)}{(1-\hat n\cdot\vec\beta)^3\,R_d}\right]_{\rm ret}
\tag{S0}
$$

($[\ ]_{\rm ret}$ は、観測の時刻 $t$ に届く光が出た時刻 $t'$ での値。$t = t'+R_d(t')/c$。)

1. **単位立体角あたりのエネルギー**。放射のエネルギーの流れ (Poynting ベクトル) の大きさは $\epsilon_0c|\vec E|^2$ で、立体角 $d\Omega$ の面積は $R_d^2d\Omega$。観測者の時間で積分して $\dfrac{dW}{d\Omega} = \epsilon_0c\displaystyle\int|R_d\vec E(t)|^2dt$。
2. **周波数に分ける (Parseval の等式)**。$\tilde{\vec E}(\omega)\equiv\int R_d\vec E(t)\,e^{i\omega t}dt$ とすると $\int|R_d\vec E|^2dt = \dfrac1{2\pi}\displaystyle\int_{-\infty}^\infty|\tilde{\vec E}|^2d\omega = \dfrac1\pi\int_0^\infty|\tilde{\vec E}|^2d\omega$ ($\vec E$ は実数なので $|\tilde{\vec E}(-\omega)| = |\tilde{\vec E}(\omega)|$ で、$\omega>0$ の 2 倍)。したがって $\dfrac{d^2I}{d\omega\,d\Omega} = \dfrac{\epsilon_0c}{\pi}\,|\tilde{\vec E}(\omega)|^2$。
3. **積分変数を粒子の時刻 $t'$ にする**。遠方では $R_d(t')\simeq R_0-\hat n\cdot\vec r(t')$ ($R_0$ は原点からの距離) なので $t = t'+R_0/c-\hat n\cdot\vec r(t')/c$、$dt = (1-\hat n\cdot\vec\beta)\,dt'$。(S0) の分母の 3 乗が 2 乗になる:
   $$\tilde{\vec E}(\omega) = \frac{e}{4\pi\epsilon_0c}\,e^{i\omega R_0/c}\int\frac{\hat n\times\bigl((\hat n-\vec\beta)\times\dot{\vec\beta}\bigr)}{(1-\hat n\cdot\vec\beta)^2}\,e^{i\omega(t'-\hat n\cdot\vec r/c)}\,dt'$$
4. **被積分関数は時間微分の形をしている**。恒等式
   $$\frac{\hat n\times\bigl((\hat n-\vec\beta)\times\dot{\vec\beta}\bigr)}{(1-\hat n\cdot\vec\beta)^2} = \frac{d}{dt'}\left[\frac{\hat n\times(\hat n\times\vec\beta)}{1-\hat n\cdot\vec\beta}\right]$$
   が成り立つ。確かめ方: $\vec a\times(\vec b\times\vec c) = \vec b(\vec a\cdot\vec c)-\vec c(\vec a\cdot\vec b)$ を使うと、左辺の分子は $(\hat n-\vec\beta)(\hat n\cdot\dot{\vec\beta})-\dot{\vec\beta}(1-\hat n\cdot\vec\beta)$。右辺は、商の微分で分子が $\bigl[\hat n(\hat n\cdot\dot{\vec\beta})-\dot{\vec\beta}\bigr](1-\hat n\cdot\vec\beta)+\bigl[\hat n(\hat n\cdot\vec\beta)-\vec\beta\bigr](\hat n\cdot\dot{\vec\beta})$ で、展開すると $\hat n(\hat n\cdot\dot{\vec\beta})(\hat n\cdot\vec\beta)$ の 2 項が打ち消し合い、同じ式になる (数値で確認: [coll_10_sr_spectrum_steps.out.txt](outputs/coll_10_sr_spectrum_steps.out.txt) (a))。
5. **部分積分**。端の項は、遠い過去と未来で放射が無いとして落とす。指数関数の微分は $\dfrac{d}{dt'}e^{i\omega(t'-\hat n\cdot\vec r/c)} = i\omega(1-\hat n\cdot\vec\beta)\,e^{i\omega(\ldots)}$ で、分母の $(1-\hat n\cdot\vec\beta)$ とちょうど消える:
   $$\tilde{\vec E}(\omega) = -i\omega\,\frac{e}{4\pi\epsilon_0c}\,e^{i\omega R_0/c}\int\hat n\times(\hat n\times\vec\beta)\,e^{i\omega(t'-\hat n\cdot\vec r/c)}\,dt'$$
6. 手順 2 に入れる。$\dfrac{\epsilon_0c}{\pi}\cdot\dfrac{\omega^2e^2}{16\pi^2\epsilon_0^2c^2} = \dfrac{e^2\omega^2}{16\pi^3\epsilon_0c}$ で、(S1) になる ($t'$ を $t$ と書き直した)。

**段 1: 円軌道と小角近似**。軌道面内の方向 (方位角 $\varphi$) を $\varphi = 0$ に取って、観測方向は軌道面から角度 $\psi$ ($\ll1$)。電子の軌道 $\vec r(t) = R(\sin(ct/R),\,\ldots)$ で、$t = 0$ に観測方向と速度が平行になる。$\hat n\times(\hat n\times\vec\beta)$ は、面内成分 $-\beta\sin(ct/R)\,\hat\epsilon_\parallel$ と面外成分 $\beta\sin\psi\cos(ct/R)\,\hat\epsilon_\perp$ で、位相は $\omega\bigl[t-(R/c)\cos\psi\sin(ct/R)\bigr]$。$ct/R\ll1$、$\psi\ll1$、$\beta\simeq1-1/2\gamma^2$ (この近似が効く時間は $t\sim R/(\gamma c)$) で展開する: $\sin(ct/R)\simeq ct/R-(ct/R)^3/6$、$\cos\psi\simeq1-\psi^2/2$ を入れると、位相の括弧は $t-\beta t(1-\psi^2/2)+\beta c^2t^3/(6R^2) = t(1-\beta)+\tfrac12\beta\psi^2t+c^2t^3/(6R^2)$ ($\beta\simeq1$ を $\psi^2$ と $t^3$ の項に使い、$1-\beta\simeq1/2\gamma^2$) で

$$
\omega\left(t-\beta\frac{R}{c}\cos\psi\sin\frac{ct}R\right)\simeq\frac\omega2\left[\left(\frac1{\gamma^2}+\psi^2\right)t+\frac{c^2t^3}{3R^2}\right],\qquad
\text{振幅: }\ -\frac{ct}{R}\,\hat\epsilon_\parallel+\psi\,\hat\epsilon_\perp
$$

**段 2: 無次元化**。$g\equiv\gamma^{-2}+\psi^2$、$x\equiv ct/(R\sqrt g)$ ($t = R\sqrt g\,x/c$、$dt = R\sqrt g\,dx/c$)、$\xi\equiv\dfrac{\omega R}{3c}g^{3/2}$ とおくと、位相 $=\dfrac\omega2\Bigl[g\cdot\dfrac{R\sqrt g}c x+\dfrac{c^2}{3R^2}\dfrac{R^3g^{3/2}}{c^3}x^3\Bigr] = \dfrac{\omega Rg^{3/2}}{2c}\Bigl(x+\dfrac{x^3}3\Bigr) = \dfrac32\xi\Bigl(x+\dfrac{x^3}3\Bigr)$、振幅は $-\sqrt g\,x\,\hat\epsilon_\parallel+\psi\,\hat\epsilon_\perp$。2 つの積分は

$$
\int_{-\infty}^\infty\cos\!\left[\tfrac32\xi\bigl(x+\tfrac{x^3}3\bigr)\right]dx = \frac2{\sqrt3}K_{1/3}(\xi),\qquad
\int_{-\infty}^\infty x\sin\!\left[\tfrac32\xi\bigl(x+\tfrac{x^3}3\bigr)\right]dx = \frac2{\sqrt3}K_{2/3}(\xi)
$$

(証明: $t' = (3\xi/2)^{1/3}x$ とおくと $\frac32\xi(x+x^3/3) = t'^3/3+z\,t'$、$z = (3\xi/2)^{2/3}$。Airy 関数の定義 $\int_{-\infty}^\infty\cos(t'^3/3+zt')dt' = 2\pi\,{\rm Ai}(z)$ と、その $z$ 微分 $\int t'\sin(t'^3/3+zt')dt' = -2\pi\,{\rm Ai}'(z)$ に、${\rm Ai}(z) = \frac1\pi\sqrt{z/3}\,K_{1/3}(\xi)$、${\rm Ai}'(z) = -\frac{z}{\pi\sqrt3}K_{2/3}(\xi)$ ($\xi = \frac23z^{3/2}$) を入れる。$\cos$ の積分に $(3\xi/2)^{-1/3}$、$x\sin$ の積分に $(3\xi/2)^{-2/3}$ が掛かり、$z^{1/2} = (3\xi/2)^{1/3}$、$z = (3\xi/2)^{2/3}$ で相殺する。数値: $\xi = 0.7$ で Airy 関数経由 $0.8042836359$、$(2/\sqrt3)K_{1/3} = 0.8042836359$。$x\sin$ は $0.9408316844$ と $0.9408316844$: [coll_08_derivation_steps.out.txt](outputs/coll_08_derivation_steps.out.txt) (e)。)

**段 3: 角度分布**。$\hat\epsilon_\parallel$ 成分は $x$ が奇関数なので $i\sin$ の部分だけ、$\hat\epsilon_\perp$ 成分は $\cos$ の部分だけが残る (残りは奇関数の積分で 0)。積分の大きさの 2 乗は $\dfrac{4R^2}{3c^2}g^2\left[K_{2/3}^2(\xi)+\dfrac{\psi^2}gK_{1/3}^2(\xi)\right]$ ($|{-\sqrt g\cdot R\sqrt g/c}\cdot\frac2{\sqrt3}K_{2/3}|^2 = \frac{4R^2g^2}{3c^2}K_{2/3}^2$、面外は $|\psi R\sqrt g/c\cdot\frac2{\sqrt3}K_{1/3}|^2 = \frac{4R^2g\psi^2}{3c^2}K_{1/3}^2$)。(S1) に入れて

$$
\frac{d^2I}{d\omega\,d\Omega} = \frac{e^2}{12\pi^3\epsilon_0c}\left(\frac{\omega R}c\right)^2g^2\left[K_{2/3}^2(\xi)+\frac{\psi^2}{g}K_{1/3}^2(\xi)\right]
$$

**段 4: 周回あたりのパワー**。軌道面内の各方位 $\varphi$ に、電子は 1 周に 1 回だけ向くので、1 周のエネルギーは $2\pi\int d\psi\,\frac{d^2I}{d\omega d\Omega}$ ($d\Omega = d\varphi\,d\psi$)。周期 $2\pi R/c$ で割って

$$
P_\omega = \frac cR\int_{-\infty}^\infty d\psi\,\frac{d^2I}{d\omega\,d\Omega}
$$

**段 5: $\psi$ の積分 (S2)**。段 3 の括弧の中を $\psi$ で積分する。Airy 関数で書くと引数が $\psi^2$ の 1 次式になり、積分できる。使うのは、Airy 関数の定義 ${\rm Ai}(z) = \frac1{2\pi}\int_{-\infty}^\infty e^{i(t^3/3+zt)}dt$ (実部をとると段 2 の証明の $\frac1\pi\int_0^\infty\cos(t^3/3+zt)dt$)、Airy の方程式 ${\rm Ai}'' = z\,{\rm Ai}$、Fresnel 積分 $\int_{-\infty}^\infty e^{i\alpha x^2}dx = \sqrt{\pi/|\alpha|}\;e^{\pm i\pi/4}$ (符号は $\alpha$ の符号)、修正 Bessel 関数の漸化式 $K_{\nu-1}+K_{\nu+1} = -2K_\nu'$ である。

*5-1. Airy 関数に書き直す。* 段 2 の証明の $z = (3\xi/2)^{2/3}$ を使う。$\xi = \dfrac{\omega R}{3c}g^{3/2}$ なので $z = a\,g = a(\gamma^{-2}+\psi^2)$、$a\equiv\left(\dfrac{\omega R}{2c}\right)^{2/3}$ ($\psi^2$ の 1 次式)。$K_{1/3}(\xi) = \pi\sqrt{3/z}\,{\rm Ai}(z)$、$K_{2/3}(\xi) = -\pi(\sqrt3/z)\,{\rm Ai}'(z)$ (段 2 の証明の関係を逆に解いたもの) を入れると、$g^2K_{2/3}^2 = \dfrac{3\pi^2g^2}{z^2}{\rm Ai}'^2 = \dfrac{3\pi^2}{a^2}{\rm Ai}'(z)^2$、$g\,\psi^2K_{1/3}^2 = \dfrac{3\pi^2g\psi^2}{z}{\rm Ai}^2 = \dfrac{3\pi^2}{a}\psi^2{\rm Ai}(z)^2$。$u = \sqrt a\,\psi$ とおくと

$$
\int_{-\infty}^\infty d\psi\,g^2\left[K_{2/3}^2+\frac{\psi^2}gK_{1/3}^2\right] = \frac{3\pi^2}{a^{5/2}}\,S(z_0),\qquad S(x)\equiv\int_{-\infty}^\infty\left[{\rm Ai}'(x+u^2)^2+u^2{\rm Ai}(x+u^2)^2\right]du,\quad z_0 = \frac a{\gamma^2}
$$

*5-2. ${\rm Ai}'^2$ を ${\rm Ai}^2$ の微分で書く。* $f(z) = {\rm Ai}(z)^2$ とすると $f' = 2{\rm Ai}\,{\rm Ai}'$、$f'' = 2{\rm Ai}'^2+2{\rm Ai}\,{\rm Ai}'' = 2{\rm Ai}'^2+2z\,{\rm Ai}^2$ (Airy の方程式)。よって ${\rm Ai}'^2 = \tfrac12f''-zf$。$\Phi(x)\equiv\int_{-\infty}^\infty{\rm Ai}(x+u^2)^2du$ とおくと $\int{\rm Ai}'(x+u^2)^2du = \tfrac12\Phi''(x)-x\Phi(x)-\int u^2{\rm Ai}(x+u^2)^2du$。最後の項は $S$ の第 2 項と打ち消し合って

$$
S(x) = \tfrac12\Phi''(x)-x\,\Phi(x)
$$

*5-3. $\Phi(x)$ を求める。* まず ${\rm Ai}^2$ を 1 重の積分にする。定義を 2 つ掛けて ${\rm Ai}(z)^2 = \dfrac1{4\pi^2}\iint e^{i[(t_1^3+t_2^3)/3+z(t_1+t_2)]}dt_1dt_2$。$s = t_1+t_2$、$d = t_1-t_2$ ($dt_1dt_2 = \tfrac12ds\,dd$) とおくと $t_1^3+t_2^3 = \dfrac{s^3}4+\dfrac{3sd^2}4$ ($t_{1,2} = (s\pm d)/2$ を 3 乗して足す) なので、$d$ の積分は Fresnel 積分 ($\alpha = s/4$): $\int e^{isd^2/4}dd = \sqrt{4\pi/|s|}\,e^{\pm i\pi/4}$。したがって

$$
{\rm Ai}(z)^2 = \frac1{8\pi^2}\int ds\,e^{i(s^3/12+zs)}\sqrt{\frac{4\pi}{|s|}}\,e^{\pm i\pi/4} = \frac1{4\pi^{3/2}}\int_{-\infty}^\infty\frac{ds}{\sqrt{|s|}}\,e^{i(s^3/12+zs\pm\pi/4)}
$$

($\pm$ は $s$ の符号。) $z = x+u^2$ を入れて $u$ で積分する。$u$ の積分はもう一度 Fresnel 積分 ($\alpha = s$): $\int e^{isu^2}du = \sqrt{\pi/|s|}\,e^{\pm i\pi/4}$。2 つの位相が合わさって $e^{\pm i\pi/2} = \pm i$、$1/\sqrt{|s|}$ が 2 つで $1/|s|$、$\pm i/|s| = i/s$ なので

$$
\Phi(x) = \frac1{4\pi}\int_{-\infty}^\infty\frac is\,e^{i(s^3/12+xs)}ds = -\frac1{2\pi}\int_0^\infty\frac{\sin(s^3/12+xs)}{s}ds
$$

($e^{i\varphi} = \cos\varphi+i\sin\varphi$、$\varphi = s^3/12+xs$ は $s$ の奇関数。$(i/s)\cos\varphi$ は奇関数で積分は 0、$(i/s)\,i\sin\varphi = -\sin\varphi/s$ は偶関数で $s>0$ の 2 倍。) $x$ で微分すると $1/s$ が消える: $\Phi'(x) = -\dfrac1{2\pi}\displaystyle\int_0^\infty\cos(s^3/12+xs)\,ds$。$s = 2^{2/3}t$ とおくと $s^3/12 = t^3/3$ で、$\int_0^\infty\cos(t^3/3+zt)dt = \pi{\rm Ai}(z)$ から $\Phi'(x) = -2^{-1/3}{\rm Ai}(2^{2/3}x)$。$x\to\infty$ で $\Phi\to0$ なので、$w\equiv2^{2/3}x$ として

$$
\Phi(x) = 2^{-1/3}\int_x^\infty{\rm Ai}(2^{2/3}x')\,dx' = \frac12\int_w^\infty{\rm Ai}(v)\,dv
$$

(振動する積分は、収束因子を掛けて計算した極限の意味。数値で確認: ${\rm Ai}^2$ の 1 重の積分の表示は同 (g)、$\Phi$ の式は $x = 0,\ 0.4,\ 1.7,\ -0.8$ で 14 桁一致: 同 (c)。$x = 0$ は $\tfrac12\int_0^\infty{\rm Ai} = \tfrac16$。)

*5-4. $S$ を求める。* $\Phi'' = -2^{-1/3}\cdot2^{2/3}{\rm Ai}'(w) = -2^{1/3}{\rm Ai}'(w)$。5-2 に入れ、$x = 2^{-2/3}w$ を使うと

$$
S(x) = -2^{-2/3}{\rm Ai}'(w)-\frac x2\int_w^\infty{\rm Ai}\,dv = -2^{-2/3}\left[{\rm Ai}'(w)+\frac w2\int_w^\infty{\rm Ai}(v)\,dv\right]
$$

(数値で確認: 同 (d)。)

*5-5. $K_{5/3}$ の積分と結ぶ。* 漸化式 $K_{\nu-1}+K_{\nu+1} = -2K_\nu'$ を $\nu = 2/3$ で使うと ($K_{-1/3} = K_{1/3}$) $K_{5/3} = -2K_{2/3}'-K_{1/3}$。$y$ から $\infty$ まで積分して $\int_y^\infty K_{5/3}(t)dt = 2K_{2/3}(y)-\int_y^\infty K_{1/3}(t)dt$。$y = \tfrac23w^{3/2}$ として Airy 関数に直す: $K_{2/3}(y) = -\pi\sqrt3\,{\rm Ai}'(w)/w$、$\int_y^\infty K_{1/3}(t)dt = \pi\sqrt3\int_w^\infty{\rm Ai}(v)dv$ ($t = \tfrac23v^{3/2}$、$dt = \sqrt v\,dv$、$K_{1/3}(t) = \pi\sqrt{3/v}\,{\rm Ai}(v)$)。したがって

$$
F(y) = y\int_y^\infty K_{5/3}(t)\,dt = -\frac{2\pi\sqrt3\,y}{w}\left[{\rm Ai}'(w)+\frac w2\int_w^\infty{\rm Ai}(v)\,dv\right]
$$

括弧の中は 5-4 と同じなので $S = \dfrac{2^{-2/3}\,w}{2\pi\sqrt3\,y}F(y)$ (数値で確認: $F$ の 3 つの形が $y = 0.05$〜$3$ で 13 桁一致: 同 (e))。

*5-6. 変数を戻す。* $y\equiv\dfrac{2\omega R}{3c\gamma^3}$ とおく (これが $\omega/\omega_c$、$\omega_c = \dfrac{3\gamma^3c}{2R}$ の定義になる)。$\dfrac{\omega R}{2c} = \dfrac34y\gamma^3$ から $a = (3y/4)^{2/3}\gamma^2$、$z_0 = a/\gamma^2 = (3y/4)^{2/3}$、$w = 2^{2/3}z_0 = (3y/2)^{2/3}$ で、たしかに $\tfrac23w^{3/2} = y$。5-1 と 5-5 から

$$
\int d\psi\,g^2\left[K_{2/3}^2+\frac{\psi^2}gK_{1/3}^2\right] = \frac{3\pi^2}{a^{5/2}}\cdot\frac{2^{-2/3}w}{2\pi\sqrt3\,y}F = \frac{\sqrt3\pi}{2}\cdot\frac{(3y/4)^{2/3}}{(3y/4)^{5/3}\gamma^5\,y}F = \frac{2\pi}{\sqrt3}\,\frac{F(y)}{\gamma^5y^2}
$$

($2^{-2/3}w = (3y/4)^{2/3}$、$(3y/4)^{2/3-5/3} = 4/(3y)$。数値で確認: 同 (f)、$\gamma = 50$ で比 1 (12 桁)。)

*5-7. 段 4 に入れる。* $(\omega R/c)^2 = \tfrac94y^2\gamma^6$ なので

$$
P_\omega = \frac cR\cdot\frac{e^2}{12\pi^3\epsilon_0c}\cdot\frac94y^2\gamma^6\cdot\frac{2\pi}{\sqrt3}\frac{F(y)}{\gamma^5y^2} = \frac{e^2\gamma}{\epsilon_0R}\cdot\frac{18\pi}{48\sqrt3\,\pi^3}F(y) = \frac{\sqrt3\,e^2\gamma}{8\pi^2\epsilon_0R}F(y)
$$

($18/(48\sqrt3) = 3/(8\sqrt3) = \sqrt3/8$。) この結果が次の (17.37) である。スペクトルの形 $F$ と、周波数の尺度 $\omega_c\propto\gamma^3$ は、この積分から出てくる。

**確認**: 段 3 の式を $\psi$ で数値積分し ($\gamma = 50$、$R = c = 1$)、(17.37) の右辺と比べると、$y = \omega/\omega_c = 0.05,\ 0.3,\ 1,\ 3$ で比が $1.00000000$ (8 桁): [coll_08_derivation_steps.out.txt](outputs/coll_08_derivation_steps.out.txt) (e)。段 5 の結果 ((S2)) は、導出の各段 ([coll_10_sr_spectrum_steps.out.txt](outputs/coll_10_sr_spectrum_steps.out.txt) (c)〜(g)) と、この直接の数値積分の両方で確かめてある。

$$
P_\omega = \frac{\sqrt3\,e^2\gamma}{8\pi^2\epsilon_0R}\,F\!\left(\frac\omega{\omega_c}\right),\quad F(y) = y\int_y^\infty K_{5/3}(t)\,dt,\quad \omega_c = \frac{3\gamma^3c}{2R}
\tag{17.37}
$$

(**規格化の確認** ([coll_04_csr_haissinski.out.txt](outputs/coll_04_csr_haissinski.out.txt) (a)(b)): $\int_0^\infty F\,dy = \frac12\int_0^\infty t^2K_{5/3}(t)\,dt = \frac{8\pi}{9\sqrt3} = 1.612266\ldots$ (数値積分で 12 桁一致)。全パワー $\int P_\omega d\omega = \frac{\sqrt3e^2\gamma}{8\pi^2\epsilon_0R}\omega_c\frac{8\pi}{9\sqrt3} = \frac{e^2c\gamma^4}{6\pi\epsilon_0R^2}$ ($\omega_c$ を入れた)。これは標準の全放射パワーで、比は 1.0 (数値)。) $\omega\ll\omega_c$ ($y\ll1$) の低周波では、小さい $t$ で $K_{5/3}(t)\simeq\frac12\Gamma(\tfrac53)2^{5/3}t^{-5/3}$ なので $\int_y^\infty K_{5/3}\simeq\frac12\Gamma(\tfrac53)2^{5/3}\cdot\frac32y^{-2/3}$、したがって

$$
F(y)\simeq\frac34\Gamma(\tfrac53)\,2^{5/3}\,y^{1/3} = \frac{4\pi}{\sqrt3\,\Gamma(1/3)}\left(\frac y2\right)^{1/3}
\tag{17.38}
$$

(2 つ目の等号は $\Gamma(5/3) = \tfrac23\Gamma(2/3)$、$\Gamma(1/3)\Gamma(2/3) = 2\pi/\sqrt3$ による。数値: 係数が両辺で $2.1495\ldots$ で一致、$y = 10^{-2}, 10^{-3}, 10^{-4}$ で $F(y)$ は漸近式の $0.961$、$0.992$、$0.998$ 倍。) (17.37) に代入すると、$\omega_c$ と $\gamma$ が消えて

$$
P_\omega\simeq\frac{e^2}{2\pi\epsilon_0\,\Gamma(1/3)\,3^{1/3}}\,\frac{k^{1/3}}{R^{2/3}},\qquad k = \omega/c
\tag{17.39}
$$

($y/2 = Rk/(3\gamma^3)$、$\sqrt3\gamma/(8\pi^2\epsilon_0R)\cdot4\pi/(\sqrt3\Gamma(1/3))\cdot(Rk/3\gamma^3)^{1/3} = \dfrac{\gamma}{2\pi\epsilon_0\Gamma(1/3)R}\dfrac{(Rk)^{1/3}}{3^{1/3}\gamma}$)。低周波のパワーは $\gamma$ によらない。

### 10.2 コヒーレントな放射とインピーダンス

剛体のバンチ ($N$ 個、規格化した線密度 $\lambda(z)$、$\int\lambda = 1$、$\tilde\lambda(k) = \int\lambda e^{ikz}dz$) を考える。粒子 $j$ の位置 $z_j$ からの放射の位相は $e^{ikz_j}$ で、全体の放射は $|\sum_je^{ikz_j}|^2$ に比例する。平均して $N+N(N-1)|\tilde\lambda|^2$。第 2 項がコヒーレントな放射で、パワーは

$$
P_{\rm coh} = N^2\int_0^\infty d\omega\,|\tilde\lambda(\omega/c)|^2P_\omega = N^2c\int_0^\infty dk\,|\tilde\lambda(k)|^2P_{ck}
\tag{17.40}
$$

**ウェイクの定義**: (17.16) と同じ約束で、粒子 1 個あたりの、長さあたりのエネルギー変化 (縦のウェイク関数 $w(s)$ [V/C/m]、源が試験粒子の前方 $s>0$): $dE/ds\,(z) = -Ne^2\int\lambda(z')\,w(z'-z)\,dz'$。全粒子で平均 (自己相関) すると、$\int dz\,\lambda(z)\lambda(z+s) = \int\frac{dk}{2\pi}|\tilde\lambda|^2e^{-iks}$ から

$$
\Big\langle\frac{dE}{ds}\Big\rangle = -Ne^2\int ds\,w(s)\int\frac{dk}{2\pi}|\tilde\lambda(k)|^2e^{-iks} = -Ne^2\int_0^\infty\frac{dk}\pi|\tilde\lambda(k)|^2\,\mathrm{Re}\,\hat w(k),\quad\hat w(k) = \int_0^\infty w(s)e^{iks}ds
\tag{17.41}
$$

(実数の $w$ では $\mathrm{Re}\,\hat w$ は $k$ について偶関数。)

**(17.41) の途中の計算**。

1. **平均の形**。$\langle dE/ds\rangle = \int\lambda(z)\,\dfrac{dE}{ds}(z)\,dz = -Ne^2\iint\lambda(z)\lambda(z')\,w(z'-z)\,dz\,dz'$。$z' = z + s$ とおいて $s$ の積分を外に出すと $-Ne^2\int ds\,w(s)\int dz\,\lambda(z)\lambda(z+s)$。
2. **自己相関のフーリエ表示**。$\tilde\lambda(k) = \int\lambda e^{ikz}dz$ の逆変換は $\lambda(z) = \int\dfrac{dk}{2\pi}\tilde\lambda(k)e^{-ikz}$。これを $\lambda(z+s)$ に入れると
   $$\int dz\,\lambda(z)\lambda(z+s) = \int\frac{dk}{2\pi}\tilde\lambda(k)\,e^{-iks}\int dz\,\lambda(z)e^{-ikz} = \int\frac{dk}{2\pi}\tilde\lambda(k)\,\tilde\lambda(-k)\,e^{-iks} = \int\frac{dk}{2\pi}|\tilde\lambda(k)|^2e^{-iks}.$$
   ($\lambda$ は実数なので $\tilde\lambda(-k) = \overline{\tilde\lambda(k)}$、したがって $\tilde\lambda(k)\tilde\lambda(-k) = |\tilde\lambda(k)|^2$。)
3. **$s$ の積分**。$\int_0^\infty w(s)e^{-iks}ds = \hat w(-k) = \overline{\hat w(k)}$ ($w$ は実数)。したがって $\langle dE/ds\rangle = -Ne^2\int_{-\infty}^\infty\dfrac{dk}{2\pi}|\tilde\lambda(k)|^2\,\overline{\hat w(k)}$。
4. **$k > 0$ にまとめる**。$|\tilde\lambda|^2$ と $\mathrm{Re}\,\hat w$ は $k$ の偶関数、$\mathrm{Im}\,\hat w$ は奇関数なので、$-\infty$ から $\infty$ の積分で虚部は消え、実部は $k > 0$ の 2 倍になる: $\int_{-\infty}^\infty\dfrac{dk}{2\pi}\to\int_0^\infty\dfrac{dk}{\pi}$。これが (17.41) の右辺。

**(17.42) の作り方**。バンチ全体が失うエネルギーの時間あたりは $Nc|\langle dE/ds\rangle|$ ($N$ 個の粒子が、それぞれ時間あたり $c$ だけ進む) で、これが放射のパワー (17.40) に等しい。2 つを並べると

$$
N\,c\cdot Ne^2\int_0^\infty\frac{dk}{\pi}|\tilde\lambda(k)|^2\,\mathrm{Re}\,\hat w(k) = N^2c\int_0^\infty dk\,|\tilde\lambda(k)|^2P_{ck}
$$

両辺の $N^2c$ を約分すると $\int_0^\infty dk\,|\tilde\lambda|^2\left[\dfrac{e^2}{\pi}\mathrm{Re}\,\hat w - P_{ck}\right] = 0$。これが任意の $\lambda$ について成り立つので、括弧の中が 0 で

$$
\mathrm{Re}\,\hat w(k) = \frac{\pi}{e^2}P_{ck}\ \Longrightarrow\ \mathrm{Re}\,\hat w(k) = \frac{k^{1/3}}{2\epsilon_0\Gamma(1/3)3^{1/3}R^{2/3}}\quad(\text{(17.39) を入れた})
\tag{17.42}
$$

### 10.3 因果律と時間領域のウェイク

$w(s)$ は因果的 ($s<0$ で 0)。したがって $\hat w(k)$ は $k$ の上半面で解析的。自由空間・定常の問題では長さの尺度が $R$ だけなので、べき関数 $\hat w\propto k^{1/3}$ (17.42)。上半面で解析的なべき関数は $\hat w(k) = A(-ik)^{1/3}$ ($-ik$ の実部は上半面で正で、主値の枝)。実の $k>0$ で $(-i)^{1/3} = e^{-i\pi/6}$ なので $\mathrm{Re}\,\hat w = A\cos(\pi/6)k^{1/3} = \frac{\sqrt3}2Ak^{1/3}$。(17.42) と比べて

$$
A = \frac{1}{\sqrt3\,\epsilon_0\,\Gamma(1/3)\,3^{1/3}R^{2/3}}
\tag{17.43}
$$

(虚部は $\mathrm{Im}\,\hat w = -\frac12Ak^{1/3}$ と決まる。) **時間領域への逆変換 (Γ 関数の解析接続)**。$\hat w(k) = \int_0^\infty w(s)e^{iks}ds = A(-ik)^{1/3}$ になる因果的な $w(s)$ を求める。

(i) **基本公式**: $\mathrm{Re}\,p>0$、$\mu>0$ で $\displaystyle\int_0^\infty s^{\mu-1}e^{-ps}ds = \Gamma(\mu)\,p^{-\mu}$ ($u = ps$ とおいた Γ 関数の定義。$p = \varepsilon-ik$ とし、$\varepsilon\to+0$ で $k$ が実軸の極限)。$p^{-\mu}$ の形のものは、$s^{\mu-1}/\Gamma(\mu)$ の変換になる。

(ii) **$\mu = -1/3$ への解析接続**: 求めたいのは $p^{1/3}$ なので $\mu = -1/3$。しかし $\mu\le0$ では $\int_0^\infty s^{\mu-1}ds$ が $s = 0$ で発散して (i) の積分は存在しない。$\mu$ について解析接続する: $-1<\mu<0$ では、発散する定数項を引いた

$$
\int_0^\infty s^{\mu-1}\bigl(e^{-ps}-1\bigr)ds = \Gamma(\mu)\,p^{-\mu}\qquad(-1<\mu<0)
$$

が成り立つ (左辺は $s\to0$ で $s^{\mu}$、$s\to\infty$ で $s^{\mu-1}$ で収束。部分積分 $\int s^{\mu-1}(e^{-ps}-1)ds = [\frac{s^\mu}\mu(e^{-ps}-1)]+\frac p\mu\int s^\mu e^{-ps}ds$ の境界項は 0、残りは $\frac p\mu\Gamma(\mu+1)p^{-\mu-1} = \Gamma(\mu)p^{-\mu}$)。$\mu = -1/3$ で $\Gamma(-\tfrac13) = -3\Gamma(\tfrac23)$ ($\Gamma(z+1) = z\Gamma(z)$ から $\Gamma(\tfrac23) = -\tfrac13\Gamma(-\tfrac13)$) なので、$p = -ik$ を入れて

$$
(-ik)^{1/3} = \frac1{\Gamma(-1/3)}\int_0^\infty s^{-4/3}\bigl(e^{iks}-1\bigr)ds = -\frac{1}{3\Gamma(2/3)}\int_0^\infty s^{-4/3}\bigl(e^{iks}-1\bigr)ds
$$

(数値: $p = 0.5$ で $\int s^{-4/3}(e^{-ps}-1)ds = -3.2242923617$、$\Gamma(-1/3)p^{1/3} = -3.2242923623$。複素数 $p = 0.3-1.2i$ でも 10 桁一致: [coll_08_derivation_steps.out.txt](outputs/coll_08_derivation_steps.out.txt) (f)。)

(iii) **$w(s)$ の読み取り**: 「$-1$」の項は $k$ によらない定数 (一定値 $\int_0^\infty s^{-4/3}ds$ の発散部分) で、$\hat w(k)$ の $k = 0$ の値を引く操作に当たる。つまり $w(s)$ は、$s>0$ で $-\dfrac{A}{3\Gamma(2/3)}s^{-4/3}$、$s = 0$ の発散は**有限部分** (Hadamard の有限部分: 試験関数 $f$ に対して $\int_0^\infty w(s)f(s)ds\equiv-\dfrac{A}{3\Gamma(2/3)}\int_0^\infty s^{-4/3}[f(s)-f(0)]ds$) で定義する。$f = e^{iks}$ の場合が上の式で、$A(-ik)^{1/3}$ になる。

$$
w(s) = -\frac{A}{3\Gamma(2/3)}\,s^{-4/3}\ (s>0)\ \text{(有限部分)}\ =\ \frac{A}{\Gamma(2/3)}\frac{d}{ds}\left[s^{-1/3}\theta(s)\right]\ \text{(超関数としての微分)}
\tag{17.44}
$$

(右辺は超関数の微分: $\theta(s)s^{-1/3}$ は局所可積分で、その微分は試験関数 $f$ に対して $\langle(\theta s^{-1/3})',f\rangle = -\int_0^\infty s^{-1/3}f'(s)ds$ と定義される。これが下の部分積分の式の右辺に一致するので、2 つの書き方は同じ $w$ である。)

**部分積分の式 (有限部分が微分の形になること)**: $\int_0^\infty s^{-4/3}[f(s)-f(0)]ds$ を、$s^{-4/3} = \frac{d}{ds}(-3s^{-1/3})$ で部分積分する。境界項 $[-3s^{-1/3}(f(s)-f(0))]_0^\infty$ は、$s\to0$ で $f(s)-f(0)\sim f'(0)s$ から $s^{2/3}\to0$、$s\to\infty$ で $f\to0$ (有限の $f(0)$ に $s^{-1/3}\to0$) で 0。よって

$$
\int_0^\infty s^{-4/3}[f(s)-f(0)]ds = 3\int_0^\infty s^{-1/3}f'(s)\,ds,\qquad\Longrightarrow\qquad \int_0^\infty w(s)f(s)ds = -\frac{A}{\Gamma(2/3)}\int_0^\infty s^{-1/3}f'(s)\,ds
$$

(数値: $f(s) = \lambda(z+s)$、$\lambda$ は $\sigma = 1$ のガウス分布で、$z = 2,\ -2,\ 0$ で左辺の有限部分の積分が $0.0695791154,\ -0.0957296018,\ 0.2962742577$、右辺が $0.0695791154,\ -0.0957296018,\ 0.2962742578$ と 10 桁一致。同じ出力 (f)。)

**$f = e^{iks}$ での確認**: 右辺は $-\dfrac{A}{\Gamma(2/3)}\,ik\displaystyle\int_0^\infty s^{-1/3}e^{iks}ds = -\dfrac{A}{\Gamma(2/3)}\,ik\,\Gamma(\tfrac23)(-ik)^{-2/3} = A\,(-ik)(-ik)^{-2/3} = A(-ik)^{1/3}$ ((i) で $\mu = 2/3$)。$-ik$ を掛けることが $s$ での微分に当たる、という見方と同じで、$w(0)$ に当たる発散する境界項は有限部分の定義で落ちる。

試験粒子が受けるエネルギー変化は、$\int\lambda(z')\,w(z'-z)\,dz'$ を部分積分して微分を $\lambda$ に移す ($s = z'-z$、$\frac{d}{ds}$ は $z'$ について):

$$
\frac{dE}{ds}(z) = +\frac{Ne^2A}{\Gamma(2/3)}\int_0^\infty\lambda_z(z+s)\,s^{-1/3}ds = \frac{2Ne^2}{4\pi\epsilon_0\,3^{1/3}R^{2/3}}\int_0^\infty\lambda_z(z+s)\,s^{-1/3}ds
\tag{17.45}
$$

(係数: $\dfrac{e^2A}{\Gamma(2/3)} = \dfrac{e^2}{\sqrt3\epsilon_0\Gamma(1/3)\Gamma(2/3)3^{1/3}R^{2/3}} = \dfrac{e^2}{2\pi\epsilon_0\,3^{1/3}R^{2/3}}$ ($\Gamma(1/3)\Gamma(2/3) = 2\pi/\sqrt3$。数値: $1/(\sqrt3\Gamma(1/3)\Gamma(2/3)) = 0.159154943092 = 1/2\pi$) $= \dfrac{2e^2}{4\pi\epsilon_0\,3^{1/3}R^{2/3}}$。符号: $z$ は先頭が正 (§5.1)。先頭 ($\lambda_z<0$ の側) は損失、後尾は利得。) 単位: $e^2/(4\pi\epsilon_0)$ [J m] $\times R^{-2/3}\times\int\lambda'(z+s)s^{-1/3}ds$ [$\mathrm m^{-2}\cdot\mathrm m^{2/3} = \mathrm m^{-4/3}$] で J/m。

**ガウス分布の平均の損失**: $\lambda = e^{-z^2/2\sigma^2}/(\sqrt{2\pi}\sigma)$ で (17.41) を使う ($|\tilde\lambda|^2 = e^{-k^2\sigma^2}$、$\int_0^\infty k^{1/3}e^{-k^2\sigma^2}dk = \Gamma(2/3)/(2\sigma^{4/3})$):

$$
\Big\langle\frac{dE}{ds}\Big\rangle = -\frac{\Gamma(2/3)}{3^{1/3}\Gamma(1/3)}\,\frac{Ne^2}{4\pi\epsilon_0\,R^{2/3}\sigma_z^{4/3}},\qquad\frac{\Gamma(2/3)}{3^{1/3}\Gamma(1/3)} = 0.350472\ldots
\tag{17.46}
$$

**確認** ([coll_04_csr_haissinski.out.txt](outputs/coll_04_csr_haissinski.out.txt) (d)): 単位 $Ne^2/(4\pi\epsilon_0)$、$R = \sigma = 1$ で、周波数領域の式 (17.41) の数値積分 $-0.35047200$、時間領域の式 (17.45) を $\lambda$ で平均した数値積分 $-0.35047200$、閉じた式 (17.46) $-0.35047200$ が 8 桁で一致する。(17.45) の $dE/ds$ は、$z = +2\sigma$ (先頭側) で $-0.131$、$z=-2\sigma$ (後尾側) で $+0.180$ (同じ単位、$Ne^2/(4\pi\epsilon_0)$ を除く)。

### 10.4 K64 の CSR の追跡との関係と限界

`csrtrack` は 1 周を `ndiv` 個に分けて、(i) $z\mathrel{+}=(r_{56}/n_{\rm div})\delta$、(ii) 密度 $\rho(z)$ (`csrrho`、線形補間で格子に載せる) とウェイクの畳み込み $w(z) = \int W(z-z')\rho(z')\,dz'$ (`csrwake`、インピーダンス `zl` を FFT で畳み込む)、(iii) $\delta\mathrel{+}=(a_w/n_{\rm div})\,w(z)$ + RF (線形の $r_{65}z$、または $v_r\sin(\omega z+\phi_{\rm rf})-dp_r$)、(iv) 放射減衰と量子励起 $\delta\to a_d\delta+b_d\,\xi$ ($a_d = 1-2d/n$、$b_d = \sqrt{4d/n\,(1-d/n)}\,\sigma_E$、$\xi$ は標準正規乱数) を繰り返す。$b_d$ は、励起のない平衡で $\mathrm{Var}(\delta) = b_d^2/(1-a_d^2) = \sigma_E^2$ になる値 ($1-a_d^2 = \frac{4d}n(1-\frac dn)$)。K64 の `zl` (`Packages/CSR.n`) は、ダクトの形状を含む Maxwell 方程式の数値解のインピーダンスで、本節の自由空間の式 (17.45) の $R^{2/3}\sigma_z^{4/3}$ のスケーリング (`CSR.n` の `Enorm`、ソースの読み) と同じ形だが、係数と遮蔽の効果は本章では確かめていない (場を進める演算子の導出は §10.5)。**限界**: (i) 自由空間・定常 (円軌道の長い偏向磁石の内部) のみ。偏向磁石の入口・出口の過渡的なウェイク、直線部のウェイク、ダクトによる遮蔽 (低周波のカットオフ) は導出していない。(ii) 因果律とべき則から複素インピーダンスを決めた (実部は放射のパワーから、虚部は解析性から)。時間領域の式 (17.45) を、リエナール・ヴィーヒェルトの場から直接導く方法 (遅延の条件) では確かめていない。(iii) `zl` の符号 ($\hat w$ と $e^{\pm ikz}$ の約束)・`csrwake` の畳み込みの向き (配列の添字の増える向きと $z$ の向き) は、`CSR.n` の側の約束で、確認していない。

### 10.5 ダクトの中の場の方程式 (K64 の `CSRMatrix`)

K64 の `Packages/CSR.n` は、波数 $k$ ごとに、ダクトの断面の格子の上で横の電場を $s$ 方向に進め、縦のインピーダンスを作る (使い方と手順は [docs/15](../docs/15_csr.md))。ここでは、その中心にある差分行列 (`csrtest.f` の `csrmat`、台本の `CSRMatrix`) の係数が、Maxwell 方程式からどう出るかを導く。**導くのは、真空中の場を進める演算子まで**である。源 (ビームの電荷) の項、初期の静電場 (`CSRInit`)、抵抗壁 (`ResDamp`)、インピーダンスの規格化 (`Wnorm`) は導いていない。

**1. 出発点**。角周波数 $\omega = kc$ で振動する場 $\vec E(\vec r)\,e^{-i\omega t}$ は、真空中で

$$
\nabla^2\vec E+k^2\vec E = 0,\qquad\nabla\cdot\vec E = 0
$$

を満たす (Maxwell 方程式から $\vec B$ を消した波動方程式と、電荷のないところの Gauss の法則)。

**2. 座標**。基準軌道を半径 $\rho$ の円とし、円筒座標 $(r,\theta,y)$ を使う。$x = r-\rho$ (外向き)、$s = \rho\theta$ (軌道に沿った長さ)、$y$ は軌道面に垂直。$y$ は直交座標の軸なので、$E_y$ はスカラーの波動方程式を満たす:

$$
\frac{\partial^2E_y}{\partial r^2}+\frac1r\frac{\partial E_y}{\partial r}+\frac1{r^2}\frac{\partial^2E_y}{\partial\theta^2}+\frac{\partial^2E_y}{\partial y^2}+k^2E_y = 0
$$

**3. ゆっくり変わる包絡**。場はビームと一緒に進むので、速い位相 $e^{iks}$ をくくり出して $E_y = \tilde E(x,y,s)\,e^{iks}$ と書く。$\partial_\theta = \rho\,\partial_s$ から $\partial_\theta^2E_y = \rho^2\left(\partial_s^2\tilde E+2ik\,\partial_s\tilde E-k^2\tilde E\right)e^{iks}$。$\tilde E$ は波長に比べてゆっくり変わるとして $\partial_s^2\tilde E$ を落とす (傍軸近似)。手順 2 に入れて $e^{iks}$ で割ると

$$
\frac{\partial^2\tilde E}{\partial x^2}+\frac1r\frac{\partial\tilde E}{\partial x}+\frac{\partial^2\tilde E}{\partial y^2}+k^2\left(1-\frac{\rho^2}{r^2}\right)\tilde E+\frac{\rho^2}{r^2}\,2ik\,\frac{\partial\tilde E}{\partial s} = 0
$$

**4. $s$ の微分について解く**。最後の項を残して移項し、$r^2/(2ik\rho^2)$ を掛ける ($-1/(2ik) = i/(2k)$):

$$
\frac{\partial\tilde E}{\partial s} = i\,A\,\tilde E,\qquad A = \frac1{2k}\left(\frac r\rho\right)^2\left[\frac{\partial^2}{\partial x^2}+\frac1r\frac{\partial}{\partial x}+\frac{\partial^2}{\partial y^2}\right]+\frac k2\left[\left(\frac r\rho\right)^2-1\right]
\tag{17.46a}
$$

直線のダクト ($\rho\to\infty$) では $A = \dfrac1{2k}\left(\partial_x^2+\partial_y^2\right)$。曲がりの効果は主に最後の項で、$x\ll\rho$ では $\frac k2\left[(r/\rho)^2-1\right]\simeq kx/\rho$ になる: 外側 ($x>0$) ほど経路が長く、基準の位相 $e^{iks}$ に対して位相が $kx/\rho$ の割合で進む。

**5. K64 の係数との対応 ($E_y$。`mode = 33`)**。`csrmat` は $r^2A$ の形で係数を持つ: `ac` $= \dfrac{1}{2k\rho^2}$ (`0.5d0/or/rho`、`or` $= k\rho$)、$x$ の 2 階差分の係数 `cfx` $= (r/dx)^2\,$`ac`、$y$ の 2 階差分 `cfy` $= (r/dy)^2\,$`ac`、1 階の微分 $\frac1r\partial_x$ の中心差分の係数 `cg` $= \frac12(r/dx)\,$`ac`、対角に足す `ce` $= k^2x(r+\rho)\,$`ac` $= k^2(r^2-\rho^2)\,$`ac` ($x(r+\rho) = (r-\rho)(r+\rho)$)。(17.46a) を中心差分にしたものと、内部の点の 4 種類の係数がすべて一致する (数値: 比 $-1$ が $10^{-16}$。[coll_11_csr_duct_operator.out.txt](outputs/coll_11_csr_duct_operator.out.txt) (b))。直線のとき (`rho = 0` と書く) は `ac` $= 1/(2k)$ で、$\frac1{2k}$ 倍の 5 点差分のラプラシアンになる。

**6. 固有モードと「$\cos(\mathtt{ev}\,s)$・$\sin(\mathtt{ev}\,s)$ で進める」の意味**。$A$ の固有値を $\mathtt{ev}$、固有ベクトルを $u$ とすると、$\tilde E = u\,e^{i\,\mathtt{ev}\,s}$ が (17.46a) の解で、実部・虚部は $\cos(\mathtt{ev}\,s)$・$\sin(\mathtt{ev}\,s)$ で進む。`CSR.n` は、場を固有ベクトルで展開して、区間ごとにこの形で進める。$\mathtt{ev}$ は「縦の波数の、$k$ からのずれ」である: 直線の矩形のダクト (幅 $a$、高さ $2b$) では

$$
\mathtt{ev} = -\frac{1}{2k}\left[\left(\frac{p\pi}{a}\right)^2+\left(\frac{q\pi}{2b}\right)^2\right]
\tag{17.46b}
$$

で、導波管のモードの縦の波数 $k_s = \sqrt{k^2-k_\perp^2}\simeq k-k_\perp^2/(2k)$ の第 2 項に当たる ($k_\perp^2$ は括弧の中)。**確認** (同 (a)): 幅 6 cm・高さ 4 cm、$k = 2000$ /m、$40\times20$ の格子で、行列の 800 個の固有値が、同じ格子の差分の固有値の式 ($(p\pi/a)^2$ を $(4/dx^2)\sin^2(p\pi/2m)$ に置き換えたもの) と $2\times10^{-11}$ で一致する。最低次は $-2.22637$ (連続の式 (17.46b) は $-2.22751$。差は格子の粗さ)。

**7. 壁の条件**。完全導体の壁では、電場の壁に沿った成分が 0。$E_y$ は、側面の壁 ($y$ 軸に平行な面) では壁に沿った成分なので 0、上下の壁では壁に垂直な成分で、$\partial_yE_y = 0$ になる ($\nabla\cdot\vec E = 0$ と、壁に沿った成分が壁の上で 0 であることから)。上下対称なダクトの中央面に軌道があるとき、$E_y$ は $y$ の奇関数なので、上半分だけを格子にする。`csrmat` は、端の点の対角成分に隣の係数を足す・引くことでこの 3 つを表している (格子の外の仮の点の値を、内側の点の値の $\mp1$ 倍とする)。(17.46b) の $q$ が奇数だけ ($E_y$) になるのはこのためで、上の固有値の一致がその確認になっている。

**8. 曲がったダクトの固有値の確認** (同 (c))。$\rho = 5$ m で、行列の固有値 (格子を 2 通りにして外挿) と、(17.46a) を $y$ 方向のモードごとに動径の常微分方程式にして独立に解いた固有値が、最低次の 3 つで $10^{-5}$〜$10^{-4}$ の差 (外挿の誤差) で一致する。この例では曲がりの項 $kx/\rho$ がダクトの両端で $\pm12$ と、直線の固有値の間隔より大きく、最低次の固有値は直線の $-2.23$ から $+2.44$ に動く (場が外側の壁に寄る)。

**9. $E_r$ (`mode = 22`) と、$E_y$ との結合 (`mode = 23`)**。円筒座標では、ベクトルのラプラシアンの $r$ 成分に余分な項が付く: $(\nabla^2\vec E)_r = \nabla^2E_r-\dfrac{E_r}{r^2}-\dfrac{2}{r^2}\dfrac{\partial E_\theta}{\partial\theta}$。$E_\theta$ は $\nabla\cdot\vec E = \frac1r\partial_r(rE_r)+\frac1r\partial_\theta E_\theta+\partial_yE_y = 0$ を使って消す: $\partial_\theta E_\theta = -\partial_r(rE_r)-r\,\partial_yE_y$。代入すると

$$
(\nabla^2\vec E)_r = \nabla^2E_r+\frac2r\frac{\partial E_r}{\partial r}+\frac{E_r}{r^2}+\frac2r\frac{\partial E_y}{\partial y}
$$

($-E_r/r^2+2E_r/r^2 = E_r/r^2$。) $\nabla^2E_r$ の中の $\frac1r\partial_r$ と合わせて 1 階の微分は $\frac3r\partial_r$ になり、手順 3・4 と同じ操作で

$$
\frac{\partial\tilde E_r}{\partial s} = i\left\{\frac1{2k}\left(\frac r\rho\right)^2\left[\frac{\partial^2}{\partial x^2}+\frac3r\frac{\partial}{\partial x}+\frac{\partial^2}{\partial y^2}+\frac1{r^2}\right]+\frac k2\left[\left(\frac r\rho\right)^2-1\right]\right\}\tilde E_r+\frac{i}{2k}\left(\frac r\rho\right)^2\frac2r\frac{\partial\tilde E_y}{\partial y}
\tag{17.46c}
$$

K64 の係数: 1 階の微分は `cg` $= 1.5\,(r/dx)\,$`ac` ($\frac3r\partial_x$ の中心差分)、結合は `cgy` $= (r/dy)\,$`ac` ($\frac2r\partial_y$ の中心差分) で、(17.46c) と一致する (同 (d)。比 $-1$ が $10^{-8}$)。$E_y$ の式に $E_r$ は入らない (`mode = 32` の内部の点の係数は 0)。**一致しないのは小さい定数だけ**: (17.46c) の対角の定数は 1 ($1/r^2$ の項)、係数の分母は $(k\rho)^2$ だが、K64 は定数 3 (`ce = (3+…)*ac`)、分母 $(k\rho)^2-1$ (`ac = 0.5*omega/(or**2-1)`) を使う。差は相対 $1/(k\rho)^2$ ($k = 2000$ /m、$\rho = 5$ m で $10^{-8}$) で、結果には効かない大きさだが、**K64 の形の出どころは確かめていない**。

**限界**: (i) 導いたのは真空中の演算子 (17.46a)・(17.46c) と、理想的な導体の壁の条件まで。境界の格子の補正係数 `fudge0`〜`fudge3` は、K64 が円形・角形のダクトの固有値に合わせた当てはめ値で、導いていない (上の確認は補正係数を 1 にした素の差分)。(ii) 源の項と、偏向磁石の入口・出口での場の引き継ぎ、インピーダンスの取り出しは導いていない。(iii) 傍軸近似 ($\partial_s^2\tilde E$ を落とす) は、$|\mathtt{ev}|\ll k$ のモードで成り立つ。高次のモードほど悪くなる。

## 11. 定常分布の方程式 (Haissinski 方程式)

### 11.1 Fokker-Planck の定常解

K64 の `csrtrack` の 1 周の写像は、$z\mathrel{+}=r_{56}\delta$ ($\mathtt{ndiv} = 1$ とする)、$\delta\to a_d[\delta+F(z)]+b_d\xi$、$F(z) = r_{65}z+a_w\,v(z)$ ($v(z) = \int W(z-z')\rho(z')dz'$ はウェイクの畳み込み)。$\delta$ の運動は、1 周の変化が小さい ($\mu_s\ll1$、$d\ll1$) 連続の極限で Langevin 方程式 $\dfrac{dz}{dn} = r_{56}\delta$、$\dfrac{d\delta}{dn} = F(z)-2d\,\delta+b_d\xi$ になり、位相空間の密度 $\psi(z,\delta)$ は Fokker-Planck 方程式 ($b_d^2\simeq4d\sigma_E^2$ より拡散係数 $D = b_d^2/2 = 2d\sigma_E^2$)

$$
\frac{\partial\psi}{\partial n} = -r_{56}\,\delta\,\frac{\partial\psi}{\partial z}-F(z)\frac{\partial\psi}{\partial\delta}+2d\,\frac\partial{\partial\delta}\Bigl(\delta\,\psi\Bigr)+2d\,\sigma_E^2\frac{\partial^2\psi}{\partial\delta^2}
\tag{17.47}
$$

に従う。

**(17.47) の作り方 (Langevin 方程式から Fokker-Planck 方程式へ)**。使う規則は 1 つだけである: 1 周の変化が「決まった変化 (平均) $a\,\Delta n$」と「平均 0 の乱数の変化 (分散 $B\,\Delta n$)」の和のとき、密度 $\psi$ は $\partial_n\psi = -\partial(a\psi) + \tfrac12\partial^2(B\psi)$ に従う。まずこの規則を 1 変数 $x$ で確かめる。なめらかな関数 $g(x)$ の平均 $\langle g\rangle = \int g\,\psi\,dx$ の 1 周の変化を、$x\to x + \Delta x$ ($\langle\Delta x\rangle = a\,\Delta n$、$\langle\Delta x^2\rangle = B\,\Delta n$) のテイラー展開 $g(x + \Delta x) = g + g'\Delta x + \tfrac12g''\Delta x^2$ で書くと

$$
\frac{d\langle g\rangle}{dn} = \int\left[g'(x)\,a + \tfrac12g''(x)\,B\right]\psi\,dx = \int g(x)\left[-\partial_x(a\psi) + \tfrac12\partial_x^2(B\psi)\right]dx
$$

(2 つ目の等号は部分積分。$g'$ の項は 1 回、$g''$ の項は 2 回行い、遠方で $\psi\to0$ なので境界の項は消える。) 左辺は $\int g\,\partial_n\psi\,dx$ で、これが任意の $g$ で成り立つので、$\partial_n\psi = -\partial_x(a\psi) + \tfrac12\partial_x^2(B\psi)$。

これを 2 変数 $(z, \delta)$ に使う。Langevin 方程式から、1 周あたりの決まった変化は $a_z = r_{56}\delta$、$a_\delta = F(z) - 2d\,\delta$、乱数の変化は $\delta$ にだけあって分散は $B = b_d^2\simeq4d\,\sigma_E^2$。各項を書く。

- $z$ の決まった変化: $-\partial_z(r_{56}\delta\,\psi) = -r_{56}\,\delta\,\partial_z\psi$ ($r_{56}\delta$ は $z$ を含まないので微分の外に出る)。(17.47) の第 1 項。
- $\delta$ の決まった変化: $-\partial_\delta\bigl[(F - 2d\,\delta)\psi\bigr] = -F\,\partial_\delta\psi + 2d\,\partial_\delta(\delta\,\psi)$ ($F(z)$ は $\delta$ を含まない)。第 2 項 (RF とウェイクの力) と第 3 項 (放射減衰)。
- 乱数の変化: $\tfrac12\partial_\delta^2(4d\,\sigma_E^2\,\psi) = 2d\,\sigma_E^2\,\partial_\delta^2\psi$。第 4 項 (量子励起)。

4 つを足すと (17.47) になる。

$F = -U'(z)$ とする (ポテンシャル $U$)。**定常解**:

$$
\psi_\infty(z,\delta) \propto \exp\!\left[-\frac{\delta^2}{2\sigma_E^2}-\frac{U(z)}{r_{56}\,\sigma_E^2}\right]
\tag{17.48}
$$

(sympy で右辺が 0 になることを確認: [coll_04_csr_haissinski.out.txt](outputs/coll_04_csr_haissinski.out.txt) (e)。手で確かめるには、$\partial_z\psi = -\frac{U'}{r_{56}\sigma_E^2}\psi$、$\partial_\delta\psi = -\frac{\delta}{\sigma_E^2}\psi$ から、第 1 項 $-r_{56}\delta\,\partial_z\psi = +\frac{\delta U'}{\sigma_E^2}\psi$、第 2 項 $-F\partial_\delta\psi = -(-U')\left(-\frac{\delta}{\sigma_E^2}\right)\psi = -\frac{\delta U'}{\sigma_E^2}\psi$ で打ち消し合う。第 3 項 $2d\,\partial_\delta(\delta\psi) = 2d\left(1-\frac{\delta^2}{\sigma_E^2}\right)\psi$ と第 4 項 $2d\sigma_E^2\partial_\delta^2\psi = 2d\left(\frac{\delta^2}{\sigma_E^2}-1\right)\psi$ も打ち消し合う。) 密度 $\rho(z) = \int\psi d\delta$ は $\exp[-U/(r_{56}\sigma_E^2)]$ に比例。

### 11.2 Haissinski 方程式

$U = U_{\rm RF}+U_w$: 線形の RF の項 $F = r_{65}z$ は $U_{\rm RF} = -r_{65}z^2/2$、ウェイクの項は $U_w' = -a_w\,v(z)$。$-U_{\rm RF}/(r_{56}\sigma_E^2) = r_{65}z^2/(2r_{56}\sigma_E^2)\equiv-z^2/(2\sigma_{z0}^2)$、すなわち

$$
\sigma_{z0}^2 = \frac{r_{56}\,\sigma_E^2}{-r_{65}}
$$

(ウェイクなしの平衡のバンチ長。1 周の行列 $\begin{pmatrix}1&r_{56}\\r_{65}&1+r_{56}r_{65}\end{pmatrix}$ の固有構造から $\sigma_z^2/\sigma_\delta^2 = r_{56}/(-r_{65})$ とも一致する。)ウェイクの項は $-U_w/(r_{56}\sigma_E^2) = +\dfrac{a_w}{r_{56}\sigma_E^2}V(z)$、$V'(z) = v(z)$。$r_{65}\sigma_{z0}^2 = -r_{56}\sigma_E^2$ を使って $a_{wH}\equiv a_w/(r_{65}\sigma_{z0}^2) = -a_w/(r_{56}\sigma_E^2)$ とおくと

$$
\rho(z) = K\exp\!\left[-\frac{z^2}{2\sigma_{z0}^2}-a_{wH}\,V(z)\right],\qquad V'(z) = \int W(z-z')\,\rho(z')\,dz',\qquad\int\rho\,dz = 1
\tag{17.49}
$$

K64 の `tfcsrhaissin` は `aw = rbody(2)/r65/sigz**2` (`rbody(2)` = `inten`、`csrtrack` の `aw` と同じ量。`csrtrack` は `aw = inten/np`) で呼ぶので、$a_{wH} = \mathtt{inten}/(r_{65}\sigma_{z0}^2)$ と上の導出が一致する ($\mathtt{aw}_{\rm track}$ の $1/n_p$ は、`csrrho` が密度を個数 (規格化しない) で数えるため。`csrhaissin` の `rho` は $\sum\rho\,dz = 1$)。**定数の項**: ウェイクの直流成分 ($k=0$ の一定の力) は、同期位相のずれに吸収されるので除く (`zi(1) = zi(2) = 0`)。`csrwake` の畳み込み $v_n = \sum_mw[n-m]\rho_m$ は、格子の添字が増える向き ($z$ が増える向き) に因果的で、源は $z$ の小さい側。

**Newton 法** (`csrhaissin`): 未知数を $u_k = \ln\rho_k$ と $u_0 = \ln K$ とし、$f_k = u_k-u_0-u^{(0)}_k+a_{wH}V_k$ ($u^{(0)}_k = -z_k^2/(2\sigma_{z0}^2)$) $=0$ と規格化 $\sum\rho_k = 1$ を解く。ヤコビアン $g_{km} = \delta_{km}+a_{wH}\,\mathrm{wi}_{k-m}\rho_m$ ($\mathrm{wi}$: $V$ のウェイクの核。$V$ は $\rho_m = e^{u_m}$ について線形)、$g_{k0} = -1$、$g_{0m} = \rho_m$ の境界つきの線形方程式を `tsolvg`/`tsvd` で解き、ステップを半分にしながら $\sum|f_k|<10^{-5}$ まで反復する。

### 11.3 確認: K64 の追跡との比較

[coll_04_csr_haissinski.out.txt](outputs/coll_04_csr_haissinski.out.txt) (f)(g): $\mu_s = 0.04$ rad、$\sigma_E = 10^{-3}$、$\sigma_{z0} = 3$ mm ($r_{56} = 0.12$、$r_{65} = -0.0133$)、減衰率 $d = 4\times10^{-3}$/周、格子 $dz = 0.15$ mm ($n_r = 512$)、ウェイク $W(s) = e^{-s/\ell}$ ($\ell = 1$ mm、格子の向きは $z$ の小さい側が源) で、強さ `inten` を変える。`csrhaissin` の解の $\sigma_z$ と、独立に書いた Newton 型の求解 (実空間の同じ方程式)、`csrtrack` (K64 の直訳、20000 粒子、3000 周、最後の 1500 周の平均) の $\sigma_z$ を比べる。

| $a_{wH}$ | `csrhaissin` の $\sigma_z$ [mm] | 独立な Newton 解 [mm] | 追跡 $\sigma_z$ [mm] | 追跡の $\sigma_z$ の時間変動 | 追跡の $\sigma_\delta/\sigma_E$ | 追跡 / `csrhaissin` |
|---|---|---|---|---|---|---|
| 0.417 | 2.945 | 2.961 | 2.958 | 0.55% | 1.002 | 1.004 |
| 1.250 | 3.587 | 3.599 | 3.592 | 0.95% | 1.0015 | 1.001 |
| 2.500 | 4.704 | 4.705 | 4.847 | 14.9% | 1.244 | 1.030 |
| 3.750 | 5.585 | (求めていない) | 5.809 | 16.2% | 1.455 | 1.040 |

($a_{wH} = \mathtt{inten}/(r_{65}\sigma_{z0}^2)$。ウェイクなしは $\sigma_z = 3.000$ mm (追跡 3.007 mm)。表の最後の 1 行以外の追跡は $\mu_s = 0.04$・$d = 4\times10^{-3}$、$a_{wH} = 2.5$ では $\mu_s = 0.02$・$d = 2\times10^{-3}$ でも追跡 $4.841$ mm、変動 14.5%、比 1.029 で変わらない。)

**読み方**:
- `csrhaissin` の解 (K64 の Newton 法) は、独立に書いた Newton 型の求解と、$\sigma_z$ で $0.5\%$ ($a_{wH} = 0.42$)、$0.3\%$ (1.25)、$10^{-4}$ (2.5) の範囲で一致する。形 $\rho(z)$ の最大の差は最大値の 1%、3.6%、6.4% で、重心 $\langle z\rangle$ が $0.2$〜$0.9\%$ (格子の 0.03〜0.4 個分) 違うことによる (積分の離散化の違いと推測。未確認)。同じ方程式 (17.49) を解いていると読める。
- 追跡は、$a_{wH}\le1.25$ では $\sigma_z$ が `csrhaissin` と $0.4\%$ 以内で一致し ($\sigma_\delta$ はほぼ $\sigma_E$ のまま、$\sigma_z$ の時間変動は統計誤差の 1% 以内)、(17.49) が K64 の追跡の定常状態を表すことを示す。
- $a_{wH}\ge2.5$ では、追跡の $\sigma_z$ が時間とともに 15% 程度揺らぎ、$\sigma_\delta$ が $\sigma_E$ より 24% 以上大きくなり、平均の $\sigma_z$ は定常解より 3〜4% 大きい。$(\mu_s, d)$ を半分にしても変わらないので、有限の $\mu_s$・$d$ の効果ではない。定常解は存在するが不安定で、追跡は揺らぐ (乱流的な) 状態にある可能性がある。安定性の解析 (`CSRStability`) は本章では導出していない (§11.4)。

### 11.4 限界

(i) 連続極限 ($\mu_s\ll1$、$d\ll1$) の定常解で、1 周の写像の有限の $\mu_s$ の補正 ($O(\mu_s^2)$) は入れていない。(ii) 定常分布の存在 (方程式の解) のみで、その安定性 (CSR によるマイクロ波不安定性) は別の解析 (`CSRStability`、`csroy.f`) で、導出していない。(iii) ウェイクは $z$ だけの関数 (周回で記憶しない)。

## 12. 式とソースの対応表

| 効果 | 物理 (標準の式) | K64 | 状態 |
|---|---|---|---|
| **SPAC** (3 次元) | §7.1。静止系の 3 次元 Poisson 方程式 (円筒の導体壁) を解き、(17.23) で実験室系に戻す。一様な長い円柱でペルビアンス (17.24) | `spkick.f` (`spdrift_free`、`spfield`)、`tsol.f` (`spdrift_solenoid`)。DRIFT の `RADIUS > 0` | pysad v2: `spch.Solver3D`。係数と壁の Green 関数を導出。メッシュ上の離散化は未導出。**K64 は電場が $1/\gamma$ 倍に弱い (B89)** ほか (B90〜B92、B98) |
| **PSPAC** (2 次元 PIC) | §7.4。矩形の箱の正弦級数の解 | `tspch_.c` (`tpspac`)、`spch.c`。`SPCH` 要素 | pysad v2: `spch.Solver2D`。連続の解と自由空間の一致を確認、差分の離散化は未導出。K64 は既定 (`PSPACNZ = 1`) で落ちる (B93)、周の終わりのキックが入らない (B95) |
| **WSPAC** | §3〜§4 | `tintrb.f` (`twspac`、`twspace`、`qwspac`、`twspfu`、`twspu`) | 導出・確認済み。B127、B133、縦の力の基準 (§4.2) |
| **ウェイク** | §5〜§6 | `txwake.f`、`tffswake.f`、`tfwake.f` | 導出・確認済み |
| **Touschek** | §8 | `tintrb.f` (`touckf`、`tintrb` の `caltouck`)、`Packages/emit.n` (`TouschekLifetime`) | 損失率の式と `touckf` の関数形を導出・確認。`emit.n` の絶対値の換算は未確認。v2 は (17.32) の型が既定 (B162) |
| **IBS** (INTRA) | §9 | `tintrb.f` (`tintrb`、`fintrb`、`fintrbu`) | 拡散行列の構造と係数を導出、核を数値で確認。Coulomb 対数・係数 $h_0^4$ は未確認 |
| **CSR** (縦) | §10。自由空間の定常ウェイクを導出。追跡の写像は §10.4 | `csrtrack.f` (`csrtrack`、`csrwake`、`csrrho`)、`csroy.f` (CSR の安定性の解析)、`Packages/CSR.n` (インピーダンス) | pysad: `csr.py`。ウェイクの導出と数値確認 (自由空間・定常)。ダクトのインピーダンスは未導出。K64 と照合済み ([docs/15_csr.md](../docs/15_csr.md)) |
| **定常分布の方程式** | §11 | `csrtrack.f` (`csrhaissin`) | 導出し、K64 の Newton 解・追跡と比較 |

## 13. 確認スクリプトと出力

| スクリプト | 確認すること | 出力 |
|---|---|---|
| `coll_01_spacecharge_wake.py` | (a) 実験室系の力 $= eE'/\gamma$ (sympy)、(b) WSPAC のキック (横・$\delta$・線形のレンズ) と 2 次元ポテンシャルの数値積分、(c) ウェイク: ガウス + 指数関数の平均の損失 (縦)、全体のずれの平均キック (横) | [coll_01_spacecharge_wake.out.txt](outputs/coll_01_spacecharge_wake.out.txt) |
| `coll_02_touschek.py` | (a) Møller の断面積の整理、(b) 損失の立体角 $W(\kappa)$、(c) 運動量の平均のモンテカルロと $J$、(d) pysad の `piwinski_slice_rate` との係数、(e) 平坦ビームの極限と `touckf` | [coll_02_touschek.out.txt](outputs/coll_02_touschek.out.txt) |
| `coll_03_laslett.py` | WSPAC のチューンシフトと (17.14) の和 | [coll_03_laslett.out.txt](outputs/coll_03_laslett.out.txt) |
| `coll_04_csr_haissinski.py` | (a)〜(d) CSR のスペクトル・インピーダンス・ウェイクの係数と平均の損失、(e) Fokker-Planck の定常解、(f)(g) Haissinski 方程式の解と追跡 | [coll_04_csr_haissinski.out.txt](outputs/coll_04_csr_haissinski.out.txt) |
| `coll_05_spac_pspac.py` | (a) 一様な円柱、(b) 壁の基準の電位、(c) 3 次元ガウス分布の電位、(d) 矩形の箱の級数解、(e) 線形のレンズの積分とチューンシフトの行列、(f) 円筒の Green 関数の加法定理 | [coll_05_spac_pspac.out.txt](outputs/coll_05_spac_pspac.out.txt) |
| `coll_06_ibs.py` | IBS の拡散の核 (17.36) と (17.35) の平均のモンテカルロ | [coll_06_ibs.out.txt](outputs/coll_06_ibs.out.txt) |
| `coll_07_wake_slices.py` | 切片の粗視化の誤差の粒子数依存 | [coll_07_wake_slices.out.txt](outputs/coll_07_wake_slices.out.txt) |
| `coll_11_csr_duct_operator.py` | ダクトの中の場の方程式 (§10.5): (a) 直線の矩形のダクトの固有値と導波管のモード、(b) 曲がったダクトの $E_y$ の係数、(c) 固有値と動径の常微分方程式、(d) $E_r$ と結合の係数 | [coll_11_csr_duct_operator.out.txt](outputs/coll_11_csr_duct_operator.out.txt) |
| `coll_12_spac_gaussian_pipe.py` | ガウス束の蹴りの平均 (§7.5): (a) 自由空間の平均の積分と長い束の式、(b) 粒子ごとの数値積分の区間の取り方、(c) 導体の管の中の式と $\langle\mathrm{Ein}\rangle = \ln2$、(d) pysad (v2) の SPAC の追跡との比較 (`RADIUS` 3 通り) | [coll_12_spac_gaussian_pipe.out.txt](outputs/coll_12_spac_gaussian_pipe.out.txt) |
| `coll_10_sr_spectrum_steps.py` | シンクロトロン放射のスペクトルの導出 (§10.1): (a) 放射積分の部分積分の恒等式、(b) Larmor の角度の積分と Liénard の不変量、(c) $\int{\rm Ai}^2(x+u^2)du$、(d) $S(x)$、(e) $F(y)$ の 3 つの形、(f) $\psi$ 積分、(g) ${\rm Ai}^2$ の 1 重の積分の表示 | [coll_10_sr_spectrum_steps.out.txt](outputs/coll_10_sr_spectrum_steps.out.txt) |
| `coll_09_touschek_closed.py` | Touschek と散乱の補足: (a) $H(\varepsilon)$ の閉じた形 (17.33a) と $D(\varepsilon)$ (17.33b)、(b) (17.33) と標準の式 (17.33c)、(c) 同種の電子の断面積の 3 項、(d) クーロンポテンシャルのフーリエ変換、(e) Rutherford 散乱の $b$ と $\theta$ (運動方程式の積分)、(f) 修正 Bessel 関数のロンスキアン | [coll_09_touschek_closed.out.txt](outputs/coll_09_touschek_closed.out.txt) |
| `coll_08_derivation_steps.py` | 途中式の検算: (a) 自己項の 1/2、(b) ガウスの畳み込みの平方完成、(c) 円筒壁の Green 関数 (フーリエ表示・加法定理・$r=R$ での消滅)、(d) Rutherford の小角 ($\theta$ と $b$)、(e) CSR の角度分布の $\psi$ 積分と Airy 積分、(f) $(-ik)^{1/3}$ の有限部分と部分積分 | [coll_08_derivation_steps.out.txt](outputs/coll_08_derivation_steps.out.txt) |

実行: リポジトリのルートから `py -3.12 -W ignore physics_guide/scripts/coll_01_spacecharge_wake.py` (数秒) など。`coll_04` は追跡を含み数分、`coll_02`・`coll_05`・`coll_06`・`coll_07` は 1 分前後。

## 14. Fortran の対応

| 式 | ファイル:行 | サブルーチン | 変数・内容 |
|---|---|---|---|
| (17.5)、(17.8)〜(17.9)、(17.12) | `tintrb.f:378-455` | `twspac` | `f`、`az`、`twspfu`、`fx`、`fy`、`fu`、`dg`、`dpx`、`dpy`、`pr1`、`h1`、`dv` |
| (17.6)、(17.7) | `tintrb.f:395-407` | `twspac`、`twspace` | `xx1`、`yy1`、`xy1`、`a`、`c1`、`s1`、`sigx`、`sigy` |
| (17.13) | `tintrb.f:281-337` | `twspace` | `f`、`akx`、`aky`、`aks`、`akd`、`trans(2,1)` など |
| 光学への挿入 | `tintrb.f:339-376` | `qwspac` | `trs`、`coup` |
| (17.17)〜(17.21) | `txwake.f:5-170` | `txwake` | `ws`、`xs`、`ys`、`zs`、`wz`、`wx`、`wy`、`fwp`、`dwz`、`dwx`、`dwy` |
| 切片の定義 | `txwake.f:171-243` | `txwdefslice` | `izs`、`itab`、`mb` |
| `fw` | `tturn.f:259` | `tturn1` | `fw = (|charge| e pbunch anbunch/amass)/np0*.5` |
| (17.32)、(17.33) | `tintrb.f:6-19`、`:135-190` | `touckf`、`tintrb` | `tf` (`:179`)、`touckl`・`toucke` (`:184-185`)、`touckm`、`ptrans`、`vol` |
| (17.35)、(17.36) | `tintrb.f:199-246` | `tintrb`、`fintrbu` | `eig`、`pl`、`f1`〜`e3` (`:206-213`)、`bmax`・`bmin`・`ci` (`:223-231`)、`bmi` |
| CSR の追跡 | `csrtrack.f:229-407` | `csrtrack` | `ndiv`、`r56n`、`ad`、`bd`、`awn`、`rho`、`ddrho` |
| (17.49) | `csrtrack.f:82-227` | `tfcsrhaissin`、`csrhaissin` | `aw`、`u`、`u0`、`f`、`g`、`wi`、`zi` |

(行番号は参照時点のもの。)

## 15. pysad の対応

| 関数 | 対応する Fortran | 注意 |
|---|---|---|
| `spch.WSpace` (`kick`、`linear_k`) | `twspac`、`twspace` | 縦の力の基準は K64 の $\ln\frac{1+r}{2}$ (軸上)。v2 は縦の力の基準 `rwall` (`WSPACRADIUS`) とバンチの速度での位置 `dz` を追加 (K64 は粒子の $z$ そのまま。差は $\delta/\gamma^2$)。`selfcod` |
| `spch.gauss_field`、`gauss_potential` | `twspfu`、`twspu` | 楕円ガウス分布の複素誤差関数と数値積分 |
| `spch.Solver3D`・`Solver2D` | `spkick.f`・`tspch_.c`+`spch.c` | v2 で正しい係数に書き直し (K64 の誤りは §17) |
| `wake.WakeKick`、`wake._kick` | `txwake` | K64 の癖をそのまま残す (§17)。切片の方法も直訳 |
| `wake.kick_factor` | `tturn.f:259` | $\mathtt{fw}$ |
| `csr.py` | `csrtrack.f`、`csroy.f` | K64 と照合済み |
| `touschek.py` | `tintrb.f` (IBS・Touschek) | (17.32) の型 (`piwinski_slice_rate`、v2 の既定) と K64 の `touckf` (k64) |

## 16. 使った条件

- WSPAC (確認 (b)): 20 MeV の電子 ($\gamma = 40.139$、$\beta = 0.99969$)、$N = 10^{10}$、$\sigma_z = 5$ mm、区間の長さ 0.3 m、$\sigma = 1$ mm (丸い)、$\sigma_x = 1.5$ mm・$\sigma_y = 0.5$ mm (楕円)、$z$ は $0$、$\pm3$〜$6$ mm、$x, y$ は $0.4$〜$2.5$ mm。壁の半径は 0 (K64 と同じ基準: 軸上で $\ln\frac{1+r}{2}$、丸いビームでは 0)。
- チューンシフト (§4.4): 0.5 GeV の電子、8 セル、周長 35.3 m、$N = 2\times10^{10}$、CAVI 0.2 MV・harmonic 20、RFSW・RAD・RADCOD、追跡は放射なしで、$d = 10^{-7}$ の試験粒子 4 本の 1 周の行列から $\cos$ の平均でチューン。
- ウェイク (確認 (c)): 1.7 GeV の電子、20000 個のガウス分布 ($\sigma_z = 5$ mm、種 5)、$N = 10^{10}$、$W_0 = 10^{12}$ V/C ($W_{0t} = 10^{13}$ V/C/m)、$\ell = 2, 5, 20$ mm。表は 4001 点 (0.05 mm 刻み、0〜0.2 m)。バンチ数 `nb` = 1。粗視化の粒子数依存 (§6.2) は同じ設定で、$n_p = 2500$〜160000、種 1〜3。
- 空間電荷の確認 (§7): 単位系は $\epsilon_0$ または $Q/4\pi\epsilon_0 = 1$。3 次元ガウス分布は $\sigma_x = 1$、$\sigma_y = 0.6$。箱は正方形、中心に丸いガウス分布。
- Touschek (§8): 運動量 $\lambda_1 = 4\times10^{-6}$、$\lambda_2 = 10^{-6}$ ($(mc)^2$)、$c = 1.2\times10^{-3}$ (モンテカルロ 400 万個)。係数の確認: 3 GeV の電子、$\sigma_x = 100\ \mu$m、$\sigma_y = 10\ \mu$m、$\sigma_z = 5$ mm、局所の角度の広がり $10^{-4}$・$3\times10^{-5}$、$N = 10^{10}$、$a = 0.02$、区間 1 m・周長 1 m。
- IBS (§9): 固有値は $p_0$ 単位の相対値 (1, 0.3, 0.1) など 4 組。サンプル 600 万個。
- CSR (§10): 単位 $Ne^2/(4\pi\epsilon_0)$、$R = \sigma = 1$。Haissinski (§11): $\mu_s = 0.04$、$\sigma_E = 10^{-3}$、$\sigma_{z0} = 3$ mm、$d = 4\times10^{-3}$、$\ell = 1$ mm、格子 0.15 mm・512 点、20000 粒子、3000 周。

## 17. 未確認・限界・K64 の疑い

**未確認**:
- SPAC・PSPAC: メッシュ上の離散化 (形状関数、`spkick.f` の円筒の Green 関数の離散化、`spch.c` の差分の次数)。導出は連続の式まで。
- WSPAC: $\sigma_z$ や $\delta$ が大きいときの粗視化、ビーム行列の自己無撞着な収束 (K64 は `Emittance[]` の平衡値で、空間電荷を入れた平衡は反復で求める。docs/09)、$z$ に比例する平均のずれ ($\Sigma_{15}/\Sigma_{55}$) を入れないことの影響、試験粒子の $\delta$ による力の変化 ($O(\delta/\gamma^2)$)。チューンシフトの $x$ の 0.9% の差の原因 (結合の影響の見積りは未確認)。
- ウェイク: 光学 (`WAKEOPT`)、複数バンチ (`nb > 1`)、実機のウェイク関数 (確認は人工的な指数関数だけ)、表が $z=0$ から始まるときの数値 (§6.2 の `else` 枝は読みだけ)。(17.17) の $\beta\to1$ の近似 ($\Delta\delta = \Delta E/(mc^2p_0)$、正しくは $/(\beta p_0)$)。
- Touschek: 相対論的な補正 (静止系の運動量が 1 に近い)、Born 近似の位相因子 (しきい値付近)、静止系の縦の運動量の広がり、バンチ内の $\delta$ の分布。`emit.n` の `TouschekLifetime` の絶対値の換算 (`touckl` 表から寿命へ)。K64 の `touckf` の定数 ($a$、$b$、$\varepsilon_E$) は当てはめで、導出していない。
- IBS: Coulomb 対数の定数 2 と $b_{\max}$・$b_{\min}$ の取り方、$h_0^4$ と $p_0^4$ の差、結合・分散がある場合の $P$ (`pl` の作り方)、ローレンツ変換 `trans1`・`trans2` の導出、`tintraconv` の収束。
- CSR: ダクトの遮蔽・過渡的なウェイクのインピーダンス (`CSR.n`。§10.5 で導いたのは真空中の場を進める演算子まで。源の項・初期の場・抵抗壁・境界の補正係数・インピーダンスの取り出しは未導出)、点電荷の放射場 (S0) の遅延ポテンシャルからの導出 (本章は (S0) を引用して、放射積分・スペクトル・因果律を導く)、`csroy.f` の安定性の解析 (作用角の格子の線形化)。
- Haissinski: 方程式の安定性、有限の $\mu_s$・$d$ の補正、強い結合での解の一意性。

**疑い (K64。ソースの読みと一部の数値)**:
- **WSPAC の縦の力の電位の基準**
  - **現状**: (`fu` は中心で $\ln\frac{1+r}{2}$。丸いビームで 0。`tintrb.f:440` の `dg = -(z-zc)/sigzsq*az*fu`。pysad v2 は K64 の基準を使う。gs で軸上の粒子の縦のキックが $-\frac{z}{\sigma_z^2}A\ln\frac{1+r}{2}$ と 1% で合う): 縦の空間電荷の主要項 ($\ln(b/\sigma)$ に比例する、壁の半径に依る項。(17.11)) が入らない。 pysad v2 は `WSPACRADIUS` で基準を壁の半径にできる。 **仕様か誤りか未決 (コードは変えない)**。
  - 理由: (1) K64 の WSPAC はダクトの半径を持たない「壁のない自由空間」の 2 次元ガウス分布のモデルで、自由空間の線電荷のポテンシャルは対数発散し、基準 (定数) が定義できない。 軸の電位に $\ln\frac{1+r}{2}$ を取るのは、その定数を決める 1 つの選択で、符号や式の誤りではない (横の位置に依る部分 $U(x_1, y_1) - U(0, 0)$ は、2 次元ポテンシャルの数値積分と絶対差 $2\times10^{-16}$ 以下で一致する: 確認 (b))。
  - (2) ただし、落ちる定数は大きい: 丸いガウス分布 (rms $\sigma$) で、軸の電位は壁 (半径 $b$) に対して $(\lambda/4\pi\varepsilon_0)\,[\ln(b^2/2\sigma^2) + \gamma_E + E_1(b^2/2\sigma^2)]$ ($\gamma_E$: オイラー定数。数値積分で確認)、軸から $\sigma$ までの電位差の $(\lambda/4\pi\varepsilon_0)\times0.444$ に対し、$b/\sigma = 10, 30, 100$ で 10 倍・15 倍・20 倍。 したがって、壁のあるリング・輸送路の縦の空間電荷 (縦のインピーダンスの空間電荷の項、ポテンシャルウェルのゆがみ) は WSPAC (k64) に入らない。
  - (3) K64 の作者の意図 (自由空間の横方向の力だけを使う、縦は補助) を示すものはヘルプにもソースのコメントにも無い。
  - (4) gs で、軸上 ($x = y = 0$) の粒子の縦のキックを測った (台本の `Do` の中の `WSPAC;` は効かないので、`Do` を使わず上から並べる): 軸上の粒子も縦のキックを受け、基準が軸上 0 でないことが分かった (上記)。 壁の半径を変える実験は、K64 に壁のパラメータが無いので gs ではできない。 pysad の k64 の WSPAC の追跡は未実装 (v2 が実装)。
  - 結論: **未決**。 解析は数値積分で確認済みの公式の範囲。
- **B127**: WSPAC の `twspace` が最後のスライスで `gammab(nlat+1) = 0` を読み、レンズが 8 倍強い (docs/09 に記載。v2 はこの誤りを入れない)。
- **B133**: WSPAC ON の CALC・CALC6D は入口以外の Twiss が NaN (gs で再現、原因は未調査。v2 は CALC6D と RFSW ON の CALC に空間電荷を入れた)。
- **B89〜B92・B98**: SPAC の力が $1/\gamma$ 倍に弱い (電場の $\gamma$ の抜け。gs での実測は docs/10 §9.7、本章では導出の係数 (17.23) と比べる形)、キック後の $p_x$ の二重の割り算、MULT の `RADIUS` の呼び出しの引数 (B91)、メッシュの整数の割り算、少数の粒子で落ちる (docs/10、docs/30。v2 は書き直し)。
- **B93〜B96**: PSPAC の既定で落ちる、線密度の配分、周の終わりのキックの欠落、static 変数 (docs/30)。
- **B97**: `tspac.f` の `tspac` は死んだコードで、係数 $1/(p_0(1+p^2)) = 1/(\beta\gamma\cdot\gamma^2)$ は $\beta$ が 1 つ足りない (呼ばれない)。
- **ウェイクの癖** (docs/13): (i) 追跡の表の最後の 1 行が使われない (`twxiwp` の `lwl0` は行数 − 1)、(ii) `tturn.f` で `dy = ROTATE` の代入、(iii) CAVI・MULT の分割で、wake の蹴りの合計が $(1.5n-0.5)/n$ 倍 (v2 は台形の重みで合計 1)、(iv) `txwdefslice` の配列の外への書き込みの可能性。
- **B162**: Touschek の損失率の式 `touckf` は平坦ビームの極限 (§8.4。導出で確認) で、2 方向の運動量の広がりがある場合は適用外 (誤りというより近似。v2 は (17.32) の型が既定)。
- **IBS の $h_0^4$**: 導出は $p_0^4 = (\beta\gamma)^4$ (§9.3)。電子では差が無視できる。疑いとして記録するだけで、K64 の意図は未確認。

## 付録 A. ヘルプの記述・K64 との違い

| 箇所 | 内容 |
|---|---|
| `WSPAC` のフラグの説明 | **原文で確認**: 「strong-weak モード。ビームの大きさは `EMIT` + `CODPLOT` で。ガウス分布を仮定、`PBUNCH`」。`SELFCOD` の説明 (力の中心を粒子の重心にするか閉軌道にするか)。`PSPAC` は PIC で、`SPAC`・`WSPAC` と別物 (ヘルプの注意書き)。 |
| `LWAKE`・`TWAKE`・`WAKEOPT` | **原文で確認**: 縦ウェイクつきの光学、TRPT の下で WAKEOPT が有効。`WakeFunction` は TRPT + INS + (TWAKE or LWAKE) のときだけ有効、追跡は `TrackParticles` だけ。 |
| `INTRA`・`MINCOUP`・`TouschekLifetime` | **原文で確認**: `MINCOUP` の式 $\varepsilon_{x,y} = \max[\varepsilon^0_{x,y}, \mathtt{MINCOUP}(\varepsilon^0_x+\varepsilon^0_y)]$、`TouschekLifetime[nx, ny, nz]` の 3 通りの使い方。 |
| ヘルプに無いもの | (17.1)〜(17.49)、IBS・Touschek・CSR・定常分布の方程式の式。ウェイク関数の符号の約束 (`dz` = 源 − 試験粒子)、`fw` の規格化は K64 のソースから。 |

**参考にした標準的な文献 (書名)**: 『Handbook of Accelerator Physics and Engineering』(空間電荷、ウェイク、Touschek 効果、バンチ内散乱、CSR の項目)、『Classical Electrodynamics』(Lorentz 変換、シンクロトロン放射のスペクトル、静電場)。本章の式は、これらの標準の結果を出発点として、本章で導出・数値確認したもので、文献の式との行ごとの照合は行っていない。

## 付録 B. この章で使う Fortran の変数名

SAD の変数名の注釈の規約は [01_variables_and_conventions.md](01_variables_and_conventions.md) §8。

| Fortran の名前 | 式・意味 | 定義の場所 | pysad での名前 |
|---|---|---|---|
| `pbunch` | $N$ (バンチあたりの粒子数) | `tmacro` (`PBUNCH`) | `PBUNCH` |
| `rclassic` | $r_e$ | `tmacro` | `ELRADI` |
| `gammab(l)` | 要素 $l$ の入口の $\beta\gamma$ (局所の設計運動量) | `ffs_pointer` | |
| `p1`、`h1` | $\beta\gamma(1+\delta)$、$\gamma$ | `twspac`、`twspace` | `p1`、`_p2h(p1)` |
| `f` | $N r_eL/(p_1^2h_1\sqrt{2\pi\sigma_z^2})$ | `twspac` | `f` |
| `az` | $A(z) = f\,e^{-(z-z_c)^2/2\sigma_z^2}$ | `twspac` | `az` |
| `xx1`、`yy1`、`xy1` | $z$ を固定した横の分散 (17.6) | `twspac` | |
| `c1`、`s1` | 主軸の回転 $\cos\theta$、$\sin\theta$ | `twspac` | `c1`、`s1` |
| `sigx`、`sigy` | 主軸の $\sigma_x$、$\sigma_y$ (17.7) | `twspac` | `sg1`、`sg2` |
| `fx`、`fy`、`fu` | $\nabla U$ と $U$ | `twspfu` | |
| `dg` | $\Delta\delta$ ((17.9) で $U_{\rm ref}=0$) | `twspac` | |
| `selfcod` | 力の中心: 重心 (真) か閉軌道 (偽) | `ffs_flag` (`SELFCOD`) | `selfcod` |
| `wakel(2,*)`、`waket(2,*)` | 縦・横のウェイク関数の表 (z, w) | `ffs_wake` | `wl`、`wt` |
| `lwl`、`lwt` | 表の行数 − 1 (追跡で使う行数) | `txwake` | |
| `itab(np)`、`izs(np)` | $z$ の昇順の並び、切片の番号 | `txwake`、`txwdefslice` | `itab`、`izs` |
| `ws`、`xs`、`ys`、`zs` | 切片の粒子数、座標の和、重心 | `txwake` | |
| `wz`、`wx`、`wy` | 切片 $n$ が受ける和 (17.20) | `txwake` | |
| `fw`、`fwp` | (17.21) の係数 | `tturn.f:259`、`txwake` | `fw` |
| `zw0l`、`zw0t` | 表の最初の $z$ と 0 の小さい方 (自己項の判定) | `txwake` | |
| `dzwr`、`dzlim` | バンチの幅、再整列の閾値 ($10^{-5}$) | `wakez` | `DZLIM` |
| `touckf(x)` | $H(\varepsilon)$ の当てはめ (17.33) | `tintrb.f:6-19` | `touschek_f` |
| `tf`、`ptrans`、`vol` | $1/(V^*\lambda_1^{3/2})$ の係数、運動量の広がり、$V^*$ | `tintrb` | |
| `eig`、`pl`、`r` | 運動量の共分散の固有値、行列、固有ベクトル (17.36) | `tintrb` | |
| `bmax`、`bmin`、`ci`、`cintrb` | Coulomb 対数の上下限、拡散行列の係数 | `tintrb`、`temit.f:801` | |
| `fintrbu(u,a1,a2)` | 角度積分の被積分関数 | `tintrb.f` | `fintrbu` |
| `aw`、`inten`、`ndiv`、`r56`、`r65` | CSR のキックの強さ、分割数、$r_{56}$、$r_{65}$ | `csrtrack.f`、`CSR.n` | `aw`、`ndiv` |
| `rbody(i)` | SAD の実数リスト (`sad_rlist`) の本体の $i$ 番目。`csrtrack` の引数のリストは `kll%rbody(1..9)` = ($dz$ = 格子の間隔、`ndiv`、`inten`、$r_{56}$、$r_{65}$、`frf`、`phirf`、`damp`、`sigmae`)。`tfcsrhaissin` は `rbody(1..4)` = ($dz$、`inten`、$r_{65}$、$\sigma_z$) | `csrtrack.f:33-41`、`:104-107` | |
| `zi(i)`、`wi(i)` | `zl` (インピーダンス。FFT の並びで (実部, 虚部) が交互に入る) から作る配列: `zi(i) = zl(i+1)/ak`、`zi(i+1) = -zl(i)/ak` ($ak = dk(i-1)$、$dk = \pi/(dz\,nr)$。$k$ で割る = 虚部と実部を入れ替えて積分に当たる形)。`wi = zi/nr/dz` を逆 FFT した配列は、Newton 法のヤコビアン $g_{km}$ の畳み込みの核 (§11.2)。意味の導出は §11.2 の範囲 | `csrtrack.f:163-170` | |
| `trans1(6,6)` | `tintrb` の、要素の入口からスライスの中心 (長さ `alx = al/2 - al1`) までのドリフトの 6×6 行列。`ale = alx/pzi`、`alz = ale/pzi²`、`trans1(1,2) = ale+pxi²·alz`、`trans1(1,4) = pxi·pyi·alz`、`trans1(1,6) = -pxi·alz·pr`、`trans1(5,6) = h0/hi³·alx+s·alz` ($pzi$ = 縦運動量、`pxi`・`pyi` = 閉軌道の傾き) | `tintrb.f:64-77` | |
| `trans2(6,6)` | `tintrb` の作業用の 6×6 行列で、3 通りに使われる: (i) WSPAC で $T_1^{-1}\,T_{\rm sp}\,T_1$ (スライス中心で作ったレンズ行列を入口に戻す、`:87`)、(ii) INTRA の入口で、位置・運動量を `a = p0²/(h+1)`、`b = a/h` の式で変える線形の座標変換 (`:102-125`。導出は §17 の未確認)、(iii) 拡散行列を入口に戻す $T_1^{-1}$ (`:229`) | `tintrb.f` | |
| `bm`、`bn` | `bm` = 位置の 3×3 共分散の最小固有値の平方根 (最小のビームの大きさ)、`bn` = $(V^*/N)^{1/3}$ (粒子間の距離)。$b_{\max} = \min(bm,bn)$ (§9.2) | `tintrb.f:138`、`:222` | |
| `vol1`、`pvol` | `vol1` = 位置の 3×3 共分散の固有値の積の平方根 ($= \sqrt{\det\Sigma_{xx}}$。$V^* = (4\pi)^{3/2}\mathtt{vol1}$)、`pvol` = 運動量の条件付き共分散 `pl` の固有値の積の平方根 ($= \sqrt{\lambda_1\lambda_2\lambda_3}$) | `tintrb.f:136`、`:172` | |
| `taurdx`、`taurdy`、`taurdz` | $x$・$y$・$z$ の放射減衰時間 (`taurdx = -2π/ω0/cd(1)` の形。`cd` は減衰の量で、読んだのは代入だけ。K64 は `max(taurd)` を $b_{\min}$ の式 (§9.2) に使う) | `temit.f:341`、`tintrb.f:227` | |
| `cintrb` | IBS の拡散行列の定数 $r_e^2N/(4\pi)$ (`pbunch` を含む)。`ci = cintrb·al·ln(2 b_max/b_min)/vol1/pvol/h0⁴` (§9.3) | `temit.f:801`、`tintrb.f:231` | |
| `touckl(i)` | 運動量アクセプタンス $\delta_i = (i+1)\times2\times10^{-3}$ ($i = 1\ldots120$、`ntouckl`) ごとの Touschek 損失率 (要素ごとの `touckf(aez/eztrans)·tf` を 1 周で足した値。`temit.f` で `tf` を掛けて率にする) | `tintrb.f:181-185`、`temit.f:655-667` | |
| `toucke(i,ll)` | `touckl` を要素 `ll` ごとに分けたもの (同じ式) | `tintrb.f:185` | |
| `touckm(j,i,1..2)` | 縦の振幅 $j$ と横の振幅 $i$ の組ごとの損失率。第 3 添字 1 は $x$、2 は $y$ ($aexz = 1/(e_{x,\rm trans}/a_{x0}+e_{z,\rm trans}/a_{z0})$ を `touckf` に入れる) | `tintrb.f:186-196` | |
