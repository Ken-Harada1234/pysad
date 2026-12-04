# 13. 放射: kinematical method

**この章で分かること**: SAD の放射 (追跡の `tradk`、CALC の `tradke`) が、要素の種類に依らず、粒子の向きの変化から曲率半径を決めて古典の放射の式を使う「kinematical method」であること。(1) 曲げ角 $\phi$ と曲率半径 $\rho_r$ の定義 (ヘルプ)、(2) 光子数 $N_\gamma$・臨界エネルギー $u_c$・平均損失・分散の古典の式と、K64 の定数 `anrad`・`cuc`・`cave`・`cuu` の対応、(3) 1 要素の分割 ($N_\gamma \lesssim 1$)、(4) 放射による運動量の縮み、横運動量・位置・$z$・$dv$ の更新、(5) FLUC のポアソン過程と乱数 `drndsr`、(6) CALC の減衰 $D$ と励起 $B$ (`tradke`)、RADCOD、(7) 放射積分。平衡エミッタンスは [14_emittance.md](14_emittance.md)。

**前提**: [01_variables_and_conventions.md](01_variables_and_conventions.md) ($p$、$\delta$、$dv$)、[10_cavity.md](10_cavity.md) ($z$ の更新で時間を保つ)。

**読む順**: §1 (結論) → §3 (古典の式) → §4 (追跡 1 スライス) → §6 (CALC の励起)。

## 要約と目次

**この章で分かること**

- 何を導くか: SAD の放射 (追跡の `tradk`、CALC の `tradke`) が、要素の種類によらず、粒子の向きの変化から曲げ角 $\phi$ と曲率半径 $\rho_r$ を決めて古典の放射の式を使う kinematical method であること。光子数・臨界エネルギー・平均損失・分散、1 スライスの更新、CALC の励起と減衰。
- 主な結果: スペクトルの積分 (13.1) と、光子 1 個の平均・2 次モーメント $8/(15\sqrt3)$・$11/27$ (13.2)。光子の発生率 $N_\gamma = \tfrac{5}{2\sqrt3}\alpha\gamma\phi$ (13.3)。平均と分散 $N_\gamma\langle u\rangle$・$N_\gamma\langle u^2\rangle$ (13.4)。横運動量・位置の補正 (13.5)・(13.6)。励起の 2 次モーメント (13.7)。リングの $U_0$ (13.8)。
- 対応するコード: Fortran は `tradk1`・`tradkf1`・`drndsr` (追跡)、`tradke` (CALC の減衰 $D$・励起 $B$。記号は 14 章と同じ)、`tfsetparam.f` の定数 (`anrad`・`cuc`)、`photons.f` の `cave`・`cuu`。pysad は `track6._tradk1`・`_tradkf1`・`emit6d`・`radint.compute` ([§8](#8-fortran-の対応))。
- 確かめ方: sympy・mpmath (メリン変換、連鎖律)、数値積分・ODE、追跡の統計 (FLUC ON の分散、薄い偏向磁石の共分散、厚い偏向磁石 1 台とリング 1 周の共分散)、ソースの読み。gs との比較は、§4.9 の光子数の打ち切りと、§6.4 の 1 周の追跡の共分散。
- K64 の誤り・疑い: `tradke` の `ddpx` の符号が追跡と逆 (B111、v2 は修正)。`tradke` の微分の 4 点 (B138) と SOL 内の `dbeam(8)` の添字 (B39) は誤りとして記載されている (B138 は (2)(4) だけを連鎖律で確認し、(1)(3) は docs/30 の記述による)。`tradk1` の $dv$ の分母が 01 章 (1.9) と違うこと (疑い。B 番号なし、gs 未確認)。K64 の追跡が、勾配つきの偏向磁石の中で出た光子で横の運動を励起しないこと (B76 の帰結、§6.4。v2 は修正)。`Emittance[]` の励起が刻みの 1 次であること (誤りではなく刻みの粗さ。§6.4)。付録の表と同じ ([付録 B](#付録-b-k64-の実装の癖疑い-別枠)、[付録 A](#付録-a-ヘルプの記述k64-との違い) はヘルプとの照合)。

**導出の流れ**

1. [§1 結論](#1-結論)、[§2 記号と単位](#2-記号と単位): kinematical method の要約と、`anrad`・`cuc`・`cave`・`cuu` などの定数の対応。
2. [§3 古典の式](#3-古典の式):
   - [§3.1 臨界エネルギーと光子数](#31-臨界エネルギーと光子数): Liénard のパワーの式とスペクトルの形を出発点に (導出は同じ節と 17 章 §10.1)、(13.1) を Gamma 関数で導き、(13.2)・(13.3) を得る。
   - [§3.2 平均損失と分散](#32-平均損失と分散): ポアソン過程の全分散の法則で (13.4) を導く。
3. [§4 追跡](#4-追跡-tradk1tradktradkf1):
   - [§4.1 1 スライスの流れ (FLUC OFF)](#41-1-スライスの流れ-fluc-off-tradk1): `tradk1` の手順と、$dv$ の式の疑い。
   - [§4.2 $dg = -de/(1+2de)$](#42-dg---de12de): 連続過程の解 $(1+3de)^{-1/3} - 1$ と 2 次まで一致することを示す。
   - [§4.3 横運動量の補正と位置の補正](#43-横運動量の補正--tfrac12dp_xdg-と位置の補正-al3): (13.5) から (13.6) を出す。
   - [§4.4 どんな要素でも同じ式](#44-どんな要素でも同じ式): ずれた四極で確認する。
   - [§4.5 FLUC](#45-fluc-tradktradkf1): ポアソン分布の抽選と `drndsr`。規格化定数 $3/(5\pi)$。
   - [§4.6 分割: $N_\gamma \lesssim 1$](#46-分割-n_gamma-lesssim-1): 偏向磁石の分割数の式。
   - [§4.7 フリンジ F1 のある磁石の放射](#47-フリンジ-f1-のある磁石の放射-線形の立ち上がりの模型): 線形の立ち上がりの積分 (13.6a)、BEND の損失 (13.6b)、リングの $U_0$・$\sigma_E$ (13.6c)。K64 の `Emittance[]` の出口の断片の誤り (B343。v2 は修正) と、QUAD の F1 (B344)。
   - [§4.8 端の角のある偏向磁石](#48-端の角のある偏向磁石-磁場の中の行路と減衰分配の端の項): $I_4$ の端の項 (13.6d) と減衰分配 (13.6e)。K64 の `Emittance[]` が端の項を 2 倍に数えること (B75) と、v2 の確認。
   - [§4.9 FLUC の光子数の抽出の打ち切り](#49-fluc-の光子数の抽出の打ち切り-平均の損失と励起の偏り): 切り詰めたポアソン分布の光子数 (13.6f)、平均 (13.6g) と分散 (13.6h) の不足。K64 の追跡は、期待光子数の小さいスライスで損失が $N/2$、励起が $0.73N$ 小さい (B347。v2 は打ち切らない)。
4. [§5 運動量の縮みと RADCOD](#5-運動量の縮みと-radcod): 概要のみ。
5. [§6 CALC の励起 (`tradke`)](#6-calc-の励起-tradke-d-と-b):
   - [§6.1 平均損失](#61-平均損失): 追跡との違い。
   - [§6.2 励起](#62-励起-deedbeam): 独立性の仮定から (13.7) を導き、`dbeam` と対応させる。
   - [§6.3 減衰: 連鎖律](#63-減衰-d-連鎖律): $d(dg)$ を連鎖律で作り、B138 の 4 点を示す。
   - [§6.4 厚い偏向磁石 1 台の励起の行列](#64-厚い偏向磁石-1-台の励起の行列-閉じた式と刻みの偏りと追跡の統計): 光子 1 個のあとの軌道 (13.7a)(13.7b) を一様な放射で積分して、励起の行列の閉じた式 (13.7d) を出す。`Emittance[]` の経路の刻みの 1 次の偏り (13.7e) と、リング 1 周での打ち消し (13.7f)、追跡の統計との比較 (偏向磁石 1 台とリング 1 周)。K64 の追跡が、勾配つきの偏向磁石の中で横の運動を励起しないこと (B76)。K64 の乱数の周期 ($2^{30}$) による統計の精度の上限。追跡の 1 周の写像から出した減衰率と、K64 の追跡で作る平衡のエミッタンス。
6. [§7 放射積分](#7-放射積分-radint): (13.8)。
7. [§8 Fortran の対応](#8-fortran-の対応)、[§9 確認スクリプト](#9-確認スクリプト)、[§10 未確認・限界・使った条件](#10-未確認限界使った条件)。

式の連鎖: (13.1) → (13.2) → (13.3) → (13.4)。追跡の補正は (13.5) → (13.6)。フリンジ F1 の放射は (13.6a) → (13.6b)・(13.6c)。端の角は (13.6d) → (13.6e)。CALC は (13.4) → (13.7)。厚い偏向磁石 1 台の励起は (13.7a) → (13.7b) → (13.7c) → (13.7d)、刻みの偏りは (13.7e) → (13.7f)。

**読み方**: 先に [01_variables_and_conventions.md](01_variables_and_conventions.md) ($p$・$\delta$・$dv$、§8 の変数名の規約) と [10_cavity.md](10_cavity.md) ($z$ の更新で時間を保つ)。まず §1 → §3 → §4 → §6 を追えばよい。§3.1 の Gamma 関数による計算、§6.3 の微分の細部、付録 C の変数表は飛ばしてよい。平衡エミッタンスは [14_emittance.md](14_emittance.md)。

**未確認・限界の所在**: [§10 未確認・限界・使った条件](#10-未確認限界使った条件) (分割数の第 2 項、(13.7) の集団の広がりとソレノイドの項、`tr1` の各成分、3 GeV 以外のエネルギー、§6.4 の確認の範囲)。

## 1. 結論

- **kinematical method** (ヘルプ): 区間 (1, 2) で粒子の向き $\bm q = (p_x, p_y, p_z)/p$ が $\bm q_1 \to \bm q_2$ に変わったとき、一様な曲げと仮定して $\sin|\phi| = |\bm q_2 \times \bm q_1|$、$\rho_r = (L_{12} - z_2 + z_1)/|\phi|$ ($L_{12}$ は区間の名目の長さ、$z$ は経路の遅れ)。要素の種類 (多極、ソレノイド、フリンジ、電場でも) を問わず、同じ 1 つのルーチンで扱える。
- **古典の式** ($\gamma$: ローレンツ因子、$\lambda_C = \hbar/mc$ 換算コンプトン波長、$\alpha$ 微細構造定数): 臨界エネルギー $u_c = \tfrac32\lambda_C\,mc^2\gamma^3/\rho$、1 区間の光子数 $N_\gamma = \tfrac{5}{2\sqrt3}\alpha\gamma\phi$、平均エネルギー $\langle u\rangle = \tfrac{8}{15\sqrt3}u_c$、$\langle u^2\rangle = \tfrac{11}{27}u_c^2$。K64 の定数は `cuc` $= 1.5\lambda_C$ (単位 m)、`anrad` $= 5\alpha/(2\sqrt3)$、`cave` $= 8/(15\sqrt3)$、`cuu` $= 11/27$ (数値で確認した)。
- **確認** ([rad_01_kinematical.out.txt](outputs/rad_01_kinematical.out.txt)): 3 GeV の電子、偏向磁石 1 台 (ANGLE = $2\pi/16$、$L = 1.2$ m、$\rho = 3.056$ m、$u_c = 19.6$ keV、$N_\gamma = 24.3$) の追跡で、平均損失は $4.8850\times10^{-5}$ ($\delta$。古典の $\tfrac23 r_emc^2\gamma^4\theta/\rho$ は $4.8852\times10^{-5}$、差 $5\times10^{-5}$)。FLUC ON の標準偏差は $2.046\times10^{-5}$ (理論 $\sqrt{N_\gamma\cdot11/27}\,u_c = 2.055\times10^{-5}$。標本誤差 $10^{-7}$)。軸からずれた四極でも同じ式で $0.99993$ 倍 (§4.4)。16 台の和は $U_0 = 2.3448$ MeV で、$C_\gamma E^4 I_2/2\pi = 2.3449$ MeV。
- **1 スライスの運動量・位置の更新** (`tradk1`): 平均損失 $de = \mathtt{cave}\,N_\gamma\,u_c$、$dg = -de/(1+2de)$、$p_x \mathrel{+}= -\tfrac12 dp_x\,dg$、$x \mathrel{+}= (-\tfrac12dp_x\,dg)\,al/3$ ($dp_x$ はスライス内の $p_x$ の変化)。後ろの 2 式 (1/2 と 1/3) は、スライス内で一様に放射する連続過程の積分から導かれる (数値積分で確認、§4.3)。$dg$ の式は、曲率半径一定のときの連続過程の解 $(1 + 3de)^{-1/3} - 1$ と 2 次まで一致する (§4.2)。$dv$ の式は K64 では 01 章 (1.9) と分母の第 2 項が違い、低エネルギーで 1 に比べて小さくない差になる (§4.1 項目 5、付録 B)。CALC の `tradke` は追跡と式が一部違い、K64 の `tradke` そのままでは物理的に正しくない箇所がある (§6、付録 B)。

## 2. 記号と単位

| 量 | 意味 | K64 の Fortran の変数 | pysad |
|---|---|---|---|
| $\bm q$ | 運動量の向き | `ppx ppy ppz` (外積の成分)、`px py` | `track6._tradk1` |
| $\phi$ (`theta`) | 曲げ角。$\sin\phi$ = `ppa` $= |\bm q_1\times\bm q_2|$ | `theta = asinz(ppa)` | |
| $\rho_r$ | 曲率半径。`rho = al1/theta` | `al1 = al - z + zr00` (区間の長さ $-$ $z$ の変化) | |
| $N_\gamma$ | 区間の光子数の期待値 | `anp = anrad*h1*theta` | |
| $u_c$ | 臨界エネルギー ($p_0c$ 単位) | `uc = cuc*h1**3/p0/rho`、または `uct = cuc*h1**3/p0/al1`、`uc = uct*theta` | |
| $\gamma$ | | `h1 = p2h(p)`、`p = p0*pr` | |
| `anrad` | $\tfrac{5}{2\sqrt3}\,r_c/\lambda_C = \tfrac{5}{2\sqrt3}\alpha$ | `tfsetparam.f`: `anrad = 5/2/sqrt(3)*rcratio`、`rcratio` = $r_e/(\hbar c/mc^2) = \alpha$ | |
| `cuc` | $\tfrac32 r_e/\mathtt{rcratio} = \tfrac32\lambda_C$ | `tfsetparam.f` | |
| `cave`・`cuu` | $\langle u\rangle/u_c$、$\langle u^2\rangle/u_c^2$ | `photons.f:381`: `cave = 8/15/sqrt(3)`、`cuu = 11/27` | |
| `gmin` | $g$ の下限 | `-0.999999` | |
| `urad` | $\tfrac32\lambda_C/p_0$ ($= \mathtt{cuc}/p_0$。$u_c/(p_0c) = \mathtt{urad}\,\gamma^3/\rho$ の係数。符号は電荷) | `tfsetparam.f:118` (`urad = sign(1.5d0*hp*cveloc/p0/amass/e, charge)`。$hp\,c/(\mathtt{amass}\,e) = \lambda_C$) | 未確認 |
| `erad` | $\tfrac{55}{24\sqrt3}\,\mathtt{urad} = (\mathtt{cuu}/\mathtt{cave})\,\mathtt{urad}$ ($\langle u^2\rangle/\langle u\rangle$ の係数。$\tfrac{11}{27}\cdot\tfrac{15\sqrt3}{8} = \tfrac{55\sqrt3}{72} = \tfrac{55}{24\sqrt3}$ で確認) | `tfsetparam.f:119` | 未確認 (本章の経路では使わない) |
| `crad` | $r_{\rm classic}(c/\mathtt{amass})^2/p_0/1.5$ (符号は電荷。§4.6 の分割数の第 2 項に入る) | `tfsetparam.f:117` | 未確認 (単位の計算は §4.6 のとおり未了) |

## 3. 古典の式

### 3.1 臨界エネルギーと光子数

**引用の範囲**: この節の出発点のうち、(i) 相対論的 Larmor の式 (Liénard の結果) $P = \tfrac23\,\dfrac{e^2}{4\pi\varepsilon_0c^3}\,\gamma^6\bigl[\bm a^2 - (\bm v\times\bm a)^2/c^2\bigr]$ と、(ii) 円運動の放射スペクトルの形 $dP/du \propto F(u/u_c)$、$F(\xi) = \xi\int_\xi^\infty K_{5/3}(t)\,dt$ ($K_{5/3}$ は変形ベッセル関数)、臨界エネルギー $u_c = \tfrac32\hbar c\gamma^3/\rho$ は、標準の結果 (電磁気学の標準的な教科書のシンクロトロン放射の章) で、**この節では出発点として使う**。導出は別の場所にある: (i) はすぐ下の「Liénard の式の導き方」、(ii) は [17 章 §10.1](17_collective.md) ((S1) の導き方、段 1〜段 5、(17.37)。$u = \hbar\omega$、$u_c = \hbar\omega_c$、$\omega_c = 3\gamma^3c/(2\rho)$ で、(17.37) の $P_\omega\,d\omega$ が下の $(dP/du)\,du$ と同じもの)。どちらも、加速する点電荷の放射場 (17 章の (S0)) だけを引用として残す。この節で導くのは、この 2 つから先 (パワーの具体形、スペクトルの規格化、光子数、各モーメント) である。

**Liénard の式の導き方** ((i) の式)。

1. **遅い電荷の放射 (Larmor の式)**。17 章の (S0) で $\beta\to0$ とすると $\vec E = \dfrac{e}{4\pi\varepsilon_0c}\dfrac{\hat n\times(\hat n\times\dot{\vec\beta})}{R_d}$。$\hat n$ と $\dot{\vec\beta}$ のなす角を $\Theta$ とすると $|\hat n\times(\hat n\times\dot{\vec\beta})| = \dot\beta\sin\Theta$ なので、単位立体角あたりのパワーは $\varepsilon_0c|R_d\vec E|^2 = \dfrac{e^2\dot\beta^2}{16\pi^2\varepsilon_0c}\sin^2\Theta$。全立体角で積分する: $\int\sin^2\Theta\,d\Omega = 2\pi\int_0^\pi\sin^3\Theta\,d\Theta = \dfrac{8\pi}3$。$a = c\dot\beta$ として
   $$P = \frac{e^2\dot\beta^2}{6\pi\varepsilon_0c} = \frac23\,\frac{e^2}{4\pi\varepsilon_0c^3}\,a^2\qquad(\text{粒子がほぼ静止している系})$$
2. **$P$ は系によらない**。粒子が瞬間に静止している系では、放射は前後対称 ($\sin^2\Theta$) に出るので、放射が持ち去る運動量の合計は 0。このとき、放射のエネルギー $dW'$ を実験室系で見ると $dW = \gamma\,dW'$、その間の時間も $dt = \gamma\,dt'$ (時間の遅れ) で、$P = dW/dt = dW'/dt'$ は同じ値になる。
3. **静止系の加速度を、系によらない形で書く**。固有時 $\tau$ ($dt = \gamma\,d\tau$) を使った量 $\left(\dfrac{d\vec p}{d\tau}\right)^2-\dfrac1{c^2}\left(\dfrac{dE}{d\tau}\right)^2$ は Lorentz 変換で変わらない (4 元運動量の変化の「長さ」)。静止系では $dE/d\tau = 0$、$d\vec p/d\tau = m\vec a'$ なので、この量は $m^2a'^2$。したがって、どの系でも $P = \dfrac23\dfrac{e^2}{4\pi\varepsilon_0c^3}\cdot\dfrac1{m^2}\left[\left(\dfrac{d\vec p}{d\tau}\right)^2-\dfrac1{c^2}\left(\dfrac{dE}{d\tau}\right)^2\right]$。
4. **実験室系で計算する**。$\vec p = \gamma m\vec v$、$E = \gamma mc^2$、$\dot\gamma = \gamma^3(\vec v\cdot\vec a)/c^2$ ($\gamma = (1-v^2/c^2)^{-1/2}$ の時間微分) から
   $$\frac{d\vec p}{d\tau} = \gamma m\left[\gamma\vec a+\gamma^3\frac{(\vec v\cdot\vec a)}{c^2}\vec v\right],\qquad\frac{dE}{d\tau} = \gamma\,mc^2\,\gamma^3\frac{(\vec v\cdot\vec a)}{c^2}$$
   2 乗して引くと、$(\vec v\cdot\vec a)^2$ の項は $2\gamma^6/c^2+\gamma^8v^2/c^4-\gamma^8/c^2 = 2\gamma^6/c^2-\gamma^8(1-\beta^2)/c^2 = \gamma^6/c^2$ にまとまり、
   $$\left(\frac{d\vec p}{d\tau}\right)^2-\frac1{c^2}\left(\frac{dE}{d\tau}\right)^2 = m^2\gamma^4\left[a^2+\gamma^2\frac{(\vec v\cdot\vec a)^2}{c^2}\right] = m^2\gamma^6\left[a^2-\frac{(\vec v\times\vec a)^2}{c^2}\right]$$
   (最後の等号: $(\vec v\times\vec a)^2 = v^2a^2-(\vec v\cdot\vec a)^2$ から $a^2-(\vec v\times\vec a)^2/c^2 = a^2/\gamma^2+(\vec v\cdot\vec a)^2/c^2$。) 手順 3 に入れると (i) の式になる (sympy で確認: [coll_10_sr_spectrum_steps.out.txt](outputs/coll_10_sr_spectrum_steps.out.txt) (b))。

**なぜ $\gamma^3$ か (臨界エネルギーの大きさの理由)**。$u_c$ の式の導出は 17 章 §10.1 にある。式を追う前に、$\gamma^3$ がどこから来るかを次の 4 段で見ておく。

1. 相対論的な粒子の放射は、進行方向のまわりの開き角 $\sim1/\gamma$ の細い円錐に集まる (粒子の静止系でほぼ等方な放射を、実験室系に移すと前方に絞られる)。
2. 半径 $\rho$ の円軌道を回る粒子の円錐が、決まった方向の観測者を掃くのは、粒子が角度 $\sim2/\gamma$ だけ回る間、つまり粒子の側の時間で $\Delta t'\sim2\rho/(\gamma c)$ の間だけである。
3. この間、粒子は自分が出した光のすぐ後ろを速さ $v\simeq c$ で追いかける。パルスの先頭が出てから末尾が出るまでに、先頭の光は $c\,\Delta t'$ 進み、粒子は $v\,\Delta t'$ 進むので、パルスの長さは $(c-v)\Delta t'$、観測者の時間では $\Delta t=(1-\beta)\Delta t'\simeq\Delta t'/(2\gamma^2)$ に縮む ($1-\beta=(1-\beta^2)/(1+\beta)\simeq1/(2\gamma^2)$)。
4. したがって $\Delta t\sim\rho/(\gamma^3c)$。長さ $\Delta t$ のパルスは、角周波数 $\omega\sim1/\Delta t\sim\gamma^3c/\rho$ までの成分を持つ。光子のエネルギーにすると $\hbar\omega\sim\hbar c\gamma^3/\rho$ で、これに係数 $\tfrac32$ を付けたものが $u_c$ である。

つまり $\gamma^3$ は、「円錐の開き $1/\gamma$」(手順 2) と「パルスの短縮 $1/\gamma^2$」(手順 3) の積から来る。

**パワー**。向心加速度は速度に垂直 ($\bm a\perp\bm v$) なので $|\bm v\times\bm a| = va$:

$$
\begin{aligned}
P &= \tfrac23\,k\,\gamma^6\Bigl[a^2 - \frac{v^2a^2}{c^2}\Bigr] && (k = e^2/4\pi\varepsilon_0c^3)\\
&= \tfrac23\,k\,\gamma^6a^2\,(1 - \beta^2) = \tfrac23\,k\,\gamma^4a^2 && (1 - \beta^2 = 1/\gamma^2)\\
&= \tfrac23\,k\,\gamma^4\,\frac{\beta^4c^4}{\rho^2} && (a = v^2/\rho = \beta^2c^2/\rho)\\
&= \tfrac23\,r_emc^2\,\gamma^4\beta^4\,\frac{c}{\rho^2} \simeq \tfrac23\,r_emc^2\,\frac{\gamma^4c}{\rho^2} && (k = r_emc^2/c^3,\ \beta\to1)
\end{aligned}
$$

(1 行目から 2 行目: $\gamma^6\cdot\gamma^{-2}$。3 行目: $r_e = e^2/4\pi\varepsilon_0mc^2$ より $k\,c^4 = r_emc^2\,c$。sympy で同じ式になることを確認した: [rad_03_gaps.out.txt](outputs/rad_03_gaps.out.txt) (b)。) スペクトルは、この $P$ で規格化した形で書く:

$$
\frac{dP}{du} = \frac{P}{u_c}\,\frac{9\sqrt3}{8\pi}\,F(u/u_c)
$$

**規格化の確認**: $\xi = u/u_c$ とおくと $\displaystyle\int_0^\infty\frac{dP}{du}\,du = P\,\frac{9\sqrt3}{8\pi}\int_0^\infty F(\xi)\,d\xi = P\cdot\frac{9\sqrt3}{8\pi}\cdot\frac{8\pi}{9\sqrt3} = P$ (下の (13.1) の第 1 式。数値: $\tfrac{9\sqrt3}{8\pi}\int F\,d\xi = 1.0000000000$、rad_03 (b))。つまり係数 $9\sqrt3/8\pi$ は「全エネルギーが $P$」という条件から決まる。$F$ の積分は

$$
\int_0^\infty F\,d\xi = \frac{8\pi}{9\sqrt3},\qquad
\int_0^\infty\frac{F}{\xi}\,d\xi = \frac{5\pi}{3},\qquad
\int_0^\infty \xi F\,d\xi = \frac{55\pi}{81}
\tag{13.1}
$$

(数値積分で $1.61226610$、$5.23598776$、$2.13318020$。右辺と 8 桁で一致。)

**(13.1) の導出**。$G(\xi) = \int_\xi^\infty K_{5/3}(t)\,dt$ とおくと $F = \xi G$。部分積分で $\int_0^\infty\xi^{s-1}G\,d\xi = \bigl[\xi^sG/s\bigr]_0^\infty + \dfrac1s\int_0^\infty\xi^sK_{5/3}(\xi)\,d\xi = \dfrac1s\int_0^\infty t^sK_{5/3}(t)\,dt$ (境界項は、$\xi \to \infty$ で $G$ が指数的に減るので 0、$\xi \to 0$ では $K_{5/3}(t) \sim t^{-5/3}$ から $G \sim \xi^{-2/3}$ で、$\xi^sG \sim \xi^{s-2/3} \to 0$ ($s = \mu + 2 \ge 1$))。ベッセル関数のメリン変換 $\int_0^\infty t^sK_\nu(t)\,dt = 2^{s-1}\Gamma\bigl(\tfrac{1 + s + \nu}2\bigr)\Gamma\bigl(\tfrac{1 + s - \nu}2\bigr)$ を $\nu = 5/3$ で使う。$\int_0^\infty\xi^\mu F\,d\xi = \int\xi^{\mu+1}G\,d\xi$ ($s = \mu + 2$) なので

$$
\int_0^\infty\xi^\mu F\,d\xi = \frac{2^{\mu+1}}{\mu + 2}\,\Gamma\Bigl(\frac\mu2 + \frac73\Bigr)\Gamma\Bigl(\frac\mu2 + \frac23\Bigr)
$$

$\mu = 0$: $\Gamma(7/3)\Gamma(2/3) = \tfrac43\cdot\tfrac13\Gamma(\tfrac13)\Gamma(\tfrac23) = \tfrac49\cdot\dfrac{\pi}{\sin(\pi/3)} = \dfrac{8\pi}{9\sqrt3}$ ($\Gamma(x)\Gamma(1-x) = \pi/\sin\pi x$)。$\mu = -1$: $\Gamma(11/6)\Gamma(1/6) = \tfrac56\Gamma(\tfrac56)\Gamma(\tfrac16) = \tfrac56\cdot\dfrac\pi{\sin(\pi/6)} = \dfrac{5\pi}3$。$\mu = 1$: $\dfrac43\Gamma(\tfrac{17}6)\Gamma(\tfrac76) = \dfrac43\cdot\tfrac{11}6\cdot\tfrac56\cdot\tfrac16\,\Gamma(\tfrac56)\Gamma(\tfrac16) = \dfrac43\cdot\dfrac{55}{216}\cdot2\pi = \dfrac{55\pi}{81}$。数値積分とガンマ関数の式は 12 桁で一致する ([rad_02_derivations.out.txt](outputs/rad_02_derivations.out.txt) (a))。

光子のエネルギー分布は $dN/du \propto (dP/du)/u$ ($dN = dP\,dt/u$)。規格化すると、1 個の光子のエネルギー ($\xi = u/u_c$) の平均と 2 次モーメントは

$$
\frac{\langle u\rangle}{u_c} = \frac{\int F\,d\xi}{\int (F/\xi)\,d\xi} = \frac{8\pi/(9\sqrt3)}{5\pi/3} = \frac{8}{15\sqrt3} = 0.30792,\qquad
\frac{\langle u^2\rangle}{u_c^2} = \frac{\int\xi F\,d\xi}{\int(F/\xi)\,d\xi} = \frac{55\pi/81}{5\pi/3} = \frac{11}{27}
\tag{13.2}
$$

(`cave`、`cuu` に等しい。数値: $0.30792014$、$0.40740741$。) 光子の発生率は、パワーを平均エネルギーで割ったもの:

$$
\dot N = \frac{P}{\langle u\rangle}
= \frac{\tfrac23 r_emc^2\gamma^4c/\rho^2}{\tfrac{8}{15\sqrt3}\cdot\tfrac32\hbar c\gamma^3/\rho}
= \frac{5}{2\sqrt3}\,\frac{r_emc^2}{\hbar c}\,\frac{\gamma c}{\rho}
= \frac{5}{2\sqrt3}\,\alpha\gamma\,\frac{c}{\rho}
\tag{13.3}
$$

($r_emc^2/\hbar c = \alpha$ を使った。係数: $\dfrac23\cdot\dfrac{15\sqrt3}{8}\cdot\dfrac23 = \dfrac{5\sqrt3}{6} = \dfrac{5}{2\sqrt3}$。) 曲げ角 $\phi$ の区間は時間 $\rho\phi/c$ かかるので $N_\gamma = \tfrac{5}{2\sqrt3}\alpha\gamma\phi$。これが `anp = anrad*h1*theta`。

**単位の確認**: $u_c$ を $p_0c$ (設計運動量 × $c$) で割ると $u_c/(p_0c) = \tfrac32\lambda_C\,\gamma^3/(\rho\,p_0)$ ($mc^2\gamma^3/\rho \cdot \lambda_C$ が $E$、$p_0$ は $mc$ 単位)。`uc = cuc*h1**3/p0/rho` と一致 (`cuc` $= \tfrac32\lambda_C$)。3 GeV、$\rho = 3.056$ m で $u_c/p_0c = 6.533\times10^{-6}$ ($19.60$ keV)。

### 3.2 平均損失と分散

1 区間で、光子数はポアソン分布 (平均 $N_\gamma$) に従い、各光子のエネルギーは独立にスペクトルから引く。放出エネルギー $\Delta u$ の平均と分散 (ポアソン過程の複合):

$$
\langle\Delta u\rangle = N_\gamma\langle u\rangle,\qquad
\mathrm{Var}(\Delta u) = N_\gamma\langle u^2\rangle
\tag{13.4}
$$

**(13.4) の導出** (全分散の法則)。$\Delta u = \sum_{i=1}^{n}u_i$ ($n$ はポアソン分布 (平均 $N_\gamma$、分散も $N_\gamma$)、$u_i$ は $n$ に依らず独立同分布で平均 $\langle u\rangle$、分散 $\langle u^2\rangle - \langle u\rangle^2$) とする。$n$ を固定した条件つき期待値と分散は $E[\Delta u\,|\,n] = n\langle u\rangle$、$\mathrm{Var}[\Delta u\,|\,n] = n(\langle u^2\rangle - \langle u\rangle^2)$。全期待値・全分散の法則 $E[\Delta u] = E\bigl[E[\Delta u|n]\bigr]$、$\mathrm{Var} = E\bigl[\mathrm{Var}[\Delta u|n]\bigr] + \mathrm{Var}\bigl[E[\Delta u|n]\bigr]$ に入れて

$$
\begin{aligned}
E[\Delta u] &= E[n]\,\langle u\rangle = N_\gamma\langle u\rangle,\\
\mathrm{Var}[\Delta u] &= E[n]\bigl(\langle u^2\rangle - \langle u\rangle^2\bigr) + \mathrm{Var}[n]\,\langle u\rangle^2
= N_\gamma\bigl(\langle u^2\rangle - \langle u\rangle^2\bigr) + N_\gamma\langle u\rangle^2 = N_\gamma\langle u^2\rangle
\end{aligned}
$$

(最後の等号: ポアソン分布で $\mathrm{Var}[n] = E[n] = N_\gamma$ のとき $\langle u\rangle^2$ の項が打ち消す。$n$ を固定すると $N_\gamma\langle u^2\rangle$ ではなく $N_\gamma(\langle u^2\rangle - \langle u\rangle^2)$ になり、光子数のゆらぎが $N_\gamma\langle u\rangle^2$ を足す。) 累積母関数 $K(t) = \ln E[e^{t\Delta u}] = N_\gamma\bigl(E[e^{tu}] - 1\bigr)$ の 1・2 階微分 $K'(0) = N_\gamma\langle u\rangle$、$K''(0) = N_\gamma\langle u^2\rangle$ としても同じ。モンテカルロ ($N_\gamma = 24.283$、$2\times10^5$ 試行) で分散 $10.03$ ($N_\gamma\langle u^2\rangle = 9.89$、$N_\gamma(\langle u^2\rangle - \langle u\rangle^2) = 7.59$。標本誤差 0.5%。ただし逆関数に使った $pp(y)$ の数表の積分が 1 でなく $0.9826$ で、規格化し直した分だけ平均・分散とも 1〜2% 高く出る: 平均 $7.61$ (期待 $7.48$)) : 差は 1〜2% で、光子数のゆらぎを含まない値 $7.59$ とは 30% 違うので、$N_\gamma\langle u^2\rangle$ の側に合うことは区別できる ([rad_03_gaps.out.txt](outputs/rad_03_gaps.out.txt) (c))。

$\gamma^4$ が出る確認: $\langle\Delta u\rangle = \tfrac{5}{2\sqrt3}\alpha\gamma\phi\cdot\tfrac{8}{15\sqrt3}\cdot\tfrac32\lambda_Cmc^2\gamma^3/\rho = \tfrac23\alpha\lambda_C\,mc^2\gamma^4\phi/\rho = \tfrac23 r_emc^2\gamma^4\phi/\rho$ (古典の 1 区間のエネルギー損失)。

## 4. 追跡 (`tradk1`、`tradk`、`tradkf1`)

### 4.1 1 スライスの流れ (FLUC OFF: `tradk1`)

1. スライスの入口と出口の向きから、外積 $\bm q_2\times\bm q_1$ の成分 (`ppx ppy ppz`) を作り、$\phi$ (`theta`)、$\rho_r$ (`al1 = al - z + zr00`、`rho = al1/theta`、$z$ はスライス内の経路の遅れの変化) を決める (§1)。
2. 平均損失 $de = \mathtt{cave}\cdot N_\gamma\cdot u_c$ ($u_c$ は `uct*theta`)。
3. 運動量: $dg = -de/(1 + 2\,de)$、$g \leftarrow \max(\mathtt{gmin},\,g + dg)$ ($g = \delta$)。
4. 横運動量・位置: `ddpx = -0.5*dpx*dg`、`px += ddpx`、`x += ddpx*al1/3` ($y$ も同様)。
5. $dv = -g(1 + p_r)/[h_2(h_2 + p_2)] + \mathtt{dvfs}$ ($p_r = 1 + g$、**$p_2 = p_0p_r$** (`p2=p0*pr`、$mc$ 単位の運動量))、$z \leftarrow z\,\dfrac{p_2/h_2}{p_1/h_1}$ (速度の比 $\beta_2/\beta_1$ をかける。時間を保つ: [10_cavity.md](10_cavity.md) の式と同じ)。

**$dv$ の式は 01 章 (1.9) と同じではない**

- **違い**: (1.9) と 10 章 §4 の $dv = -\delta(1 + p_r)/[h(h + p_rh_0)]$ は、$h = \sqrt{1 + p_r^2p_0^2}$ について厳密な $1 - v/v_0$ で、分母の第 2 項は $p_rh_0$ ($h_0 = \gamma_0$)。 `tradk1` (`photons.f:1199-1202`) は $p_rh_0$ の代わりに $p_2 = p_0p_r$ を使う。 差は $p_r(h_0 - p_0) = p_r/(h_0 + p_0)$ で、$h \simeq 2h_0$ に対して相対 $O(1/\gamma^2)$。
- **数値**: 数値 ([rad_02_derivations.out.txt](outputs/rad_02_derivations.out.txt) (c)): $p_0 = 1\,mc$ ($0.51$ MeV/c)、$p_r = 1.1$ で、厳密な $1 - \beta/\beta_0 = -0.046433$、(1.9) は $-0.046433$ (一致)、`tradk1` の式は $-0.054613$ (相対 18% 違う)。 $p_0 = 50\,mc$、$\delta = -0.01$ で相対 $10^{-4}$。
- **相対差の式** ($dv$ の分子 $-(p_r-1)(1+p_r)/h_2$ は共通なので、分母の比だけ): $\dfrac{dv_{\rm tradk1} - dv_{(1.9)}}{dv_{(1.9)}} = \dfrac{h_2 + p_rh_0}{h_2 + p_0p_r} - 1 = \dfrac{p_r(h_0 - p_0)}{h_2 + p_0p_r}$。 ここで $h_0 - p_0 = (h_0^2 - p_0^2)/(h_0 + p_0) = 1/(h_0 + p_0) \simeq 1/(2p_0)$、$h_2 + p_0p_r \simeq 2p_0$ ($p_r \simeq 1$) なので $\simeq 1/(4p_0^2) = 1/(4\gamma^2)$ (見積もり)。
- **見積もりと計算の比較**: 3 GeV ($p_0 = 5871\,mc$) で $1/(4p_0^2) = 7.25\times10^{-9}$ で、桁落ちしない 40 桁計算 (mpmath) の相対差 $7.2533\times10^{-9}$ と一致する ([rad_03_gaps.out.txt](outputs/rad_03_gaps.out.txt) (a))。 したがって 3 GeV では見えない。 ($p_0 = 50$、$\delta = -0.01$: 計算 $9.998\times10^{-5}$、見積もり $1.0\times10^{-4}$。$p_0 = 1$、$\delta = 0.1$: 計算 0.176、見積もり 0.25 で $p_r \ne 1$ の効果が大きい。) なお rad_02 (c) の 3 GeV の行は、厳密な $1 - \beta/\beta_0$ を倍精度の引き算で作るので桁落ちで相対 $1.9\times10^{-5}$ ずれる。 これは式の差ではなく倍精度の丸めである。
- **pysad の扱いと位置づけ**: pysad は `track6.py:421` (`_tradk_core` の `p.dv` の行) で「SAD のまま ($h_2 + p_2$)」と写す。 この差は**低エネルギーで効く K64 の癖の疑い** (ソースの読みと数値例で確定。docs/30 に B 番号は無い。gs での確認はしていない)。

追跡の運動量変数は $q = p_x/p$ (01 章) なので、光子が速度の向きに出るとき $q$ は変わらず、$p_x = q\,p$ だけが $p$ に比例して縮む。

### 4.2 $dg = -de/(1+2de)$

$de$ は、損失をスライスの入口の $\gamma$ ($h_1$) で計算した量 ($de \propto \gamma^4$)。実際には、放射で $p$ が縮むと $\gamma$ も縮み、$\gamma^4$ 依存の分だけ損失は減る。**導出**: kinematical method では、スライスの間、曲率半径 $\rho_r$ (と曲げ角) は軌道の幾何から決まった一定値で、$p$ だけが変わると仮定する。古典の損失は $dp/ds \propto -\gamma^4/\rho_r^2 \propto -p^4$ ($\gamma \propto p$、$\gamma \gg 1$)。入口の値で規格化した $u = p/p_1$、$\tau = s/L \in [0, 1]$ として、入口の $\gamma$ での損失が $de$ なので

$$
\frac{du}{d\tau} = -de\,u^4,\qquad u(0) = 1\ \Longrightarrow\ u^{-3} = 1 + 3\,de\,\tau,\qquad dg = u(1) - 1 = (1 + 3de)^{-1/3} - 1
$$

($u^{-4}du = -de\,d\tau$ の積分。) 展開すると $(1 + 3de)^{-1/3} - 1 = -de + 2de^2 - \tfrac{14}3de^3 + \cdots$ (二項展開 $(1 + x)^{-1/3} = 1 - x/3 + \tfrac29x^2 - \tfrac{14}{81}x^3$、$x = 3de$)。K64 の $dg = -de/(1 + 2de) = -de(1 - 2de + 4de^2 - \cdots) = -de + 2de^2 - 4de^3 + \cdots$。**2 次まで一致し、3 次 ($-14/3$ 対 $-4$) から違う**。したがって `dg = -de/(1+2de)` は、$de^2$ までの近似で、$dg$ を $dg = -de(1 + 2dg)$ の陰的な形 ($dg(1 + 2de) = -de$) に書き換えたものと読める。数値 ([rad_02_derivations.out.txt](outputs/rad_02_derivations.out.txt) (b)。$du/d\tau = -de\,u^4$ の ODE との比較): $de = 5 \times 10^{-5}$ で K64 との差 $8 \times 10^{-14}$、$de = 0.01$ で $6 \times 10^{-7}$、$0.05$ で $6 \times 10^{-5}$、$0.2$ で $2 \times 10^{-3}$ (3 次の差)。例の $|de| \sim 5 \times 10^{-5}$ では 3 次の差は見えない。

**$\gamma \propto p$ の近似の補正の大きさ**。曲率半径 $\rho_r$ 一定のとき、§3.1 のパワー $P = \tfrac23r_emc^2\,c\,\gamma^4\beta^4/\rho_r^2$ ($\beta$ を残した形)。エネルギー損失 $dE = v\,dp$ ($E$ と $p$ の関係 $dE = v\,dp$)、$ds = v\,dt$ なので $dp/ds = (dE/dt)/v^2$。$mc$ 単位 ($p = \beta\gamma$、$h = \gamma = \sqrt{1 + p^2}$) で

$$
\frac{dp}{ds} = -\frac23\frac{r_e}{\rho_r^2}\,\frac{\gamma^4\beta^4}{\beta^2}
= -\frac23\frac{r_e}{\rho_r^2}\,\gamma^4\beta^2
= -\frac23\frac{r_e}{\rho_r^2}\,\gamma^2p^2
= -\frac23\frac{r_e}{\rho_r^2}\,p^4\Bigl(1 + \frac1{p^2}\Bigr)
$$

(2 番目の等号: $\beta^4/\beta^2 = \beta^2$。3 番目: $\gamma\beta = p$。4 番目: $\gamma^2 = 1 + p^2$。sympy で $\gamma^4\beta^2/p^4 - (1 + 1/p^2) = 0$。) したがって $du/d\tau = -de\,u^4\,[1 + O(1/p^2)]$ と書け、$\gamma \propto p$ の近似の相対誤差は $1/p^2 = \beta^2/\gamma^2$ のオーダーで、この導出の $dg$ への補正は $de\cdot|1/u^2 - 1|/p_1^2 \sim 2\,de^2/p_1^2$ ($u \simeq 1 - de\,\tau$、入口の値 $p_1$ で規格化) なので、$de$ の 2 次よりさらに $1/\gamma^2$ だけ小さい。ODE を両方の形で解いた比較 ([rad_03_gaps.out.txt](outputs/rad_03_gaps.out.txt) (e)): 3 GeV ($p_1 = 5870.85$、$de = 5\times10^{-5}$) で差は相対 $4.4\times10^{-12}$、$p_1 = 50$、$de = 5\times10^{-3}$ で $2.0\times10^{-6}$、$p_1 = 10$ で $4.9\times10^{-5}$、$p_1 = 3$ で $4.9\times10^{-4}$ (見積もり $4.0\times10^{-6}$、$1.0\times10^{-4}$、$1.1\times10^{-3}$ の約半分で同じ桁)。$\beta \ne 1$ の補正は、K64 の `dg` の式に入っていない (§10 の未確認に記載)。

### 4.3 横運動量の補正 ($-\tfrac12dp_x\,dg$) と位置の補正 ($al/3$)

スライス内で、力 (磁場の衝撃) が一様に加わり、運動量の損失も一様に ($g(s) = dg\cdot s/L$) 起こるとする。力による運動量の衝撃は損失に依らず ($\mathrm{d}p_x = F\,ds$、全体で $dp_x$)、運動量は $p(s) = 1 + g(s)$ なので、傾き $q = p_x/p$ の変化は

$$
\frac{dq}{ds} = \frac{F}{p(s)}\simeq F\,(1 - g(s)),\qquad F = \frac{dp_x}{L},\qquad g(s) = dg\,\frac{s}{L}
\tag{13.5}
$$

これを $s$ で積分すると $q(s) = dp_x\left[\dfrac{s}{L} - \dfrac12\,dg\left(\dfrac{s}{L}\right)^2\right]$。放射のないときの $dp_x\,s/L$ に対する補正は $-\tfrac12dp_x\,dg\,(s/L)^2$ である。したがって

$$
\Delta q(L) = -\tfrac12\,dp_x\,dg,\qquad
\Delta x(L) = \int_0^L\left(-\tfrac12dp_x\,dg\right)\left(\frac{s}{L}\right)^2ds = -\tfrac12\,dp_x\,dg\cdot\frac{L}{3}
\tag{13.6}
$$

(位置の補正の 1/3 は $\int_0^1t^2dt$。) `ddpx = -0.5*dpx*dg`、`x += ddpx*al1/3` と一致する。

**確認** ([rad_01_kinematical.out.txt](outputs/rad_01_kinematical.out.txt) (f)): 運動方程式を数値積分 (相対許容誤差 $10^{-12}$) すると、$dp_x = 2\times10^{-3}$、$dg = -10^{-3}$、$L = 1$ で $q(L) - dp_x = 1.0007\times10^{-6}$ (公式 $+1.0000\times10^{-6}$)、$x(L) - dp_xL/2 = 3.335\times10^{-7}$ (公式 $3.333\times10^{-7}$)。差は $dg$ の 2 次。

### 4.4 どんな要素でも同じ式

軸からずれた四極は、曲率 $1/\rho = K_1x(s)$ で、曲げ角は軌道の傾きの変化で決まる。ずれ $x_0$ の粒子の損失を、四極内の軌道 $x(s) = x_0\cos(\sqrt k\,s)$ ($k = K_1/L$) で古典の式 $\tfrac23r_emc^2\gamma^4\int(1/\rho)^2ds$ に積分した値と比べる ([rad_01_kinematical.out.txt](outputs/rad_01_kinematical.out.txt) (e)): $x_0 = 1, 2, 4$ mm で、追跡と古典の比は $0.99993$ (3 つとも同じ。薄い近似の誤差)。偏向磁石の場の 1 つの式で書く代わりに、粒子の向きの変化だけで決めるので、多極・ソレノイド・フリンジでも同じルーチンが使える (ヘルプ)。

### 4.5 FLUC (`tradk`、`tradkf1`)

FLUC では、スライスごとに光子数 $n$ をポアソン分布 (平均 `anp`) から引き (`tdusrn`)、$n$ 個の光子のエネルギーを `drndsr` で引く。

`tdusrn`: $P(n) = e^{-N}N^n/n!$ を累積して、一様乱数 $p$ に対し $p \le \sum_{k\le n}P(k)$ となる最小の $n$ を選ぶ (`p0 = exp(-anp)`、`x = x*anp/an`、`pn = pn + x*p0`)。累積が `cutoff` $= 0.9999$ を超えたら打ち切る (`npmax` $= 10^4$ 個まで。この打ち切りは、期待光子数の小さいスライスで光子数を切り詰める: §4.9。v2 は打ち切らない)。出力は $\sum u_i/u_c$ (`dph`)、位置の重みつき平均 (`r1`、`r2`: 光子がスライス内のどこで出たか) と光子数 `an`。

`drndsr` (有理式による近似): 一様乱数 $p$ から、$P(y) = \int_0^y pp(y')dy'$ ($pp(y) = \dfrac{3}{5\pi}\int_y^\infty K_{5/3}(t)dt$、$y = u/u_c$) の逆関数 $y(p)$ を、3 つの区間の有理式で与える (近似の相対誤差 $< 2\times10^{-4}$)。

**規格化定数 $3/(5\pi)$**: 光子数の分布 $dN/du \propto (dP/du)/u \propto F(\xi)/\xi = G(\xi)$ ($G = \int_\xi^\infty K_{5/3}\,dt$、§3.1)。規格化は積分の順序を入れ替えて

$$
\int_0^\infty\!dy\int_y^\infty\!K_{5/3}(t)\,dt = \int_0^\infty\!dt\,K_{5/3}(t)\int_0^t\!dy = \int_0^\infty t\,K_{5/3}(t)\,dt = \Gamma\bigl(\tfrac{11}6\bigr)\Gamma\bigl(\tfrac16\bigr) = \frac{5\pi}3
$$

(領域 $0 < y < t < \infty$ の積分で、内側の $y$ 積分が $t$。最後の 2 つは (13.1) の第 2 式と同じメリン変換 ($s = 1$、$\nu = 5/3$): $2^0\,\Gamma(\tfrac{1+1+5/3}{2})\Gamma(\tfrac{1+1-5/3}{2}) = \Gamma(\tfrac{11}6)\Gamma(\tfrac16)$、$=\tfrac56\,\pi/\sin(\pi/6) = 5\pi/3$)。よって $pp(y) = \tfrac{3}{5\pi}\,G(y)$ が $\int pp\,dy = 1$ になる ([rad_03_gaps.out.txt](outputs/rad_03_gaps.out.txt) (d): $\int_0^\infty tK_{5/3}\,dt = 5.23598772$、$5\pi/3 = 5.23598776$)。同じ入れ替えで平均 $\int y\,G\,dy = \tfrac12\int t^2K_{5/3}\,dt$ から $\langle y\rangle = 0.30792015$ (= `cave`) になる (同 (d))。

**確認** ((c)): 乱数 $2\times10^6$ 個の標本の平均と 2 次モーメントは $0.30791$、$0.40787$ (コメントの値 $0.30792$、$0.40741$。標本誤差 $4\times10^{-4}$ の範囲)。(d) の FLUC ON の標準偏差 $2.046\times10^{-5}$ は理論 (13.4) $2.055\times10^{-5}$ と標本誤差の範囲で一致。(h): 初期の $p_x = 3\times10^{-3}$ でも $\mathrm{Var}(\delta) = 4.206\times10^{-10}$ (理論 $4.223\times10^{-10}$)。

`photons` (光子を 1 個ずつ記録する) の `tphrec` は、光子のエネルギー、位置、向きを記録する付随の機能で、本章の対象外。

### 4.6 分割: $N_\gamma \lesssim 1$

放射を 1 つの点の損失で表すのは、スライスが十分に細かい ($N_\gamma \lesssim 1$) とき。K64 は `tbende.f:462-465` で、偏向磁石の分割数に次の項を含める:

$$
\mathrm{ndiv} = \max\Bigl(\mathrm{ndiv}_0,\ \mathrm{int}(\mathrm{nrad}\cdot\mathtt{emidiv}\cdot\mathtt{emidib}),\ 1 + \mathrm{int}\bigl(|\phi_bh_0\,\mathtt{anrad}|/\mathtt{epsr1}/10^6\cdot\mathtt{emidiv}\cdot\mathtt{emidib}\bigr)\Bigr)
$$

($\mathrm{nrad} = 1 + \mathrm{int}\bigl(|a_0\rho_{bc}/\mathtt{epsr1}\cdot\mathtt{crad}\,(h_0b)^2|\bigr)$。) `epsr1` $=$ `epsrad` $= 10^{-6}$ (`toplvl.f:291` の parameter。EPS の指定があればその倍)、`EMITDIV`・`EMITDIVB` の既定は 1 (`initb1.f:1703-1706`)。したがって**第 3 項は $1 + \mathrm{int}(N_\gamma)$** ($N_\gamma = \phi_bh_0\,\mathtt{anrad}$ は偏向 1 台の光子数 (13.3))、すなわち 1 刻みあたり $N_\gamma \lesssim 1$。第 2 項 `nrad` は、`crad` $= r_{\rm classic}(c/\mathtt{amass})^2/p_0/1.5$ ($\tfrac1{1.5} = \tfrac23$。Liénard の $\tfrac23r_e$ の係数) と $(h_0b)^2$ から、1 台の相対損失を `epsrad` で割った数に当たると読める (1 刻みの相対損失を $10^{-6}$ 以下にする)。例 (3 GeV、1.2 m の偏向、$N_\gamma = 24.28$): 第 3 項は 25 ([rad_02_derivations.out.txt](outputs/rad_02_derivations.out.txt) (e))、追跡の相対損失 $4.885 \times 10^{-5}$ を $10^{-6}$ で割ると 48.9 で、第 2 項はこれに近い数 (約 50) になるはず。`crad` の単位まで含めた実際の値の計算、`tsolque.f:622-623`・`tsteee.f:79-82` の同じ形の式の確認、実際の分割数の確認は行っていない (**未確認**)。

### 4.7 フリンジ F1 のある磁石の放射: 線形の立ち上がりの模型

磁石の端で磁場が有限の長さで立ち上がると、端の付近では磁場が弱いぶん放射が減る。SAD の `F1` (BEND・QUAD) を「端を中心に、幅 F1 で 0 から 1 へ線形に立ち上がる」形とみなすと、損失と励起の変化は、形状関数の積分 3 つで書ける。この節は、その式を導き、pysad の追跡と `Emittance[]` がそれに合うかを確かめる。K64 と main trunk の違いは [docs/39_k64_vs_main_trunk.md](../docs/39_k64_vs_main_trunk.md) §3.3・§3.5。

**模型**。磁石の入口の硬い端を $s = 0$、出口を $s = L$ とする。磁場 (BEND) または勾配 (QUAD) を、設計値 × 形状関数 $g(s)$ と書く。$g$ は、入口では

$$
g(s) = \frac12 + \frac{s}{F_1}\qquad\left(-\frac{F_1}2 \le s \le \frac{F_1}2\right)
$$

で 0 から 1 に上がり、$F_1/2 \le s \le L - F_1/2$ で 1、出口では同じ形で 1 から 0 に下がる ($F_1 < L$ とする)。$F_1 = 0$ が硬い端である。

**形状関数の積分 (1 段ずつ)**。入口の立ち上がり 1 つについて、$u = \tfrac12 + s/F_1$ と置くと $ds = F_1\,du$、$u$ は 0 から 1 まで動くので

$$
\int_{-F_1/2}^{F_1/2} g^n\,ds = F_1\int_0^1 u^n\,du = \frac{F_1}{n+1}.
$$

磁石全体は、平らな部分 (長さ $L - F_1$) と、立ち上がり 2 つの和で

$$
\int g^n\,ds = (L - F_1) + \frac{2F_1}{n+1}
\quad\Longrightarrow\quad
\int g\,ds = L,\qquad \int g^2\,ds = L - \frac{F_1}3,\qquad \int g^3\,ds = L - \frac{F_1}2.
\tag{13.6a}
$$

$\int g\,ds = L$ は、曲げ角 (BEND)・積分した強さ (QUAD) が硬い端のときと変わらないことを表す。

**BEND の損失**。§3.1 の古典のパワー $P = \tfrac23 r_emc^2\gamma^4c/\rho^2$ ($\beta \to 1$) から、長さ $ds$ を進む間 (時間 $ds/c$) に失うエネルギーは $\tfrac23 r_emc^2\gamma^4\,ds/\rho^2$。設計運動量の粒子 ($\gamma = \gamma_0$) では、エネルギー $\gamma_0mc^2$ で割って $d\delta = -\tfrac23 r_e\gamma_0^3\,ds/\rho^2$。曲率は $1/\rho = (\theta/L)\,g(s)$ ($\theta$ = ANGLE) なので、(13.6a) の $n = 2$ を使って

$$
\Delta\delta = -\frac23\,r_e\gamma_0^3\left(\frac\theta L\right)^2\int g^2\,ds
= -\frac23\,r_e\gamma_0^3\,\frac{\theta^2}{L}\left(1 - \frac{F_1}{3L}\right).
\tag{13.6b}
$$

損失は硬い端のときの $(1 - F_1/3L)$ 倍になる。

**リングの U0 と σE**。同じ BEND だけが放射するリングでは、$U_0 \propto I_2 = \oint(1/\rho)^2ds$、量子励起は $I_3 = \oint|1/\rho|^3ds$ に比例する。BEND 1 台あたり、(13.6a) から $I_2 \propto L - F_1/3$、$I_3 \propto L - F_1/2$。エネルギー幅は $\sigma_E^2 \propto I_3/(J_zI_2)$ ($J_z = 2 + I_4/I_2$ は縦の減衰分配) なので

$$
\frac{U_0(F_1)}{U_0(0)} = 1 - \frac{F_1}{3L},\qquad
\frac{\sigma_E(F_1)}{\sigma_E(0)} = \sqrt{\frac{1 - F_1/2L}{1 - F_1/3L}\cdot\frac{J_z(0)}{J_z(F_1)}}.
\tag{13.6c}
$$

$J_z$ は、分散のある所の磁場の形 ($I_4$) で少し変わる。$I_4$ の変化はここでは導いていないので、下の確認では、`Emittance[]` の縦の減衰率 $\alpha_z$ から $J_z = 2\alpha_zE_0/U_0$ として入れる。

**確認 (BEND)**。3 GeV、$L = 1$ m、$\theta = \pi/24$。(13.6b) の硬い端の値は $\tfrac23 r_e\gamma_0^3\theta^2/L = 6.51361\times10^{-6}$ ($\gamma_0 = 5870.85$)。追跡は BEND 1 台 (RAD、FLUC なし、軸上の粒子)、`Emittance[]` は、この BEND 24 台と四極の、x・y とも安定なリング ([rad_04_fringe_f1_ramp.out.txt](outputs/rad_04_fringe_f1_ramp.out.txt) (b)(c))。

| $F_1$ [m] | (13.6b) の $-\Delta\delta$ | 追跡 (k64・v2 とも) | 追跡 / 式 | $U_0$ [eV]: (13.6c) | `Emittance[]` の $U_0$: v2 (式との比) | k64 (式との比) |
|---|---|---|---|---|---|---|
| 0 | $6.51361\times10^{-6}$ | $6.51356\times10^{-6}$ | 0.999993 | 468979.7 | 468979.7 (1.00000) | 468979.7 (1.0000) |
| 0.1 | $6.29649\times10^{-6}$ | $6.29649\times10^{-6}$ | 1.000000 | 453347.1 | 453350.1 (1.00001) | 438764.6 (0.9678) |
| 0.2 | $6.07937\times10^{-6}$ | $6.07949\times10^{-6}$ | 1.000020 | 437714.4 | 437725.1 (1.00002) | 408554.2 (0.9334) |

![F1 つきの偏向磁石のリングの U0](figures/rad_fringe_f1_u0.png)

- **追跡は式に合う**: 損失は、$F_1 = 0.2$ まで (13.6b) と $2\times10^{-5}$ 以内。BEND 1 台の損失を 24 倍して $p_0c$ を掛けた値 (453347.0・437723.0 eV) も、(13.6c) の $U_0$ に合う。
- **K64 の `Emittance[]` の $U_0$ は式に合わない** (k64 モード。K64 の gs の EMIT と同じ値): 減り方が約 2 倍で、$F_1/L = 0.1$ で 3.2%、0.2 で 6.7% 小さい。K64 は、F1 つきの BEND で、自分の追跡の放射損失と `Emittance[]` の $U_0$ が食い違う。
- **原因 (K64 の誤り。docs/30 の B343)**: K64 の `tbende` は、立ち上がり 1 つを、長さ $(F_1/2)\,r_l$ と $(F_1/2)\,r_h$ の、磁場が設計値の断片 2 つに置き換える ($r_h = \tfrac12 + \tfrac1{\sqrt{12}}$、$r_l = 1/(6r_h)$)。断片ごとに、放射の長さ $F_1/2$ で `tradke` を呼ぶと、損失は (曲げ角)²/(長さ) に比例するので、立ち上がり 1 つぶんは $\dfrac{[(F_1/2)r_l]^2 + [(F_1/2)r_h]^2}{F_1/2} = \dfrac{F_1}2(r_l^2 + r_h^2)$。$r_l + r_h = 1$、$r_lr_h = \tfrac16$ から $r_l^2 + r_h^2 = 1 - \tfrac13 = \tfrac23$ なので、これは $F_1/3$ で、(13.6a) の $\int g^2ds$ に等しい。同じく $r_l^3 + r_h^3 = (r_l + r_h)^3 - 3r_lr_h(r_l + r_h) = \tfrac12$ が $\int g^3ds = F_1/4$ を再現する。ところが、K1 = 0 の分岐の出口では、2 つの断片を放射なしで通し、最後の `tradke` に 2 つめの断片 ($r_l$) の角だけを渡すので、1 つめの断片の放射 $\tfrac{F_1}2r_h^2 = 0.311F_1$ が落ちる。残るのは入口の $F_1/3$ と出口の $\tfrac{F_1}2r_l^2 = 0.022F_1$ で、$U_0 \propto L - F_1 + 0.356F_1 = L - 0.644F_1$。表の k64 の値 (0.9356・0.8712 倍) は、これと $3\times10^{-5}$ まで合う。K1 ≠ 0 の分岐は断片ごとに放射するので正しく、同じ BEND に K1 = $10^{-9}$ を付けると K64 の $U_0$ は 453344.0 eV に跳ぶ。
- **v2 は、出口の 1 つめの断片も放射する**。`Emittance[]` の $U_0$ は式と $1\times10^{-5}$〜$2\times10^{-5}$ で合い、追跡の損失とも合う。出口だけ・入口だけのフリンジ (FRINGE = −2・−1)、FB1・FB2 つき、端の角つきでも同じ (試験 `test_v2_bend_f1_emit_radiation.py`)。
- $\sigma_E$: `Emittance[]` (v2) は、$F_1 = 0$・0.1・0.2 で $8.9765\times10^{-4}$・$8.8936\times10^{-4}$・$8.8042\times10^{-4}$。$J_z$ は 2.14479・2.14732・2.15004。(13.6c) に $J_z$ の比まで入れた値は $8.89358\times10^{-4}$・$8.80401\times10^{-4}$ で、`Emittance[]` と $5\times10^{-6}$・$2\times10^{-5}$ で合う。$J_z$ の比を入れないと $6\times10^{-4}$・$1.2\times10^{-3}$ の差が残る。k64 は $8.9568\times10^{-4}$・$8.9341\times10^{-4}$ で、減り方が足りない。

**QUAD の損失**。軸からずれた粒子は、四極の中で曲率 $1/\rho = k\,g(s)\sqrt{x^2 + y^2}$ ($k = K_1/L$。SAD の `K1` は積分した強さ) の磁場を受ける (§4.4)。運動量のずれ $\delta$ の粒子では、$\gamma = \gamma_0(1+\delta)$、曲率は $1/(1+\delta)$ 倍なので、$d\delta/ds = -\tfrac23 r_e\gamma_0^3(1+\delta)^2\,k^2g(s)^2\,(x^2 + y^2)$。これを、傍軸の軌道 $x'' = -k\,g\,x/(1+\delta)$、$y'' = +k\,g\,y/(1+\delta)$ に沿って数値積分する (端の縦磁場 $b_s = K'xy$ は速度にほぼ平行なので、放射には入れない)。QUAD ($L = 0.4$ m、`K1` = 0.8、前後に 0.2 m のドリフト) の 3 粒子 ([rad_04_fringe_f1_ramp.out.txt](outputs/rad_04_fringe_f1_ramp.out.txt) (d)):

| | 粒子 1 ($\delta = 0$) | 粒子 2 ($\delta = +10^{-2}$) | 粒子 3 ($\delta = -5\times10^{-3}$) |
|---|---|---|---|
| 式 (硬い端) | $1.22476\times10^{-9}$ | $2.68190\times10^{-9}$ | $2.77993\times10^{-9}$ |
| 追跡 (F1 なし、v2) / 式 | 0.9998 | 0.9998 | 0.9997 |
| 追跡 (F1 なし、k64) / 式 | 0.9993 | 0.9994 | 0.9988 |
| 式 ($F_1 = 0.1$ の立ち上がり) | $1.12223\times10^{-9}$ | $2.46045\times10^{-9}$ | $2.54355\times10^{-9}$ |
| 追跡 (FRINGE = 3、F1 = 0.1、v2) / 式 | 1.0910 | 1.0884 | 1.0938 |
| 追跡 (同、k64) / 式 | 1.0905 | 1.0879 | 1.0929 |

- 硬い端では、追跡は式と 0.03% (v2)・0.1% (k64) で合う。
- **F1 つきの QUAD の追跡は、放射の損失に F1 による減りが入っていない**: 損失は F1 なしのときとほぼ同じで、線形の立ち上がりの式より約 9% 大きい (v2・k64 とも。K64 の gs も同じ)。振幅が一様なら、比は $L/(L - F_1/3) = 1.091$ になる。K64 の `tquad.f` は、線形フリンジの写像のあとの放射の呼び出しで、長さの引数にフリンジの係数を渡している (docs/30 の B344)。pysad は両モードとも K64 のままで、直していない。
- **`Emittance[]` の経路の QUAD も同じ**: QUAD 1 台 ($L = 0.4$ m、$K_1 = 0.8$、3 GeV、入口 $x = 5$ mm・$y = 3$ mm) の放射損失 $\Delta\delta$ は、追跡 (RAD ON・NOFLUC) と `Emittance[]`・CALC6D の経路で、F1 = 0〜0.2 m のどれでも 0.2% 以内で同じ。F1 = 0 に対する比は、追跡 0.9998・0.9991・0.9962、`Emittance[]` の経路 0.9998・0.9994・0.9975 (F1 = 0.05・0.1・0.2 m) で、式 $1 - F_1/(3L) = 0.958$・0.917・0.833 の減りはどちらにも無い ([rad_06_quad_f1_tracking_vs_emit.out.txt](outputs/rad_06_quad_f1_tracking_vs_emit.out.txt))。K64 の追跡と `Emittance[]` は互いに整合していて、同じ向きに模型と違う。QUAD の放射は軌道がずれているときだけなので、リングの $U_0$ への効果は小さい。

**限界・未確認**。

- `F1` が「端を中心にした、幅 F1 の線形の立ち上がり」であることは、BEND の追跡が (13.6b) に合うこと (上の表) と、四極の線形フリンジの $F_1 = \ell$ ([04_quad.md](04_quad.md) §7.4 の (i)) からの読みである。SAD のヘルプに、放射に使う場の形の記述は無い。
- 立ち上がりが隣の要素と重ならない場合 ($F_1/2$ がドリフトより短い) だけを確かめた。
- (13.6c) の $J_z$ の変化 ($I_4$ の変化) は式では導いておらず、`Emittance[]` の値を使った。$\varepsilon_x$ ($I_5$) の変化も導いていない。
- QUAD の式は傍軸で、粒子 3 個だけ。端の縦磁場の寄与は見積もっていない。
- 追跡の QUAD の F1 の放射は、pysad の課題として [docs/31](../docs/31_unimplemented_and_unverified.md) §4 に載せてある。ANGLE = 0 の BEND・ANGLE つきの MULT・`Emittance[]` の QUAD の F1 の放射は、同じ比較をしていない。

### 4.8 端の角のある偏向磁石: 磁場の中の行路と、減衰分配の端の項

端の角 (E1・E2) のある偏向磁石では、水平にずれた粒子の、磁場の中の行路の長さが変わる。これが放射積分 $I_4$ の「端の項」で、減衰分配 $J_x$・$J_z$ を決める。この節は、その項を導き、K64 の `Emittance[]` がこの項を 2 倍に数えること (docs/30 の B75) と、v2 が式に合うことを確かめる。

**端の項の導出 (1 段ずつ)**。偏向磁石の曲率を $h = $ ANGLE/$L$、勾配は無い (K1 = 0) とする。

1. **行路**。扇形の磁石 (面が設計軌道に垂直) では、水平に $x$ ずれた粒子の磁場の中の行路は、弧の半径が $\rho + x$ なので $(1 + hx)\,ds$。面を角 $e$ だけ回すと (SAD の符号で $e > 0$ が矩形の磁石の向き)、$x > 0$ の粒子は面に遅く入り、早く出る。面の位置のずれは $x\tan e$ なので、**磁場の中の行路は、端 1 つにつき $x\tan e$ だけ短い**。
2. **損失**。放射のパワーは $E^2B^2$ に比例する。磁場は一様なので、運動量のずれ $\delta$ の粒子 (軌道は $x = \eta\delta$) の 1 周の損失は、行路の変化だけで変わる:
   $$U(\delta) = U_0\,(1+\delta)^2\,\frac{1}{I_2}\left[\oint h^2(1 + h\eta\delta)\,ds - \sum_{\text{端}}h^2\,\eta\,\delta\tan e\right],\qquad I_2 = \oint h^2ds.$$
3. **$I_4$**。$\delta$ の 1 次を取ると $dU/d\delta = U_0\,(2 + I_4/I_2)$ で
   $$I_4 = \sum_{\text{偏向磁石}}\left[h^3\int\eta\,ds - h^2\left(\eta_1\tan e_1 + \eta_2\tan e_2\right)\right]\qquad(1:\ \text{入口},\ 2:\ \text{出口}).\tag{13.6d}$$
   第 1 項が本体、第 2 項が端の項である。矩形の磁石 ($e_1 = e_2 = \theta/2$) では、2 つがほぼ打ち消す (行路が $x$ に依らない)。
4. **減衰分配**。縦の減衰は $dU/dE$ で決まるので $J_z = 2 + I_4/I_2$、Robinson の和 $J_x + J_y + J_z = 4$ と $J_y = 1$ から
   $$J_x = 1 - \frac{I_4}{I_2},\qquad J_z = 2 + \frac{I_4}{I_2}.\tag{13.6e}$$

**K64 の `tradke` が端の項を 2 倍に数える理由**。`tradke` は、スライスごとに、運動量の向きの変化から曲げ角 $\theta$ を求め、損失を $\theta^2/al_1$ ($al_1$ = 行路) に比例させる (§4.1 と同じ形)。端の水平の蹴り $\Delta p_x = h\tan e\cdot x$ は、最初と最後のスライスの $\theta$ に入る。ずれ $x$ の粒子では、長さ $l$ のスライスの曲げ角が $\theta = hl - hx\tan e$ になる (磁場の中の行路が $x\tan e$ 短いことに当たる)。

- 正しい扱い ($al_1 = l - x\tan e$): $\dfrac{\theta^2}{al_1} = \dfrac{h^2(l - x\tan e)^2}{l - x\tan e} = h^2(l - x\tan e)$。端の項は $-h^2x\tan e$。
- K64 ($al_1 = l$ のまま): $\dfrac{\theta^2}{al_1} = \dfrac{h^2(l - x\tan e)^2}{l} \simeq h^2l - 2h^2x\tan e$。端の項が **2 倍**になる。

したがって、K64 の `Emittance[]` の分配数は、(13.6d) の端の項を 2 倍にした $I_4$ のものになる。v2 は、端の面までの行路を $al_1$ から引く (`tradke` の `tin`・`tout`)。

**確認** ([rad_05_edge_angle_damping.out.txt](outputs/rad_05_edge_angle_damping.out.txt))。偏向磁石 24 台のリング (§4.7 と同じ。3 GeV)。$I_2$・$I_4$ は、Twiss の分散 (`EX`・`EPX`) から作った (本体の $\eta(s)$ は扇形の式 $\eta = \eta_1\cos hs + (\eta_1'/h)\sin hs + (1 - \cos hs)/h$ を積分)。`Emittance[]` の $J_x$ は、放射つきの 1 周の行列の固有値から $J_x = 2\alpha_xE_0/U_0$ ($\alpha_x = -\ln|\lambda_x|$)。RF の電圧は 0.6 MV ($\nu_s = 0.011$)。

| E1 = E2 (ANGLE に対する比) | $I_4/I_2$ の本体 | 端 | (13.6e) の $J_x$ | v2 の $J_x$ (差) | 端を 2 倍にした $J_x$ | k64 の $J_x$ (差) |
|---|---|---|---|---|---|---|
| 0 (扇形) | $+0.147323$ | 0 | 0.852677 | 0.852662 ($-1.4\times10^{-5}$) | 0.852677 | 0.852391 ($-2.9\times10^{-4}$) |
| 0.25 | $+0.159421$ | $-0.080340$ | 0.920918 | 0.920876 ($-4.3\times10^{-5}$) | 1.001258 | 1.001193 ($-6.5\times10^{-5}$) |
| 0.5 (矩形) | $+0.173694$ | $-0.175124$ | 1.001430 | 1.001382 ($-4.8\times10^{-5}$) | 1.176554 | 1.176836 ($+2.8\times10^{-4}$) |

- **v2 は (13.6e) と $5\times10^{-5}$ 以内で合う**。k64 は、端の項を 2 倍にした値と $3\times10^{-4}$ 以内で合う (K64 の gs と同じ値を返すモード)。
- 矩形の磁石では、K64 の $J_x$ は 1.177 (正しくは 1.001)、$J_z$ は 1.823 (正しくは 1.999)。$\varepsilon_x \propto 1/J_x$、$\sigma_E \propto 1/\sqrt{J_z}$ なので、K64 の `Emittance[]` は $\varepsilon_x$ が $1.0014/1.1768 - 1 = -15\%$、$\sigma_E$ が $\sqrt{1.9986/1.8232} - 1 = +4.7\%$ ずれる。これは、K64 と main trunk の比較で見えた差 ($-14.9\%$、$+4.7\%$。[docs/39](../docs/39_k64_vs_main_trunk.md) §3.4) と同じ大きさである。
- v2 の 3 つの分配数の和は 4.00000。k64 は 3.9998〜3.9999 (`tradke` の横運動量の反作用の符号: §6 の B111)。

**限界・未確認**。

- $J_x$ は $\nu_s$ に依る。同じリングで RF を 3 MV ($\nu_s = 0.030$) にすると、扇形の $J_x$ は 0.854846 で、(13.6e) と $2\times10^{-3}$ 違う (12 MV では 1.09)。放射積分の式は $\nu_s \to 0$ の極限で、有限の $\nu_s$ の補正は [14_emittance.md](14_emittance.md) §6。
- 勾配のある偏向磁石 (K1 ≠ 0)、フリンジ F1 と端の角の組み合わせ、$\tan e$ の高次 (面までの直進の行路の厳密な形: v2 の B220) は、この節では確かめていない。
- 端の項の導出は、端の角による水平の蹴りを薄いレンズとした 1 次の議論である。

### 4.9 FLUC の光子数の抽出の打ち切り: 平均の損失と励起の偏り

`tdusrn` (§4.5) は、累積確率が `cutoff` $= 0.9999$ を超えると光子を足すのを止める。期待光子数 $N$ (`anp`) が小さいスライスでは、これが光子数の分布を切り詰めて、放射の平均の損失と励起を小さくする (docs/30 の B347)。1 段ずつ見る。

1. **アルゴリズムの出す光子数**。ポアソン分布の累積を $P_n = \sum_{k\le n}e^{-N}N^k/k!$ とする。一様乱数 $p$ に対するポアソン分布の逆関数は $n^*(p) = \min\{n : P_n \ge p\}$。`tdusrn` は、光子を足す前に `p ≤ pn` を調べ (成り立てば終わり)、足した後に `pn > cutoff` を調べる (成り立てば、$p$ がまだ $P_n$ より大きくても終わり)。したがって出す光子数は

$$
n = \min\bigl(n^*(p),\ K\bigr),\qquad K = \min\{k \ge 1 : P_k > c\},\quad c = 0.9999.
\tag{13.6f}
$$

   打ち切りの判定は光子を足した後なので、$K \ge 1$ (どんなに $N$ が小さくても、1 個めは出せる)。
2. **$K$ の値**。$1 - P_1 = 1 - e^{-N}(1 + N) = N^2/2 - N^3/3 + \cdots$ なので、$N < \sqrt{2(1 - c)} = 0.01414$ なら $P_1 > c$ で $K = 1$。同じように $1 - P_2 \simeq N^3/6$ から $N < 0.0843$ で $K = 2$、$1 - P_3 \simeq N^4/24$ から $N < 0.222$ で $K = 3$。
3. **光子数の平均**。$\langle n\rangle = \sum_n\min(n, K)\,P(n) = N - \sum_{n > K}(n - K)\,P(n)$。$K = 1$ では $n$ は 0 か 1 で、$P(n = 1) = 1 - e^{-N}$ なので

$$
\frac{\langle n\rangle}{N} = \frac{1 - e^{-N}}{N} = 1 - \frac N2 + \frac{N^2}6 - \cdots\qquad (K = 1).
\tag{13.6g}
$$

   不足は $N/2$ で、$N = 0.0141$ の直前で最大 0.7%。$K = 2$ では不足 $\sum_{n\ge3}(n - 2)P(n) \simeq N^3/6$、相対で $N^2/6$ (最大は $N = 0.084$ の 0.12%)。$K = 3$ では相対で $N^3/24$ (最大 0.05%)。$N$ が大きいほど小さい。
4. **エネルギー損失の分散**。1 スライスの損失を $S = \sum_{i \le n}x_i$ ($x = u/u_c$、$m_1 = \langle x\rangle = 8/(15\sqrt3)$、$m_2 = \langle x^2\rangle = 11/27$) とする。切り詰めのないポアソン分布では $\mathrm{Var}\,S = N m_2$ (§3.2)。$K = 1$ では、$q \equiv 1 - e^{-N}$ として $\langle S\rangle = q\,m_1$、$\langle S^2\rangle = q\,m_2$ なので

$$
\frac{\mathrm{Var}\,S}{N m_2} = \frac{q\,m_2 - q^2m_1^2}{N m_2} = 1 - N\Bigl(\frac12 + \frac{m_1^2}{m_2}\Bigr) + O(N^2),\qquad \frac{m_1^2}{m_2} = \frac{64}{675}\cdot\frac{27}{11} = 0.2327.
\tag{13.6h}
$$

   ($q = N - N^2/2 + \cdots$ を入れる: $q m_2 = N m_2(1 - N/2)$、$q^2m_1^2 = N^2m_1^2 + \cdots$。) 不足は $0.733\,N$。
5. **数値** ([rad_07_photon_sampler_moments.out.txt](outputs/rad_07_photon_sampler_moments.out.txt))。ASTRID2 (0.58 GeV) の偏向磁石 ($L = 0.85$ m、30°、$K_1 \ne 0$) は、光子数の期待値が 6.260 個、$K_1 \ne 0$ なので 1 mrad ごとの 524 スライスで、$N = 0.01195$ ($K = 1$)。(13.6g)・(13.6h) の予想は、平均の比 $0.99405$、分散の比 $0.99124$。

   | 量 | 予想 (13.6g)・(13.6h) | pysad の k64 (偏向磁石 1 台、200 万粒子) | K64 の gs (リング 1 周、20 万粒子) | pysad の v2 (打ち切りなし。種を変えた 6 回、計 600 万粒子) |
   |---|---|---|---|---|
   | 平均の損失 (FLUC ON $/$ 決定論的) | 0.99405 | $0.99406 \pm 0.0006$ | $0.99407 \pm 0.0005$ | $0.9999 \pm 0.0002$ |
   | $\langle\delta^2\rangle$ (追跡 $/$ `Emittance[]` の励起の行列) | 0.99124 | $0.9901 \pm 0.001$ | $0.989 \pm 0.003$ | $0.9992 \pm 0.0010$ |

   (出力のファイルには、k64 と v2 の 200 万粒子の 1 回ずつが入っている。v2 のその 1 回は 1.00001 ± 0.0006・0.9979 ± 0.001。表の v2 の列は、種を変えた 6 回 (各 100 万粒子) の平均と、回の間のばらつきから出した誤差。)

   抽出の式 `drndsr` そのものは原因ではない: $\int_0^1x(p)\,dp = 0.307924$ (厳密 $m_1 = 0.307920$)、$\int_0^1x(p)^2dp = 0.407414$ (厳密 $m_2 = 0.407407$) で、5 桁合う (数値積分)。`Emittance[]` の励起の行列の値 $5.38874\times10^{-13}$ は、理論 $N_\gamma\,m_2\,u_c^2/E^2 = 5.38875\times10^{-13}$ ($N_\gamma = 6.260$、$u_c = 266.61$ eV) と 6 桁で合う。
6. **どこで効くか**。スライスの期待光子数が 0.014 より少ないとき。$K_1 \ne 0$ の偏向磁石は 1 mrad ごとに分割する (05 章 §8) ので、1 スライスの光子数は (13.3) から $\tfrac{5}{2\sqrt3}\alpha\gamma\times10^{-3} = 1.053\times10^{-5}\,\gamma$ で、$\gamma < 1340$ (0.69 GeV 以下) のとき $K = 1$ になる。3 GeV では $N = 0.062$ ($K = 2$) で不足は 0.06%、8 GeV では $N = 0.165$ ($K = 3$) で 0.02%。$K_1 = 0$ の偏向磁石は §4.6 の分割 (1 スライスの光子数が 1 程度) なので $10^{-4}$ の桁。
7. **pysad**。v2 は打ち切らない ($n = n^*(p)$。上限 $10^4$ 個の安全弁だけ)。k64 は K64 のまま。v2 では、同じ種でも、打ち切りが効く場合 (1 回の抽出につき $10^{-4}$ 以下の確率) から先の乱数の列が k64 と変わる。

## 5. 運動量の縮みと RADCOD

放射で $p$ が縮むと、リングでは RF が補う。`radcod` (RADCOD ON) は、閉軌道を求めるとき放射の損失を含めて固定点を探す (12 章 §3)。放射のないとき、閉軌道の $z$ は RF の同期位相で決まる。

放射テーパー (`radtaper`) は、放射による $p_0(s)$ の変化 (設計運動量が下流に向かって縮む) を取り入れる。この章では扱わない (読みだけ)。

## 6. CALC の励起 (`tradke`): $D$ と $B$

**先に注意** (K64 の `tradke` は追跡の `tradk1` と式が違う):
- 平均損失は `dg = -cave*anp*uc` (1 次。追跡は §4.2 の $dg = -de/(1 + 2de)$)。
- **横運動量の反作用の符号**: `tradke` は `ddpx = +.5*dpx*dg` (`photons.f:1417`)、追跡は `ddpx = -.5*dpx*dg` ($dg < 0$)。§4.3 の導出 (運動量が縮むと同じ磁場が運動量の小さい粒子をより強く曲げるので $-\tfrac12dp_x\,dg$) は追跡の符号を支持し、**`tradke` の符号が K64 の誤り** ([docs/30_sad_bug_report.md](../docs/30_sad_bug_report.md) の B111。RADCOD ON の閉軌道が追跡で閉じない。v2 は `tradke` の符号を反転して修正、k64 モードは K64 のまま)。
- 微分 (減衰の行列) の節に 4 点の誤り・近似がある (B138、§6.3)。SOL 内の `dbeam(8)` の添字の誤記 (B39、§6.2)。

以下は式の構造の説明で、**K64 の `tradke` の式をそのまま写したものではなく、上の符号は追跡と §4.3 の導出に合わせた形**で書く。式ごとの対応は次のとおり。

| 式 (この節) | K64 の `tradke` | この章の書き方 |
|---|---|---|
| 平均損失 $dg = -\mathtt{cave}\,N_\gamma u_c$ (§6.1) | 同じ | K64 と同じ |
| 励起 (13.7) と `dbeam(21)`・`(17)`・`(19)`・`(3)`・`(10)` (§6.2) | 同じ | K64 と同じ |
| `dbeam(8)` の $b$ の項 (§6.2) | `beam(9)` を `beam(10)` と書く (B39。$b_{zh} = 0$ では効かない) | 正しい式と K64 の式を並べて書く |
| 横運動量の反作用 $\Delta p_x' = \sigma\,\tfrac12dp_x\,dg$ の符号 $\sigma$ (§6.3) | $\sigma = +1$ (B111) | $\sigma$ を残して書く。追跡と v2 の `tradke` は $\sigma = -1$ |
| $dg$ の微分 `ddg`・`danp`・`duc` の連鎖律 (§6.3) | 同じ | K64 と同じ |
| $dx_{pa}$ の第 1 項の分母 (§6.3) | $x_{pa}p_r^2$ (B138 の (4)) | 正しい式 ($x_{pa}p_r^4$) |
| $d(\Delta p_x')$ の第 2 項 (§6.3) | `ddpx*ddg` (B138 の (2)) | 正しい式 ($dp_x\,d(dg)$) |
| `tr1` を使う座標 (始点・終点)、$c_1$ の微分 | B138 の (1)・(3) | この章では導いていない (docs/30 の記述による) |

v2 は、表の右の列の形 (B111・B138・B39 を直した形) で計算する。k64 モードは K64 のまま。

### 6.1 平均損失

CALC (`tradke`) は、追跡 (`tradk1`) と同じ幾何で、$\theta$、$\rho_r$ ($al_1$)、$h_1$、$N_\gamma = \mathtt{anrad}\,h_1\theta$、$u_c = \mathtt{cuc}\,h_1^3\theta/(p_0\,al_1)$ を作り、平均損失 $dg = -\mathtt{cave}\cdot N_\gamma\cdot u_c$ (`dg = -cave*anp*uc`)、その位相空間の微分 (減衰の行列 $D$ の 1 要素ぶん: `tr1`。1 周で積んだものが `trans(:,7:12)`)、励起の行列 (`dee`、`dbeam`。1 周で積んだものが `beam` で、14 章の $B$・$\Delta$) を作る。**記号**: $D$ (減衰 = 放射による微分)、$B$ (励起の和) は 14 章・pysad (`st.D`、`st.B`) と同じ向きに使う。

### 6.2 励起 (`dee`、`dbeam`)

**励起** (`dee = anp*uc**2*cuu`): 区間の $\delta$ の分散 $\mathrm{Var}(\Delta u) = N_\gamma\langle u^2\rangle$ ((13.4)、$p_0c$ 単位)。**(13.7) の導出**。

1. 光子は速度の向きに出るので、$q = p_x/p$ は変わらず、$p_x = q\,p$ が $p$ に比例して変わる。粒子 1 個について、$\delta$ が $\Delta\delta$ だけ変わると $p_r = 1 + \delta$ が $\Delta\delta$ 変わるので $\Delta p_x = q\,\Delta p_r = (p_x/p_r)\Delta\delta \simeq p_x\Delta\delta$、同様に $\Delta p_y \simeq p_y\Delta\delta$ ($p_r \simeq 1$)。
2. **仮定** (独立性): 損失 $\Delta\delta$ は、光子数と各光子のエネルギー ($u/p_0c$。$u_c$ は区間の軌道の幾何 ($\theta$、$al_1$、$h_1$) で決まる) だけで決まり、集団の中の個々の粒子の $p_x$、$p_y$ には依らない。すなわち $\Delta\delta$ と $(p_x, p_y)$ は独立で、$E[f(p_x,p_y)\,\Delta\delta^2] = E[f]\,E[\Delta\delta^2]$。言い換えると、粒子ごとの軌道からの偏差が $u_c$ を変える効果は無視する (この無視の大きさは見積もっていない。**未確認**)。
3. 2 次のモーメントは各因子を並べて

$$
\begin{aligned}
\langle\Delta\delta^2\rangle &= E[\Delta\delta^2] = \mathtt{dee}\ \ (13.4\ の\ \mathrm{Var}(\Delta u)\ を\ p_0c\ で割ったもの),\\
\langle\Delta p_x\,\Delta\delta\rangle &= \langle p_x\,\Delta\delta^2\rangle = \langle p_x\rangle\langle\Delta\delta^2\rangle,\\
\langle\Delta p_x\Delta p_y\rangle &= \langle p_xp_y\,\Delta\delta^2\rangle = \langle p_xp_y\rangle\langle\Delta\delta^2\rangle,\qquad
\langle\Delta p_x^2\rangle = \langle p_x^2\,\Delta\delta^2\rangle = \langle p_x^2\rangle\langle\Delta\delta^2\rangle
\end{aligned}
$$

($\Delta\delta$ の 1 次の平均 $\langle\Delta\delta\rangle$ は平均損失 $dg$ で別に扱い、$\Delta\delta$ のゆらぎのみ $\Delta\delta^2 \to \mathrm{Var}$ とする。) すなわち

$$
\langle\Delta\delta^2\rangle = \mathtt{dee},\qquad
\langle\Delta p_x\,\Delta\delta\rangle = \langle p_x\rangle\,\mathtt{dee},\qquad
\langle\Delta p_x\Delta p_y\rangle = \langle p_xp_y\rangle\,\mathtt{dee},\qquad
\langle\Delta p_x^2\rangle = \langle p_x^2\rangle\,\mathtt{dee}
\tag{13.7}
$$

仮定の数値確認 ([rad_03_gaps.out.txt](outputs/rad_03_gaps.out.txt) (g)): $\Delta\delta$ を $p$ に依らず引くと $\langle\Delta p_x\Delta p_y\rangle = 3.963\times10^{-14}$ ($\langle p_xp_y\rangle\langle\Delta\delta^2\rangle = 3.972\times10^{-14}$)、$\langle\Delta p_x\Delta\delta\rangle = 7.987\times10^{-11}$ ($7.999\times10^{-11}$) で一致する。$\Delta\delta$ が $p_x$ に依る場合 ($\Delta\delta \to \Delta\delta\,(1 + 300p_x)$ の人工例) は $\langle\Delta p_x^2\rangle$ が積と 78% 違う。仮定が破れる場合は (13.7) が成り立たない。

ここで $\langle\cdot\rangle$ は粒子の集団と、スライス内の位置 ($s$) の両方についての平均。$p_x$ は軌道 ($p_{xi}$ から $p_x$ まで線形に変わるとする) と、集団の広がり $\delta p_x$ の和なので、$\langle p_x\rangle = (p_{xi} + p_x)/2$、$\langle p_x^2\rangle = \dfrac{p_{xi}^2 + p_{xi}p_x + p_x^2}3 + \langle\delta p_x^2\rangle$ (軌道の $s$ 平均 $\tfrac1L\int p_x(s)^2ds$ に、ビーム行列の $\langle\delta p_x^2\rangle$ が加わる)。Fortran (`photons.f:1506-1516`): $pxm = p_{xi} + p_x$ として

- `dbeam(21) = dee` ($\langle\delta^2\rangle$)、`dbeam(17) = pxm*dee*0.5` ($\langle p_x\delta\rangle$)、`dbeam(19) = pym*dee*0.5` ($\langle p_y\delta\rangle$)。
- `dbeam(3) = (beam(3) + b*(2*beam(5) + b*beam(6)) + (pxm**2 + pxi**2 + px**2)/6)*dee`: $(pxm^2 + p_{xi}^2 + p_x^2)/6 = [(p_{xi} + p_x)^2 + p_{xi}^2 + p_x^2]/6 = (p_{xi}^2 + p_{xi}p_x + p_x^2)/3$ が軌道の $s$ 平均。**`beam(3)`** $= \langle p_x^2\rangle$ (ビーム行列の $\langle xx\rangle = $ `beam(1)`、$\langle xp_x\rangle = $ `beam(2)`、$\langle p_xp_x\rangle = $ `beam(3)`、$\langle xy\rangle = $ `beam(4)`、…の 21 成分の並び) は、集団の広がりの $\langle\delta p_x^2\rangle$。ソレノイドの磁場 $b_{zh}$ があるとき、力学的運動量は $p_x + b\,y$ ($b = b_{zh}/2$) なので $\langle(p_x + by)^2\rangle = \langle p_x^2\rangle + 2b\langle p_xy\rangle + b^2\langle y^2\rangle$ (`beam(3) + b*(2*beam(5) + b*beam(6))`)。
- `dbeam(10)` (py の対応する式)。`dbeam(8)` $= \langle\Delta p_x\Delta p_y\rangle$ は $\langle(p_x + by)(p_y - bx)\rangle = \langle p_xp_y\rangle - b\langle xp_x\rangle + b\langle yp_y\rangle - b^2\langle xy\rangle$ のはずだが、K64 は `beam(2) - beam(10) + b*beam(4)` と $\langle yp_y\rangle$ (`beam(9)`) の代わりに $\langle p_y^2\rangle$ (`beam(10)`) と書く (B39。$b_{zh} = 0$ では効かない)。

**Fortran の 1 行 (`photons.f:1509-1510`) と、正しい式の対応**:

```
dbeam(8) =(beam(8)-b*(beam(2)-beam(10)+b*beam(4))
     $     +(pxm*pym+pxi*pyi+px*py)/6.d0)*dee
```

ビーム行列 `beam(1..21)` は $(x, p_x, y, p_y, z, \delta)$ の 2 次モーメントを、行ごとの下三角に並べたもの: `beam(1)` $= \langle x^2\rangle$、`beam(2)` $= \langle xp_x\rangle$、`beam(3)` $= \langle p_x^2\rangle$、`beam(4)` $= \langle xy\rangle$、`beam(5)` $= \langle p_xy\rangle$、`beam(6)` $= \langle y^2\rangle$、`beam(7)` $= \langle xp_y\rangle$、`beam(8)` $= \langle p_xp_y\rangle$、`beam(9)` $= \langle yp_y\rangle$、`beam(10)` $= \langle p_y^2\rangle$、…、`beam(17)` $= \langle p_x\delta\rangle$、`beam(19)` $= \langle p_y\delta\rangle$、`beam(21)` $= \langle\delta^2\rangle$。これを (13.7) の $\langle(p_x + by)(p_y - bx)\rangle$ の展開

$$
\langle p_xp_y\rangle - b\langle xp_x\rangle + b\langle yp_y\rangle - b^2\langle xy\rangle
= \mathtt{beam(8)} - b\,\bigl(\mathtt{beam(2)} - \mathtt{beam(9)} + b\,\mathtt{beam(4)}\bigr)
$$

と並べると、Fortran は括弧の中の `beam(9)` を `beam(10)` と書いている。差は (Fortran) $-$ (正しい式) $= b\,(\mathtt{beam(10)} - \mathtt{beam(9)})$ ($b \ne 0$ のときだけ残る)。同じ対応で `dbeam(3)` の $\langle(p_x + by)^2\rangle$ = `beam(3) + b*(2*beam(5) + b*beam(6))` と、`dbeam(10)` の $\langle(p_y - bx)^2\rangle$ = `beam(10) + b*(-2*beam(7) + b*beam(1))` は正しい式と差 0 (sympy。[rad_03_gaps.out.txt](outputs/rad_03_gaps.out.txt) (g))。軌道の項 $(pxm^2 + pxi^2 + px^2)/6$ と `dbeam(17)` $= pxm\cdot dee\cdot0.5$ は上の $s$ 平均の結果 (sympy で $\int_0^1p_x(t)^2dt - (pxm^2 + pxi^2 + px^2)/6 = 0$、$\int_0^1p_x\,dt - pxm/2 = 0$、$p_xp_y$ の積も同様)。

したがって励起が「軌道の $p_x$ だけで決まる」のではなく、**集団の広がり**にも依存する ($\langle\Delta p_x^2\rangle$ の $\langle\delta p_x^2\rangle\,\mathtt{dee}$ の項)。

この励起の行列を、1 周の $\Sigma = M\Sigma M^\top + \Delta$ に組む話は [14_emittance.md](14_emittance.md)。

**確認**: (13.7) の $\langle\Delta\delta^2\rangle$ の部分 (`dee`) は (d)(h) の標準偏差・分散で確認した。$\langle\Delta p_x\Delta\delta\rangle$、$\langle\Delta p_x^2\rangle$ の係数は、厚い要素ではその後の輸送で位相空間の相関が混ざる (偏向磁石内の $R_{26}$ による $\delta$ と $p_x$ の相関: 初期 $p_x$ ゼロでも出る) ので、追跡の統計から直接は読めない。そこで**薄い偏向磁石** ($\theta = 10^{-3}$、$L = 6\times10^{-4}$ m、$N_\gamma = 0.0618$、粒子 $4\times10^5$ 個。入口の $p_x$ は出口までにほぼ変わらない) の FLUC ON の追跡で、出口の分散・共分散を $\mathrm{Var}(\delta)$ で割った値を調べた ([rad_03_gaps.out.txt](outputs/rad_03_gaps.out.txt) (h)): $(p_{x0}, p_{y0}) = (0.20, 0.10)$ で $\langle\Delta p_x\Delta\delta\rangle/\mathrm{Var} = 0.2005$ ($p_{x0} = 0.20$)、$\langle\Delta p_x^2\rangle/\mathrm{Var} = 0.0402$ ($p_{x0}^2 = 0.0400$)、$\langle\Delta p_x\Delta p_y\rangle/\mathrm{Var} = 0.02005$ ($p_{x0}p_{y0} = 0.0200$)。$(-0.15, 0.20)$ では $-0.1495$ ($-0.15$)、$0.0224$ ($0.0225$)、$-0.0299$ ($-0.0300$)。(13.7) の係数が 1% 程度で確認できた (標本誤差 2〜3%)。**確認の範囲**: 偏向磁石 1 台で、集団の広がり $\langle\delta p_x^2\rangle$ の項 (`beam(3)` など) とソレノイドの項は確認していない (**未確認**)。(13.7) は $\Delta p_x = p_x\Delta\delta$ と軌道・集団の平均の導出と、Fortran の式の項ごとの読みである。

### 6.3 減衰 ($D$): 連鎖律

減衰の行列は、平均損失 $dg = -\mathtt{cave}\,N_\gamma\,u_c$ の位相空間の微分。$N_\gamma = \mathtt{anrad}\,h_1\theta$、$u_c = \mathtt{cuc}\,h_1^3\theta/(p_0\,al_1)$ なので $dg = -\mathtt{cave}\,\mathtt{anrad}\,\mathtt{cuc}\,h_1^4\theta^2/(p_0\,al_1)$ で、$\theta$ ($d\theta$ = `dtheta`)、$h_1$ ($p_r$ 経由。$h_1 = \sqrt{1 + p_0^2p_r^2}$ から $d\ln h_1/dp_r = p_0^2p_r/h_1^2 = $ `dh1r`)、$al_1$ ($d\,al_1$ = `dal`) に依存する。連鎖律で

$$
dN_\gamma = \mathtt{anrad}\,(h_1\,d\theta + \theta\,h_1\,\mathtt{dh1r}\,dp_r),\quad
du_c = u_{ct}\,d\theta - u_c\,\frac{d\,al_1}{al_1} + 3u_c\,\mathtt{dh1r}\,dp_r,\quad
d(dg) = -\mathtt{cave}\,(dN_\gamma\,u_c + N_\gamma\,du_c)
$$

($u_{ct} = u_c/\theta$。) コードの `danp = anrad*h1*dtheta`、`danp(6) += anp*dh1r`、`duc = uct*dtheta - uc*dal/al1`、`duc(6) += 3*uc*dh1r`、`ddg = -cave*(danp*uc + anp*duc)` は、この連鎖律そのままである (sympy で、$dg$ の $\theta$、$al_1$、$p_r$ での偏微分とコードの式の差が 0: [rad_02_derivations.out.txt](outputs/rad_02_derivations.out.txt) (d))。$\theta = \arcsin(x_{pa})$、$x_{pa} = |\vec x_p|/p_r^2$ ($\vec x_p$ は外積 `xpx, xpy, xpz`) の微分は $d\theta = dx_{pa}/\sqrt{1 - x_{pa}^2}$ (`das`)、$dx_{pa}$ は次のとおり導く (結果は下の式)。$dx_{pa}$ の導出 (1 行ずつ): $x_{pa} = |\vec x_p|/p_r^2$ から $\ln x_{pa} = \tfrac12\ln(\vec x_p\cdot\vec x_p) - 2\ln p_r$ なので、微分して

$$
\frac{dx_{pa}}{x_{pa}} = \frac{\vec x_p\cdot d\vec x_p}{|\vec x_p|^2} - \frac{2\,dp_r}{p_r}
\ \Longrightarrow\
dx_{pa} = \frac{\vec x_p\cdot d\vec x_p}{|\vec x_p|}\,\frac1{p_r^2} - \frac{2x_{pa}}{p_r}dp_r
= \frac{\vec x_p\cdot d\vec x_p}{x_{pa}\,p_r^4} - \frac{2x_{pa}}{p_r}dp_r
$$

($|\vec x_p| = x_{pa}p_r^2$ を使った。) 外積の成分の微分は $\vec x_p = (p_yp_{z0} - p_zp_{yi},\ p_zp_{xr0} - p_xp_{z0},\ p_xp_{yi} - p_yp_{xr0})$ (Fortran `xpx, xpy, xpz`、`photons.f:1401-1403`) の積の微分で、$dp_z = (p_r\,dp_r - p_x\,dp_x - p_y\,dp_y)/p_z$ ($p_z = \sqrt{p_r^2 - p_x^2 - p_y^2}$ の微分)。数値 (中心差分との比較、[rad_03_gaps.out.txt](outputs/rad_03_gaps.out.txt) (f)、$p_{xi} = 0.012$、$p_{yi} = -0.004$、$p_x = 0.017$、$p_y = 0.006$、$p_r = 0.997$): $\partial x_{pa}/\partial p_{xi} = +0.982727973$ (中心差分と $6\times10^{-12}$ 差)、$\partial/\partial p_x = -0.982809560$、$\partial/\partial p_r = +4.42501855\times10^{-3}$ (差 $3\times10^{-11}$) など 5 つの変数すべてで $3\times10^{-11}$ 以内。K64 の式 ($x_{pa}p_r^2$ で割る) では $p_r \ne 1$ で $\partial/\partial p_r$ が $2.07\times10^{-3}$ と大きくずれる (上の (4))。

**横運動量の更新の微分**。$\Delta p_x' = \sigma\,\tfrac12dp_x\,dg$ ($\sigma = -1$ が追跡と v2 の `tradke`、$\sigma = +1$ が K64 の `tradke`: B111。pysad の変数は `rsgn`) の中の $dp_x$ は、スライスの**出口の $p_x$** (コードの `px`、`cod(2) + bzh*cod(3)`) から**入口の運動量を断面の回転角 $\varphi$ ($c_p = \cos\varphi$、$s_p = \sin\varphi$) だけ回した $p_{xr0}$** を引いたもの: `dpx = px - pxr0`、`pxr0 = cp*pxi + sp*pz00` (`photons.f:1394, 1399`、$p_{z00}$ は入口の $p_z$)。$p_{xr0}$ の微分は `dpxr0 = cp*dpxi + sp*dpz00` で、$dp_{z00} = (-p_{xi}\,dp_{xi} - p_{yi}\,dp_{yi} + p_r\,dp_r)/p_{z00}$ (`photons.f:1445-1447`)。出口の $p_x$ の微分は伝搬の行列 `tr2` の 2 行目 `tr2(2,:)`。したがって $dp_x$ の微分は $d(dp_x) = \texttt{tr2(2,:)} - dp_{xr0}$ (**この $dp_x^{\rm end}$ は `tr2(2,:)`、$dp_{xr0}$ は `dpxr0`**)、積の微分で

$$
d(\Delta p_x') = \tfrac\sigma2\bigl[d(dp_x)\,dg + dp_x\,d(dg)\bigr] = \tfrac\sigma2\bigl[(dp_x^{\rm end} - dp_{xr0})\,dg + dp_x\,d(dg)\bigr]
$$

K64 の `dddpx` (`photons.f:1467`) は第 2 項が `ddpx*ddg` ($= \tfrac12dp_x\,dg\,d(dg)$) で、$dg$ が余計にかかる (誤りの (2))。

**K64 の `tradke` の微分の 4 点の誤り・近似** (B138): (1) 区間の始点の座標に関する微分 `tr1` を、終点の座標に関する微分を要する $D$・$B$ の更新にそのまま使う (正しくは $\mathtt{tr1}\cdot\mathtt{tr2}^{-1}$)。(2) `dddpx` の第 2 項が `ddpx*ddg` ($= \tfrac12dp_xdg\,d(dg)$) で、上の $dp_x\,d(dg)$ ではない。(3) `tr1(1,:)` の $x' = x + \Delta p_x'\,c_1$ ($c_1 = al_1/(3p_r)$) の $c_1$ の微分が無い。(4) `dxpa` の第 1 項が `/xpa/pr**2` で、上の $/(x_{pa}p_r^4)$ ではない ($\delta \ne 0$ の軌道で $2\delta$ の相対誤差)。(2)(4) は上の連鎖律との比較で確認した。(1)(3) は docs/30 の記述による (ここでは導出していない)。v2 は修正済み (`exactd`)、k64 モードは K64 のまま。**`tr1` の各成分を 1 つずつ手で導出し、数値微分と照合することはしていない** (**未確認**)。

### 6.4 厚い偏向磁石 1 台の励起の行列: 閉じた式と刻みの偏りと追跡の統計

§6.2 の (13.7) は 1 刻み (スライス) の励起で、厚い磁石 1 台ぶんの励起の行列 $B$ (出口での 2 次のモーメントの増加) は、それを磁石の中の輸送で運んで足したものになる。扇形で磁場が一様な偏向磁石 (勾配つきを含む) では、この和が閉じた式で書ける。この節では、その式を導いて、(i) `Emittance[]` の経路 (`tradke`) の $B$、(ii) 追跡 (FLUC ON) の粒子の統計、の 2 つと比べる。§6.2 の末尾で「厚い要素では…追跡の統計から直接は読めない」とした部分の確認にあたる。結果を先に書くと、

- 追跡 (v2) の統計は、閉じた式と 0.1% 以内 (統計の誤差の範囲) で合う。
- `Emittance[]` の経路は、1 刻みの励起を**刻みの終わり**に足す (刻みの中の輸送を入れない) ので、要素 1 台の $B$ が刻みの 1 次で小さくなる ((13.7e))。K64 の既定の分割では、勾配なしの偏向磁石 1 台で $-14$〜$-43\%$ (v2 の既定の分割では $-1.0$〜$-3.4\%$)。リング 1 周の平衡エミッタンスでは 1 次の項が打ち消し合って、残りは刻みの 2 次になる。
- K64 の追跡は、勾配つきの偏向磁石の中で出た光子が横の運動を励起しない (B76 の帰結。v2 は修正済み)。リング 1 周では、追跡の共分散が `Emittance[]` の励起の行列と 9〜31% 違う。
- K64 の乱数は周期が $2^{30}$ で、FLUC の追跡の統計の精度はそこで頭打ちになる ((8))。
- 追跡の 1 周の写像から出した減衰率は、v2 では `Emittance[]` と 6 桁合う。K64 の追跡は水平の減衰が 0.727 倍 (ASTRID2) で、励起と合わせると、追跡で作る平衡の水平エミッタンスが 1.53 倍になる計算 (大きなリング A では 1.054 倍。(9))。

**(1) 光子 1 個のあとの軌道**。設計軌道 ($x = p_x = 0$、$\delta = 0$) の上を進む粒子が、入口から $s$ の位置で光子を 1 個出して、$\delta$ が $-u$ ($u > 0$ は光子のエネルギーを $p_0c$ で割ったもの) だけ変わるとする。出た瞬間には $x$ は変わらず、$p_x$ も (13.7) の $\Delta p_x = p_x\Delta\delta$ で $p_x = 0$ なので変わらない。そのあと、出口までの残りの長さ $t = L - s$ を、運動量が $\delta = -u$ だけずれた粒子として進む。

偏向磁石の中の運動方程式は、[05_bend.md](05_bend.md) の (5.5) $q_x' = \texttt{drhop} + \texttt{akxsq}\,x$ ($q_x = p_x/p = x'$、$\texttt{drhop} = h - h_b/p$、$\texttt{akxsq} = -(hh_b + K)/p$、$p = 1 + \delta$) から $x'' = \texttt{drhop} + \texttt{akxsq}\,x$。磁場が設計値 ($h_b = h$) のとき、$\delta$ と $x$ の 1 次までで

$$
\texttt{drhop} = h - \frac{h}{1+\delta} = \frac{h\,\delta}{1+\delta} \simeq h\,\delta,\qquad
\texttt{akxsq}\,x = -\frac{h^2 + K}{1+\delta}\,x \simeq -(h^2 + K)\,x
$$

($\delta\cdot x$ は 2 次なので落とした)。以下、5 章の $K$ ($= \mathrm{K1}/L$) を、この章のほかの記号と区別して $k$ と書く。行路の差は、曲がった基準軌道では $x$ だけ外側の行路が $(1 + hx)\,ds$ なので、$z$ (先行する向きが正) は $z' = -hx$ で変わる (速さの差の項 $\delta/\gamma^2$ は $hx$ に比べて落とす。下の数値例では $1/\gamma^2 = 7.8\times10^{-7}$)。まとめると

$$
x'' + K_x\,x = h\,\delta,\qquad K_x \equiv h^2 + k,\qquad z' = -h\,x
\tag{13.7a}
$$

この解を書くために、同次方程式 $f'' + K_xf = 0$ の 2 つの解 $C(t)$ ($C(0) = 1$、$C'(0) = 0$)、$S(t)$ ($S(0) = 0$、$S'(0) = 1$) を使う:

$$
C(t), S(t) = \begin{cases}\cos\sqrt{K_x}\,t,\ \ \sin(\sqrt{K_x}\,t)/\sqrt{K_x} & (K_x > 0)\\ 1,\ \ t & (K_x = 0)\\ \cosh\sqrt{-K_x}\,t,\ \ \sinh(\sqrt{-K_x}\,t)/\sqrt{-K_x} & (K_x < 0)\end{cases}
\qquad S' = C,\quad C' = -K_xS,\quad C^2 + K_xS^2 = 1
$$

(13.7a) の特解は定数 $x_p = h\delta/K_x$ ($x_p'' = 0$ なので $K_xx_p = h\delta$)。一般解は $x = h\delta/K_x + aC + bS$。光子を出した点 ($t = 0$) で $x = 0$、$x' = 0$ なので $a = -h\delta/K_x$、$b = 0$。すなわち $x(t) = (h\delta/K_x)(1 - C(t))$、$x'(t) = (h\delta/K_x)K_xS(t) = h\delta\,S(t)$。$z$ は $z' = -hx$ を積分して ($\int_0^t(1 - C)\,dt' = t - S(t)$。$S' = C$ から) $z(t) = -(h^2\delta/K_x)(t - S(t))$。$\delta = -u$ を入れて

$$
\begin{aligned}
x(t) &= -u\,d(t), & p_x(t) &= -u\,d'(t), & z(t) &= +u\,e(t), & \delta &= -u,\\
d(t) &= \frac{h}{K_x}\bigl(1 - C(t)\bigr), & d'(t) &= h\,S(t), & e(t) &= \frac{h^2}{K_x}\bigl(t - S(t)\bigr)
\end{aligned}
\tag{13.7b}
$$

$d(t)$ は、分散 0 から出発して長さ $t$ のあいだに育つ分散、$e(t) = h\int_0^td\,dt'$ は行路の短縮の係数。以下、$(x, p_x, z, \delta)$ の応答を $-u\,w(t)$、$w(t) = (d(t),\ d'(t),\ -e(t),\ 1)$ と書く。

**(2) 独立な光子の和**。光子は磁石の中で一様に、互いに独立に出る (§3.2 のポアソン過程)。長さ $ds$ の区間の光子数は平均 $(N_\gamma/L)\,ds$ のポアソン分布で、光子のエネルギーは互いに独立。出口の状態は、光子ごとの寄与の和 $X_i = -\sum_ku_k\,w_i(t_k)$ である。磁石を短い区間に分けると、区間どうしは独立で、1 つの区間 (残りの長さ $t$) の寄与 $-w_i(t)\sum_{k\in ds}u_k$ の共分散は、(13.4) の複合ポアソン分布の分散 $\mathrm{Var}(\sum u_k) = (N_\gamma/L)\,ds\,\langle u^2\rangle$ に $w_iw_j$ を掛けたもの。独立な量の和の共分散は共分散の和なので、区間について足して

$$
B_{ij} = \frac{W}{L}\int_0^Lw_i(t)\,w_j(t)\,dt,\qquad W \equiv N_\gamma\langle u^2\rangle\ \ (磁石 1 台の\ \langle\delta^2\rangle\ の増加。(13.4))
\tag{13.7c}
$$

(平均 $-N_\gamma\langle u\rangle\,\cdot$ の部分は平均の損失による軌道のずれで、励起の行列には入らない。)

**(3) 積分**。$S' = C$、$C' = -K_xS$、$C^2 + K_xS^2 = 1$ だけで全部できる。$C_L = C(L)$、$S_L = S(L)$ と書く。

- $\int_0^LC\,dt = S_L$ ($S' = C$)。$\int_0^LS\,dt = (1 - C_L)/K_x$ ($(-C/K_x)' = S$)。
- $\int_0^LC^2dt = (L + S_LC_L)/2$: $(SC)' = C^2 - K_xS^2 = 2C^2 - 1$ を積分して $S_LC_L = 2\int C^2 - L$。
- $\int_0^LS^2dt = (L - S_LC_L)/(2K_x)$: $K_xS^2 = 1 - C^2$ を積分して $K_x\int S^2 = L - (L + S_LC_L)/2$。
- $\int_0^LCS\,dt = S_L^2/2$ ($(S^2/2)' = SC$)。
- $\int_0^Lt\,S\,dt = (S_L - LC_L)/K_x$: 部分積分 $\int tS = [-tC/K_x]_0^L + \int C/K_x$。

これらから、(13.7c) に要る積分は

$$
\begin{aligned}
\int_0^L(1 - C)^2dt &= L - 2S_L + \tfrac12(L + S_LC_L) = \tfrac32L - 2S_L + \tfrac12S_LC_L,\\
\int_0^L(1 - C)\,S\,dt &= \frac{1 - C_L}{K_x} - \frac{S_L^2}2 = \frac{(1 - C_L)^2}{2K_x}\quad(\text{右辺を展開して } C_L^2 = 1 - K_xS_L^2 \text{ を使う}),\\
\int_0^L(1 - C)\,dt &= L - S_L,\qquad \int_0^L(t - S)\,dt = \frac{L^2}2 - \frac{1 - C_L}{K_x},\\
\int_0^L(t - S)^2dt &= \frac{L^3}3 - \frac{2(S_L - LC_L)}{K_x} + \frac{L - S_LC_L}{2K_x},\\
\int_0^L(1 - C)(t - S)\,dt &= \frac{(L - S_L)^2}2\quad((t - S)' = 1 - C \text{ なので } \tfrac12[(t - S)^2]_0^L),\\
\int_0^LS\,(t - S)\,dt &= \frac{S_L - LC_L}{K_x} - \frac{L - S_LC_L}{2K_x}
\end{aligned}
$$

で、$w = (d, d', -e, 1)$ の係数 ($d = (h/K_x)(1 - C)$、$d' = hS$、$e = (h^2/K_x)(t - S)$) を掛けて

$$
\begin{aligned}
B_{xx} &= \frac WL\frac{h^2}{K_x^2}\Bigl(\tfrac32L - 2S_L + \tfrac12S_LC_L\Bigr), &
B_{xp_x} &= \frac WL\frac{h^2(1 - C_L)^2}{2K_x^2} = \frac WL\frac{d(L)^2}2, &
B_{p_xp_x} &= \frac WL\frac{h^2(L - S_LC_L)}{2K_x},\\
B_{x\delta} &= \frac WL\frac{h}{K_x}(L - S_L), &
B_{p_x\delta} &= \frac WL\frac{h(1 - C_L)}{K_x} = \frac WL\,d(L), &
B_{\delta\delta} &= W,\\
B_{z\delta} &= -\frac WL\frac{h^2}{K_x}\Bigl(\frac{L^2}2 - \frac{1 - C_L}{K_x}\Bigr), &
B_{zz} &= \frac WL\frac{h^4}{K_x^2}\int_0^L(t - S)^2dt, &
B_{xz} &= -\frac WL\frac{h^3}{K_x^2}\frac{(L - S_L)^2}2,\\
B_{p_xz} &= -\frac WL\frac{h^3}{K_x}\int_0^LS\,(t - S)\,dt
\end{aligned}
\tag{13.7d}
$$

**集束の弱い極限** ($|K_x|L^2 \ll 1$: $d \simeq ht^2/2$、$d' \simeq ht$、$e \simeq h^2t^3/6$) では、偏向角 $\theta = hL$ として

$$
B_{p_x\delta} \simeq \frac{W\theta}2,\quad B_{p_xp_x} \simeq \frac{W\theta^2}3,\quad B_{x\delta} \simeq \frac{W\theta L}6,\quad B_{xp_x} \simeq \frac{W\theta^2L}8,\quad B_{xx} \simeq \frac{W\theta^2L^2}{20},\quad B_{z\delta} \simeq -\frac{W\theta^2L}{24},\quad B_{zz} \simeq \frac{W\theta^4L^2}{252}
$$

最初の 3 つ ($\theta/2$、$\theta^2/3$、$\theta L/6$) は、§4.3 の追跡の 1 刻みの補正 (横運動量 $\tfrac12dp_x$、位置 $al/3$) と同じ「刻みの中で一様に出る光子の平均」である。

**(4) 数値: 閉じた式・`Emittance[]` の経路・追跡**。磁石は ASTRID2 の偏向磁石 (0.58 GeV、$L = 0.85$ m、ANGLE = 0.523599 (30°)、扇形 (E1 = E2 = 0)、K1 = $-1.4265$: $h = 0.615999$ /m、$k = -1.6782$ /m²、$K_x = -1.298745$ /m²) と、同じ磁石で K1 = 0 にしたもの ($K_x = +0.379455$ /m²)。$W$ は `Emittance[]` の経路の $B_{\delta\delta} = 5.38874\times10^{-13}$ を使う (式の検証は、ほかの成分と $W$ の比)。追跡は粒子 50 万個 × 種 6 個 (下の (8) の乱数の 2 本の列を交互に使う) で、± は種の間のばらつきから出した平均の誤差 ([rad_08_bend_excitation_matrix_closed_form.out.txt](outputs/rad_08_bend_excitation_matrix_closed_form.out.txt))。

| 成分 | 勾配つき: (13.7d) の $B/W$ | `Emittance[]`/式 − 1 | 追跡 (v2)/式 | 追跡 (k64)/式 | 勾配なし: $B/W$ | `Emittance[]`/式 − 1 (EMITDIV = 4) | 追跡 (v2)/式 | 追跡 (k64)/式 |
|---|---|---|---|---|---|---|---|---|
| $\langle xx\rangle$ [m²] | $1.107292\times10^{-2}$ | $-5.0\times10^{-3}$ | 1.0010 ± 0.0008 | 0.0000 | $9.585761\times10^{-3}$ | $-9.3\times10^{-2}$ | 1.0000 ± 0.0011 | 1.0004 ± 0.0007 |
| $\langle xp_x\rangle$ [m] | $3.401910\times10^{-2}$ | $-4.1\times10^{-3}$ | 1.0008 ± 0.0007 | 0.0000 | $2.782511\times10^{-2}$ | $-7.4\times10^{-2}$ | 0.9999 ± 0.0009 | 1.0006 ± 0.0005 |
| $\langle p_xp_x\rangle$ | $1.101508\times10^{-1}$ | $-3.2\times10^{-3}$ | 1.0006 ± 0.0007 | 0.0000 | $8.650340\times10^{-2}$ | $-5.5\times10^{-2}$ | 0.9999 ± 0.0007 | 1.0006 ± 0.0004 |
| $\langle x\delta\rangle$ [m] | $7.773545\times10^{-2}$ | $-2.9\times10^{-3}$ | 1.0002 ± 0.0009 | 0.0029 | $7.316634\times10^{-2}$ | $-5.6\times10^{-2}$ | 0.9999 ± 0.0006 | 1.0006 ± 0.0006 |
| $\langle p_x\delta\rangle$ | $2.829221\times10^{-1}$ | $-2.1\times10^{-3}$ | 0.9999 ± 0.0010 | 0.0020 | $2.558727\times10^{-1}$ | $-3.8\times10^{-2}$ | 0.9999 ± 0.0006 | 1.0003 ± 0.0008 |
| $\langle zz\rangle$ [m²] | $2.318240\times10^{-4}$ | $-6.8\times10^{-3}$ | 1.0010 ± 0.0010 | 0.0000 | $2.109476\times10^{-4}$ | $-1.3\times10^{-1}$ | 0.9950 ± 0.0013 | 0.9953 ± 0.0010 |
| $\langle z\delta\rangle$ [m] | $-1.001853\times10^{-2}$ | $-3.9\times10^{-3}$ | 1.0004 ± 0.0009 | 0.0038 | $-9.621389\times10^{-3}$ | $-7.5\times10^{-2}$ | 0.9952 ± 0.0008 | 0.9961 ± 0.0007 |
| $\langle xz\rangle$ [m²] | $-1.582002\times10^{-3}$ | $-5.9\times10^{-3}$ | 1.0010 ± 0.0009 | 0.0000 | $-1.401495\times10^{-3}$ | $-1.1\times10^{-1}$ | 0.9972 ± 0.0012 | 0.9976 ± 0.0008 |
| $\langle p_xz\rangle$ [m] | $-4.694649\times10^{-3}$ | $-5.1\times10^{-3}$ | 1.0009 ± 0.0007 | 0.0000 | $-3.897622\times10^{-3}$ | $-9.2\times10^{-2}$ | 0.9967 ± 0.0011 | 0.9973 ± 0.0006 |
| $\langle\delta\delta\rangle$ (追跡/$W$) | 1 | — | 1.0002 ± 0.0011 | 0.9918 ± 0.0015 | 1 | — | 0.9997 ± 0.0007 | 0.9997 ± 0.0008 |

読み方:

- **追跡 (v2) は閉じた式と合う**: 勾配つきは 9 成分とも $-0.01$〜$+0.10\%$ (誤差 ±0.07〜0.10%)。成分どうしは同じ光子 (入口の近くで出た、エネルギーの大きい光子) で決まるので独立ではなく、9 成分がそろって同じ向きにずれるのは 1 つの統計のゆらぎである。
- 勾配なしの追跡は、$x$・$p_x$・$\delta$ だけの 5 成分が $\pm0.06\%$ 以内で合い、$z$ を含む 4 成分が $-0.2$〜$-0.5\%$ (誤差の 2〜6 倍) で、v2 と k64 が同じ。勾配なしの偏向磁石の追跡は刻みが粗く (§4.6)、$z$ には §4.3 の $p_x$・$x$ のような刻みの中の補正が無いので、刻みによる差とみられる (**未確認**: 刻み数を変えた確認はしていない)。
- **K64 の追跡 (k64) は、勾配つきの偏向磁石で横の成分が出ない**: 下の (6)。$\langle\delta\delta\rangle$ の 0.9918 は §4.9 の光子数の打ち切り (B347)。
- **`Emittance[]` の経路は、どの成分も小さい**: 下の (5)。

**(5) `Emittance[]` の経路 (`tradke`) の刻みの偏り**。K64 の `tbende` は、偏向磁石を刻みに分け、刻みごとに「本体の輸送 → `tradke`」の順に呼ぶ。`tradke` は、その刻みの励起 `dbeam` をビーム行列に足す (`photons.f:1506-1516`。§6.2)。設計軌道の上では $p_{xm} = p_{xi} + p_x = 0$ なので、足されるのは `dbeam(21) = dee` ($\langle\delta^2\rangle$) だけで、**刻みの中で $\delta$ が変わったあとの輸送** (その刻みの残りの長さで育つ $x$・$p_x$・$z$) は入らない。つまり、刻み $[s_n - \Delta, s_n]$ で出た光子が、すべて刻みの終わり $s_n$ で出たものとして扱われる。残りの長さ $t$ で書くと、$t_m = m\Delta$ ($m = 0, 1, \dots, N - 1$、$\Delta = L/N$) の点での和

$$
B_{ij}^{\rm (tradke)} = \frac WL\sum_{m=0}^{N-1}\Delta\,f(m\Delta),\qquad f(t) \equiv w_i(t)\,w_j(t)
$$

になる。これは積分 $\int_0^Lf\,dt$ の、各区間の**左端**の値を使う和で、オイラー・マクローリンの公式 $\sum_{m=0}^{N-1}\Delta f(m\Delta) = \int_0^Lf\,dt - \tfrac\Delta2[f(L) - f(0)] + \tfrac{\Delta^2}{12}[f'(L) - f'(0)] - \dots$ の 1 次の項から ($f(0) = 0$。$\delta\delta$ の成分だけは $f = 1$ で偏りが無い)

$$
\frac{B_{ij}^{\rm (tradke)}}{B_{ij}} - 1 = -\frac\Delta2\,\frac{w_i(L)\,w_j(L)}{\int_0^Lw_iw_j\,dt} + O(\Delta^2)
\tag{13.7e}
$$

集束の弱い極限では、$f \propto t^n$ の成分で $-(n+1)\Delta/(2L)$: $\langle p_x\delta\rangle$ ($n = 1$) が $-\Delta/L$、$\langle p_xp_x\rangle$・$\langle x\delta\rangle$ ($n = 2$) が $-1.5\Delta/L$、$\langle xx\rangle$ ($n = 4$) が $-2.5\Delta/L$、$\langle zz\rangle$ ($n = 6$) が $-3.5\Delta/L$。

確認 ([rad_08_bend_excitation_matrix_closed_form.out.txt](outputs/rad_08_bend_excitation_matrix_closed_form.out.txt) の (1)): $\langle p_x\delta\rangle$ の偏りから (13.7e) で刻み $\Delta$ を決め、ほかの 8 成分の偏りを予想して、実際の値と並べる。

| 磁石・分割 | $\langle p_x\delta\rangle$ の偏り → $L/\Delta$ | $\langle xx\rangle$: 実際 (予想) | $\langle p_xp_x\rangle$ | $\langle x\delta\rangle$ | $\langle zz\rangle$ | $\langle z\delta\rangle$ |
|---|---|---|---|---|---|---|
| 勾配つき (EMITDIV = 1〜64 で同じ) | $-2.055\times10^{-3}$ → 524.1 | $-4.974\times10^{-3}$ ($-4.983\times10^{-3}$) | $-3.214\times10^{-3}$ ($-3.217\times10^{-3}$) | $-2.948\times10^{-3}$ ($-2.951\times10^{-3}$) | $-6.850\times10^{-3}$ ($-6.818\times10^{-3}$) | $-3.905\times10^{-3}$ ($-3.876\times10^{-3}$) |
| 勾配なし、EMITDIV = 1 (K64 の既定) | $-1.400\times10^{-1}$ → 7.0 | $-0.320$ ($-0.354$) | $-0.198$ ($-0.207$) | $-0.202$ ($-0.213$) | $-0.427$ ($-0.499$) | $-0.264$ ($-0.285$) |
| 勾配なし、EMITDIV = 4 | $-3.761\times10^{-2}$ → 26.0 | $-0.0925$ ($-0.0950$) | $-0.0549$ ($-0.0556$) | $-0.0564$ ($-0.0572$) | $-0.1287$ ($-0.1339$) | $-0.0751$ ($-0.0766$) |
| 勾配なし、EMITDIV = 16 (v2 の既定) | $-9.676\times10^{-3}$ → 101.0 | $-0.02427$ ($-0.02444$) | $-0.01426$ ($-0.01431$) | $-0.01467$ ($-0.01472$) | $-0.03415$ ($-0.03445$) | $-0.01965$ ($-0.01972$) |
| 勾配なし、EMITDIV = 64 | $-2.437\times10^{-3}$ → 401.0 | $-6.140\times10^{-3}$ ($-6.153\times10^{-3}$) | $-3.600\times10^{-3}$ ($-3.604\times10^{-3}$) | $-3.702\times10^{-3}$ ($-3.707\times10^{-3}$) | $-8.700\times10^{-3}$ ($-8.676\times10^{-3}$) | $-4.992\times10^{-3}$ ($-4.965\times10^{-3}$) |

- 決めた $L/\Delta$ は整数 (524、7、26、101、401) になり、K64 の刻み数の式 (§4.6・[docs/09](../docs/09_emittance.md)) と合う: 勾配つきは $1 + \mathrm{int}(|\theta|/10^{-3}) = 524$ (EMITDIV に依らない)、勾配なしは放射で決まる数に EMITDIV・EMITDIVB を掛けたもの ($\simeq 6.25\times\mathrm{EMITDIV} + 1$)。
- 予想と実際の差は $\Delta$ の 2 次 (刻みが細かいほど合う)。**1 つの成分から決めた刻みで、ほかの成分の偏りが説明できる**ので、偏りの原因は「励起を刻みの終わりに足す」ことである。
- K64 と k64 モード・v2 の `Emittance[]` は同じ (この部分は直訳で、v2 でも変えていない)。v2 が変えたのは EMITDIV の既定 (1 → 16) だけ。

**リング 1 周の平衡エミッタンスでは 1 次の項が打ち消し合う**。リングの中の位置 $s$ (分散 $\eta$、$\eta'$、Twiss $\alpha_x$、$\beta_x$、$\gamma_x$) で光子 (エネルギー $u$) が出ると、$x$・$x'$ は変わらず $\delta$ が $-u$ 変わるので、ベータトロン振動の座標 $x_\beta = x - \eta\delta$、$x_\beta' = x' - \eta'\delta$ が $+\eta u$、$+\eta'u$ だけ変わる。不変量 $J_x = \tfrac12(\gamma_xx_\beta^2 + 2\alpha_xx_\beta x_\beta' + \beta_xx_\beta'^2)$ の変化は

$$
\Delta J_x = u\bigl[\gamma_xx_\beta\eta + \alpha_x(x_\beta\eta' + x_\beta'\eta) + \beta_xx_\beta'\eta'\bigr] + \tfrac12u^2\bigl(\gamma_x\eta^2 + 2\alpha_x\eta\eta' + \beta_x\eta'^2\bigr)
$$

で、ベータトロン振動の位相について平均すると $x_\beta$・$x_\beta'$ の 1 次の項が消えて $\langle\Delta J_x\rangle = \tfrac12u^2\mathcal H(s)$、$\mathcal H \equiv \gamma_x\eta^2 + 2\alpha_x\eta\eta' + \beta_x\eta'^2$ (放射積分 $I_5$ の被積分関数の $\mathcal H$)。励起を刻みの終わりに足すと、$\mathcal H(s)$ が刻みの終わりの値 $\mathcal H(s_n)$ に置き換わり、偏向磁石 1 台で、1 周あたりの $\langle J_x\rangle$ の増加が $\tfrac12\cdot\tfrac\Delta2\tfrac WL[\mathcal H(出口) - \mathcal H(入口)]$ だけずれる (今度は $s$ について各区間の右端の値を使う和)。ところが $\mathcal H$ は、偏向のない区間 ($h = 0$) では変わらない (分散 $(\eta, \eta')$ が同次方程式 $\eta'' + K\eta = 0$ に従い、ベータトロン振動の軌道と同じ行列で運ばれるので、そのクーラン・スナイダー不変量 $\mathcal H$ は保存する)。リングを 1 周すると $\mathcal H$ は元に戻るので、偏向磁石の入口から出口までの $\mathcal H$ の変化を全部足すと 0 になる:

$$
\sum_{偏向磁石\ i}\bigl[\mathcal H(出口_i) - \mathcal H(入口_i)\bigr] = 0\ \Longrightarrow\ \sum_i\frac{\Delta_i}2\frac{W_i}{L_i}\bigl[\mathcal H(出口_i) - \mathcal H(入口_i)\bigr] = 0\quad(\Delta_iW_i/L_i\ がどの磁石でも同じとき)
\tag{13.7f}
$$

偏向磁石の磁場と刻みがそろっていれば、1 次の偏りは 1 周で消え、残りは $\Delta$ の 2 次になる。数値 ([rad_09_emitdiv_convergence_ring.out.txt](outputs/rad_09_emitdiv_convergence_ring.out.txt)。v2、RFSW ON・RADCOD ON。基準は EMITDIV = 64 と 128 から刻みの 2 次を仮定して外挿した値):

| EMITDIV | 1 | 2 | 4 | 8 | 16 | 32 | 64 | 128 |
|---|---|---|---|---|---|---|---|---|
| 大きなリング A (3 GeV、周長 603.12 m): $\varepsilon_x$ の差 | $+2.17\times10^{-2}$ | $+8.05\times10^{-3}$ | $+2.71\times10^{-3}$ | $+7.22\times10^{-4}$ | $+2.18\times10^{-4}$ | $+5.55\times10^{-5}$ | $+1.41\times10^{-5}$ | $+3.5\times10^{-6}$ |
| 1 つ前との比 | | 2.70 | 2.98 | 3.75 | 3.31 | 3.93 | 3.94 | 4.00 |
| PF (2.5 GeV、周長 187.04 m): $\varepsilon_x$ の差 | $+2.17\times10^{-3}$ | $+5.43\times10^{-4}$ | $+1.42\times10^{-4}$ | $+3.63\times10^{-5}$ | $+9.1\times10^{-6}$ | $+2.3\times10^{-6}$ | $+5.9\times10^{-7}$ | $+1.5\times10^{-7}$ |
| 1 つ前との比 | | 4.00 | 3.83 | 3.91 | 3.98 | 3.95 | 3.95 | 4.00 |

- EMITDIV を 2 倍にすると差が 4 分の 1 になる (刻みの 2 次)。大きなリング A の粗い側の比 (2.7〜3.7) は、刻み数が整数に丸められるためとみられる (細かい側は 3.9〜4.0)。
- **v2 の既定 (EMITDIV = 16) で残る差は、大きなリング A で $+2.2\times10^{-4}$、PF で $+9\times10^{-6}$**。K64 の既定 (1) では $+2.2\%$・$+2.2\times10^{-3}$、4 では $+2.7\times10^{-3}$・$+1.4\times10^{-4}$。さらに細かく合わせるには、台本で `EMITDIV = 64;` などを与える。計算時間は、EMITDIV = 1 に対して大きなリング A で 1.1 倍 (0.39 → 0.43 s)、PF で 1.7 倍 (0.06 → 0.10 s)。
- EMITDIV と EMITDIVB は積で効く (偏向磁石の刻み数はどちらにも比例。`EMITDIV = 2; EMITDIVB = 2;` と `EMITDIV = 4;` は全桁同じ値)。
- (13.7f) の打ち消しそのもの (偏向磁石ごとの 1 次の項の和) を数値で確かめてはいない (**未確認**)。確かめたのは、収束が 2 次であることと、PF の 1 周の励起の行列で、水平のモードの増加の EMITDIV = 4 と 64 の差が、$\varepsilon_x$ の差と同じ $1.4\times10^{-4}$ であること ((7))。
- **減衰率・$\sigma_\delta$・$\varepsilon_z$・$U_0$ は、EMITDIV にほとんど依らない**: EMITDIV = 1 と 128 の差は、3 つのモードの減衰率で $1.2\times10^{-4}$ 以下 (PF)・$3\times10^{-5}$ 以下 (大きなリング A)、$\sigma_\delta$・$\varepsilon_z$・$U_0$ で $10^{-6}$ 以下 (同じ出力)。$\varepsilon_x$ の刻みの誤差は、励起の側 (上の足し方) から来る。
- 励起を刻みの中の輸送つきで足す方法 (台形則や、(13.7d) のような刻みの中の厳密な積分) にすれば、要素 1 台の $B$ の 1 次の偏りは消える。pysad はこれを入れていない (K64 と同じ足し方のまま)。

**(6) K64 の追跡: 勾配つきの偏向磁石の中で出た光子は、横の運動を励起しない**。追跡では、刻みの中の輸送は §4.3 の補正 ($-\tfrac12dp_x\,dg$、$al/3$) で入っているので、刻みの 1 次の偏りは無い。ところが K64 の `tbendi` (K1 ≠ 0 の分岐) は、曲率半径 `rhoe = rhob*p` を磁石の入口の運動量で 1 回だけ計算し、刻みごとの放射で $\delta$ が変わっても更新しない (`tbendi.f:99`。[docs/30](../docs/30_sad_bug_report.md) の B76)。刻みごとに呼ばれる `tbendiinit` (`tbend.f:41`) は、$p = 1 + \delta$ を今の値にするが、分散を作る項 $\texttt{drhop} = (\rho_e - \rho_0)/(\rho_0\rho_e)$ ($= h - h_b/p$) には古い `rhoe` を使う。したがって、光子を出して $\delta$ が $-u$ 変わっても、(13.7a) の右辺 $h\delta$ が変わらず、そのあとの刻みで $x$・$p_x$・$z$ が育たない。光子が磁石の出口で出たのと同じ結果になる。

- 表の k64 の列がその結果: $\langle xx\rangle$・$\langle xp_x\rangle$・$\langle p_xp_x\rangle$・$\langle zz\rangle$ が式の $10^{-5}$ 倍以下、$\langle x\delta\rangle$・$\langle p_x\delta\rangle$・$\langle z\delta\rangle$ が 0.0029・0.0020・0.0038 倍。残っている 0.2〜0.4% は、刻みの中の補正 (§4.3) の分で、大きさは (5) の `Emittance[]` の経路に欠けている分 ($\langle p_x\delta\rangle$ で $2.06\times10^{-3}$) と同じ。つまり、**K64 の追跡には刻みの中の分だけがあり、`Emittance[]` の経路には刻みの外の分だけがある**。
- 勾配なしの偏向磁石は別の経路 (`tbend`) で、k64 でも v2 と同じ (表の右の 2 列)。
- v2 は、刻みごとの放射のあとに `rhoe` を更新する (B76 の修正)。表の v2 の列が閉じた式と合うのは、この修正による。
- 影響するのは、勾配つきの偏向磁石のあるリングの、K64 の追跡 (RAD・FLUC ON) で作る平衡のビームの大きさ。`Emittance[]` (行列の経路) は影響を受けない。リング 1 周での大きさは (7)。

**(7) リング 1 周: 追跡の共分散と `Emittance[]` の励起の行列**。ASTRID2 (0.58 GeV、周長 45.7 m。偏向磁石 12 台がすべて勾配つき) で、設計軌道から広がり 0 で出した粒子を RAD・FLUC ON (RFSW ON) で 1 周追跡し、出口の共分散 $\Sigma$ を、`Emittance[]` の経路の 1 周の励起の行列 $B$ と比べる。あわせて、放射なしの 1 周の行列の固有ベクトル $v_k$ ($v_k^\dagger Sv_k = i$ に規格化。$S$ は $(x, p_x)$・$(y, p_y)$・$(z, \delta)$ の組ごとに $\begin{pmatrix}0&1\\-1&0\end{pmatrix}$ を並べた行列) で、モード $k$ の不変量 $J_k = |v_k^\dagger SX|^2$ の 1 周あたりの平均の増加 $\langle J_k\rangle = v_k^\dagger S\,\Sigma\,S^\top v_k$ を、追跡の $\Sigma$ と $B$ の両方から出す (1 自由度で $\beta = 1$、$\alpha = 0$ なら $v = (1, i)/\sqrt2$、$J = (x^2 + p_x^2)/2$。平衡エミッタンスは、この増加を、振幅の 1 周の減衰率の 2 倍で割ったもの)。数値は [rad_10_one_turn_excitation_tracking_vs_emit.out.txt](outputs/rad_10_one_turn_excitation_tracking_vs_emit.out.txt)。追跡は粒子 16 万個を、下の (8) の乱数の 2 本の列 (A・B) で 1 回ずつ (統計の誤差の目安は、分散で 1 回あたり ±0.36%)。

| 量 | 追跡 (v2) / $B$: 列 A・列 B | 追跡 (k64) / $B$: 列 A・列 B | 受け取ったままの K64 の gs の追跡 / $B$ |
|---|---|---|---|
| $\langle xx\rangle$ | 0.9942・0.9991 | 1.0919・1.0923 | 1.1073 |
| $\langle xp_x\rangle$ | 0.9991・1.0117 | 1.3125・1.3023 | 1.3325 |
| $\langle p_xp_x\rangle$ | 0.9952・0.9992 | 1.1229・1.1258 | 1.1191 |
| $\langle x\delta\rangle$ | 0.9898・1.0099 | 0.8553・0.8543 | 0.8696 |
| $\langle p_x\delta\rangle$ | 0.9971・0.9755 | 0.9164・0.8625 | 0.8617 |
| $\langle\delta\delta\rangle$ | 1.0000・1.0033 | 0.9956・0.9867 | 0.9893 |
| $\langle zz\rangle$ | 0.9983・1.0059 | 0.8649・0.8590 | 0.8660 |
| $\langle z\delta\rangle$ | 0.9999・1.0054 | 0.9105・0.9009 | 0.9064 |
| モード $x$ の $\langle J\rangle$ の増加 | 0.9947・0.9992 | 1.1086・1.1104 | — |
| モード $z$ の $\langle J\rangle$ の増加 | 1.0000・1.0033 | 0.9956・0.9867 | — |

- **v2 の追跡は $B$ と合う**: 2 回の平均で、$\langle xx\rangle$・$\langle p_xp_x\rangle$・$\langle\delta\delta\rangle$・$\langle zz\rangle$ が $-0.3$〜$+0.2\%$、水平のモードの増加が $-0.3\%$。$B$ の側にも、(5) の刻みの偏り (偏向磁石 1 台の成分で $-0.2$〜$-0.7\%$) がある。
- **K64 の追跡 (k64 モードと gs) は、横の成分が $B$ と 9〜31% 違う**。水平のモードの不変量の増加は $B$ より 11% 大きい。(6) のとおり、光子が偏向磁石の出口で出たのと同じなので、$\mathcal H(s)$ の磁石の中の値の代わりに出口の値が効くことにあたる。gs の値 (粒子 20 万個、1 回) は、pysad の k64 モードの追跡 (2 回の平均) の 0.969〜1.019 倍で、統計の範囲で合う。平衡のエミッタンス (励起を減衰率で割った値。減衰率も B76 でずれる) は (9)。

**勾配なしの偏向磁石のリングでは、K64 の追跡も合う**。同じ比較を PF (2.5 GeV、周長 187 m。偏向磁石 28 台がすべて勾配なし) で行うと ([rad_14_one_turn_excitation_pf_k1_zero_bends.out.txt](outputs/rad_14_one_turn_excitation_pf_k1_zero_bends.out.txt)。粒子 30 万個、乱数の 2 本の列で 1 回ずつ。$B$ は EMITDIV = 64)、追跡 / $B$ は、v2 が $\langle xx\rangle$ 0.9989・0.9969、$\langle p_xp_x\rangle$ 1.0055・0.9977、$\langle\delta\delta\rangle$ 1.0026・0.9991、$\langle zz\rangle$ 1.0034・0.9989、水平のモードの増加 1.0024・0.9973。k64 は 1.0000・1.0028、1.0024・1.0002、0.9991・0.9998、0.9987・0.9985、1.0013・1.0014。どちらも統計の誤差 (±0.26%) の 1〜2 倍の範囲で $B$ と合う。B76 は勾配つきの偏向磁石だけの問題である。

このリングでは、(5) の刻みの偏りがリング 1 周でどう残るかも見える: EMITDIV = 4 の $B$ と 64 の $B$ の比は、1 周の $\langle xx\rangle$・$\langle p_xp_x\rangle$ で 1.0001、水平のモードの不変量の増加で 1.00014。要素 1 台の成分では $-4$〜$-13\%$ あった偏りが、1 周では $10^{-4}$ になり、その大きさは (5) の EMITDIV = 4 の $\varepsilon_x$ の差 ($+1.4\times10^{-4}$) と同じ。(13.7f) の打ち消しの、$B$ の側からの確認にあたる。

**(8) 統計の精度の上限: K64 の乱数の周期**。この節の追跡の統計には、乱数の発生器から来る限界がある。K64 の既定の乱数は、$\text{seed} \leftarrow 48828125\cdot\text{seed}\ (\mathrm{mod}\ 2^{32})$ の乗算型の合同法 ([docs/29](../docs/29_sad_quirks.md) の B1)。乗数 $48828125 = 5^{11}$ は 8 で割って 5 余る数で、このとき奇数の種の周期は $2^{30} = 1073741824$ になり (数えて確認した)、数列は「種を 8 で割った余りが 1・5」の列 (A) と「3・7」の列 (B) の 2 本しかない。種を変えるのは、列の中の出発点を変えることにあたる。

FLUC の追跡は、刻みごと・粒子ごとに乱数を 1 個 (光子が出れば、エネルギーと位置にさらに 2 個) 引く。ASTRID2 は偏向磁石だけで 1 周が 6288 刻み (12 台 × 524) あり、数えると粒子 1 個・1 周で 6510 個 (v2。k64 は 6485 個) で、**16.5 万粒子・1 周 (165 粒子なら 1000 周) で周期 1 回ぶん**を使い切る。勾配なしの偏向磁石の PF (2.5 GeV) は 1 周 1244 個で、86 万粒子・1 周 (rad_11 の (d))。それより多く引くと、同じ数列を繰り返すだけで、統計の精度は上がらない。

- **乱数だけの試験** ([rad_11_k64_random_generator_fluc_statistics.out.txt](outputs/rad_11_k64_random_generator_fluc_statistics.out.txt)): 追跡と同じ手順で光子を抽出し、連続した $w$ 刻みの光子のエネルギーの和の分散を、理想的な値 $N\langle x^2\rangle$ ((13.4)) と比べる。$w = 6288$ (1 周にあたる) では、周期 1 回ぶんで列 A が 0.993〜0.997、列 B が 1.000〜1.001、周期の 1.8 倍・3.6 倍を引いても、列 A は 0.994〜0.995、列 B は 0.999〜1.003 に留まる (理想的な乱数なら、60 万個で ±0.19% まで 1 に近づく)。$w = 524$ (偏向磁石 1 台) では列 A が 0.9989・0.9990、列 B が 1.0010。光子数の平均と、光子 1 個の $\langle x\rangle$・$\langle x^2\rangle$ は、周期 1 回で式と 5 桁合う (周期 1 回で、とりうる値を全部 1 回ずつ使うため)。
- **追跡での現れ方** ([rad_12_fluc_tracking_beyond_rng_period.out.txt](outputs/rad_12_fluc_tracking_beyond_rng_period.out.txt)): ASTRID2 の 1 周の追跡 (v2) の $\langle\delta\delta\rangle$ を $B$ で割った値を、粒子数と乱数の列を変えて並べる。

  | 粒子数 (引く乱数 / 周期) | 独立な標本の統計の誤差 | 列 A | 列 B |
  |---|---|---|---|
  | 8 万 (0.48) | ±0.51% | 1.0017 | 1.0024 |
  | 16 万 (0.96) | ±0.36% | 1.0000 | 1.0033 |
  | 30 万 (1.80) | ±0.26% | 0.9979 | 0.9998 |
  | 50 万 (3.00) | ±0.20% | 0.9929 | 1.0037 |

  粒子数を増やしても 1 に近づかない: 50 万粒子では、列 A が $-0.7\%$、列 B が $+0.4\%$ で、2 本の列の差 1.1% は独立な標本の誤差 (差で ±0.28%) の約 4 倍。30 万粒子で列 A の種を変えた 3 回は 0.9979・0.9960・0.9947 (rad_10 の末尾) で、どれも 1 より小さい。水平のモードの不変量の増加の比は、どの場合も 0.995〜1.002 に収まっている。追跡は乱数を「要素ごとに全粒子」の順に引く (docs/29 の B4) ので、乱数だけの試験の値がそのまま出るわけではない。
- **この節の数値の取り方**: (4) の偏向磁石 1 台は、50 万粒子 (周期の 0.25 倍) を、2 本の列を交互に使う 6 個の種で取った。(7) の 1 周は、16 万粒子 (周期の 0.96 倍) を列ごとに 1 回ずつ。± (種の間のばらつきから出した誤差) は、周期を超えない範囲では目安になるが、同じ列の種は数列の一部を共有しうるので、独立な標本の誤差より小さく出ることがある。
- これは K64 の乱数の発生器の性質で、誤りではない。pysad は、乱数の数列を gs と合わせるために同じ発生器を使っている (両モード)。gs で同じ現象を確かめてはいない (発生器の数列が gs と一致することは、別に確かめてある)。影響するのは、FLUC の追跡で引く乱数が $10^9$ 個を超える計算 (平衡のビームの大きさを追跡で出す、など)。そこでの影響の大きさは調べていない (**未確認**)。

**(9) 追跡の減衰率と、K64 の追跡で作る平衡のエミッタンス**。励起と対になる減衰も、追跡の 1 周の写像から直接出せる。RAD ON・NOFLUC (RFSW ON) の追跡の 1 周の写像の閉軌道をニュートン法で求め、その点での写像のヤコビアン (13 粒子の中心差分) の固有値 $\lambda_k$ から、モード $k$ の振幅の 1 周あたりの減衰 $a_k = -\ln|\lambda_k|$ を出す。`Emittance[]` の側は、同じ軌道のまわりの 1 周の行列 $T + D$ の固有値。分配数は $J_k = 4a_k/(2U_0/E_0)$ とする ($2U_0/E_0$ は `Emittance[]` の $a_k$ の和)。ASTRID2 の数値 ([rad_13_tracking_damping_rates_vs_emit.out.txt](outputs/rad_13_tracking_damping_rates_vs_emit.out.txt)):

| モード | `Emittance[]`: $a_k$ ($J_k$) | 追跡 (v2) | 追跡 (k64) | 受け取ったままの K64 の gs の追跡 |
|---|---|---|---|---|
| $x$ | $7.3102\times10^{-6}$ (1.3751) | $7.3102\times10^{-6}$ (1.3751) | $5.3141\times10^{-6}$ (0.9996) | $5.3151\times10^{-6}$ (0.9998) |
| $y$ | $5.3161\times10^{-6}$ (1.0000) | $5.3161\times10^{-6}$ (1.0000) | $5.3161\times10^{-6}$ (1.0000) | $5.3161\times10^{-6}$ (1.0000) |
| $z$ | $8.6382\times10^{-6}$ (1.6249) | $8.6382\times10^{-6}$ (1.6249) | $8.6382\times10^{-6}$ (1.6249) | $8.6376\times10^{-6}$ (1.6248) |
| 和 | $2.12645\times10^{-5}$ (4) | $2.12645\times10^{-5}$ (4.0000) | $1.92684\times10^{-5}$ (3.6245) | $1.92689\times10^{-5}$ (3.6246) |

- **v2 の追跡の減衰は `Emittance[]` と 6 桁合う** ($x$ のモードで相対 $3\times10^{-6}$)。追跡のヤコビアンと $T + D$ の差は $2.9\times10^{-9}$ 以下。
- **K64 の追跡 (k64 モード・gs) は、水平の減衰が 0.727 倍**で、分配数の和が 3.62 (Robinson の和 4 にならない)。$y$・$z$ は合う。これも B76 (放射のあと曲率半径を更新しない) による。gs の値は、k64 モードの追跡の閉軌道のまわりの同じ 13 粒子を、受け取ったままの gs で 1 周追跡して、同じ差分で出した (gs は放射の損失を RF の位相で補わないので、軌道は $\delta$ が $10^{-5}$ ずれている。減衰は $2\times10^{-4}$ の範囲で k64 モードと同じ)。
- **追跡で作る平衡の水平エミッタンス**は、(7) の励起の比を減衰の比で割ったもの: K64 の追跡は $1.1095/0.7269 = 1.53$ 倍、v2 は $0.997/1.000 = 0.997$ 倍 (`Emittance[]` の値に対して)。これは計算値で、追跡を平衡まで回した値ではない (減衰の時定数は $1/a_x = 14$〜19 万周で、粒子を何千個か回すと (8) の乱数の周期を大きく超える)。
- **K64 の側を直した場合**: `tbendi.f` の刻みごとの放射の直後に `rhoe=rhob*(1.d0+dp)` の 1 行を足した gs では、水平の減衰が `Emittance[]` の 1.00005 倍 (和 4.0000) になり、FLUC の 1 周の共分散が (7) の $B$ の 0.99〜1.02 倍になる (20 万粒子。直す前は 0.86〜1.33 倍)。放射なしの追跡は変わらない。ANGLE ≠ 0・K1 ≠ 0 の MULT も同じルーチンを通る (外側の分割ごとに `rhoe` を作り直すので、もとのずれは小さく、ASTRID2 の偏向磁石を MULT に置き換えた例で水平の減衰が 0.995 倍。v2 と、直した gs では 1.0000 倍)。
- ASTRID2 は偏向磁石がすべて勾配つきなので、影響が大きい。勾配つきの偏向磁石が一部だけのリングでは、その分だけになる。docs/30 の B76 の例 (K1 = 0.1 の小さいリング) では、追跡の $J_x$ が 0.7385 (正しくは 0.6875)。
- **大きなリング A** (3 GeV、周長 603 m。偏向磁石 600 台のうち 120 台が勾配つきで、偏向角の 41%) で同じ比較をすると ([rad_15_kekls_tracking_excitation_and_damping.out.txt](outputs/rad_15_kekls_tracking_excitation_and_damping.out.txt)): v2 の追跡は、減衰が `Emittance[]` と 5 桁 ($x$・$y$・$z$ の比 0.99998・0.99997・0.99999。$J_x = 1.5639$)、水平のモードの励起が 1.0026・0.9965 (10 万粒子、乱数の 2 本の列。統計の誤差 ±0.46%) で合い、平衡の比は 1.000。K64 の追跡 (k64 モード) は、水平の減衰が 0.9527 倍 ($J_x = 1.490$、分配数の和 3.926)、励起は 1.0107・0.9978 で $B$ と区別がつかず、**平衡の水平エミッタンスが 1.054 倍**になる計算。このリングでは、ずれのほとんどが減衰の側から来る。

## 7. 放射積分 (RADINT)

リングの 1 周の平均損失と、励起・減衰の積分は、偏向磁石の曲率 $1/\rho$ の積分で書かれる (標準):

$$
I_2 = \oint\frac{ds}{\rho^2},\qquad U_0 = \frac{C_\gamma E^4}{2\pi}I_2,\qquad C_\gamma = \frac{4\pi}{3}\frac{r_e}{(mc^2)^3} = 8.846\times10^{-5}\ \mathrm{m/GeV^3}
\tag{13.8}
$$

例のリング (16 台の扇形偏向、$I_2 = 16\phi^2/L = 2.0562$ /m) で $U_0 = 2.3449$ MeV。追跡 (16 台の和) は $2.3448$ MeV。pysad の `lat.radiation_integrals()` は $I_2 = 2.05617$ で一致する。他の積分 ($I_1 = 11.665$、$I_3 = 0.6729$、$I_4 = 1.2493$、$I_5 = 0.6486$ (単位は各積分による)) は、分散 $\eta$、$\mathcal{H}$ を含み、14 章で平衡エミッタンスに使う。ここでの確認は $I_2$ のみ。

SAD の RADINT は kinematical method (本体のずれた四極なども含める) の CALC (`tradke`) とは別の、偏向磁石の式による積分で、両者の違い (磁場のずれた四極の放射、K64 の B06・B07) は付録 B。

## 8. Fortran の対応

| 内容 | Fortran | 式 | pysad |
|---|---|---|---|
| 定数 | `tfsetparam.f` `tphyzp` (`cuc`、`anrad`、`urad`、`crad`)、`photons.f:381` (`cave`、`cuu`、`gmin`) | (13.1)〜(13.3) | `track6` の定数 |
| 平均の放射 (追跡) | `photons.f` `tradk1` | §4.1 | `track6._tradk1` |
| ポアソン + スペクトル (追跡) | `photons.f` `tradkf1`・`tradkfn`、`drndsr.f` `tdusrn`・`drndsr` | §4.5 | `track6._tradkf1` |
| 分割と呼び出し | `photons.f` `tradk` (`tradkn`) | §4.6 | |
| CALC の励起・減衰 | `photons.f` `tradke` (`dee`、`dbeam`、`tr1`) | (13.7) | `emit6d` |
| 放射積分 | `INTGRL.f` | (13.8) | `radint.compute`、`lat.radiation_integrals` |

## 9. 確認スクリプト

| スクリプト | 確認すること | 出力 |
|---|---|---|
| `rad_02_derivations.py` | (a) (13.1) のメリン変換、(b) $dg$ の導出と ODE、(c) $dv$ の分母、(d) `tradke` の連鎖律 (sympy)、(e) 分割数 | [rad_02_derivations.out.txt](outputs/rad_02_derivations.out.txt) |
| `rad_03_gaps.py` | (a) $dv$ の式の差 (40 桁)、(b) Liénard のパワーとスペクトルの規格化、(c) 複合ポアソンの分散、(d) $3/(5\pi)$、(e) $\gamma\propto p$ の補正、(f) `tradke` の微分 (中心差分)、(g) (13.7) の途中式と `dbeam(8)`、(h) 薄い偏向磁石の FLUC の共分散 | [rad_03_gaps.out.txt](outputs/rad_03_gaps.out.txt) |
| `rad_04_fringe_f1_ramp.py` | フリンジ F1 のある磁石の放射 (§4.7): (a) 線形の立ち上がりの積分 (13.6a)、(b) BEND 1 台の追跡の損失と (13.6b)、(c) 偏向磁石 24 台のリングの `Emittance[]` の $U_0$・$\sigma_E$ と (13.6c)、(d) QUAD の追跡の損失と、立ち上がる勾配の中の古典放射の積分。図 | [rad_04_fringe_f1_ramp.out.txt](outputs/rad_04_fringe_f1_ramp.out.txt) |
| `rad_05_edge_angle_damping.py` | 端の角のある偏向磁石の $I_4$ の端の項と $J_x$ (§4.8): Twiss の分散から作った (13.6d)(13.6e) と、`Emittance[]` の 1 周の行列の固有値からの $J_x$ (v2・k64)。端の項を 2 倍にした値と k64 の比較 | [rad_05_edge_angle_damping.out.txt](outputs/rad_05_edge_angle_damping.out.txt) |
| `rad_06_quad_f1_tracking_vs_emit.py` | F1 つきの QUAD 1 台の放射損失 (§4.7): 追跡 (RAD ON・NOFLUC) と `Emittance[]`・CALC6D の経路、線形の立ち上がりの模型の古典放射の式。v2 と k64 | [rad_06_quad_f1_tracking_vs_emit.out.txt](outputs/rad_06_quad_f1_tracking_vs_emit.out.txt) |
| `rad_07_photon_sampler_moments.py` | 光子のエネルギーの抽出の式 `drndsr` の 1 次・2 次のモーメント (数値積分) と厳密な値、偏向磁石 1 台の追跡 (FLUC ON、200 万粒子) の平均の損失と $\langle\delta^2\rangle$ と `Emittance[]` の値 (§4.9) | [rad_07_photon_sampler_moments.out.txt](outputs/rad_07_photon_sampler_moments.out.txt) |
| `rad_08_bend_excitation_matrix_closed_form.py` | 扇形の偏向磁石 1 台 (勾配つき・勾配なし) の励起の行列の閉じた式 (13.7d) と、`Emittance[]` の経路 (EMITDIV = 1・4・16・64。刻みの偏り (13.7e) の予想つき)、追跡 (FLUC ON、50 万粒子 × 種 6 個、v2・k64) の共分散 (§6.4) | [rad_08_bend_excitation_matrix_closed_form.out.txt](outputs/rad_08_bend_excitation_matrix_closed_form.out.txt) |
| `rad_09_emitdiv_convergence_ring.py` | リング (大きなリング A・PF) の `Emittance[]` の $\varepsilon_x$ の EMITDIV への依存 (1〜128。刻みの 2 次で収束)、EMITDIV と EMITDIVB の積、v2 の既定で残る差 (§6.4) | [rad_09_emitdiv_convergence_ring.out.txt](outputs/rad_09_emitdiv_convergence_ring.out.txt) |
| `rad_10_one_turn_excitation_tracking_vs_emit.py` | リング 1 周 (ASTRID2) の追跡 (FLUC ON) の共分散と `Emittance[]` の 1 周の励起の行列、固有モードの不変量の増加。v2・k64 と、受け取ったままの K64 の gs の追跡の値 (§6.4) | [rad_10_one_turn_excitation_tracking_vs_emit.out.txt](outputs/rad_10_one_turn_excitation_tracking_vs_emit.out.txt) |
| `rad_11_k64_random_generator_fluc_statistics.py` | K64 の乱数 (seed ← 48828125·seed mod $2^{32}$) の周期 ($2^{30}$。数列は 2 本) と、追跡と同じ手順で抽出した光子のエネルギーの和の分散 (刻み数・数列・引く個数を変える)。numpy の PCG64 との比較 (§6.4 の (8)) | [rad_11_k64_random_generator_fluc_statistics.out.txt](outputs/rad_11_k64_random_generator_fluc_statistics.out.txt) |
| `rad_12_fluc_tracking_beyond_rng_period.py` | FLUC ON の 1 周の追跡 (ASTRID2、v2) の $\langle\delta^2\rangle$ を、粒子数 (8 万〜50 万) と乱数の 2 本の列を変えて、`Emittance[]` の励起の行列と比べる。周期を超えて引くと統計の精度が上がらないこと (§6.4 の (8)) | [rad_12_fluc_tracking_beyond_rng_period.out.txt](outputs/rad_12_fluc_tracking_beyond_rng_period.out.txt) |
| `rad_13_tracking_damping_rates_vs_emit.py` | 追跡 (RAD ON・NOFLUC) の 1 周の写像の閉軌道とヤコビアンの固有値から出した減衰 $-\ln|\lambda_k|$ と、`Emittance[]` の $T + D$ の固有値。v2・k64 と、受け取ったままの K64 の gs の値。追跡で作る平衡の水平エミッタンスの比 (§6.4 の (9)) | [rad_13_tracking_damping_rates_vs_emit.out.txt](outputs/rad_13_tracking_damping_rates_vs_emit.out.txt) |
| `rad_14_one_turn_excitation_pf_k1_zero_bends.py` | 勾配なしの偏向磁石のリング (PF) の 1 周の追跡 (FLUC ON) の共分散と `Emittance[]` の励起の行列 (EMITDIV = 4・64)。v2・k64 (§6.4 の (7)) | [rad_14_one_turn_excitation_pf_k1_zero_bends.out.txt](outputs/rad_14_one_turn_excitation_pf_k1_zero_bends.out.txt) |
| `rad_15_kekls_tracking_excitation_and_damping.py` | 大きなリング A (勾配つきの偏向磁石が偏向角の 41%) の、追跡の 1 周の写像から出した減衰と、FLUC ON の 1 周の水平・縦のモードの励起を、`Emittance[]` と比べる。v2・k64。追跡で作る平衡の水平エミッタンスの比 (§6.4 の (9)) | [rad_15_kekls_tracking_excitation_and_damping.out.txt](outputs/rad_15_kekls_tracking_excitation_and_damping.out.txt) |
| `rad_01_kinematical.py` | (a) 定数の対応、(b) 放射スペクトルのモーメント (13.1)(13.2)、(c) `drndsr` のモーメント、(d) 偏向磁石 1 台の平均・分散、(e) ずれた四極の損失、(f) 横運動量・位置の補正 (13.6)、(g) $U_0 = C_\gamma E^4I_2/2\pi$、(h) $\delta$ の分散 | [rad_01_kinematical.out.txt](outputs/rad_01_kinematical.out.txt) |

実行: リポジトリのルートから `py -3.12 physics_guide/scripts/rad_01_kinematical.py` (数秒〜十数秒)。追跡の統計を取る `rad_07`・`rad_08`・`rad_10`・`rad_12`・`rad_15` は数分〜30 分、`rad_09`・`rad_11`・`rad_14` は数分、`rad_13` は数秒。

## 10. 未確認・限界・使った条件

**使った条件**: 電子 3 GeV ($p_0$ = 3 GeV/$c$)、偏向磁石 $L = 1.2$ m、ANGLE = $2\pi/16$ (扇形、端面なし、$\rho = 3.056$ m、$u_c = 19.6$ keV、$N_\gamma = 24.3$)、四極 $L = 0.3$ m、K1 = 0.35。RF なし (RFSW OFF)、$\delta = 0$ で初期条件を 0 (損失は 1 要素の通過)。FLUC は標本 $2\times10^4$ 個。

**未確認**:
- 分割数の `crad` を含む第 2 項の実際の値 (§4.6)。
- (13.7) の集団の広がりの項とソレノイドの項の数値確認 (軌道の項は薄い偏向磁石で確認した)、減衰の行列 `tr1` の各成分の手による導出と数値微分との照合 (§6。$dx_{pa}$ は確認した)。$dg$ の式 (§4.2)、`dee`・`dbeam` の構造と連鎖律 (§6) は導出した。ソレノイドがあるときの項は読みだけ。
- RADCOD・RADTAPER の分岐、`tradkn` (多粒子の同時処理)、スピンの項 (`sprot`)、`tphrec` (光子の記録)。
- 軸からずれた四極の、$\gamma$ が大きい極限での古典放射の式の適用範囲 (臨界エネルギーに比べて十分短い、半古典 (量子) の補正は無視)。
- $\gamma$ が小さい (低エネルギー) とき、$N_\gamma$ の式、$u_c$ の式の適用。3 GeV 以外のエネルギーは確認していない (§4.9・§6.4 は 0.58 GeV の偏向磁石)。
- §6.4: 励起の行列の閉じた式 (13.7d) は、扇形 (端の角なし)・磁場が一様・設計軌道の上・1 次の運動方程式の範囲。端の角・F1・軌道のずれた場合は扱っていない。リング 1 周での 1 次の偏りの打ち消し (13.7f) は、収束が刻みの 2 次であることだけを確かめた (偏向磁石ごとの項の和は確かめていない)。四極・MULT・UND の励起の刻みは調べていない。勾配なしの偏向磁石の追跡の $z$ を含む成分の $-0.2$〜$-0.5\%$ の原因 (刻みとみている) は確かめていない。追跡の統計は ASTRID2 (0.58 GeV) の偏向磁石 1 台と 1 周、PF (2.5 GeV)・大きなリング A (3 GeV) の 1 周だけ。K64 の乱数の周期を超えて引いたときの、平衡のビームの大きさへの影響は調べていない。K64 の追跡での平衡のエミッタンスは、励起の比と減衰の比から出した計算値 (ASTRID2 で 1.53 倍) で、追跡を平衡まで回して確かめてはいない。

## 付録 A. ヘルプの記述・K64 との違い

| 箇所 | 内容 |
|---|---|
| synchrotron-radiation の $\sin|\phi|$、$\rho_r$ | **原文で確認** (TeX 版・平文版とも)。`tradk1` の `ppa`・`al1 = al - z + zr00`、`rho = al1/theta` と一致。 |
| 「A component is sliced so that $N_\gamma\lesssim1$」 | **原文で確認**。分割数の式との対応は §4.6 のとおり未確認。 |
| 「derivatives ... obtained kinematically using the transfer matrix」 | **原文で確認**。`tradke` の `tr2`、`ddpz` など。 |
| 「In the region where the field is not uniform, such as the F1 region of a BEND, a special treatment for $\rho_r$」 | **原文で確認**。この章では扱わない (05 章、06 章)。 |
| ヘルプに無いもの | (1) $N_\gamma$・$u_c$・$\langle u\rangle$・$\langle u^2\rangle$ の式と定数 (本章 §3)。(2) 1 スライスの運動量・位置の更新 (§4)。(3) 励起の行列 (§6)。 |

## 付録 B. K64 の実装の癖・疑い (別枠)

- **`tradke` の `ddpx` の符号が追跡と逆** (B111): `tradke` は $+\tfrac12dp_x\,dg$、追跡 (`tradk1`・`tradkn`) は $-\tfrac12dp_x\,dg$。§4.3 の導出は追跡の符号を支持する (v2 は `tradke` を反転。k64 モードは K64 のまま)。
- **`tradke` の微分の 4 点の誤り** (B138、§6.3) と、SOL 内の `dbeam(8)` の添字 (B39、§6.2)。
- **追跡の `tbendi` (K1 ≠ 0 の偏向磁石) は、放射のあと曲率半径 `rhoe` を更新しない** (B76): 減衰分配がずれるほか、磁石の中で出た光子が横の運動を励起しない (§6.4 の (6)。偏向磁石 1 台の出口の $\langle x^2\rangle$・$\langle p_x^2\rangle$ が正しい値の $10^{-5}$ 倍以下)。v2 は修正、k64 モードは K64 のまま。
- **`Emittance[]` の励起は刻みの 1 次** (誤りではなく刻みの粗さ。B 番号なし): 1 刻みの励起を刻みの終わりに足す (§6.4 の (5))。要素 1 台の励起の行列は刻みの 1 次で小さく、リングの $\varepsilon_x$ は刻みの 2 次で収束する (K64 の既定の EMITDIV = 1 で $+2\times10^{-3}$〜$+2\times10^{-2}$)。v2 は EMITDIV の既定を 16 にしただけで、足し方は同じ。
- **`tradk1` の $dv$ の分母が (1.9) と違う** ($h_2 + p_2$ 対 $h_2 + p_rh_0$。§4.1 項目 5): 相対 $O(1/\gamma^2)$ で低エネルギーで効く。ソースの読みと数値例で確定、B 番号なし、gs では未確認。
- 放射積分の計算は kinematical method とは独立な、偏向磁石の曲率による積分で、四極・6 極のずれた軌道の放射を含まない (pysad の `radiation_integrals` の docstring)。リングの平衡エミッタンスは `tradke` による 6 次元の $D$、$B$ (14 章) で、放射積分とは別の計算。K64 の B06・B07 (RADINT) は [docs/30_sad_bug_report.md](../docs/30_sad_bug_report.md)。この章では確認していない。

## 付録 C. この章で使う Fortran の変数名

SAD の変数名の注釈の規約は [01_variables_and_conventions.md](01_variables_and_conventions.md) §8。

| Fortran の名前 | 式・意味 | 定義の場所 | pysad での名前 |
|---|---|---|---|
| `anrad` | $\tfrac{5}{2\sqrt3}\alpha$ | `tfsetparam.f` `tphyzp` | |
| `cuc` | $\tfrac32\lambda_C$ [m] | `tfsetparam.f` | |
| `rcratio` | $r_e/\lambda_C = \alpha$ | `tfsetparam.f` | |
| `cave`・`cuu` | $8/(15\sqrt3)$、$11/27$ | `photons.f:381` | |
| `gmin` | $g$ の下限 $-0.999999$ | `photons.f:381` | |
| `anp` | $N_\gamma$ = `anrad*h1*theta` | `photons.f` | |
| `uc`・`uct` | $u_c$ ($p_0c$ 単位)、$u_c/\phi$ | `photons.f` | |
| `theta` | $\phi$ = `asinz(ppa)` | `photons.f` | |
| `ppx ppy ppz` | $\bm q_2\times\bm q_1$ の成分 | `photons.f` | |
| `al1` | $L - z + z_{r0}$ (区間の長さ − $z$ の変化) | `photons.f` | |
| `de` | 平均損失 $\mathtt{cave}\cdot N_\gamma\cdot u_c$ | `tradk1` | |
| `dg` | $= -de/(1+2de)$ ($\delta$ の変化) | `tradk1` | |
| `dpx`・`dpy` | スライス内の $p_x$、$p_y$ の変化 (入口の $p_x$ を回して出口と引く) | `tradk1` | |
| `ddpx` | $-\tfrac12dp_x\,dg$ | `tradk1` | |
| `dee` | $N_\gamma\,\mathtt{cuu}\,u_c^2$ ($\delta$ の分散の増加) | `tradke` | |
| `dbeam` | 励起の増分 (ビーム行列 21 成分の並び) | `tradke` | |
| `tr1`・`tr2` | 減衰・伝搬の行列 | `tradke` | |
| `danp`・`duc`・`ddg` | $dN_\gamma$、$du_c$、$d(dg)$ の位相空間の微分 (連鎖律 §6.3) | `photons.f:1461-1466` | |
| `dh1r` | $d\ln h_1/dp_r = p\,p_0/h_1^2$ (コードは `p*p0/h1**2`) | `photons.f:1453` | |
| `dal` | $d\,al_1 = -\mathtt{tr2(5,:)}$ ($al_1 = al - z + z_{r0}$ の出口の $z$ に関する微分) | `photons.f:1457` | |
| `das` | $1/\sqrt{1 - x_{pa}^2}$ ($d\theta = \mathtt{das}\,dx_{pa}$) | `photons.f:1459` | |
| `xpa` | $|\vec x_p|/p_r^2 = \sin\theta$ (`xpx, xpy, xpz` の大きさ) | `photons.f:1404` | |
| `dxpx`・`dxpy`・`dxpz` | $\vec x_p$ の成分の微分 (§6.3) | `photons.f:1451-1452` | |
| `dpxr0`・`dpz00` | $p_{xr0}$ (入口の $p_x$ を断面の回転角で回したもの)、入口 $p_z$ の微分 | `photons.f:1445-1447` | |
| `pxr0`・`pz0`・`pz00` | 入口の $p_x$ を回した $p_{xr0} = c_pp_{xi} + s_pp_{z00}$、$p_{z0} = -s_pp_{xi} + c_pp_{z00}$、入口の $p_z$ | `photons.f:1393-1395` | |
| `dpxi`・`dpyi` | 入口の $p_x$、$p_y$ の微分 | `tradke` | |
| `erad` | $\tfrac{55}{24\sqrt3}$`urad` (§2) | `tfsetparam.f:119` | |
| `urad` | $\tfrac32\lambda_C/p_0$ | `tfsetparam.f:118` | |
| `crad` | $r_{\rm classic}(c/\mathtt{amass})^2/p_0/1.5$ | `tfsetparam.f:117` | |
| `cutoff`・`npmax` | ポアソンの累積の打ち切り ($0.9999$)・光子数の上限 ($10^4$) | `drndsr.f` | |
