# 17. ソレノイド (SOL)

最終更新: 2026-12-03

**この文書で分かること**: ソレノイド領域 (SOL ... SOL) の置き方と、領域内で使える要素。Twiss (CALC)・Emittance[]・EMIT・追跡 (TrackParticles)・幾何 (S・GX・GZ) ・POL のスピンがそれぞれどこまで使えるか。物理、K64 の癖、k64 と v2 の違い、限界。
**前提**: SAD の台本の書き方 ([`docs/03_ffs_commands.md`](03_ffs_commands.md))、`CALC`・`Emittance[]` の基本 ([`docs/07_calc_optics.md`](07_calc_optics.md)、[`docs/09_emittance.md`](09_emittance.md))。
**読む順**: 1 (何ができるか) → 2 (領域の仕組みと最小例) → 3 (置ける要素) → 5 (k64 と v2 で領域内に置ける要素が違う) → 7 (限界)。実装の詳細は 8 (開発者向け)。

用語: **SOL 領域** = `BOUND=1` の SOL から次の `BOUND≠0` の SOL までの区間。**正準運動量** = px + (bz/2) y のように、ソレノイド内でベクトルポテンシャルを含む運動量 (力学的運動量との区別に注意)。**GEO** = SAD の幾何 (座標 S・GX・GZ) を決める印。

## 1. 何ができるか


| 機能 | 状況 | 実装 |
| --- | --- | --- |
| TrackParticles (RAD OFF/ON、FLUC) | 対応。両モードとも、領域内に DRIFT・QUAD・BEND・**MULT (ANGLE=0)**・CAVI・APERT・SOL が置ける (3、5.4)。領域の途中の要素から始める・途中の要素で止めることもできる | `track6.py`、`track6n_ext.py` |
| CALC / INS の Twiss (CELL も) | 対応 | `solmap.py` |
| Emittance[] / EMIT (放射込み) | 対応 | `solemit.py` |
| 幾何 (S・GX・GZ・GCHI2・GCHI3) | 対応 (両モード。領域内に DRIFT・QUAD・SOL・MULT・BEND・CAVI) | `sgeo.py` (tsgeo) |
| POL のスピン (Emittance[]・EMIT・追跡) | 対応 (両モードとも、領域内の DRIFT・QUAD・BEND・MULT・CAVI と、SOL のずれ・傾き・F1。k64 は gs とスピンチューン 1e-7、追跡のスピン 1e-10〜1e-13: 5.4。Emittance[] の POL の量は k64 では領域内が K64 の式、v2 は運動量の向きで足す: B130)。領域内の APERT は、スピン追跡の経路では NotImplementedError | [`docs/16_spin_pol.md`](16_spin_pol.md)、docs/16 の 5.3 節 |
| CALC6D、RADCOD つきの CALC | **対応 (両モード)**。k64 は gs と 1e-9 | `ffscmd._check_sol_optics`、`calc6d._turn` |
| Touschek (INTRA) との組み合わせ | **対応 (両モード)**。INTRA + SOL の Emittances は gs と εx・εy 2e-8、εz 9e-8 (相対)。TouschekLifetime は gs・pysad とも NaN (この条件で確認できず) | `touschek._tturne_intra` |
| 領域内の MULT (ANGLE=0) | **両モードで対応** (k64 は gs と全桁。5.4) | 5.4 |
| 領域内の BEND・CAVI | **両モードで対応** (k64 の BEND は gs と EMITX 2e-10、CAVI は EMITX 1e-10。K64 の癖まで再現: 下の 5.4) | 5.3、5.4 |
| BOUND=0 で BZ≠0 の SOL (領域の外のソレノイド) の Twiss | 未対応 (NotImplementedError) | `solmap.annotate` |
| ずれ・傾き (DX DY DPX DPY DZ CHI) と F1 のある SOL の追跡・Twiss・Emittance[] | **両モードで対応** (k64 は gs と全桁。5.3.3、5.4) | |

## 2. SOL 領域の仕組みと使い方


SAD の SOL は「ソレノイドの境界」を表す長さ 0 の要素である。

- `BOUND=1` の SOL を **対** で置く。最初の SOL から次の BOUND≠0 の SOL までが 1 つの領域。
- 領域の中は、BZ を持つソレノイド内の **正準運動量** (力学的運動量は `px + bz/2·y`、`py − bz/2·x`) で動き、横方向が結合する。
- BZ の単位は T。規格化した `bz = BZ / (p0/c)` が使われる (K64 の `tfbzs`)。BZ は領域の始端の SOL の値が領域に入り、領域内の SOL (BOUND=0、`SM = (L=0 BZ=0.8)` のような) は途中で BZ を変える。終端の SOL は BZ を 0 に戻す (pysad は終端の BZ を 0 として扱う)。
- 領域内の SOL の `DISFRIN=1` はフリンジなし。
- **GEO=1 は対の片方だけ** に付ける。両方に付けると K64 は ` Duplicated GEO of Solenoid` を出して領域を扱わない (pysad も同じ警告)。BOUND の対がないと ` Missing BOUND of Solenoid`。
- L は 0 にする (SOL 自体は長さを持たない)。領域の長さは中の DRIFT・QUAD の長さの和。

### 動く SAD スクリプト (最小例)


[`pysad/tests/script_tests/test_sol_optics.py`](../pysad/tests/script_tests/test_sol_optics.py) の s1 と同じ台本。

```
MOMENTUM = 1.7GEV;
DRIFT DR = (L=1) DR2 = (L=0.5);
QUAD QF = (L=0.3 K1=0.3) QD = (L=0.3 K1=-0.25);
BEND B = (L=1 ANGLE=0.2);
SOL SA = (L=0 BZ=0.3 BOUND=1) SB = (L=0 BZ=0 BOUND=1);
MARK ST = ();
LINE BL = (ST QF DR B DR2 QD DR SA DR2 QF DR2 QD DR2 SB DR B DR);
FFS;
USE BL;
CELL; NORAD; NOFLUC;
CALC;
Print["TUN ", Twiss["NX", "$$$"]/(2 Pi), " ", Twiss["NY", "$$$"]/(2 Pi)];
Exit;
```

結果の意味: 1.7 GeV の電子では p0/c = 5.67 T·m なので、`BZ=0.3` T は規格化した bz = BZ/(p0/c) = 0.053 1/m の弱い場。この 1 セルのリングで (νx, νy) の端数は (0.2928, 0.1040) (k64・v2 とも同じ値)。領域の中では横方向が結合する (領域内の Twiss は正準運動量での値)。


BZ=0.3 T、1.7 GeV の領域である。ただしこの例は GEO=1 を付けていない (5.2 の 2 の K64 の癖。Twiss は GEO に影響されないが、S 座標を使う量は影響される)。実用では `SA = (L=0 BZ=0.3 BOUND=1 GEO=1)` とする。

![SOL 領域を含むラティスの光学](figures/17_sol_ring_optics.svg)

図の読み方: 上の最小例のラティス (1.7 GeV、SA〜SB の間が BZ = 0.3 T の SOL 領域) の 1 周 (s = 0〜約 9.2 m) の光学。上段は √βx (青の実線)・√βy (橙の破線)、中段は ηx・ηy [m] (結合があるときの EX・EY はモード座標の分散。docs/07 §3)、下段はラティスで、SA と SB の間が SOL 領域。チューンの端数は (0.2928, 0.1040)。SOL 領域 (s ≈ 4.1〜5.8 m) の中では、曲線が階段状に描かれる (領域内の描画点の扱いは未確認)。

### 追跡と放射 + Emittance の例


`bench_level9.sad` (リング `RINGS`、2.5 GeV、`SB = (BZ=2 BOUND=1 GEO=1)`、`SE = (BZ=2 BOUND=1)`、領域内に `D1 QD`):

```
SOL   SB = (BZ=2 BOUND=1 GEO=1)  SE = (BZ=2 BOUND=1);
LINE CELLS0 = (ORG CA QF DQS SF DS B SB D1 QD SE DQS SD DS B D1);
...
USE RINGS; RFSW; CELL; CALC; emit;
NORAD;  b100 = TrackParticles[beam0, 1, 1, 100];
RAD; NOFLUC; b100 = TrackParticles[beam0, 1, 1, 100];
```

領域内の追跡は [`pysad/tests/script_tests/test_track6n_ext.py`](../pysad/tests/script_tests/test_track6n_ext.py) (`test_track6n_vs_track6`: SOL を含む格子で numba 版と Python 版が NORAD・RAD・FLUC とも座標 1e-13 以内、乱数の最終状態まで一致、`test_thin_mult_and_sol_not_ignored`、`test_apert_with_solenoid`)。
Emittance[] は [`pysad/tests/script_tests/test_sol_emit.py`](../pysad/tests/script_tests/test_sol_emit.py) (e1: 12 セルのリング、BZ=2、回転四極 QS、領域内の SOL SM、QFE の DX DY で軌道が領域を斜めに通る。RFSW)。幾何は [`test_sol_geo.py`](../pysad/tests/script_tests/test_sol_geo.py)。

## 3. 領域内に置ける要素


| 要素 | 追跡・Twiss・Emittance | 備考 |
| --- | --- | --- |
| DRIFT | 対応 | bz≠0 では `tdrift_solenoid` (回転しながら進む) |
| QUAD | 対応 (両モード) | `DX DY`・`ROTATE`・`F1`・`F2`・`FRINGE`、K1=0 (F1・FRINGE があってもソレノイドの中のドリフト)、L=0 (恒等) も可。`CHI1`・`CHI2` は読まれず、書いても結果は変わらない (未実装)。RAD ON の追跡の k64 は、K64 の癖のとおり本体が恒等 (5.4) |
| L=0 の要素 (MARK など) | 対応 (恒等) | |
| 領域内の SOL (BOUND=0) | 対応 | BZ の段差 (フリンジ `tsfrin`)。領域内の SOL に書いたずれ・回転は使わない (K64 も使わない) |
| BEND | **両モードで対応** (5.3、5.4) | K0・ANGLE の曲がりは設計軌道に入り、出口の SOL の座標変換が吸収する (MULT の K0 と同じ)。`K1`・`DX`・`DY` は NotImplementedError |
| MULT (ANGLE=0) | **両モードで対応** (5.4) | K0..K21・SK0..SK21、`DX DY DZ CHI1 CHI2 ROTATE`、F1・F2・FB1・FB2・FRINGE、AE1・AE2、RAD、RF。ANGLE≠0 は NotImplementedError |
| CAVI | **両モードで対応** (5.3、5.4) | k64 は K64 のとおり、Emittance[]・CALC ではドリフト、追跡は vc=0・vnominal=1 (5.4) |
| APERT | 両モードで対応 (領域内の APERT で粒子が落ちる。写像は恒等) | スピン追跡の経路 (POL + RAD) は NotImplementedError |
| SEXT・OCT・DECA・DODECA | **両モードで追跡に対応** (K_n だけを持つ MULT として追う。受け取ったままの K64 は SIGSEGV (B35)。`tsol` に `tmulti` の枝を足したビルドの gs と、SEXT・OCT、BZ = 0 と 0.8、3 GeV、4 粒子の追跡で、k64 は 1e-15・v2 は 1e-6 以内。`test_sol_thin_multipole.py`) | CALC・Emittance[]・放射つきの追跡は確かめていない |
| COORD・BEAMBEAM など上記以外 | 両モードで未対応 (v2: `SolRegionError` = K64 の tsol.f が出すはずの文 `Only DRIFT, BEND, … are supported within SOL`。K64 は SIGSEGV。B35) | k64 モードの領域内の COORD は、エラーにならず恒等として通る (K64 は落ちるので比べられない。使わないこと) |
| BEAMBEAM | 未対応 | K64 の tsol が SIGSEGV で落ちるので比較できない |

領域の外 (BZ=0) の要素は通常どおり。`bench_level9.sad` の冒頭コメントは SADHelp どおり「DRIFT・直線 BEND・QUAD・MULT」と書いているが、実際に動くのは上の表の範囲。

## 4. 各機能の対応 (pysad の構成と K64 の対応)

### 4.1 追跡 (`track6.py`、`track6n_ext.py`)


K64 の `tsol.f` の直訳。`track6.py` の `_tsol_region` (Python)、`track6n_ext.py` の `compile_sol_region` と `K_SOL_FRIN`・`K_SOL_DRIFT`・`K_SOL_QUAD` (numba)。
RAD ON の四極は `tsolqur` (スライスを外側、粒子を内側、各スライスの後に全粒子 `tradk`)。スライス数は `ndiv = 1 + int(|L·hypot(K1·L/L, bz)|/eps)`、eps=0.2 (EPS 指定あり: 0.2×EPS)、RAD のときは `ndivrad` の大きい方 (上限 1000)。
numba 版で作れない要素 (領域内の BEAMBEAM など) は `NotImplementedError` で Python 版にフォールバックするが、損失の処理は Python 版にない。

### 4.2 Twiss (CALC / INS) (`solmap.py`、K64 の `tsole1`)


追跡と同じ numba カーネルを 1 粒子に使い、COD での **数値微分 (中心差分 1e-7)** を行列にする。K64 の `tsolque` の解析行列は写していない。
`CALC` のたびに `solmap.annotate` が領域内の要素に `_solmap` を付ける。領域内の Twiss の座標は領域内の正準運動量での値 (K64 の `tsole1` と同じ)。

### 4.3 Emittance[] / EMIT (`solemit.py`)


K64 の `tsole1` の放射の経路。写像は追跡カーネルの数値微分、放射は bz 付きの `emit6d._State.tradke(al, 0, bzh)`。要素ごとの対応は 8 節の表。
`tradke` の bz 付き (正準運動量 → 力学的運動量、`bzhr0`、`dbeam` の `b=bzh/2` の項) は `perfkern.tradke_db` の `bzh`・`bzhr0` 引数。

### 4.4 CALC6D・RADCOD つきの CALC・Touschek (INTRA)

**両モードで対応** (gs に合わせた: gate なし)。SOL (BZ≠0 または BOUND≠0) を含む CALC6D と RADCOD つきの CALC は、`_check_sol_optics` が領域を annotate して通し、`calc6d._turn`・`touschek._tturne_intra` が領域内の要素 (`_solmap`) を `solemit.emit` で通す (`emit_extra` と同じ)。K64 は `qtwiss` の 4D が領域を `qsol` (`tsole1(.. enarad=.false.)`)、CALC6D が `qtwissfrac` の `tsole1(…, .true., .true.)`、INTRA の `tturne` が領域内の要素を `tsole1` で通す。
確認の例: 3 GeV、周長 45.8 m の 12 セルリング (BZ = 2 T の領域、回転四極、QFE の DX・DY) [`example/07_spin_solenoid_special/elem_SOL_calc6d_intra.sad`](../example/07_spin_solenoid_special/elem_SOL_calc6d_intra.sad) は、k64・v2 の両モードで完走する (2026-11-23 に実行して確認)。k64 モードは K64 (gs) と 1e-9 で一致 (数値は [`docs/history/17_sol_validation.md`](history/17_sol_validation.md))。v2 モードは RADCOD つきの CALC6D と INTRA の値が k64 と異なる (例: INTRA の εx は k64 で 2.706e-7、v2 で 2.787e-7。4D の CALC の νx の差は 4e-9)。差の原因は未確認 (v2 は K64 の誤りを直した動作で、違いの一覧は [`docs/28_v2_vs_k64.md`](28_v2_vs_k64.md))。
未確認: TouschekLifetime の値 (gs が NaN)、BOUND=0 の SOL (BZ≠0) の CALC (NotImplementedError)、RADTAPER + SOL、WSPAC・INTRA + SOL の併用の値。

### 4.5 幾何 (`sgeo.py`、K64 の `tsgeo.f`)


GEO≠0 の SOL (始端なら前向き、終端なら後ろ向き) の DX DY (位置) と DPX DPY (向き) から軌道を作り、領域内の DRIFT・QUAD・SOL・MULT・BEND・CAVI を通して `geo`・`pos` を作る。
軌道が軸上 (DX DY DPX DPY が 0) で、領域内に設計軌道を曲げる要素 (BEND、K0・SK0・ずれ・傾き・ANGL つきの MULT) もないときは、直進と同じ経路。K0 つきの MULT があると、K64 は領域の中の設計軌道の曲がりを出口の SOL の `DX DY DZ CHI1..3` に書き込み、追跡の出口の座標変換 (trots) が打ち消す。軸上と見なして直進で済ますと K0 の蹴りが打ち消されず、gs と K0 の大きさだけずれる (5.4)。`LINE["S"|"GX"|"GZ"|"GCHI2"|"GCHI3", k]` が gs と一致する (6)。
fit の `GX..` の解析微分 (`tdgeo`) は、k64 モードでは K64 と同じ領域の外の式 (`match6d.tdgeo_term`) で、領域内の変数の影響は入らない。v2 モードは領域内の変数を中心差分にする (5.3.3)。

`Solenoid` の DPX DPY DX DY DISFRIN DBZ を parser が読む (BZ BOUND GEO とあわせる)。`GEO` がない SOL 領域は K64 と同じ文面の警告 (` Missing GEO of Solenoid …`) を出して直進扱いにする (K64 は S 座標が途切れる: 5.2 の 2)。領域の幾何 (`tsgeo`) は DRIFT・QUAD (K1=0・L=0 を含む)・SOL・MULT・BEND・CAVI について両モードで対応している。

## 5. k64 と v2 の違い・K64 の癖

利用者の結果に影響する違い: **領域内に置ける要素は両モードで同じ** (DRIFT・QUAD・BEND・MULT (ANGLE=0)・CAVI・APERT・SOL・L=0 の要素。ずれて傾いたソレノイド `DX DY DZ CHI1..3`・`F1` も使える)。**違うのは中身**: k64 モードは K64 の式と癖をそのまま再現して gs と合う (5.4)。v2 モードは、領域内の BEND・CAVI・放射つきの四極・傾いた MULT・DRIFT の刻みなどを物理的な動作に直してあり、ローレンツ力の数値積分などで確かめた (5.3)。

### 5.1 k64 と v2 の対応表


| 項目 | k64 モード | v2 モード |
| --- | --- | --- |
| 領域内の BEND | tdrift (K64 の tsol)。曲がりは設計軌道に入る。gs と EMITX 2e-10 | 直線の座標のままの一様な双極磁場 (`ANGLE + K0`、`ROTATE + DROTATE`、RAD)。`K1`・`DX`・`DY` は NotImplementedError |
| 領域内の MULT (ANGLE=0) | K0..K21・SK0..SK21、`DX DY DZ CHI1 CHI2 ROTATE`、F1・F2・FB1・FB2・FRINGE、AE1・AE2、RAD、`VOLT` (RFSW か TRPT)。CALC・設計軌道は K64 の tmulte (5.4) | 同じ範囲。CALC・設計軌道も追跡と同じカーネル (5.4) |
| 領域内の CAVI | Emittance[]・CALC は電圧のないドリフト、追跡は vc=0・vnominal=1 の tmultiacc (K64 のとおり。5.4)。gs と EMITX 1e-10・追跡 1e-12 | `L VOLT PHI DX DY ROTATE`、端のフリンジ。TRPT の加速、wake、`AUTOPHI`。使えない: `V1 V20 V11 V02`、ANGLE≠0 の MULT |
| 領域内の APERT | 領域の外と同じ判定で落ちる | 同じ |
| ずれ・傾き `DX DY DZ CHI1..3`、`F1` | 対応 (入口の trots の z は K64 のまま。出口は両モード同じ) | 対応 (GEO=1 の SOL に `DX DY DPX DPY`、軸はソレノイドの軸、F1 は端の放射の長さ。入口の z にも −dv·DZ を入れる) |
| 領域内の K1=0 の四極・BEND・CAVI の幾何 | 対応 (K64 の式) | 対応 (幾何は追跡と同じカーネル) |
| 領域内の変数の `tdgeo` (fit の幾何の微分) | K64 と同じ領域の外の式 | 中心差分 |
| CALC6D・RADCOD つきの CALC・Touschek (INTRA) | 対応 (k64 も gs と 1e-9) | 対応 (両モード同じ) |

v2 の領域内の BEND・MULT・CAVI の条件と確認の範囲: 電子、0.5〜3 GeV、bz = 0.3〜3 1/m、ローレンツ力の数値積分と 1e-14〜1e-8。v2 の動作そのものを gs と比べた数値は、領域内の MULT だけにある (5.4。k64 との違いは 1e-10〜1e-5)。bz ≥ 3 1/m を超える場、領域内の MULT・CAVI の POL (Emittance[]) は確認済み (5.3 節。bz = 20 まで)。加速する CAVI の POL (Emittance[]) は未確認。領域内の四極の DX・DY (追跡・Emittance[]・幾何) は対応している (gs と全桁)。

### 5.2 K64 の癖


1. **SOL (BOUND≠0) の長さを周長に入れない**。周回周波数 (omega0)・空洞の位相・MomentumCompaction・偏極時間に効く。
   pysad は `emit6d._emit_circ` で同じにしている (追跡の `circ` もこれを使う)。PLANAR + SOL で周長 45.6 のときと偏極時間が 15 桁一致した ([`docs/history/work_unimpl.md`](history/work_unimpl.md))。
2. **GEO が無いと S 座標が途切れる**。K64 の `tsgeo` は ` Missing GEO of Solenoid` を出し、領域の S 座標がつながらない。MomentumCompaction が約 100 倍、偏極時間が約半分など、周長を使う量が狂う。
   pysad は同じ警告を出して直進扱い (つなぐ) にするので、**この狂いは再現しない**。参照の gs はすべて GEO=1 付きで作った。
3. **`tsolqur` の最後の半ステップ**: RAD ON の bz≠0 の四極では、スライスごとの `bzp = bz/(1+δ_i)` を粒子ごとに設定するが、最後の半ステップは再計算せず、**最後に `tzsetparams` を呼んだ粒子 (最後のスライスの最後の粒子) の bzp を全粒子に使う** (K64 `tsolqu.f:519-531`)。
   結果が粒子の並びに依存し、差は δ_i − δ_last に比例する。pysad の `tsolqu_bz_all` が再現している (`track6n_ext.py`)。RAD OFF の `tsolqu` は粒子ごとの値。bench_level9 の追跡で確認。
4. `dbeam(8)` が `beam(2)−beam(10)+b·beam(4)` と書かれている (力学的運動量の共分散なら `beam(9)` のはず): gs に合わせてそのまま写した ([`docs/30_sad_bug_report.md`](30_sad_bug_report.md) B39。bzh=0 では効かない。試験の ε は直しても全桁同じで、どちらが正しいかは決まらない)。
5. 領域内の軌道が 0 でも K64 は `itgetqraddiv` の下限 (pmin) で刻み数が増える。pysad も写している。
6. `tsolqum` (MULT 用) の z の dv 項は `tsolqu` と式が違う (SAD の不整合を再現。MULT の追跡の話で領域内ではない)。

### 5.3 v2 モードの SOL 領域


記録: [`docs/history/v2_changes_C.md`](history/v2_changes_C.md)・`v2_changes_C2.md`、試験 [`test_v2_C_sol.py`](../pysad/tests/script_tests/test_v2_C_sol.py) (32)・[`test_v2_C2_sol.py`](../pysad/tests/script_tests/test_v2_C2_sol.py) (11)・[`test_v2_C2_solrf.py`](../pysad/tests/script_tests/test_v2_C2_solrf.py) (9)・[`test_v2_C2_spin.py`](../pysad/tests/script_tests/test_v2_C2_spin.py) (17)。例 [`example/07_spin_solenoid_special/elem_SOL_region_elements.sad`](../example/07_spin_solenoid_special/elem_SOL_region_elements.sad)・`elem_SOL_tilt_offset.sad`・`elem_SOL_RF_TRPT.sad`・`spin_tracking_sol_und.sad`。
**根拠はローレンツ力 dp/ds = (p × B)/pz の数値積分 (scipy の solve_ivp、rtol 1e-13)・Thomas-BMT 方程式・実験室系の座標変換の合成・極限の一致で、gs との数値比較ではない** (K64 には、領域内の放射つきの四極の本体が恒等になる・領域内の CAVI の電圧が効かない、などの癖があり、v2 はそこを変えている: 5.4、docs/28)。このうち領域内の CAVI の電圧は、K64 の側の誤り (領域内の厚い多極の呼び出しの引数のずれ) を直した gs と比べてあり、v2 の追跡が 1e-10 以内、Emittance[] の縦のチューンが 1e-9 以内で一致する ([`test_sol_cavi_fixed_gs.py`](../pysad/tests/script_tests/test_sol_cavi_fixed_gs.py)。放射つきと、εx・SIGZ の全桁は比べていない)。条件: 電子、0.5・1・3 GeV、周長 91 m の FODO リングと 4〜6 m の輸送路、ソレノイド 1〜3 T (bz = 0.3〜3 1/m)、空洞 20〜200 MV (1.3 GHz)・4 MV (500 MHz)。**実機の大きなリングでは確かめていない。bz ≥ 3 1/m を超える場は未確認。**

#### 5.3.1 領域内の BEND・MULT・CAVI・APERT (B69、B35)

- **BEND**: `L`、`ANGLE + K0` (蹴りの大きさ)、`ROTATE + DROTATE` (向き)、`RAD`。**ソレノイドの軸の座標のままの一様な双極磁場** (tsol.f の `tdrift(al, bzs, phiy, phix)`)。設計軌道は曲がり、出口の SOL の座標変換が吸収する (tsgeo。5.4)。`K1`・`DX`・`DY` は NotImplementedError (四極成分は QUAD か MULT で)。
- **MULT**: K0..K21 と SK0..SK21、`DX DY DZ CHI1 CHI2 ROTATE`、F1・F2・FB1・FB2・FRINGE、AE1・AE2、RAD、`VOLT` (RFSW か TRPT)。本体は「ソレノイド + 四極」か「ソレノイド + 双極」の厳密解 (K0 と K1 が両方あるときは K64 の tsolqu と同じ式で、四極の中心のずれ dx0 = K0/K1 を力の項にだけ入れる)、ほかの多極は薄い蹴り。端のフリンジは bz つきの式 (5.4)。
- **CAVI**: `L`、`VOLT`、`PHI`、`DX DY ROTATE`、端のフリンジ。Emittance[] では [ソレノイドのドリフト半分 → 薄い空洞 → 半分] に分ける。
- **APERT**: 領域の外と同じ判定で粒子が落ちる (LOSSMAP の要素は APERT)。
- 使える計算: 追跡 (高速追跡)、CALC (INS/CELL) の Twiss と閉軌道 (`solmap`: 追跡の写像の数値微分)、Emittance[]・EMIT (`solemit`)。
- 根拠の数値: ローレンツ力の積分と力学的運動量で、BEND・K0 だけの MULT 1e-14、K1 つき 1e-10、6 極・8 極・スキューは bz = 0 の MULT と同じ分割誤差 (1e-8、EPS で減る)。放射損失 (2/3) r_e γ³ (K0/L)² L が bz = 0・0.4・2 で 2e-4。bz → 0 の領域内の要素 = 領域の外の要素 (リングの Twiss・Emittance[] が 2e-7)。CALC の軌道 = 追跡 (1e-12)。bz = 3 T のリングで減衰率の和 = 2U0/E (2e-3)。
- 放射の注意 (K64 の癖。docs/30 B80): ソレノイド + 双極の中の放射 (tradk) は 1 刻みの前後の向きの変化 (弦) から損失を出すので、らせんの回転角 bz·L が大きいと小さく出る (相対 (bz·L)²/12。bz·L = 1 で 8%)。v2 の領域内の BEND・MULT は bz·L/ndiv ≤ 0.02 に刻む。
- **使えない (明確なエラー)**: `V1 V20 V11 V02` (CAVI の高次の項)、ANGLE≠0 の MULT、RF つき MULT の Emittance[] のうち bz = 0 の領域と領域の外 (従来どおり未対応)、COORD・BEAMBEAM など (`SolRegionError`。SEXT・OCT・DECA・DODECA は、両モードで K_n だけを持つ MULT (領域内の MULT と同じ厚い多極) として追う: §3 の表)、track6 の経路 (POL + RAD) での領域内の TRPT の加速 (v2.1.0 で領域の外の CAVI は実装したが領域内は SADError)。(CALC6D・RADCOD つきの CALC は v2.1.0 で対応。)
- **未確認**: 加速する CAVI の POL (Emittance[])、RF つき MULT の RAD、領域内の空洞の wake の横の蹴りを gs と比べること、加速 + RAD の組み合わせ。

#### 5.3.2 領域内の空洞 (CAVI・RF つき MULT)

- **TRPT の加速**: `TRPT; RFSW;` で領域内の CAVI・VOLT≠0 の MULT が加速する。CALC (INS) の Twiss・軌道と `TrackParticles` に入る。`LINE["GAMMABETA", k]` が各位置の基準運動量。加速の後の領域の要素は、bz をその場所の運動量で規格化する (bz·p0(入口)/p0(その場所))。確かめた: 一様な縦電場 Ez = −(V/L) sin(ω(t − t_ref) + φ) と Bz の中の運動方程式を基準粒子と一緒に積分し、出口の運動量 1e-14、座標 5e-10 (20 MV)、3e-8 (200 MV: K64 の空洞の分割の精度)。CALC (TRPT) の軌道 = 追跡 (2e-9)。
- **wake**: `WakeFunction[Longitudinal|Transverse, "名前"] = {{z, w}, …}` (か旧式の `WAKE`) を領域内の CAVI・RF つき MULT に付けられる。wake が働くのは TRPT のとき。縦の wake によるエネルギー変化の合計は領域の外の同じ空洞と同じ (bz → 0 で 1e-6、BZ = 1 T でも)。横の蹴りの合計は 2% 以内 (gs との比較なし)。wake の重みの K64 の誤り (B84) は docs/13 §5.1。
- **AUTOPHI**: `CAVI … AUTOPHI=1` (MULT も)。空洞の位相 PHI + DPHI を、**設計軌道がその空洞に着く時刻** (Twiss の DZ) を基準に測る。追跡は直前の CALC の DZ を使う (CALC していなければ CALC してから)。TRPT の CALC では設計軌道がいつも公称の加速を受ける。リング (Emittance[]) では軌道が位相 PHI で通る (放射損失を補うには PHI を同期位相にする)。根拠: 設計軌道が DZ = 3 mm 早く着く輸送路で、AUTOPHI なしは DDP = 5.2e-4、ありは設計軌道の粒子の δ が 0 (CALC 1e-12、追跡 1e-9)。gs (TRPT、領域の外の空洞 2 台) の CALC の DZ・DDP と追跡が全桁一致 (v2 の定義 = K64 の TRPT の動作)。**AUTOPHI の意味は K64 のソースの読み** (SADHelp に説明がない)。リング (TRPT でない) の追跡の AUTOPHI は K64 と違う (K64 は位相の差が消える: docs/30 B85)。
- RF つき MULT の Emittance[]: bz≠0 の領域の中だけ対応 (領域内の CAVI の Emittance[] に端の RF のフリンジを足した。多極なしの RF MULT = CAVI が 1e-9、bz → 0 の領域内の CAVI = 領域の外のチューン 1e-8、K1・K2 つきは追跡の 1 周の行列の固有値とチューンが 3e-6)。

#### 5.3.3 ずれて傾いたソレノイド (`DX DY DZ CHI1..3`・`F1`)

```
SOL SA = (L=0 BZ=2 BOUND=1 GEO=1 DX=0.002 DY=-0.001 DPX=0.003 DPY=0.002 F1=0.1) SB = (L=0 BZ=0 BOUND=1 F1=0.1);
LINE … (… SA DS QS1 DV QS2 DS SB …);
```

- **GEO=1 の SOL** (領域の始端か終端のどちらか一方) に、設計軌道の位置 `DX DY` [m] と向き `DPX DPY` [rad] をソレノイドの系で書く。もう一方の SOL の DX DY DZ と両端の CHI1..3 は幾何 (tsgeo) が決める (利用者が書いた値は使わない。K64 も上書きする)。GEO が無い (か両端にある) 領域は、SOL に書いた `DX DY DZ CHI1 CHI2 CHI3` をそのまま座標変換に使う (K64 と同じ。設計軌道が閉じるかは利用者の責任)。
- 領域の中の要素 (DRIFT・QUAD・BEND・MULT・CAVI・SOL) の軸は **ソレノイドの軸**。領域の中の Twiss・軌道 (`Twiss["DX", …]`) はソレノイドの系の値。領域の外では設計軌道 = 0 のまま。領域の長さ (L の和) は軸に沿った長さで、設計軌道の行路長との差は出口の SOL の DZ に入る。
- **`F1`** (≠0) は端の放射に使う長さ。RAD のとき、端の前後の力学的運動量の向きの変化を長さ F1 の一様な偏向として放射させる (`RAD=1` を SOL に書くと放射しない)。Δδ = −(2/3) r_e γ³ (Δbz·r/2)²/F1 と、入口 1e-5、領域内の SOL・出口 1e-4、F1 を 2 倍で半分。リングの U0 の増分 (2.11 eV) が式と 2e-3。
- 追跡の入口と出口で trots (回転 + 新しい基準面までの直進 + ずれ) を行う。入口の z にも −dv·DZ を入れる (K64 は出口だけ。差は dv·DZ で 3 GeV では 1e-13 m 以下。docs/30 B86)。
- 使える: `TrackParticles` (高速追跡、POL + RAD のスピン追跡)、CALC (CELL・INS) の Twiss と軌道、Emittance[]・EMIT、幾何 (`LINE["GX"…]`)、幾何の fit、MEASURE。リング: CALC の閉軌道は領域の外で 0、中はソレノイドの系で。CALC のチューン = 追跡の 1 周の行列の固有値 (2e-7)、減衰率の和 = −2 U0/E (2e-3)、BZ → 0 なら SOL なしのリングと同じ (チューン 1e-6、ε 1e-5)。
- 根拠: 実験室系の合成 (幾何からソレノイドの面と軸を置き、[直進 → 端の蹴り → ローレンツ力の積分 → 蹴り → 直進])。ドリフトだけの領域で 2e-12、四極・BEND・MULT つきは 1e-8。設計軌道の粒子は出口で 0 (1e-13)。BZ = 0 なら入口と出口の変換が打ち消して直進と同じ (1e-14)。30 MeV (v≠c の z の項)。
- **領域の幾何 (tsgeo) と `tdgeo`**: 領域内の BEND・MULT・CAVI・K1=0 の四極も軌道を追う (追跡と同じカーネル。設計軌道の粒子が出口で 0 に戻る: 領域内に BEND + MULT で 1e-12、ほかの粒子はローレンツ力の積分と 1e-8)。fit の幾何の条件は、変数が領域の中にあると中心差分 (軌道の回転の変化が入る) で、GY・GZ が領域内の四極の K1・ドリフトの L で収束し目標に 1e-8。
- **追跡を領域の途中から始める・途中で終える**: 両モードで使える (`TrackParticles` の区間の端が領域の中。途中で止めたときは出口の座標変換を通らない。K64 の gs と同じ。k64 は gs と 1e-15)。ずれて傾いた領域で途中から始めた値は確かめていない。
- **使えない**: 領域より上流の幾何に軸まわりの回転 (GCHI3≠0) があるラティスで、追跡を先頭以外から始めた場合 (区間ごとに幾何を作るので CHI3 が入らない)。領域内の APERT のスピン追跡 (NotImplementedError)。領域内の光子の記録は 5.3.6。
- **未確認**: ソレノイドの軸が設計軌道と大きく (10 mrad 以上) ずれる場合、領域内の SOL (BOUND=0) にずれ・回転を書いた場合 (K64 は使わない。pysad も無視)、GEO のない領域に手で書いた CHI の符号の約束 (ソースの式どおりだが、gs と比べていない)。v2 の入口の z の扱い (B86) は K64 と違うので、v2 の値は gs と dv·DZ だけ違う (k64 モードは gs と全桁: 5.4)。

#### 5.3.4 スピン追跡と Emittance[] の POL

- スピン追跡 (`POL; RAD;`): 領域内の BEND・MULT・CAVI・SOL (ずれ・回転・F1 つき) で通る。写像は高速追跡のカーネル、放射とスピンの歳差は track6 の tradk (Python)。Thomas-BMT の積分と、DRIFT 5e-7、BEND 3e-6、BEND + bz 1e-5、QUAD + bz 3e-6、MULT (K0+K1) + bz 5e-5 (1 GeV、0.4 m)。B81〜B83 (bsi、領域内の四極の bsi と放射の基準、刻みの角) は docs/16 の 5.3 節。K64 の領域内の四極 (RAD) は、軸上の粒子のスピンの回転が (1+a) bz L の半分、軸外の放射損失が 2.2 倍になる誤りがあり、v2 は直した (k64 モードはそのまま)。
- **Emittance[]・EMIT の POL の量 (B130)**: k64 は領域の中が K64 の式のまま: 軸上のソレノイドでは追跡と 2e-5 で合うが、ずれて傾いたソレノイドではスピンチューンで 1.5e-4〜1.1e-3、n0 の向きで 2.5e-3〜1.5e-2 rad 違う (縦磁場の積分を z 軸の向きに足す)。**v2 は B⊥ と B∥ を運動量の向きに分けて足す**: SpinTune の追跡との差 1e-13〜5e-7、n0 の差 0〜1e-5 rad (傾き 3・10 mrad、ずれ 2・4 mm、BZ = 2 T・0.8 m の領域。小さな FODO・ASTRID2・MPW 入り・PF・大きなリング A)。回転した縦磁場の歳差の閉じた式と追跡が 5e-7 (傾き 1〜50 mrad・1〜3 T・0.3〜1 GeV)。領域内の DRIFT・QUAD の放射・スピンの刻みは bz·L/n ≤ 0.02 (DRIFT の刻みは追跡にも入れている: 追跡のスピンは Thomas-BMT の積分と bz = 4.5 で 2.3e-7、9 で 8.9e-7、らせんの放射損失が 1e-4)。使えない・未確認: bz ≥ 3 1/m の QUAD・MULT の D は 1e-4 台 (放射の分割が EPS 由来)、領域内の QUAD の端の ψ は追跡と同じ模型 (hard edge の Bs なし。軌道が数 mm の範囲で確認、cm のずれは未確認)、領域内の CAVI の POL (Emittance[]) は VOLT=0 だけ確認、領域の外の B∥ (垂直な軌道の傾きの中の偏向磁石の B_y y')。docs/16 の「傾いてずれたソレノイドの POL の量」。

#### 5.3.5 領域内の四極のずれ・bz ≥ 3・領域内の CAVI のスピン

試験 [`test_v2_B1_sol.py`](../pysad/tests/script_tests/test_v2_B1_sol.py) (45 件)・[`test_v2_B3_geofit.py`](../pysad/tests/script_tests/test_v2_B3_geofit.py)・[`test_v2_E_spinsol.py`](../pysad/tests/script_tests/test_v2_E_spinsol.py)。記録 `history/v2next_B1.md`・`B3.md`・`E.md`。

- **領域内の四極の `DX`・`DY`** (両モード。gs と同じ)
  - **扱い**: K64 の `tquad` は `tsolrot` で座標を (dx, dy) ずらす。 ソレノイドの一様磁場のベクトルポテンシャルのゲージが変わるので正準運動量もずれる: x → x − dx、y → y − dy で px → px + (bz/2)dy、py → py − (bz/2)dx (出口は逆)。 追跡のカーネル (`k_sol_quad`)・`solemit`・`sgeo` に入れた。
  - **gs との一致**: gs と `LINE["GX"…]` が全桁一致 (領域内の DX・DY・ROTATE つきの 2 台)。
  - **幾何の fit** (QF の DX、QD の DY で M2 の GY = 0.0008、GZ = −0.0035): gs と v2 (解析微分 `match6d.sol_dcod`: 要素の写像 c_out = F(c − t) + t、t = (DX, −(bz/2)DY, DY, (bz/2)DX) より d c_out/d DX = (I − J) ∂t/∂DX) は 2 回の Newton で収束し、QF DX = 2.78848432670e-3 (gs) / 2.78848432669e-3 (v2)、QD DY = 2.66798056318e-3 (両方)。 解析微分は幾何の有限差分と 2e-3。 K64 の CHI3 の微分の式は領域の終端で GCHI3 が 0 に戻される (tsgeo の `tfderotgeo`) ので幾何の変化と合わない (9e-4 を返すが幾何は動かない): CHI3 を使う fit は K64 でも収束しない (B124)。
  - **使える範囲・未確認**: 使える範囲: 領域内の四極 (K1≠0・F1=FRINGE=0)。 SEXT・OCT・MULT は `_QDX_TYPES` に入れたが領域内のずれは未確認。 幾何の fit の解析微分 (`sol_dcod`) は、四極の F1・FRINGE と領域内の BEND・MULT のずれには未対応。 k64 モードでの、ずれた SOL の幾何の fit は確かめていない。
  - **例**: 例 [`example/03_matching/FFS_FIT_geometry_quad_dx.sad`](../example/03_matching/FFS_FIT_geometry_quad_dx.sad)。
- **bz ≥ 3 1/m** : 領域内の DRIFT・BEND・MULT (K0・K1・K2) の写像 (力学的運動量) がローレンツ力の積分と bz = 6・10・20 1/m で 1.2e-8 以内 (多極の分割 EPS の分)。放射損失 −(2/3) r_e γ³ (K0/L)² L が bz = 6・20 で 4e-5。**DRIFT の刻み** (v2): 領域内の DRIFT も BEND・MULT と同じく bz·al/ndiv ≤ 0.02 に刻む。1 刻みだと、軸を外れた粒子 (δ = 1e-3・−5e-3、0.4 m) のスピンが Thomas-BMT の積分と bz = 4.5 (0.1 GeV) で 1.5e-3、9 で 8.7e-3 (0.3 GeV の bz = 3 で 1.3e-4) ずれ、放射も bz = 9 で 1.7 倍外れる (`track6n_ext.k_sol_drift`・`track6._sol_drift_v2`。ndiv = 1 + int(\|bz·al\|/0.02)。刻んだ結果 2.3e-7・8.9e-7・4.5e-8、放射 1e-4)。k64 は 1 刻み (K64 のまま)。QUAD (K1 = 0.3、0.4 m) のスピンは bz = 4.5・9 で 2.0e-5・9.0e-5、MULT (K0 + K1) は 1.3e-4〜1.6e-4、BEND は 6e-7・9e-7 (放射の分割が EPS 由来で bz·al/ndiv ≤ 0.2 のため。v2 の既存の試験値を変えないため刻んでいない)。
- **POL の Emittance[] (MULT・CAVI)**: 平面リング (24 台の偏向磁石、0.5 GeV: aγ = 1.135、0.1 GeV: aγ = 0.227) の SOL 領域 (DRIFT・MULT (K1 = 0・0.05)・VOLT=0 の CAVI) の SpinTune が cos(μ/2) = cos(π ν0) cos(φ/2)、φ = (1+a) bz L と 1e-9 以内で一致 (bz = 0.6・4.5・9 1/m)。加速する CAVI の POL (Emittance[]) は未確認 (一周でエネルギーが元に戻る解析式は縦の運動を含む)。
- **加速 + RAD**: 領域内の RF つき MULT (TRPT、VOLT = 0〜100 MV、基準運動量 +0〜3.1%) の放射損失が −(2/3) r_e mc² (bz γ0² θ0)² L/E2 (θ0 = 1e-2、3 GeV、L = 0.5 m、bz = 3・9 1/m) と 1e-3 以内で一致 (加速しても損失は変わらない: 横運動量はソレノイドの縦磁場で変わらず曲率 κ ∝ p⊥/p² なので γ⁴κ² は一定)。
- **領域内の CAVI のスピン (B131)**: v2 は CAVI も放射・スピンの刻みに通す (K64 の `tsol` は CAVI を `krad = .false.` で呼ぶのでスピンが歳差しない。Thomas-BMT と 1e-9 台)。k64 は K64 のまま。
- **領域内の四極 (K1<0 の −90°、ROTATE) のスピンの座標系** (pysad の不具合。両モード): スピンの座標系を回す (track6 の `_tquad_sol`・`solemit._tquade`。K64 の `tsolrote` は `srot = rr·srot`)。k64 の Emittance[] の srot が gs と全桁一致 (BZ = 1 T、K1<0・ROTATE つきの四極)。
- **POL + TRPT の加速** (track6): SOL 領域の外の CAVI は v2 で実装。領域内は SADError (docs/16)。
#### 5.3.6 領域内の QUAD・MULT のスピンと光子 (試験 `test_v2_P4_sol_spin.py`・`test_v2_P4_sol_photons.py`)

- **領域内の QUAD・MULT のスピン (B146。v2)**: POL のとき領域内の QUAD を bz·al/ndiv ≤ 0.02 に刻む (Emittance[] の `solemit._tquade` と同じ。刻み bz·al/ndiv ≈ 0.2 だと弦の誤差で bz = 4.5・9 で 2e-5・9e-5)。端の縦磁場の積分 ψ (QUAD の k x y、MULT の k0 y + k1 x y + …) は端のフリンジを入れるとき (DISFRIN=0) だけ入れる (DISFRIN に関係なく足すと、MULT の K0 つきで 1.6e-4 ずれる)。Thomas-BMT の積分 (0.4 m、DISFRIN=1、軸上と軸を外れた粒子・3 つのスピンの向き) と bz = 0.3・3・4.5・9 1/m で **9.3e-7 以下**。D は追跡 1e-8・Emittance[] 2e-6、ASTRID2 (RF の前に BZ = 0.5 T・0.9 m の領域に QUAD・MULT) の Emittance[] の SpinTune が追跡の 1 周のスピン行列と 1.2e-7。領域内の CAVI (VOLT = 0・0.2 MV) の SpinTune は追跡と 1.6e-7 だが、位相 0 なので SpinTune がエネルギー変化にほぼ鈍い弱い試験。k64 は変えない。**未確認**: DISFRIN=0 の ψ を硬い端の B_s と軌道のフリンジ写像を合わせた厳密な基準で確かめていない、ずれ・ROTATE を持つ MULT の ψ、CAVI の加速・位相が 0 でないとき、大きなリング A・PF・8 GeV (0.1〜1 GeV・ASTRID2 までのリングで確認)。
- **領域内の光子 (B150。v2)**: RAD + FLUC + PHOTONS の TrackParticles で、領域内の DRIFT・QUAD・MULT (ANGLE=0) の光子を軌道上の位置に記録する (`track6._tsol_region_v2`)。3 GeV・BZ = 1 T の領域で、MULT (K0 = 0.01、L = 0.4 m) の放射点が放物線 x = (K0/2L) s² と 5e-7 以内、エネルギーの合計が 309 eV/粒子 (1500 粒子、古典値 285 eV、統計 8%)、RAD NOFLUC の損失が領域内と領域外 (bz = 1e-9) で 1e-17。gs は領域内の MULT・DRIFT を記録するが QUAD は記録せず (B150)、k64 モードは領域の始点の位置に記録する (K64 のまま)。v2 の位置・数は gs と比べていない。k64 は K64 のまま。使える範囲: 3 GeV、bz = 0.1 1/m、傾き・ずれのない領域。**未対応・未確認**: 領域内の BEND・SEXT・OCT、傾いた・ずれた領域の光子の位置 (`geo_frac` が領域の軸の傾きで別の系になりうる)、偏光 ξ の値、大きなリング。
- **領域内の加速 (POL + TRPT)** は実装しない: 刻みごとの基準運動量 p0(s)・bz p0/p(s)・歳差の aγ(s) の作り直しが要り、RF の電場を含む運動方程式の積分の独立な基準が無い。実装するなら `sol_mult_full` の刻みで `_RadHook` が基準運動量を更新し `_tradk_sol` に p(s) を渡す。現状は明示のエラー (`test_pol_with_trpt_acceleration_is_an_explicit_error`)。


### 5.4 領域内の MULT (ANGLE=0。k64・v2 の両モード)

K64 の `tsol.f` の `icMULT` → `tmulti1` → `tmulti` (追跡)。`track6n_ext.sol_mult_full` が 1 本の MULT の入口から出口までを通す。**gs (SAD Ver.1.4.4.2k64) の 1 回の `TrackParticles` と全桁 (k64 モードで 1e-9 以内) 一致する**ことを、`test_sol_mult_region.py` の 27 件 (v2 は 21 件) で確かめる。

実装した範囲 (K64 の `tmulti.f` の枝をそのまま):

- **多極**: K0..K21・SK0..SK21 (`ndiv` は多極の次数から K64 と同じ式。bz に応じて足す刻みは v2 のみ)。K1 が負・SK1 のとき `THETA2` の回転 (akang)。本体は K1=0 なら一様磁場 (`tdrift_bz1`)、K1≠0 なら `tsolqu` の bz≠0 の枝 (K0 がある場合は `dx0 = K0/K1` を力の項にだけ入れる。K1 が K0 に比べて極端に小さい (K0/K1 が 1e17) 補正四極も桁落ちしない) と bz=0 の枝 (`tsolqu_m1`)。
- **ずれ・傾き (`tsolrot`)**: `DX DY` (正準運動量のゲージ px += bz·dy/2)、`DZ CHI1 CHI2` (傾いた座標系での磁場 bxs・bys・bzs と、`bys·L`・`bxs·L` を K0 に足す)、`THETA2` の回転 (bxs・bys にも掛かる)。bz=0 の領域も同じ。K0 も K1 もなく傾きだけがある L≠0 の MULT は、分割なしの 1 回の `tdrift`。
- **端**: `FRINGE`=1・2・3、`F1`・`F2` の四極の線形フリンジ、`FB1`・`FB2` の K0 の端 (tblfri)、bz つきの `ttfrins` (四極 (nord=4) だけ bz に依存)、`AE1`・`AE2` (tmulk)。
- **領域の端の SOL**: `DX DY DZ CHI1..3` の座標変換 (trots)、F1 の放射。入口の trots の z は k64 では K64 のまま (出口だけ −dv·DZ)、v2 は入口にも入れる (5.3.3)。
- **領域の設計軌道 (tsgeo)**: MULT の K0 などで設計軌道が曲がる領域は、直進の近道をしない。出口の SOL の `DX DY DZ CHI1..3` が K64 と同じ値になる (領域内に MULT だけのとき 1e-16)。

**k64 モードの CALC と設計軌道は K64 の `tmulte` に合わせる**: K64 は追跡 (`tmulti`) と CALC・領域の幾何 (`tmulte`) で、傾き (CHI) のある MULT の出口の線形フリンジと、K0 も K1 もなく傾きだけがある MULT の双極の扱いが違う (`tmulte` の `tqlfre` は bz をまたいで正準運動量に作用し、bz=0 でも b を p で 2 回割る。傾きの双極 `bys·L` は `tmulte` の空の MULT の `tdrife0` に入らない。K0≠0 なら FB1 がなくても K0 の端 (`tbfrme`) を入れる。高次の多極の端のフリンジは四極だけ)。k64 モードは `ph.eflav` でこの `tmulte` の cod の式を `solmap`・`sgeo` の写像に使うので、gs の CALC・出口の座標変換と全桁合う。**v2 モードは追跡と同じカーネルで CALC・設計軌道を作る**ので、傾きのある MULT で k64 と 1e-10〜1e-5 違う (`K64_ONLY` の傾きのある MULT の 4 件。ほかに、K0 の大きな MULT の 2 件は v2 が bz·L に応じて刻みを足すので 1e-8 違う)。

実際のリングでの確認 (衝突点のソレノイドを持つ、周長 3016 m の 2 つの大きなリング。エネルギー 7.0 GeV (下の表の A)・4.0 GeV (B)。領域は 2 つで、領域ごとに SOL 400 個・MULT 約 900〜1100 個 (L=0.01、F1=0.01、FRINGE=3、SK0 つき、K21 まで))。この節の A・B はこの 2 つのリングの呼び名で、ほかの文書の「大きなリング A」(3 GeV、周長 603 m)・「大きなリング B」(8 GeV、周長 1436 m) とは別のリングである。k64 モード:

| 比較 | A (7.0 GeV) | B (4.0 GeV) |
| --- | --- | --- |
| 各領域 (SOL 400 個 + MULT 約 1400 個) だけの 1 回の追跡 (gs との最大差) | k64: 1e-16・2e-16。v2: 1.5e-12・4e-11 | k64: 2e-16・7e-16。v2: 1.5e-9・2.4e-9 |
| リング 1 周の追跡 (gs との最大差、値は最大 6e-2) | k64: 1.3e-13。v2: 1.3e-4 (領域の外の v2 の修正を含むので、gs とは比べられない) | k64: 4e-14 |
| 閉軌道 (全要素の最大差。gs の長い行の折り返しで読み損なう数行を除く) | k64・v2 とも約 1e-15 | 約 1e-15 (k64・v2) |
| チューン (gs) | 45.53099999999989・43.58100000000091 (k64: 差 1e-9・8e-10。v2: 2e-8・4e-8) | 44.5252000066904・46.59322001839322 (k64: 差 4.5e-9・2.4e-9。v2: 2.7e-7・1.2e-5) |

リング B には、逆向きに置いた BEND (ANGLE=0・K0≠0、FRINGE=1、FB1≠FB2 のウィグラー) がある。K64 の `tpara` は、逆向きの要素で入口の FB1 と出口の FB2 を入れ替える。parser がこの入れ替えを行う (FFS の `LINE["FB1"]` は定義の側の値を返す)。入れ替えないと、追跡が 1e-8、垂直チューンが 1e-5 ずれる。v2 は、領域の設計軌道と CALC を追跡と同じカーネルで作る (K64 の tmulte と少し違う) ので、領域の追跡が gs と違い (上の表)、さらに領域の外の v2 の修正 (領域の外の腕の追跡は gs と 6e-9) も加わって、チューンが 1e-8〜1e-5 違う。

**放射込みの EMIT・Emittance[] (RFSW RAD NOFLUC)、RAD 込みの追跡、CALC6D、幾何 (GX・GZ・S・GCHI2)、POL (スピン) の Emittance[]** も、領域内の MULT で動く (k64)。3 GeV の小さなリング (領域内に MULT 1 本: K1 のみ・K0 + F1 + FRINGE=3・L=0 の SK0 + K2・傾き CHI1 CHI2 DZ DX・SK1 + AE) で、gs と EMITX・EMITY・SIGE・SIGZ が 1e-5 (相対) 以内 (試験 `test_sol_mult_emit.py`)。傾きのある MULT は、座標変換を最初と最後だけにして、間の放射を傾いた座標系で行う (`solemit.py`)。k64 の Emittance[] も、領域の入口の座標変換 (trots) を通す。

同じ 2 つのリングの、別の版の台本 (A・B を 1 本ずつ。`CELL; CALC; RFSW RAD NOFLUC EMIT`) での、pysad の k64 と K64 の gs の比較:

| 量 | A: K64 gs | A: pysad k64 | B: K64 gs | B: pysad k64 |
| --- | --- | --- | --- | --- |
| EMITX [m] | 4.4486035e-9 | 4.4486048e-9 | 4.0577346e-9 | 4.0577340e-9 |
| EMITY [m] | 6.3597e-13 | 6.3570e-13 | 6.2400e-13 | 6.2373e-13 |
| SIGE | 6.320367e-4 | 6.320366e-4 | 7.429922e-4 | 7.429922e-4 |
| U0 [eV] | 2411893.7119 | 2411893.7192 | 1510150.2040 | 1510150.1934 |
| αp | 4.54873978e-4 | 4.54873978e-4 | 3.07650302e-4 | 3.07650303e-4 |

EMITY は 4e-4 違う (放射の分割の違いと思われるが未確認)。別系統の SAD (Ver.1.0.10.5 系) の gs は、K64 の gs と EMITY が約 1.6 倍違い (A: 3.77e-13、B: 3.96e-13)、U0 が 0.9% 違う (原因は調べていない)。pysad の k64 は K64 の gs に合わせてある。v2 は EMIT の既存の修正 (docs/28) で、K64 の gs と EMITX が 数 % 違う。

領域内の BEND・QUAD・RF 付き MULT・CAVI も、同じ小さなリングで gs と比べた (k64。試験 `test_sol_mult_emit.py`):

| 領域内の要素 | gs との EMITX の差 (k64) | 備考 |
| --- | --- | --- |
| BEND (K0) | 2e-10 | 曲がりは設計軌道に入り、出口の SOL の座標変換が吸収する (MULT の K0 と同じ)。このため、gs の出口では領域内の BEND の偏向がほとんど見えない |
| QUAD (F1・F2・FRINGE=1・3、K1<0・ROTATE) | 5e-8 以下 | 線形フリンジ tqlfre (bz をまたぐ。k64 の CALC・EMIT)、F1 の放射 |
| RF 付き MULT (VOLT)、傾き + RF | 1e-9、7e-7 | 傾きの出口の座標変換は RF の枝にもある |
| CAVI | 1e-10 (SIGZ 2e-11) | K64 の領域内の CAVI は、Emittance[]・CALC では電圧も RF の積算 (Vc) もない、ソレノイドの中のドリフトとして通る (VOLT=0・2e4・ドリフトで gs の EMITX が 16 桁で同じ)。pysad の k64 も同じにした。追跡は下の「追跡の癖」 |
| QUAD の K1=0・L=0・APERT | gs と全桁 | K1=0 の四極は、F1・FRINGE があってもソレノイドの中のドリフト、L=0 は恒等。APERT は恒等 |

K64 が落ちる組み合わせ: 領域内の **ANGLE≠0 の MULT** は、K64 の `tmultae` が `MULT with nonzero ANGLE and BZ is not yet supported.` と出して abort する (bz≠0 の領域)。bz=0 の領域では領域の外と同じに通す。要素名 `CC` を使うと K64 の gs が SIGSEGV で落ちる (記号の衝突。pysad は落ちない)。

**領域内の追跡の癖 (k64。gs と合わせてある)**

- (1) 領域内の **CAVI** の追跡は、K64 の `tsol.f` が `tmultiacc` を **vc=0・w=0・vnominal=1** で呼ぶ (gdb で確かめた: `p_*_CAVI` が入っていない)。 本体は `tdrift` (放射なし) になり、出口で基準運動量が質量 1 個ぶん (0.511 MeV) 上がって、以降の要素は新しい基準運動量で進む (gs の 1 周・3 周の追跡と 1e-12)。
- (2) 領域内 (bz≠0) の **放射つき四極** (RAD ON の追跡。`tquad` → `tsolqur`) は、gs で本体が恒等になる: x・px がほとんど動かず、K1 によらない (K1=0.4 と 0.001 で 16 桁同じ。`tsolqur` の最初の (正準 → 力学) は粒子ごとの bzp、最後の (力学 → 正準) は最後の粒子の bzp なので、その差 (bzp_i − bzp_last)·y/2 だけ運動量が残る)。 放射のない追跡 (NORAD)・Emittance[]・CALC では四極が効く。 MULT の K1 は RAD でも効く。 理由は特定できていないが、挙動は 1 粒子・3 粒子、EMIT の有無、POL の有無、F1・F2・FRINGE・K1<0・ROTATE の 11 通りで同じで、pysad の k64 はこれを再現する (座標 2e-12・スピン 7e-12)。 v2 は四極が効く物理的な動作 (docs/28)。
- (3) 領域内の **MULT** の放射・スピンの歳差 (RAD + POL の追跡) は、K64 の `tmulti` の `bsi` (`tsolqu` の ibsi=1・0・2、6 極以上の端の項、K1=0 の刻みは `bsi` に触れない、`tradk` の末尾で `bsi=0`) と、`tsolqu` の外 (正準運動量) で `tradk` を呼ぶ式のとおり (gs と 1e-13)。
- (4) 領域内の BEND の RAD + POL は K64 の `tdrift` (bsi0・tradk1) のまま (gs と 1e-10)。
- (5) **ずれた四極** (DX・DY≠0) は設計軌道を蹴る。 出口の SOL の座標変換が吸収するので、gs では最終的な軌道への効果がほとんど見えない (K0 のある MULT と同じ。`sgeo.region_bends_orbit`)。

**領域の外の MULT の CHI1・CHI2・DZ**: K64 の `tmulti`・`tmulte` は `tsolrot` (bz=0) で座標を傾ける。pysad は以前この傾きを領域の外では無視していた。領域内の MULT と同じ `K_SOL_MULT` (bz=0) の経路に載せた (`alg = L/2`)。追跡・CALC・Emittance[]・Python の経路 (POL) とも gs と合う (追跡 1e-11、EMITX 3e-8)。逆向きに置いた MULT は AE1↔AE2 も入れ替える (tmulte1)。

使えない・未確認: ANGLE≠0 の MULT の領域内 (bz≠0 は K64 も abort。bz=0 は領域の外と同じに通す)、`tmultiseg` (分割した要素)、領域内の MULT の RADIUS (空間電荷。SPAC のとき)、リング A の領域内の `DISP G`、領域内の QUAD の RAD の追跡の癖の原因 (上の (2))。傾きのある MULT の CALC の行列は数値微分 (解析行列ではない)。

## 6. 検証

- K64 (gs) との比較 (k64 モード、領域内は DRIFT・QUAD・SOL): Twiss はチューン 1e-15、領域内の β・α・分散・結合 1e-11。Emittance[] は εx 2e-12〜4e-9、εy 4e-10〜2e-8、チューン 1e-11〜1e-13。幾何 (S・GX・GZ・GCHI2・GCHI3) は 18 要素で相対 1e-9。追跡は NORAD 5e-11 以下。RAD ON の追跡は、領域内の四極の K64 の癖 (5.4 の (2)) まで合わせてあり、回帰の bench_level9 は現在の gs (2026-12-01 のビルド) の出力が基準 (7 の 1)。
- 条件: GEO=1 を付けた SOL、エネルギー 1.7〜3 GeV (追跡は 2.5 GeV)、BZ 0.3〜5 T の範囲。これ以外 (低エネルギー、極端に大きい BZ) は未確認。
- 領域内の MULT・BEND・CAVI・QUAD の端とずれは、k64 モードで gs と比べた (5.4)。v2 モードで K64 と変えた部分は、ローレンツ力の数値積分・Thomas-BMT・極限の一致で確かめた (5.3)。
- 試験: `test_sol_optics.py` (4)、`test_sol_emit.py` (3)、`test_sol_geo.py`、`test_track6n_ext.py`、`test_sol_mult_region.py`、`test_sol_mult_emit.py`、`test_reversed_elements.py`、`test_v2_C_sol.py` ほか (5.3 に列挙)。
- 一致の表は [`docs/history/17_sol_validation.md`](history/17_sol_validation.md)。

## 7. 限界・未確認


1. **SOL (BZ≠0) 領域内の四極 + RAD の追跡は、gs のビルドで結果が違う**。現在の gs (2026-10-19 以降のビルド。2026-12-01 のビルドも同じ) は、領域内 (bz≠0) の放射つきの四極の本体が恒等になる (K1 によらない。5.4 の (2)。理由は未特定)。2026-10-12 のビルドの gs の出力 (`bench_level9.result.gs_20261012_old`) は、四極が効く動作だった。
   k64 モードは現在の gs に合わせてある (回帰の bench_level9 の基準も現在の gs。RAD ON のリングは不安定になり 100 周で全粒子が落ちるので、ベンチの RAD ON は 1 周だけ)。**四極が効く古い gs の動作が要るときは、k64 モードは合わない** (v2 は四極が効く)。確かめた条件は 2.5 GeV、RAD NOFLUC、BZ は 0〜2 T。NORAD・Emittance[]・CALC では、どのビルドでも四極が効く。
2. 領域内の BEND は、曲がりが設計軌道に入り、出口の SOL の座標変換が吸収する (5.4)。gs の出口の座標では BEND の偏向がほとんど見えない (BZ=0.5 T の領域で ANGLE=0.1 でも、位置・角度の変化は 1e-5)。これは K64 の誤りではない。
3. Emittance[] は SOL では `emit_extra` の規則 (Orbit・Matrix・BeamMatrices) を使わず `run_emit` の値に落ちる。EMT・TUN・ALP・COD は合うが **Stable は 0、HarmonicNumber は NaN、OneTurnTransferMatrix などの規則は出ない**。
   理由は `emit_extra`・`calc6d` が Python 版の `_tquade` を使い、軌道のある QUAD で gs と 1e-5 (ε_y 1e-4) ずれるため (SOL と無関係の既存の差。`emit6d.tturne` は gs と 1e-12)。
4. 行列が数値微分なので、解析行列の gs と 1e-10 程度の差が残る。
5. RADCOD の閉軌道探索中は K64 の `tsolque` が内部の分割の間でパラメータを固定するが、`solemit` は各スライスの δ で計算し直す (差は 1 スライスあたり 1e-9 程度で 2 次。未確認)。
6. 逆向きに置いた QUAD・MULT の FRINGE (FRMD) の 1↔2、BEND・MULT の FB1↔FB2 は、parser が入れ替える (K64 の `tpara`。gs と 1e-16: `test_reversed_elements.py`)。
7. SOL の DX DY DZ CHI1..3 と F1 は、numba の経路 (追跡・Twiss・Emittance[]) でも、Python の経路 (スピン追跡 POL + RAD) でも、両モードで対応。
8. 領域内の QUAD の `CHI1`・`CHI2` は未実装 (書いても結果が変わらない)。領域内の BEND の `K1`・`DX`・`DY` は NotImplementedError。
9. 領域内の BEND・CAVI・MULT (ANGLE=0) は k64 でも翻訳済み (5.4)。**`tsgeo` の領域幾何は DRIFT・QUAD・SOL・MULT・BEND・CAVI について両モードで対応** (`sgeo.py`)。**CALC6D・Touschek (INTRA) は両モードとも対応** (4.4。ソースと、`example/07_spin_solenoid_special/elem_SOL_calc6d_intra.sad` を両モードで実行して確認した)。fit の幾何の解析微分 `tdgeo` の領域内の変数は、k64 モードでは K64 の `tdgeo` と同じ領域の外の式 (`match6d.tdgeo_term`) で、領域内の軌道の変化は入らない。v2 モードは領域内の変数に中心差分を使う (5.3.3)。
10. 上の一致の数値は、GEO=1 を付けた SOL (GEO 無しは S 座標が途切れる K64 の癖があり、pysad は再現しない。5.2)、エネルギー 1.7〜3 GeV (追跡は 2.5 GeV)、BZ は 0.3〜5 T の範囲だけで取った。これ以外 (低エネルギー、BZ が極端に大きい場合) は未確認。

11. GEO のある SOL でも、Emittance[] の周長は GEO の有無で変わらない (pysad は S 座標を途切れさせない。gs は GEO なしだと Emittance[] の αp が 100 倍以上になる)。参照の gs は GEO=1 で作った。K64 が SOL の長さを周長に入れない影響は、偏極時間で確認した。Twiss (CALC) だけの量 (チューンなど) への影響は未確認。
12. `solmap` の行列は数値微分なので、領域内の要素の Twiss の座標は領域内の正準運動量での値 (`tsole1` と同じ)。

## 8. 開発者向け: 実装の構成

- 追跡: `track6.py` の `_tsol_region` (Python)、`track6n_ext.py` の `compile_sol_region` と `K_SOL_FRIN`・`K_SOL_DRIFT`・`K_SOL_QUAD` (numba)。K64 の `tsol.f` の直訳。
- Twiss: [`pysad/solmap.py`](../pysad/solmap.py) (K64 の `tsole.f` の `tsole1`・`qsol`)。領域内の要素の写像は、追跡の numba カーネル (`K_SOL_FRIN` `K_SOL_DRIFT` `K_SOL_QUAD`) を 1 粒子に使い、COD での数値微分 (中心差分、1e-7) を行列にする。`tsolque` の解析行列は写していない。`CALC` のたびに `solmap.annotate` が領域内の要素に `_solmap` を付け、`_el_cod_step` と `transfer_matrix` (オフモーメンタム・線形の経路) が使う。
- Emittance[]・EMIT: [`pysad/solemit.py`](../pysad/solemit.py) (K64 の `tsole1` の放射の経路)。領域内の各要素を K64 の順に、写像は上と同じ追跡カーネルの数値微分、放射は bz 付きの `emit6d._State.tradke(al, 0, bzh)` で入れる。
- 幾何: [`pysad/sgeo.py`](../pysad/sgeo.py) (フリンジは `tsfrin1`、四極は `k_sol_quad` を 1 粒子に使う)。軌道が軸上のときは直進と同じ経路。

要素ごとの K64 と solemit の対応:


| 要素 | K64 | solemit |
| --- | --- | --- |
| DRIFT (bz≠0) | `tsetr0(bzs/2)` → `tdrife0` (`tsoldz`) → `tradke(al, 0, bzs/2)` | `tdrift_solenoid1` の数値微分 → `tradke` |
| QUAD | `tsolrote` → `tsetr0` → `tqfrie` → `tsetr0` → `tsolque` を `itgetqraddiv` 回 → `tqfrie` → `tsolrote` | 同じ順。`tsolque` は内部分割 (EPS×0.1) ごとに [半/全ドリフト + 本体] → `tradke` (最後以外)、最後に半ドリフト → `tradke` |
| SOL の端・領域内の SOL | `tsfrie` (F1=0 なので放射なし) | `tsfrin1` の数値微分 |

- `tradke` の bz 付き: 正準運動量 → 力学的運動量 (`px+bzh·y`、`py−bzh·x`)、前回の基準点の `bzhr0` (`_State.bzhr0`)、`tr2` と `tr1` の補正、
  `dbeam` の `b=bzh/2` の項 (`perfkern.tradke_db` の `bzh`, `bzhr0` 引数。bz=0 のときは従来と同じ)。
- K64 の `dbeam(8)` は `beam(2)-beam(10)+b*beam(4)` と書かれている (`B12 - B44 + b B13`)。力学的運動量の共分散なら `B34` のはずで、誤記に見えるが、gs と合わせるためそのまま写した (bzh=0 では効かない。`beam(9)` に直しても試験の ε は全桁同じで、どちらが正しいかは試験では決まらない。docs/30 B39)。
- 領域内の軌道が 0 でも K64 は `itgetqraddiv` の下限 (pmin) で刻み数が増える。写しているので同じ刻み数になる。

- 試験: [`test_sol_optics.py`](../pysad/tests/script_tests/test_sol_optics.py)、[`test_sol_emit.py`](../pysad/tests/script_tests/test_sol_emit.py)、[`test_sol_geo.py`](../pysad/tests/script_tests/test_sol_geo.py)、[`test_track6n_ext.py`](../pysad/tests/script_tests/test_track6n_ext.py)。

## 9. 関連文書

- [`docs/10_tracking.md`](10_tracking.md): `tsol` の追跡の式と実装の対応。
- [`docs/16_spin_pol.md`](16_spin_pol.md): POL のスピンと SOL。
- [`docs/13_wake.md`](13_wake.md): 領域内の空洞の wake。
- [`docs/30_sad_bug_report.md`](30_sad_bug_report.md): B39 (`dbeam(8)`)、B35、B69、B80 ほか。
- [`docs/history/work_unimpl.md`](history/work_unimpl.md): 未解決の差の記録。
