# 29. SAD の癖・仕様・ビルド依存の挙動 (pysad での扱い)

> 対象: K64 版 SAD (github KatsOide/SAD、WSL Ubuntu で `bin/gs` 実行)。ソースは `<SAD>\src` と `Packages/`。
> 行番号は 2026-10〜11 の照合時点。K64 自体の誤り (バグ) は `30_sad_bug_report.md` (B01〜B162 と、それ以降の番号) に集約し、ここは「結果の値に効く仕様・癖」を番号 (A/B/C/D) で並べる。対応する B 番号は各行の根拠欄に付ける。「ベンチ」は `pysad/tests/regression_tests/bench/` の `bench_level*.sad/.result` と `*_pysad.py/.result` (docs/27)。
> pysad は「再導出せず直訳」が方針なので、下記の癖は (バグに見えるものも) そのまま再現している (**k64 モード**。既定の v2 モードは、K64 のバグと分かったものの一部を修正している。修正したものには各行に「**v2 で修正**」と B 番号を付けた。一覧は docs/28)。

## A. 数値計算の癖 (結果の値に効くもの)

| # | 現象 | 根拠 (ソース / ベンチ) | pysad での扱い |
|---|---|---|---|
| A1 | **tsolqur (RAD ON, bz≠0) は最後の粒子の bzp を全粒子に使う。** 放射あり・ソレノイド内の四極は最後の半ステップで `tz%tz0%bzp` (最後に tzsetparams を呼んだ粒子の値) を全粒子に使うため、結果が粒子の並び順に依存する (差 ∝ δ_i − δ_last)。放射なしの tsolqu は粒子ループ内で完結するので起きない | tsolqu.f tsolqur (tzsetparams :268、bzp :273-)。Level 9 で同じ座標の粒子セットを変えると SAD 自身が 1.15e-6 変わるのを確認 | track6 を要素外側・粒子内側 (`_tturn1(parts,…)`) に組み直し、`_tsolqu_bz_final` に最後の粒子の bzp を渡して再現。SAD との比較は同じ粒子セットで行う。**v2 で修正** (B08): 粒子ごとの BZ/(1+δ) (k64 モードは上のとおり再現) |
| A2 | **tsolqum (放射なし MULT) の z の dv 項が tsolqu と違う。** tsolqu は `−0.25·(… + ap·aln0 + …) − dv·aln0`、tsolqum は `−0.25·(… + (ap − dv)·aln0 + …)` で dv に 0.25 が掛かる。δ=1e-3 で 1 周 5e-10 の z のずれ | tsolqu.f:86-88 vs :250。Level 11 (観測 6.7e-10) | `_tsolqu(qum=True)` で SAD のまま。**v2 で修正** (B14): tsolqu と同じ −dv·aln0 (k64 モードは SAD のまま) |
| A3 | **Cavity PHI の既定値は 0** (π/2 ではない)。同期位相は trf0 として自動で決まる (RADCOD OFF: `trf0=asin(U0/Vc)/w`) | initb1.f ky_PHI_CAVI=4、tturne.f:47-57、tcod.f。Level 4・12 | `elements.Cavity.PHI=0.0`。trf0 は emit6d で決める |
| A4 | **4 次元 CALC では空洞は RFSW に依らずドリフト。** qcav が `rfsw = rfsw .and. trpt` としてから tcave を呼ぶので、リング (CELL) の CALC では RFSW ON でも空洞は長さ L のドリフト。追跡 (tturn) では CAVI は RFSW に関係なく tcav が呼ばれ、RFSW OFF は周回末に z=0 にするだけ (TCAV だけがドリフト) | qcav.f:19-20、tturn.f:142-145, 443-486 (bench_level14a_dbg) | `lattice.RFSW` 既定 False、CALC の空洞はドリフト。追跡 (track6) は tcav |
| A5 | **tbendi (K1≠0 BEND) の rhoe は入口で 1 回だけ決め、放射で δ が変わっても更新しない** (module bendib の変数) | tbendi.f / tbend.f tbendiinit。Level 7 (track6n 転記時に発覚) | 同じく入口で固定 (k64 モード)。**v2 で修正** (B76): スライスごとの放射のあとに rhoe = rhob·(1+δ) を更新し、減衰の和 Jx+Jy+Je = 4 |
| A6 | **薄い多極 (tthine) の中のドリフトにも dv 項** (`z −= L·dv(δ)`, tdrife0 dvon=.true.)。抜けていると TransferMatrices の (5,6) が6 極 1 台ごとに 1.3e-9 ずれ、νs/α_c が 3e-6 ずれる | tthine.f、bench_level16b/16e | lattice の `_tthine_cod` に dv 項を追加 |
| A7 | **E1/E2 は常に ANGLE に対する比** (`psi1=E1*ANGLE+AE1`)。E1=0.5 で ANGLE/2、E1=1 で ANGLE。逆向き要素では E1↔E2 を入れ替える | tffs.f:1261-1262、tbende.f:448、INTGRL.f:91 | lattice/emit6d/track6 の Bend.E1 は rad (= E1×ANGLE+AE1)。`parser.py` の `_build_element0` が SAD と同じ `E1 = E1*angle + AE1`, `E2 = E2*angle + AE2` に変換する。逆向き通過は、同じ関数の中で E1↔E2 を入れ替える |
| A8 | **K1/K2/K3 は積分値** (QUAD K1 = K1·L [1/m]、SEXT K2 も積分値)。L=0 なら薄レンズ強度 | tffs.f:1316、tquad.f:22-24、tbend.f:566-573 | parser が長さで割って per-length に保存。**TYPE/LINE[] で戻すときは割り算の丸めを避けるため `el._raw` の元の値を返す** (ffscmd.py:357-359) |
| A9 | **BEND の K0 は ANGLE に加算される双極成分** (phib=ANGLE+K0、rho0=L/ANGLE)。ANGLE=0 の BEND は K1=0 なら tsteer、K0=0 なら tquad、他は tmulti に分岐。INTGRL (RADINT) は K0 を見ない | tbend.f:565-611、tbende.f:390-423 | lattice/emit6d に phib/drhob、track6 に tsteer (L=0 は薄いキック) |
| A10 | **CELL の分散は一周行列の δ 列から** (`EX=0.5(a13+a12·a23−a22·a13)/dcosμ`)、x_cod/δ の差分ではない。結合時は s 行列で対角化したモード分散 (EX は PEX と違う) | qcell.f:267-279、tgfun.f:239 | lattice.twiss() を qcell1 の結合版に直訳 (EY が 8e-10 で一致) |
| A11 | **6D 行列の z 行はシンプレクティック条件で組む** (`trans1(5,j) = −t1j t26 + t2j t16 − t3j t46 + t4j t36`)。数値微分のままだと一周行列が 6.6e-5 非シンプレクティックになり、軌道がずれたときの εy が 2% 狂う | tqfrie.f、tbende.f、tsolque.f。Level 3C | emit6d `_State.piece` で同式 |
| A12 | **Emittance[] の閉軌道は z を閉じる δ を選ぶ** (6D tcod)。RF なしでも誤差で周長が変わると δ≠0 (3C: δ=−4.85e-8) | tcod.f | emit6d に close_z (割線法、tcod の直訳ではない) |
| A13 | **qcod は収束後に行列を評価し直さない** (最後に 1 周させた出発点の行列)。収束判定 `conv=min(1e-10, 1e-18(1+(δ/1e-3)²+nlat))` が緩く、off-momentum の βx は初期値の取り方だけで相対 1e-6 動く。初期値は前回の安定な CALC の閉軌道 (先頭 MARK に保存) | qtwiss.f:810-970、tffscalc.f:93,118-120。Level 2 | `_qcod_periodic` 直訳、`Lattice._cod_prev` (twmov 相当)。SAD と同じ順序で twiss() を呼ぶと一致 |
| A14 | **不安定時も 1/cosμ に置き換えて続行** (INTRES/HALFRES が立っているときだけ不安定扱い) | qcell.f:209-248 | `lattice._qmdiag` / `_qcell_periodic_sad` が qcell.f の直訳 (history/work_unstable.md) |
| A15 | **四極のハードエッジフリンジ tqfrie は FRINGE=0 でも既定で入る** (切るのは DISFRIN=1) | tquade.f、Level 2/5 | `_tqfrie_cod`、DISFRIN 対応 |
| A16 | **追跡は CALC/emit と別ルーチン**: tsolqu は eps=0.2 分割 (tsolque は 0.1)、tthin は α/β/γ の 4 次積分 + ttfrin 6 極フリンジ (tthine は L/6-2L/3-L/6)、tbendcore は閉じた式、tradkn は `dg=−de/(1+2de)` (tradke と別式)。MULT は追跡 tmulti にフリンジ ttfrin が入り、emit tmulte には入らない | tquad.f、tsolqu.f、tbend.f、photons.f、tmulti.f/tmulte.f。Level 6/8 | track6/track6n は追跡側、lattice/emit6d は CALC 側をそれぞれ直訳 |
| A17 | **BEND のロール誤差 DROTATE は中点まわり** (LGEO=L/2, ANGLGEO=ANGLE/2)。回転の向きは `x' = cosθ·x − sinθ·y` (tsolrote/tchge)。DTHETA は四極では ROTATE、BEND では DROTATE に入る | tfgeo.f:212-213、tsol.f、tchge.f、terror.f。Level 3C/7 | `_tbrote_cod`、`_tchge_cod`/`_bend_element_cod_matrix`、回転の符号を統一 |
| A18 | **四極ロールの feed-down は座標変換で入る** (tsolrote でずらす→回す→tsolque; tsolque の dx0=ak0x/ak は四極では 0) | tquade.f:30-80 | `_quad_offset_map` 内で (ずらす→回す) |
| A19 | **数値微分の刻み**: pysad 側の注意だが、eps=1e-6 は K1=0 BEND の式の分岐境界に当たり (1,6) 成分に 5.6e-7 の相対誤差 | bench_level16b | `_num_jacobian` eps=1e-7 |
| A20 | **RADCOD ON の tcod は z を一周ごとに trf0 へ移しながら反復し、収束判定が緩い** (`r=Σ(dcod1/codw)²<1e-4`、z は 1e-7 まで)。z と trf0 (Equilibrium dz) の最終値は反復の履歴で決まり、cod の出口と入口も 1e-9 (dp) ずれる (物理量は z+trf0 の和と、その cod での一周行列だけ) | tcod.f、bench_item6_emit.sad | `emit6d._tcod_radcod` が直訳。dz は SAD と 12 桁一致 |
| A21 | **RFSW OFF でも Vc・h・Bucket height・εz・σz・dz が 0 にならない**: tturneg/tecalc が空洞の積算量 (vc0, dvcacc …) から作り、`ωz=√\|αp 2π heff Vc/pgev cos φrf\|ω0/2π`、trf0 は tturne の update (T(5,6) の符号と U0・Vc) | temit.f tecalc、tturne.f、bench_item6_tiny.sad | `emit6d.tecalc` / `emittance6d` / `closed_orbit6d(norf_trf0)` |
| A22 | **emit の結果は軌道の連続関数ではない**: 量子励起・放射の分割数 (tquade の `nq`, tbende の `ndiv` の `int()`) が cod の x に依存するので、軌道が 1e-14 動くだけで εx 等が 2e-8、σxx が 1e-5 動く。SAD と 1e-11 で一致させるには数値微分の雑音 (刻み 1e-7 で BEND 本体に 1e-8〜1e-7) を無くす必要があった | bench_item6_emit.sad | 解析ヤコビアン (`emit6d._jac_*`) |
| A23 | **EMIT の表示は `autofg(x,'10.7')(1:10)` で最後の桁が切り捨て**: dz=20.61866962 → `20.618669`、f0=497069.3289 → `497069.32`。f0 は `c·β/C` | temit.f temitprint | `fmt_real(x,'10.7')` |
| A24 | **DISP は反転配置 (`-`) の要素名に `-` を付ける** (名前欄は `' -'//name`、`max(10,lname+2)` 桁)。`LINE["NAME"]`・`Twiss` の返値には付かない | tfdisp.f:438-448 | `ffscmd.disp_cmd` |
| A25 | **tchge の入口で th≠0 かつ回した座標系のずれ≠0 (または dz, dtheta≠0) のとき、tbrote/tbgrote/tdrife1 が回転行列 `trans1` を「上書き」する**: COD は回るが一周行列に回転が入らない。 詳細は表の下の「A25 の詳細」 | tchge.f (tchge の `transa=>trans1` → tbrote、tbgrote の trans 代入)、bench_level25f / 25g | `lattice._tchge_jac` (入口の癖)、`_thin_cod_matrix`、emit6d `_tbende`/`_tthine_gen`。 |
| A26 | **BEND の theta の渡し方は経路ごとに違う**: CALC/emit の tsteee・tquade は theta だけ (DROTATE は渡らない)、追跡の tsteer・tquad は theta+dtheta、tmulte/tmulti は theta+dtheta (+akang)、ANGLE≠0 は theta (DROTATE は tbrote で BEND 中点まわり)。tsteee/tthine は K0=0 (ak=0) だと tchge を呼ばない (ずれ・回転とも無効) | tbende.f、tbend.f:565-、tsteee.f、tthine.f | `lattice._bend_chg_args` |
| A27 | **ANGLE=0 かつ K1≠0 かつ K0≠0 の BEND を定義すると SAD K64 (WSL) は FFS 初期化で SIGSEGV (exit 139)** (ROTATE の有無・L に依らない。K1 のみ、K0 のみは動く)。参照値が取れない | bench 25e の初版で確認 | 照合不可。pysad は両モードで、追跡・CALC・Emittance[] とも同じ K0・K1・L の MULT として扱う (`lattice._bend_as_mult`。B290・B02、docs/28 §1) |
| A28 | **QUAD の L=0 は tthine(nord=4, ak=K1 の積分値, dx, dy, theta)**: K1<0 の −90° 回転 (akang) は入らず、フリンジなし、放射なし。例: SQ (`L=0 K1 ROTATE=45 deg`) | tquade.f:25-29、tquad.f:25-30、bench 25h | CALC/emit/追跡とも実装 |
| A29 | **DTHETA は DROT のある型 (BEND, MULT) では DROT、なければ ROT に入る** (設計値 + 誤差)。LINE["ROTATE",BEND] は ROT (設計ロール) で DROT とは別 | terror.f:268-285 | `ffscmd._apply_error`, `_AttrMap` |
| A30 | **EMIT 報告 (temitprint) の Extended Twiss は EPX の欄に EY の値を出す** (format 9001 への引数の並びの誤り: `vout9(mfitey)` が 2 回)。`ZX/ZPX/ZY/ZPY/AZ/BZ/PSIZ` はそのまま。`Emittance[]` の ExtendedTwissParameters は正しい (EPX は EPX) | temit.f:1015-1017 (引数), 1021 (format), bench_level26a | `ffscmd._print_emit_exttwiss` が同じ誤りを再現 (報告の行を SAD と一致させるため) |
| A31 | **RFSW OFF の報告でも RF の量 (Vc, h, fs, バケット高さ) は 0 にならない** (空洞の積算量から作る)。`Imag.tune` は log\|λ\|/2π (0 同然の雑音で `-0.0000000` と `0.0000000` が混じる)。z 方向 (RFSW OFF の Jordan ブロック) の `Real tune` の 0 の符号 (`-0.0000000`) は teigenc の丸めで決まり、pysad は再現できない (値は 0) | bench_level26a | 差は符号だけ |
| A32 | **RFSW OFF でも RADCOD ON なら tcod の rfsw=.false. の枝 (im=5) が放射込みの閉軌道を求める**: x,px,y,py を閉じ、z のずれは trf0 (Equilibrium dz) に移る。出口の δ は −U0/P0 (RF がないので閉じない)。U0 (実ラティスで 2.96054e5 vs 2.96075e5 eV)、α_c、チューンが RADCOD OFF と 1e-5 違う | tcod.f, bench_level26a R3 | `emit6d.closed_orbit6d` の新しい枝 (`_tcod_radcod(rfsw=False)`)、`emittance6d` の最後の一周も radcod=True。空洞があって RFSW OFF のとき、pysad は z の戻りを δ で閉じない (K64 の tcod は x・px・y・py だけを閉じ、δ も z も動かさない。z は trf0 に移る。両モード)。空洞のないリングは δ で閉じる (回帰 3c・3d・26b)。tradke と tradkn の反作用の角度の符号が逆なのは K64 の誤り (B111) |
| A33 | **FSHIFT (Orbit dilation)**: RFSW ON のとき `dvfs=FSHIFT` が全要素の `dv` に足される (tsetdvfs)。報告の `Orbit dilation dl = -dleng·1e3 mm`、`dleng = FSHIFT·周長` (tfgeo.f:134)。FSHIFT=1e-6 (周長 603.12 m で dl=−0.60312 mm) で閉軌道の δ が −4.3e-3、U0 が 0.2943 MV に変わる | bench_level26c | `_Phys.dvfs` (emittance6d/emit_extra/calc6d の `fshift=`)。追跡 (track6/track6n) も `dvfs` を持つ (回帰 29E で gs と 1.9e-11。docs/10 §2.1) |
| A34 | **RADINT (INTGRL.f) の癖**: ①tbendebody の bendib の rhob/rho0 を INTGRL は設定しないので、直前に tbend 系が設定した値 = **最後に処理した曲がりのある BEND の L/ANGLE が全 BEND に使われる** (ある実ラティスでは 20.757 m の BEND。ほかの値だと I9 が 1e-3 ずれるので一致で裏づけ)。 詳細は表の下の「A34 の詳細」 | bench_level29a, 29a2 | [`pysad/radint.py`](../pysad/radint.py) (stale_rho は最後の BEND の L/ANGLE)。 |
| A35 | **FFS 内の `ON`/`OFF` の語は無効**: `Out[1]:= USE` を出すだけで、後ろの語は普通に次の文として読まれる。`ON INTRA;` ≡ `INTRA;` (立てる)、`OFF INTRA;` も INTRA を**立てる**、`ON NORAD NOFLUC;` は RAD, FLUC を切る (`ON;` も `Out[1]:= USE`)。MAIN 部の ON/OFF は有効 | bench_level29d | `ffscmd._exec_word`。history/work_small_items.md D |
| A36 | **`CALC6D;` / `CALC4D;` は単にフラグを変えるだけで再計算しない** (Twiss[] は直前の CALC のまま)。**4D の CALC は縦方向の列 (AZ BZ NZ ZX ZPX ZY ZPY) を作り直さず**、直前の 6D の CALC の**先頭行**の値を全行に残す (tffscalc.f:87-90 は 4D では 15 列だけ入れ直し、qtwiss1 が縦の列を直前の行から写す) | bench_level29c | `FFS._z_stale`。history/work_small_items.md C。**v2 で修正** (B11): 4D の CALC は縦方向の列を既定値 (AZ=0、BZ=1、他 0) に戻す (k64 モードは上のとおり) |
| A37 | **DISP の位置・範囲** (tfdisp.f/ielm.f): 位置を省くと前回の範囲 (id1, id2。USE で 1..nlat に戻る)。`loc1==loc2` はその要素から `$$$` まで (2 行)、`loc2<loc1` は周回。数式の位置は `int(v+0.499)`。`NAME` は代表、`NAME.n` は複数あるときの n 番目 (1 台だけの `RFC.1` は未定義エラー)。`*` を含む語は数式でなくパターン (`disp 2*47 100` は何も出ない) | bench_level29b | `ffscmd.disp_cmd`。history/work_small_items.md B |
| A38 | **ANGLE=0 で K1≠0 (K0=0) の BEND の追跡は K1 の符号を失う** (tbend.f:573 の tquad 呼び出しが theta2=theta+dtheta を渡し、akang (K1<0 の π/2) を含めない。tquad は ak=sign(ak0,al) で符号を theta2 に任せる) → K1<0 の BEND は \|K1\| の集束四極として追跡される。CALC (tquade) は正しく K1<0。SAD で QUAD K1=+0.5 と BEND ANGLE=0 K1=−0.5 の TrackParticles が全桁同じ、QUAD K1=−0.5 とは違う | SAD 実行で確認 | track6 `_bend_k1_proxy` が \|K1\| で tquad を呼ぶ (再現)。history/work_trpt_acc.md 10 節 |
| A39 | **EMIT コマンドは GAUSS フラグを ON にする** (`UNIFORM; emit; ?GAUSS` → 1)。`Emittance[]` は変えない。以後の BeamMatrix[] の dp² は GAUSS の値 (UNIFORM なら dp²/3) | SAD 実行で確認 | `ffscmd` の EMIT が `flags['GAUSS']=True`。history/work_trpt_acc.md 11 節 |
| A40 | **INTRA ON の EMIT 報告は 2 段** (temit.f): 1 周目の temitprint が零電流の報告、収束後に Touschek の表 (運動量アクセプタンスごとの寿命と、Nx/Nz・Ny/Nz ごとの寿命/100s の表: 9104/9105/9131) を出し、最後に `Parameters with intrabeam scattering:` + `Particles/bunch/1e10 = … Minimum coupling = … %` + IBS 込みの EMITXC/EMITYC/EMITZC・SIGE・SIGZ の 9102 ブロック。Emittance[] は表を出さない。EMITX などのグローバルは IBS 込みの値 | temit.f (gs の出力) | `ffscmd.run_emit` → `print_emit(e0)` → `_print_touschek` → `_print_emit_intra` |
| A41 | **PBUNCH の既定値は 1e10** (initb1.f RsetGL)。INTRA の EMIT で PBUNCH を設定しないスクリプトも Touschek の表が出る (NBUNCH=1, MINCOUP=1e-2, GCUT=1e300, LOSSAMPL=1, LOSSDZ=100, DAPWIDTH=7 も同じ表) | initb1.f RsetGL (gs の出力) | `ffscmd` のグローバル既定値 |
| A42 | **K64 は SOL (BOUND≠0) の長さを周長に入れない** (周回周波数 ω0・MomentumCompaction・空洞の位相・偏極時間に効く)。PLANAR + SOL で周長 45.6 のときと偏極時間が 15 桁一致して確認。さらに SOL に GEO=1 がないと S 座標が途切れ、周長がさらに狂う (偏極時間が約半分、MomentumCompaction が 100 倍。pysad は GEO を見ないので再現しない) | work_unimpl.md (POL の SOL)、docs/17。K64 の GEO なし SOL は docs/30 の対象外 (未登録) | `emit6d._emit_circ` (Emittance[]・emit_extra)、追跡の `circ` (`ffscmd.fn_track`) も同じ。GEO のない SOL の S 座標の途切れは再現しない |
| A43 | **MOMENTUM の初期値は 30 GeV** (`RsetGL('MOMENTUM',30.d9)`)。スクリプトが MOMENTUM を設定せずに追跡・Emittance[] を呼ぶとこの値で計算される | initb1.f:1698 | `ffscmd` のグローバル既定 30e9。**v2 で追加** (B67): MOMENTUM を MAIN でも FFS でも設定しないまま運動量を使う計算に入ると 1 度だけ警告 (値は変えない) |
| A44 | **RADLIGHT: TrackParticles は RAD・TRPT を ON にし、戻りを `{結果, 軌道{t,x,y,z}}` にする。** 軌道に記録されるのは各区間 (tturn) の始めと、L≠0 の BEND 以外 (型 < CAVI) の要素の後だけで、**BEND と曲げのある MULT の中は記録しない**。tlinit は geo0 の軸 1・2 を設定せず (初期値 0)、横方向の座標 (x, y) は軌道に入らない (進行方向に沿った点だけ)。位置は straight (dphi=0) の積み上げで BEND で向きが変わらない。このため RadiationField が意味のある場を出すには、B を ANGLE=0 の STEER にする流れが要る | tlinit.f (tlinit / tlstore / tlresult)。gs と差 0 ([`test_radlight.py`](../pysad/tests/script_tests/test_radlight.py)) | `ffscmd._RadLight` が同じ記録の仕方 (k64 モード)。**v2 で修正** (B65): 軌道に横の座標が入り、BEND は円弧で進めて中も記録する (docs/18 §5.2) |
| A45 | **tmulke (CALC / Emittance[] の MULT) と tbende / tbendebody の `bsir0` (POL の縦オフセットによるスピンの bsi の更新)**: tmulke は m=0 の枝 (L=0 の薄いキック) で bsir0 を更新しない。tbendebody・tbendebody0 では `bsi2` の項が enarad が偽の最後のスライスにしか付かず結果として捨てられる (B58)。POL の MULT (K1・K2・K3 とずれ) のリングは gs と 1e-11 で一致するが、この更新は試験の例では効かない (未確認の領域) | tmulke、tbende.f:215・313、535-537 (B58)。work_unimpl.md (POL の MULT) | `lattice.py` の `kick_cx`、`emit6d._tmulte` が bsir0 を更新。B58 の `bsi2` は捨てる (K64 のまま)。**v2 で修正** (B58・B64): 入口の縦磁場の積分を足し出口で引く (BEND は y/ρ + k x y、MULT は ψ = Im Σ k_n z^(n+1)/(n+1)!)。スピン軌道結合にも入れる (docs/16 §5.3) |
| A46 | **POL のスピン追跡は RAD ON のときだけスピンが動く** (スピンの歳差が `photons.f` の tradk の中の `sprot` で計算されるため。RAD OFF では POL でもスピンは変わらない)。 詳細は表の下の「A46 の詳細」 | photons.f sprot、tftrack.f の ktfresetparticles。gs と 4e-12 以下 ([`test_spin_track.py`](../pysad/tests/script_tests/test_spin_track.py)) | `track6.py` の `sprot`・`bsi`、`fn_track` が POL かつ RAD ON で純 Python の追跡に切り替える (k64 モードは損失の処理なし)。 |
| A47 | **`Polarization` / `Polarizations` (平衡偏極度) は K64 では NaN** (spdepol の `exp(cb²)·cerfc(cb)` が \|cb\|>18 で 0·∞ になる)。PolarizationTime・SpinTune・PolarizationVector は有限で gs と一致する | photons.f:spintrm。docs/30 B55 | K64 の式のまま (NaN も写す)。**v2 で修正** (B55): 有限値 (平面リングで 92.376%。スピン軌道結合の脱偏極率から。シンクロトロン側帯の項を含む。docs/16 §5.3)。**誤りの位置** (B125): 桁あふれを直しても K64 の率は emittance/減衰率に比例し、独立な率の約 1000 倍 (4.2 GeV・12 MV の 12 セル FODO)。2 次の零位相の項の二重数え + `spintrm` のガウスの項の 2π が余分。逆向きの BEND (挿入光源の極) では緩和率が符号つきで相殺する (B116。v2 は Σ r (b·n)²) |
| A48 | **旧 WAKE コマンドは tfwake.f を呼ばない**: tffsa.f:972 が `WAKECOMMAND[]` (init.n の AutoLoad。`Packages/WAKECOMMAND.n` は配布に無い) を評価し、gs は fileopen のエラーを出して行の残りを捨てる。tfwake.f の移植は不要 | tffsa.f:972、work_unimpl.md | 同じ経路 (エラー文の表示だけ未再現)。WAKE は `WakeFunction[...]` + LWAKE/TWAKE (docs/13)。**v2 で実装** (B66): `WAKE L|T 要素 … ENDWAKE` を WakeFunction の表として登録する (k64 モードは上のとおり)。wake の重み (B84) も v2 で直した |
| A49 | **クラスのメンバーでない名前の `obj@name[...]` は式のまま残る** (メッセージなし)。MessageName の関数形 `MessageName[f,"usage"]` は gs が f を無視して `Undefined MessageName General::"usage"` を出す (`f::usage` の形は一致)。pysad は関数形でも `f::usage` と同じ表を引くので差があり、見送り | gs の出力、work_unimpl.md | `sadclass.py` (メンバーでなければ None で式のまま)。**v2 で修正** (B70): `MessageName[f,"usage"]` の関数形は f の本文を返す (k64 モードの pysad も f を見る) |
| A50 | **`Skip`・`Read` の型 (Character・Real・Word の読み方)**: 数でない語を Real で読むと式の値になる。gs に合わせた | gs の出力。[`test_evalfixes.py`](../pysad/tests/script_tests/test_evalfixes.py) | `sadscript.py` |
| A51 | **tdgeo (fit の GX..)**: K64 は DRIFT の L と BEND の ANGLE・L だけを解析微分し、四極などの DX・DY 等は `qdtrans`・`tftmatu`。BEND の L は出射の向き `geo(:,3,k+1)` で近似する式のまま (有限差分とは O(ANGLE²) 違う) | tdgeo.f (147 行)、[`test_tdgeo.py`](../pysad/tests/script_tests/test_tdgeo.py) | `match6d.tdgeo_term` が DRIFT の L・BEND の ANGLE・L だけ解析微分。他と、Twiss の条件が同じ行にある列は中心差分のまま (収束位置が gs と 5.5e-7 ずれる例あり) |
| A52 | **セッション最初の TrackParticles では、最初の `tapert` が最初から LOSSAMPL の外の粒子を落とさない**: K64 の tapert は落とす印に `kptbl(i,4)=l_track` を書く。 詳細は表の下の「A52 の詳細」 | tapert.f:184、gs の 1・2 回目の呼び出しと直した SAD (15 値) で確認 | `TrackRun.l_track0`・`k_apert` の lcur==0 で再現。 |
| A53 | **gs は開けない `OpenRead` で入力行を打ち切る**: ファイルが開けないとメッセージを出して入力行を打ち切り、続く `Read[h,…]`・`Close[h]` は wrongtype になる (例外で止まらない) | gs の実測 | pysad も同じ振る舞い。[`test_evalfixes.py`](../pysad/tests/script_tests/test_evalfixes.py) |
| A54 | **gs の FIT は UNIPOL・RELW で結果が変わる**: UNIPOL (NOBIPOL) は変数の符号を変えない (tffsmatch.f:669)、RELW (NOABSW) は重みを変える。QF K1・QD K1 の 2 変数で NX・NY を 0.2 に fit した例で、既定・UNIPOL・RELW の 3 通りの K が全部違う。BIPOL の効果は FIT だけ (tffsmatch.f のみ) | tffsmatch.f | pysad は `ffscmd.matcher_` で match6 の bipol・absweit にフラグをつなぎ、3 通りとも gs と全桁一致 ([`test_item4.py`](../pysad/tests/script_tests/test_item4.py) に 3 件) |
| A55 | **FFS 内の `MOMENTUM = …;` は `USE` で上書きされない**: `USE` は MAIN 側の MOMENTUM が変わったときだけ取り込む。1 GeV の FFS 内設定は追跡・Emittance[] (SIGE) に効く | tffsa.f、gs の実測 (x 2.237707E-4、SIGE 3.916263E-4) | `ffscmd` が MAIN 側の値の変化だけ取り込む。[`test_ffs_gs_match.py`](../pysad/tests/script_tests/test_ffs_gs_match.py) |
| A56 | **NOEXPAND と成分ごとの値**: `USE NOEXPAND`・`CALC NOEXPAND` は成分ごとの値 (`LINE["K1","QF.2"]=…`) を残す。`TrackParticles` は成分ごとの値を揃えない (1 台だけ変えた K1・K0・DX が効く)。CALC・Emittance[]・SAVE・EXPAND は揃える | gs の実測 | pysad も同じ。[`test_ffs_gs_match.py`](../pysad/tests/script_tests/test_ffs_gs_match.py) |
| A57 | **`DUMP` の語は 20 文字で切れる** (`word1` が `character*20`)。`DDK` は K0 のキーワードのある要素 (BEND・MULT・TCAVI) だけ。合う要素がなければ全要素。`名前.番号 K1 0.9;` は式として評価され何も設定しない | tferror 系、gs の実測 | pysad も同じ。[`test_ffs_gs_match.py`](../pysad/tests/script_tests/test_ffs_gs_match.py) |
| A58 | **SADScript の `Module` は字句スコープ、`Return` は純関数・`Do`・`Scan`・`Module` などを抜けて外側の `:=` の関数まで届く**。`Check[Return[1],2]` は Return を失敗として捕まえて 2 を返す (pysad は未対応) | gs の実測 | `sadscript._module_lex` (局所名を `名前$N` に改名)。[`test_scriptgs.py`](../pysad/tests/script_tests/test_scriptgs.py) |
| A59 | **BEND (K1≠0) の K1 は、曲線座標の勾配 (1 + hx)∂b/∂x が一様な定義** (中央面の磁場が B0 + (K1/h) ln(r/ρ0))。B' が一様な定義 (elegant の CSBEND・MAD の SBEND) とは、同じ K1 でも 6 極 K2 = +hK1 の差がある。δ ≠ 0 のチューン・LMA・DA に効く。詳細は表の下の「A59 の詳細」 | `tbend.f`・`tbendi.f`・`tbende.f` (行は「A59 の詳細」) | pysad も同じ (k64・v2 とも)。v2 のオプション `compat.set_bend_k1_def('lin')` で B' 一様の定義にできる。B160 (docs/30) |
| A60 | **`tapert` (TrackParticles の損失判定) は、最初の要素・15 要素ごと・区間の終わりでしか判定しない** (L2 の提案。誤りではなく SAD の癖): \|x\|,\|y\| < LOSSAMPL (正方形)・\|z\| ≤ LOSSDZ・APERT 要素の判定が、毎要素ではなく 15 要素に 1 回なので、判定点の間で一度アパーチャの外に出て戻る粒子を見逃す。 詳細は表の下の「A60 の詳細」 | K64 の `tapert` (判定の間隔の詳細は docs/26 §2。L2 の `check_every` の測定)、pysad は `track6n.TrackRun` | pysad の `TrackParticles` は gs と同じ (15 要素ごと。k64・v2 とも)。 |

### A25 の詳細

- **現象**: **tchge の入口で th≠0 かつ回した座標系のずれ≠0 (または dz, dtheta≠0) のとき、tbrote/tbgrote/tdrife1 が回転行列 `trans1` を「上書き」する**: COD は回るが一周行列に回転が入らない。出口は tmultr5 で掛けるので回転が入る → 一周行列が R^T·M になり、結合 (R1..R4)・チューンが物理とずれる。適用先: BEND (ROTATE と DX/DY/DROTATE)、薄い多極 (SEXT/OCT/DECA と L=0 の四極)。phig≠0 では tdrife1 (BEND 中点のドリフト) が行列に入る。四極・MULT の tsolrote にはない
- **根拠**: tchge.f (tchge の `transa=>trans1` → tbrote、tbgrote の trans 代入)、bench_level25f / 25g
- **pysad での扱い**: `lattice._tchge_jac` (入口の癖)、`_thin_cod_matrix`、emit6d `_tbende`/`_tthine_gen`。この癖のある要素を含むリングの Emittance[] (δ, チューン) は SAD の tcod の収束で決まるため pysad と一致しない。**v2 で修正** (B09): 入口の回転を行列に掛ける (CALC のチューンが追跡の一周写像と一致。k64 モードは上のとおり再現)。同じ tbrote の srot の更新 (B56) も v2 は (I+rr)·srot の行列積

### A34 の詳細

- **現象**: **RADINT (INTGRL.f) の癖**: ①tbendebody の bendib の rhob/rho0 を INTGRL は設定しないので、直前に tbend 系が設定した値 = **最後に処理した曲がりのある BEND の L/ANGLE が全 BEND に使われる** (ある実ラティスでは 20.757 m の BEND。ほかの値だと I9 が 1e-3 ずれるので一致で裏づけ)。②6 極のブロックは DL を設定せず直前の BEND/QUAD の最後のスライス長を使う (I9, I10=γ·DL が6 極でも足される)。DKL2 は代入されず6 極の CKL0X/CKL1X は 0。L=0 の6 極は TCAL の後で DL=0.2 (単精度)。③`1e27`、`1.E-6`、`0.2`、`2.3026` は単精度 (ELOSS が相対 1.15e-8 小さい)。④CAVI は VOLT/HARM/FREQ を最後のもので上書き。⑤CKL1X=DKL1·DX/DR は軌道の向きだけ。⑥MASS の既定は elmass=0.51099895e6 (0.51099906e6 ではない)
- **根拠**: bench_level29a, 29a2
- **pysad での扱い**: [`pysad/radint.py`](../pysad/radint.py) (stale_rho は最後の BEND の L/ANGLE)。history/work_small_items.md A。**v2 で修正** (B06・B07・B12・B13・B72〜B74): その BEND 自身の L/ANGLE、6 極は自分の L と K2 (L=0 は寄与なし)、倍精度、CAVI の VOLT は総和、量子寿命は τ/3600、LINEAR CHROMATICITY は dν/dδ、MULT・SOL が入らないときは表示。k64 モードは上の ①〜⑥ のとおり再現 (docs/09)

### A46 の詳細

- **現象**: **POL のスピン追跡は RAD ON のときだけスピンが動く** (スピンの歳差が `photons.f` の tradk の中の `sprot` で計算されるため。RAD OFF では POL でもスピンは変わらない)。TrackParticles の入力は 9〜11 列 {x,px,y,py,z,dp, 角度, sy/\|s\|, flag}、戻りの 7・8 列は atan(sz, sx) と sy/\|s\| (tftrack.f)。損失 (flag) の処理は高速追跡にしかなく、POL のスピン追跡では粒子が落ちない (pysad の制限)
- **根拠**: photons.f sprot、tftrack.f の ktfresetparticles。gs と 4e-12 以下 ([`test_spin_track.py`](../pysad/tests/script_tests/test_spin_track.py))
- **pysad での扱い**: `track6.py` の `sprot`・`bsi`、`fn_track` が POL かつ RAD ON で純 Python の追跡に切り替える (k64 モードは損失の処理なし)。**v2 は変更**: 損失の処理を持つ (LOSSAMPL・LOSSMAP は両モードで gs と一致)。歳差の角を厳密な θ に (B83)、SOL 領域内・UND の縦磁場 (B81・B82) を修正してある (docs/16 §5.3)

### A52 の詳細

- **現象**: **セッション最初の TrackParticles では、最初の `tapert` が最初から LOSSAMPL の外の粒子を落とさない**: K64 の tapert は落とす印に `kptbl(i,4)=l_track` を書く。`l_track` は tmacro のセッション変数で、セッション最初の TrackParticles では 0 (CALC をしても変わらない)。最初の tapert (tturn の最初の要素) では印が 0 = 「生きている」になり、座標は 3·LOSSAMPL に頭打ちされて追跡を続け、後の tapert で落ちる。2 回目の TrackParticles からは l_track≠0 で最初の要素で落ちる (B33 の元の SIGSEGV はこの l_track=0 の `idtypec(l_track)` 参照)
- **根拠**: tapert.f:184、gs の 1・2 回目の呼び出しと直した SAD (15 値) で確認
- **pysad での扱い**: `TrackRun.l_track0`・`k_apert` の lcur==0 で再現。全桁一致 ([`test_small_items.py`](../pysad/tests/script_tests/test_small_items.py))。**v2 で修正** (B33): 最初の tapert で落とす (k64 モードは再現)

### A59 の詳細: BEND の K1 の定義

- **定義**: BEND (K1≠0) の K1 は、中央面の磁場 B_y = B0 + (K1/h) ln(r/ρ0) (r = ρ0 + x)、すなわち曲線座標の勾配 (1 + hx)∂b/∂x が一様な定義である (B''(ρ0) = −h B'(ρ0)、x y² の項なし)。
- **他のコードとの違い**: B' が x に一様な定義 (elegant の CSBEND の K2 = 0・MAD の SBEND) とは、同じ K1 でも 6 極 K2 = +hK1 の差がある。**SAD → elegant・MAD の変換には本体に K2 = −hK1 を足す**。
- **効く所**: δ = 0 の光学・エミッタンスには効かず、δ≠0 のチューン (ξ・∂²ν/∂δ²)・LMA・DA・クロマティック ADTS に効く。n = 0.4 の扇形磁石 16 台、3 GeV の dν/dδ は、SAD (−0.17213、+0.21082)、B' 一様 (−0.60246、+0.73786)。
- **K64 のソース**: `tbend.f` の tbendiinit (41-116 行)・tbendicorr (118-134 行。132 行の kick は (1 + u) ln(1 + u) − u の u³ までの級数)・tbendibody (136-160 行)、`tbendi.f` 89-158 行、CALC は `tbende.f` の tbendecorr (61-121 行)。SADHelp の BEND の K1 は B'L/Bρ とだけ書き B'' を決めていない。
- **pysad での扱い**: pysad も同じ (k64・v2 とも。追跡 `track6.py` `_tbendicorr`・numba `track6n.py` `k_bendi`、CALC `perfkern_bend.py` `bendecorr`)。
- **v2 のオプション**: `compat.set_bend_k1_def('lin')` (環境変数 `PYSAD_BEND_K1_DEF=lin`) で B' 一様の定義 (= 'log' + 6 極 K2 = +hK1 を本体に足したもの、kick のポテンシャル K1 h (x³/3 − x y²/2)) にする。既定は 'log' (K64。k64・v2 とも)。k64 モードでは無視する。追跡 (`track6.py`・`track6n.py` `k_bendi`)・CALC・`Emittance[]` (`perfkern_bend.py` `bendecorr`)・MULT (ANGLE≠0) の K1 に効く。δ = 0 の設計軌道の光学・行列は変わらない。n = 0.4 の扇形磁石 16 台の dν/dδ は 'lin' で (−0.60246、+0.73786) (解析式・独立な積分・elegant K2 = 0 と一致)。条件・限界は `history/v23_U2.md`。
- **記録・試験**: B160 (docs/30)、`history/v23_U1.md`、`history/v23_U2.md`、[`test_v23_U1_bend_k1_field.py`](../pysad/tests/script_tests/test_v23_U1_bend_k1_field.py)・[`test_v23_U2_bend_k1_def.py`](../pysad/tests/script_tests/test_v23_U2_bend_k1_def.py)。

### A60 の詳細

- **現象**: **`tapert` (TrackParticles の損失判定) は、最初の要素・15 要素ごと・区間の終わりでしか判定しない** (L2 の提案。誤りではなく SAD の癖): \|x\|,\|y\| < LOSSAMPL (正方形)・\|z\| ≤ LOSSDZ・APERT 要素の判定が、毎要素ではなく 15 要素に 1 回なので、判定点の間で一度アパーチャの外に出て戻る粒子を見逃す。アパーチャが限界の局所運動量アクセプタンス (LMA) では δ の限界を大きく見積もる (ASTRID2 ±10 mm の 25 位置で δ+ を最大 1.46 倍、δ− を 1.52 倍。要素ごとの判定は elegant と 7e-5 以内)。
- **根拠**: K64 の `tapert` (判定の間隔の詳細は docs/26 §2。L2 の `check_every` の測定)、pysad は `track6n.TrackRun`
- **pysad での扱い**: pysad の `TrackParticles` は gs と同じ (15 要素ごと。k64・v2 とも)。**LMA (`lma.momentum_acceptance`・`MomentumAcceptance[]`) の既定は `check_every=1` (要素ごと)** で、0 (SAD と同じ判定) は警告を出す (docs/26 §4.5、`history/v23_L2.md`)

## B. 乱数と並列 (再現には順序が重要)

| # | 現象 | 根拠 | pysad での扱い |
|---|---|---|---|
| B1 | **乱数は 32 bit 符号付き合同法** `seed ← 48828125·seed` (int32 で折り返し)。`Random[]`=(seed+2³¹)/2³²、`GaussRandom[]` は Box–Muller (φ=seed·π/2³¹, ρ=√(−2 log(seed/2³²+0.5)))、ρcosφ を返し ρsinφ を次回に回す、\|値\|>GCUT は棄却 | src/random_plugin_sad.c:17,107-128 | [`pysad/sadrandom.py`](../pysad/sadrandom.py) (15 桁一致) |
| B2 | **SeedRandom[n] の種は `\|n/2\|·2+1` (奇数化、負なら負)**。FFS 開始時の種は 17。seed 17 の GaussRandom 列 0.617158…, 1.657394…, −0.476296… は誤差コマンド DELX/DELY/DTHETA の値そのもの | random_plugin_sad.c:54-68。Level 7/10 | `SadRandom.restore` |
| B3 | **SeedRandom[] の戻りは `{"SAD", seed (符号なし = seed mod 2³²), filled, next, 0}` の 5 要素** | Level 16 | `dump()`、ffscmd の SeedRandom[] (符号なし表示) |
| B4 | **FLUC の乱数を引く順**: 要素外側・粒子内側。放射ありの BEND (tbendr)・四極 (tsolqur)・MULT はスライスごとに全粒子の本体→全粒子の tradk。tbendi とソレノイド内ドリフトは粒子外側・スライス内側。粒子ごとに tdusrn で p=tran() 1 回、光子ごとに drndsr 1 回 + r 1 回 (光子 0 個でも p は引く) | photons.f tradkfn、drndsr.f。Level 10/12 | `*_ens` ルーチンで同順。乱数の最終状態まで一致 |
| B5 | **NPARA の既定は Packages/init.n で 4** (initb1.f の 1 ではない)。TrackParticles は粒子 9 個以上 (npparamin=9) で fork し乱数列が分かれる。NPARA>1 だと子プロセスが出力を重複して書く | Packages/init.n:219、tftrack.f。Level 16 | 参照値は `NPARA=1;` を入れて取る。pysad の既定は `NPARA` 1。**`NPARA=n;` を FFS で設定すると gs の分け方を再現する** (子の乱数の種 = 親の種 + 2k、np ≥ 13 で分かれる。有効な並列数 = min(NPARA, np/9 + 1, ne·np/3000 + 1)。RAD + FLUC の追跡だけ)。「δ の rms が gs 4.21e-4、pysad 4.52e-4」の差の原因はこれ (NPARA=4 と 1 の比較)。NPARA=1 と 4 とも gs と全桁一致 (FODO・PF リング) |
| B6 | **損失粒子の NaN/inf と乱数**: 粒子が落ちる周は発散中の値が NaN/inf/巨大値のまま tradkfn が光子の乱数を引く。 詳細は表の下の「B6 の詳細」 | drndsr.f, photons.f (tradkfn), tsol.f (tsolrot), tbend.f (tbendcore の asinz)。bench_level16f/16l/20 small | track6n: `sqrt1`/`pxy2dpz`/`asinz`/`norm2_3`/`gfloor`/`rot1`、`Prog.la_count`。 |
| B7 | **DynamicApertureSurvey の粒子スロット順** は trackd と同じ (i=1..n1p, j=51→1)、損失時は末尾の生きている粒子と入れ替える (tapert)。損失判定は最初の要素、以後 15 要素ごと、周末。n1 の上限は 200 (help の 256 ではない)、ntloss は 51 点 (help の 50 ではない)、DAPWIDTH はグローバル変数 | trackd.f、tapert.f、tfdapert.f:56。Level 16 | dapert.py + track6n.k_apert。NORAD の DA は地図 153 文字一致 |
| B8 | **乱数の周期は 2³⁰ ≈ 1.07×10⁹ で、数列は 2 本だけ**。乗数 48828125 (= 5¹¹、8 で割って 5 余る) の乗算型の合同法 (mod 2³²) なので、奇数の種は、8 で割った余りが 1・5 の列か 3・7 の列のどちらかを回る (どちらも長さ 2³⁰)。種を変えても、列の中の出発点が変わるだけ。FLUC ON の追跡は 1 刻み・1 粒子ごとに乱数を 1 個 (光子が出れば 3 個) 引くので、K1 ≠ 0 の偏向磁石 (1 mrad の刻み) の多いリングでは周期をすぐ使い切る: ASTRID2 (偏向磁石 12 台、1 周 6288 刻み。数えると粒子 1 個・1 周で 6510 個) は、**16.5 万粒子・1 周 (165 粒子・1000 周) で周期 1 回ぶん**。K1 = 0 の偏向磁石の PF は 1 周 1244 個で、86 万粒子・1 周。その先は同じ数列の繰り返しで、統計の精度は上がらない。表の下の「B8 の詳細」 | random_plugin_sad.c:17。周期は数えて確認 (`physics_guide/scripts/rad_11_k64_random_generator_fluc_statistics.py`)。gs では確かめていない (pysad の直訳の発生器で確認。数列は gs と一致: B1) | 同じ発生器を使う (両モード。乱数列を gs と合わせるため)。FLUC の追跡の統計を 1% より細かく比べるときは、引く乱数の数を 10⁹ 以下にし、2 本の列の種を両方使う |

### B6 の詳細

- **現象**: **損失粒子の NaN/inf と乱数**: 粒子が落ちる周は発散中の値が NaN/inf/巨大値のまま tradkfn が光子の乱数を引く。θ=π/2 (有限の巨大値) なら anp≈94 で約 100 個、ppa が NaN (inf の 2 成分の norm2) なら θ=−π/2 → anp<0 で 1 個、anp=NaN (g=NaN など) なら tdusrn が 10000 回ループして 20001 個。gfortran -Ofast の max/min の NaN の返り値はサイトごとに違う (tradkfn の `max(gmin, g+dg)` は NaN で gmin、asinz の `max(-1,x)` は −1、sqrt1 の `max(1e-200,·)` は後者)。tsolrot は chi3=0 なら回さない (0·inf=NaN を作らない)。発散中の分岐は丸めの 1 ulp で逆になるので、自由走行の最終 seed は SAD と一致しない (SAD 自身も 1e-16 の摂動で変わる)
- **根拠**: drndsr.f, photons.f (tradkfn), tsol.f (tsolrot), tbend.f (tbendcore の asinz)。bench_level16f/16l/20 small
- **pysad での扱い**: track6n: `sqrt1`/`pxy2dpz`/`asinz`/`norm2_3`/`gfloor`/`rot1`、`Prog.la_count`。SAD デバッグ版との再同期テストで 30 周 seed 一致 (history/work_loss_rng.md, history/work_loss_rng2.md)

### B8 の詳細

- **現象**: 乱数だけを取り出して、追跡の FLUC と同じ手順 (刻みごとに p を 1 個、光子ごとにエネルギーと位置の 2 個) で光子を抽出し、連続した 6288 刻み (ASTRID2 の 1 周にあたる。1 刻みの期待光子数 0.0119) の光子のエネルギーの和の分散を、理想的な値 (期待光子数 × ⟨x²⟩) と比べると、列 A (種を 8 で割った余りが 1・5) では 0.993〜0.997、列 B (3・7) では 0.999〜1.003 になる。周期の 1.8 倍・3.6 倍を引いても、この値は動かない (理想的な乱数なら、個数を増やすと 1 に近づく)。光子数の平均と、光子 1 個のエネルギーの平均・2 乗平均は、周期 1 回で式と 5 桁合う (全部の値を 1 回ずつ使うため)。
- **追跡での現れ方**: ASTRID2 の 1 周の FLUC の追跡 (v2) の ⟨δ²⟩ を、Emittance[] の励起の行列で割った値は、16 万粒子 (周期の 0.96 倍) で列 A 1.000・列 B 1.003、30 万粒子 (1.8 倍) で 0.998・1.000、50 万粒子 (3 倍) で 0.993・1.004。粒子数を増やしても 1 に近づかず、50 万粒子での 2 本の列の差 1.1% は、独立な標本の統計の誤差 (差で ±0.28%) の約 4 倍。追跡は乱数を「要素ごとに全粒子」の順 (B4) で引くので、上の乱数だけの試験の値がそのまま出るわけではない。
- **使い方への影響**: (1) FLUC の追跡で、粒子数 × 周回数 × 1 周の刻み数が 10⁹ を超えると、同じ光子の列を繰り返し使う。平衡のビームの大きさを FLUC の追跡で出す計算 (数千粒子 × 数千周) は、K1 ≠ 0 の偏向磁石や放射つきの四極・MULT の多いリングでは、これに当たる。(2) 種を変えた計算の間のばらつきは、周期を超えて引いた場合、統計の誤差の目安にならない。(3) `GaussRandom[]` (誤差の設定など) は引く数が少ないので、この限界には当たらない。
- **確認の範囲**: 乱数だけの試験と、ASTRID2 (0.58 GeV) の 1 周の追跡。数字は [`physics_guide/outputs/rad_11_k64_random_generator_fluc_statistics.out.txt`](../physics_guide/outputs/rad_11_k64_random_generator_fluc_statistics.out.txt) と [`rad_12_fluc_tracking_beyond_rng_period.out.txt`](../physics_guide/outputs/rad_12_fluc_tracking_beyond_rng_period.out.txt)。説明は物理ガイド [13 章 §6.4](../physics_guide/13_radiation.md)。周期を超えて引いたときに、平衡のエミッタンスがどれだけ変わるかは調べていない。

## C. FFS / SADScript の仕様 (スクリプトの書き方に効くもの)

| # | 現象 | 根拠 | pysad での扱い |
|---|---|---|---|
| C1 | **LINE[key,"QD.1"]=v は CALC で全 QD に展開** (QD.1 は代表 klp)。`LINE["DX","QD.5"]=v` は CALC で代表の値に上書きされて効かない。1 台だけの誤差は FFS コマンド `DELX σ QD.1` (QD* で全台に別々の乱数) | tfsetv.f tffsadjust:95-148、terror.f。Level 1/3B | `set_element(fam,key,v)` (ファミリー) / `set_error('QD.1',key,v)` (1 台)。ffscmd の DELX… は SAD の乱数で同じ値 |
| C2 | **CELL では入口 COD が先頭 MARK に書き戻される** (DUMP の ORG.1)。先頭 MARK の AX/BX/…/DDP が前回の解の保存場所 | tffscalc.f:118-120, 540- | `_cod_prev` |
| C3 | **ドリフトなしで続く要素は上流の要素と一緒に動く** (SF だけに誤差を入れられない) | SAD 実行 (Level 3B で DQS を挟んだ) | 未実装 (ベンチ側で回避) |
| C4 | **FIT; は条件を消さない。** 引数なしの FIT は位置を `$$$` (終端) に戻すだけ。消すのは `REJECT TOTAL` | tffsa.f:509-531、tfrej.f:15-19 | ffscmd.py:1072 同じ |
| C5 | **FFS["cmd"] は出力ユニット省略で表示なし** (outfl=0)。`FFS["go",6]` の 6 は出力ユニット (−1 で現在の出力先)。戻り値は計算結果のリスト | tffsa.f:1807-1812 | ffscmd.py:700- `fn_ffs` |
| C6 | **PolynomialFit は平均 0 (xa=0) のとき xl=1 になる** (`If[xa, Table[...], 1]`) ので係数の次数補正が壊れる → 当てはめには別の関数を自作して使う | Packages/Fit.n:37-56 | `sadscript.py` の `_PRELUDE` (SADScript で書いた定義) が Fit.n をそのまま評価 (癖も再現。k64 モード)。**v2 で修正** (B18): x の平均が 0 のときの係数を正しく (numpy.polyfit と 1e-13) |
| C7 | **tffsmatch の fuzz は NaN でモードを変えない。** 残差が悪化すると crate<0 → log10 が NaN → gfortran の min/max は NaN を無視して badcnv=0 → DESCEND に切り替えず fmincube の直線探索。再現しないと早く "Residual =" で止まる | tffsmatch.f:255-289 | `match6.py` の `_log10` (NaN を返し fuzz が 1) |
| C8 | **MAXITERATION は反復上限そのものではない** (alate のランプと DESCEND の 10·itmax)。収束は `res2r(r) ≤ CONVERGENCE·max(nfcol,1)`。OffMomentumWeight の分母は help の √(点数) ではなく √\|mfitp\| | tffsmatch.f:98,162-177、tffscalc.f:336-345 | match6 直訳 |
| C9 | **マッチングの微分は既定で解析的** (tffsqu/qdcell)。数値微分 (`FFS$NumericalDerivative=True`) だと解が複数ある問題では別の解に着く | tffsmatch.f:320-393 | `match6d.py` (解析微分) が Matcher の既定 |
| C10 | **LINE RING=(10*(A B)) の入れ子は構文エラー** → `LINE CELLP=(A B); LINE RING=(10*CELLP);` | lread.f。Level 13 | parser も同じ制約で書く |
| C11 | **FFS で使う LINE の先頭は MARK 必須** ("The first element must be a MARK element.") | tffs.f:2988-2991 | 同じ前提 |
| C12 | **Mainlevel では SADScript (Print[] 等) は使えない**。FFS 進入時に tfinitn で初期化。FFS に入ると RFSW=ON、CALC6D=OFF、TRPT=OFF に強制 | toplvl.f、track.f:104,146-153 | run_sad.py: MAIN 部は parser、`FFS;` 以降は sadscript/ffscmd |
| C13 | **MON/MCOD/TCOD はこのビルドでは何もしない** (語が式として評価されるだけ)。**後ろの語は次の文として読まれる**ので `MON 0 0 0 0 PM*` は `0` が式、`PM*` が値の無い要素値コマンドで `?Missing value for PM*` (FFS[] の中なら FFS::error で Do を抜ける) | SAD 実行で確認 | `ffscmd` は語を 1 つ飛ばすだけ。数値の語は式として無視 (k64 モード)。**v2 で変更** (B22): 「K64 に無いコマンド」と警告して文全体を読み飛ばす (機能は実装しない) |
| C14 | **Emittance[] の EnergyLossU0 / RfVoltageVc は eV**。TransferMatrices は先頭から各要素入口までの**累積**行列。NormalCoordinates は ri (物理→正規) | Packages/emit.n:47,63,76。bench_level16b/16e | ffscmd.py:729 |
| C15 | **`type` の出力書式**: 値はタブ位置 26, 31, 36, … (次の位置まで空白、最低 1 つ)、数値は最短表現で先頭の 0 を書かない (.413) | tftype.f。Level 16 で書式一致 | `ffscmd.py` の `type_cmd`、`_shortest` |
| C16 | **Twiss[...,"QD.1"] は要素の入口**。`Twiss[...,6]` は 6 番目の要素の入口 (table[5]) | Level 1/5 | 同じ |
| C17 | **`FFS["QD.1 DX 1E-4"]` はフィット条件** (閉軌道 DX を 1e-4 にする) として解釈され、誤差設定ではない | Level 2 | 誤差は DELX… |
| C18 | **USE の引数に変数は使えない、Do[] の反復子に文字列リストは使えない (多分)、InputForm は関数ではない** (ToString の書式)。桁数は `$FORM="15.10"`。Do[] の中の FFS コマンドは FFS["…"] で包む | Level 3A/5 (ユーザー指摘) | sadscript は同じ制約 |
| C19 | **DUMP は 5 桁しか出ない** → 10 桁は `LINE["DX","QD.1"]` で取る | Level 7 | — |
| C20 | **色収差は CHRO / RADINT の値を使わない** (BEND 成分なし)。DP0 スキャン + 多項式当てはめで求める。RADINT と Emittance[] は手法が違い値も違う (L2: 529 nm vs 460 nm) | INTGRL.f、temit.f。Level 2/3A | emit6d は Emittance[]、`radiation_integrals` は RADINT。**v2 モード**の RADINT の LINEAR CHROMATICITY は運動量をずらした光学のチューンの差分 dν/dδ (B73) で、Emittance[] の Jx の誤り (B75) と MomentumCompaction の誤り (B77) も v2 で直した (docs/09) |
| C21 | **COD フラグはエミッタンス計算時のフラグ** (temit の calcod)、CALC の閉軌道には関係しない。RADCOD は追跡では taper 条件にしか現れず、emit/COD 経路で放射損失を閉軌道に反映する | tturn.f:317-321、photons.f:1420-1430 | emit6d の radcod 分岐 |
| C22 | **QUAD 定義に RAD=1 を書くと COD・エミッタンスが 0 になる** (K64 の仕様: 要素の `RAD=1` はその要素の放射を止める。`krad = (RAD_QUAD == 0) .and. al /= 0`。docs/30 B29) → 切り分けには DampingRate を使う | Level 3C、tturn.f:360 | 仕様どおり |
| C23 | **ExpandElementValues->True (既定)** で Emittance[]/DynamicApertureSurvey は Element["EXPAND"] を呼ぶ | emit.n:25,34、dapert.n:17,29-30 | ffscmd 内で同様 |
| C24 | **SADScript の `1GEV` は `1*GEV`** (数値の直後の英字は掛け算のシンボル)。GEV/MM/DEG は未定義なので `MOMENTUM = 1GEV` は MOMENTUM=1 になる (ラティス定義の `L=3MM` や FFS コマンド行は単位として読む)。MAIN/FFS の SADScript では `1E9` と書く | SAD 実行で確認 | pysad は字句解析で単位を掛けて 1e9 にする (意図的な拡張)。SAD 互換の結果が要るなら `1E9` |
| C25 | **FFS["…"] の中のコマンドがエラー (`?No variable.` 等) を出すと `???FFS::error:  Error in FFS command n in FFS["…"]` を出して、それを含む最上位の文 (Do など) を打ち切り、次の文へ進む**。エラー行は出力ユニット 0 (表示なし) でも表示される。`LINE[key,"NAME"]=v` で要素が無いときも `???General::invset:  Invalid set to LINE in LINE[…]` で同様に打ち切る | SAD 実行で確認 | `ffscmd.fn_ffs` (`_RecOut` でエラー行を検出して SADError)、`set_line`、`sadscript.run` が `... in 文` を出す |
| C26 | **qcod が溢れて閉軌道が見つからないとき SAD は止まらず壊れた値で続行する** (`*****qcod---> Overflow & closed orbit not found`、Twiss は直前の値や 1e200、チューンは 1/cosμ 置換の値)。pysad は直前の twiss があればそれを、無ければ NaN の表で続行する (値は SAD と違う) | gs の出力 (DP0=−0.04 の qcod) | `ffscmd.calc`、`match6._stale_rows`、`lattice.nan_rows` |
| C27 | **`LINE[key,"FAM"]=v` (番号なし) の直後の読み出しは代表 (FAM.1) だけが変わる** (他の台は次の CALC で揃う)。pysad は直ちに全台に入れる (読み出しが CALC 前だけ違う) | SAD 実行で確認 (`LINE["K2","SF"]=5` → SF.1=5, SF.3=2) | `set_family` (差は記録のみ) |
| C28 | **USE / VISIT はラティス定義から作り直す**ので、FFS で変えた要素値 (LINE[…]=、`QF K1 v`) は USE/VISIT/BYE で定義の値に戻る (SAVE しない限り) | SAD 実行で確認 | `FFS.use` が `env.build_lattice` で作り直す (同じ) |

## D. ビルド依存・環境の挙動

| # | 現象 | 根拠 | pysad での扱い |
|---|---|---|---|
| D1 | **WSL ビルドは FITP>1 の GO で再起動する** ("*** Run time Environment" からスクリプト再実行、NPARA=1 でも)。参照値が取れない | bench_level15a | match6/ffscmd の FITP>1 (idp ループ、重み、INTRES 判定、fam 点) は直訳のまま SAD と未照合 (自己検証のみ)。確認: 今の gs は再起動せず完走し最小値の手前で止まる。pysad の最終解は独立な最小化と 5e-8 で一致 (docs/03 §9) |
| D2 | **gfortran の min/max は NaN を無視する** (C7, B6 の根拠)。Python の max/min は前の引数を返す | tffsmatch.f fuzz、tapert/photons | match6: `_log10`→NaN で fuzz=1。track6n: NAN_MODE |
| D4 | **Bash ツールの heredoc はバックスラッシュが 1 段外れる** → Python パッチは Edit ツールで | 作業メモ | — |
| D5 | 非コンパイルのファイル (pqcell.f, qquad.f, qthin.f, tdfun.f, tquads.f 等 122 本) を参照しない。qquad/qthin の実体は qtwiss.f 内、tdfun は qdcell.f 内 | mk/sad.obj.mk OBJOBS、obj/AMD64-Linux5 | 直訳元はコンパイル対象のみ |

(D3 は欠番。D4 は SAD の癖ではなく、この翻訳の作業で使う道具の注意。)

## E. 未解決・要確認

- B6: 損失周の乱数消費は論理が再同期テストで一致するが、最終 seed はカオスで一致しない (history/work_loss_rng2.md)。
- C3: ドリフトなしで続く要素の連動 (未実装、ベンチ側で回避)。
- D1: FITP>1 の照合 (2026-10 のビルドの gs は再起動した。今の gs は完走するが最小値の手前で止まるので、反復の列の照合はできていない。pysad の最終解は独立な最小化と 5e-8 で一致: docs/03 §9)。
- 2026-11-16 時点で見つけた pysad と gs の差 (いずれも `history/work_unimpl.md`。癖か pysad の不備か未判定):
  1. (解決。K64 の癖) SOL (BZ≠0) 内の四極 + RAD の追跡で、現在の gs (2026-10-19 以降のビルド) は四極の本体が恒等になる (K1 によらない。`tsolqur` の最初の (正準 → 力学) は粒子ごとの bzp、最後の (力学 → 正準) は最後の粒子の bzp で、その差だけ運動量が残る: A1。理由は未特定)。2026-10-12 のビルドの gs は四極が効く動作だった。k64 モードは現在の gs に合わせてあり、v2 は四極が効く (docs/17 §5.4・7 の 1)。NORAD は、どのビルドでも一致する。
  2. (解決) SOL 領域内の BEND・MULT (ANGLE=0)・CAVI は両モードで対応 (docs/17 §5.4)。領域内の BEND・K0 つきの MULT・ずれた四極の曲がりは設計軌道に入り、出口の SOL の座標変換 (K64 の `tsgeo` が出口の SOL の DX DY DZ CHI1..3 に書く) が吸収するので、gs の出口では偏向がほとんど見えない (ANGLE=0.1 でも 1e-5)。K64 の誤りではない。領域内の CAVI は、K64 では Emittance[]・CALC が電圧のないドリフト、追跡が vc=0 の `tmultiacc` (電圧が効かず、出口で基準運動量が質量 1 個ぶん上がる)。
  3. (解決) K3 が強くずれの大きい MULT リング (K3=300、ずれ 1e-4) で pysad の CALC (qcod) の閉軌道が gs と違う解 (y=-0.033) になり Emittance が NaN だった。原因は `Emittance[]` の tcod の初期値で、対応済み (docs/31 §4 の `pm1.sad` の行)。
  4. (解決しなかった・再現しない: `emit6d._tquade` の解析ヤコビアンの δ の微分の欠落は再現せず、Python 版・numba 版・数値微分が 1e-12 で一致した)
  5. `Check[Return[1],2]`・`Thread[a==b]` (a が値、b が未定義)・`Out[n]` の繰り返し表示など SADScript の細部 (docs/05 §6)。
- 未翻訳のまま (理由つき): MAIN の TRACK の Fourier 解析 (wjfit・wfres・wfbin・wiord・wjdraw)、(光学・Emittance への空間電荷 (WSPAC) は実装している。追跡の WSPAC のビーム行列は空間電荷なしの平衡値が既定)。MEASURE/TRCOD (gs が動かない: B42)・`tspac.f` の追跡側 (空間電荷)・PHSROT (K64 で動作しない: B38) は v2 モードで実装している (k64 モードは未対応)。一覧は `31_unimplemented_and_unverified.md` と `33_fortran_status.md` 末尾。
- K64 の誤り・疑いは `30_sad_bug_report.md` に集約している。v2 で直した癖でも、k64 モードで K64 の動作を残してあるものは上の表のとおり。
