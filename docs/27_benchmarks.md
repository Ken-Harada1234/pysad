# 27. ベンチマーク一覧 — SAD (K64) と pysad の照合

**この文書で分かること**: pysad の計算が、SAD の実行系 K64 (`gs`) と同じ入力でどこまで同じ結果を出すかの一覧 (ベンチマーク) と、回帰・試験の実行方法と最新の通し結果。
**前提**: pysad は SAD の Fortran を直訳したもので、検証の基準は gs の出力 (参照値) である。この文書は物理の正しさ (解析式との一致) ではなく、gs との一致を主題にする。物理の式と結果の意味は docs/23 と各機能の文書 (docs/07〜11、13〜18) を見る。
**読む順**: §0 (表の読み方) → §1 方針 → §3 全レベルの一覧 → §5 最新の結果。ベンチの再実行は §2・§4。 §7 は別の見方で、CALC の線形の光学が追跡の写像の線形化と合うか (K64 の CALC と K64 の追跡の間の差と、v2 での一致) を 4 つのリングで比べた表。

**数値を取った日**: §3 の表は 2026-11-17 (Level 9 の行は 2026-12-01 の gs)、§5.1 の試験件数と回帰は 2026-12-04 の未明の通し、§7 は 2026-12-03〜04。

## 0. この表は何を意味するか

- **ベンチ (Level)** は、同じ入力 (ラティスとスクリプト) を gs と pysad の両方に与え、出力の数字を突き合わせる検査である。1 つの Level が 1 つの機能 (光学、放射・エミッタンス、追跡、マッチング、スクリプト言語など) を受け持つ。
- §3 の表の **「現在の結果 (一致度)」** は、gs と pysad の差の最大値である。差は、追跡なら座標の絶対差 (単位は m と rad)、光学・エミッタンスなら相対差で書いてある。例えば「≤5e-11」は、gs が印字する桁 (10 桁、追跡は 5e-11) の範囲で全く同じ値を意味する。差が小さいほど、pysad が gs と同じ計算をしている。
- 一致の下限は gs の印字の桁 (10 桁) である。それより細かい差は、この比較では見えない。「雑音」と書いた差 (1e-11 以下など) は、gs の側の丸めである。
- 一致は、特定のラティス・エネルギー・入力での値である。どのラティスでも一致するという保証ではない (§6.1)。
- 「未照合の項目」の列は、その Level が検査していない機能を示す。「—」は、書くべき未照合の項目が無いという意味である。
- gs が動かない機能 (K64 の誤りで落ちる、値が NaN になるなど) は、gs との比較ができない。そのときは、解析式や独立な計算との比較を各機能の文書に書いている (K64 の誤りの目録は docs/30、v2 と k64 の違いは docs/28)。

ベンチは `<repo>/pysad/tests/regression_tests/bench/` (自動判定の対象外は `bench_extra/`) の `bench_level*.sad` (SAD スクリプト) / `.result` (SAD の出力) / `*_pysad.py` (pysad の比較スクリプト) / `*_run.result` (pysad の出力)。
回帰テストの実行スクリプトは `pysad/tests/regression_tests/run_regression.py` (§4。説明は `pysad/tests/regression_tests/README.md`)。(レベルの階層 (Mainlevel / FFS の構造) を説明した旧い文書 `sad_level_structure.md` は、リポジトリに入れていない。)

場所: `<repo>\` (以下「`<repo>`」)。ベンチ (`bench_*`)・`cmp_*.py`・`run_regression.py` は `<repo>/pysad/tests/regression_tests/` にあり、以下のコマンドは `bench/` の中で実行する (`bench_extra/` の台本も同様)。`run_sad.py` は `<repo>\` にある。pysad 本体は `<repo>\pysad\`。

---

## 1. 方針

- SAD (K64 fork, `<SAD>/bin/gs`, Ver.1.4.4.2k64) を WSL Ubuntu で実行して参照値 (`bench_levelN.result`) を取り、
  pysad を **SAD の Fortran の直訳** として作り、同じ入力で同じ数が出ることを確かめる (再導出はしない)。
- 一致の目安: 追跡 (TrackParticles) は座標の絶対差 ≤ 1e-9 (SAD の印字精度 1e-10〜5e-11)、オンモメンタムの CALC は 1e-9、
  Emittance[] は相対 1e-6、DA は地図 (文字列) と Score の一致。閉軌道・結合・オフモメンタムを経由する CALC は
  SAD の qcod の緩い収束判定 (conv = min(1e-10, …)) と pysad の数値微分の丸めが入るので相対 1e-7 を目安にする (§3.1)。
- レベルは「SAD の機能」の階層で、下のレベルから順に一致させる。

---

## 2. 実行方法

### 2.1 SAD (参照値の生成)

```bash
wsl -d Ubuntu -- bash -lc 'cd "<repo>" && <SAD>/bin/gs bench_levelN.sad > bench_levelN.result'
```

- `bench_levelN.sad` は **ラティス (Mainlevel の素子定義・LINE) と FFS 部 (`FFS;` 以降の SADScript) を 1 ファイルに連結したもの**。
  実ラティス (Level 12 以降の 試験用のラティス) では `<試験用ラティス>.lat` の内容を先頭に貼り、`FFS;` の後にスクリプトを書く。
  SAD の `gs` は複数ファイルを連結して渡すのと同じ (`gs lattice.lat script.sad` でもよい) が、リダイレクトで参照を取るときは
  `gs lat script` の 2 引数が標準入力待ちで止まるので 1 ファイルに連結する。
- **`NPARA=1` を FFS 部の先頭に入れる。** SAD の `NPARA` の既定値は `Packages/init.n` で 4 で、`TrackParticles` は粒子 9 個以上
  (npparamin=9) で fork して乱数列が分かれ、また fork した子プロセスが出力を重複して書く。参照値を取るときは NPARA=1 にする
  (`bench_level16g_np1.sad` など `_np1` が付いたものは NPARA=1 版)。
- 出力桁数は `$FORM="15.10";` (10 桁)。`PageWidth = 1999;` で折り返しを抑える。Print の出力は `Print["TAG ", {...}]` の形にして、
  結果ファイルの行頭 `TAG {...}` を pysad の出力と突き合わせる。Level 24 系の参照は WSL の gs を pty 経由 (`script -qec`) で取る。
- FFS で使う LINE の先頭要素は MARK でなければならない (`tffs.f:2989`)。`LINE RING=(10*(CELL CELL2))` のような入れ子の繰り返しは構文エラー
  (`LINE CELLP=(CELL CELL2); LINE RING=(10*CELLP);` にする)。Do[] などの中で FFS コマンドを使うときは `FFS["cell calc;"]` で包む
  (出力ユニットを省略すると表示なし)。
- SAD (WSL 版。2026-10 のビルド) は FITP>1 の GO (bench_level15a) で `*** Run time Environment` からスクリプトを再実行してしまい
  参照値が取れなかった (NPARA=1 でも同じ)。今の gs は、FITP>1 の別の台本 (`FFS_FITPOINTS.sad`) を完走する (docs/03 §9)。bench_level15a の参照は取り直していない。
- SAD のクラッシュ (SetElement 周辺の SIGSEGV) に注意: ファイルへのリダイレクトで `SetElement[QF,QUAD,K1->0.3]` が落ちる。
  SAD のバグ・未初期化のためベンチから除いてあるもの: `Delete[l,0]` (SIGABRT)、`Level[..,{-1}]`、`DeleteCases` の第 4 引数、
  `Insert[l,x,0]`、stabz/idim=3 の stab・trace。
- 誤差は FFS コマンド `DELX/DELY/DK/DDK/DTHETA σ 要素` (QD.1 で 1 台、QD* で全台に別々の乱数、SeedRandom[n] で種固定、DUMP で一覧)。
  `LINE["DX","QD.1"]=v` → CALC では **全 QD に展開** される (QD.1 はファミリーの代表)。

### 2.2 pysad

Windows (Git Bash / PowerShell)。上の「場所」のとおり `<repo>/pysad/tests/regression_tests/bench/` の中で:

```bash
PYTHONIOENCODING=utf-8 py -3.12 -u bench_levelN_pysad.py            # Level 1〜12 の比較スクリプト (SAD の値を内蔵/または .result を読む)
PYTHONIOENCODING=utf-8 py -3.12 -u bench_level12_track_fast.py      # 追跡の numba 版 (track6n)
PYTHONIOENCODING=utf-8 py -3.12 -u <repo>/run_sad.py bench_level13a.sad    # SAD スクリプトをそのまま実行 (Level 13 以降)
PYTHONIOENCODING=utf-8 py -3.12 -u <repo>/run_sad.py <試験用ラティス>.lat ../bench_extra/bench_level15a.sad   # ラティスとスクリプトを連結 (SAD の gs と同じ)
PYTHONIOENCODING=utf-8 py -3.12 -u <repo>/pysad/tests/regression_tests/run_regression.py   # 回帰テスト (全部)。QUICK=1 で遅いものを省略
```

- `bench_levelN_pysad.py` は pysad の API (`Lattice`, `twiss_table`, `emit6d.emittance6d`, `track6`, `match6.Matcher` …) を直接呼び、
  SAD の値 (スクリプトに埋め込み、または `bench_levelN.result` から読む) との差を印字する。出力は `bench_levelN_pysad.result` に保存してある。
- `run_sad.py lattice script` は SADScript インタプリタ ([`pysad/sadscript.py`](../pysad/sadscript.py)) + FFS コマンド層 ([`pysad/ffscmd.py`](../pysad/ffscmd.py)) で
  SAD スクリプトをそのまま実行する。MAIN 部 (素子定義) は `parser.py`、`FFS;` 以降は上記。出力は `bench_levelN_run.result`。
- 遅いもの: Level 7 (K1≠0 BEND の純 Python 追跡、約 2 分)、`bench_level12_track_pysad.py` (純 Python、約 1 分)、
  `run_sad.py bench_level13a.sad` (13A-2 の解なしの反復が 3〜4 分)、`bench_level16a.sad` (DA、numba、数十秒〜)。
  `run_regression.py` は `QUICK=1` でこれらを飛ばす。
- 比較の補助スクリプト: `cmp_tags.py` (タグ行・ブロックの比較、Level 24)、`cmp_lines.py` (Print のラベル付き数値行を順に比較)、
  `cmp_emit_report.py` (EMIT 報告の行単位比較)、`cmp_radint.py` (RADINT 出力ブロック)、`cmp_blocks.py --noise 1e-9` (DISP などのブロック比較。
  SAD の 1e-17 などの雑音と pysad の 0 は同じ扱い)。マッチングの反復列の比較は NEWTON/Matched/Residual の行だけを抜き出して比べる。

---

## 3. 全レベルの一覧

「現在の結果」は `run_regression.py` の実行値と各ベンチの `.result` / `_pysad.result` による。
SAD 側の表示桁 (10 桁、追跡は 5e-11) が比較の下限。後ろの 2 列は、そのベンチが照合している pysad の実装と SAD の仕様 (癖を含む)、および未照合の項目。

| Level | 内容 (何を照合) | スクリプト (SAD / pysad) | 現在の結果 (一致度) | 関係する pysad の実装・SAD の仕様 | 未照合の項目 |
|---|---|---|---|---|---|
| 1 | 20 セル FODO (2.5 GeV, 140 m) の線形光学 (入口・QD.1 の β, α, η, Q)、COD (QD DX=1e-4)、RADINT (I1〜I5, εx, U0)、Emittance[] (εx, σE, α, U0) | bench_level1.sad / bench_level1_pysad.py | Twiss 表示 6 桁で一致、COD x −110.8245 µm (一致)、I1〜I5 7 桁一致、Emittance[] 相対 ≤3e-9 | periodic_optics は周期分散を含む。INTGRL.f (SYMPS, BEDGE/TEDGE) の直訳。`LINE["DX","QD.1"]` は CALC で全 QD に展開 (SAD の既定): `set_element` (ファミリー) と `set_error` (1 台) を区別。SAD の MomentumCompaction は Emittance[] (6D, −R56/C) の値で RADINT の I1/C とは別 | — |
| 2 | オフモメンタム Twiss (DP0 = 0, ±0.01, ±0.02)、K1 付き BEND (RINGK) の線形光学・RADINT・Emittance[] | bench_level2.sad / bench_level2_pysad.py | Twiss 表示 6 桁で一致 (β 相対 ≤3e-8)、RADINT 一致、Emittance[] 相対 ≤5e-9 | 分散は qcell.f の δ 列 (a13, a23) から周期解を出す式。四極のハードエッジフリンジ tqfrie、tsolque の分割 ndiv=1+int(\|L·K1L\|/0.1)、qcod の直訳 (収束判定・ダンピング・初期値は直前の閉軌道 twmov)。SAD の off-momentum β は初期値で相対 1e-6 動くので SAD と同じ順で呼ぶ | 不安定な dp (RINGK dp=−0.01。SAD は 1/cosμ の値を返す) は、このベンチでは比べていない (不安定なときの qcell の経路は 28A・28B で照合) |
| 3A | 6 極 SF/SD と色収差: DP0 スキャン 21 点のチューン、3 次当てはめ (補正前・SAD の補正後 K2) | bench_level3a.sad / bench_level3a_pysad.py | チューン 21 点 ≤1.5e-10、ξ (c1) 差 ≤1.5e-6 | 薄レンズ多極の COD 写像 tthine (L/6–2L/3–L/6)。SAD 組み込みの CHRO/RADINT の色収差は BEND 成分を含まないので使わない。SAD の PolynomialFit (Packages/Fit.n) は最高次以外の係数が壊れるので、ここでは自作の当てはめ関数で当てはめる | 色収差補正 (FIT) の K2 は 5e-4 の差 (評価関数の違い、ユーザー判断で許容: 同じ K2 を入れれば結果は一致) |
| 3B | 6 極を通る COD (DELX QD.1, DELY SF.1 を 1 台だけ)、COD 下の β/α/η/Q/EY/R1–R4、色収差 | bench_level3b.sad / bench_level3b_pysad.py | 全項目が許容内 (閉軌道・Twiss・Q・R1–R4・ξ、最大 4e-13) | tchge.f (ずれ・回転)、結合時の分散 (R1–R4 と c=√(1−det R) で対角化)。ドリフトなしで続く要素は上流と一緒に動くので QF–SF 間に DQS=0.1 m を置く | 結合時の途中要素の位相 |
| 3C | x-y 結合 (DTHETA: QF.3 ROTATE, B.5 DROTATE)、閉軌道・光学・R1–R4・εx, εy, σE, U0 | bench_level3c.sad / bench_level3c_pysad.py | 閉軌道 相対 ≤1e-8、β/α/Q ≤1e-8、EX/EPX 3.2e-11 / 6e-12、Emittance[] 相対 ≤7.8e-7 | 回転の向きは x′ = cosθ x − sinθ y に統一、四極のロールは「ずらす→回す」、BEND のロールは中点まわり (LGEO=L/2, tfgeo.f)。6D 行列の z 行はシンプレクティック条件で組む (数値微分のままだと 6.6e-5 非シンプレクティックで εy が 2% 狂う)。QD K1 は −1.7×0.3 (Qy=8.0095 だと整数共鳴に近く σE が NaN) | ずれ・ロール付き BEND の行列は数値微分のまま (`history/work_ins_offset.md`) |
| 3D | 強さの誤差 (DK QF.2, DK QD* の乱数, DDK B.3)、閉軌道・光学・εx, σE, U0 | bench_level3d.sad / bench_level3d_pysad.py | 閉軌道 相対 ≤4e-8、Twiss 相対 ≤2e-8、Emittance[] ≤3.3e-8 | DK は既定キーワード (QUAD は K1) への相対誤差、DDK は K0 への絶対誤差 (terror.f)。BEND の K0 (phib = ANGLE + K0, tbende.f) | — |
| 4 | RF 空洞 (RFSW ON): (1) RADCOD OFF、(2) RADCOD ON の Emittance[] (εx, εz, σE, σz, Qx/y/z, 減衰率, U0, Vc, trf0, α, バケット高さ, 放射込み閉軌道) | bench_level4.sad / bench_level4_pysad.py | (1) 相対 ≤2.1e-9、(2) 相対 ≤1.1e-7 (α_c 8e-10)、閉軌道 x の差 1.5e-10 m (SAD tcod の収束誤差内) | tcave.f (長さ 0 の空洞)、temit.f tecalc の synchm (縦モード)、photons.f tradke の radcod 分岐。RF なしでは z が閉じる δ を選ぶ。SAD は z のずれを trf0 側へ移すので z と trf0 の分け方が違う (z/β+trf0 は一致) | — |
| 5 | 輸送ライン (INS) とフリンジ: A) F1=0.1, FRINGE=3、B) F1=0、C) DISFRIN=1。終端と要素 6 の Twiss・軌道・位相進み | bench_level5.sad / bench_level5_pysad.py | 軌道 ≤1.3e-11、Twiss 絶対 ≤2.6e-7 (β 〜10 m)、NX/NY ≤2.7e-9 | ins_twiss (入口の Twiss・軌道から非線形写像で伝搬)。tqlfre (線形フリンジ)、tbendef1 (BEND の F1)、tsetfringepe。入口の Twiss・軌道は先頭 MARK のパラメータで与える。Do[] の反復子に文字列リストは使えない、USE の引数に変数は使えない | K1≠0 BEND の F1、逆向き要素の F1/F2 |
| 6 | 粒子追跡 TrackParticles (5 粒子 × 1/10/100 周): RAD OFF、RAD ON (FLUC OFF) | bench_level6.sad / bench_level6_pysad.py | ≤5e-11 (SAD の印字精度) | 追跡は CALC/emit と別ルーチン → [`pysad/track6.py`](../pysad/track6.py) に直訳 (tdrift, tquad/tsolqu, tthin+ttfrin, tbend/tbendr, tcav, tradk)。内部座標 px/(1+δ) と粒子ごとの dv | FLUC → Level 10、K1≠0 BEND・誤差 → Level 7、MULT/SOL → 8〜11 |
| 7 | 追跡: K1=−0.05 の複合機能 BEND のリング (7-1)、誤差 DELX QD.1 / DELY SF.1 / DTHETA QF.3, B.5 / DELX B.2 (7-2) | bench_level7.sad / bench_level7_pysad.py (約 2 分) | ≤1.7e-10 (z のみ、trf0 の表示桁の差)、他 ≤5e-11 | tbendi.f (module bendib: rhoe は入口で 1 回だけ決める)、tsolrot、TENT/TEXIT.inc、tbshift/tbrot。DUMP は 5 桁なので LINE["DX",…] で 10 桁を取る。誤差の乱数は既定の種 17 の GaussRandom の列そのもの。emit6d: 誤差で周長が変わると δ≠0 の閉軌道 | — |
| 8 | 追跡: 四極の F1=0.05/FRINGE=3 (8-1)、長さ 0.5 m の空洞 (8-2, QF K1=1.76×0.3)、6 極を MULT (K2) に (8-3) | bench_level8.sad / bench_level8_pysad.py | ≤5e-11 | tsetfringep の係数 (f1=−\|K1/L·F1²\|/24, f2=\|K1/L\|·F2)、放射ありでは tradk に f1in/f1out をそのまま渡す (SAD のまま)。tcav の L≠0 (vnominal=0 で分割 1)、tmulti (eps00m, ampmaxm)。emit6d も tcave L≠0・tmulte・tqlfre を持ち trf0 を自前で出す | MULT の ANGLE≠0 (tmulta)、SK |
| 9 | 追跡: ソレノイド領域 SOL BZ=2 T (BOUND=1, GEO=1) に D1, QD を含む。RAD OFF / ON | bench_level9.sad / bench_level9_pysad.py | ≤1.5e-10 (z, trf0 は SAD 表示値)、他 ≤5e-11。基準は現在の gs (2026-12-01 のビルド)。RAD ON は 1 周だけ | tsfrin、tdrift_solenoid、tsolqu/tsolqur の bz 分岐、tfbzs (bzs = charge·BZ/(p0/c))。**SAD の癖: tsolqur (RAD ON, bz≠0) の最後の半ステップが最後に tzsetparams を呼んだ粒子の bzp を全粒子に使う** → 粒子の並びで結果が 1e-6 変わる。pysad は要素外側・粒子内側のループで再現 | このベンチが見ていないもの: SOL の DX/DY/DZ/CHI (trots)、F1、SOL 内の BEND/MULT/CAVI (試験 `test_sol_mult_region.py`・`test_sol_mult_emit.py` が見る)、BOUND=0。**現在の gs は、RAD ON の SOL (BZ≠0) 内の四極の本体が恒等になる。k64 はこれを再現する (§6.3)**。emit6d の SOL は docs/17 |
| 10 | 追跡: RAD + FLUC (SeedRandom[17])、1/10/100 周、追跡後の乱数の状態 | bench_level10.sad / bench_level10_pysad.py | ≤4.9e-11、乱数の最終状態 3 回とも一致 | SAD の乱数 (random_plugin_sad.c: 32 bit 合同法 seed←48828125·seed、Box–Muller、GCUT) を [`pysad/sadrandom.py`](../pysad/sadrandom.py) に直訳 (15 桁一致)。FLUC の放射 (tradkfn/tradkf1, tdusrn/drndsr)。乱数を引く順: 要素外側・粒子内側、放射ありの BEND/四極/MULT はスライスごとに全粒子の本体→全粒子の tradk | — |
| 11 | 追跡: MULT の K0/K1/K2 とずれ・回転 (ANGLE=0)、閉軌道が δ=1.4e-3 にずれる場合 | bench_level11.sad / bench_level11_pysad.py | ≤5.9e-11、emit の trf0 2.6e-10 | akang (K1<0 で 90° 回転)、tbfrme、tsoldz、tsolque の dx0/dy0、ttfrin nord=2・ttfrins。**SAD の癖: 放射なしの MULT (tsolqum) の z の式は dv の項を括弧の中に入れており tsolqu と一致しない** (δ=1e-3 で 1 周 5e-10) → そのまま再現 (`_tsolqu(qum=True)`) | ANGLE≠0 の MULT、SK、MULT の F1/RF |
| 12 | 実ラティス 3GLS 型 (<試験用ラティス>.lat: 3 GeV, 603.12 m, 3563 要素): 読み込み (名前・型・L・K1・ANGLE・K2・K3・E1・ROTATE)、CELL CALC (`$$$` と MKC の Twiss, NX/NY)、emit (RFSW)、追跡 5 粒子 × 1/20 周 (NORAD / RAD / RAD+FLUC) | bench_level12.sad, bench_level12_track.sad / bench_level12_pysad.py, bench_level12_track_pysad.py (純 Python, 数分), bench_level12_track_fast.py (numba) | 読み込み 全要素一致 (≤5e-11)、CELL CALC ≤4e-11、emit は SAD の表示桁 (εx・α は 5 桁 → 相対 ≤1.8e-5)、追跡 ≤4.7e-11、乱数一致、track6 と track6n の差 4e-18 | Cavity.PHI の既定値は 0。parser: SEXT K2 は per-length、OCT/DECA。CALC では空洞は RFSW に依らずドリフト (4 次元 CALC)。tthin の kord≥3、tsteer。tbendi の最後の tradk は全粒子のスライス後にまとめて呼ぶ (FLUC の乱数の割り当て) | FIT/FREE/GO → 13、SADScript → 14、DA → 16、Touschek、DISP/GEO |
| 13A | マッチング FIT/FREE/GO (小リング): 13A-1 NX/NY を QF, QD で、13A-2 + ORG の BX/BY を QF, QD, QF2 で (解なし) | bench_level13a.sad / bench_level13a_pysad.py (API)、`run_sad.py bench_level13a.sad` | 反復行・Matched 行が同じ、13A-1 は残差 5.0759e-16 = SAD (解析微分; 数値微分では 5.0763e-16 = `FFS$NumericalDerivative=True` の SAD と同じ)。13A-2 は SAD も収束せず Residual 2.5977e-3 で打ち切り (pysad 同じ)。**解析微分 (既定) では 13A-2 の最終点が K1 で 3e-10 (相対)、BX@ORG で 4.7e-8 (絶対) SAD と違う** (残差の 1e-15 の大小で決まる隣の点; 数値微分にすると SAD と 10 桁一致。run_regression では KNOWN。history/work_integration.md §2) | [`pysad/match6.py`](../pysad/match6.py) = tffsmatch/tffscalc/qdcell (tdfun…)/twfit/tweigh/tfsolv/tgrad/fmincube の直訳。微分は既定で解析微分 (match6d.py。`FFS$NumericalDerivative=True` で数値微分) | FITP>1 の照合 (SAD が再起動)、INS のマッチング、R1–R4/DX の tdfun、CHI/G* |
| 13B | マッチング (試験用のラティス): NX 47.6 NY 17.6, MKC の BX/AX/BY/AY, free Q* (7 ファミリー, 28 台) | bench_level13b.sad / bench_level13b_pysad.py、`run_sad.py bench_level13b.sad` | 2 反復 Matched、残差 3.37240e-10 = SAD (解析微分; 数値微分では 3.37243e-10)、K1 は SAD の表示 10 桁と一致、Twiss ≤4e-11 | `LINE RING=(10*(CELL CELL2))` は構文エラーなので CELLP を介す | 同上 |
| 14A | SADScript インタプリタ + FFS 層: 試験用のラティス + 色収差スキャンの台本をそのまま実行 (Get, OpenWrite, Table, Do, DP0 スキャン + FFS["cell calc;"], PolynomialFit) | bench_level14a.sad (+ _dbg, _dbg2: 4 次元 CALC の空洞の扱いの確認) / `run_sad.py bench_level14a.sad` | 21 点のチューン (DP0 スキャン) SAD と 1e-10、PolynomialFit は SAD の式どおり (係数 相対 ≤5e-6)、EMIT の U0/α/εx/σE 表示桁で一致 | [`pysad/sadscript.py`](../pysad/sadscript.py) (Pratt 構文解析、autofg.f の書式、Fit.n の PolynomialFit を評価: 平均 0 のとき xl=1 になる癖も再現)、[`pysad/ffscmd.py`](../pysad/ffscmd.py)。tffsmatch の fuzz 論理 (残差悪化時の NaN を gfortran の min/max が無視) を再現。この SAD では MON/MCOD/TCOD は何もしない | **EMIT (RADCOD ON) の dz が SAD 20.618669 mm に対し pysad 20.619466 mm (8e-7 m、z と合わせても 3e-7 m)** (run_regression では KNOWN) |
| 15A | オフモメンタム条件 (FITP, "NX nx 2") による色収差補正 (実ラティス) | bench_level15a.sad / `run_sad.py bench_level15a.sad` (→ bench_level15a_run.result) | **参照値なし**: SAD (WSL。2026-10 のビルド) が FITP>1 の GO で再起動した (§2.1。今の gs では取り直していない) | tffscalc の idp ループ・OffMomentumWeight・INTRES 等の安定判定を直訳 (未照合) | 全部 |
| 16A | DynamicApertureSurvey[{{1,400},{1,1},{-0.5,0,0.5}}, 100, Output->6] (NORAD, RFSW, Axes "ZX") の地図・Score・戻り値 | bench_level16a.sad / `run_sad.py bench_level16a.sad` | 地図 3 行 153 文字すべて一致、Score 63 = 63。損失周数 (RES/RDAP) は損失境界の 1 粒子 (SAD 14 / pysad 15、muls=2 なので地図の文字は同じ) を run_regression で KNOWN 扱い (track6n 版では一致、docs/11 §6)。EMITS 相対 ≤1e-9 | [`pysad/dapert.py`](../pysad/dapert.py) (dapert.n → tfdapert.f → trackd.f): tinip1 の初期値、tapert の損失判定 (15 要素ごと, LOSSAMPL/LOSSDZ, NaN)、rad62 の文字表示、粒子のスロット順 (i=1..n1p, j=51→1)。[`pysad/track6n.py`](../pysad/track6n.py) (numba, 176 ns/粒子・要素) で数秒 (純 Python の track6 では 6.5 分) | Damping->True、DAPWIDTH の窓 |
| 16B〜E | Emittance[] の全桁比較 (16b)、一周行列と拡張 Twiss (16c)、Emittance[Matrix->True] の要素ごとの転送行列 (16d: 先頭 180 要素, 16e: 全要素) | bench_level16b〜e.sad / (調査用。比較は対話的に実施) | εx, εz, σE, σz, νx, νy, νs, α_c, バケット高さ, trf0, U0 が相対 ≤1.3e-11 | emit 経路の薄い多極 (tthine) の中のドリフトは dv 項 (tdrife0 の z −= L·dv) を含む。数値微分の刻みは 1e-7 (K1=0 BEND の (1,6) 成分の分岐境界に 1e-6 が当たるため; §3.1) | — |
| 16F〜L | RAD+FLUC の DA と乱数の順 (16f: 16a を RAD FLUC で、16g/h: 短い range、16i/j: DA の初期値 51 粒子を TrackParticles で、16k_*: 粒子数・周回数のスキャン、16l_j*: 単粒子で損失周の切り分け、_np1: NPARA=1 版) | bench_level16f〜l*.sad / bench_level16f/g/h_run.result | **損失のない場合は最終 seed まで一致** (16g_np1, 16k_n12/32_np1)。16l の 12 件 (単粒子、損失あり) は最終 seed 一致。16f (損失あり) と 20 small は地図 (Score 63) が SAD と一致するが最終 seed は不一致 (丸め誤差のカオス: SAD 自身も 1e-16 の摂動で変わる)。再同期テストでは 30 周 seed 全一致 | NPARA の既定値 4 では粒子 9 個以上で fork し乱数列が分かれる (NPARA=1 にする)。落ちる粒子の乱数消費 (NaN になる途中の tdusrn が 10000 回ループ、gfortran の MAX/MIN の NaN 挙動、`rot1`/`gfloor`/`xsincos`) は SAD に合わせてある (history/work_loss_rng.md, history/work_loss_rng2.md、docs/10 §7) | 自由に走らせた最終 seed の一致 (カオスのため基準にしない) |
| 22 | INS の初期条件・軌道オフセット (試験用のラティス のリング): 22a CELL → INS で DX/DY/DPX を MARK に与える (RAD OFF)、22b CELL なしの INS (AXI/BXI、EX.., R1–R4、軌道)、22c RAD ON で CELL → INS に切り替えるだけ (DP0=0.003 も)、22d RAD ON の小さなオフセット、22e DP0=0.004・四極ずれ (閉軌道≠0)・DZ (`Print` の 11 行の最大相対差、SAD の `$FORM` 12 桁)、22f 全要素 k=1..60 の Twiss、22g 単独要素 (BEND/QUAD/SEXT/DRIFT) | bench_level22a〜g.sad / `run_sad.py bench_level22a.sad` ほか (`_pysad.result`) | 22a 2.4e-10、22b 8.7e-11、22c 1.5e-10、22d 2.9e-11、22e 1.4e-11 (許容 1e-10)、22f 3.4e-10、22g 2e-12 | **CELL 後の twmov (周期解を先頭 MARK に書き戻す)、qcod の初期値は MARK の DX..DDP、INS の軌道は MARK の DX..DZ、`DP0`=`LINE["DDP",1]`**。SAD の BEND 行列は解析式で、写像の厳密な微分とずれる (px, py≠0 で 2e-8) | ずれ・ロール付き BEND の解析行列 (INS + CALC6D は 30A、ずれ・ロール付き四極・6 極は 26B で照合) |
| 24a | SADScript のリスト・文字列・行列関数 (T/U/V/W、約 600 の Print) | bench_level24a.sad / `run_sad.py` + `cmp_tags.py` | 文字列一致 (`$FORM="15.10"`): 559 タグ一致 (SAD に無い pysad の拡張 10 タグを除く) | [`pysad/sadscript.py`](../pysad/sadscript.py) の組み込み関数 | — |
| 24b / 24b2 | CHROMATICITY (実ラティス、960 要素) / CHROMATICITY (MULT の K1/K2、DP0≠0) | bench_level24b.sad, bench_level24b2.sad | ブロックの全行一致 | FFS コマンド CHROMATICITY | — |
| 24c | REPEAT/UNTIL、IF/ELSEIF/ELSE/ENDIF | bench_level24c.sad | 19 タグ一致 | FFS の制御構文 | — |
| 24d / 24d2 | CalculateOptics (4 次元) / CalculateOptics (実ラティス、6 次元) | bench_level24d.sad, bench_level24d2.sad | 数値 (絶対 1e-8 + 相対 1e-7: R1.. の 1e-16 級の雑音を許す): 29 タグ / 6 タグ一致 | CalculateOptics | — |
| 24f | Element/SetElement/FLAG/BeamLine/WriteBeamLine/USE BeamLine | bench_level24f.sad | 164 タグ (WriteBeamLine は `L001 begin…end` のブロック)、`SetElement["ORG"]` の MARK の値 (G004) を除き一致 | Element 系の関数 | `SetElement["ORG"]` の MARK の値 (G004) |
| 26A | EMIT 報告 (temitprint) の全行: 実ラティス、RFSW × RADCOD の 4 通り × 37 行 | bench_level26a.sad / `cmp_emit_report.py` | 不一致行 0 (0 同然の雑音 \|値\|<1e-11 は許す) | temitprint の直訳 (docs/history/work_emit_report.md) | — |
| 26B | 四極 FRINGE=1,2,3 (tqlfre)、ずれ・ロール付き四極、6 極のずれ・ロール: CALC (A/B/B2) と Emittance[] (C) | bench_level26b.sad | 1.3e-9 (CALC は 5e-13; 許容 3e-9) | 四極の解析行列 (docs/history/work_emit_report.md) | — |
| 26C | EMIT 報告の Orbit dilation (FSHIFT=1e-6, RFSW+RADCOD) | bench_level26c.sad | 不一致行 0 | 同上 | — |
| 26D | RFSW OFF + RADCOD ON の `Emittance[]` と CALC6D (実ラティス) | bench_level26d.sad | 2.2e-11 (許容 1e-9) | 同上 | — |
| 27A | MAIN の `TRACK` (初期分布 r·振幅+codin、smear、tune (wtunem)): RFSW ON/RAD OFF、RAD ON/FLUC OFF、RAD ON/FLUC ON、6 粒子 250 周。SAD K64 は MAIN の TRACK が動かない (SIGSEGV) ので、参照は同じ手順を SADScript で書いた版 | `bench_level27a.sad` (SAD)、`bench_level27a_main.sad` (pysad)、`bench_level27a_pysad.py a` | 座標・tune ≤5e-11、smear・振幅 相対 ≤7e-9 | [`pysad/maintrack.py`](../pysad/maintrack.py) (docs/10 §8、docs/history/work_main_track.md) | FOURIE ON、`ResultsOfTracking`、TURNS<0、NPARA>1 |
| 27B | 同、粒子が落ちるケース (損失周、落ちた粒子の x,y,z、落ちた粒子を除いた smear/tune) | `bench_level27b.sad`、`bench_level27b_main.sad`、`bench_level27a_pysad.py b` | 損失 (粒子, 周) 一致、他は 27a と同じ許容 | 同上 | 同上 |
| 28A / 28B | 不安定ライン (INTRES/HALFRES): CELL CALC の続行・Unstable 表示・GO (nstab)。28A は V・H・HV の 3 通り、28B は INTRES/HALFRES の 4 通り (NOINTRES では安定扱いで tracex=4/trace) | `bench_level28a.sad`, `bench_level28b.sad` / `run_sad.py` + `cmp_lines.py` | Print の行ごとに相対 1e-8 (H 面の TWF 1e-3、K1F 1e-6 は緩め。28A の TWU_H は 1e-8) | 不安定時の tffscalc の経路 (docs/history/work_unstable.md) | — |
| 28C/D/F | 不安定な光学 (V: QD×1.19、H: QF×0.9) の EMIT 報告の全行と `Emittance[]` の戻り値 (28e: 両方不安定は SAD 自身が NaN で回帰に入れない) | `bench_level28c.sad` `28d` `28e` `28f` | 28c: 行単位一致 (雑音の桁のみ)、28d: ≤3e-5 (SAD の T の悪条件)、28f ≤1.6e-6 | 不安定時の temit の経路 | 28e (SAD が NaN) |
| 29A | `RADINT` コマンド (INTGRL.f): 実ラティスの 6 通り (CELL CALC 後・EMIT 後・NORFSW・結合 (DY/ROTATE)・DP0=0.003・四極 DX)。出力ブロック (見出し〜`LINEAR CHROMATICITY GY`) の行単位比較 | `bench_level29a.sad` / `cmp_radint.py` | 1.8e-7 (= SAD の表示 7 桁; 許容 1e-6。0 同然の V 面の量 <1e-10 は雑音) | INTGRL.f の直訳 | — |
| 29A2 | RADINT: 小リング (E1/E2 付き BEND、RF なし (`NOT ENOUGH RF VOLTS`)・あり、ロール付き四極 + DY) | `bench_level29a2.sad` | 3.2e-5 (V 面の小さい量; 許容 1e-4) | 同上 | — |
| 29B | `DISP` の位置範囲: 数値・名前・`NAME.n±k`・パターン・周回・ALL・単独・省略・未定義・R/O/E モード 36 ブロック | `bench_level29b.sad` / `cmp_blocks.py --noise 1e-9` | 全ブロック一致 | DISP の位置指定 | — |
| 29C | `CALC6D;`/`CALC4D;` 単独 (再計算されない) と、4D の CALC が縦の列 (AZ..ZPY) を直前の 6D の値のまま残す癖 | `bench_level29c.sad` | 3.4e-12 (許容 1e-9) | SAD の癖 (4D CALC の縦の列) を再現 | — |
| 29D | FFS 内の `ON/OFF flag` (無効、`Out[1]:= USE`、後ろの語がフラグ) | `bench_level29d.sad` | 全ブロック一致 (フラグの値と `Out[1]` の行) | FFS のフラグ構文 | — |
| 29E | FSHIFT=1e-6 の追跡 (実ラティス、NORAD 1/10 周・RAD NOFLUC・RAD+FLUC、5 粒子) | `bench_level29e.sad` | 1.9e-11 (許容 5e-11) | dvfs の扱い (docs/10 §2.1) | — |
| 30A | INS + CALC6D (qcell6d の cell=.false. の枝): 先頭 MARK の 28 成分から 6D 伝搬 (実ラティス、5 通り × 8 位置 × 28 列) | `bench_level30a.sad` | 1.6e-10 (許容 1e-9) | qcell6d の INS 枝 | — |
| 30B | RFSW ON + RADCOD OFF + FSHIFT≠0 の `Emittance[Orbit->True]` (tcod の 6D Newton の直訳) | `bench_level30b.sad` | 1.2e-11 (許容 1e-10) | tcod の直訳 | — |
| 31A | 誤差コマンド (DELX/DELY/DK/DTHETA/DDK, UNIFORM/COHERENT/ADD): master グループ共有・tfadjst・触ったキーの展開と CALC (実ラティス、128 タグ) | `bench_level31a.sad` / `cmp_tags.py` | 絶対 1e-10 + 相対 1e-7 で一致 | terror.f と tfadjst の直訳 | — |
| 31B | `Twiss[]` / `LINE[]` の位置パターンの返り値 (一致 1 個ならスカラー、0 個は `{}`) (実ラティス) | `bench_level31b.sad` / `cmp_tags.py` | 絶対 1e-10 + 相対 1e-8 で一致 | 位置パターンの返り値の形 | — |

Level 24〜31 のベンチのラティスは `<試験用ラティス>.lat` を先頭に連結した 1 ファイル。参照は `*.result`。

その他のファイル: `bench_moncod_test.sad` (MON/MCOD の確認: この SAD ビルドでは何もしない)、
`run_cod_response.py`, `plot_optics.py` (補助)。

### 3.1 一致の程度についての注意 (CALC 経路と emit 経路)

- `_num_jacobian` (lattice.py) の数値微分の刻みは 1e-7 (K1=0 の BEND の式の分岐境界に 1e-6 が当たるため)。Emittance[] は Level 4 の α_c 8e-10、Level 1 の 6D 値 ≤3e-9。
- CALC 経路 (閉軌道上の一周行列) は、BEND (ずれなし) の行列を SAD の解析式で組み、結合の式は `qmat2twiss` の移植を使う。SAD の解析行列は写像の厳密な微分と 2e-8 ずれる (px, py≠0) ので、数値微分で組むと CALC の Twiss が相対 1e-7 程度ずれる。解析式で 3A のチューンは 1.5e-10、3B は全項目 4e-13 以内、14A の DP0 スキャンは SAD と 1e-10。
- 3C の EX/EPX は 3.2e-11 / 6e-12 で一致 (`history/work_emit_report.md`)。ずれ・ロール付き BEND の行列は数値微分のまま (`history/work_ins_offset.md`)。
- オンモメンタム・閉軌道 0 の CALC (Level 1, 2 の dp=0, 12, 13) は 1e-11 で一致している。

---

## 4. 回帰テスト `run_regression.py`

```bash
cd "<repo>"
PYTHONIOENCODING=utf-8 py -3.12 -u pysad/tests/regression_tests/run_regression.py            # 全部 (目安 約 17 分。2026-11-17 の計測)
QUICK=1 PYTHONIOENCODING=utf-8 py -3.12 -u pysad/tests/regression_tests/run_regression.py    # Level 7, 12t (純 Python 追跡), 13a, 16a を省略 (2026-11-30 の通しで 171 秒。numba のキャッシュが無い初回は長い)
py -3.12 -u pysad/tests/regression_tests/run_regression.py 3b 12 13a                          # 指定したものだけ (key は表の Level 列。24a〜24f, 22e, 26a〜26d, 27a/27b, 28c/28d/28f, 29a〜29e, 30a/30b も key)
```

- 各 pysad スクリプトを子プロセスで実行し、出力の「差」「最大差」「相対差」「Matched/Residual」「Score」などの行を読んで判定する。
  `run_sad.py` で動かすもの (13a/13b/14a/16a) は SAD の `.result` の `TAG {...}` (Print の出力)、Matched/Residual 行、反復行、
  DP0 スキャンの行、PolynomialFit の行、DA の地図を突き合わせる。Level 1/2 は pysad スクリプトが SAD の値を印字しないので
  `bench_level1.result` / `bench_level2.result` から参照値を読む。Level 24 以降は `cmp_tags.py` 等 (§2.2) で SAD の出力とタグ行・ブロックを比較する。
- 許容: 追跡 1e-9、CALC 1e-9 (閉軌道・結合・オフモメンタム経由は相対 1e-7、絶対下限 1e-8)、Emittance[] 相対 1e-6
  (SAD の表示が 5 桁のとき 5e-5)、マッチング (K1・Twiss・残差) 1e-9、DA は地図と Score の一致。
  色収差の当てはめ係数 c1 は 1e-5 (チューンの 1e-8 のノイズを拡大するため)、c2/c3 は参考表示のみ。
- 判定: PASS / FAIL / KNOWN (既知の不一致: 14A の EMIT dz、16A の損失周数 1 個、13A-2 の TWB) / INFO。
  ベンチの合否は FAIL があれば FAIL、KNOWN だけなら PASS*。終了コードは FAIL があれば 1。
- 子プロセスの出力は `pysad/tests/regression_tests/regression_out/<key>.txt` に保存する (追跡しない)。出力形式を変えたときは `run_regression.py` の各 `check_*` を直す。

---

## 5. 回帰テストの結果

直近の実行結果は `pysad/tests/regression_tests/regression_out/<key>.txt` (各ベンチの出力。追跡しない) と `run_regression.py` の標準出力で確認する。表 (§3) の「現在の結果」はこれらの値。

### 5.1 最新の通し (回帰と全試験)

- 回帰 (`QUICK=1 PYTHONIOENCODING=utf-8 py -3.12 -u pysad/tests/regression_tests/run_regression.py`): **50 ベンチで FAIL 0** (2026-12-04 の朝の実行。139 秒)。`run_regression.py` の `BENCHES` は 50 キー (1, 2, 3a〜3d, 4〜11, 12/12t/12f, 13a, 13b, 14a, 16a, 22e, 24a〜24f, 26a〜26d, 27a/27b, 28a〜28d/28f, 29a〜29e/29a2, 30a/30b, 31a/31b)。
  `QUICK=1` は遅いもの (7, 12t, 13a, 16a) を SKIP する。その 4 件も単独で実行すると PASS (最大差: 7 が 5.0e-11、12t が 3.5e-11、13a が 4.3e-21、16a が 1.4e-31。2026-11-17 の単独実行の値)。
  KNOWN (PASS*) は §4 の 3 件 (14A の EMIT dz、16A の損失周数 1 個、13A-2 の TWB)。
- 全試験 (pytest。`py -3.12 -m pytest pysad/tests -q --ignore=pysad/tests/script_tests/test_bend_feeddown.py --ignore=pysad/tests/script_tests/test_coord.py --ignore=pysad/tests/script_tests/test_sext_radiation.py`): **3247 通過・35 skip・失敗 0** (2026-12-04 の朝の通し。v2 の EMITDIV の既定を 16 にした後。合計 3282 件・`test_*.py` 252 ファイル。遅い 1 本の 12 件は含まない: 下)。
  - **走らせ方**: ファイルを 2 組に分けた 2 並列: 1 組目は 1513 通過・21 skip (42 分)、2 組目は 1638 通過・12 skip (25 分)。組の一覧を作った後に足された試験ファイル 17 本は別に走らせ、96 通過・2 skip (うち 1 件は、通しの後に足した ANGLE ≠ 0 の MULT の減衰の試験)。遅い `test_v2_P5_micado_fitp_oy.py` (12 件、約 30 分) は、この通しでは走らせていない (2026-12-03 の午前の通しで 12 通過。その後の変更は、ラティスの読み書きの RF の位相、`Emittance[]` の BEND の F1 の放射、CALC・`Emittance[]` の K1 ≠ 0 の BEND の端のフリンジと K1 の配り方、追跡の FLUC の光子数の打ち切り、v2 の EMITDIV の既定)。ほかの計算が同じ計算機で動いていたので、時間は目安。
  - **通しの間に直した試験**: v2 の EMITDIV の既定を 4 から 16 に上げたことで、2 組目で 3 件、別に走らせた 17 本で 1 件落ちた。原因を確かめてから直し、それぞれのファイルを単独で通した。(1) `test_v24_pol_emitdiv.py::test_v2_pol_default_emitdiv_is_16`: POL OFF の既定が 4 であることを確かめていた。(2)(3) `test_v2_P2_rad.py::test_synchrobeta_fodo_start_point_v2` の 2 件: Emittance[] の εx を 1e-6 で固定していた (2.759948e-7 → 2.759857e-7。−3.3e-5)。(4) `test_v2_bend_quantum_excitation_matrix.py`: 既定の刻み数 (26 → 101) を確かめていた。上の件数は、直した後のもの。そのほかの v2 の Emittance[] の試験は、許容 (2e-4 など) の中で通った。B345・B346 のときに期待値を直した 4 件は、[history/doc_review_20261202.md](history/doc_review_20261202.md) に書いた。
  - **試験を起動する台本の注意**: 試験を `pytest.main()` で起動する台本は、`if __name__ == '__main__':` の中で呼ぶ (無いと、並列の試験 `test_frequency_map_workers_agree` の子プロセスが台本を読み直して止まる。試験と pysad の問題ではない)。
  - **skip の理由**: skip 35 件の理由は、今回も取り直していない。 2026-11-30 の通し (2992 通過・34 skip) で理由を確かめたのは 24 件: IPython・nbformat・ipykernel・ipywidgets が通しの環境に無いために skip する notebook 系の 17 件 (`test_notebook_magic.py`・`test_notebook_convenience.py`・`test_python_in_sad.py`。この 3 ファイルは、IPython などのある Python 3.12 と 3.9 の環境で別に通した)、`PYSAD_SLOW=1` が要る 2 件、`PYSAD_ERR_LATTICE` が要る 2 件、POSIX だけの 1 件、`ezdxf` が無い 1 件、pyepics・caproto が無いために skip する `test_epics_pyepics.py` の 1 件 (この 24 件は、pyepics・caproto のある環境で別に通した) (残りの 10 件は個別には確かめていない))。
  - **モード**: gs との数値比較の試験は k64 モード (既定の v2 でなく `PYSAD_COMPAT=k64`) で走る (`pysad/tests/script_tests/conftest.py` が既定を k64 にする。docs/28)。
  - GUI 系 ([`test_plot.py`](../pysad/tests/script_tests/test_plot.py), [`test_tclbridge.py`](../pysad/tests/script_tests/test_tclbridge.py)) は全体実行で数回に 1 回失敗することがある (単独なら通る)。環境変数がなくても、同梱の SAD のコピーで走る (画面が無く `tkinter.Tk()` が作れないときは skip)。
  - `PYSAD_SLOW=1` で遅い試験 (CSR の MakeZL、約 7 分) も走る。通常の全試験にはこれは含まれない。
  - SAD 本体 (gs) が無くても通る (gs の値は試験の中か [`pysad/tests/`](../pysad/tests/) のデータに埋め込み)。

## 6. 機能別の gs 照合 (2026-11-13〜11-16)

SAD のレベル別ベンチ (§3) とは別に、要素・機能ごとに gs (WSL の K64 ビルド) と pysad を同じ入力で比べ、試験 (`pysad/tests/script_tests/test_*.py`) に固定している。この表は、機能ごとの「gs との差」と、その試験・説明の文書の対応である。詳しい比較と限界は各文書:

| 項目 | 一致の程度 (gs との差) | 試験 | 文書 |
|---|---|---|---|
| SOL の Twiss (CALC / INS) | チューン 1e-15、領域内の β・α・分散・結合 1e-11 | test_sol_optics.py | docs/17 |
| SOL の Emittance[]・EMIT (12 セルのリング、RFSW) | ε_x 2e-12〜4e-9、ε_y 4e-10〜2e-8、チューン 1e-11、軌道 1e-9 | test_sol_emit.py | docs/17 |
| POL: Emittance[]・EMIT のスピン (平面・ずれ・MULT・空洞・SOL まで) | 偏極時間・スピンチューン・偏極ベクトルが一致 (MULT のリングは 1e-11) | test_spin.py | docs/16 |
| POL: TrackParticles のスピン追跡 (RAD ON のときだけ) | 4e-12 以下 (NOFLUC・FLUC)。損失の処理なし | test_spin_track.py | docs/16 |
| RADLIGHT (TrackParticles の軌道記録) と RadiationField | 差 0 (2 粒子・複数周・始点 ls≠1) | test_radlight.py, test_radfield.py | docs/18 |
| CSR (CSRTrack・CSRHaissin・CSRSetupOY・CSRMatrix・CSRConvert ほか) | 11 桁〜1e-9 (関数ごと)。MakeZL は 1e-10 | test_csr.py (MakeZL は PYSAD_SLOW=1) | docs/15 |
| SynchroBetaEmittance | 12 セルのリング + CAVI で emitx が相対 4e-7〜1e-5 (nus=0.005〜0.02, モード 5〜9)。24 セルのリング (モード 7) で 1.4e-7〜1.4e-6。emity は 1e-18 の雑音で符号も違う。結合のあるラティスは gs が SIGSEGV | test_synchrobeta.py (許容 3e-5) | docs/history/work_unimpl.md |
| COORD / TCAVI / UND / MULT ANGLE≠0 | 追跡 (RAD FLUC まで)・Twiss・Emittance[] が一致 (TCAVI の Emittance[] は L=0 のみ、UND は K64 が磁場を設定できない) | test_coord_elem.py ほか | docs/19 |
| MAP (ExternalMap)・DELCOR | 追跡 10 桁、Emittance[] 1e-11 / チューン 1e-14・軌道 1e-10 | test_map.py, test_delcor.py | docs/19, docs/04 |
| GaussianCoulomb(Fitted)・BBBrem・特殊関数・Fit・FindRoot | 458 式の特殊関数が一致、Fit は 5e-10〜1e-9 | test_gausscoul.py, test_bbbrem.py, test_specfn.py, test_fitroot.py | docs/06, docs/14 |
| 幾何 fit の tdgeo (DRIFT の L、BEND の ANGLE・L) | 幾何の有限差分と 1e-5 以内 (他の変数は中心差分のまま) | test_tdgeo.py | docs/history/work_unimpl.md |
| Skip・Read の型 | gs に合わせた | test_evalfixes.py | docs/06 |
| FIT のフラグ UNIPOL・RELW | gs と全桁一致 (QF K1・QD K1 の 2 変数で NX・NY=0.2。3 通り) | test_item4.py (3 件) | docs/08, 03 |
| DUMP の書式 (DK・DDK の `1p g12.5`) | 値は一致、書式を gs に合わせた | test_ffsextra.py | docs/03 |
| LDSolve・複素行列の Dot・Inverse | 終点 (cos 1, −sin 1) と 3 通りの呼び出しが gs と一致 | test_evalfixes.py (2 件) | docs/05, docs/07 |
| セッション最初の TrackParticles の `l_track=0` | gs と全桁一致 (15 値、1 回目・2 回目の呼び出し) | test_small_items.py | docs/10 |
| POL のスピン: ROTATE+DX+DY 付き空洞、MULT ANGLE≠0、BEND の DROTATE+DX | 偏極時間 13〜14 桁、スピンチューン 1e-14、偏極ベクトル 1e-13〜1e-14 | (試験なし。手動比較) | docs/09 |
| Twiss・LINE の端数位置 (3.5・4.25・4.5・リスト) | 1e-14 (平面の 12 セルのリング) | (試験なし) | docs/07 |
| ListPlot・Plot のオプション 10 例 | 戻りの Graphics 式が文字列で完全一致 (見た目ではない。`Options[g]` は差あり) | (試験なし) | docs/21 |

### 6.1 限界・未確認 (上の表の裏側)

- 同梱の SAD のコピー (`pysad/sad_copy`) を元の SAD と比べたのは、3 つの例 (`fn_CorrectOrbit_Monitor_Steer`・`fn_CorrectLocal`・`fn_CSROYMatrix`) の出力の一致だけ。SAD の最新版との差は確認していない。GUI の接点を同梱のコピーだけ (環境変数なし、`PYSAD_GUI=1`) で動かした確認は、1 つの試験 (Tk のバージョンとフォント系の取得) だけ。
- 上の一致はどれも、特定のエネルギー・リング (12 セルのリング、小リング、603 m の 3GLS 型 など。試験のラティスごとに異なる) と、試験に固定した入力での値で、一般の入力での一致ではない。
- SynchroBetaEmittance: 2026-11-16 に 24 セルの平面リング + CAVI (AzimuthalModes->7) の 4 点で emitx が gs と相対 1.4e-7〜1.4e-6 で一致。結合のあるラティスは gs が SIGSEGV で落ちて比較できず、pysad も NaN→整数の ValueError で失敗する。不安定なチューン、`emiout`、RFSW の組み合わせは未確認。条件数 3e6 の連立方程式の解き方 (K64 の tsvd と numpy の SVD) と閉軌道の収束履歴が差の原因と考えているが、確かめていない。
- POL のスピン追跡は、SOL 領域内の QUAD・MULT・BEND・CAVI も k64 で gs と合う (1e-10〜1e-13。docs/17 §5.4)。`Polarization` は K64 が NaN を返す (B55)。
- CSR の ScanTrack・OYStability などの長い流れは未照合。`CSR.n` の `TrackAnimate` は `System["import …"]` (ImageMagick) と `System["mkdir …"]` を呼ぶため Windows の pysad では画像が作れない (2026-11-16 にソースで確認)。`Wait[mem]` の `FreeMem[]` は gs がこの環境で top が無く OpenRead エラー、pysad は psutil で 1.0 を返す。並列を増やすと速くなるかは未確認 (pysad は fork しない)。
- RADLIGHT → RadiationField → FindPeak → RadiationSpectrum の流れ (B を ANGLE=0 K0=0.1 の STEER にして 1 周) は 2026-11-16 に pysad で最後まで通ることを確認 (軌道 8 点 {4,8}、f {10,8}、ピーク位置 3、スペクトル {3,1001}) が、gs は RadiationField で SIGSEGV (B49) するので通しの比較はできない。TrackParticles の戻り (軌道) の部分は gs と一致。**複数区間 (複数周) の軌道は区間の始めの点が重なり (t が同じ点が 2 つ)、pysad の RadiationField は `x must be strictly increasing sequence` で失敗する** (gs は落ちるので比較不能)。

### 6.2 2026-11-16 に見つけた gs と pysad の食い違いと、その後 (どれも決着)

1. BEND の `F1=0.1 FRINGE=3` を RAD ON で追跡すると gs と合わない (相対 0.7)。→ 対応済み (tfgeo の inext・iprev の再現、B113。gs と 1e-6。docs/31 §6)。
2. L≠0 の CAVI に DX・DY を付けると 1e-3 ずれる。→ 対応済み (CAVI の TENT・TEXIT と V1 V20 V11 V02 を追跡に入れた。gs と全桁。docs/31 §6)。
3. K3 が強くずれの大きい MULT リング (K3=300、ずれ 1e-4) で、pysad の CALC の閉軌道が gs と違う解になり Emittance が NaN。→ 対応済み (原因は `Emittance[]` の tcod の初期値。docs/31 §4 の `pm1.sad` の行)。
4. SOL 領域内の BEND・MULT (ANGLE=0)・CAVI は両モードで対応している (docs/17 §5.4)。領域内の BEND の曲がりは設計軌道に入り、出口の SOL の座標変換が吸収するので、gs の出口では偏向がほとんど見えない。未対応は、領域内 (bz≠0) の ANGLE≠0 の MULT (K64 も abort する)。
5. `emit6d._tquade` (Python 版) の解析ヤコビアンが、x がずれた軌道で δ の微分を落とす疑い。→ 再現しなかった (Python 版・numba 版・数値微分が 1e-12 で一致。docs/29 §E)。

### 6.3 bench_level9 の基準と、gs のビルドによる違い

- `bench_level9.sad` / `bench_level9.result` (Level 9、SOL BZ=2 T の追跡) の基準は、現在の gs (2026-12-01 のビルド) の出力。pysad の k64 モードはこれと一致する (回帰 9 は PASS)。
- **現在の gs (2026-10-19 以降のビルド) は、RAD ON の SOL (BZ≠0) 内の四極の本体が恒等になる** (K1 によらない。K1=0.4 と 0.001 で 16 桁同じ。NORAD・Emittance[]・CALC では四極が効く)。`tsolqur` の最初の (正準 → 力学) の変換は粒子ごとの bzp、最後の (力学 → 正準) は最後の粒子の bzp を使うので、その差 (bzp_i − bzp_last)·y/2 だけ運動量が残る。理由は特定できていない。k64 モードはこの動作を再現する (座標 2e-12。docs/17 §5.4)。
- このため、RAD ON のリングは不安定になり、100 周で全粒子が落ちる。ベンチの RAD ON は 1 周だけにしてある。
- 2026-10-12 のビルドの gs の出力 (四極が効く動作。`S R T1 P1` の x が −0.0027867898。現在の gs は −0.0014539780) は、`bench_level9.result.gs_20261012_old`・`bench_level9.sad.gs_20261012_old` として残してある。**四極が効く古い gs の動作が要るときは、k64 モードは合わない** (v2 は四極が効く)。ビルドによって違う原因 (K64 のソースのどこか) は調べていない。
- SOL 内の四極 + RAD の追跡を使う場合は、gs のビルドの版を明記すること。確かめた条件は 2.5 GeV、RAD NOFLUC、BZ は 0〜2 T。

## 7. CALC と追跡の整合 (δ ≠ 0 の閉軌道のまわり)

回帰のベンチ (§3〜§5) は「pysad が SAD (K64) と同じ値を出すか」を見る。この節は別の見方で、**CALC の線形の光学が、同じコードの追跡の写像の線形化 (ヤコビアン) と合っているか**を見る。設計軌道 (δ = 0) では K64 も pysad も合うが、運動量のずれた閉軌道 (軌道が磁石の中心からずれる) のまわりでは、K64 の CALC と追跡は別のルーチンなので差が出る。v2 は、差の原因 (下の 2 つ) を直して、追跡と合わせてある。

- 方法: 閉軌道 (追跡の 1 周の写像の不動点、4 次元の Newton 法) の上で、要素ごとに、CALC の行列と、追跡の 1 要素の写像の差分 (9 粒子、刻み 1e-7) のヤコビアンを比べる。1 周の行列から出したチューンも比べる。RFSW・RAD OFF。CALC の行列の取り方は 2 通り: (a) Twiss の表の β・α・μ から作る 2×2 (結合なしの場合だけ)、(b) CALC が要素ごとに作る 4×4 をそのまま使う (x–y の結合があってもよい。入口の軌道は追跡の中心の粒子の座標)。
- スクリプトと出力: [`example/14_nonlinear_dynamics/frequency_map/rerun_20261203/`](../example/14_nonlinear_dynamics/frequency_map/rerun_20261203/README.md) の `check_calc_vs_tracking_jacobian_by_type.py` (a)、`check_calc_vs_tracking_jacobian_4d.py` (b)、6 次元は `check_calc6d_vs_tracking_jacobian_6d.py`。試験 `test_v2_calc_matches_tracking_4d.py` が、v2 の一致 (行列 1e-6 以内。4 次元と 6 次元) を見張る。

| リング (エネルギー、周長) | δ、軌道のずれの最大 | k64: 要素の行列の差の最大 (種類) | k64: チューンの差 (νx、νy) | v2: 要素の行列の差の最大 (種類) | v2: チューンの差 (νx、νy) |
|---|---|---|---|---|---|
| ASTRID2 (0.58 GeV、45.7 m) | 2%、4.9 mm | 1.1e-4 (6 極)、9.2e-5 (偏向磁石) | −7.8e-4、−1.6e-3 | 4.2e-7 (偏向磁石)、2.6e-7 (四極) | +3.4e-7、−5.4e-6 |
| 大きなリング A (3 GeV、603.1 m) | 2%、2.8 mm | 7.3e-7 (6 極)、6.1e-7 (偏向磁石) | +7.3e-5、+6.7e-5 | 1.0e-8 (6 極) | −4.8e-7、−1.0e-7 |
| PF (2005 年の設定。2.5 GeV、187.0 m) | 1%、7.0 mm | 5.3e-6 (6 極)、6.4e-7 (四極) | +1.2e-5、−3.3e-5 | 7.5e-9 (四極) | −7.5e-8、+3.9e-8 |
| DDBA (5 GeV、731.4 m) | 1%、1.0 mm | 6.6e-6 (6 極)、1.2e-7 (偏向磁石) | +3.1e-4、+6.3e-4 | 1.2e-7 (6 極) | −1.9e-8、−4.4e-8 |
| ASTRID2 の四極 12 台に水平のずれ DX = 0.3 mm (COD つき) | 0、2.5 mm | 2.0e-5 (6 極)、7.9e-6 (偏向磁石) | −1.2e-4、−2.2e-4 | 7.2e-8 (6 極) | +7.0e-8、+6.5e-8 |
| ASTRID2 の四極 12 台に垂直のずれ DY = 0.3 mm (垂直の COD。6 極で x–y が結合) | 0、y 1.5 mm | 8.8e-6 (6 極)、6.2e-6 (偏向磁石) | −7.6e-6、−4.8e-5 | 3.7e-9 (四極) | +6.0e-9、+3.2e-8 |
| ASTRID2 の四極に DX 0.2 mm・DY 0.3 mm・ロール 1 mrad、偏向磁石にロール 0.5 mrad・DY 0.2 mm | 0、x 1.6 mm・y 0.6 mm | 7.5e-4 (偏向磁石)、1.3e-5 (6 極) | −1.1e-4、−7.5e-5 (結合した 2 つのモード。位相の小さい順) | 5.2e-9 (四極) | +1.6e-8、+2.3e-8 (同じ) |
| ASTRID2 + 挿入光源 (MPW。K0 ≠ 0 の極 23 個) | 1%、5.9 mm | 4.7e-5 (6 極)、2.2e-5 (偏向磁石) | −2.7e-4、−5.4e-4 | 6.5e-8 (四極) | +8.7e-8、−6.1e-7 |
| KEK-LS (3 GeV、570.7 m) + 乱数の誤差 (補正なし。垂直の COD と結合つき) | 0、x 1.3 mm・y 2.7 mm | 1.0e-4 (6 極)、1.1e-5 (偏向磁石) | +1.8e-4、−1.4e-4 (結合した 2 つのモード。位相の小さい順) | 1.3e-8 (四極) | −2.5e-7、−4.2e-8 (同じ) |

読み方:

- **k64 (K64 と同じ CALC) の差の主な原因**。(1) 厚い 6 極の CALC の線形化が 2 次の分割で、追跡 (4 次) と違う (docs/30 の B326)。(2) K1 ≠ 0 の偏向磁石の両端の四極成分の非線形フリンジが、追跡にはあって CALC に無い (B345)。(3) ずれ・ロールのある偏向磁石の入口の座標の回転 (B09 など。表の 7 行めの 7.5e-4)。PF の四極の差 (6.4e-7) は、四極の本体の運動学の項の積分の違い (B226・B243) と見ているが、切り分けていない。
- **v2 は、どの場合でも要素の行列が 5e-7 以内、チューンが 6e-6 以内で合う** (ASTRID2 の δ = 2% 以外は、行列 1.2e-7 以内・チューン 6e-7 以内)。最後の行 (乱数の誤差つきの KEK-LS) で、偏向磁石の端のフリンジ (B345) だけを切った v2 は、偏向磁石の行列が 1.1e-5、チューンが (+2.1e-4、+2.9e-5) 違う。誤差つきの大きなリングの CALC のチューンに、この項が 2e-4 効く。上の 4 行は方法 (a)、COD・結合・挿入光源つきの行は方法 (b) (水平のずれの行は (a))。ASTRID2 の 6 極を K2・K3・K1 つきの厚い MULT に替えた変形 (δ = 2%) でも、MULT の行列は 1.1e-10 で合う (k64 は 1.8e-5)。ソレノイド領域 (BZ = 5 T、領域の中はドリフト 1 m) を 1 つ持つリング (`example/00_lattice/sol_ring.sad` の RINGS、3 GeV、δ = 0.5%。x–y が結合する) でも、v2 は 2.7e-8 以内 (ソレノイドの境界は 2e-11。k64 は四極で 1.4e-6)。領域の中に四極を 1 台置いた変形 (BZ = 1 T) では、1 周のチューンの差が v2 で 1.7e-8、k64 で 2.7e-7。ASTRID2 の残り (偏向磁石の y 面 4.2e-7) は、追跡の偏向磁石の端が薄い写像であること (B117) と見ているが、切り分けていない。
- k64 の CALC の値そのものは gs と合う (ASTRID2 の δ = ±2% のチューンを、受け取ったままの K64 の gs と比べて 2e-7 以内)。つまり、この差は pysad の翻訳の差ではなく、K64 の CALC と K64 の追跡の間の差である。
- 影響するのは、δ ≠ 0 の線形の光学 (クロマティシティ・δ ごとのチューン・運動量アクセプタンスの見積もり) と、COD のある閉軌道のまわりの光学 (表の最後の行: 軌道のずれ 2.5 mm で、k64 の CALC のチューンは追跡と 1〜2e-4 違う)。設計軌道の光学には出ない (例外: F1 つきの K1 ≠ 0 の偏向磁石は、設計軌道でも K64 の CALC と追跡が合わない。B346。上の 4 つのリングには該当の磁石が無い)。

**6 次元 (z の行・δ の列・空洞を含む)**。CALC6D・`Emittance[]` が使う 6×6 の行列 (`calc6d._turn`。放射を切ったもの) を、追跡の 6×6 の差分のヤコビアン (13 粒子) と要素ごとに比べた (`check_calc6d_vs_tracking_jacobian_6d.py`)。閉軌道ではなく、ずれた初期値から出た 1 本の軌道の上で比べる (行列は、どの軌道の上でも写像の微分のはず)。RFSW ON・RAD OFF。

| 場合 (初期値の x、y、δ。z = 1 mm) | k64: 4×4、δ の列、z の行 の差の最大 (種類) | v2: 4×4、δ の列、z の行 の差の最大 (種類) |
|---|---|---|
| ASTRID2 (1 mm、0.5 mm、0.5%) | 3.0e-5、1.6e-7、1.6e-7 (6 極)。偏向磁石は 1.2e-5、1.9e-6、2.0e-6 | 2.2e-8、1.2e-8、2.9e-8 (偏向磁石) |
| ASTRID2 (3 mm、2 mm、2%) | — | 1.3e-6、5.3e-7、1.8e-6 (偏向磁石) |
| ASTRID2 + MPW (2 mm、1 mm、1%) | 6.3e-5、9.0e-6、1.0e-5 (偏向磁石) | 2.5e-7、8.7e-8、2.4e-7 (偏向磁石) |
| 大きなリング A (1 mm、1 mm、1%) | 3.2e-6、6.4e-8、1.2e-7 (偏向磁石)。6 極は 5.8e-7 | 9.5e-11、5.6e-8、5.6e-8 (偏向磁石) |
| 放射つき (RAD ON・NOFLUC。行列は T + D)。ASTRID2 (1 mm、0.5 mm、0.5%) | 偏向磁石 1.3e-5、1.8e-6、2.0e-6、**δ の行 4.8e-8**。四極の δ の行 1.2e-8 | 2.2e-8、1.2e-8、2.9e-8、**δ の行 1.2e-9** (偏向磁石) |
| 放射つき。大きなリング A (1 mm、1 mm、1%) | 偏向磁石 3.8e-6、6.2e-8、1.2e-7、**δ の行 1.4e-6**。四極の δ の行 2.7e-7 | 8.9e-11、5.6e-8、5.6e-8、**δ の行 3.7e-9** (偏向磁石) |

- v2 は、z の行・δ の列・空洞 (4×4 で 3e-12 以下、δ の行で 2e-11 以下) も含めて、ずれが 1〜2 mm・1% のとき 2.5e-7 以内で合う。出口の軌道の差 (CALC の写像 − 追跡) は 3e-10 m 以下、z は 1.4e-10 m 以下。
- ずれが大きい (3 mm、2 mm、2%) と、偏向磁石で 1e-6 台の差が出る。y ≠ 0 のときの、追跡の偏向磁石の端 (薄い写像。B117) と CALC の端 (厳密な `tbedge`) の違いと見ているが、切り分けていない。
- **放射つき**: 放射を入れた行列は、追跡 (RAD ON・NOFLUC) のヤコビアンと、放射なしと同じ精度で合う (v2)。放射だけが作る δ の行 (エネルギーの損失の、座標への依存) は、v2 が 4e-9 以内、k64 は偏向磁石で 5e-8 (ASTRID2)・1.4e-6 (大きなリング A) 違う。偏向磁石 1 台 (設計軌道) で、行列の放射による部分 (大きさ 1e-6) は、v2 では追跡と 1e-9 以内。k64 の差は、Emittance[] の放射の扱いの K64 の誤り (端の角の項 B75、F1 の断片 B343 など。docs/30) で、v2 が直しているもの。どの番号がどれだけかは切り分けていない。
- 大きなリング A の K1 ≠ 0 の偏向磁石では、4×4 が 1e-10 で合うのに、δ の列と z の行が 5.6e-8 違う (k64 も同じ大きさ)。CALC の写像と追跡の写像は 3e-14 で合っているので、これは CALC の解析行列の δ の列が、CALC 自身の写像の微分と 1e-7 程度違うこと (K64 の解析行列の近似) による。分散への効果は 1e-7 の桁で、追っていない。

**未確認・限界**: 誤差なしのラティスは δ = 1% か 2% の 1 点だけ。ずれ・ロールつきは ASTRID2 の 3 例 (同じ値を同じ名前の磁石の全部に入れた例) と、乱数の誤差つきの KEK-LS の 1 つの種 (位置のずれ 40 μm・ロール 0.1 mrad・強さ 4e-4。`example/kek_ls` の誤差のモジュール)。ソレノイド領域の中に偏向磁石・空洞・MULT のあるリングは比べていない (領域の中に四極と偏向磁石を入れた変形は、リングが不安定で比較にならなかった)。6 次元の比較は、行列 (放射なし・放射つき) と、下の §7.1 の量子励起 (偏向磁石 1 台と ASTRID2 の 1 周だけ)。差分のヤコビアンの誤差は、ドリフトで 3e-11、非線形の強い要素で 1e-8 程度。

### 7.1 量子励起: 追跡 (FLUC ON) の統計と、Emittance[] の励起の行列

行列 (決定論的な部分) とは別に、量子励起 (ビーム行列への寄与) を、3 つの間で比べた: (i) 扇形の偏向磁石 1 台の励起の行列の閉じた式 (物理ガイド [13 章 §6.4](../physics_guide/13_radiation.md) の (13.7d))、(ii) Emittance[] の経路の励起の行列 B、(iii) 追跡 (RAD ON・FLUC ON) の粒子の共分散。条件は ASTRID2 (0.58 GeV、周長 45.7 m。偏向磁石 12 台が K1 ≠ 0) とその偏向磁石 1 台 (L = 0.85 m、30°)、PF (2.5 GeV、周長 187 m。偏向磁石 28 台が K1 = 0)、設計軌道、RFSW ON。スクリプトと出力は `physics_guide/scripts/rad_08〜rad_15`。

| 比較 | v2 | k64 |
|---|---|---|
| 偏向磁石 1 台 (K1 ≠ 0): 追跡の共分散 / 閉じた式 (x・px・z・δ の 9 成分) | 0.9999〜1.0010 (誤差 ±0.07〜0.10%。50 万粒子 × 種 6 個) | ⟨x²⟩・⟨x px⟩・⟨px²⟩・⟨z²⟩ が 1e-5 以下、⟨x δ⟩・⟨px δ⟩・⟨z δ⟩ が 0.003・0.002・0.004 (**B76**) |
| 同じ磁石で K1 = 0: 追跡 / 閉じた式 | x・px・δ だけの 5 成分は 0.9999〜1.0000、z を含む 4 成分は 0.995〜0.997 | v2 と同じ (1.0003〜1.0006、z を含む成分は 0.995〜0.998) |
| 偏向磁石 1 台: Emittance[] の B / 閉じた式 − 1 | K1 ≠ 0 (524 刻み): −0.2〜−0.7%。K1 = 0: EMITDIV = 4 (26 刻み) で −3.8〜−12.9%、16 (v2 の既定、101 刻み) で −1.0〜−3.4%、64 で −0.2〜−0.9% | 同じ式。K1 = 0 は EMITDIV = 1 (K64 の既定、7 刻み) で −14〜−43% |
| ASTRID2 の 1 周: 追跡の共分散 / B (8 成分。16 万粒子、乱数の 2 本の列で 1 回ずつ) | 0.976〜1.012 (⟨x²⟩ 0.994・0.999、⟨px²⟩ 0.995・0.999、⟨δ²⟩ 1.000・1.003、⟨z²⟩ 0.998・1.006) | ⟨x²⟩ 1.092、⟨x px⟩ 1.31、⟨px²⟩ 1.12、⟨x δ⟩ 0.855、⟨z²⟩ 0.86、⟨δ²⟩ 0.996・0.987 |
| 同じ 1 周: 水平のモードの不変量の、1 周あたりの増加 (追跡 / B) | 0.995・0.999 | 1.109・1.110 |
| 受け取ったままの K64 の gs の 1 周の追跡 (20 万粒子) / pysad の k64 の追跡 | — | 0.969〜1.019 (8 成分。統計の範囲) |
| PF (2.5 GeV。偏向磁石 28 台が K1 = 0) の 1 周: 追跡の共分散 / B (EMITDIV = 64。30 万粒子、乱数の 2 本の列) | ⟨x²⟩ 0.999・0.997、⟨px²⟩ 1.006・0.998、⟨δ²⟩ 1.003・0.999、水平のモードの増加 1.002・0.997 | ⟨x²⟩ 1.000・1.003、⟨px²⟩ 1.002・1.000、⟨δ²⟩ 0.999・1.000、水平のモードの増加 1.001・1.001 (**K1 = 0 のリングでは k64 も合う**) |
| 減衰: 追跡 (RAD ON・NOFLUC) の 1 周の写像のヤコビアンの固有値の −ln\|λ\| / Emittance[] の T + D の固有値 (x・y・z) | 1.00000・1.00000・1.00000 (x で 3e-6。ヤコビアンと T + D の差 2.9e-9) | **0.727**・1.00000・1.00001 (分配数の和 3.62)。gs の追跡の値 (13 粒子) も同じ (x 5.315e-6、k64 モード 5.314e-6) |
| 追跡で作る平衡の水平エミッタンス / Emittance[] (励起の比 / 減衰の比。計算値) | 0.997 | 1.53 |
| ASTRID2 の偏向磁石を、同じ L・ANGLE・K1 の MULT (ANGLE ≠ 0) に置き換えたリング: 減衰 (追跡 / Emittance[]。x・y・z) | 1.00000・1.00000・1.00000 | 0.99526・1.00000・1.00000 (gs の追跡から 0.9953) |
| K64 に B76 の 1 行の修正を当てた gs (ASTRID2): 水平の減衰 / Emittance[]、FLUC の 1 周の共分散 / B (8 成分。20 万粒子) | — | 直す前 0.727、0.86〜1.33 → **直した後 1.00005、0.99〜1.02** (⟨δ²⟩ の 0.989 は B347 の分)。MULT の例は 0.9953 → 1.00005。放射なしの追跡は全行同じ |
| 大きなリング A (3 GeV、周長 603 m。K1 ≠ 0 の偏向磁石が偏向角の 41%): 減衰の比 (x・y・z)、水平のモードの励起の比 (10 万粒子 × 2 列)、平衡の水平エミッタンスの比 | 0.99998・0.99997・0.99999、1.003・0.997、**1.000** | **0.9527**・0.99998・1.00001 (分配数の和 3.926)、1.011・0.998、**1.054** |

- **v2 の追跡は、閉じた式・励起の行列と統計の誤差の範囲 (16 万粒子の分散で ±0.36%) で合い、減衰は Emittance[] と 6 桁合う**。
- **K64 の追跡 (k64・gs) は、K1 ≠ 0 の偏向磁石の中で出た光子が横の運動を励起しない** (docs/30 の B76。v2 は修正済み)。Emittance[] の経路は影響を受けない。
- **Emittance[] の励起の行列は、要素 1 台では刻みの 1 次で小さい** (1 刻みの励起を刻みの終わりに足すため。K64 と同じ足し方)。リング 1 周の εx では 1 次の項が打ち消し合って、刻みの 2 次で収束する: v2 の既定 (EMITDIV = 16) で残る差は、大きなリング A で +2.2e-4、PF で +9e-6 (`EMITDIV = 4` では 2.7e-3・1.4e-4。`rad_09`)。減衰率・σδ・εz・U0 は EMITDIV にほとんど依らない (EMITDIV = 1 と 128 の差が、減衰率で 1.2e-4 以下、ほかは 1e-6 以下)。
- **統計の精度の上限**: K64 の乱数は周期が 2³⁰ で数列が 2 本だけ (docs/29 の B8)。ASTRID2 では 16.5 万粒子・1 周 (PF では 86 万粒子・1 周) で周期を使い切り、それ以上粒子を増やしても精度は上がらない (50 万粒子の 1 周の ⟨δ²⟩/B は、列 A 0.993・列 B 1.004)。上の 1 周の比較は、周期より少ない数で、2 本の列を 1 回ずつ使って取った。

**未確認・限界**: 偏向磁石は扇形 (端の角なし)・設計軌道だけ。四極・MULT・UND・ソレノイドの量子励起、軌道のずれた場合は比べていない。大きなリング A は、モードの不変量の増加と減衰だけ (共分散の成分ごとの比較はしていない)。K1 = 0 の偏向磁石の追跡の、z を含む成分の −0.2〜−0.5% の原因 (追跡の刻みとみている) は確かめていない。
