# 30. SAD K64 のバグ報告 (pysad 移植中に見つかったもの)

**載せている番号**: B01〜B167・B180〜B201・B220〜B227・B230〜B243・B250・B260・B270・B290〜B292・B320〜B326・B330〜B337・B340〜B347 を載せる。それ以外の番号は欠番 (使っていない)。B160 は「誤りではなく K1 の暗黙の定義」に再分類、B161 は v2 で直した、B162 は Touschek の損失率の式の適用範囲で v2 は Piwinski 型の式を既定にしている。

> 対象: SAD K64 (github KatsOide/SAD、WSL Ubuntu でビルドした `bin/gs`)。ソースは `<SAD>/src`、`Packages/`。
> 材料: docs/29_sad_quirks.md、docs/history/work_*.md、docs/history/00_RESUME.md。行番号は 2026-10-13〜16 の照合時点のソース。
> 「仕様・癖」(E1/E2 が ANGLE 比、K1 が積分値、`FIT;` の意味、NPARA の既定と fork、LINE[] のファミリー展開など) は含めない。
> 明らかな誤り (綴り・引数の並び・未初期化・クラッシュ・同種ルーチン間の不整合) だけを選んだ。
> 「再現手順」の `bench_levelXX.sad` は `pysad/tests/regression_tests/bench/` にある。「pysad での扱い」の「再現」は SAD に数値を合わせるため誤りもそのまま写したもの、「正しい動作」は pysad が正しい挙動にしたもの。
> **互換モード**: pysad は互換モードを持つ。既定の `v2` は K64 のバグを直した動作、`PYSAD_COMPAT=k64` (または `pysad.compat.set_mode('k64')`) は K64 (gs) と同じ動作。
> 表の「pysad」の欄は、v2 で直したものを「v2 で修正 (k64 モードは再現)」の形で書く。「再現」と書いたものは k64 モードの動作で、v2 では直してあるものがある (欄の文を参照)。
> 一覧は [`28_v2_vs_k64.md`](28_v2_vs_k64.md) (v2 と k64 の違いの一覧)。B72〜B159 は作業の記録 (`history/v2_changes_*.md`、`history/v2next_*.md`) の「新しく見つけたもの」を採番したもの。B160・B161 は `history/v23_T1.md` §6、`history/v23_U1.md`。
> pysad 自身の不具合は K64 のバグではないのでここには入れない (v2 の要判断の一覧は `docs/history/v2_changes_all.md` の (d))。
> 確証の度合い: 「確定」はソースの読みと SAD の実行の両方で確認、「ソース」はソースの読みのみ、「実測」は実行のみ (原因未調査)。

## 0. 一覧 (B 番号順)

重要度: 高 = 結果が変わる・落ちる、中 = 特定条件で結果が変わる、低 = 表示・性能。

この表は 1 行に要点だけを書く。題名の末尾に〔詳細〕と書いた番号は、根拠の数値・確かめた条件・実装の関数名・試験名を、B 番号ごとの詳細の項 (見出し「### B 番号」。B01〜B19 は §1〜§3、B20 以降は §4 に番号順) に書いてある。詳細の項には、表で縮めた欄の全文を書く (表にそのまま残した欄は繰り返さない)。判断が変わった経緯は [`history/30_sad_bug_report_history.md`](history/30_sad_bug_report_history.md)。

| ID | 題名 | 場所 | 影響 | 重要度 | 確度 | pysad |
|---|---|---|---|---|---|---|
| B01 | MAIN の `TRACK` が SIGSEGV (tinip で r 未設定、MAIN の `EMIT` は何もしない) 〔詳細〕 | trackdlib の tinip、ActTra.f | 落ちる | 高 | 確定 | 古典の意味で実装 |
| B02 | ANGLE=0 かつ K1≠0 かつ K0≠0 の BEND で CALC が SIGSEGV (追跡はこの BEND をドリフトにする。原因は B290) 〔詳細〕 | tbend.f・tbende.f (`tmulti`・`tmulte` の呼び出しの引数: B290) | 落ちる | 高 | 確定 (実行) | 同じ K0・K1・L の MULT と同じ値で計算する (両モード。gs との照合は MULT で行う) |
| B03 | `SetElement` を含むスクリプトの出力をファイルへリダイレクトすると SIGSEGV (pty なら動く) 〔詳細〕 | 未調査 | 落ちる | 高 | 確定 (実行) | pty で参照を取得 |
| B04 | `draw` で core dump 〔詳細〕 | 未調査 (Tk/描画) | 落ちる | 高 | 確定 (実行) | pysad の `DRAW` は matplotlib で描く別の実装 (docs/21 §5)。gs の描画そのものは比べていない |
| B05 | FITP>1 の `GO` で「Run time Environment」から再起動を繰り返す 〔詳細〕 | 未調査 | 落ちる (最終解が取れない) | 高 | 確定 (実行。2026-10 のビルド。今の gs は再起動せず完走し、最小値の手前で止まる: docs/29 D1) | 反復の列は未照合 (最終解は独立な最小化と 5e-8 で一致: docs/03 §9) |
| B06 | RADINT: 全 BEND に「最後に処理した BEND」の L/ANGLE を使う 〔詳細〕 | INTGRL.f (tbendebody の bendib) | I1..I10 などが変わる | 高 | 確定 | v2 で修正 (その BEND 自身の L/ANGLE。k64 モードは再現: `stale_rho`) |
| B07 | RADINT: 6 極ブロックが直前の BEND/QUAD の DL を使う (L=0 の6 極は DL=0.2) 〔詳細〕 | INTGRL.f TCAL | I9, I10 が変わる | 高 | 確定 | v2 で修正 (6 極は自分の L と K2。L=0 は寄与なし。k64 モードは再現) |
| B08 | tsolqur (RAD ON, bz≠0) が最後の粒子の bzp を全粒子に使う 〔詳細〕 | tsolqu.f tsolqur :268-273 | 粒子の並びで結果が変わる | 高 | 確定 | v2 で修正 (粒子ごとの BZ/(1+δ)。k64 モードは再現) |
| B09 | tchge の入口で tbrote 等が回転行列を上書きし、一周行列に回転が入らない 〔詳細〕 | tchge.f :45, :64-68 | 結合・チューンが物理とずれる | 高 | 確定 | v2 で修正 (入口の回転を行列に掛ける。k64 モードは再現) |
| B10 | tdusrn が NaN の anp で npmax=10000 回ループし乱数を大量に消費 〔詳細〕 | drndsr.f :71-111 | 損失粒子の周以後の乱数列がずれる | 高 | 確定 | v2 で修正 (anp が NaN・±Inf なら光子を出さず乱数は 1 個。k64 モードは 10000 回のループを再現) |
| B11 | 4D の CALC が縦方向の Twiss 列 (AZ BZ NZ ZX ZPX ZY ZPY) を作り直さない 〔詳細〕 | tffscalc.f :87-90、qtwiss1 | Twiss[] に古い値が残る | 中 | 確定 | v2 で修正 (縦の列を既定値 AZ=0・BZ=1・他 0 に戻す。k64 モードは再現) |
| B12 | RADINT: 定数が単精度 (`1e27`, `1.E-6`, `0.2`, `2.3026`) で ELOSS が相対 1.15e-8 小さい 〔詳細〕 | INTGRL.f :35, :172, :212, :266 | 数値が 8 桁で変わる | 中 | 確定 | v2 で修正 (倍精度。k64 モードは再現) |
| B13 | RADINT: CAVI の VOLT/HARM/FREQ を合計せず最後のもので上書き 〔詳細〕 | INTGRL.f | 空洞が複数あると誤り | 中 | 確定 | v2 で修正 (VOLT は総和、FREQ・HARM は電圧のある最初の空洞。k64 モードは再現) |
| B14 | tsolqum の z の dv 項が tsolqu と違う (dv に 0.25 が掛かる) 〔詳細〕 | tsolqu.f :86-88 と :250 | δ=1e-3 で 1 周 5e-10 | 中 | 確定 (実測 6.7e-10) | v2 で修正 (tsolqu と同じ −dv·aln0。k64 モードは再現) |
| B15 | `UnstableLevel` が綴りの誤り (文字数 14) で常に 0 〔詳細〕 | tffscalc.f :58 | 不安定レベルが読めない | 中 | 確定 | v2 で修正 (不安定な点の数 nstab。k64 モードは 0) |
| B16 | CalculateOptics の stabz と idim=3 の stab/trace が未初期化 〔詳細〕 | tfoptics.f → qcell1 の `optstat` | 戻り値が不定 | 中 | 確定 (実行) | v2 で修正 (idim=3 は tracez = 2cos(μz) と stabz、idim=2 は stabz=1・tracez=0。k64 モードは 1 と 0) |
| B17 | gfortran の MAX/MIN が NaN を無視する前提のコード (tradkfn、asinz、fuzz) 〔詳細〕 | photons.f、tbend.f、tffsmatch.f :255-289 | NaN の扱いが箇所ごとに違う | 中 | 確定 | 再現 (乱数の消費だけ v2 で NaN を明示的に扱う: B10。asinz・gfloor・sqrt1 は変更なし) |
| B18 | PolynomialFit が平均 0 (xa=0) のとき xl=1 になり次数補正が壊れる 〔詳細〕 | Packages/Fit.n :37-56 | 係数が誤る | 中 | 確定 | v2 で修正 (平均 0 のデータの係数。k64 モードは K64 の値。平均が 0 でないデータは両モード同じ) |
| B19 | qdmdia の label 1300 で dr4 が未設定 〔詳細〕 | qdmdia.f | 縮退分岐の微分が不定 | 中 | ソース | dr4=0 にした |
| B20 | `Level[{1,{2,{3}}},{-1}]` が `{1,3}` を返す 〔詳細〕 | SADScript の Level | リスト操作の結果が誤り | 低 | 実測 | 再現せず |
| B21 | tcod の rfsw=.false. 枝の `trs(:,5:6)=0` と実測 (z を閉じる δ) が合わない 〔詳細〕 | tcod.f | RFSW/RADCOD OFF の δ | 低〜中 | 実測 (原因未調査) | 近似 (v2 でも変更なし。z が閉じる δ を 1e-15 まで解く) |
| B22 | MON/MCOD/TCOD が何もせず、`MON 0 0 0 0 PM*` が "Missing value for PM*" 〔詳細〕 | FFS コマンド表 (K64 の tffsa.f に MON・MCOD・TCOD のコマンドは無い。ソースで確認 2026-11-16) | 補正スクリプトが止まる | 低〜中 | 実測 + ソース | v2 は「K64 に無いコマンド」と警告して文全体を読み飛ばす (定義はしない。k64 モードは K64 と同じ) |
| B23 | Extended Twiss の EPX の欄に EY が出る 〔詳細〕 | temit.f :1010-1017 | 表示のみ | 低 | 確定 | 再現 |
| B24 | `LINE["LENGTH","$$$"]` が narg エラー 〔詳細〕 | LINE[] の引数処理 | 位置が取れない | 低 | 実測 | v2 でも値は返さず、エラーに位置の取り方 (`LINE["POSITION",loc]`・`LINE["LENG",loc]`・`LINE["S",loc]`) の案内を足した (k64 モードは再現) |
| B25 | TrackParticles の POL ON 列順がソース内で自己矛盾 〔詳細〕 | tftrack.f :344 と :502 | 文書・メッセージの不整合 | 低 | ソース | 実コードの列順 (コメント側) で対応 (POL ON の TrackParticles は 9〜11 列) |
| B26 | `ORG` の引数が式として読まれ `ORG B3 1.5 -2.5 ...` が `1.5-2.5` になる 〔詳細〕 | tffsa.f ORG、getvad | 負数の書き方で値が変わる | 低 | 確定 | v2 で修正 (空白で区切った `-2.5` は別の値。k64 モードは K64 と同じ) |
| B27 | SeedRandom[] の表示と seed の末尾桁の丸め 〔詳細〕 | 表示ルーチン | 表示のみ | 低 | 実測 (調査浅い) | 符号なし表示に修正 |
| B28 | 未初期化変数の値が出力に出る (EMIT 報告の Closed orbit Entrance、MAIN TRACK の l_track) 〔詳細〕 | temit.f、tracka.f | 表示のゴミ | 低 | 実測 | 再現せず |
| B29 | QUAD に RAD=1 を書くと COD・エミッタンスが 0 になる 〔詳細〕 | tturn.f:360、tsol.f:677、tturne.f:572 (`krad = (RAD_QUAD == 0) .and. al /= 0`) | 結果が変わる。**バグではなく仕様** (RAD=1 はその要素の放射を止める。tturn.f:360 ほか) | 仕様 | 確定 (ソース) | 仕様どおり (DampingRate などで切り分ける) |
| B30 | MAIN の `OFF RFSW` (`$RFSW$`) が FFS の RFSW に届かない (他の RAD/FLUC/COD/RADCOD/INTRA は届く) 〔詳細〕 | track.f :107, :149 (`rfsw=.true.` で tffs を呼ぶ) | `OFF RFSW` を書いても空洞が効く。FFS 入口の表の RFSW 列は MAIN の値で FFS の値と違う | 中 | 確定 (実測 + ソース) | v2 で修正 (MAIN の `OFF RFSW`・`ON RFSW` が FFS に届く。FFS の中の RFSW・NORFSW が後から優先。k64 モードは再現: `main_flags`) |
| B31 | 光学の wake (WAKEOPT) で、縦と横の表の片方しかない要素があると SIGSEGV 〔詳細〕 | tffswake.f:102 | 落ちる | 高 | 確定 (gdb 相当: addr2line、修正して確認) | 直した SAD と同じ動作 |
| B32 | TrackParticles (TRPT、wake) で SOL 領域の始点の SOL にウェイクがあると SIGSEGV 〔詳細〕 | tturn.f:567 (twxiwp) | 落ちる | 高 | 確定 | 直した SAD と同じ動作 |
| B33 | TRPT で、最初の `tapert` の時点で LOSSAMPL の外にいる粒子があると SIGSEGV 〔詳細〕 | tapert.f:184 (`idtypec(l_track)`、l_track=0) | 落ちる | 高 | 確定 | v2 で修正 (最初の tapert で落とす。k64 モードは再現: `TrackRun.l_track0`) |
| B34 | BEAMBEAM の傾き回転 (tilt) が cost=sin(傾き角)、sint=傾き角を使う (bbinit は xangle(6)=sin、(7)=cos を書く) | bbstrhl.f:beambeam (sint=colb%xangle(5)、cost=colb%xangle(6)) | 強ビームに x-y 結合があると座標がほぼ 0 に潰れる | 高 | 確定 (gs で再現) | v2 で修正 ((cos t, sin t) の回転。k64 モードは再現) |
| B35 | TRPT で SOL 領域 (SOL BOUND=1 の間) に SEXT・COORD・BEAMBEAM など対応外の要素があると SIGSEGV (本来はメッセージを出して無視する分岐) 〔詳細〕 | tsol.f:798 (case default 付近) | 落ちる | 中 | 確定 (デバッグビルドで特定、メッセージの write を消しても落ちる。原因は未特定) | v2 は `SolRegionError`、k64 は NotImplementedError。SEXT・OCT・DECA・DODECA は両モードで MULT として追う (docs/17 §3) |
| B36 | L≠0 の TCAVI を含むリングの Emittance[] で EnergyLossU0 が NaN、縦チューン 0、エミッタンスが桁違い (K0=0 でも。ドリフトなら正常) | ttcave.f (キックの後のドリフト `tdrife0` に渡す放射の長さが 0 で、`tradke` が長さ 0 で呼ばれる) | 結果が壊れる | 中 | 確定 (gs で再現。この 1 行を直した gs は有限の値を返す) | 変更なし (L=0 は gs と一致。L≠0 は、K64 を直した gs と k64 モードが U0 1e-10・εx ほか 1e-9 以内で一致: §7) |
| B37 | K64 の誤りではない (キーワードの名前の取り違え): UND の磁場のキーワードは `B0X`・`B0Y` [T] で、gs で磁場が働く。`FBX` `FBY` `BX` `BY` は Undefined keyword 〔詳細〕 | initb1.f (名前表の `B0X`・`B0Y`) | なし (名前を取り違えやすい) | — | gs で確認 (磁場が働くこと) | 両モードで `B0X`・`B0Y` を受ける。v2 は `FBX`・`FBY` も同じ意味で受け、磁場つきの UND が CALC・Emittance[]・EMIT・放射に入る |
| B38 | PHSROT 要素は動作しない: phsinit の行列がどんな入力でもすべて 0 になり、追跡で粒子の座標が 0 になる。位相のキーワードの名前は `PSIX`・`PSIY`・`PSIZ` (`PX`・`PY`・`PZ` では指定できない) 〔詳細〕 | phsrot.f (phsinit、phsrot)、initb1.f (kwPX 等) | 機能が使えない | 低 | 確定 (gs で再現、行列の原因は未特定) | v2 で意図された写像を実装 (追跡・CALC・Emittance[]。位相は `PSIX`・`PSIY`・`PSIZ`。`PX`・`PY`・`PZ` も受ける)。k64 モードは追跡が NotImplementedError、Twiss・Emittance[] は恒等 |
| B39 | tradke (ソレノイド内、bzh≠0) の dbeam(8) (px・py の共分散) の式の beam(10) は、beam(9) の誤記に見える 〔詳細〕 | photons.f tradke | SOL 領域内の放射のビーム行列 (px-py 結合) | 低 (bzh=0 では効かない) | 疑い (beam(9) に直しても Emittance[] の ε は全桁同じで、試験では区別できない) | v2 で修正 (B12 − B34 + b·B13。k64 モードは K64 の式: `perfkern.tradke_db`) |
| B40 | DELCOR (tcorr.f) が MARK に DX・DY の一つ手前の添字 (DETR・DPX) を書く。CAVI も書く先と読む先の添字が食い違う 〔詳細〕 | tcorr.f | MARK への DELCOR は初期条件の DETR・DPX を変える (DX・DY は変わらない)。CAVI は不定 | 低 | 確定 (MARK は gs で再現、CAVI は読みのみ)。CAVI の枝の符号は観測できない | v2 で修正 (MARK・CAVI も DX・DY に書く)。k64 モードは再現 (MARK は DETR・DPX の欄、CAVI は HARM・PHI) |
| B41 | ttinit.f (MEASURE の初期分布) が、軌道の揺らぎ JDX..JDPY (添字 34..37) を添字 26..29 (ZPX ZY ZPY DP) から読む 〔詳細〕 | ttinit.f | MEASURE の初期の py の揺らぎが DP·tgauss になり、乱数も 4 回余分に消費する | 低 | 確定 (読解。MEASURE が出力しないため gs では未確認) | v2 で MEASURE を実装し、JDX JDPX JDY JDPY を読む (gs では確認できない)。k64 モードは MEASURE を無視 |
| B42 | `MEASURE` は先頭の要素 (入口の MARK) の位置でだけ出力し、それ以外は無出力。`TRCOD` は SIGSEGV (gs の 10-19 ビルド。B151) 〔詳細〕 | trcoda.f / trackb.f | TRCOD・MEASURE の参照が取れない | 低 | 確定 (gs で再現) | v2 で MEASURE・TRCOD・LOGMEASURE・MAIN の `TRACK TURNS=-1` を実装 (gs との比較は無い)。k64 は先頭の位置だけ gs と同じ統計 (4 桁) で実装 |
| B43 | `Hypergeometric2F1[.5,.5,1,.99]` が 2.348414 (真値 2.352716)。`BesselJ[.5,30.]` が -.143924709693 (真値 -.143929653370)。級数・漸近展開の打ち切りが粗い | gamma.f / hg.f (hgrr, cbesj = confhg0) | 引数が 1 に近い 2F1、x が大きい Bessel で相対 1e-3〜3e-5 の誤差 | 低 | 確定 (gs で再現) | pysad は scipy の値 (真値) を返す (モードによらない) |
| B44 | `ExpIntegralEi[1.5]` が複素数 `.164-2.985 I` (真値 3.3013)、`Ei[-1.5]` が -2.0089 (真値 -.1000)、`Ei[.3]` が `-.166-1.417 I` (真値 -.3027)。D.n の式が HypergeometricU の負引数 (NaN 経路) に依存 | Packages/D.n:ExpIntegralEi | Ei が全域で誤り。LogIntegral は別式で正しい | 中 | 確定 (gs で再現) | pysad は真値 (実数。モードによらない) |
| B45 | `HermiteH[3,.7]` が NaN (整数 n で Gamma[(1-n)/2] が極)。`LegendreP[3,1,.4]`・`LegendreP[2,2,.3]` が NaN (Hypergeometric2F1Regularized の 1-m が非正整数)。`Binomial[-3,2]` が NaN | Packages/D.n | 整数次数で NaN | 中 | 確定 (gs で再現) | pysad は真値 (モードによらない)。LegendreP の奇数 m の符号の誤り (pysad 自身) も v2 で直した |
| B46 | `HypergeometricU[1,2,.5]` が INF (真値 2)、`BesselY[0,.1]` が NaN (真値 -1.5342)、`BesselK[1.5,.7]` が INF。`BesselJ[-1,1.5]`・`BesselY[1,2.5]`・`BesselJZero[0,1]` は gs が応答しない (無限ループ) | gamma.f (chgu, cbesy, cbesk, confhg0) | 整数次数 (b が整数の U、cbesy の n 整数での 0/0) | 中 | 確定 (gs で再現。応答しないのは 20 秒で打ち切り) | pysad は真値 (モードによらない) |
| B47 | `InverseErf` は Newton の係数に sqrt(pi/2) を使い (正しくは sqrt(pi)/2)、`df^2 <= no*f1^2*eps` で止めるため、真値から相対 1e-8 ずれる (`InverseErf[.3]` = .272462711811、真値 .272462714727)。FitGaussian の出力 (σ の 8 桁目) に出る | gamma.f:inverseerf | 8 桁以降の誤差 | 低 | 確定 (gs で再現) | v2 は真値 (`InverseErf[.3]` = .2724627147)。k64 モードは K64 の値 (`specfn.inverseerf`) |
| B48 | `FixedPointList` は gs で未評価のまま返る (autoload の表に `FixedPoinstList` と綴り違い (Misc.n の SetAttributes と init.n)) | Packages/init.n:597、Misc.n:23 | FixedPointList が使えない | 低 | 確定 (gs で再現) | pysad は Misc.n の定義どおり動かす (モードによらない) |
| B49 | `RadiationField` が gs (この K64 ビルド) で SIGSEGV (どの引数でも。tlcalc の `loc_sad(ktfaddr(ka)-3,dl)` が不正な番地を指すとみられる)。RadiationSpectrum は動く | tlinit.f:tlcalc | RadiationField の参照が取れない | 低 | 確定 (gs で再現) | pysad はソースどおりに翻訳 (`radfield.py`)。等速運動の電荷の速度場と相対 6e-3 で一致を確認。`tlcalc` のこの 1 行を直した gs とは、ドリフトだけの軌道の 1 例で 1e-6 (docs/18 §5.1 の 6) |
| B50 | `FileByteCount` は `wc -l` (行数) を返す (14 バイトの 2 行のファイルで 2)。FileSystem.n のファイル操作 (CopyFile RenameFile DeleteFile …) は gs のこの環境 (WSL の /mnt/c) で失敗が多い | Packages/FileSystem.n | バイト数が取れない | 低 | 確定 (gs で再現) | pysad は Python の os・shutil で動かし、FileByteCount はバイト数 (`fileops.py`) |
| B51 | `RenumberElement[name,{n1,..}]` が gs (この K64 ビルド) で SIGSEGV (tfrenumber_element)。参照が取れない | tfrenumber_element.f | RenumberElement が使えない | 低 | 確定 (gs で再現) | pysad はソースどおりに翻訳 (`ffscmd.fn_renumber_element`。NAME.n の番号の付け替え、足りない分は最大から続ける) |
| B52 | `Fit[data,fun,{x1,x2},...]` (ベクトルの独立変数。data の行は {{x1,x2},y}) が、式を `Function[{v},fun]@@x$[[k]]` で呼ぶ際に General::narg を出し、最小二乗解にならない値を返す (例: ChiSquare 1.1519 に対し真の最小は .9320) | Packages/Fit.n | ベクトル独立変数の Fit が使えない | 低 | 確定 (gs で再現) | pysad は正しい最小二乗解 (モードによらない) |
| B53 | `BesselJ`・`BesselK`・`BesselY` が x が大きいと不正確 (BesselJ[0,33.] が相対 3e-3)。引数が大きい Fresnel・Airy (`FresnelS[6.1]` など) は桁落ちでデタラメ 〔詳細〕 | gamma.f (cbesj = confhg0 の級数)、D.n (FresnelS/C は HypergeometricPFQ) | 引数が x≳6 (Fresnel・Airy)、x≳12 (Bessel) の値が使えない | 中 | 確定 (gs で再現) | pysad は scipy の値 (真値。モードによらない) |
| B54 | `ExpIntegralEi[x]` は x<0 でも誤り (Ei[-0.1] = -2.2265、真値 -1.8229。B44 の続き)。`PolyLog[n,z]` は gs が複素数 (虚部 1e-15 の雑音つき) を返す | Packages/D.n |  | 低 | 確定 (gs で再現) | pysad は真値 (実数。モードによらない)。非整数次の PolyLog の大きい \|z\| の精度も v2 で改善 |
| B55 | POL の平衡偏極度 `Polarization` / `Polarizations` が NaN になる (`spintrm` の exp と cerfc の積の桁あふれ)。結合も垂直の曲げも無いリングは有限の値を返す 〔詳細〕 | photons.f:spintrm (cexp1・cerfc)、gamma.f:cerfc | 偏極度が使えない (PolarizationTime=1/ΣT 式は有限で正しい) | 中 | NaN は確定 (gs で再現)。原因は推定 | v2 で修正 (Faddeeva 関数。平衡偏極度は線形のスピン軌道結合の脱偏極率から求める)。k64 モードは K64 の式のまま (NaN も写す) |
| B56 | `tbrote` の srot 更新が do concurrent の中で行を逐次更新し、rr·srot の行列積にならない。`serot`・`tradke` の末尾にも同じ型の更新がある 〔詳細〕 | tchge.f:197、photons.f:850、1614 | 偏向磁石のずれ (DX・DZ・DROTATE・CHI2) で POL の結果がずれる可能性 | 低 | ソースの読み + gs で確認 (tbrote: 1 周のスピンの回転行列が直交しない) | v2 で修正 ((I+rr)·srot。k64 モードは再現) |
| B57 | `tradke` の `call tadddsg(dsg,srot,dgx,dgy,dgx,dbeam)` は dgz の引数に dgx を渡す (photons.f:1589)。dsg は `spequ` (使われない旧ルーチン) でしか読まれないので結果に影響はない | photons.f:1589 | なし | 低 | ソースの読み | pysad は dsg を持たない |
| B58 | `tbendebody`・`tbendebody0` の `bsir0` の更新で、`bsi2` の項 (偏向磁石の出口の bsi の補正とみられる) が常に捨てられる 〔詳細〕 | tbende.f:215・313、535-537 | 縦のオフセットがある偏向磁石の POL で出口側の bsi が入らない (Emittance[] の SpinTune が gs の追跡と 3.8e-4 違う例) | 中 | ソースの読み + gs の追跡との比較 | v2 で修正 (入口で +(y/ρ + k x y)、出口で −。スピン軌道結合にも入れる。追跡の tbendi も同じ)。k64 モードは K64 と同じ (出口の項を捨てる) |
| B59 | `CSRSetupOY` (tfcsroysetup) が dpjn を zjn と同じ記憶域に割り当て、返す zj が dp の値になり、dpj は 0 のまま。`csrfindc` は常に 0 を返す (未使用) 〔詳細〕 | csroy.f:tfcsroysetup (kazjn, dpjn)、csrfindc | CSROY の行列が使えない | 中 | ソースの読みと gs の出力 (dpj の和が 0、zj の値が p のスケール) | v2 で修正 (zj は位置、dpj は運動量。点が無ければ失敗)。k64 モードは K64 と同じ (zj に p を入れ、dpj は 0) |
| B60 | `CSROYMatrix` に `CSRSetupOY` の出力を渡すと General::wrongtype を返す (zj の実数リストの頭 (head) が上書きされる。手で作った入力なら動く) 〔詳細〕 | csroy.f:tfcsroysetup・tfcsroymat | `CSRSetupOY` の出力から `CSROYMatrix` を作れない。`OYStability`・`OYScan` は gs で完走しない | 低 | 確定 (gs で再現し、原因を特定) | pysad の `CSROYMatrix` は両モードで動く (gs の wrongtype は再現しない: 要判断)。手で作った入力の行列は gs と相対 4e-20 で一致 |
| B61 | `FindRoot` に複素の初期値を与えると壊れた結果になる (実数の初期値なら正常) 〔詳細〕 | tffindroot.f:tfsetupvars (352-435) | 複素の根が求まらない | 低 | 確定 (gs で再現、2026-11-17。原因の特定はソースの読みのみ) | v2 は複素の初期値を複素の Newton 法で解く。k64 モードは TypeError (gs の壊れた値は再現しない。実数の初期値は両モードとも gs と一致) |
| B62 | `DELCOR` (tvcorr) の corlength≠0 の枝が `cv(n)` を設定せず、2 回目以降の DELCOR で値が数 % 変わる。CAVI への DELCOR は DX・DY でなく HARM・PHI に書く 〔詳細〕 | tvcorr.f:22-29、tcorr.f:83-102 | 2 回目以降の corlength≠0 の DELCOR が再現できない。CAVI は DX・DY が変わらず HARM・PHI が変わる | 中 (CAVI)・低 (`cv(n)`) | 確定 (gs で再現。`cv(n)` の原因はソースの読みと gs の実測) | v2 で修正 (cv(n) を対称に置く。CAVI は DX・DY)。k64 モードは再現 |
| B63 | SOL (BOUND≠0) の長さが周長に入らない。SOL に GEO=1 がないと S 座標が途切れて周長がさらに狂う 〔詳細〕 | 周長の計算 (場所は未調査) | 周回周波数・運動量圧縮・偏極時間が SOL の長さの分だけずれる | 中 | 確定 (gs で確認: PLANAR + SOL で、SOL を除いた周長 45.6 のときと偏極時間が 15 桁一致)。意図か誤りかは未判定 | バグではないと判断 (SOL に L のキーワードは無い: SADHelp)。pysad は SOL の L を軌道・光学・S 座標・周長に入れない (gs と同じ。モードによらない) |
| B64 | `tmulke` (CALC・Emittance[] の MULT) の `bsir0` の更新が、L=0 の枝で抜け、スライスの枝では `merge` により m≥2 で 0 に戻る (全スライスの積算にならないように見える) 〔詳細〕 | tmulte.f:6-43 (tmulke) | 縦オフセットのある MULT の POL で bsi の更新が抜ける可能性 | 低 | 疑い (ソースの読みのみ。gs の試験リングでは効かず、差が出る例が無い) | v2 で修正 (ψ = Im Σ k_n z^(n+1)/(n+1)! を入口で足し出口で引く。四極は k x y。POL のときは分割を細かくする)。k64 モードは K64 のとおり |
| B65 | RADLIGHT: `TrackParticles` の軌道 {t,x,y,z} に横方向の座標が入らず、BEND で向きが変わらず、BEND と曲げのある MULT の中は記録しない 〔詳細〕 | tlinit.f (tlinit / tlstore / tlresult) | RadiationField の入力が進行方向の点だけになり、BEND を含む実リングでは意味のある場にならない | 中 | 確定 (gs と差 0 で再現)。意図か誤りかは未判定 | v2 で修正 (軌道に横の座標が入り、BEND は円弧、BEND の中も `RADLIGHTDIV` 点記録)。k64 モードは再現 |
| B66 | 旧式の `WAKE` コマンドは `tfwake.f` を呼ばず `WAKECOMMAND[]` (init.n の AutoLoad) を評価する。`Packages/WAKECOMMAND.n` は配布に無く、fileopen のエラーを出して行の残りを捨てる 〔詳細〕 | tffsa.f:976 (docs の旧記述は 972)、init.n:696 | WAKE コマンドが使えない (tfwake.f は死んだコード) | 低 | 確定 (gs で再現) | v2 は旧式の `WAKE L|T 要素 s1 w1 … ENDWAKE` を WakeFunction の表として登録 (CAVI だけ。行をまたいで書ける)。k64 モードは登録しない (K64 のまま使えない) |
| B67 | `MOMENTUM` の初期値が 30 GeV (`RsetGL('MOMENTUM',30.d9)`)。MOMENTUM を設定しないスクリプトの追跡・Emittance[] が 30 GeV で計算される 〔詳細〕 | initb1.f:1698 | MOMENTUM の書き忘れに気づきにくい | 低 | 確定 (ソースと gs)。仕様の可能性が高く「癖」 (docs/29 A43) | 再現 (既定 30e9)。v2 は MOMENTUM を設定しないまま運動量を使う計算に入ると 1 度だけ警告 (値は変えない。k64 モードは警告なし) |
| B68 | SOL (BZ≠0) 領域内の四極 + RAD の追跡で、現在の gs (2026-10-19 ビルド) が、保存した参照 (`bench_level9`、10-14 の gs) と別の値を返す。NORAD は一致 〔詳細〕 | tsol 系 (ソースのどこかは未特定) | 同じ入力で gs のビルドにより RAD の追跡結果が変わる (現在の gs は、RAD ON・BZ≠0 の領域内の四極の本体が恒等) | 中 | 現象は確定 (現在の gs で再現。gdb でも確かめた)。原因 (ソースの箇所) は未特定 | k64 は現在の gs (放射つきの四極の本体が恒等) を再現する (座標 2e-12。回帰の bench_level9 の基準も現在の gs)。v2 は四極が効く (docs/17 §5.4) |
| B69 | 取り下げ (K64 の誤りではない): SOL 領域 (BOUND≠0 の間) 内の直線の BEND (ANGLE か K0 付き) の偏向を gs がほぼ無視するように見えた件 〔詳細〕 | tsol.f、tpara (領域内の BEND への K0/ANGLE の入り方は未調査) | SOL 領域内の BEND の追跡 | 低 | 取り下げ (元は疑い) | 領域内の BEND の曲がりは設計軌道に入り、出口の SOL の座標変換が吸収する。k64 は gs と合う (EMITX 2e-10)。v2 は一様な双極磁場 (docs/17 §5.4) |
| B70 | `MessageName[f,"usage"]` (関数形) は f を無視して `Undefined MessageName General::"usage"` になる。`f::usage` の形は SAD の MessageName.n の表を引いて本文を返す 〔詳細〕 | MessageName の処理 (未調査) | 関数形の MessageName が使えない | 低 | 実測 (gs で確認、原因は未調査) | v2 は関数形が f の本文を返す (無ければ `General::tag`)。`f::usage` の形は一致 (モードによらない) |
| B71 | 組み込みの `For[ini,cond,incr,body]` は本体 (4 番目の引数) を実行せず、3 番目 (incr) だけを繰り返す。3 引数の `For` は未評価のまま 〔詳細〕 | `Packages/functions.n:34` (読み込み時の名前解決と思われるが原因は未特定) | `For` の本体が動かない (`Do`・`While` は正常) | 低 | 実測 (gs で確認。`local/wake/` の f1〜f5 相当) | v2 は定義どおり本体を実行する (Break・Continue も効く)。3 引数は本体なしのループ。k64 モードは gs と同じ (本体を実行せず、3 引数は未評価) |
| B72 | RADINT の `QUANTUM LIFETIME(hours)` が exp(2.3026·τ[秒]) で、時間への換算になっていない | INTGRL.f (RADINT の出力) | 量子寿命の表示値が桁違い | 中 | ソースの読み + 解析式 (τq = τE/2·exp(ξ)/ξ。gs での照合は記録に無い) | v2 で修正 (τ[秒]/3600。k64 モードは再現) |
| B73 | RADINT の `LINEAR CHROMATICITY` が −I9/4π (磁石の中だけの ∮γ ds で、色収差にならない。例: −2.36、実際は −7.30) | INTGRL.f (RADINT の出力) | GX・GY (クロマティシティ) の値 | 中 | ソースの読み + 運動量を ±1e-4 ずらした CALC のチューンの差分と 2e-5 で一致 (gs での照合は記録に無い) | v2 で修正 (運動量をずらした光学のチューンの差分 dν/dδ。6 極・偏向の寄与を含む。k64 モードは再現) |
| B74 | RADINT は MULT・SOL を黙って無視する。BEND の K0 も無視する (ANGLE だけ。仕様かもしれない) | INTGRL.f | MULT・SOL のあるリングの積分値に入らない (表示も出ない) | 低 | ソースの読み (K0 は仕様の可能性が残る) | v2 は場のある MULT・SOL があれば「入っていない」と表示する (積分には入れない。k64 モードは表示なし)。BEND の K0 は K64 のまま入れない |
| B75 | Emittance[]・EMIT (tradke) と追跡 (tradk) は、偏向磁石の端の角の蹴りを偏向角に入れるが場の中の行路を変えず、I4 の端の項が 2 倍になる 〔詳細〕 | tradke・tradk (放射の刻み)。RADINT (INTGRL.f) は正しい | 端の角のある偏向磁石のリングで Jx・εx・σδ が誤る (矩形磁石の例: Jx = 1.097、正しくは 1.006)。K64 の中で EMIT と RADINT が食い違う | 高 | 確定 (gs で再現。厳密な幾何 + Robinson の式と RADINT が一致) | v2 で修正 (端の角のある面で行路 al1 を x·tan(e) だけ短くする。k64 モードは再現) |
| B76 | 追跡の tbendi (K1≠0 の BEND。ANGLE≠0・K1≠0 の MULT も同じルーチンを通る) は、放射で運動量が変わっても曲率半径 rhoe を入口の値のままにする | tbendi (追跡) | 減衰の和 Jx+Jy+Je が 4 にならない (K1=0.1 で 4.05、Jx=0.7385。正しくは Jx=0.6875)。偏向磁石がすべて K1 ≠ 0 の ASTRID2 (0.58 GeV) では、追跡の 1 周の写像から出した水平の減衰が Emittance[] の 0.727 倍 (Jx = 1.000。正しくは 1.375)、和が 3.62。**量子励起 (FLUC ON) では、磁石の中で出た光子が横の運動を励起しない** (光子が磁石の出口で出たのと同じになる): 偏向磁石 1 台 (ASTRID2、0.58 GeV、30°、K1 = −1.43) の出口の ⟨x²⟩・⟨x px⟩・⟨px²⟩ が正しい値 (閉じた式) の 1e-5 倍以下、⟨x δ⟩・⟨px δ⟩ が 0.003・0.002 倍。リング 1 周では、共分散が Emittance[] の励起の行列と 9〜31% 違い (⟨x²⟩ +9%、⟨x px⟩ +31%、⟨px²⟩ +12%、⟨x δ⟩ −15%、⟨z²⟩ −14%)、水平のモードの不変量の 1 周あたりの増加が 11% 大きい。減衰と合わせると、**K64 の追跡 (RAD・FLUC ON) で作る平衡の水平エミッタンスは、ASTRID2 で 1.53 倍になる** (励起の比 / 減衰の比の計算値。追跡を平衡まで回してはいない)。3 GeV・周長 603 m の低エミッタンスのリング (K1 ≠ 0 の偏向磁石が偏向角の 41%) では、水平の減衰が 0.953 倍で、平衡の水平エミッタンスが 1.054 倍。ANGLE≠0 の MULT は、外側の分割ごとに rhoe を作り直すので、ずれは小さい (ASTRID2 の偏向磁石を同じ L・ANGLE・K1 の MULT に置き換えた例で、水平の減衰が 0.995 倍)。K1 = 0 の偏向磁石には無い (PF の 1 周の追跡は Emittance[] と ±0.3%。物理ガイド 13 章 §6.4) | 中 | ソースの読み + 解析式 (Jx = 0.68762) と RADINT・Emittance[]。**減衰の gs での照合** (2026-12-04): 受け取ったままの gs で 13 粒子を 1 周追跡して作ったヤコビアンの固有値から、水平の減衰 5.315e-6 (pysad の k64 の追跡 5.314e-6、Emittance[] 7.310e-6)、和 1.9269e-5 (2U0/E0 = 2.1264e-5)。量子励起の分は、受け取ったままの gs の 1 周の追跡 (20 万粒子) の共分散が、pysad の k64 の追跡と −3〜+2% (統計の範囲) で合い、Emittance[] の励起の行列とは同じだけ違うことを確かめた (2026-12-04)。試験 `test_v2_bend_quantum_excitation_matrix.py`、確認スクリプト `physics_guide/scripts/rad_08_bend_excitation_matrix_closed_form.py`・`rad_10_one_turn_excitation_tracking_vs_emit.py`・`rad_13_tracking_damping_rates_vs_emit.py`。**K64 の側の修正 (放射の直後に `rhoe=rhob*(1.d0+dp)` の 1 行) を当てた gs での確認** (2026-12-04。ASTRID2): 水平の減衰が Emittance[] の 0.727 倍 → 1.00005 倍、分配数の和 3.62 → 4.0000 (MULT に置き換えた例は 0.9953 → 1.00005)、FLUC の 1 周の共分散 / 励起の行列が 0.86〜1.33 → 0.99〜1.02 (20 万粒子)、放射なしの追跡は全行同じ。main trunk の `tbendi.f` は刻みごとに rhoe を作り直していて、この問題は無い (読み) | v2 で修正 (スライスごとの放射のあとに rhoe = rhob·(1+δ) を更新。k64 モードは再現) |
| B77 | Emittance[] の MomentumCompaction: RFSW OFF は入口の分散の項 Σ R5j η_j が抜け (FODO の例で 3.4% 大きい)、RFSW ON は μ²/12 だけ大きい (0.25%) 〔詳細〕 | Emittance[] (temit 系) | MomentumCompaction・BucketHeight・BunchLength・νs (√α に比例) | 中 | 確定 (独立な I1/C と 2e-4 で一致。K64 の値は pysad の k64 モードで gs と合う) | v2 で修正 (RFSW OFF は −(R56 + Σ R5j η_j)/C、RFSW ON は 4 sin²(μ/2)。k64 モードは再現) |
| B78 | undulator.f は陰的な刻みの右辺 `fgx=dpds*(ff*fx+gg*gx)`・`fgy=dpds*(ff*fy+gg*gy)` で、すでに dpds を掛けた fx・gx・fy・gy にもう一度 dpds を掛ける 〔詳細〕 | undulator.f | 磁場 (`B0X`・`B0Y`) つきの UND で、軸外の粒子の収束力が刻み幅に比例して弱くなる (gs で確認)。軸上の粒子の軌道には効かない | 中 | 確定 (gs で再現。dpds を 1 回にした式は解析式と一致) | v2 で修正 (磁場つきのカーネル `und.und_seg1` は 1 回だけ掛ける)。k64 モードは磁場つきでも直訳で、gs と同じ |
| B79 | phsrot.f の拡散の乱数は v = U·√λ (ベクトル) を成分ごとに正規乱数へ掛けてから N を掛ける。U が対角でないと共分散が N B Nᵀ にならない | phsrot.f | PHSROT の拡散 (RAD かつ FLUC) の共分散。K64 では PHSROT が動かない (B38) ので現状は効かない | 低 | ソースの読み (gs では PHSROT が動かず確認できない) | v2 で修正 (N U (√λ ⊙ ξ))。k64 モードは PHSROT が動かない (K64 のまま) |
| B80 | ソレノイド + 双極の中の放射 (tradk) は 1 刻みの前後の向きの変化 (弦) から損失を出すので、らせんの回転角 bz·L が大きいと小さく出る (相対 (bz·L)²/12。bz·L = 1 で 8%) 〔詳細〕 | tdrift.f (tradk) | SOL 領域内の BEND・MULT の放射損失。K64 では領域内の BEND の偏向が効かない (B69) ので現状は見えにくい | 低 | ソースの読み + 解析式 (gs での照合は記録に無い) | v2 で修正 (領域内の BEND・MULT は bz·L/ndiv ≤ 0.02 に刻む)。k64 モードは K64 の刻みのまま |
| B81 | スピン追跡 sprot の縦磁場: bsi = bz·al を p0 で規格化したまま z 軸の向きに足す (δ≠0 で 1/(1+δ) 倍にならない、軌道が傾くと B⊥ に二重に入る、双極 + ソレノイドで T-BMT と合わない) 〔詳細〕 | sprot (SOL 領域・UND の中のスピン追跡) | SOL 領域・UND の中のスピンの歳差 (POL + RAD の追跡) | 中 | ソースの読み + Thomas-BMT の数値積分 (gs での照合は記録に無い) | v2 で修正 (SOL 領域と UND では ∫B∥dl/(Bρ) を運動量の向きに置く)。k64 モードは再現。Emittance[]・EMIT の側は B130 |
| B82 | 領域内の四極 (RAD) の tsolqur は、bsi を最初のスライスは半分、最後のスライスは半分で上書きするので 1 スライス分足りない。放射の基準の向き pxr0 が正準運動量のままで、最初のスライスに (bz/2)(y, −x) の見かけの偏向が入る | tsolqur (tquad → tsolqur) | 軸上の粒子のスピンの回転が半分 ((1+a) bz L の 1/2)、軸外の粒子の放射損失が 2.2 倍 | 中 | ソースの読み + 解析式・MULT の放射の式との比較 (gs での照合は記録に無い) | v2 で修正 (スライスごとに bz·aln/(1+δ)、放射の基準は力学的運動量。高速追跡も。k64 モードは再現) |
| B83 | スピン追跡 sprot の歳差の角が (1+aγ)·2 sin(θ/2) (外積 sin θ を中点の pz ≈ cos(θ/2) で割る)。刻みが粗いと θ²/24 小さい (0.26 rad の BEND を 3 刻みで 3e-4) 〔詳細〕 | sprot (すべての要素の追跡のスピン) | 平面リングの 1 周のスピンの回転角が 2π aγ から 4e-3 rad ずれる | 低 | ソースの読み + 解析式。偏向磁石に `EPS=1E-5` を付けると gs と v2 が 1e-8 で一致 | v2 で修正 (厳密な θ。k64 モードは再現) |
| B84 | tcav.f・tmulti.f の `fw=fw0*(wsn+ws(n-1)*.5d0)` で、空洞が 2 つ以上に分割されると wake の蹴りの合計が (1.5n − 0.5)/n 倍になる 〔詳細〕 | tcav.f、tmulti.f | 空洞・RF つき MULT の wake の大きさ (分割数に依る) | 中 | ソースの読み + 位置によらない wake の表でのエネルギー変化 | v2 で修正 (台形の重み fw0·(ws(n) + ws(n−1))/2。領域の外の空洞・RF つき MULT も。k64 モードは再現) |
| B85 | AUTOPHI の空洞: TRPT でないとき dphis = 0 になり、DZ·w も PHI も効かない。空洞がすべて AUTOPHI だと、実効の RF の傾きが 0 〔詳細〕 | tcav.f、tmulti.f、tcave.f | AUTOPHI のリングの追跡・Emittance[] の RF の傾き (SADHelp に AUTOPHI の説明は無い。意図は未確認) | 低 | ソースの読み (TRPT の場合は gs と全桁一致) | v2 は TRPT のときの形 (phis = 0) にそろえ、追跡・CALC・Emittance[] に AUTOPHI を実装 (k64 モードは NotImplementedError) |
| B86 | tsol.f の trots の入口は z に DZ だけを足し、出口は DZ·(1 − dv) を足す | tsol.f (trots) | 入口の DZ≠0 (GEO が出口側の SOL にあるとき) の z の差 dv·DZ (3 GeV で 1e-13 m 以下) | 低 | ソースの読み (参考。gs では未確認) | v2 は入口・出口とも (1 − dv)。k64 モードは K64 と同じ (入口は DZ、出口は DZ·(1 − dv)。docs/28 §2) |
| B87 | `ttinit.f` の JITTER OFF (QUIET) の重心合わせの基準が、分布の作り方と合わない (px の基準の ax/bx の項。結合 R1..R4 も基準に入っていない) 〔詳細〕 | ttinit.f (MEASURE・TRCOD・MAIN の TRACK TURNS=-1 の初期分布) | DP0≠0 で EX≠0 かつ AX≠0 (または結合あり) のとき、QUIET の重心が設計値からずれる | 低 | ソースの読み + 統計 (gs は MEASURE が無出力で確認できない) | v2 で修正 (分布の作り方と同じ写像で求めた設計の重心に合わせる)。k64 モードでは MEASURE を無視 |
| B88 | TWAKE / LWAKE が ON のとき ttinit.f は pk = 0 (全粒子 z = 0) にする。wake 用の分布はコメントアウトされて残っていない (名残とみる) | ttinit.f | wake ON の MEASURE の分布が縦に広がらず、wake の分散への寄与が出ない | 低 | 疑い (ソースの読み。意図は未確認) | v2 は z の分布を普通に作る (`measure.ttinit(wake=True)` で K64 の z = 0)。k64 モードでは MEASURE を無視 |
| B89 | SPAC の力が 1/γ 倍に弱い (spfield が静止系の電位の勾配をそのまま実験室系の場として使い、γ が 1 つ足りない) 〔詳細〕 | spkick.f (spfield) | SPAC の空間電荷の力が 5 MeV で 1/9.8、20 MeV で 1/39 | 高 | 確定 (gs で実測: 5 MeV・1e11 個の rms x が K/γ の式に近い) | v2 は正しい係数で SPAC を追跡に入れる (新機能)。k64 モードは K64 の SPAC (SPC1・SPC2・SPC4) をビット単位で再現していないので、SPAC は追跡に入らない |
| B90 | SPAC のキックの後、`px(i)=px(i)/pr` と、すでに p で割ってある px をもう一度 (1+δ) で割る | spkick.f:199-200 | δ≠0 の粒子の横の運動量が 5 cm ごとに 1/(1+δ) 倍になる | 中 | ソースの読み (spdeflect の入口の px は tturn の内部変数 px/p) | v2 は正準運動量に戻して足し、新しい δ で割る |
| B91 | MULT の `RADIUS` の空間電荷は、`spkick` の呼び出しの引数が合っていない。キックの長さの合計も L の (ndiv − 1/2)/ndiv 倍 〔詳細〕 | tmulti.f:222、541 | MULT の `RADIUS≠0` の SPAC が使えない | 中 | ソースの読み (呼び出しが壊れているので gs と比べる相手が無い) | v2 は MULT の RADIUS の SPAC を実装 (ANGLE=0・VOLT=0・SOL 領域の外)。k64 モードは空間電荷なし |
| B92 | SPAC のメッシュ: `nint(5.d0*dble(np/1000)**0.67d0)` が整数の割り算で、np<1000 では縦 10 枚に固定される。横は `max(4, nint(npz^(1/4)/2))` で、np=2000 でも 8×8 | spkick.f (spmesh) | SPAC の結果が粗いメッシュで決まる (gs の結果は x と y が 16% 違う) | 低 | ソースの読み + gs の結果 | v2 は 24〜64 ノードの 2 次の B スプライン |
| B93 | PSPAC の既定 (`PSPACNZ=1`) では rhocal が SIGSEGV で落ちる。縦のメッシュが 1 枚で、λ(z) の配列の外を読む | spch.c (rhocal) | PSPAC を既定のまま使うと落ちる (`PSPACNZ=64` を与えると走る) | 高 | 確定 (gs で再現) | v2 は `PSPACNZ<4` のときバンチに合わせた 64 ノードを自動で張る (PSPAC を追跡に入れる新機能。k64 モードの PSPAC は K64 の形状関数 `spch_k64.py`: docs/28 §3) |
| B94 | PSPAC の λ(z) の配分 (rhocal): セルの前半では `rhoz[ii]+=rzi; rhoz[ii]+=rzin;` と両方を同じノードに足す (後半は ii と ii+1)。重みがセルの中央で不連続 | spch.c (rhocal) | 線密度の配分の精度 | 低 | ソースの読み | v2 は 2 次の B スプライン |
| B95 | PSPAC の周の終わりのキックは `pos(lend)-sspac0` で、`sspac0` は最後の要素の中点 (WSPAC 用の変数)。最後の SPCH から終点までの分が入らない。始めは `sspac1=0` で、区間を途中から始めても s=0 からの長さになる | tturn.f:201、270-277、584-597 | PSPAC のキックの長さの合計が周長と合わない | 低 | ソースの読み | v2 は区間の始めから数え、終わりに最後の SPCH からの残りを入れる |
| B96 | PSPAC の状態 (周の数、メッシュ) が C の static 変数で、`TrackParticles` を呼び直しても続きから数える。`PSPACNTURN` 周で解放した後も使う | tspch_.c | 2 回目以降の TrackParticles の PSPAC が 1 回目の状態に依る | 低 | ソースの読み | v2 は呼び出しごとに作り直す |
| B97 | `tspac` (粒子の rms からのガウス分布のキック) の係数が `1/(p0 (1+p²))` = 1/(βγ·γ²) で、β が 1 つ足りない。K64 のどこからも呼ばれない死んだコード | tspac.f | なし (呼ばれない) | 低 | ソースの読み | 使わない (WSPAC の twspac は係数 1/(β²γ³) で正しい) |
| B98 | SPAC の中の粒子数が少ないと落ちる・NaN になる (spmesh が縦のスライスの添字で配列の外を読む。最後のスライスが 1 粒子だと dz2 = 0) 〔詳細〕 | spkick.f (spmesh) | np = 2・15・33 は SIGSEGV、5 は Bus error、9・10・11・19・25・28・81・82 は NaN。粒子が減る途中でも当たる | 高 | 確定 (gs で再現し、原因まで特定) | v2 は粒子数によらず走る (2・5・15・33・81 個で試験。SPAC を追跡に入れる新機能。k64 モードは空間電荷なし) |
| B99 | tvcorr.f の corlength≠0 の枝の規格化 `s = 1/sqrt(4Σw²+2)` で、DX の rms が delx/√2 になる (corlength=0 の枝と整合しない) 〔詳細〕 | tvcorr.f | corlength≠0 の DELCOR のずれの rms が delx の 1/√2 になる | 低 | 規格化の根拠は確定。「DX の rms = delx」が作者の意図かは推定のまま | v2 で修正 (s = 1/sqrt(2Σw²+1)。DX の rms = delx)。k64 モードは K64 のまま (delx に 1/√2 を掛けても同じ) |
| B100 | `trcodf`・`trcods` が添字 15..18 を直書きしている (DETR を入れる前の番号で、DPY が入らない)。FIXCOD が保存する基準を読む手段が K64 の FFS に無い 〔詳細〕 | trcoda.f (trcodf、trcods) | TRCOD FIXCOD の基準が使えない | 低 | ソースの読み (gs は TRCOD が SIGSEGV: B42) | v2 は EX EPX EY EPY DX DPX DY DPY の 8 関数を保存し、`Twiss["RDX",k]`・`Twiss["DDX",k]` で読める (v2 の拡張)。k64 モードは K64 のとおり (FIXCOD・MVCOD・STNCOD は見える効果なし) |
| B101 | `if (master(is) .lt. 0) then is=-master(is)` は、固定形式では変数 `thenis` への代入になり、何もしない | nalign.f:41 | TRCOD ALIGN で分割された磁石の master の扱いが効かない | 低 | ソースの読み (gs は TRCOD が SIGSEGV: B42) | v2 の TRCOD ALIGN は分割された磁石を、先頭 (is) と末尾 (ie) へ広げる。k64 モードは未対応 |
| B102 | id = 20 の枝が今の型番号では SOL に当たる (DX DY を「設計値 − ずれ」にする。旧い型番号の名残と判断) | nalign.f | TRCOD ALIGN が SOL に作用する | 低 | ソースの読み | v2 は SOL・MONI を動かさない |
| B103 | `GETMEASURE` が目標値を書き換える fit 条件の関数番号 32・34 が、今の番号では PEPY・PZPX (旧い関数表の番号) | tfgetm.f | GETMEASURE の目標値の対象が確定できない | 低 | ソースの読み | v2 は DX・DY の条件に書く (式が x・y の重心の差の半分なので軌道の関数と判断。旧い DDX.. だった可能性は残る)。k64 モードは認識しない |
| B104 | `tffsa.f` の STN_COD が値を入れていない局所変数 meas0 を範囲に渡す | tffsa.f | TRCOD STNCOD の範囲が不定 | 低 | ソースの読み | v2 は FIXCOD で保存した範囲 (FIXCOD がまだなら注意を出して何もしない) |
| B105 | DRAW のビームサイズ (kv = 28..32) の追跡は `trsize` が常に偽 (TRACKSIZ は tffs.f:298 でコメントアウト、tffsa.f:151 で `trsize=.false.`)。追跡の結果を使う行もコメントアウト (tdrwdt.f:121〜130)。kv = 33・34 のモニターの読みは `2*kv-51` = 15・17 (DETR を入れる前の番号) で、呼び出し元 (mbmp.f の mcmon) が K64 の FFS から呼ばれない | tdrwdt.f | なし (到達しないコード) | 低 | ソースの読み | 実装しない |
| B106 | tradke の dbeam の b = bzh·0.5。力学的運動量は px + bzh·y なので b = bzh のはず (B11 + b(2B13 + b B33) の b が半分)。bzh の定義の別の約束がある可能性が残る 〔詳細〕 | photons.f | SOL 内の放射のビーム行列の「ビームの広がり」の項だけ (ε は全桁変わらない) | 低 | 式の一貫性 (数値の効果は 1e-13 以下) | v2 で修正 (b = bzh。B39 と同じ `fixb39` の v2 だけ)。k64 モードは b = bzh·0.5 のまま |
| B107 | RADINT の BMAG の `CKL1Y = −cos(θ)·DKL1` は sin の誤記。回転なしの K1≠0 の BEND でも、Y 方向の分散に余計な項が入る 〔詳細〕 | INTGRL.f (BMAG) | 結合のあるリングで K1≠0 の BEND に Y 方向の分散があるときの I4V (I4U + I4V が物理的な I4 と +1.6%・+2.7% 違う例) | 低 | 確定 (y 成分を +sin(θ)·K1 にすると独立な I4 と 1e-7)。θ ≠ 0 の数値の確認は無い | v2 で修正 (`CKL1Y = +sin(θ)·DKL1`)。k64 モードは gs と全桁一致 (再現) |
| B108 | ANGLE=0 の BEND (tsteee・tsteer、K0 だけの補正磁石) と K0 つき MULT の端の角は、B75 と同じ「端の蹴りを偏向角に入れるが行路は変えない」作り 〔詳細〕 | tsteee・tsteer 等 | 端の角つきの補正磁石 (AE1・AE2 つきの挿入光源の極) の放射 | 中 | 確定 (硬い端の厳密な幾何とロビンソンの定理。K64 は端の項が約 2 倍) | v2 で修正 (Emittance[]・追跡。MULT・K1≠0・K0≠0 の ANGLE=0 BEND の端の角も実装: B143)。k64 モードは K64 のまま |
| B109 | tbgrote の trans(5,6) が、写像の微分 (コメントアウトされた式) と違う式になっている。dr = 0 でも項が残る 〔詳細〕 | tchge.f (tbgrote) | 2 次の小さい量 | 低 | 確定 (解析的な行列と写像の有限差分: K64 は (5,6) が 1.3e-5 ずれる) | v2 で修正 (コメントアウトされた式。dr = 0 では 0)。k64 モードは再現 |
| B110 | tthine (長さのある6 極など) の bsir0 が `∓aki·imag(cx)/al` で、次元が合わない | tthine | なし (放射なしで呼ばれ、入口と出口で打ち消す) | 低 | ソースの読み | 実装していない (影響なし) |
| B111 | 放射の反作用の角度の項の符号が tradke (Emittance[]・閉軌道) と tradkn (追跡) で逆。追跡の符号が物理的に正しい 〔詳細〕 | photons.f (tradke:1417、tradkn:1247) | RADCOD ON の閉軌道が追跡で閉じない。閉軌道・U0・チューン・ダンピング・エミッタンスが相対 1e-5〜1e-3 動く | 中 | 確定 (gs で再現。作者の意図の裏づけは無い) | v2 で修正 (tradke の符号を反転。RADTAPER の BEND の重みもそろえた)。k64 モードは再現 |
| B112 | 放射の古典半径が粒子の質量によらない (電子の値)。追跡の `tradkn` は超相対論的な式で、β の因子が無い (U0_K64 = U0/β³) 〔詳細〕 | tfsetparam.f、photons.f (tradkn) | MASS≠電子の粒子の放射 (30 GeV/c の陽子の U0 が古典式の mp/me = 1836 倍) | 中 | 確定 (K64 の値は gs と全桁一致。古典式と v2 の追跡が 1e-6 で一致) | v2 で修正 (`re0 = elradi·elmass/amass`。β の因子は B167)。k64 モードは再現 |
| B113 | tfgeo の `inext`・`iprev` により、輸送路の最後の BEND (自分自身に繋がる) と隣り合う BEND の間は、F1 の放射の断片が入らない 〔詳細〕 | tfgeo.f、tbend.f、tbendi.f | F1・FRINGE のある BEND の RAD の追跡 (1 個の BEND の輸送路で 3%、隣り合う BEND の 12 セルのリングで 3.6%)。意図かどうかは未確認 | 低 | 確定 (gs で再現: 1 個の BEND (INS) の 1 周 δ = −2.17142054679e-5)。意図は疑い | pysad は K64 の動作を再現 (`track6n.bend_links`、両モード、gate なし) |
| B114 | ずれた BEND の CALC (tbende の tchge) の出口で、tbrote の (dx1, dz1) の s0 の符号が逆で、出口のドリフトが逆向きになる 〔詳細〕 | tchge.f (tbrote) | 矩形磁石 1 台の DX = 2 mm でチューンが (2.7e-5, 2.0e-5) 動く (追跡は動かない)。CALC と追跡の写像がずれる | 中 | 確定 (gs で再現。厳密な幾何と v2 の CALC が 2e-8 で一致) | v2 で修正 (出口も入口と同じ回し方 R(phig)(dx, dz))。k64 モードは再現。K1≠0 の BEND は B117 |
| B115 | RADINT は ANGLE=0・K0≠0 の BEND (挿入光源の極: 基準軌道は曲がらず磁場だけ) を積分に入れない 〔詳細〕 | INTGRL.f (RADINT) | ASTRID2 + MPW (0.58 GeV、周長 45.7 m) で U0 6.17 keV (Emittance[] 7.80 keV)、εx 1.268e-8 (Emittance[] 1.056e-8) | 中 | 確定 (gs で再現。I2 は Σ(ANGLE+K0)²/L と 1e-6) | v2 で修正 (K0 を曲げ角として扱う。端の角なし、TOTAL BENDING ANGLE には足さない)。k64 モードは再現 |
| B116 | `Polarization`・`PolarizationTime` は、逆向きの磁場 (挿入光源の交互の極) があっても符号つきの率を緩和率に使い、逆向きの極が相殺する 〔詳細〕 | temit の偏極の量 | ASTRID2 + MPW で P = 92.376% (独立な式は 70.16%)、τ = 28842 s (独立な式 21886 s。実際より 31% 長い) | 中 | 確定 (独立な式と、K64 の追跡の緩和率の比で確認) | v2 で修正 (符号に依らない緩和率 `sdamp_rel`。n が傾く・非平面のリングは厳密式 `spin.ST_EXACT`)。k64 モードは再現 |
| B117 | `tbendi` (K1≠0 の BEND の追跡) の端は薄い写像で、端面までのドリフトと端面から扇形の面までの弧を入れない (CALC の `tbedge` は厳密) 〔詳細〕 | tbendi.f | K1≠0 の BEND の CALC と追跡の x-px の行列が軌道のずれ (x0 = 1 mm) で 1.1e-5 違う | 低 | 確定 (ローレンツ力の数値積分の厳密な写像と CALC が 1e-11、追跡は 1e-10〜9e-9) | v2 で修正 (`DISFRIN=0` かつ端の角 ≠ 0 のとき、追跡の端を `tbedge` と同じ厳密な写像にする)。k64 モードは再現 |
| B118 | `HurwitzZeta[s,a]` の s が複素で、a を 1 以下に畳んだ値が 0.5 以上 1 未満のとき誤る。`Zeta[s]` の臨界線上の零点は 1e-16 の雑音 〔詳細〕 | gamma.f | 複素の s の HurwitzZeta: 相対 1e-6〜1e9 の誤り | 低 | 確定 (別に書いた Euler–Maclaurin と 1e-10、Zeta は Borwein のアルゴリズム・関数等式と 1e-11) | v2・k64 とも真値を返す (`specfn_cx.py`。gs の誤った値は再現しない: 要判断)。gs の誤りの全体は B158 |
| B119 | 非整数次の `PolyLog[s,z]` が複素の z で、Re z < 0・Im z ≤ 0・\|z\| > 1 のとき誤る。整数次と第 3 象限以外は正しい | gamma.f (`cpolylogl`) | 例 `PolyLog[1.5,-3.28-3.54 I]` = 3.47+9.43 I (真値 −2.09−1.06 I) | 低 | 確定 (冪級数・spence・積分表示・整数次の反転公式と 2e-11 で比較) | v2 は真値 (冪級数・μ = ln z の展開・倍角の公式の再帰)。k64 モードも真値 (B118 と同じ扱い。要判断)。負の実数の z は上側 (arg z = +π)、実軸上の z > 1 は切断線の下側 |
| B120 | `HypergeometricU[a,b,z]` で、b が整数だと複素の z でも NaN (実数の z は B46 と同じ)。\|z\| = 20 で相対 1e-8 の誤差 | gamma.f | 複素の z の U (b が整数) が使えない | 低 | 確定 (積分表示・接続公式・多項式・漸近展開と 1e-10。gs が正しい 18 点は gs と 2e-13) | v2 は真値 (Re a > 0 は積分表示、a が負の整数は多項式、ほかは a の漸化式と Kummer の変換)。k64 モードも真値 (要判断)。Re a ≤ 0 の複素の a・b は SADError、z = 0 の U は未対応 |
| B121 | `Union[list, SameTest->f]` は、並べ替えも比較もせず、結合した先頭の要素だけを返す | Packages/functions.n | `Union[{1,2,3,4,5,6},SameTest->(Abs[#-#2]<1.5&)]` が {1,3,5} でない | 低 | 確定 (gs で再現) | v2 は真値 ({1,3,5})。k64 モードは gs と同じ |
| B122 | `WriteBeamLine[..., Name->"L2"]` (文字列) が `Insufficient number of Names` (`Name->{"L2"}` とリストで書かないと通らない) | Packages/beamline.n | 文字列の Name が使えない | 低 | 確定 (gs で再現) | v2 は文字列も受ける。k64 モードは gs と同じ |
| B123 | `tphrec` が、すでに規格化した ppx1・ppy1 をさらに pp (≈ 曲げ角) で割る 〔詳細〕 | photons.f (tphrec) | 光子の偏光の Stokes ξ1 が ±1 を超え 1e3〜1e6 になる | 低 | 確定 (gs で再現。radangle1 の ξ2² + ξ3² = 1 と合わない) | v2 は pp で割らない (\|ξ1\|・\|ξ3\| ≤ 1、ξ1² + ξ2² + ξ3² ≈ 1)。k64 モードは gs と同じ (全列一致) |
| B124 | tdgeo の CHI3 の微分の式は、領域の終端で GCHI3 が 0 に戻される (tsgeo の `tfderotgeo`) ので幾何の変化と合わない | tdgeo (tsgeo) | 9e-4 を返すが幾何は動かない。CHI3 を使う幾何の fit は K64 でも収束しない | 低 | ソースの読み (領域の終端のリセットと式の不整合) | 領域内の四極の DX・DY の fit は gs と同じ 2 回の Newton で収束 (変数が 1e-12 以内)。CHI3 の fit は未対応のまま |
| B125 | `spdepol` の脱偏極率が emittance/減衰率に比例する (2 次の零位相の項が、平衡のエミッタンスにさらに 1/(1 − e^{−2λ}) を掛ける)。`spintrm` のガウスの項の 2π も余分 〔詳細〕 | photons.f (`spdepol`・`spintrm`) | `Polarization` が使えない (B55 の NaN を直しても、独立な率の約 1000 倍) | 高 | 位置の特定は数値の依存性による。K64 の式の導出には戻っていない | v2 は独立な式で置き換え (`spin.sideband_depolarization`。追跡の 0.43 倍)。k64 モードは K64 の式のまま (B55) |
| B126 | RADINT の QUADRU は、四極の中の軌道の位置に Twiss の閉軌道 DX・DY だけを渡し (据え付けのずれを引かない)、K1<0 の四極では勾配ベクトルの符号が逆 〔詳細〕 | INTGRL.f (QUADRU) | 軌道がずれた四極の RADINT の Jx・Jy (24 セル FODO で ΔJx = +0.0028、正しくは +0.0078) | 中 | 確定 (3x3 行列の放射積分と、RAD つき 6 次元追跡の 1 周写像) | v2 で修正 ((dx, dy) = 閉軌道 − 要素の DX・DY)。k64 モードは gs と全桁一致 (再現)。SEXT・BEND の軌道のずれは RADINT に入れていない |
| B127 | WSPAC の `twspace` は、一周の最後のスライスで `gammab(nlat+1)` が配列の外で 0 になり、p1 が半分、レンズが 8 倍強い 〔詳細〕 | tintrb.f (twspace)、tturne.f | WSPAC の Emittance[] のチューンシフトが 3〜4% 強い | 中 | 確定 (gs の `tintrb.f` の複製に出力を足して再ビルド: 最後の 1 個だけ 8.0 倍) | v2 で修正 (p1 = (1+δ) p0)。v2 のシフトは一次のラスレットの積分と 0.2〜1.8% (大きなリング A・PF・ASTRID2)。k64 モードは再現 (gs と全桁一致) |
| B128 | `SynchroBetaEmittance` が大きなリング A (3 GeV、周長 603 m) で 6.18e-9 を返し、Emittance[] の 1.55e-10 と 40 倍違う (リングの始点の分散 η ≠ 0 で過大になる) 〔詳細〕 | SynchroBeta (temits) | 大きなリングで使えない。PF・ASTRID2・SP8 (大きなリング B、8 GeV) は Emittance[] と 0.5〜1% で合う | 中 | 確定 (原因を特定。gs でも同じ) | v2 で修正 (`tesumb_v2`: 源泉から 1 次の分散を引く)。k64 は K64 のまま (gs と 2e-7) |
| B129 | `CorrectOrbit` の `Solver->{"Micado",n}` (`Condition` なし) が、選んだ nx 本の補正量でなく、全補正量の最小二乗解の先頭 nx 個を使う 〔詳細〕 | pmicad.f | 補正後の rms が本数を増やしても単調に下がらない (24 セル FODO の垂直 rms が Micado n=1 で悪化) | 中 | 確定 (gs で再現。選んだ nx 列の最小二乗 `lstsq` と v2 が 1e-9、選び方は独立な貪欲法と同じ) | v2 で修正 (上三角の nx x nx だけを解く)。k64 モードは gs と 1e-6 以内で再現。`SVDmode->1` は B157 |
| B130 | Emittance[]・EMIT の `tradke` は、運動量の向きの磁場の積分 (縦磁場 bz·al、端の ψ) を z 軸の向きの磁場として足す (運動量が傾くと B⊥ に二重に入り、δ≠0 で 1/(1+δ) 倍にならない。追跡側は B81) 〔詳細〕 | photons.f (tradke)、tsolqu 系 | ずれて傾いたソレノイドの POL: SpinTune の追跡との差 1.5e-4〜1.1e-3、n0 の向き 2.5e-3〜1.5e-2 rad | 中 | 確定 (回転した縦磁場の歳差の閉じた式・追跡・Thomas-BMT の数値積分) | v2 で修正 (B⊥ と B∥ を運動量の向きに分けて足す)。k64 モードは K64 の式 |
| B131 | SOL 領域内の CAVI (VOLT=0 でも) を `tsol` が `krad = .false.` で呼ぶので、追跡 (POL) でスピンが歳差しない (リング全体で追跡と Emittance[] の R が 0.12 違った) | tsol.f | 領域内の CAVI のスピンの歳差が追跡に入らない | 低 | ソースの読み + Thomas-BMT (v2 は 1e-9 台で一致)。意図は未確認 | v2 は CAVI も放射・スピンの刻みに通す (物理的に歳差させる)。k64 モードは K64 のまま |
| B132 | PhotonList のエネルギー列 E は、γ でなく gammab = p/(mc) = βγ を掛ける | photons.f (tphotonlist) | 光子のエネルギーが相対 1/(2γ²) 小さい (3 GeV で 1.45e-8) | 低 | 確定 (gs と pysad の E 列の比が、ほぼ全光子で一定の 1.4e-8。βγ を掛けると全列一致) | v2 は γ (h0)、k64 は p0 (gs と全列一致) |
| B133 | WSPAC ON の CALC・CALC6D は入口以外の Twiss が NaN になる (0.2 GeV のリングで PBUNCH = 1e4 でも `Horizontal/Vertical Unstable` と NaN) 〔詳細〕 | qtwiss.f (qwspac)・qtwissfrac | WSPAC の光学の CALC が使えない (Emittance[]・EMIT は使える: B127) | 中 | 確定 (gs で再現。原因は未調査) | v2 は CALC6D と RFSW ON の CALC (4D) に空間電荷を入れる (6D の経路。gs との比較はできない)。k64 モードは空間電荷を入れない (gs が NaN) |
| B134 | CALC の解析行列と `tbende` は、DISFRIN=1 でも Maxwell のフリンジを入れる (追跡の `tbendi` は DISFRIN に従う) | tbfrie.f・tbende.f | DISFRIN=1 の BEND の CALC と追跡が合わない | 低 | ソースの読み (gs での確認は記録に無い) | 直していない (要判断。k64・v2 とも CALC は DISFRIN に依らず、追跡は DISFRIN=1 で薄い写像のまま) |
| B135 | 追跡は、BEND と ANGLE=0 の BEND (`tsteer`) の座標の回転 (ROTATE) をスピンの系に掛けない (四極の `tsolrot` は回す) 〔詳細〕 | tbshift・tent (追跡のスピン) | ROTATE≠0 の BEND の POL の追跡 (ROTATE = 90° の BEND 1 台で、追跡のスピンの回転が y のまわりになる。厳密な積分と Emittance[] は x のまわり) | 中 | 確定 (pysad の k64 = K64 の翻訳と、厳密な Thomas-BMT の積分。gs の追跡のスピンで同じかは未確認) | v2 で修正 (`track6._spin_rot_cs` が座標と同じ回転をスピンに掛ける。厳密な積分と 1e-9)。k64 モードは K64 のまま |
| B136 | 偏向磁石の本体で、鉛直方向の傾き py ≠ 0 の粒子のスピン回転が厳密な値と (2+a) θ py だけ違う (K64・追跡・Emittance[] の 3 つとも同じ) 〔詳細〕 | tradke・tradk・tbend の本体 | n0 の傾き・SpinTune・脱偏極の D に効く (扇形・15°・0.5 GeV・py = 5e-3 で R[0,1] が厳密 −1.462e-3 に対し −4.05e-3・−4.07e-3) | 中 | 確定 (厳密な Thomas-BMT の積分。原因の分解のうち θ py の項は推定) | **v2 で修正 (B165 が原因を特定し、本体の B∥ を足した)**。k64 は K64 のまま。残る追跡の差は B165・B235 |
| B137 | 追跡の K1=0 の BEND のスピン軌道結合 D が、放射・スピンの刻みに強く依存する (A2 の「K1=0 の BEND の追跡は分割が粗い」の延長) 〔詳細〕 | tbend + tradk | 同じ BEND の D の行 0 の y・py 列が刻みで変わる (刻みなし −0.075・0.054、0.05 m の刻み −0.032・0.099) | 低 | 確定 (刻みの収束と厳密な積分) | v2 で修正 (原因は B342)。Emittance[] の py の列の z 成分に刻みの 1 次の誤差が残る |
| B138 | `tradke` の微分 (`irad > 6` の節) に 4 点の誤り・近似がある (区間の始点と終点の微分の取り違え、`dddpx` の項、c1 の微分、dxpa の pr の次数) 〔詳細〕 | photons.f (tradke) | 放射の減衰行列 D・拡散行列 B が、区間が粗いとき 1e-3 程度ずれる | 低 | 確定 (写像の 4 次の中心差分と v2 が 1e-10 以内) | v2 で修正 (`perfkern.tradke_db` の `exactd`)。k64 モードは K64 のまま。残りは B139 による |
| B139 | BEND の T[z, δ] (`tbendebody0` の (5,6)) の近似: px² に比例する項 | tbendebody0 | 1 周で 1e-7 (大きなリング A で 2e-5 とされた RADCOD の T の誤差の主因。RADCOD OFF の T だけでも 1.2e-7)。px = −5.9e-5 で 6.5e-9、px = 1e-5 で 1.5e-10 | 低 | 確定 (写像の数値微分との差) | 直していない (K64 の仕様の近似。v2 で直す案は要判断)。k64・v2 とも同じ |
| B140 | 追跡の `tsteer` (ANGLE=0 の BEND) の出口の端の角 AE2 は、fb2 ≠ 0 のときだけ入る (CALC・Emittance[] の `tsteee` は常に入れる) 〔詳細〕 | tsteer.f | AE2 だけのステアリングで、追跡と CALC のチューンが 1.2e-4 (AE2 = 0.3・K0 = 0.0015)・1.4e-4 (大きなリング A) 違う | 低 | 確定 (gs で再現: `elem_BEND_steer_AE2_tune.sad`) | v2 で修正 (AE2 を常に入れる。追跡の一周写像の固有値と CALC のチューンが 6e-6 (K0 の 2 次))。k64 モードは K64 のまま |
| B141 | `tmulte` (CALC・Emittance[] の MULT) は出口の端の蹴り (`tmulke` の apsi2) を最後の半スライス (`tsolque`) の前に置く。追跡の `tmulti` は後 (`tmulk`) | tmulte.f・tmulti.f | K0 = ±0.01・AE = 0.3 の MULT で CALC と追跡のチューンが 3e-5〜1.2e-4 (AE1 + AE2) 違う | 低 | 確定 (gs の CALC (pysad k64 が全桁一致) と追跡 (全桁一致) の差) | v2 で修正 (CALC・Emittance[] の出口の蹴りを最後の半スライスの後に。差 3e-8)。k64 モードは K64 のまま |
| B142 | K1≠0・K0≠0 の ANGLE=0 BEND の追跡 (`tbend`) が、`tmulti` に端の角として psi = 0 を渡す (CALC・Emittance[] の `tbende` は AE を渡す) 〔詳細〕 | tbend.f・tbende.f | この BEND の追跡が AE を無視し、CALC のチューンと 5e-4 以上違う (gs では実行で確認できない: B290) | 低 | ソースの読み (gs で再現できていない。要確認: 読みが正しいか) | v2 で修正 (追跡も AE を使う。CALC のチューンと 2e-6)。k64 モードは K64 のまま (AE を無視) |
| B143 | `tmulte`・`tmulti` (MULT) の端の角 AE1・AE2 の蹴りは、放射の場の中の行路を変えない (B75・B108 と同じ型) 〔詳細〕 | tmulte.f・tmulti.f | 端の角つきの MULT (勾配つきの極を含む) の放射: 端の項が約 2 倍 (厳密な幾何との ΔJx の比 K64 : v2 = 2.0 : 1.03) | 中 | 確定 (硬い端の磁石の厳密な幾何 + ロビンソンの定理。表は `history/v2next_P3.md` §3.3) | v2 で修正 (追跡 `tsteer`・`tmulti`、Emittance[] の `_tmulte`)。厳密な幾何と 3〜4%。k64 モードは K64 のまま |
| B144 | 補正磁石に ROTATE と DX・DY を同時に付けたとき、gs の CALC のチューンが gs の追跡の一周写像のチューンと合わない (B09 と同じ型) 〔詳細〕 | tchge 周辺 (CALC) | 12 セルの FODO で ROTATE = 0.1・DX = 1e-4 のステアリング: gs の CALC の νy 0.1258111、追跡 0.13371。pysad の k64 の CALC は gs と 1e-4〜7e-4 違う | 低 | 確定 (gs の CALC と追跡の不整合) | v2 で修正 (v2 の CALC は追跡と 5e-7 で一致。B09 の修正が入る)。k64 の CALC が K64 を再現しない点は未調査のまま |
| B145 | `tsteer` の F1 の端の模型は、fb1 ≠ fb2 のとき x が厳密な Maxwell 場の端の運動と (K0/al)(fb1² − fb2²)/24 だけ違う (fb1 = fb2 では 1e-10 で一致) | tsteer.f | K0 = 0.003・al = 0.2・fb = (0.3, 0.0001) で 5.6e-5 m (`elem_BEND_steer_F1_maxwell_ramp.out.txt`) | 低 | 確定 (Maxwell 場のベクトルポテンシャルの正準方程式の数値積分) | 直していない (K64 の模型の近似。入口の面の取り方の判断が要る)。k64・v2 とも同じ |
| B146 | SOL 領域内の端の縦磁場の積分 ψ (QUAD の k x y、MULT の k0 y + k1 x y + …) が DISFRIN に関係なく入る 〔詳細〕 | tsol 系 (追跡)・tradke (Emittance[]) | フリンジなしの模型 (DISFRIN=1) の領域内の MULT・QUAD のスピンが Thomas-BMT の積分と 1e-4 ずれる | 低 | 確定 (Thomas-BMT の積分。意図は未確認) | v2 で修正 (ψ は DISFRIN=0 のときだけ。DISFRIN=1 で 9e-7 以下)。DISFRIN=0 の ψ が物理的に正しいかは未確認 |
| B147 | PSPAC のキックは平均のエネルギーを保存しない: 縦の 3 次スプライン λ' と形状関数の不整合 | spch.c・psn.c | 一様な円・長さ 0.1 m のバンチ (4096 個) の平均 δ が +1.8e-5 (rms δ 3.6e-4 の 5%、v2 は 1.9e-7)。粗い縦メッシュ (4 セル) では平均 δ が rms の 12% | 低 | 確定 (gs と pysad k64 が全桁一致する値。物理的な基準はキックの合計の保存) | k64 モードは K64 の形状関数を再現 (`spch_k64.py`、gs と rms 12 桁以上)。v2 は別の形状関数 (2 次の B スプライン) のまま |
| B148 | PSPAC の C コード (spch.c・tspch_.c) の不整合 6 点 (解放済みのメモリの読み、配列の外の読み、未初期化の係数、2 回目の `TrackParticles` で働かない、`PSPACNZ = 1` で SIGSEGV、NPARA > 1 で子プロセスごとの電位) 〔詳細〕 | spch.c・tspch_.c | PSPAC の結果が NPARA・セッションの履歴に依る。A1 の gs の 16% の x・y の非対称は (6) に由来する可能性がある (再現は未確認) | 低 | ソースの読み + gs ((4)(5)(6) は gs で確認) | k64 は TrackParticles ごとに新しく始め、PSPACNZ < 3 をエラーにする。NPARA = 1 でだけ gs と比べた |
| B149 | gs の `TrackParticles` は WSPAC ON でも `Emittance[]` のあとでは入力をそのまま返す。追跡の WSPAC のビーム行列に MINCOUP の下限が入らず、垂直のエミッタンスが 0 の平らなリングは NaN 〔詳細〕 | tturn の `twspac`・tfsetparam | 追跡の WSPAC を使う台本が `CODPLOT; WSPAC; EMIT;` を要する。試験粒子のチューンシフトはゼロ電流の行列と 1〜2% で合う | 低 | 確定 (gs で再現) | 既定は K64 に合わせてゼロ電流の行列 (v2)。v2 のオプション `WSPACSC = 1;` が空間電荷つきの行列。k64 は追跡に WSPAC を入れない |
| B150 | RAD ON・bz≠0 の SOL 領域内の QUAD は光子を記録しない (B68 の延長の疑い。領域内の MULT・DRIFT は記録する) | tsol 系 | 3 GeV・BZ = 1 T の領域の QUAD の光子が 0 個 (MULT は 955 個、gx は要素の範囲、エネルギーの合計 312.5 eV/粒子 = 古典値 285 eV の 1.10 倍) | 低 | 確定 (gs で再現: `flag_PHOTONS_sol.gs.txt`。原因は未特定) | v2 で、領域内の DRIFT・QUAD・MULT (ANGLE=0) の光子を実装 (位置が軌道上、エネルギーの合計が古典値と 8% 以内)。BEND は未対応。k64 は K64 のまま |
| B151 | `MEASURE`・`TRCOD` の追跡が、先頭の要素より後ろを通ると全粒子を落とす: 出力が出るのは位置が先頭の要素 (入口の MARK) のときだけ (それ以外の MEASURE は無出力、TRCOD は SIGSEGV) 〔詳細〕 | trcoda.f・trackb.f (`tturn` の入力) | MEASURE・TRCOD が先頭の位置でしか使えない | 中 | 確定 (gs の 10-19 ビルドで再現。落ちる原因は未特定) | k64 は先頭の位置の MEASURE・TRCOD を gs と同じ統計 (4 桁) で実装し、それ以外は無出力・警告 (`SIGSEGV (B42)`)。v2 は追跡を通せる (値は gs と比べられない) |
| B152 | `NISTACK$FIXSEED@Push/Pop` が MEASURE で効かず、FIXSEED でも NOFIXSEED でも種が戻らない (MEASURE を続けて呼ぶと分布が変わる。位置が先頭でない MEASURE (無出力) も種を進める)。MEASURE の初期分布の重心 (B41・B87) とは別 | NISTACK.n (`GetSeed[] := SeedRandom[]` の戻り値が種になっていない可能性) | MEASURE・TRCOD の再現性 | 低 | 確定 (gs で再現。原因は推定) | k64 は種を戻さない (gs と同じ)。v2 は戻す (K64 の設計の意図) |
| B153 | 入れ替わり (DETR ≥ 1) をまたぐ純粋な 90 度回転の要素の位相の跳び ±π が丸め誤差の符号で決まり、一周の NX・NY の整数部が不定 〔詳細〕 | qtwiss.f | pysad の k64 は 3 つのリングで整数部が gs と +1・+1・−1 ずれる (小数部は 8 桁で一致) | 低 | 確定 (gs と pysad の 3 リング。gs が 3 つともたまたま打ち消した可能性: 丸め誤差の符号は gs の計算順で決まる) | v2 で修正 (入れ替わりに入る要素の跳びを +π、出る要素を −π と決めて打ち消す。`lattice._exch_phase`)。k64 は K64 のまま (丸め誤差の符号) |
| B154 | `TRCOD` の粒子数が TRCOD 時の `NP` でなく、最後の `tfsetparam` (CALC・EMIT・MEASURE など) の時の値 (なければ 1000)。`NP` の既定は 1000 | trcoda.f・tfsetparam | `NP=200; CALC; TRCOD ORIGIN` は 200、`CALC; NP=200; TRCOD` は 1000 | 低 | 確定 (gs で再現。他の `tfsetparam` を呼ぶ命令の全リストは未調査) | k64 は gs と同じ (`ffscmd._k64_np0`)。v2 は NP の指定を要求する |
| B155 | `CorrectOrbit[…, Bump->b]` が CorrectOrbitBump を 5 引数で呼ぶが、定義の引数の並びと合わない (bumpset が抜けている) 〔詳細〕 | Packages/correction.n | `Index 15 out of range` で補正は何も起きない。`CorrectOrbitBump` の直接呼びは gs が 300 s で終わらない (比較していない) | 低 | 確定 (gs と pysad が同じエラー) | 直していない (k64・v2 とも K64 と同じエラー。`MakeBump` は gs と 1e-12) |
| B156 | MAIN の要素定義の式の末尾の演算子 (`1+`・`2*3+`) が構文エラーにならず値 1 になる (`2*3+` も 6 でなく 1) | MAIN の式の評価 | 入力ミスが黙って通る | 低 | 確定 (gs で再現) | k64 は gs と同じ (値 1)。v2 は構文エラー。ほかに gs は `SIN[0.1]`・`45DEG` を構文エラーにする (pysad の `SIN[0.1]` は値 0 を入れていた誤りで、両モードで構文エラーにした。`45DEG` は k64 だけ構文エラー) |
| B157 | `CorrectOrbit` の `SVDmode->1` が Micado の n を無視する (n = 1・2・3・6・12 の結果が互いに同じ。n = 0 とも 1e-8) | Packages (`LinearSolveConditionedS` が `nx` を使わない?) | `SVDmode->1` で Micado が働かない | 低 | 確定 (gs と pysad k64 が一致。`LinearSolveConditionedS` のソースは未確認) | 直していない (k64・v2 とも同じ)。B129 の `SVDmode` なしの経路は v2 で修正 |
| B158 | 複素引数の特殊関数の gs の誤り・不正確 (732 式の走査で 91 式): `LogGamma`・`Erf`・`Erfc`・`ExpIntegralEi`・`ArcCosh`・`FresnelS`・`FresnelC`・`BesselY`・`BesselK`・`AiryAi/Bi`・`ExpIntegralE`・`Factorial` 〔詳細〕 | gamma.f・D.n | 複素引数の該当の関数 | 低 | 確定 (scipy・級数・恒等式と比較。B118〜B120 は既出の別の誤り) | v2 は真値。k64 も真値 (gs の誤りを再現しない。要判断) |
| B159 | MARK の `DETR` キーワードが INS の入口で期待どおりに効かない (gs は入口の DETR を R から計算し直した値にする)。`DX` を書くと B40 の取り違えで 1e200 になる 〔詳細〕 | MARK の値の添字の取り違え (B40 の周辺か) | 生の DETR ≥ 1 を入れ替わった入口にする INS (A1 の「入口の規格化が違う」の原因) | 低 | 確定 (gs の 6 通り。原因は未特定) | 直していない (pysad は生の DETR ≥ 1 を入れ替わった入口として使う。k64 を gs に合わせる修正は途中で止めた: gs の挙動を説明できない) |
| B160 | 誤りではなく K1 の暗黙の定義: K1≠0 の BEND の本体は (1 + hx)∂b/∂x が一様な磁場で、B' が x に一様な定義 (elegant など) に K2 = −h K1 の 6 極成分を足したのと同じ 〔詳細〕 | `tbend.f`・`tbendi.f`・`tbende.f` (BEND の本体の写像) | オフモメンタムのチューン・LMA・DA・クロマティック ADTS を B' 一様の定義と比べるとき (δ = 0 には効かない) | 低 (仕様・癖。docs/29 A59) | 実装の同定は確定。「定義であって誤りではない」は中〜高 | 直さない。v2 のオプション `compat.set_bend_k1_def('lin')` で B' 一様の定義にできる |
| B161 | CALC・Emittance[] の BEND (K1≠0) の解析行列 `tbendecorr` の dk が、同じ関数の kick の導関数と xr の 2 次の項が違う (写像と行列の不整合) 〔詳細〕 | `tbende.f` tbendecorr の 86 行 (kick)・87 行 (dk) | CALC・Emittance[] の転送行列だけ (追跡は影響を受けない)。リングのチューンで 1e-8 程度以下と見積もった | 低 | 確定 (CALC の行列が kick の数値微分と合わない。K64 の作者の意図は不明) | v2 で直した (`compat.bend_dk_fix()`)。k64 は K64 のまま |
| B162 | K64 の Touschek の損失率の式 `touckf` の適用範囲の限界 (誤りというより近似): 結合が小さくない・丸いビームでは、厳密な積分と合わない 〔詳細〕 | `tintrb.f` touckf、emit.n `TouschekF` | 結合が 1% 以上のリングの Touschek 寿命・局所の受容の寿命の係数 (最大 ±20%) | 中 | 確定 (独立な式・3 次元の一般の積分・モンテカルロが互いに 0.3% 以内で一致し、K64 だけ違う) | k64 は K64 の式のまま。v2 は既定を Piwinski 型の式 (`touschek.touschek_piwinski`) にし、`Formula->"K64"` で表に戻せる |
| B163 | K64 の `tcod` (RFSW ON・RADCOD ON の 6D 閉軌道) が収束しないまま終わり、`temit` はメッセージを出して、収束していない cod から Emittance[] の計算を続ける (強い 6 極のあるリング) 〔詳細〕 | tcod.f、temit.f:148-152 | DDBA_15 (5 GeV、731 m、6 極 600 台) の εx が gs 9.6006e-10、収束した閉軌道の値 9.632e-10 (+0.33%) | 中 | 確定 (gs の出力、pysad のトレース、k64 の再現) | k64 は gs と同じに収束しない軌道から続行する。v2 は放射込みの一周写像の 6D 固定点を Newton 法で解く |
| B164 | BEND の T[z, δ] (B139) の誤り: `tbendebody0` の解析行列の dodp が、厳密な微分と px²・py² に比例する量だけ違う (近似ではなく微分の式の誤り) 〔詳細〕 | tbende.f tbendebody0 (trans(3,6)・trans(5,6)) | RADCOD の 1 周の解析 T の誤差の主因 (1 周 1e-7)。px = 1e-2 で T[z, δ] が 1.2e-4 (L = 1.2 m) | 低 | 確定 (写像の 4 次の中心差分と、v2 の行列が 1e-11 で一致) | v2 で修正 (dω/dp を θ = atan2(px, pz) の p による微分で書く)。k64 は K64 のまま |
| B165 | 磁石の本体の運動量の向きの磁場 (1+a)B∥ ds が入らない (B136・B137 の原因): 追跡・Emittance[] は端の縦磁場 ψ だけでスピンを歳差させ、本体の B∥ の積分を入れない 〔詳細〕 | tradke・tradk・tbend の本体 | py = 5e-3 の 15° 扇形 BEND (0.5 GeV) で dR/dpy の誤差 0.26 (R01・R10 の 47%) | 中 | 確定 (Maxwell 場の中の Thomas-BMT の数値積分 `tests/_spin_maxwell_indep.py`) | v2 で修正 (BEND の本体。QUAD・MULT・SOL 内の四極は B230・B231・B234)。k64 は K64 のまま |
| B166 | **B137 (BEND の D のスピン軌道結合が刻みに強く依る) の原因**: B165 と同じ。本体の B∥ が無く、端の ψ だけが残る分が刻みの数に依る (入口・出口の ψ は刻みに依らず、本体の B∥ は刻みの積算) | tbend + tradk | B137 の項のとおり | 低 | 推定だった (のちに、B137 の原因は端の ψ の合成の非可換と分かった: B342) | B165 で本体の B∥ を足し、B342 で端の ψ の合成の非可換を直した |
| B167 | 放射の β の因子 (B112 の β の部分): K64 の放射は β = 1 の式で、平均のエネルギー損失が古典式の 1/β³ 倍、運動量の損失・量子励起の 2 次モーメントも違う 〔詳細〕 | tradkn・tradke (photons.f)、INTGRL.f | 3 GeV/c の陽子 (γ = 3.35): U0 が 15%、εx が 5%、減衰率が 9% (β²) ずれる。1.5 GeV/c で U0 64%、εx・σδ は数倍 | 中 | 確定 (U0 は古典式と 1e-6、スペクトルは Schott の閉じた式。εx の独立な写像との比較は未完) | v2 で修正 (`radbeta.py`。γ ≥ 300 には入れない)。RF の電圧の β の因子は直していない。k64 は K64 のまま |
| B180 | `ArcCosh[x]` (−1 ≤ x < 1) の虚部の符号が逆 (`ArcCosh[.5]` = −1.0472 I。真値は +1.0472 I、`ArcCosh[-1.]` も −πI) 〔詳細〕 | tfunc (gs) | 実数 \|x\| < 1 の ArcCosh | 低 | 確定 (mpmath の acosh と全 10 点で一致しない。B158 の複素引数の ArcCosh の符号と同系統) | v2 は +i arccos(x)。k64 は gs の値 |
| B181 | `ArcTanh[x]` (\|x\| > 1) が NaN (真値は複素数: `ArcTanh[2.]` = .5493 − 1.5708 I、主値 (Log[1+x] − Log[1−x])/2) 〔詳細〕 | tfunc (gs) | \|x\| > 1 の ArcTanh | 低 | 確定 (mpmath) | v2 は複素数。k64 は NaN (gs と同じ) |
| B182 | `ArcSin[x]` (x > 1) の虚部の符号が逆 (gs: `ArcSin[2.]` = 1.5708 + 1.3170 I、真値 1.5708 − 1.3170 I。x < −1 は正しい)、`ArcCos[x]` (x > 1) も逆 (gs: −1.317 I、真値 +1.317 I) 〔詳細〕 | tfunc (gs)・pysad の `cmath` の C99 の切断線 (上側連続) | \|x\| > 1 の ArcSin・ArcCos | 低 | 確定 (mpmath。Mathematica の主値と同じ) | v2 は切断線の下側 (Mathematica)。k64 は gs の値 |
| B183 | 数値の基本関数の端 (pysad 自身の誤りで gs は正しい): `(-2.)^1501.`・`Floor[Infinity]`・`Round[1.5+2.5I]`・`Sign[3+4I]`・`Exp[1000.+I]` など 〔詳細〕 | sadscript・sadlist | 上の入力 | 低 | 確定 (gs と mpmath) | k64・v2 とも gs に合わせた (pysad の誤り)。`Sqrt` の雑音は v2 のみ `cmath.sqrt` |
| B184 | `Round` は K64 が半整数を 0 から遠い方へ丸める (Mathematica は偶数へ。誤りというより定義の違い)。`Mod[x,y]` は x/y が大きいと桁を失う 〔詳細〕 | functions (gs) | 半整数の `Round`、大きな商の `Mod` | 低 | 定義の違い (Round。SADHelp に記述が無く、Mathematica の定義に従う)・確定 (Mod) | v2 は Round が偶数へ・Mod が正確な剰余 (半整数で台本の結果が変わる)。k64 は gs の値 |
| B185 | x < 0 の Bessel 関数 (非整数の次数): `BesselJ`・`BesselI`・`BesselK` は gs が正しく (NaN だったのは pysad 自身の誤り)、`BesselY[0,-1.5]` は gs が NaN (gs の誤り) 〔詳細〕 | gamma.f・scipy | x < 0 の Bessel | 低 | 確定 (mpmath、Wronskian) | v2 は複素数 (真値)。k64 は J・I・K を直し、`BesselY[0,-1.5]` は gs と同じ NaN |
| B186 | `CoshIntegral[x]` (x < 0) は実部だけ (真値 Chi(\|x\|) + iπ)。`SinhIntegral`・`CoshIntegral` に複素数を渡すと虚部を捨てた実数 (pysad) (pysad 自身の誤り。gs は正しい) 〔詳細〕 | D.n・pysad | x < 0、複素引数 | 低 | 確定 (mpmath) | k64・v2 とも直した (v2 は複素数に対応) |
| B187 | `LogIntegral[z]` (z < 0 の実数) が NaN、複素数はエラー (pysad)。真値 li(z) = Ei(Log z) (pysad 自身の誤り。gs は正しい) 〔詳細〕 | D.n・pysad | z < 0・複素の LogIntegral | 低 | 確定 (mpmath) | k64・v2 とも直した (Ei(Log z)) |
| B188 | `ExpIntegralE[n, z]` (z < 0) が NaN (真値は複素数: `ExpIntegralE[1,-2.5]` = −7.0738 − π i) (pysad 自身の誤り。gs は正しい) 〔詳細〕 | D.n・pysad | z < 0 | 低 | 確定 (mpmath) | k64・v2 とも直した (複素数) |
| B189 | `Hypergeometric2F1[a,b,c,z]` の実数 z > 1 が INF (真値は複素数。切断線の下側: `Hypergeometric2F1[.5,.5,1.5,2.]` = ArcSin[√2]/√2 = 1.1107 − 0.6232 I) (pysad 自身の誤り。gs は正しい) 〔詳細〕 | hg.f・scipy | z > 1 の 2F1 (Regularized も) | 低 | 確定 (mpmath、ArcSin との閉じた式) | k64・v2 とも直した (切断線の下側の複素数) |
| B190 | `Hypergeometric1F1` の複素の z で \|z\| ≳ 12 から scipy が不正確。これを使う `Gamma[a,z]`・`GammaRegularized[a,z]`・`WhittakerM` の複素の z も同じ誤差 (pysad (scipy) の誤り。gs は正しい) 〔詳細〕 | scipy (pysad の複素の特殊関数) | \|z\| ≥ 6 の複素の 1F1・不完全ガンマ・WhittakerM | 低 | 確定 (mpmath。Kummer の変換 M(a,b,z) = e^z M(b−a,b,−z) の独立な経路とも) | k64・v2 とも直した (十進の多倍長のべき級数・連分数) |
| B191 | `HypergeometricU[a,b,z]` (実数) の scipy の値は z = 10 付近で相対 7e-11 の誤差 (`HypergeometricU[.5,.5,10.]`) 〔詳細〕 | scipy | z ≳ 10 | 低 | 確定 (mpmath) | v2 は a > 0 を積分表示 (`specfn_cx.hyperu_c`)。k64 は K64 のまま |
| B192 | `HermiteH[n, z]` の複素の z がエラー (pysad)。`LegendreP[ν, m, x]` の非整数 ν・正の整数 m (−1 < x < 1) が NaN (正則化した 2F1 の Γ(1−m) の極。例 `LegendreP[2.5,1,.3]` = −0.1292) 〔詳細〕 | D.n・pysad | 複素の Hermite、非整数 ν の Legendre | 低 | 確定 (mpmath、P_ν^m = (−1)^m (1−x²)^{m/2} d^m P_ν/dx^m の数値微分) | v2 は漸化式・(ν)_m の積を使う公式。k64 は K64 のまま (gs が誤り) |
| B193 | `ProductLog[z]` (z < −1/e) が NaN (真値は複素数の主枝)。分岐点 z = −1/e の近く (\|ez+1\| < 1e-6) は scipy が NaN を返す (`ProductLog[-1/E]` = −1) (pysad 自身の誤り。gs は正しい) 〔詳細〕 | scipy | z ≤ −1/e | 低 | 確定 (mpmath) | k64・v2 とも直した (複素数の主枝) |
| B194 | `Gamma[a,z]` の a ≤ 0、`GammaRegularized[a,z]` の a ≤ 0・実数 z < 0 が NaN (scipy の `gammaincc` が a < 0 を受けない。`Gamma[0,1.]` = E1(1) = .2194) (pysad 自身の誤り。gs は正しい) 〔詳細〕 | scipy | a ≤ 0、z < 0 の不完全ガンマ | 低 | 確定 (mpmath、漸化式 Γ(a+1,z) = aΓ(a,z) + z^a e^{−z}) | k64・v2 とも直した (漸化式) |
| B195 | `LerchPhi[z,s,a]` の z < −1 が NaN、0.9 ≤ \|z\| < 1 は 20000 項の級数で精度が落ちる (pysad 自身の誤り。gs は正しい) 〔詳細〕 | pysad | \|z\| ≥ 0.9 の実数 z | 低 | 確定 (mpmath、関数等式 Φ = a^{−s} + zΦ(a+1)) | k64・v2 とも直した (積分表示) |
| B196 | `PolyLog[2,z]`・`HarmonicNumber[x]` の小さい引数の桁落ち、`PolyLog[−n,z]` の \|z\| > 1 の NaN、`Binomial[n, k]` の負の整数 k の NaN (pysad 自身の誤りと gs の誤りが混ざる) 〔詳細〕 | pysad・scipy | 小さい z・x、負の整数次 | 低 | 確定 (mpmath、Li_{−n} の有理式) | v2 は級数・有理式。k64 は gs が正しい分だけ直した (gs が誤る 3 つは v2 のみ) |
| B197 | `Insert[list, x, -1]` と `StringInsert[s, x, -1]` の負の位置が 1 つずれる (Mathematica は末尾)。pysad の `StringInsert` の負の位置は gs とも違っていた 〔詳細〕 | gs・sadlist・fileops | 負の位置の挿入 | 低 | 確定 (gs と Mathematica の定義) | v2 は末尾から数える。k64 は gs と同じ (pysad の StringInsert の gs との不一致も直した) |
| B198 | `Table`・`Do`・`Sum`・`Product` の `{i, {a,b,c}}` (反復子が値のリスト) を gs は `General::wrongtype` で受けない。`Take[l, All]`・`Drop[l, All]` も受けない (Mathematica の書式) 〔詳細〕 | gs (Table の反復子) | 反復子・Take の All | 低 | 確定 (gs。Mathematica の書式) | v2 は受ける。k64 は gs と同じエラー |
| B199 | pysad 自身の誤り 5 点 (`Inner`・MapIndexed・決まらない条件・虚部が 0 の複素数・StringTake。gs は正しい) と、gs 側の誤り (`Inner` の行列・`x:_Symbol`・`Names`・`Sum[x^i,..]`) 〔詳細〕 | sadscript・sadlist・specfn | 上の入力 | 低〜中 ((3) は条件式の扱い) | 確定 (gs との照合と Mathematica の定義) | pysad の誤りは k64・v2 とも直した。gs 側の誤りは v2 が Mathematica の定義、k64 が gs |
| B200 | Touschek の損失率の基準 δ_old = 0 (K64 の `TouschekTable`・`touckf`、Piwinski 型、elegant も同じ) は、バンチ内の δ の分布を無視していて、損失率が 1〜5% 小さく出る 〔詳細〕 | `tintrb.f` touckf・`TouschekTable` (δ_old = 0 の kick)、emit.n `TouschekF` | Touschek 寿命の絶対値 (受容が σδ の 5〜15 倍のとき 1〜5%) | 低〜中 | 確定 (2 粒子の対のモンテカルロと 3 次元の積分) | k64 は K64 のまま (δ_c = 0)。v2 は既定をバンチ内の δ の分布つきにした (`->False` で戻せる) |
| B201 | `DynamicApertureSurvey` の `ExpandElementValues` の既定 True は、補正磁石の成分ごとの値 (K0・位置ずれ DX・DY) をファミリーの代表の値に揃えて消す 〔詳細〕 | Packages/dapert.n の既定 `ExpandElementValues->True` | 成分ごとに値を変えた状態 (誤差・補正) のリングの DynamicApertureSurvey | 中 | 確定 (gs で再現) | k64 は既定 True のまま (gs と同じ)。v2 は既定を False にした |
| B220 | 端の面の手前・先の自由な飛行の行程が tan(e)·x の 1 次だけ (硬い端の面を横切る点は px にも依る) 〔詳細〕 | photons.f の tradke・tradk を呼ぶ tbende・tsteee・tmulte・tsteer ほか | 厳密な行程との差は px tan e · x tan e (K0 = 0.06 rad・AE = 0.3 の極で 1.8%)。リングの減衰率は AE = 0.1 で 5e-5 (相対) | 低 | 確定 (硬い端の厳密な放射つき写像との比較: 行が 1e-12 以下で一致) | v2 で修正 (`perfkern.edge_free`・`edge_len`: CALC・Emittance[]・追跡の全ての端の角)。k64 は K64 のまま |
| B221 | 追跡 `tsteer` (ANGLE=0 の BEND) の端が薄い蹴りで、CALC・Emittance[] の `tsteee` の端の鎖 (厳密) と別の模型。MULT の端 (tmulke の apsi) も同じ薄い蹴り 〔詳細〕 | tsteer.f・tmulti.f・tmulte.f (tsteee.f は厳密) | 追跡 `tsteer`・MULT は K0³ tan²e の次数で外れ、ヤコビアンが K0² tan²e 違う (K0 = 0.006・AE = 0.3 で追跡と CALC のチューンが 1e-4) | 中 (K0 が大きいとき) | 確定 (硬い端の厳密な写像との比較) | v2 で修正 (tsteer の端を CALC と同じ厳密な鎖にした。MULT の端は B223)。k64 は K64 のまま |
| B222 | 誤りではないと確認 (B115・B143 の記述の訂正): CALC の分散が K0 の極の分散の発生を含まないように見える件と、AE のある極の Jx が厳密な硬い端より +1.0%・+2.0%・+2.7% 大きい件 〔詳細〕 | qtwiss・tsteee・tmulte (K64)、独立な基準の作り方 | (1) EPX は正準運動量の分散で、角度の分散とは定義が違うだけ。(2) Jx の差は基準側 (四極のフリンジと U0 の定義) の差だった | — | 確定 | 変更なし (CALC の δ 列に K0 は足さない。RADINT の極の補正 (B115) は別に要る) |
| B223 | MULT (tmulte・tmulti) の端の角 AE1・AE2 が、面を z = 0 の平面にした薄い蹴りだけ (実際の硬い端は面 z = X tan e で磁場が始まる・終わる) 〔詳細〕 | tmulke.f・tmulti.f | K0³ tan²e の次数で外れる。MULT 3 極のリングのチューンが厳密解より AE = 0.1・0.3 で 2.9e-4・2.5e-3 違う | 中 (K0 が大きいとき) | 確定 (硬い端の厳密な写像 (K1 = 0 は解析解、K1 ≠ 0 は ODE) との比較) | v2 で修正 (面までの直進と本体の場の写像の合成。CALC・Emittance[]・追跡)。k64 は K64 のまま |
| B224 | `tradke` の D・B の更新は、区間の行列がシンプレクティックであることを前提にした逆行列の式を使う。厳密な硬い端 (B223) の MULT の端の写像は K1 ≠ 0 でシンプレクティックでない 〔詳細〕 | photons.f の tradke (pysad: `perfkern.tradke_db`) | δ の行が数値微分の 2〜3 倍ずれ、K1 < 0 の MULT の AE のある Emittance[] の ΔJx が −0.011 になっていた | 中 (K1 ≠ 0 の MULT の極) | 確定 (数値微分との一致、ANGLE=0 の BEND の端の鎖との比較) | v2 で修正 (厳密な逆行列を使い、MULT の端に薄い蹴りの縦成分を足した: B292)。k64 は K64 のまま |
| B225 | `FRINGE = −1`・`−2` のステアリング (ANGLE=0 の BEND): CALC・Emittance[] の `tsteee` は反対側の端の鎖を飛ばすのに、追跡の `tsteer` は両方の端を入れる 〔詳細〕 | tsteee.f・tsteer.f | AE = 0 でも追跡と CALC の y のチューンが FRINGE = −1・−2 で 2e-5・3e-4 違い、AE = 0.3 では x・y とも 1e-3 違う | 低 (FRINGE = ±1・±2 の使用は稀) | 確定 (追跡の一周写像の固有値と CALC のチューン) | v2 で修正 (追跡も CALC と同じく反対側の端を飛ばす。CALC の側が正しい)。k64 は K64 のまま |
| B226 | K64 の四極の本体の積分器 (tsolqu・tsolque) の刻みの限界: Strang 分割の 2 次の誤りで、刻み数が軌道ずれの大きさに依らない 〔詳細〕 | tsolque.f・tsolqu.f | 軌道が x = 3 mm・px = 2 mrad ずれた四極 1 台のヤコビアンが厳密な写像と CALC 1.8e-7・追跡 7e-7 違う。追跡と CALC のチューンが K0² で増える差の原因 | 低 (軌道ずれ 100 µm 以下で 1e-9 以下) | 確定 (四極 1 台の厳密な写像 (RK4) との比較) | v2 で直した (4 次の Yoshida の合成。刻みの基準は B243)。k64 は従来とビット単位で同じ |
| B227 | 追跡の放射の刻み (`ndivrad`、要素の EPS の既定) が粗く、放射つきの追跡の一周写像から求めた Jx (減衰の分配) が刻みの誤りで 0.27% 小さい 〔詳細〕 | tradk を呼ぶ tsteer・tbend・tmulti ほか (K64 の追跡の刻み) | 24 セルの FODO + 3 極 (3 GeV): 追跡の Jx は既定の刻みで 0.9272、EPS = 0.01 で 0.9294。Emittance[] は 0.9296 に収束 | 低 | 確定 (EPS の走査) | 直していない (v2 でも K64 の刻み。細かくすると放射つき追跡が遅くなる。EPS を台本で与えれば近づく) |
| B230 | QUAD・MULT の本体の運動量の向きの磁場 (1+a)B∥ ds が入らない (B165 の続き)。SEXT・OCT など薄いキックとステアリングは元から正しい 〔詳細〕 | tsolqur・tmulti (追跡)、tquade・tmulte (Emittance[]) | 0.5 GeV・L = 0.4 m の QUAD (k = 1 1/m²) で z 軸まわりのスピン回転 R01 が Maxwell 場の積分と 1.0e-5 (座標の 2 乗に比例) | 中 | 確定 (Maxwell 場の中の Thomas-BMT の数値積分 `tests/_spin_maxwell_indep2.py`) | v2 で修正 (追跡・Emittance[]。R01 の誤差 1e-5 → 3e-9)。k64 は K64 のまま |
| B231 | **刻みが 1 つ (ndiv = 1: 弱い四極) の追跡の四極で、入口の +ψ を出口の −ψ が上書きして落とす**: tsolqur は `bsi = akk x y` (入口、n = 0) の後、最後の刻み (n = ndiv − 1) で `bsi = −akk x y` と代入する (= でなく +=)。ndiv ≥ 2 では別の刻みなので影響しない | tsolqur (tsolqu.f) | k = 1 1/m²・L = 0.4 m の QUAD (ndiv = 1) で入口の ψ = 4e-6 の分 R01 がずれる | 低 | 確定 (B230 の独立な基準で ψ の入口分だけ残る) | v2 で修正 (足し算にする)。k64 は代入のまま |
| B232 | RF の同期位相の損失の比べ方: エネルギー損失でなく運動量損失 Δp c を空洞の電圧と比べ (β < 1 で同期位相が 1/β 倍ずれる)、電荷も掛けない 〔詳細〕 | emit6d の `_trf0_update`・`temit` の phirf・`tcod` の初期の z (tturne.f の update) | 3 GeV/c の陽子で、同期位相の 1 周の δ の閉じ方が 0.05 (β = 0.954 のぶん)、電荷の因子を含めると 1e3 | 中 (陽子・イオンのみ) | 確定 (同期位相の追跡 1 周で δ が閉じること) | v2 で修正 (`emit6d._u0_energy`。γ < 300 のみ)。k64 は K64 のまま |
| B233 | PhotonList の光子のエネルギーに β が無い (光子のエネルギー = β Δp c。β < 1 では 1/β² 倍) 〔詳細〕 | tphrec・tphotonlist (photons.f) | 3 GeV/c の陽子で光子の総和が損失の 1.10 倍、6 GeV/c で 1.025 倍 | 低 (陽子・イオンのみ) | 確定 (独立な基準: 光子のエネルギーの総和 = 粒子が失ったエネルギー。v2 は 2e-3 以内) | v2 で修正 (電子 γ ≳ 600 には入れない)。v2 は方向を単位球に載せる |
| B234 | SOL 領域内の四極の本体の運動量の向きの磁場が入らない (B146 の続き): 領域内の QUAD の縦磁場の積分は螺旋の bz·al だけ (+ DISFRIN=0 の端の ψ) で、本体の横磁場の B∥ が無い 〔詳細〕 | tsolqu.f (bz ≠ 0)・tquade | 0.3 GeV・BZ = 3 T・L = 0.4 m・K1 = 0.3 の QUAD で、Maxwell 場・硬い端の積分と 5.5e-6 (座標の 2 乗に比例) | 低 | 確定 (一様なソレノイド場 + 四極の Thomas-BMT の積分。B146 の DISFRIN=0 の ψ は物理的に正しい) | v2 で修正 (追跡・Emittance[]。1e-6・5e-7 以内)。k64 は K64 のまま |
| B235 | 追跡の BEND のスピンの歳差の分け方が 1 次精度 (刻みの偏向角に比例する誤差)。K64 の放射の刻みは 0.5 GeV の 15° 扇形で 5° の 3 刻み 〔詳細〕 | sprot・tradk (photons.f) と tbend の ndivrad | B165 を入れた後の dR/dpy の R12・R21 が単一 BEND (15°、L = 1.2 m、0.5 GeV) で 1.2e-2・1.3e-2 (刻みに比例) | 低 | 確定 (B165 の独立な基準 `_spin_maxwell_indep.py`) | v2 で修正 (POL ON の追跡は 1 刻みの偏向角を 5e-3 rad 以下に刻む)。k64 は K64 のまま |
| B236 | 誤りではないと確認 (B145 の再分類): `tsteer`・tmulti の F1 (fb1 ≠ fb2) の x の差は δ に依らない定数で、K64 は「フリンジが設計軌道を動かさない」と基準軌道を定義している 〔詳細〕 | tsteer.f・tmulti.f | 上記 | — | 確定 (独立な基準 `_p3_indep.maxwell_steer`) | 変えない (模型の取り方。k64・v2 とも同じ) |
| B237 | pysad 自身の誤り (K64 のバグではない): `Bend.transfer_matrix` が K0 ≠ 0 かつ ANGLE ≠ 0 の BEND で場の角 ANGLE + K0 を使わない 〔詳細〕 | `elements.Bend.transfer_matrix` (adtsdirect・ampnf・bendnl の光学が使う) | K0 = 0.004・ANGLE = 0.1 で分散 (x の δ 列) 4%、4×4 で 4e-4 | 低 | 確定 (追跡の写像の COD = 0 での微分) | v2 で修正 (CALC の `_bend_element_cod_matrix` を返す)。k64 は旧式のまま |
| B238 | SOL 領域内の CAVI の TRPT の加速で POL (スピン追跡) が使えない (SADError)。高速追跡 (POL なし) は対応済み 〔詳細〕 | `track6._tsol_region_v2` | POL + TRPT + RFSW + SOL 内の CAVI | 低 | 確定 (一様な E_z + 一様な B_z の中の運動方程式・Thomas-BMT の積分) | v2 で実装 (積分と 8e-6)。加速で向きが変わる分のスピンの回転の差 θ/(γ+1) は直していない |
| B239 | 短い磁石 (偏向角 θ γ ≲ 1) と硬い端の磁石の端の放射: K64 (v2 の B167 も) の光子数・エネルギー分布は長い円軌道のスペクトルで、低い γ では 1 台ごとの放射は短い磁石の放射 (端の放射・干渉) になる 〔詳細〕 | tradkn・tradke | 未定量 | 低 (陽子・低 γ のイオンのみ) | 基準が取れない (硬い端は発散し、模型に一意な基準が無い) | **直さない** (docs/31 に限界と誤差の目安を書く)。電子 (θ γ ≫ 1) は影響なし |
| B240 | Emittance[] の 6 極・8 極 (L ≠ 0) が放射もスピンの歳差もしない (K64 の tthine は enarad = .false.。追跡 tthin は放射・歳差させる) 〔詳細〕 | tthine (tturne.f:592) | 0.5 GeV・K2 L = 24 1/m²・座標 3 mm の SEXT で spin 回転行列が Maxwell 場の積分と R12 3.5e-4 (歳差全体が欠ける) | 中 (脱偏極・COD の誤差があるリング) | 確定 (B230 と同じ Maxwell 場の Thomas-BMT) | v2 で修正 (`emit6d._tthine(enarad=True)`)。k64 は K64 のまま |
| B241 | 追跡の MULT の ROTATE (tsolrot) がスピンを回さない (pysad 自身の欠け。K64 の tsolrot は calpol でスピンも回す) 〔詳細〕 | track6._tmulti_ens | MULT (ROTATE = 0.2、DX = 0.5 mm) で spin 回転行列が Maxwell 場の積分と全体で 5.7e-4 | 低 | 確定 (B230 の基準に rot・dx を入れた Maxwell 場) | v2 で修正 (入口で回し、出口で戻す)。k64 は旧式のまま。試験 `test_body_bpar_tracking_and_emittance[mult_rot]` |
| B242 | 端の縦磁場の積分 ψ (bsi・bsir0) が運動量 (1+δ) で規格化されない (B58・B64・B165 の続き) 〔詳細〕 | tradk の sprot・tradke (photons.f) | δ = 0.02 の QUAD で R01 が Maxwell 場の積分と 1.2e-7。スピン軌道結合の δ 微分に効く | 低 | 確定 (B230 の独立な基準に運動量 (1+δ) の粒子を入れた) | v2 で修正 (`track6._sprot` と `spin.tradke_spin` で bsi・bsir0 を (1+δ) で割る)。k64 は K64 のまま |
| B243 | K64 の CALC (tsolque) と追跡 (tsolqu) の四極の本体の刻みの基準が違う (CALC ε = 0.1、追跡 ε = 0.2) 〔詳細〕 | tsolque.f・tsolqu.f | 軌道がずれた四極 (ステアリング K0 の閉軌道) | 低 | 確定 (B226 の 1 台のヤコビアンの比較) | **v2 で緩和** (B226 の 4 次の合成。追跡の ε を 0.1、CALC の ε を 0.05 にして、追跡と CALC の 1 台のヤコビアンの差は 5.3e-7 → 7.4e-9)。k64 は K64 のまま |
| B250 | tbendi (K1≠0 の BEND の追跡・CALC) の `xsxkx` (行路 z の積分に入る) の符号が、akxsq < 0 の枝 (K1 > 0 の集束) で他の枝と逆 〔詳細〕 | tbendi.f の tbendiinit | 行路 z だけ (ASTRID2 の BH で 3e-7 δ m) | 低 | 確定 (連続な式との比較) | v2 で修正 (追跡・Emittance[]・CALC を連続な式にした)。k64 は K64 のまま |
| B260 | K64 の `qcod` (周期閉軌道の探索) は収束の保証がない (最大 10 回の、大域化のない Newton 法。収束しなければ最後に評価した点のまま続行する) 〔詳細〕 | `qtwiss.f` (qcod) | 誤差の大きい低エミッタンスのリングで破綻する (KEK-LS v03_68 に誤差を 1.5 倍で与えると、gs でも COD がゼロ・チューンが設計値のままになる) | 中 (誤差の大きいリングだけ。収束しなくても計算が続く) | 確定 (gs で再現した例は詳細の項。基準は追跡の写像の不動点) | v2 は K64 の反復が収束しなかったときだけ `lattice._qcod_robust` にフォールバックする。k64 は不変 (gs と同じ失敗を再現) |
| B270 | pysad 自身の誤り (K64 のバグではない): 台本の `Emittance[]` (`emit_extra._turn_record`) が、L ≠ 0 の 6 極・8 極に v2 の B240 を渡さない 〔詳細〕 | pysad/emit_extra.py | v2 で POL ON の台本の Emittance[] (軌道が 6 極の中心からずれるとき): ASTRID2 の SpinTune の差 3.6e-3 | 中 | 確定 (台本の `SpinTune` が `emittance6d` の nup と 1e-9 以内) | **v2 で修正** (`_tthine(st, el, enarad=True)`。試験 `test_v241_pol_fluc.py::test_b270_*`) |
| B290 | ANGLE=0・K1≠0・K0≠0 の BEND (B02) の原因: 追跡 `tbend` の `tmulti` 呼び出しは rtaper = 0 を渡し、CALC・Emittance[] の `tbende` の `tmulte` 呼び出しは引数が 2 個足りない 〔詳細〕 | tbend.f:584・tbende.f:403 | gs の追跡はこの BEND を長さ L のただのドリフトにする。CALC (Twiss・Emittance[]) は SIGSEGV で落ちる | 中 (補正用の複合機能磁石に使うと CALC が落ちる) | 確定 (実行とソースの引数の数) | 直す (v2・k64 とも): 同じ K0・K1・L の MULT と同じ値で計算する (gs の MULT と全桁一致) |
| B291 | 6 極・8 極 (L≠0) と MULT の n ≥ 2 の端の非線形フリンジ ttfrin が CALC・Emittance[] に入らない (追跡は入れる) 〔詳細〕 | tthine.f・tmulte.f (追跡: tthin・tmulti の ttfrin) | 軌道が 6 極の中心からずれると、CALC・Emittance[] の一周写像が追跡とずれる (ステアリング K0 = 0.012 でチューンが 1.9e-3 違う) | 中 (軌道誤差のあるリングの 6 極) | 確定 (追跡の一周写像の固有値と CALC・Emittance[] のチューン) | v2 で修正 (追跡と同じ式を入れる。差 1.9e-3 → 4e-5)。k64 は K64 のまま |
| B292 | MULT (ANGLE=0) の硬い端 (AE1・AE2) の縦方向の収束 (Maxwell の項) の誤り 2 点 (水平の傾き θ への依存が無い、K1 以上の項の式) 〔詳細〕 | lattice._mult_sequence・track6._mult_edge_ykick | K0 = 0.06・AE = 0.3 の MULT の出口で py/y が 1.9% 小さい。K1 = 0.4 では py が 4e-7 ずれる | 低 (大きな K0 と端の角を同時に持つ MULT・ステアリング) | 確定 (Maxwell 場の中のローレンツ力の数値積分) | v2 で修正 (蹴りを −(tan(e + sgn·θ) − tan(sgn·θ))·Im ψ に直す)。k64 は K64 の薄い蹴りのまま |
| B320 | WSPAC ON の CALC・CALC6D の NaN と 4 次元 CALC の `Horizontal/Vertical Unstable` の原因 (B133 の追究): `twspace` が垂直のエミッタンス 0 のリングで NaN。4 次元の CALC (`qwspac`) は弱い空間電荷でも Unstable と報告する 〔詳細〕 | tintrb.f (twspace・qwspac)・qtwiss.f | WSPAC の光学の CALC (4 次元) が使えない。CALC6D は結合のあるリングだけ | 中 | 確定 (gs で再現。(2) は原因未特定) | v2 は CALC6D と RFSW ON の CALC (4D) に空間電荷を入れる。εy = 0 では `SpaceChargeError`。k64 は入れない |
| B321 | 領域の外の SOL (BOUND=0、BZ≠0) を、追跡 (tsol) は領域の始点として扱い、幾何 (tsgeo)・光学は扱わない (K64 の内部の不整合)。CALC は SIGSEGV 〔詳細〕 | tsol.f・tsgeo.f・tturn.f | BOUND=0 の SOL が領域の外にあるラティスで、追跡と幾何・光学が別の領域を見る | 低 | 確定 (gs で再現) | 追跡は gs と同じ (両モード)。Twiss・CALC・幾何は NotImplementedError (基準が無い) |
| B322 | MAIN の FOURIER 解析 (`wjfit`) の係数の表の範囲外参照と、共鳴項の埋め残し (未定義の読み出し)。gs は MAIN の TRACK が SIGSEGV で動かず、基準は K64 の Fortran を gfortran で組んだもの 〔詳細〕 | wjfit.f・wfres.f | 小さい MAXORDER・大きい ADDTERMS の表示に意味のない値が出る (K64) | 低 | 確定 (Fortran を直接実行して確認) | pysad は範囲外参照を再現せず、表の空きは 0、埋め残しの共鳴項は `(0, 0, 0)` の組にする (両モード) |
| B323 | 四極・K1≠0 の MULT の線形フリンジの係数 F1 の符号を、追跡 (`tsetfringep`) が捨てる (CALC の `tqlfre` は残す)。F1 < 0 で追跡と CALC が食い違う 〔詳細〕 | tffs.f・tqlfre.f・tquad.f | F1 < 0 の四極・MULT (K1≠0) の追跡と、CALC・Emittance[] の 1 周写像の不一致 | 低 (F1 < 0 は通常使わない) | 確定 (gs・独立な数値積分) | v2 は直した (`track6._tsetfringep`。F1 ≥ 0 は k64 とビット同一)。k64 は K64 のまま (gs と同じ) |
| B324 | 偏向磁石の端の Maxwell フリンジ (`tbedgemaxwell`) の COD の更新が、因子 p = 1+δ を Δx と Δz で落とす (追跡 `tbendcore` と CALC 自身の解析行列は落とさない) 〔詳細〕 | tbfrie.f・tbend.f・tbende.f | CALC・Emittance[] の BEND の COD の更新 (δ ≠ 0 かつ y ≠ 0 のとき)。追跡と CALC の閉軌道の不一致 | 低 (δ y²/(2ρ) の程度) | 確定 (gs・ローレンツ力の積分・解析行列との整合) | v2 は直した (Δx = bf·p²、Δz = −bf·px·p。δ = 0 は k64 とビット同一)。k64 は K64 のまま (gs と同じ) |
| B325 | `CHROMATICITY` コマンド (`tfchro`) は BEND を数えず、単位が 4π·ξ なので、偏向磁石のあるリングの色収差 dν/dδ にならない (ヘルプの仕様どおりで K64 の誤りではない)。pysad 側の `Lattice.chromaticity()` も同じ理由でずれていた 〔詳細〕 | tfchro.f (CHROMATICITY)・pysad `Lattice.chromaticity` | CHROMATICITY の TOTAL を色収差として読むと、偏向磁石のあるリングで違う (水平 8%、垂直 34%) | 中 (pysad 側)・低 (K64 側。ヘルプの仕様) | 確定 (gs・追跡) | コマンドは両モードとも変えない。`Lattice.chromaticity()` は両モードとも直した |
| B326 | CALC・Emittance[] の厚い 6 極 (`tthine`、2 次の分割) は、動いた閉軌道のまわりの線形化で、追跡 (`tthin`、4 次の力勾配型) とずれる 〔詳細〕 | tthine.f (CALC)・tquad.f (tthin) | 厚い 6 極のあるリングで、CALC の dν/dδ・フィードダウンが追跡と O(K2·x_co·L²) ずれる (K2 L = 0.4 で 4e-4 (相対)) | 低 (数値精度の差) | 確定 (gs の CALC と追跡・薄い 6 極への分割の極限) | v2 で修正 (CALC・Emittance[] の厚い多極を、追跡と同じ 4 次の分割にした)。k64 は K64 のまま |
| B330 | CAVI の端の収束・端のエネルギー変化に 1/β が無い (`tcavfrin`・`tcavfrie`) 〔詳細〕 | tcav.f `tcavfrin`・tcave.f `tcavfrie` | 低エネルギーの CAVI (FRINGE ≥ 0、DISFRIN = 0) の追跡・CALC・Emittance[]。0.6 MeV/c で端の収束が 24% 不足 | 低 (リングの空洞は β ≈ 1。入射器・低エネルギー) | 確定 (gs・独立な数値積分) | v2 は直した (粒子の β = p/h の 1/β を kick とエネルギー変化にかける)。k64 は K64 のまま (gs と同じ) |
| B331 | ANGLE ≠ 0 の MULT で、FB1・FB2 による長さ L' の補正が二重に入る (`tffs.f:1368` と `tmulta.f:82-90`) 〔詳細〕 | tffs.f:1368・tmulta.f:82-90 (・:327-333) | FB1・FB2 ≠ 0 かつ FRINGE = 1・2・3 の ANGLE ≠ 0 の MULT の追跡 (本体が二重に短くなる。F1 = 0.5・φ = 0.3 で x・z が 3e-7・2e-8) | 低 | 確定 (gs) | v2 は直した (`multa.k_multa` の 2 回目の補正を省く。MULT が BEND と全桁一致)。k64 は K64 のまま (gs と同じ) |
| B332 | CAVI の端 (`tcavfrin`) が、端のエネルギー変化で p を変えるのに q = p_x/p を再スケールしない (追跡写像がシンプレクティックでない) 〔詳細〕 | tcav.f `tcavfrin` | 端付き CAVI の追跡の δ・px の高次。リングの空洞 (3 GeV/c) では 1e-8 | 低 (低エネルギー・大振幅) | 確定 (gs ヤコビアン) | v2 は直した (dh のあと `px *= p1r/p2r`、`py` も)。k64 は K64 のまま (gs と同じ) |
| B333 | SOL 領域内の QUAD (`tsolqu`・`tsolqum`) の ΔH の運動量の回転が、更新後の px を py の更新に使う (運動量の面積が縮む。シンプレクティックでない) 〔詳細〕 | tsolqu.f:122-123・tsolqum :302-303 | SOL 領域内の QUAD (bz ≠ 0、MULT の K1 も) の追跡の傾きが大きい粒子 (px = 0.1・bz = 1.3 /m・ℓ = 0.4 m で運動量の面積が 3e-6 縮む) | 低 | 確定 (gs ヤコビアン) | v2 は直した (pyi を更新前の pxi で計算)。k64 は K64 のまま (gs と同じ) |
| B334 | UND の z の更新に −dv·L が無い (δ ≠ 0 の粒子の z が DRIFT と dv·L だけ違う。R56 = L/γ² が欠ける) 〔詳細〕 | undulator.f:109 | UND (磁場なし) を通る δ ≠ 0 の粒子の z (低エネルギーほど大きい) | 低 (3 GeV で 2.9e-11 m) | 確定 (gs) | v2 は直した (`z −= dv·L`)。k64 は K64 のまま (gs と同じ) |
| B335 | ビームストラールングの光子エネルギーの逆引き表 (`mkbesseltab`) の累積が矩形則で、soft な裾を捨てて規格化する 〔詳細〕 | bbstrhl.f `mkbesseltab`・:394-410 | BEAMBEAM の BSTRL ≥ 1 の光子のエネルギー (平均損失 +1.6%、量子励起の二乗 +2.6%) | 低 | 確定 (gs の光子の一致 + 厳密な積分) | v2 は直した (`beambeam._besseltab_v2`: 台形則 + 裾。+0.016%・+0.046%)。k64 は K64 のまま (gs と同じ) |
| B336 | `tradke` のスピンの回転ベクトルの z 成分の微分 `dbtz` が pr² でなく pr で割る (誤植。gs では確認できない) 〔詳細〕 | photons.f:1550 | δ ≠ 0 の閉軌道・分散のある偏向磁石の Emittance[] (POL) のスピン軌道結合 (脱偏極・運動論的偏極の元)。δ = 0.05 で z 行が 13% | 低 (δ ~ 1e-3 で 0.3%) | 確定 (代数的な不整合 + 追跡の差分) | v2 は直した (`spin.tradke_spin`。`spin.DBTZ_PR2` で戻せる)。k64 は K64 のまま |
| B337 | `tsolrot` の傾いた枝 (SOL 領域内の MULT・QUAD の CHI1・CHI2・DZ、Bz ≠ 0) で、位置・運動量の更新の dcosphi の符号が面の条件の式と逆 〔詳細〕 | tsol.f:83-100 (tsolrot) | SOL 領域内の傾いた (CHI1・CHI2・DZ ≠ 0) MULT・QUAD の追跡 (入口・出口で恒等でない。px = 0.05・bz = 1.3 /m で 6.5e-6) | 低 | 確定 (gs。独立な基準は恒等写像) | v2 は直した (領域内の傾いた MULT を実装し、入口の更新の dcosphi の符号を `tdrift` と同じにした)。k64 は K64 のまま (gs と同じ) |
| B340 | K1 ≠ 0・ANGLE ≠ 0 の MULT で、FB1・FB2 の端 (線形のフリンジ) が MULT の途中にも入る (`tbendi` が mfr を見ない) 〔詳細〕 | tmulta.f:148,236・tbend.f:595・tbendi.f:73,159 | ANGLE ≠ 0・K1 ≠ 0・FB1・FB2 ≠ 0 (F1 の端) の MULT の追跡 (F1 = 0.5・φ = 0.3 で y が 7e-5 級) | 低 | 確定 (gs。v2 の修正後に MULT が gs の BEND と一致) | v2 は直した (`multa.k_multa` が前半に fb2、後半に fb1 を渡さない)。k64 は K64 のまま (gs と同じ)。RAD ON・CALC は未確認 |
| B341 | pysad 自身の誤り (K64 のバグではない): Polarization の側帯の和 (`spin.sideband_depolarization`) が、放射減衰の弱いリングで kmax = 3e5 周で打ち切られ、チューンの 1e-6 の変化に P が数 % 動く 〔詳細〕 | pysad/spin.py | v2 の Polarization (SIDEBAND ON、既定) で、減衰が弱いリング (傾いた MPW の ASTRID2 で脱偏極率が 0.2080 → 0.2176) | 中 (P が 1% 動く) | 確定 (和を収束させ、厳密な線形の脱偏極率に一致) | v2 で修正 (打ち切られたとき、変調あり − 変調なし (同じ K) の差だけを厳密な線形の値に足す) |
| B342 | 端の縦磁場 ψ の歳差を本体の回転と 1 回で回す (B137 の原因): 回転の非可換で、1 刻みの偏向角に比例する誤差が残り、BEND を断片に切ると D が動く 〔詳細〕 | tradk の sprot・tbendcore・tbendi (追跡)、tbende (Emittance[]) | B137 の項。BEND 1 本を 2・8・24 本に切ったときの R の差は K64 の足し方で 4e-6・3e-5・7e-5 | 中 | 確定 (Maxwell 場の基準で D の y の列を比べた) | v2 で修正 (入口・出口の ψ を本体の前後の独立な回転として掛ける。BEND のみ)。QUAD・MULT・SOL の端は未確認で未対応。k64 は K64 のまま |
| B343 | Emittance[]・EMIT の BEND (K1 = 0) は、出口のフリンジ F1 の 2 つの断片のうち 1 つめの放射を呼ばない (入口と、K1 ≠ 0 の分岐は断片ごとに放射する) 〔詳細〕 | `tbende.f` (tbende の K1 = 0 の分岐: 出口の `tbendef1` に `enarad = .false.`) | F1 つきの BEND で U0 が小さい (24 台の偏向磁石のリング、L = 1 m: F1 = 0.1 で −3.2%、0.2 で −6.7%)。σE の減りも足りない。K64 自身の追跡 (RAD) の損失とも合わない | 中 | 確定 (線形の立ち上がりの式 U0 ∝ L − F1/3、K1 → 0 でつながらないこと、追跡との不一致) | v2 で修正 (1 つめの断片も放射する)。k64 モードは K64 のまま |
| B344 | 追跡の QUAD は、線形フリンジ F1 の放射の呼び出しで、長さの引数にフリンジの係数 (−\|K·F1²\|/24) を渡す。F1 による放射の減りが入らない (Emittance[] の経路も同じ値) 〔詳細〕 | `tquad.f` (`tradk(…, f1in, …)`) | F1 つきの QUAD の追跡の放射損失が、勾配が線形に立ち上がる模型より大きい (L = 0.4 m、K1 = 0.8、F1 = 0.1 で約 9%) | 低 | 推定 (軌道に沿った古典放射の積分との比較。F1 の場の形は、BEND の追跡と四極の線形フリンジの式からの読み) | 未修正 (両モードとも K64 のまま) |
| B345 | CALC・Emittance[] の BEND (ANGLE ≠ 0、K1 ≠ 0) は、両端の四極成分の非線形フリンジを掛けない (追跡 `tbendi` は `ttfrin` を両端で掛ける) 〔詳細〕 | `tbende.f` (CALC・Emittance[])・`tbendi.f` (追跡: `ttfrin(…, 4, ±ak, al, 0)`) | 複合機能の偏向磁石のあるリングで、δ ≠ 0・COD のある閉軌道のまわりの CALC の光学が、追跡の写像のヤコビアンと K1·x0² の大きさで食い違う。チューンで δ² に比例 (ASTRID2、δ = 2%: νx 4.9e-5、νy 6.3e-4。2 次の色収差の 3%) | 低 | 確定 (受け取ったままのソース、要素ごとの CALC の行列と追跡のヤコビアンの比較、運動方程式の独立な積分、解析式) | v2 で修正 (CALC・Emittance[] に、追跡と同じ条件でフリンジとその線形化を入れる)。k64 モードは K64 のまま |
| B346 | CALC・Emittance[] の F1 つき (FRINGE ≠ 0) の K1 ≠ 0 の BEND は、積分した K1 を長さの補正 (alcorr) の前の長さ al0 で配る (追跡 `tbendi` は補正の後の al)。積分した K1 が al/al0 倍に減る 〔詳細〕 | `tbende.f` (`akx=ak*alx/al0`、`rbc=1.d0-fs/al0`)・`tbendi.f` (`akxn(n)=ak*alx(n)/al`) | フリンジ F1 つきの複合機能の偏向磁石のあるリングで、設計軌道 (δ = 0) の CALC のチューンが、K64 自身の追跡と合わない (ASTRID2 の偏向磁石に F1 を足した変形: F1 = 0.05 m で νy 5.9e-4、0.2 m で 7.3e-3)。差は F1 の 2 乗に比例 | 中 | 確定 (受け取ったままの gs の CALC と TrackParticles の比較、ソース、積分した K1 の比 al/al0 の見積もり) | v2 で修正 (CALC・Emittance[] も補正の後の al で配る)。k64 モードは K64 のまま |
| B347 | 追跡の量子励起 (FLUC) の光子数のポアソン抽出 `tdusrn` は、累積確率が 0.9999 を超えると打ち切る。期待光子数の小さい刻みで光子数が切り詰められ、放射の平均の損失と励起が小さくなる 〔詳細〕 | `drndsr.f` (`tdusrn`・`tdusrnpl`: `if(pn .gt. cutoff) exit`、`cutoff = 0.9999d0`) | 1 刻みの期待光子数 N < 0.0141 のとき光子は最大 1 個で、平均の損失が N/2、励起 ⟨δ²⟩ が 0.73 N だけ小さい (最大 0.7%・1.0%)。K1 ≠ 0 の BEND (1 mrad ごとに分割) では 0.69 GeV 以下で該当 (0.58 GeV・周長 45.7 m のリングで、FLUC の平均の損失が NOFLUC より 0.59% 小さい)。3 GeV では 0.06% | 低 | 確定 (受け取ったままの gs の FLUC と NOFLUC の 1 周の損失、切り詰めたポアソン分布の式、抽出の式のモーメントの数値積分) | v2 で修正 (打ち切らない)。k64 モードは K64 のまま |

## 1. 落ちる・動かない (重要度 高)

### B01 MAIN の TRACK が SIGSEGV で落ちる

- 現象: MAIN 部で `EMIT USE=RING;` に続けて `TRACK USE=RING NPART=5 TURNS=10;` を実行すると、フラグ一覧 (RFSW RADCOD RAD ... SMEAR) を表示した後に `Program received signal SIGSEGV`。`NPART=1 TURNS=-1` でも同じ。`NX=(1,2)` のリストは `*** $TRACK *** list is not allowed` で拒否される (`NX=1` と書けば通るが、その後同じ場所で落ちる)。MAIN の `EMIT` は `Use EMIT_TANCE or Emittance[] within FFS.` と言うだけで何も計算しない。
- 再現: [`docs/history/work_main_track.md`](history/work_main_track.md) §3 の最小スクリプト。
- 期待される動作: 古典 SAD と同様に `EMIT` が正規モード行列 r・閉軌道・EMITX/Y/Z・SIGE を作り、`TRACK` が追跡する。少なくとも未設定のとき SIGSEGV ではなくエラーメッセージを出す。`NX=(1,2)` の形式も古典 SAD では許される。
- 原因: バックトレースを `nm` (obj/AMD64-Linux5/sad1.exe) で引くと `toplvl_ → doact_ → acttra_ → track_ → tracka_ → __trackdlib_MOD_tinip` (+0x1db)。`tinip` の `tmap(xa,-1)` が `use temw, only: rn=>r` の行列を使うが、MAIN の EMIT が r を作らないので未設定。FFS 内で `EMIT` すれば r はできるが、FFS から MAIN に戻って `TRACK` を実行する経路がない (`END;` の後は SADScript の対話、`GetMAIN["file"]` はファイルを SADScript として読む)。
- 影響: MAIN の `TRACK` の参照出力が K64 では取れない。
- 重要度: 高 (落ちる)。
- pysad での扱い: ActTra.f → track.f → tracka.f を直訳して [`pysad/maintrack.py`](../pysad/maintrack.py) に実装 (EMIT は古典の意味)。参照は「同じ手順を SADScript で書き追跡だけ TrackParticles に任せた版」(`bench_level27a.sad`, `27b`) との照合で代用 (座標 ≤5e-11)。

### B02 ANGLE=0 かつ K1≠0 かつ K0≠0 の BEND で CALC が SIGSEGV

- 現象: `BEND` に `ANGLE=0` かつ `K1≠0` かつ `K0≠0` を同時に与えると、SIGSEGV (exit 139) になる。初めは FFS の初期化 (`USE RING` 後の最初の CALC の前) で落ちると見ていたが、落ちるのは CALC だった (下の「原因」)。L の値、ROTATE の有無に依らない。K1 のみ (K0=0)、K0 のみ (K1=0) は動く。
- 再現: `bench_level25e` の初版 (tmp25/bis3.py)。[`docs/history/work_rotate.md`](history/work_rotate.md) §4、[`docs/history/work_bend_k0.md`](history/work_bend_k0.md) §7。`BEND` に `ANGLE=0 K0=… K1=…` を同時に与えた LINE を `USE` する (最小スクリプトは未保存)。
- 期待される動作: tbend.f:565-611 の分岐 (ANGLE=0 で K1=0 なら tsteer、K0=0 なら tquad、他は tmulti) に従って計算される。
- 原因: **特定 (B290)**: 落ちるのは初期化でなく CALC (USE・CELL・追跡は通る)。`tbende` の `tmulte` 呼び出しの引数が 2 個足りない。追跡 `tbend` は `tmulti` の rtaper に 0 を渡すので、この BEND はただのドリフトになる。
- 影響: この組み合わせの要素を含むラティスは CALC (Twiss・Emittance[]) が落ち、追跡はその BEND をドリフトにする (読み込み・USE は通る: 「原因」の項)。参照値が取れない。
- 重要度: 高 (落ちる)。
- pysad での扱い: 追跡・CALC・Emittance[] とも同じ K0・K1・L の MULT と同じ値で計算する (numba の追跡も)。gs は CALC が落ちる・追跡がドリフトなので、gs との照合は MULT で行う (全桁一致)。B290 を見よ。

### B03 SetElement を含むスクリプトの出力をリダイレクトすると SIGSEGV

- 現象: `SetElement[QF,QUAD,K1->0.3]` などを含むスクリプトを、標準出力をファイルにリダイレクトして実行すると SIGSEGV。pty 経由 (`script -qec`) で実行すると同じスクリプトが動く。
- 再現: `bench_level24f.sad` (164 タグ)。[`docs/history/work_item4.md`](history/work_item4.md) §F。
- 期待される動作: 出力先が端末かファイルかで挙動が変わらない。
- 原因: 未調査 (出力先の種別に依存するので、端末判定を使う箇所の未初期化と推測)。
- 影響: バッチ実行 (出力をファイルに取る使い方) で落ちる。
- 重要度: 高 (落ちる)。
- pysad での扱い: 参照値は pty 経由で取得 (`.result` はこの方式)。

### B04 draw で core dump

- 現象: `draw` が WSL の SAD で core dump (`dumped core`)。Tk 初期化失敗の後に SIGSEGV。
- 再現: `draw` を含む台本。
- 期待される動作: Tk/描画が使えない環境では描画をスキップするかエラーで続行する。
- 原因: 未調査 (WSL に表示環境がないための可能性が高い。環境依存)。
- 影響: 描画を含むスクリプトが最後まで走らない。
- 重要度: 高 (落ちる。ただし環境依存)。
- pysad での扱い: pysad の `DRAW` は matplotlib で描く別の実装 (docs/21 §5。描く前のデータは gs の `OpticsPlot[…, DisplayFunction->Identity]` と照合)。gs の参照の取得時は `FFS["draw ..."]` を `Print["nodraw ..."]` に置換。

### B05 FITP>1 の GO で再起動を繰り返す

- 現象: `FITP` が 1 より大きい条件 (オフモーメンタムのマッチング、クロマティシティ補正) で `GO` すると、`*** Run time Environment` からスクリプトを最初から再実行する。`NPARA=1` でも起きる。
- 再現: `bench_level15a`。
- 期待される動作: `GO` が最後まで走って結果を返す。
- 原因: 未調査 (プロセスが異常終了して親が再起動していると見られる。実行環境の再起動機構の影響の可能性もある)。
- 影響: 最終解が取れず、比較は「再起動の途中で出た値」との照合になる。
- 重要度: 高 (落ちる)。
- pysad での扱い: match6/ffscmd の FITP>1 は直訳で、反復の列は gs と未照合。`FITP 1` に落とした版で解の一致を確認する。今の gs (2026-10-19 以降のビルド) は FITP>1 の別の台本を再起動せずに完走し、最小値の手前で止まる。pysad の最終解は独立な最小化と 5e-8 で一致 (docs/03 §9、docs/29 D1)。

## 2. 結果が変わる誤り (重要度 高)

### B06 RADINT が全 BEND に最後に処理した BEND の L/ANGLE を使う

- 現象: RADINT の BEND の rhob/rho0 が、その BEND 自身の L/ANGLE ではなく、直前に tbend 系が設定した値 (ビーム順で最後に処理した曲がりのある BEND の L/ANGLE) になる。
- 再現: `bench_level29a.sad`、`29a2`。別の値 (BPI7 の 37.6、BID1 の 77.5) を仮定すると I9 が 8e-4〜1e-3 ずれる。20.757 m で SAD と 7 桁一致するので裏づけられた。
- 期待される動作: 各 BEND の L/ANGLE を使う。
- 原因: INTGRL.f が呼ぶ tbendebody は bendib モジュールの rhob/rho0 を使うが、INTGRL は設定しない (tbendiinit/tbendeinit を呼ばない)。
- 影響: I1X, I2, I3, I4, I5, I9, I10 など。RADINT の値が BEND ごとの正しい値からずれる (docs/23 §11 の RADINT と Emittance[] の 13% 差の候補の 1 つ。因果は未検証)。
- 重要度: 高。
- pysad での扱い: **v2 (既定)**: その BEND 自身の L/ANGLE を使う ([`test_v2_A_radint.py`](../pysad/tests/script_tests/test_v2_A_radint.py))。**k64 モード (= v1)**: 再現 (`radint.default_stale_rho(els)`、`compute(stale_rho=)` で上書き可)。

### B07 RADINT の6 極ブロックが直前の DL を使う

- 現象: 6 極のブロックが DL を設定せず、直前の BEND/QUAD の最後のスライス長 DL を使うので、I9, I10 (=γ·DL) に6 極でも DL が足される。DKL2 は代入されず6 極の CKL0X/CKL1X は 0。L=0 の6 極は TCAL の後で `DL=0.2` (単精度の 0.2) にして ` L(SEXTUPOLE) EQ 0. SET L=0.2` を出す。DL, TETA, R0/R0I, FUNI などモジュール変数がプロセス中残るので、2 回目の RADINT の DL の初期値も前回の値。
- 再現: `bench_level29a.sad`、`29a2`。
- 期待される動作: 6 極のスライス長 (L) を DL に設定する。L=0 は薄レンズとして扱い、定数 0.2 を足さない。
- 原因: INTGRL.f の6 極の分岐 (SEXTU 呼び出し) が DL を代入しない。
- 影響: I9, I10 (色収差の GX/GY)。6 極が多いリングで値が変わる。
- 重要度: 高。
- pysad での扱い: **v2 (既定)**: 6 極は自分の L と K2 を使い、L=0 は寄与なし。モジュール変数を毎回初期化する。**k64 モード (= v1)**: 再現 (docs/history/work_small_items.md A.2-2)。

### B08 tsolqur が最後の粒子の bzp を全粒子に使う

- 現象: 放射あり (RAD ON) でソレノイド内 (bz≠0) の四極は、最後の半ステップで `tz%tz0%bzp` (最後に tzsetparams を呼んだ粒子の値) を全粒子に使う。結果が粒子の並び順・粒子集合に依存する (差 ∝ δ_i − δ_last)。放射なしの tsolqu は粒子ループ内で完結するので起きない。
- 再現: Level 9 (ベンチ名は docs/history/00_RESUME.md の Level 9 の項) で同じ座標の粒子セットを変えると SAD 自身が 1.15e-6 変わる。
- 期待される動作: 各粒子が自分の bzp を使う。
- 原因: tsolqu.f tsolqur の tzsetparams (:268) と bzp の使用 (:273-)。粒子ループの外で tzsetparams を呼んだ後の値を使っている。
- 影響: 粒子の並び・数で追跡結果が変わる。DA 計算の粒子スロット順にも影響する。
- 重要度: 高。
- pysad での扱い: **v2 (既定)**: 粒子ごとの BZ/(1+δ) を使う。**k64 モード (= v1)**: 再現 (track6 を要素外側・粒子内側に組み直し、`_tsolqu_bz_final` に最後の粒子の bzp を渡す)。SAD との比較は同じ粒子セットで行う。

### B09 tchge が回転行列を上書きし一周行列に回転が入らない

- 現象: tchge の入口で th≠0 かつ回した座標系のずれ≠0 (または dz, dtheta≠0) のとき、tbrote/tbgrote/tdrife1 が回転行列 `trans1` を「上書き」する。COD は回るが一周行列に回転が入らない。出口は tmultr5 で掛けるので回転が入る。一周行列が R^T·M になり、結合 (R1..R4)・チューンが物理とずれる。phig≠0 では tdrife1 (BEND 中点のドリフト) が行列に入る。四極・MULT の tsolrote にはない。
- 対象: BEND (ROTATE と DX/DY/DROTATE)、薄い多極 (SEXT/OCT/DECA と L=0 の四極)。
- 再現: `bench_level25f.sad` (25g は docs/29 A25 の記載のみ)。
- 期待される動作: 入口でも行列に回転が掛かり、一周行列が R_out·M·R_in になる。
- 原因: tchge.f の `transa=>trans1` (:45) と tbrote への渡し方 (:64-68, :83)。入口の呼び出しが trans を代入で上書きし、掛け合わせない (出口は :113-114 で tmultr5 により掛ける)。
- 影響: ロールした BEND を含むリングのチューン・結合が変わる。この癖のある要素を含むリングの Emittance[] は SAD の tcod の収束で決まる。
- 重要度: 高。
- pysad での扱い: **v2 (既定)**: 入口の回転を行列に掛ける (`_tchge_jac` が `_tchge_cod` の数値微分と 1e-8 で一致)。**k64 モード (= v1)**: 再現 (`lattice._tchge_jac`、`_thin_cod_matrix`、emit6d `_tbende`/`_tthine_gen`)。ただしこの要素を含むリングの Emittance[] (δ、チューン) は pysad と一致しない。

### B10 tdusrn が NaN の anp で 10000 回ループして乱数を消費する

- 現象: 粒子が落ちる周は発散中の値が NaN/inf のまま tradkfn が光子の乱数を引く。anp=NaN (g=NaN など) だと tdusrn が npmax=10000 回ループして 20001 個の乱数を引く (anp<0 なら 1 個)。ftest で tdusrn(NaN) と tdusrn(+Inf) は 10000 回、tdusrn(−Inf) は 0 回を確認。
- 再現: `bench_level16f`、`16l`、`20` (small)。[`docs/history/work_loss_rng.md`](history/work_loss_rng.md)、`history/work_loss_rng2.md`。
- 期待される動作: 非有限の anp では光子を引かない (あるいは損失粒子には放射を呼ばない)。
- 原因: drndsr.f :71-111 の tdusrn。`p .le. pn` と `pn .gt. cutoff` が NaN で偽になるので exit せず、npmax (drndsr.f:3、10000) まで回る。呼び出し側 (photons.f tradkfn) が損失判定前の粒子にも呼ぶ。
- 影響: 損失粒子が出た周以降の乱数列 (seed) が大きくずれ、他の粒子の放射も変わる。DA 計算 (DynamicApertureSurvey) の再現性にも関わる。
- 重要度: 高 (結果が変わる)。ただし NaN の扱いは B17 (gfortran -Ofast の MAX/MIN) と連動する未定義動作的な面がある。
- pysad での扱い: **v2 (既定)**: anp が NaN・±Inf なら光子を出さず、乱数は 1 個だけ引く。**k64 モード (= v1)**: 再現 (`Prog.la_count`、NaN の特別扱い)。再同期テストで 30 周 seed 一致。発散中の分岐は丸めの 1 ulp で逆になるので、自由走行の最終 seed は SAD と一致しない (SAD 自身も 1e-16 の摂動で変わる)。

## 3. 特定条件で結果が変わる誤り (重要度 中)

### B11 4D の CALC が縦方向の Twiss 列を作り直さない

- 現象: `CALC4D;` の後の CALC で、縦方向の列 (AZ BZ NZ ZX ZPX ZY ZPY) が作り直されず、直前の 6D の CALC の先頭行の値が全行に残る。`CALC6D;`/`CALC4D;` 自体はフラグを変えるだけで再計算しない (これは仕様)。
- 再現: `bench_level29c.sad`。6D の CALC の後に 4D の CALC をして `Twiss["AZ",...]` などを全行で読む。
- 期待される動作: 4D では縦方向の列を 0 にする (または NaN など明示的な値にする)。
- 原因: tffscalc.f:87-90 は 4D では 15 列だけ入れ直し、qtwiss1 が縦の列を直前の行から写す。
- 影響: Twiss[] の縦の列を読むスクリプトが古い値を読む。
- 重要度: 中。
- pysad での扱い: **v2 (既定)**: 縦方向の Twiss 列を既定値 (AZ=0、BZ=1、他 0) に戻す。**k64 モード (= v1)**: 再現 (`FFS._z_stale`)。

### B12 RADINT の定数が単精度

- 現象: `COEFF=(elradi/(elmass**3)/3)*1e27` の `1e27` は単精度 (9.99999988e26) なので ELOSS が相対 1.15e-8 小さい。`FREQ*1.E-6`、`DL=0.2`、`EXP(2.3026*TAUQ)` も単精度。
- 再現: `bench_level29a.sad`。SAD の ELOSS (678.50075327596767) が 17 桁で一致して確認。
- 期待される動作: `1d27`、`1.d-6`、`0.2d0` と倍精度で書く。
- 原因: INTGRL.f :35 (1e27)、:172 (DL=0.2)、:212 (FREQ*1.E-6)、:266 (2.3026)。
- 影響: ELOSS、減衰時間、エネルギー幅など ELOSS から作る量が 8 桁目で変わる。
- 重要度: 中。
- pysad での扱い: **v2 (既定)**: 倍精度の定数を使う。**k64 モード (= v1)**: 再現。

### B13 RADINT の CAVI が最後のもので上書き

- 現象: CAVI の VOLT/HARM/FREQ を合計せず最後に読んだ空洞の値で上書きする。HARM=0 なら FREQ·RLT/c、FREQ=0 なら HARM·c/RLT。
- 再現: `bench_level29a.sad`。空洞が複数あるラティスで RF 電圧・シンクロトロンチューン・バケット高さが総和にならない。
- 期待される動作: 電圧を総和し、周波数/ハーモニック数を整合させる。
- 原因: INTGRL.f の CAVI の処理 (代入であって `+=` でない)。
- 影響: 複数空洞の RADINT の RF 関連量。
- 重要度: 中。
- pysad での扱い: **v2 (既定)**: VOLT は総和、FREQ・HARM は電圧のある最初の空洞 (違う周波数が混ざると注意を出す)。**k64 モード (= v1)**: 再現 (parser が HARM から FREQ を補う分は SAD の定義値に戻して判定)。

### B14 tsolqum の z の dv 項が tsolqu と違う

- 現象: tsolqu は `−0.25·(… + ap·aln0 + …) − dv·aln0`、tsolqum は `−0.25·(… + (ap − dv)·aln0 + …)` で dv に 0.25 が掛かる。δ=1e-3 で 1 周 5e-10 の z のずれ。どちらが正しいかは物理から決める必要があるが、少なくとも両者は一致すべき。
- 再現: `bench_level11.sad` (観測 6.7e-10)。
- 期待される動作: 同じ量を計算する 2 つのルーチンで dv 項が同じ。
- 原因: tsolqu.f :86-88 と :250。
- 影響: 放射なし MULT 追跡の z。
- 重要度: 中。
- pysad での扱い: **v2 (既定)**: tsolqu と同じ −dv·aln0 にする。**k64 モード (= v1)**: 再現 (`_tsolqu(qum=True)`)。

### B15 UnstableLevel の綴り誤りで常に 0

- 現象: マッチング終了後に `UnstableLevel` が更新されず常に 0。`MatchingResidual=10^n·nstab+r` には nstab が入る。
- 再現: `bench_level28*.sad` (不安定のまま終わるマッチング)。
- 期待される動作: nstab (不安定な点の数) が `UnstableLevel` に入る。
- 原因: tffscalc.f:58 `isl = ktfsymbolz('UnstableLevel',14)-4`。名前は 13 文字なのに 14 を渡しているので、別のスロットに書かれる (`rlist(isl)=nstab` が UnstableLevel に届かない)。`MatchingResidual` (16) と `NetResidual` (11) は文字数が合っている。
- 影響: スクリプトから不安定レベルが読めない。
- 重要度: 中。
- pysad での扱い: **v2 (既定)**: 不安定な点の数 nstab を返す (MatchingResidual = 10·nstab + NetResidual)。**k64 モード (= v1)**: 再現 (`ffscmd.py:2141-2143`、`UnstableLevel=0` 固定。詳細は docs/history/work_unstable.md)。

### B16 CalculateOptics の stabz と idim=3 の stab/trace が未初期化

- 現象: `CalculateOptics[lb,le,inicond,cell,idim]` の戻りの `{stabx,staby,stabz}` の stabz が呼び出しごとに 0/1 が不定 (部分区間 cell=0 では 0 になった)。idim=3 の stab/trace も未初期化 (`{0,0,0} {1,0,0}` が返った)。
- 再現: `bench_level24d.sad`、`24d2` (docs/history/work_item4.md §D)。
- 期待される動作: 6 次元でないときは stabz を 1 か 0 に決めて返す。
- 原因: tfoptics.f → qcell1。`ffs_stat optstat` が intent(out) の局所変数で、縦方向 (z) の安定判定が代入されない経路がある。
- 影響: 戻り値を使う判定が不定。
- 重要度: 中。
- pysad での扱い: **v2 (既定)**: idim=3 は tracez = 2cos(μz) と stabz、idim=2 は stabz=1・tracez=0 を返す。**k64 モード (= v1)**: 1 を返す。ベンチでは stab は先頭 2 要素だけ、idim=3 は stab/trace を除いて比較。

### B17 gfortran の MAX/MIN が NaN を無視する前提のコード

- 現象: `-Ofast` の gfortran では `max`/`min` の NaN の返り値が箇所ごとに違う (tradkfn の `max(gmin, g+dg)` は NaN で gmin、asinz の `max(-1,x)` は −1、sqrt1 の `max(1e-200,·)` は後者)。tffsmatch の fuzz は NaN でモードを変えない (残差が悪化すると crate<0 → log10 が NaN → min/max が NaN を無視して badcnv=0 → DESCEND に切り替えず fmincube の直線探索に行く)。比較演算も NaN で真になるものがある (`v==v` が T、`v/=0` が F)。
- 再現: `bench_level16f/16l/20`。
- 期待される動作: NaN で振る舞いが言語実装に依存しない (NaN を明示的に判定する)。
- 原因: photons.f tradkfn、tbend.f tbendcore の asinz、tffsmatch.f:255-289 の fuzz。コンパイラの未定義動作への依存。
- 影響: 損失粒子の乱数消費 (B10)、マッチングの途中経過 (再現しないと早く "Residual =" で止まる)。
- 重要度: 中 (バグというより未定義動作依存)。
- pysad での扱い: **v2 (既定)**: 再現 (乱数の消費だけ v2 で NaN を明示的に扱う: B10。asinz・gfloor・sqrt1 は変更なし)。**k64 モード (= v1)**: 再現 (match6 は `_log10` が NaN を返し fuzz が 1。track6n は `sqrt1`/`pxy2dpz`/`asinz`/`gfloor`、NAN_MODE)。

### B18 PolynomialFit が平均 0 のとき xl=1

- 現象: 平均 0 (xa=0) の x に対して `PolynomialFit` が xl=1 にして係数の次数補正が壊れる。クロマティシティ補正の DP0 スキャンで 1e10 級の係数になる。
- 再現: DP0 を ±対称に振って tune を `PolynomialFit` に渡す。
- 期待される動作: xa=0 でも次数補正が正しい (`xl` は xa の大きさのスケールで、0 にならないように別に決める)。
- 原因: Packages/Fit.n :37-56 `If[xa, Table[...], 1]`。xa=0 だと偽 (0) として else 側の 1 が使われる。
- 影響: 係数が誤る。
- 重要度: 中。
- pysad での扱い: **v2 (既定)**: 平均が 0 のとき係数を平行移動なしの値にする (numpy.polyfit と 1e-13)。**k64 モード (= v1)**: sadscript.py が Fit.n をそのまま評価するので同じ挙動 (癖も再現)。

### B19 qdmdia の dr4 の未設定

- 現象: qdmdia.f の label 1300 に至る経路で dr4 が代入されない。
- 再現: 解析微分 (qdcell.f から呼ばれる縮退分岐) を使うマッチング。docs/history/work_analytic_deriv.md の対応表。
- 期待される動作: dr4 を設定する。
- 原因: qdmdia.f label 1300 (行番号は未記録)。ソースの読みのみで SAD の実行では未確認。
- 影響: 縮退分岐の微分が不定になりうる。
- 重要度: 中。
- pysad での扱い: dr4=0 にした。

## 4. 軽微・調査中 (重要度 低〜要調査) と、B31 以降の詳細 (B 番号順)

B20〜B30 は、重要度が低いもの・調査中のもの。B31 以降は、重要度によらず B 番号順に並べる (重要度は §0 の表)。

### B20 Level[{1,{2,{3}}},{-1}] が {1,3} を返す

- 現象: `Level[{1,{2,{3}}},{-1}]` が `{1,3}` を返す (正しくは `{1,2,3}`)。同様に `DeleteCases[..,n]` の第 4 引数、非正方・ゼロ行列の `Inverse` (別の疑似逆/NaN) も Mathematica と異なる (後者は仕様の違いの可能性)。
- 再現: docs/history/work_item4.md (bench_level24 系)。
- 原因: 未調査 (SADScript の Level 実装)。
- 影響: リスト処理の結果。
- 重要度: 低。
- pysad での扱い: 再現せず。

### B21 tcod の trs(:,5:6)=0 と実測の不整合

- 現象: rfsw が偽 (再帰呼び) では tcod は `dcod1(5)=0`、`trs(:,5:6)=0` なので z も δ も動かないはずだが、RFSW OFF かつ RADCOD OFF の実測は z を閉じる δ になる (3C: δ=−4.85e-8)。
- 再現: Level 3C (docs/history/00_RESUME.md)、history/work_emit_unstable.md の 28 系 (`bench_level28a.sad` など)。
- 原因: 未調査 (temit の呼び出し側が cod の δ を決めている可能性)。バグと断定できないので要調査。
- 影響: RF なしのリングの Emittance[] の δ。
- 重要度: 低〜中。
- pysad での扱い: **v2 (既定)**: 近似 (v2 でも変更なし。z が閉じる δ を 1e-15 まで解く)。**k64 モード (= v1)**: tcod の直訳ではなく close_z (割線法) の近似。

### B22 MON/MCOD/TCOD が何もせず "Missing value for PM*"

- 現象: このビルドでは `MON`/`MCOD`/`TCOD` コマンドが何もせず式として評価される。`MON 0 0 0 0 PM*` は `Missing value for PM*` で停止する。
- 再現: `MON 0 0 0 0 PM*` を含む FFS 文。
- 期待される動作: モニタを定義する (古典 SAD の MON コマンド)。
- 原因: K64 の tffsa.f に MON・MCOD・TCOD のコマンドは無い (`grep` で 0 件。2026-11-16 にソースで確認)。FFS では式として評価されて何もしない。
- 影響: モニタを使う軌道補正スクリプトが動かない。
- 重要度: 低〜中。
- pysad での扱い: **v2 (既定)**: 「K64 に無いコマンド」と警告して文全体を読み飛ばす。**k64 モード (= v1)**: 無視 (ffscmd.py:1060)。

### B23 Extended Twiss の EPX の欄に EY が出る

- 現象: EMIT の報告 (temitprint) の Extended Twiss で、EPX の欄に EY の値が出る。`ZX/ZPX/ZY/ZPY/AZ/BZ/PSIZ` は正しい。`Emittance[]` の ExtendedTwissParameters は正しい (EPX は EPX)。
- 再現: `bench_level26a.sad` の報告 (R1 など)。
- 期待される動作: EPX の欄に EPX (`vout9(mfitepx)`)。
- 原因: temit.f:1010-1017 の `write(lfno,9001)` の引数並びで、`vout9(mfitzpx)` の次が `vout9(mfitey)` (本来は mfitepx)。format 9001 (:1021) の `EPX:` に対応する位置に EY が渡る。EY は後ろの `ZY: EY:` の位置にも出るので 2 回出る。
- 影響: 表示のみ。
- 重要度: 低。
- pysad での扱い: 再現 (`ffscmd._print_emit_exttwiss`)。報告の行を SAD と一致させるため。

### B24 `LINE["LENGTH","$$$"]` が narg エラー

- 現象: `LINE["LENGTH","$$$"]` が narg エラーになり、値が返らない (`LINE["LENGTH", loc]` 全般)。
- 再現: docs/history/work_calc6d.md (POS 行)、`bench_level19*.sad`。
- 期待される動作: 他の LINE[key, loc] と同様に末尾要素の位置 (または全長) を返す。
- 原因: 未調査 (LINE["LENGTH",...] の引数処理)。
- 影響: 位置が取れない。位置は要素名の n 番目から求めて回避。
- 重要度: 低。
- pysad での扱い: **v2 (既定)**: エラーのまま。メッセージに位置の取り方の案内を足した (K64 のソースが `LENGTH` を引数 1 個に限っており、仕様と判断)。**k64 モード (= v1)**: SAD と同じ narg エラーを再現。

### B25 TrackParticles の POL ON の列順がソース内で自己矛盾

- 現象: tftrack.f が列順を 2 通りに書いている。
- 再現: ソースの読みのみ。
- 原因: エラーメッセージ (:344) は `{z},{dp}[,{sz},{psis}],{flg}`、コメント (:502) は `(x, x', y, y', z, delta, phis, sz, alive)`。実コード (:455-460) は kaj(7)=atan(...)=psis、kaj(8)=zx(8)/|zx(7:9)|=sz の順で、コメントと一致する。メッセージが誤り (または逆)。
- 影響: 列順の文書不整合 (POL ON を使う場合)。
- 重要度: 低。
- pysad での扱い: POL ON の TrackParticles は実コード・コメントの列順 `(x, x', y, y', z, delta, phis, sz, alive[, lost])` で読む (`ffscmd` の TrackParticles、スピン追跡は `track6.py`。docs/16)。メッセージ (:344) の `{sz},{psis}` の順は使わない。

### B26 ORG の引数が式として読まれる

- 現象: `ORG B3 1.5 -2.5 0.5 10 20 30` が `1.5 -2.5` を式 1.5−2.5=−1.0 と読み、gx=−1.0 として 1 引数分欠落する。欠落分は 0 になり直前の ORG の値は残らない。
- 再現: `bench_level19c.sad` (6 通り)。
- 期待される動作: スペース区切りの引数は別の値として読まれる (または仕様として明記される)。
- 原因: tffsa.f の ORG が getvad (式として読む) で引数を取る。FFS の他のコマンドと同じ仕様なので、バグというより仕様の落とし穴。
- 影響: 負数を含む ORG の値が意図と変わる。`0-2.5` のように続けて書くか別行にする。
- 重要度: 低 (仕様の可能性が高い)。
- pysad での扱い: **v2 (既定)**: 空白で区切った `-2.5` は別の値として読む。**k64 モード (= v1)**: 再現。

### B27 SeedRandom[] の表示丸め

- 現象: SAD の seed の表示の末尾の桁が丸められ、seed の値が 1 違うように見える (単粒子 12 件のうち 2 件)。
- 再現: docs/history/work_loss_rng2.md の `l16l_check.py` (16l の単粒子)。
- 原因: 未調査 (表示の桁数)。値自体は 32 bit 整数。
- 影響: 表示のみ。
- 重要度: 低 (調査が浅く、バグでない可能性がある)。
- pysad での扱い: `SeedRandom[]` は符号なし (seed mod 2³²) で表示するよう修正済み。

### B28 未初期化変数の値が出力に出る

- 現象: (a) EMIT の報告の Closed orbit の Entrance の値 (閉軌道が見つからないとき) が未初期化のゴミ。(b) MAIN の TRACK の 1 周目の最初の判定の `l_track` が未初期化 (0 のはず) で、そこで落ちる粒子は印が付かない (初期振幅が LOSSAMPL=1 m 超の場合だけ)。
- 再現: (a) history/work_emit_report.md、閉軌道が収束しないラティスの EMIT。(b) history/work_main_track.md §1 (B01 のため SAD では確認不可。ソースの読みのみ)。
- 重要度: 低 (表示のみ)。
- pysad での扱い: 再現せず。

### B29 QUAD に RAD=1 を書くと COD・エミッタンスが 0 になる

- 現象: QUAD の定義に `RAD=1` を書くと COD・エミッタンスが 0 になる (見つけた当時は原因不明。下の「原因」のとおり仕様)。
- 再現: `sadrun/c3ye_nq` (Level 3C)。
- 原因: バグではなく仕様。K64 は `krad = (RAD_QUAD == 0) .and. al /= 0` (tturn.f:360、tsol.f:677、tturne.f:572) で、要素の RAD が 0 以外ならその要素の放射を止める (RAD=1 は「この要素は放射しない」。2026-11-16 にソースで確認)。
- 影響: 切り分けには DampingRate を使う。
- 重要度: 仕様 (バグではない)。
- pysad での扱い: 仕様どおり。

### B30 MAIN の `OFF RFSW` が FFS の RFSW に届かない

- 現象: MAIN 部 (FFS; の前) に `OFF RAD FLUC COD RFSW RADCOD;` と書くと、FFS 入口の表は `RFSW … F` と出るが、FFS 内の `FLAG[{"RFSW"}]` は 1 で、TrackParticles は空洞ありの結果 (z≠0、dp が位相で変わる) になる。RAD/FLUC/COD/RADCOD/INTRA/POL は MAIN の ON/OFF が届く。
- 再現: 台本 `mflag1〜6.sad` (MAIN の ON/OFF の 6 通り → FFS で FLAG[] を表示)、`zdp_chk2_full.sad` (FFS 内の `NORFSW;`/`RFSW;` で TrackParticles の z/dp が変わる)。どちらも作業用の台本で、リポジトリには入れていない (括弧の中の手順で作り直せる)。
- 原因: track.f:80-107 で `isynch=IgetGL('$RFSW$')`、`rfsw=isynch/=0` とした後、`nturn<0 .and. np0==0` (FFS 起動) の枝で `rfsw=.true.` に固定して `tffs` を呼ぶ (track.f:149)。表 (track.f:138) は固定前の値を出す。
- 影響: RFSW を切りたいスクリプトは FFS 内で `NORFSW;` と書く必要がある。
- 重要度: 中 (仕様かもしれないが、表と実体が食い違う)。
- pysad での扱い: **v2 (既定)**: MAIN の `OFF RFSW`・`ON RFSW` が FFS に届く。FFS の中の `RFSW;`・`NORFSW;` が後から優先。**k64 モード (= v1)**: 再現 (MAIN の RFSW は `main_flags` に入れ、FFS の RFSW は ON で始める)。

### B31-B33 wake まわりの SIGSEGV (原因と修正の差分: `docs/history/sad_patch/wake_sigsegv_fixes.patch`)

- B31: `tffswake` は `iwl=abs(kwaketbl(1,iwp))`、`iwt=abs(kwaketbl(2,iwp))` の後に、表の有無を見ずに `nlw=(ilist(1,iwl-1)-1)/2`、`ntw=(ilist(1,iwt-1)-1)/2` を計算し `c_f_pointer(c_loc(rlist(iwl)),…)` する。表がない側は 0 なので `ilist(1,-1)` を読む。後段の `tffswakekick` は `iwl /= 0` で守られている。
- B32: `tturn` は始点の SOL の前半キックを `tsol` の前、後半キックを `tsol` の後で呼ぶ。`tsol` は領域全体を進めて戻る。領域の各要素で `if(sol)` 分岐が `go to 1020` するとき `aewak` が古い真のままで、1020 の後半キックが領域の要素ごとに呼ばれ、`nwak` が表の数を超えて `twxiwp` が表の外を読む。始点のウェイクが `nextwake` を始点の位置に残すので、`tsol` の中のウェイクは (元でも) 効かない。
  修正は、`tsol` の前に始点の後半キックと `nwak` の更新を済ませ、`aewak` を偽にすること。直した SAD は pysad の追跡と、始点だけのウェイクでも領域内との併用でも 10 桁以上一致した。
- B33: `tapert` の「落ちた粒子を報告する」条件が `idtypec(l_track) == icAprt` を Fortran の非短絡の `.or.` で評価する。最初の `tapert` は `tturn` の最初の要素の前に呼ばれ、`l_track` はまだ 0。最初から LOSSAMPL の外にいる粒子があると落ちる (wake とも SOL とも無関係。w3 の LOSSAMPL=0.0009 で再現)。
  直した SAD の出力座標が pysad と合わなかった件は 2026-11-16 に原因が分かり解消した: `tapert` は落とす印に `kptbl(i,4)=l_track` を書くので、セッション最初の TrackParticles (l_track=0) の最初の `tapert` では印が 0 (生きている) になり、最初から LOSSAMPL の外の粒子は落ちず (座標は 3·LOSSAMPL に頭打ちされて追跡を続け)、後の `tapert` で落ちる。2 回目の TrackParticles からは最初の要素で落ちる。pysad は `TrackRun.l_track0` でこれを写し、gs (1・2 回目) と直した SAD に全桁一致 (test_small_items.py)。

### B35 TRPT で SOL 領域に対応外の要素があると SIGSEGV

- 現象: TRPT で SOL 領域 (SOL BOUND=1 の間) に DRIFT/BEND/QUAD/SOL/MULT/CAVI/MAP/APERT/MARK/MON 以外の要素 (SEXT、COORD、BEAMBEAM) があると SIGSEGV (本来は 'Only DRIFT, ... are supported within SOL' を出して無視する分岐)。
- pysad での扱い: v2 は `SolRegionError` (K64 の tsol.f が出すはずの文)。k64 モードは NotImplementedError。SEXT・OCT・DECA・DODECA だけは、両モードで K_n だけの MULT として追う (docs/17 §3)。

### B37 UND の磁場のキーワードは B0X・B0Y (K64 の誤りではない)

- 内容: K64 の誤りではない (キーワードの名前の取り違え)。UND の磁場のキーワードは `B0X`・`B0Y` [T] で、gs で磁場が働く (3 GeV、L = 1 m、POLE = 1.5、0.5 T の軸上の粒子の出口の変位 1.1249788e-3 m が、解析式 2 B0/(Bρ kz²) と 3e-5)。`FBX` `FBY` `BX` `BY` は Undefined keyword。内部の定数名 (`kwFBx`) はキーワードの名前ではない。
- pysad での扱い: 両モードで `B0X`・`B0Y` を受ける。v2 は `FBX`・`FBY` も同じ意味で受け、磁場つきの UND が CALC・Emittance[]・EMIT・放射に入る。k64 モードは `FBX` 等が NotImplementedError、光学は恒等。

### B38 PHSROT 要素は動作しない

- 現象: PHSROT 要素は動作しない: phsinit の行列 (PtoN など) がどんな入力でもすべて 0 になり、追跡で粒子の座標が 0 になる。さらに、位相のキーワードの名前は `PSIX`・`PSIY`・`PSIZ` で (`initb1.f` の名前表)、`PX`・`PY`・`PZ` では指定できず、`i_p0` が未定義の整数変数 (=0) でその dv の更新は blist(1)・blist(2) を使う。
- K64 を直した gs との照合 (§7): `matrix.f` の行列の積 (出力の配列が入力と重なる) を直すと、gs の PHSROT の追跡が値を返す。位相の回転だけの PHSROT (βx = βy = 10 m、βz = 100 m、位相 0.1・0.15・0.01、4 粒子) で、v2 の追跡の x・px・y・py・δ は、直した gs と表示の全桁 (16〜17 桁) で一致する (同じ台本。位相は `PSIX`・`PSIY`・`PSIZ` で与えた。pysad は `PX`・`PY`・`PZ` と書いても同じ)。直した gs でも、CALC・Emittance[] は PHSROT を無視する。

### B39 tradke (ソレノイド内) の dbeam(8) の beam(10) は beam(9) の誤記に見える

- 現象: tradke (ソレノイド内、bzh≠0) の dbeam(8) (px・py の共分散) が `beam(2)-beam(10)+b*beam(4)` と書かれている。力学的運動量 (px+b·y, py−b·x) の共分散なら `beam(2)-beam(9)+b*beam(4)` (B12 − B34 + b B13) のはずで、beam(10)=B44 は誤記に見える。
- 確度の根拠: 疑い (gs と合わせるため pysad はそのまま写した。beam(9) に直しても Emittance[] の ε は強い場の試験 (BZ=5、軌道 2.7 mm) でも全桁同じで、試験では区別できない)。

### B40 DELCOR が MARK・CAVI に書く添字がずれている

- 現象: DELCOR (tcorr.f) が MARK に `latt(j)+15`、`+17` を書く。値の添字では ky_DETR_Mark=15、ky_DPX_Mark=17 (DX=16、DY=18) で、DX・DY の一つ手前を書いている。CAVI も `le=latt+3` に書いて元の値は `idvalc+13` から読む食い違いがある。
- 確度の根拠: 確定 (MARK は gs で再現、CAVI は読みのみ)。CAVI の `tcorr.f` の `id=20` (SOL)・`id=31` (CAVI) の枝は `dx1 = (設計の値) − delx` で、他の磁石 (+delx) と符号が逆。SOL の枝は境界の SOL の組に同じ値を書く (tsol は入口で x −= dx、出口で x += dx なので −delx は領域全体をずらす符号と読める) ので、CAVI の枝はその写しとみられる。しかし K64 の CAVI は追跡で DX・DY を使わない (wake の `txwake` に dx = dy = 0 を渡す) ので、**符号は観測できない** (`LINE["DX","RFC"]` の読みだけ)。
- pysad での扱い: v2 で修正 (MARK・CAVI も DX・DY に書く。符号は他の磁石と同じ +delx のまま変更なし: 実害なし)。k64 モードは再現: MARK は DETR・DPX の欄、CAVI は HARM・PHI。

### B41 ttinit.f (MEASURE の初期分布) が軌道の揺らぎを別の添字から読む

- 現象: ttinit.f (MEASURE の初期分布) が `rlist(kx+26..29)` を軌道の揺らぎ (JDX..JDPY) として読むが、MARK の値の添字では 26..29 は ky_ZPX, ky_ZY, ky_ZPY, ky_DP。JDX.. は 34..37。
- pysad での扱い: v2 で MEASURE を実装し、JDX JDPX JDY JDPY を読む (ソースの読みのみ。gs では確認できない)。k64 モードは MEASURE を無視 (`measure.ttinit(b41=True)` で K64 の読み方)。

### B42 MEASURE は先頭の位置でだけ出力し、TRCOD は SIGSEGV

- 現象: gs の 10-19 ビルドは MEASURE を出力する (先頭の要素 = 入口の MARK の位置だけ。それ以外は無出力、TRCOD は SIGSEGV)。詳しくは B151。
- pysad での扱い: v2 で MEASURE・TRCOD・LOGMEASURE・MAIN の `TRACK TURNS=-1` を実装 (ソースの読み + 解析式・pysad の独立な経路で確認。v2 の追跡を通した値は、受け取ったままの gs とは比べられない。K64 を直した gs との照合は下)。k64 は先頭の位置の MEASURE・TRCOD・LOGMEASURE を gs と同じ統計 (4 桁) で実装した (B151・B152・B154)。先頭以外は無出力・警告。
- K64 を直した gs との照合 (§7): `tracke.f`・`trcoda.f`・`ttinit.f` の追跡の呼び出しを直すと、gs の MEASURE が先頭以外の位置でも出力し、TRCOD が落ちなくなる。MEASURE の統計のブロックは、v2 と表示の全桁で一致する (1 GeV の輸送路。途中の位置の 500 粒子と、`$$$` の 20000 粒子。`test_measure_gs_fixed.py`)。`TRCOD` の `FIXCOD`・`MVCOD`・`STNCOD` は、k64 モードが同じ gs と 9 手順の出力の全行で一致する (`test_trcod_fixed_gs.py`)。K64 では、これらは `Twiss[]` に見える効果が無い (書き込む先の層を読む機能が、K64 のソースにも Packages にも無い: B100。参照を変えるのは `REF` だけ)。v2 は、これらが参照 (`Twiss["RDX"]`・`Twiss["DDX"]`) を更新する拡張で、K64 の動作ではない。`TRCOD;` だけの統計は、粒子数が gs は 1000、v2 は NP (= 500) で合わない (調査中)。ORBITJITTER・ALIGN は同じ gs と比べていない。MAIN の `TRACK` (B01) は、直した gs でも動かない。

### B53 Bessel・Fresnel・Airy が大きい引数で不正確

- 現象: `BesselJ`・`BesselK`・`BesselY` が x が大きいと不正確 (x=33 で BesselJ[0,33.] が 3e-3 相対、BesselK[0,12.5] が 1e-5)。`FresnelS[6.1]` = 1.3e7、`FresnelC[6.1]` = -2.1e7、`AiryAi[15.5]` = -16 など、引数が大きい Fresnel・Airy は桁落ちでデタラメ (超幾何級数の直接和)。

### B55 POL の平衡偏極度 Polarization が NaN になる

- 現象: POL の平衡偏極度 `Polarization` / `Polarizations` が NaN になる (試した 8 つのリング)。結合も垂直の曲げも無いリングは有限の値を返す (下の「gs の実測」)。
- 原因: `spdepol` → `spintrm` の `exp(cb**2-cphi)*cerfc(cb)` が |cb|>18 (cezlim) で漸近式 `exp(-cb²)` → 0 と `exp(cb²)` → ∞ の積になる。cb = −(e^{−cφ}−1)/a、a = √2·ssprd(スピン軌道結合 ~0.05 など) で、cb は通常 20 以上。erfcx 相当 (`erfc·exp` を桁あふれしない形) に書き直すと有限 (4e-7〜8e-7、つまり 4e-5〜8e-5 %) になるが、これも 92% 級の理論値からは遠く、spdepol の式か単位の誤りの疑いがある。
- 影響: 偏極度が使えない (PolarizationTime=1/ΣT 式は有限で正しい)。
- 確度の根拠: NaN は確定 (gs で再現)。原因は推定 (pysad で同じ式を写すと同じ NaN、erfcx 版で有限。gs でこの内部の cerfc を単独で呼ぶ方法は無く、原因そのものは gs では確認できない)。
- gs の実測: 24 セルの FODO リング (3 GeV、POL・RAD・RFSW) で、結合も垂直の曲げも無いリングは gs が有限の 92.3760430 % (ST の上限 8/(5√3)) を返す (pysad の k64・v2 とも一致)。四極 (QD) を 0.5 rad ロールすると NaN、QD 1.2 rad・偏向磁石 0.3 rad では NaN で PolarizationTime も NaN、偏向磁石を 0.8 rad ロールすると有限だが 2.098e-4 % (pysad の k64 は gs と全桁一致、v2 は 1.994 %。独立な値は未確認)。有限値の妥当性は未確認。
- pysad での扱い: v2 で修正 (exp(cb²)·erfc(cb) を Faddeeva 関数で。平衡偏極度は線形のスピン軌道結合の脱偏極率から求め、平面リングで 92.376%)。k64 モードは K64 の式のまま (NaN も写す)。

### B56 tbrote の srot の更新が行を逐次更新し、行列積にならない

- 現象: `tbrote` (tchge.f:197-202) の srot 更新は `do concurrent (i=1:9)` の中で行を逐次更新するので、2 行目は更新後の 1 行目を、3 行目は更新後の 1・2 行目を使う (rr·srot の行列積にならない)。`serot` (photons.f:850-857) も `c1` を更新してから `c2` の更新に使う。`tradke` の末尾 (photons.f:1614-1615) の `srot(3,:)=(-sp*srot(1,:)+srot(3,:))/cp` も更新後の 1 行目を使う (これは偏向角 sp≠0 の bend で効く。平面リングの gs と一致したので意図かもしれない)。
- 確度の根拠: ソースの読み + **gs で確認 (tbrote)**: 3 GeV、24 セルの FODO リング (周長 105.6 m、矩形の偏向磁石、POL・RAD・RFSW) の最後の 1 台の偏向磁石に DROTATE = 0.05 rad を与えると、gs の `EMIT` の「Spin precession matrix」(1 周のスピンの回転行列) の直交性の欠陥 max|M Mᵀ − 1| が 9.76e-3 (ずれなしは表示の桁の 1.3e-7)。回転行列は直交行列でなければならないので、行の逐次更新の誤りが gs の出力に出ている。pysad の k64 は gs と全桁一致、v2 は 8.4e-8。
- 限界: DROTATE = 0.05 の 1 要素 1 つの大きさ。CHI2 = 0.03 では gs の欠陥 1.9e-3 に対し pysad の k64 は 1.3e-7 (k64 と gs が 3.8e-3 違う)、DX・DZ のずれでも v2 と gs が 1.1e-2 違う (pysad の k64 の CHI2 のスピンが gs を再現していない疑い、未調査)。
- 試験: `test_v250_spin_tbrote_gs.py`。

### B58 `tbendebody` の `bsir0` の更新で `bsi2` の項が常に捨てられる

- 現象: `tbendebody`・`tbendebody0` の `bsir0` の更新で `bsi2` の項は enarad が偽の最後のスライスにしか付かず、常に捨てられる (`bsi2=1` は n==n2 のときだけで、そのとき `enarad .and. n /= n2` は偽)。意図は偏向磁石の出口の bsi の補正とみられる。
- 影響: 縦のオフセットがある偏向磁石の POL で出口側の bsi が入らない。**影響の大きさ**: 12 セル FODO (4.2 GeV、縦ずれ ±3 mm の四極、閉軌道 y 6 mm) の gs で Emittance[] の SpinTune が gs の追跡 (閉軌道上の 1 粒子の毎周のスピンの回転角) と 3.8e-4 違う (縦ずれなし 3e-5、1 mm で 1.4e-5。`history/v241_pol_fluc.md`)。
- 確度の根拠: ソースの読み + **gs の追跡との比較**: 出口の項だけを k64 の Emittance[] に足すと差が 3.9e-4 → 2.7e-5 に減る (pysad の emit6d を一時的に書き換えた試験。恒久の変更ではない)。

### B59 CSRSetupOY が dpjn を zjn と同じ記憶域に割り当てる

- 現象: `CSRSetupOY` (tfcsroysetup) は dpjn を zjn と同じ記憶域に割り当てる (`c_f_pointer(c_loc(rlist(kazjn)),dpjn,…)` が 2 回、dpjn 用の `kadpjn` を使わない)。`zjn(k,i)=z` の直後に `dpjn(k,i)=p` が同じ場所を上書きするので、返す 4 番目の表 (zj) は z ではなく dp の値になり、5 番目 (dpj) は書かれない (0 のまま)。続く `CSROYMatrix` は zj を位置として使うので行列が狂う。`csrfindc` は見つけた値を返した後の `csrfindc=0.d0` で常に 0 を返す (未使用)。`csrjasign` は `rho` がしきい値以上の点が無いと `i1` が未初期化。
- K64 を直した gs との照合 (§7): `tfcsroysetup` の zj・dpj の配列の先頭の位置を直した gs の `CSRSetupOY` の出力 (J・ω・ρ_J・zj の先頭 5 点。nr = 64、nj = 2、nphi = 2) は、v2 と 14 桁で一致する。k64 モードは K64 の取り違えのままなので、zj・dpj が直した gs と違う (J・ω・ρ_J は同じ)。

### B60 CSROYMatrix に CSRSetupOY の出力を渡すと General::wrongtype

- 現象: `CSROYMatrix[{wi,J,omega,zj,dpj,rhoj},{dz,inten,nus,sigz,sige}]` が gs (この K64 ビルド) で、`CSRSetupOY` の出力を渡すと General::wrongtype を返す (手で作った正しい形の実数リストなら gs でも動く)。
- 原因: D2 の調査で特定: `tfcsroysetup` が 4 番目 (zj) の実数リストへ `c_f_pointer(c_loc(rlist(kazjn)), zjn, [mphi,nj])` で書くとき、先頭の語 `rlist(kazjn)` (リストの頭 = head) から書き始める (要素は `rlist(kazjn+1)` から書くべきで、ほかの 4 つの配列は `rlist(k+1:…)` で正しい)。head が zjn(1,1) で上書きされ、`tfcsroymat` の `tfreallistq(las%dbody(4), lazj)` が偽になる (B59 の `dpjn` が `zjn` と同じ記憶域も同じ箇所)。
- 登録名: `CSRSetupOY`・`CSROYMatrix` (tfinitn.f:1044-1045。ソース内の関数名 tfcsroysetup・tfcsroymat と綴りが違う)。
- 影響: `CSRSetupOY` の出力から `CSROYMatrix` を作れない。`OYStability`・`OYScan` は gs で完走しない。
- 確度の根拠: 確定 (gs で再現し、`CSRSetupOY` の出力の各要素の `Head` を調べて原因を特定: zj の Head が実数 1.2952814481588496e-5)。
- pysad での扱い: pysad の `CSROYMatrix` は両モードで動く (`CSRSetupOY` の出力も受ける: gs の wrongtype は再現しない。直していない: 要判断)。手で作った入力 (nr=64、nj=3、nphi=2) の 6x6 の行列 (36 要素) は gs と相対 4e-20 で一致。
- K64 を直した gs との照合 (§7): 同じ修正で、gs の `CSROYMatrix` が `CSRSetupOY` の出力から 4×4 の行列を作る。インピーダンス 0 の例は、ω (0.10000041704853799) と行列の対角 ((nω)² = 0.010000083409881526・0.040000333639526105) が pysad の両モードと全桁で一致し、非対角は 0。インピーダンスの 2 番目の成分だけを 1e3 にした例も、4×4 の全要素が、直した gs の表示の桁 (小数点以下 10 桁) で両モードと一致する (`test_csroy_matrix_fixed_gs.py`)。ただし、この例の行列は対角で、インピーダンス 0 のときと同じ値になる (このインピーダンスは効かない) ので、インピーダンスの項の確認にはなっていない。滑らかなインピーダンスの行列の値と、`OYStability` の成長率は、直した gs と比べていない。

### B61 FindRoot に複素の初期値を与えると壊れた結果になる

- 現象: `FindRoot` に複素の初期値を与えると壊れた結果になる (`FindRoot[z^2+1==0,{z,1.+1.*I}]` が `{z->Restrict[(.25+I),-Infinity,Infinity],Residual->0}`、`Exp[z]==2` も同様)。
- 場所: tffindroot.f:tfsetupvars (352-435。初期値は実数だけ受け付ける作りで、:414-418 が複素に `General::wrongval` を出す経路。`Restrict[…]` が返る理由は未調査)。
- 影響: 複素の根が求まらない (実数の初期値なら正常: `FindRoot[x^2-2==0,{x,1.}]` は gs と pysad が 1e-14 で一致)。
- K64 を直した gs との照合 (§7): `Packages/Fit.n` の `FR$Newton` に複素の Newton 法を足した gs と、v2 の根は一致する (z² + 1 = 0 は初期値 1 + i から i、−0.3 − 2i から −i で、gs の収束の精度 1e-11 の範囲。連立 z² + w = 1・w − z = 2i は z = 0.8432228562332 − 0.7444781000856 i で 13 桁)。

### B62 DELCOR の corlength≠0 の枝が cv(n) を設定しない。CAVI への DELCOR は HARM・PHI に書く

- 現象: `DELCOR` (tvcorr) の corlength≠0 の枝は `cv(n)` を設定せず、`ktaloc` の古い内容が入る (2 回目以降の DELCOR で値が数 % 変わる)。CAVI への DELCOR は DX・DY ではなく HARM・PHI に書く (tcorr.f の `latt+3`、添字のずれ)。
- 場所: tvcorr.f:22-29 (`cv(2..n/2)`・`cv(n/2+1..n-1)`・`cv(1)` だけ設定、`cv(n)` なし)。tcorr.f:83-102 (CAVI の `le=latt(j)+3` 系の添字)。
- 影響: 2 回目以降の corlength≠0 の DELCOR が再現できない (乱数の列は同じ)。CAVI は DX・DY が変わらず HARM・PHI が変わる。
- 確度の根拠: 確定 (gs で再現。確かめた組み合わせは docs/04。CAVI は `CAVI RFC=(VOLT=1.5e6 HARM=64 DX=1e-5 DY=2e-5)` で HARM・PHI の値が gs と一致。`cv(n)` の原因は未初期化の読みで、ソースの読みと gs の実測)。
- pysad での扱い: v2 で修正 (波数 −1 の成分 cv(n) を対称に置く。CAVI は B40 のとおり DX・DY)。k64 モードは再現 (cv(n)=0。CAVI は HARM・PHI: `test_delcor_cavity_writes_harm_and_phi_like_gs`。2 回目以降の corlength≠0 は gs と数 % 違う)。

### B63-B71 後から見つかった癖・疑い

B63〜B70 は [`docs/history/work_unimpl.md`](history/work_unimpl.md) と docs/29_sad_quirks.md (A42〜A48) に経緯がある。B71 は gs の実測 (下)。「確定」は gs の実測、「疑い」は原因・意図が未確認のもの。

### B63 SOL (BOUND≠0) の長さが周長に入らない

- 現象: SOL (BOUND≠0) の長さが周長に入らない (omega0・MomentumCompaction・空洞の位相・偏極時間に効く)。SOL に GEO=1 がないと S 座標が途切れて周長がさらに狂う。
- 影響: 周回周波数・運動量圧縮・偏極時間が SOL の長さの分だけずれる。GEO なしでは偏極時間が約半分、MomentumCompaction が約 100 倍。
- pysad での扱い: バグではないと判断 (SOL に L のキーワードは無い: SADHelp)。pysad は SOL の L を軌道・光学・S 座標・周長に入れない (gs と同じ。モードによらない: `test_sol_has_no_length`)。GEO なしの S 座標の途切れは再現しない。
- 確かめた条件: PLANAR のリングに SOL (BOUND≠0、L=0.3・0.6、BZ=0) を足した周長の比較 (偏極時間が 15 桁一致。docs/17)。ほかの磁場・エネルギーでの確認はしていない。GEO のない SOL の S 座標の途切れは、pysad が GEO を見ないので再現しない (docs/17)。

### B64 tmulke の bsir0 の更新が全スライスの積算にならないように見える

- 現象: `tmulke` (CALC・Emittance[] の MULT) は m=0 の枝 (L=0 の薄いキックと端) で `bsir0` を更新せず、m≠0 の枝 (スライス) では `bsir0=merge(bsir0+imag(cx)/aln,0.d0,m == 1)` と書く。`merge` は m==1 のときだけ加算し、m≥2 では 0 に戻すので、意図 (全スライスの積算) と合わないように見える。
- 補足: 疑いのまま。pysad は K64 と同じに写したが、gs と差の出る例が無く (試験のリングでは効かない)、この `merge` が意図かどうかと、結果に効くかは未確認。

### B65 RADLIGHT: TrackParticles の軌道に横方向の座標が入らない

- 現象: RADLIGHT: `TrackParticles` の軌道 {t,x,y,z} に横方向の座標が入らない。tlinit が geo0 の軸 1・2 を設定せず (初期値 0)、位置は straight (dphi=0) の積み上げで BEND で向きが変わらず、BEND と曲げのある MULT の中は記録しない。
- 影響: RadiationField の入力が進行方向の点だけになる。BEND を含む実リングでは意味のある場にならない (`example.oide.sad` は B を ANGLE=0 の STEER にして避けている)。
- 確度の根拠: 確定 (gs と差 0 で再現、[`test_radlight.py`](../pysad/tests/script_tests/test_radlight.py))。意図か誤りかは未判定。なお RadiationField 自体は gs が SIGSEGV (B49)。
- 補足: RADLIGHT の「記録しない」のは tlstore の仕様 (型 < CAVI の要素の後だけを記録)。意図なら癖、そうでなければ誤り。

### B66 旧式の WAKE コマンドが使えない

- 補足: init.n の AutoLoad の行が指す `WAKECOMMAND.n` が配布に無いこと自体は確認済み (ファイルが無い)。

### B67 MOMENTUM の初期値が 30 GeV

- 載せた理由: 仕様と考えられるが、1 GeV と思い込んだ文書が過去にあったため載せた。

### B68 SOL 領域内の四極 + RAD の追跡が gs のビルドで違う (現在の gs は四極の本体が恒等)

- 現象: SOL (BZ≠0) 領域内の四極 + RAD の追跡で、現在の gs (2026-10-19 ビルド) が、保存した参照 (`bench_level9`、10-14 の gs) と別の値を返す (S R T1 P1 の x が -.0027867898 から -.0014539780)。NORAD は一致。
- 影響: 同じ入力で gs のビルドにより RAD の追跡結果が変わる。
- 確かめたこと: 現在の gs は、RAD ON・BZ≠0 の領域内の四極の本体が恒等になる (gdb でも確かめた。K1=0.4 と 0.001 で 16 桁同じ。1 粒子・3 粒子、EMIT・POL の有無、F1・F2・FRINGE・K1<0・ROTATE の 11 通りで同じ。docs/17 §5.4)。単一粒子 1 周追跡で、領域内がドリフトだけなら gs=pysad、四極ありは BZ≠0 で gs が四極なしの結果と一致 (記録は local/wake/verify_log.md の bench_level9 の項: `SB D1 QD SE` が `SB D1 SE` と 8 桁一致。10-19 と 11-14 -O0 の 2 ビルドは同値で、最適化の差ではない)。ソースのどこかは未特定、保存した参照 (10-14 の gs) を出した版は今は動かず確認できない。
- pysad での扱い: k64 は現在の gs (放射つきの四極の本体が恒等) を再現する (座標 2e-12。回帰の bench_level9 の基準も現在の gs)。v2 は四極が効く (docs/17 §5.4)。

### B69 SOL 領域内の直線の BEND の偏向 (取り下げ: K64 の誤りではない)

- 現象 (取り下げの前に疑ったこと): SOL 領域 (BOUND≠0 の間) 内の直線の BEND (ANGLE か K0 付き) の偏向を gs がほぼ無視する (BZ=0.5 T の領域で ANGLE=0.1 でも位置・角度が 1e-5 しか変わらない)。K64 の tsol.f は `tdrift(al,bzs,phiy,phix,…)` を呼ぶので、その直訳は ANGLE·距離だけ曲がる。
- 判断と pysad での扱い: **取り下げ (K64 の誤りではない)**: 領域内の BEND の曲がりは設計軌道に入り、出口の SOL の座標変換が吸収する (K0 つきの MULT と同じ)。k64 は K64 の tdrift のまま gs と合う (EMITX 2e-10)。v2 はソレノイドの軸の座標のままの一様な双極磁場 (ローレンツ力の数値積分と一致)。docs/17 §5.4。
- 生の gs の出力: 台本 `ps23.sad`〜`ps28.sad` の出力 (作業用のフォルダにあり、リポジトリには入れていない)。
- 補足: 取り下げ。K64 の誤りではなかった (領域内の BEND の曲がりは設計軌道に入り、出口の SOL の座標変換が吸収する。docs/17 §5.4)。pysad と gs が合わない未解決の差のうち、B68・B69 以外は、SAD の誤りか pysad の誤りかも未判定なのでこの表に載せていない (docs/history/work_unimpl.md)。BEND の F1=0.1 FRINGE=3 の RAD ON 追跡の差 (B113) と L≠0 の CAVI の DX・DY の差 (CAVI の TENT・TEXIT が pysad に無かった) は解決済み (gs と全桁一致、`history/v2next_A1.md`)。K3 が強い MULT リングの CALC (qcod) の閉軌道の差も解決済み (原因は `Emittance[]` の tcod の初期値。docs/31 §4 の `pm1.sad` の行)。

### B70 MessageName[f,"usage"] (関数形) が f を無視する

- 補足: gs で `MessageName[Sin,"usage"]` が `Undefined MessageName General::"usage"` を返すことを 2026-11-17 に再確認 (原因は未調査)。
- K64 を直した gs との照合 (§7): `Packages/MessageName.n` に 1 行 (文字列の tag をシンボルに直す規則) を足した gs は、`MessageName[myf,"usage"]` が本文を返し、v2 と同じになる。細部は合わない所がある (`General::narg` などの組み込みの本文、未定義のときの表示、変数の tag: docs/31 §4)。

### B71 組み込みの For が本体を実行しない

- 現象: 組み込みの `For[ini,cond,incr,body]` は 4 番目の引数 (本体) を実行せず、3 番目 (incr) だけを繰り返す (`For[i=0,i<3,i++,Print[i]]` は何も印字せず i=3)。`Packages/functions.n` の定義 `For[`ini_,`cond_,`incr_,`body_]:=(ini;While[cond,body;incr];)` は本体を実行するはずで、同じ式を別名 (For2) で定義すると gs も実行する。3 引数の `For` は未評価のまま。
- 補足: gs で `For[i=0,i<3,i++,Print[i]]` が何も印字せず `i` は 3 になることを 2026-11-17 に再確認 (pysad は 0 1 2 を印字して i=3)。`Packages/functions.n:34` の定義は本体を実行する形なので、組み込みの `For` が先に評価されると思われるが、原因は未特定。
- K64 を直した gs との照合 (§7): `Packages/functions.n` の `For` の定義から、パターン名のバッククォートを除いた gs (1 行) は本体を実行し、4 引数の `For` の動作 (本体の実行、終了後の変数の値、`Break`) が v2 と一致する。3 引数の `For` は、直した gs でも未評価のまま (v2 は本体なしのループ)。

### B72 以降 作業で新しく見つけたもの (元の記録の場所)

B72 以降は、表 (§0) に要点を、この節の B 番号ごとの項 (表の行が長かった番号) に根拠の数値・試験・使った条件を書いた。元の作業の記録は次にある (B111〜B134 の記録の項目名との対応の表は、作業用のフォルダにあり、リポジトリには入れていない)。

- B72〜B77 (RADINT・減衰・運動量圧縮): `history/v2_changes_A.md` §1、B75 は §2。B106〜B110 は同 §4 の「要判断」。
- B78〜B80 (UND・PHSROT・ソレノイド + 双極の放射): `history/v2_changes_C.md` §1 の「新しく見つけたもの」(N1・N4・N5)。
- B81〜B86 (スピン追跡の縦磁場・刻みの角・wake の重み・AUTOPHI・trots): `history/v2_changes_C2.md` §1・§3 (N6〜N8、N10、N11、N13)。
- B87・B88 (MEASURE の初期分布): `history/v2_changes_C_measure.md` §1・§6。B100〜B105 (TRCOD・ALIGN・GETMEASURE・DRAW の旧いコード): `history/v2_changes_C2_measure.md` §8。
- B89〜B98 (空間電荷 SPAC・PSPAC): `history/v2_changes_C_spch.md` §2 (SPC1〜SPC9)、`history/v2_changes_C2_spch.md` §1・§7 (SPC3 の補足、SPC10)。
- B99 (DELCOR の規格化): `history/v2_changes_C2_misc.md` §2。作者の意図の裏づけは無い (推定)。

- B111〜B134: `history/v2next_*.md` の各担当の「K64 の誤り・新しく見つけたもの」。B111・B112・B113 は A1 (項目 7・2・4)、B114・B115・B116 は A2、B117 は B1 (項目 2)、B118〜B122 は B2、B123・B124 は B3、B125 は B3 と D1、B126 は C (B107 の 2 つ目)、B127・B128・B132 は D1、B129 は D2、B130・B131 は E、B133・B134 は B1。B40・B60・B81・B83・B99・B106〜B109 の更新は C・D2・E・A2。
- B135〜B159: `history/v2next_P1.md`〜`P5.md` の各担当の「K64 の誤りの候補」。B135・B136・B137 は P1、B138・B139 は P2、B140〜B145 は P3、B146〜B150 は P4、B151〜B159 は P5。B42・B108・B111・B112・B116・B128・B129 の更新は P5・P3・P2・P1。B128 は P2 が原因を特定した (SB の式の誤り) ので新しい番号は付けていない。P4 の「DAPWIDTH の窓を pysad が追っていなかった」は pysad 自身の不具合で、B 番号を付けていない (docs/28 (c))。
- B160: `history/v23_T1.md` §3.2・§6 (K1≠0 の BEND のオフモメンタムの光学。gs・解析式・elegant との比較、[`example/15_lma_touschek/touschek_elegant/gs_bend_k1.py`](../example/15_lma_touschek/touschek_elegant/gs_bend_k1.py))。U1 で K1 の暗黙の定義 (誤りではない) に再分類: `history/v23_U1.md`。
- B161: `history/v23_U1.md` §8 (CALC の `tbendecorr` の dk と kick の導関数の xr² の項の不整合。確定し、v2 で直した)。
- B162: `history/v23_T2.md` (Touschek の損失率の式 `touckf` の適用範囲。独立な式 `touschek_piwinski` との比較、elegant との比較、`example/15_lma_touschek/touschek_elegant/touschek_formula*`)。
- B163: `history/v24_RAD.md` (K64 の tcod が収束せず、gs が収束していない閉軌道から Emittance[] を計算する。DDBA_15 の εx の gs との 0.33% の差の原因)。
- B230〜B242 (担当 D3、B165・B167 の続きと B145・B146): `history/v24_D3.md`。B230・B231 は QUAD・MULT の本体の B∥ (SEXT・ステアリングは元から正しい)、B232 は RF の同期位相 (エネルギー損失・電荷)、B233 は PhotonList の β、B234 は SOL 内の四極の B∥、B235 は追跡の BEND のスピンの刻みの 1 次誤差、B236 は B145 の再分類 (誤りではない)、B237 は `Bend.transfer_matrix` (pysad 自身の誤り)、B238 は SOL 内の加速 + POL、B239 は短い磁石・硬い端の放射の限界 (直さない)、B240 は Emittance[] の 6 極の放射・スピン、B241 は追跡の MULT の ROTATE のスピン、B242 は端の ψ の (1+δ) 規格化。
- B180〜B199 (担当 E): 組込の数学関数・特殊関数・リスト関数の監査 (mpmath との 4000 点超の比較と、gs との 600 式の照合)。記録は `history/v24_E.md`、試験は `pysad/tests/script_tests/test_v24_E_audit.py` (参照値 `specfn_audit_ref.json`)。**複素の次数の `PolyLog`・`ExpIntegralE` (gs は対応していて `PolyLog[1.5+I,.3]` = .3270−.0262 I) は k64・v2 とも実装 (|Log z| ≤ 5、`specfn_cx2.polylog_cs`・`expn_cn`)。** 「確度」は mpmath (collective312 の venv、`mp.dps = 40`) の主値と一致するかで判定。v2 の主値は Mathematica と同じ切断線の取り方 (ArcSin[x>1] は下側など)。

確度が「疑い」のもの (B88、B99 の意図、B113 の意図、B131) と、ソースの読みだけのもの (gs で再現できていないもの) は、K64 の作者の意図を確かめていない。v2 で直したものも、直したのは pysad の v2 モードだけで、K64 のソースは変えていない。

### B75 Emittance[]・EMIT・追跡の放射が、端の角で場の中の行路を変えない

- 現象: Emittance[]・EMIT (tradke) と追跡 (tradk) は、偏向磁石の端の角 e の蹴りを偏向角 θ に入れるが、場の中の行路 al1 を変えない。放射 ∝ θ²/al1 なので I4 の端の項 −η tan(e)/ρ² が 2 倍になる。
- 影響: 端の角のある偏向磁石のリングで Jx・εx・σδ が誤る (矩形磁石の例: Jx = 1.097 (正しくは 1.006)、εx 8% 小さく σδ 2% 大きい)。K64 の中で EMIT と RADINT が食い違う (docs/31 の Jx の 2.4% の差)。
- 確度の根拠: 確定 (gs で再現: Emittance[] の Jx = 1.0974、同じ gs の RADINT は 1.00575。厳密な幾何 + Robinson の式と RADINT が一致)。

### B77 Emittance[] の MomentumCompaction の誤り (RFSW OFF・ON)

- 現象: Emittance[] の MomentumCompaction: RFSW OFF は −R56/C だけで入口の分散の項 Σ R5j η_j が抜ける (始点で値が変わる。FODO の例で 3.4% 大きい)。RFSW ON はシンクロトロンチューンから μ² で求めるので μ²/12 だけ大きい (0.25%)。
- 影響: MomentumCompaction・BucketHeight・BunchLength・νs (√α に比例)。docs/31 の「BUCKET HIGHT の差」(0.010045 と 0.010035) の原因。

### B78 undulator.f が陰的な刻みの右辺に dpds を 2 回掛ける

- 影響: 磁場 (`B0X`・`B0Y`) つきの UND で、軸外の粒子の収束力が刻み幅に比例して弱くなる (gs で確認、2026-12-03: 3 GeV、L = 1 m、POLE = 1.5、B0X = 2 T、y = 1 mm の粒子の出口の py が、SLICE = 250・500・1000・2000 で −7.99e-8・−3.99e-8・−2.00e-8・−9.99e-9。平面アンジュレータの解析式 −(e B0/p)²/2·L·y は −2.00e-5)。軸上の粒子の軌道には効かない。
- 確度の根拠: 確定 (gs で再現。`undulator.f` の直訳 `und.k_und` が gs と表示の全桁で一致し、dpds を 1 回にした式は解析式と一致)。
- K64 を直した gs との照合 (§7): dpds を 1 回にした gs (2 行) と、v2 の軸外の粒子 (3 GeV、`B0X` = 2 T、y = 1 mm) の出口の y・py・x は、10 桁の表示で一致する (L・`B0X`・POLE・SLICE を変えた 6 例。x の 1 例だけ 10 桁目が 1 違う)。

### B80 ソレノイド + 双極の中の放射が、らせんの回転角が大きいと小さく出る

- pysad での扱い: v2 で修正 (領域内の BEND・MULT は bz·L/ndiv ≤ 0.02 に刻む)。k64 モードは K64 の刻みのまま (領域内の BEND・MULT (ANGLE=0) は両モードで対応: docs/17 §5.4)。

### B81 スピン追跡 sprot の縦磁場の足し方

- 現象: スピン追跡 sprot の縦磁場: `bz = bz0/pzm + bsi` で bsi = bz·al を p0 で規格化したまま z 軸の向きに足す。(1) δ≠0 で (1+a)B∥ の歳差が 1/(1+δ) 倍にならない (δ = −5e-3、0.12 rad で 6e-4 rad)、(2) 軌道が傾くと bsi·ẑ の運動量に垂直な成分が B⊥ に二重に入る、(3) 双極 + ソレノイド (tdrift) の `bsi0 − ak0x·y − ak0y·x` が T-BMT と 3.6e-3 rad 合わない。
- 確度の根拠: ソースの読み + Thomas-BMT の数値積分 (v2 は 1e-7〜1e-5、K64 の式は 6e-4〜4e-3 ずれる)。gs での照合は記録に無い。
- pysad での扱い: v2 で修正 (SOL 領域と UND では運動量の向きの磁場の積分 ∫B∥dl/(Bρ) を運動量の向きに置く。k64 モードは再現)。Emittance[]・EMIT の POL の量 (同じ縦磁場の足し方) は B130 で修正 (k64 モードは K64 の式のまま)。

### B83 スピン追跡 sprot の歳差の角が、刻みが粗いと小さい

- 確度の根拠: ソースの読み + 解析式。確認 (A2): 24 セル FODO (3 GeV、RF 4 MV) の 1 周のスピン角が k64 −1.1940907 rad、v2 −1.1935299 rad (差 5.6e-4 rad/周)。偏向磁石に `EPS=1E-5` を付けると gs −1.1935395510、v2 −1.1935395636 (1e-8 で一致)。k64 の誤差は刻みを細かくすると消え、v2 は 57 倍速く収束する。
- example/07 の保存値: example/07 の 500 周後の保存値 0.8794 rad (gs・k64) は v2 の 1.1516 rad と違うが、**この K64 の刻みの誤差が 500 周に積算した値で物理の値ではない** (EPS=1E-5 で gs 0.3969、v2 0.3970)。

### B84 空洞が 2 つ以上に分割されると wake の蹴りの合計が大きくなる

- 影響: 空洞・RF つき MULT の wake の大きさ (分割数に依る。20 MV (1 分割) と 200 MV (4 分割以上) で 1.25〜1.5 倍の差)。
- 確度の根拠: ソースの読み + 位置によらない wake の表でのエネルギー変化 (v2 は分割数によらず 5e-3 で一致)。k64 モードは gs と一致する追跡を再現。

### B85 AUTOPHI の空洞: TRPT でないとき位相の差が消える

- 現象: `phis=merge(0.d0,merge(phic,w*trf0,autophi),trpt)` は TRPT でないとき phis = phic にするので dphis = 0 になり、足したばかりの DZ·w も PHI も効かない。光学 (tcave.f: phii = phic) とも合わない。tcave.f は autophi のとき dvcacc・ddvcacc を足さないので、空洞がすべて AUTOPHI だと実効の RF の傾きが 0。
- 影響: AUTOPHI のリングの追跡 (位相の差が消える)・Emittance[] の RF の傾き。SADHelp に AUTOPHI の説明は無い (意図は未確認)。
- 確度の根拠: ソースの読み。TRPT の場合は gs と全桁一致 (v2 の定義 = K64 の TRPT の動作)。
- pysad での扱い: v2 は TRPT のときの形 (phis = 0) にそろえ、追跡・CALC (TRPT の加速)・Emittance[] に AUTOPHI を実装 (k64 モードは NotImplementedError)。

### B87 ttinit.f の JITTER OFF (QUIET) の重心合わせの基準が分布の作り方と合わない

- 現象: `ttinit.f` の JITTER OFF (QUIET) の重心合わせの基準が、分布の作り方と合わない。px の基準は `epx·dp0 − ax/bx·ex·dp0 + dpx` だが、分布の px の平均は `epx·dp0 + dpx` (ax/bx の項は分散を含まない xi に掛かる)。結合 R1..R4 も基準に入っていない。
- 影響: DP0≠0 で EX≠0 かつ AX≠0 (または結合あり) のとき、QUIET の重心が設計値からずれる (例: px の差 2.5e-5、統計誤差 3e-7)。
- 確度の根拠: ソースの読み + 統計 (n=200000 の JITTER ON の平均が v2 の基準と 4σ 以内、K64 の基準から 20σ 以上)。gs は MEASURE が無出力 (B42) で確認できない。
- pysad での扱い: v2 で修正 (分布の作り方と同じ写像で求めた設計の重心に合わせる。k64 モードでは MEASURE を無視。`measure.ttinit(center_fix=False)` で K64 の式)。

### B89 SPAC の力が 1/γ 倍に弱い

- 現象: SPAC の力が 1/γ 倍に弱い。spfield は静止系の電位 φ' (= Σ 個数/r') の勾配をそのまま実験室系の場として使う (`ex = −∂φ'/∂x`、`ez = −∂φ'/∂ζ / γ`)。正しくは E⊥ = γ E'⊥、E_z = E'_ζ で、どちらも γ が 1 つ足りない。
- 確度の根拠: 確定 (gs で実測: 5 MeV・1e11 個の rms x 0.6226 mm は K/γ の式 0.645 mm に近く、K の式 1.639 mm と合わない)。
- K64 を直した gs との照合 (§7): γ の因子を直した gs の蹴りは、直す前の γ 倍になる。3 次元ガウス束 (200 MeV/c、N = 1e11、σ = 1 mm、σz = 2 mm、DRIFT L = 0.5 m・`RADIUS` = 0.02、10 万粒子) では、直した gs の横の傾き ⟨x Δpx⟩/⟨x²⟩ は 1.236e-4・1.213e-4 で、解析値 1.657e-4 より 25〜27% 小さい。縦の傾き ⟨z Δδ⟩/⟨z²⟩ は 5.42e-4 で、自由空間の解析値 5.27e-4 に近く、導体の管の中の解析値 2.15e-4 の 2.5 倍。v2 は、同じ束で、導体の管の中の解析値と横・縦とも傾きが 0.5% 以内で合う (導出と数値は物理ガイド 17 章 §7.5)。v2 と直した gs の差の原因 (K64 の格子の粗さ、管の壁の扱い) は調べていない。

### B91 MULT の RADIUS の空間電荷は spkick の呼び出しの引数が合っていない

- 現象: MULT の `RADIUS` の空間電荷は、`spkick` の呼び出しの引数が合っていない (`sx,sy,sz` を余分に渡す)。さらに空間電荷のキックの長さ `al*wm` は最後の回だけ wm = wi/2 で、合計が L の (ndiv − 1/2)/ndiv 倍。
- pysad での扱い: v2 は MULT の RADIUS の SPAC を実装 (ANGLE=0・VOLT=0・SOL 領域の外。空間電荷のキックは ndiv 回とも L/ndiv)。入れられない MULT はメッセージを出して空間電荷なしで追う。k64 モードは空間電荷なし。

### B98 SPAC の中の粒子数が少ないと落ちる・NaN になる

- 現象: SPAC の中の粒子数が少ないと落ちる・NaN になる。spmesh は縦を nza = 10 枚 (np < 4000) のスライスに npz = ceil(np/nza) 個ずつ分け、`dz2 = zz(itab(np)) − zz(itab((nza−1)·npz+1))` を計算する。np < 9·ceil(np/10)+1 では添字が np を超えて配列の外を読み、等しいと最後のスライスが 1 粒子で dz2 = 0。
- 影響: np = 2・15・33 は SIGSEGV、5 は Bus error、9・10・11・19・25・28・81・82 は NaN (全粒子が失われる)。RADIUS が小さい絞りで粒子が減る途中でも当たる (docs/31 の「小さい RADIUS>0 で gs が落ちる」の原因)。

### B99 tvcorr.f の corlength≠0 の枝の規格化で DX の rms が delx/√2 になる

- 現象: tvcorr.f の corlength≠0 の枝は `s = 1/sqrt(4Σw²+2)` で、複素数 c の絶対値の 2 乗平均を 1 に規格化する。tcorr.f は DX = Re(c)·delx、DY = Im(c)·dely と使うので DX の rms は delx/√2。同じサブルーチンの corlength=0 の枝は成分ごとの規格化 (1/2 なし) で整合しない。
- 確度の根拠: 規格化の根拠は確定 (K64 は複素数の ⟨|c|²⟩ = 1 にする。corlength = 0 の枝は実部・虚部それぞれ分散 al/n で、2 つの枝で実部・虚部の分散の約束が揃っていない。試験: k64 は ⟨|c|²⟩ = 1.0、v2 は 2.0)。「DX の rms = delx」が作者の意図かは推定のまま (作者の文書による裏づけは無い)。

### B100 trcodf・trcods が旧い添字 15..18 を直書きしている

- 現象: `trcodf`・`trcods` が添字 15..18 を直書きしている (DETR を入れる前の番号。今は DETR DX DPX DY で DPY が入らない)。`trcodm` は名前で書いてあり正しい。FIXCOD が保存する基準 `twiss(*,ndim,*)` を読む手段が K64 の FFS に無い (読むのは旧補正パッケージ mbmp.f と DRAW のモニターの読みだけで、K64 の FFS から呼ばれない)。
- pysad での扱い: v2 は EX EPX EY EPY DX DPX DY DPY の 8 関数を保存し、`Twiss["RDX",k]` (基準)・`Twiss["DDX",k]` (現在 − 基準) で読める (REFERENCE と同じ参照光学に置く)。k64 モードは未対応。

### B106 tradke の dbeam の b = bzh·0.5

- 確度の根拠: 式の一貫性 (数値の効果は 1e-13 以下: 結合のある SOL つきリングの Emittance[] は 13 桁変わらない。拡散の項は ⟨u²⟩⟨P⊥²⟩ で、横方向の減衰 ⟨u⟩ に対し ⟨u²⟩/⟨u⟩ ≈ 1e-6 だけ小さい)。

### B107 RADINT の BMAG の CKL1Y の cos は sin の誤記

- 現象: RADINT の BMAG の `CKL1Y = −cos(θ)·DKL1` は sin の誤記。θ=0 (回転なし) の K1≠0 の BEND でも勾配ベクトルの y 成分が 0 にならず、Y 方向の分散 η_y に 2 k h η_y の項が余計に入る。(QUADRU の `−DKL1` と軌道のずれの扱いは B126)。
- 影響: 結合のあるリングで K1≠0 の BEND に Y 方向の分散があるときの I4V: 24 セル FODO + skew 四極 + K1 = ±0.1 の BEND で I4U + I4V が物理的な I4 (結合のある 5x5 行列) と +1.6% (K1 = +0.1)・+2.7% (−0.1) 違い、DU・DV・Je が 1 次の摂動論と 0.3 違う。
- 確度の根拠: 確定 (y 成分を +sin(θ)·K1 にすると I4U + I4V が独立な I4 と 1e-7、DU・DV・Je が 1 次の摂動論と 3e-3 以内。K1=0 または結合なしでは同じ。θ ≠ 0 の数値の確認は無い: 傾いた BEND は閉軌道が大きく動く)。

### B108 ANGLE=0 の BEND と K0 つき MULT の端の角も、放射の行路を変えない

- 現象: ANGLE=0 の BEND (tsteee・tsteer、K0 だけの補正磁石) と K0 つき MULT の端の角は、B75 と同じ「端の蹴りを偏向角に入れるが行路は変えない」作り。
- 確度の根拠: 確定 (硬い端の一様磁場の極の厳密な幾何 (円弧と直線) とロビンソンの定理 Je = 2 + dln(Σ B_i² l_i(δ))/dδ。24 セルの FODO に極 3 個の組 (K0・−2K0・K0) を入れ、AE = (0.3, 0.3) で ΔJx = 厳密 +0.01440、v2 +0.01487 (1.032)、K64 +0.02992 (2.08 倍)。(−0.2, 0.4) で 1.037 と 2.16 倍。K64 は端の項が約 2 倍 = B75 と同じ誤り)。
- pysad での扱い: v2 で修正 (`_tsteee` の `tradke` に tin = tan(AE1)・tout = tan(AE2) を渡す。ANGLE≠0 の `tbende` と同じ)。k64 モードは K64 のまま。MULT・K1≠0・K0≠0 の ANGLE=0 BEND の端の角 AE1・AE2 を実装し (CALC・Emittance[]・追跡。k64 は gs と全桁一致)、放射の行路も v2 で修正した (B143)。追跡 (`tsteer`) の端の放射も v2 で修正 (ΔJx は厳密な幾何の 1.03〜1.04 倍)。傾き 30 mrad の極の 0.02〜0.03 は K0 に依らない 2.7% の系統差 (AE に比例、極の長さ・間隔に依る。原因未特定)。

### B109 tbgrote の trans(5,6) が写像の微分と違う式

- 現象: tbgrote の trans(5,6) が、写像の微分 zf/pzf·(1 − pr/pzf·r33·dpzidp) (コメントアウトされた式) ではなく r33·(dpzf·pr/pzf + dpzi/pzi) − dr33 になっている。dr = 0 でも dpzi·(pr+1)/pzi が残る。
- 確度の根拠: 確定 (tchge の解析的な 6x6 行列と写像 `_tchge_cod` の有限差分 (3 つの条件、入口・出口): K64 は (5,6) が 1.3e-5 (= px² + py²) ずれ、v2 は全成分 4e-12 以内)。

### B111 放射の反作用の角度の項の符号が tradke と tradkn で逆

- 現象: 放射の反作用の角度の項の符号が tradke (Emittance[]・閉軌道: `ddpx = +0.5·dpx·dg`) と tradkn (追跡: `−0.5·dpx·dg`、dg < 0) で逆。エネルギーを失う間は同じ磁場が運動量の小さい粒子をより強く曲げる (BEND の中の平均 δ = dg/2 → 偏向角 +|dg|/2 倍) ので追跡の符号が物理的に正しい。
- 影響: RADCOD ON の閉軌道が追跡で閉じない (3 GeV・周長 105.6 m の FODO で 1 周 x −4.3e-7 m、z 2.4e-6 m。RADTAPER ありで 2e-6・1e-5 m)。閉軌道・U0・チューン・ダンピング・エミッタンスが相対 1e-5〜1e-3 動く (大きなリング A (3 GeV、603 m): εx +1.9e-4、ダンピング率 +2e-4)。
- 確度の根拠: 確定 (gs で再現。符号は解析的な導出と、反転後に閉軌道が 1 周で 1e-9 m で閉じることによる。作者の意図の裏づけは無い)。符号は確定 (放射反作用つきのローレンツ力の数値積分と v2 の tradke が 6 桁一致。k64 は 1 台の偏向磁石・既定の EMITDIV = 1 で Δpx が 9% 違う)。
- pysad での扱い: v2 で修正 (tradke の ddpx・ddpy と行列 D・B の微分の符号を反転。RADTAPER の BEND の重みは、Emittance[]・EMIT・追跡とも (δ_l + δ_l+1)/2 にそろえた: K64 は Emittance[] が (3δ_l + δ_l+1)/4、追跡が (δ_l + δ_l+1)/2。連続な放射で要素の中の損失が線形のとき、曲げ角を設計値にする係数は運動量の調和平均で (δ_l + δ_l+1)/2 になる。同じ係数を両方に使うので閉軌道は追跡で閉じる)。k64 モードは再現。v2 の Emittance[] (RADCOD) は gs と相対 1e-4〜1e-3 ずれる。RADTAPER の BEND の係数は (δ_l + δ_l+1)/2 が物理的なので、v2 は Emittance[] も追跡もこれにした (3/4 は K64 の粗い離散化に合わせた係数)。v2 の Emittance[] が gs とずれるのは K64 の誤差。微分の誤りは B138。

### B112 放射の古典半径が粒子の質量によらない

- 現象: 放射の古典半径が粒子の質量によらない (`re0 = elradi`、電子の値。`rclassic = charge²·re0`)。追跡の `tradkn` は光子数 (5/(2√3)) α γ θ と臨界エネルギーから δ を下げる超相対論的な式で、β の因子が無い (U0_K64 = U0/β³)。
- 影響: MASS≠電子の粒子の放射: 30 GeV/c の陽子 (γ = 32) の U0 が古典式 6.88e-4 eV に対し K64 は 1.2651 eV (mp/me = 1836 倍)。β の因子は γ = 32 で +0.15% (β < 0.99 では 1/β² ほど大きい)。
- 確度の根拠: 確定 (K64 の値は gs と全桁一致。古典式 U0 = (2/3) r_p mc² β³γ⁴ Σθ²/L と v2 の追跡の 1 周の δ の変化が 1e-6 で一致)。
- pysad での扱い: v2 で修正 (`re0 = elradi·elmass/amass`)。β の因子は、この項では直さず、B167 で直した (γ < 300 の粒子)。k64 モードは再現。TouschekLifetime・Intrabeam・RADINT の `rclassic` は K64 のまま (陽子での確認なし)。k64 は gs と全桁 (1.5・3・30 GeV/c の陽子の U0)。B167 を直す前の v2 の U0 は古典式のちょうど 1/β³ 倍 (1.5・3・30 GeV/c で 64%・15%・0.15%。γ ≫ 1 では 3/(2γ²))。

### B113 F1 の放射の断片が、自分自身に繋がる BEND・隣り合う BEND の間に入らない

- 現象: tfgeo の `inext`・`iprev` (「同じ型 (BEND) の次の要素。間は長さ 0 の要素だけ」を繋ぐ。リングの終わりは先頭に回って探す) により、先頭が長さ 0 の MARK の輸送路の最後の BEND は自分自身に繋がる (iprev = inext = 自分)。tbend・tbendi は `iprev == 0 .and. fb1 /= 0` で入口側、`inext == 0 .and. fb2 /= 0` で出口側に F1 の放射の断片を入れるので、この BEND は F1 の断片の放射が無い。隣り合う BEND の間も同様。
- 影響: F1・FRINGE のある BEND の RAD の追跡 (1 個の BEND の輸送路で 3%、隣り合う BEND の 12 セルのリングで 3.6%)。意図かどうかは未確認。

### B114 ずれた BEND の CALC の出口のドリフトが逆向き

- 現象: ずれた BEND の CALC (tbende の tchge) の出口で、tbrote の `dz1 = dz·c0 − dx·s0` (入口は `dz·c0 + dx·s0`)。出口の (dx1, dz1) の両方の s0 の符号が逆で、出口のドリフトが逆向きになる。
- 影響: 矩形磁石 1 台の DX = 2 mm でチューンが (2.7e-5, 2.0e-5) 動く (追跡は動かない)。K1=0 の BEND の CALC と追跡の写像が行列で 5.2e-4 ずれる。大きなリング A に DX を入れた CALC のチューンが追跡と 3e-7 (v2 は 6e-8)。
- 確度の根拠: 確定 (gs で再現。厳密な幾何 (弦に垂直なずれの帯の中の円弧) で矩形は光学が不変、扇形は x-px の行列が 8.6e-6。v2 の CALC は 2e-8 で一致)。

### B115 RADINT は ANGLE=0・K0≠0 の BEND を積分に入れない

- pysad での扱い: v2 で修正 (K0 を曲げ角として扱う。端の角なし、TOTAL BENDING ANGLE には足さない)。
- 確認と限界: U0・I2・I3・σδ は使える (U0 1.1e-3、σδ 2.2e-3)。極の中を直線の基準軌道の中の場として積分し (扇形の h² の収束・I4 の h³ の項を入れない)、CALC の分散が極の分散の発生 (η' += K0 δ) を含まない分を 1 周の周期解で補正した。I1〜I5 は独立な積分と 5e-5、εx・Jx は RF なしの Emittance[] と 1e-4・2e-4 で一致 (3.5%・0.7% の差の原因は極の扇形近似 + CALC の分散。RF あり Emittance[] との +0.7% (Jx) は RF の位置の分散の物理的な効果で、独立な 4 次元の写像が再現)。k64 モードは再現。

### B116 Polarization・PolarizationTime が符号つきの率を緩和率に使う

- 現象: `Polarization`・`PolarizationTime` は、逆向きの磁場 (挿入光源の交互の極) があっても符号つきの率 sdamp = n·gintd = Σ r_i (b_i·n) を緩和率に使う。逆向きの極が相殺する。
- 影響: ASTRID2 + MPW で P = 92.376% (一定。独立な式は 70.16%)、τ = 28842 s (独立な式 21886 s。実際より 31% 長い)。K64 の RADPOL 追跡の緩和は Σ r (b·n)² の側。
- 確度の根拠: 確定 (独立な式 P = (8/5√3)⟨ρ⁻³⟩/⟨|ρ|⁻³⟩、1/τ = (5√3/8) r_e ƛ_C c γ⁵⟨|ρ|⁻³⟩ と、K64 の追跡の緩和率の比 (MPW あり/なし 1.311) で確認)。
- pysad での扱い: v2 で修正 (緩和率に符号に依らない Σ r_i (b_i·n)² (`sdamp_rel`) を使う。P = 0.70190、τ = 21915 s (3.9e-4、1.3e-3 の差))。k64 モードは再現 (P は NaN: B55)。n が傾く・非平面のリングは厳密式 Σ r (1 − 2/9 (n·v)²) を v2 に入れた (`spin.ST_EXACT`。垂直の偏向・傾いた n・水平磁場の MPW で独立な Derbenev-Kondratenko の数値積分と τ が 1e-5〜2e-3)。分子の運動論的偏極 (`spin.KINETIC`)、脱偏極率の放射の刻みごとの積分 (`spin.STEP_RATE`) も入れ、P は 0.1〜0.6% (脱偏極率が分母の 15% 以上では 2〜3%) で合う。A2 の Σ r (b·n)² は n が b に垂直で 0 になる (水平磁場の MPW で τ が 32% 短い)。

### B117 tbendi (K1≠0 の BEND の追跡) の端が薄い写像

- 現象: `tbendi` (K1≠0 の BEND の追跡) の端は薄い写像 (`pxi = px + tanp1·x/ρe` など) で、端面までのドリフトと端面から扇形の面までの弧 (x tan e の項) を入れない。CALC の `tbedge` (tbedgedrift → tbedgemaxwell → tbedgebody) は厳密。
- 影響: K1≠0 の BEND の CALC と追跡の x-px の行列が軌道のずれ (x0 = 1 mm) で 1.1e-5 違う (E = 0.25 で 2.7e-6)。K1=0 の追跡 (tbendcore) は厳密で CALC と合う。
- pysad での扱い: v2 で修正 (`DISFRIN=0` かつ端の角 ≠ 0 のとき、追跡の端を `tbedge` と同じ厳密な写像にする。追跡は厳密な写像と 1e-10)。k64 モードは再現。四極の磁場が端面でなく半径方向の面で始まる模型は K64 の仕様で、CALC・追跡とも同じ (直さない)。

### B118 HurwitzZeta の s が複素のとき誤る

- 現象: `HurwitzZeta[s,a]` の s が複素で、a を 1 以下に畳んだ値が 0.5 以上 1 未満 (a = 0.5・1.5・3.5 など。0.25・1・2・10 は正しい) のとき誤る。`Zeta[s]` の臨界線上の零点は 1e-16 の雑音。
- 影響: 複素の s の HurwitzZeta: 相対 1e-6〜1e9 の誤り (例 `HurwitzZeta[2+I,.5]` = 3.9549+2.1791 I、真値 3.5075+2.0314 I)。Zeta 40 点・HurwitzZeta の他の点は 1e-13 以内で正しい。
- pysad での扱い: v2 は真値を返す (`specfn_cx.py`)。**k64 モードも真値を返す** (gs の誤った値は再現しない: 再現には複素の不完全ガンマなどの直訳が要る。要判断)。gs の値が必要なら gs を使う。複素の特殊関数の gs の誤りの全体は B158 (732 式の走査。追加した 15 関数で 641 式が gs と 1e-9)。

### B123 tphrec が規格化した ppx1・ppy1 をさらに pp で割る

- 現象: `tphrec` の `c1 = (cost·ppx1 + sint·ppy1)/pp` は、すでに規格化した `ppx1 = ppx/pp`・`ppy1 = ppy/pp` をさらに pp (≈ 曲げ角、数 mrad) で割る。c1・s1 は偏光の回転角 χ の cos・sin のはずなので |c1| ≤ 1。
- 影響: 光子の偏光の Stokes ξ1 が ±1 を超え 1e3〜1e6 (gs の PhotonList の 8 列目が −3735.37、−1.0015e6 など)。

### B125 spdepol の脱偏極率が emittance/減衰率に比例する

- 現象: `spdepol` の脱偏極率が emittance/減衰率に比例する。2 次の零位相の項 (`spintrm` の `cm0 = −mat/(e^{cφ} − 1)`、位相が打ち消し合う 2 次の積で cφ = −2λ のとき分母 ≈ 2λ) が、平衡のエミッタンス (すでに 1/(2λ) を含む) にさらに 1/(1 − e^{−2λ}) を掛ける。正しい率は光子の跳びの拡散 D だけで決まり、減衰率に依らない。`spintrm` のガウスの項の 2π も余分 (幅 0 の極限で 2π·cm0。正しくは √π/a)。
- 影響: `Polarization` が使えない (B55 の NaN は桁あふれで、直しても 4.2 GeV・12 MV の 12 セル FODO で P = 1.27e-4 (率 4.3e-5 /周)。独立な率 2.3e-8〜4.5e-8 の約 1000 倍。追跡は (10.4 ± 1.6)e-8)。
- 確度の根拠: 位置の特定は数値の依存性 (e に比例、λ に反比例、ssprd に依らない) による。K64 の式の導出 (Mathematica 由来の 6 次までの展開) には戻っていない。独立な値は導出・線形の軌道 + 厳密なスピン回転の MC・追跡。
- gs の実測: 24 セルの FODO リングで偏向磁石を 0.8 rad ロールすると gs の Polarization = 2.098e-4 % (有限、|cb| < 18 の枝に入る例。pysad の k64 は全桁一致、v2 は 1.994 %。独立な値は追跡していない)。
- pysad での扱い: v2 は独立な式で置き換え (SLIM の 1 次の摂動にスピンの歳差の位相の変調 (シンクロトロン側帯) を厳密に取った項を入れる。`spin.sideband_depolarization`)。4.2 GeV・12 MV で追跡の 0.43 倍 (過小評価。軌道の非線形が残る)。k64 モードは K64 の式のまま (B55)。

### B126 RADINT の QUADRU に渡す軌道の位置と、K1<0 の勾配ベクトルの符号

- 現象: RADINT の QUADRU は、四極の中の軌道の位置 (dx, dy) に Twiss の閉軌道 DX・DY だけを渡し (四極自身の据え付けのずれ DX・DY を引かない)、K1<0 の四極では勾配ベクトル CKL1 の符号が逆 (DKL1 の符号つき)。(B107 の 2 つ目)。
- 影響: 軌道がずれた四極の RADINT の Jx・Jy: 24 セル FODO で ΔJx = +0.0028 (正しくは +0.0078。追跡 +0.00781、Emittance[] +0.00786)。Y 方向のずれ + skew 四極の ΔJy は符号が逆。
- 確度の根拠: 確定 (平面リングの 3x3 行列の放射積分と RAD つき 6 次元追跡の 1 周写像の両方。経路長が変わらない QF : QD のずれの比 (DX = 1e-4・2.2974e-4) で比較)。
- pysad での扱い: v2 で修正 ((dx, dy) = 閉軌道 − 要素の DX・DY、勾配ベクトルは |K1|·(dx, dy)/r)。k64 モードは gs と全桁一致 (再現)。SEXT (フィードダウン)・BEND (DX・K1 の勾配) の軌道のずれは RADINT に入れていない (K64 が軌道を無視する作り)。経路長が変わるずれでは RADINT (δ = 0 の約束) と Emittance[] の J が δ の分だけ違う。

### B127 WSPAC の twspace が一周の最後のスライスで配列の外を読む

- 現象: WSPAC の `twspace` は `p1 = (1+δ)·(gammab(l) + gammab(l+1))/2` で、`tturne.f` の最後の `tintrb(…, iend+1)` (l = nlat、一周の最後のスライス) では `gammab(nlat+1)` が配列の外で 0 になり、p1 が半分、レンズ ∝ 1/(p1² h1) が 8 倍強い。
- 影響: WSPAC の Emittance[] のチューンシフトが 3〜4% 強い (0.2 GeV の 12 セル FODO で x 4.3%・y 3.0%。大きなリング A でラスレットの積分に対し K64 は 1.0085・1.0109)。
- 確度の根拠: 確定 (gs の `tintrb.f` の複製に出力を足して再ビルド: l = nlat で `GAMB 75 391.3902 0.000000 195.6951 391.3902`。108 個のレンズは一致、最後の 1 個だけ 8.0 倍)。

### B128 SynchroBetaEmittance が始点の分散の大きいリングで過大

- 現象: `SynchroBetaEmittance` が大きなリング A (3 GeV、周長 603 m、νs = 0.0041、RF 1.4 MV) で 6.18e-9 を返し、Emittance[] の 1.55e-10 と 40 倍違う。AzimuthalModes 3〜8 で変わらず、12・20・30・32 以上で 3.19e-9・1.46e-9・8.50e-10・7.87e-10 と動き続ける。νs の入力・エネルギー・6 極の強さにも依らない。
- 原因: K64 の `tefsetup` が 1 周の写像 X' = T X + h1 の源泉 h1 に閉軌道 c(δ) (1 次の分散 η δ を含む) をそのまま使う (固定点が c にならず、2 次元の回転では平均が c の半分になる)、`tesumb` が x_b の 2 次のモーメントに η η σδ² だけを足し相関 η σδ² (`beam(16:19)`) を入れない。リングの始点の分散 η ≠ 0 で εx が始点に依り数倍〜40 倍過大 (24 セル FODO の始点を QF・BEND・BEND の途中にして 6.54・6.54・4.74 倍、gs でも同じ。η が小さい PF・ASTRID2 は 1%)。
- 影響: 大きなリングで使えない (独立な 6x6 の平衡 1.5173e-10 と、RAD + FLUC の 6 次元追跡 (60 粒子、4000 周) の 1.6e-10 と合わない)。PF・ASTRID2・SP8 (大きなリング B、8 GeV) は Emittance[] と 0.5〜1% で合う。
- 確度の根拠: 確定 (原因を特定。gs も pysad k64 も 6.18e-9 だった)。
- pysad での扱い: v2 は源泉から 1 次の分散を引き、軌道の δ 依存の効果を解析的な 2 項に分けて入れる (`tesumb_v2`): Emittance[] の 1.0003〜1.0005 (FODO)・1.0084 (大きなリング A、AzimuthalModes 3。32 で 1.0011)・1.0045 (SP8 (大きなリング B))・1.005 (PF)・1.006 (ASTRID2)。k64 は K64 のまま (gs と 2e-7)。v2 は、AzimuthalModes m と 1.5 倍の m の emitx が 20% 以上違えば警告を出す。k64 モードは gs と同じ (警告なし)。使うときは AzimuthalModes を変えて収束を確認し Emittance[] と比べる。`AzimuthalModes->1` は pysad が IndexError (gs は 8.6e-7 を返すが意味がない)。上の警告は、v2 の大きなリング A では出なくなった。

### B129 CorrectOrbit の Micado が全補正量の最小二乗解の先頭 nx 個を使う

- 現象: `CorrectOrbit` の `Solver->{"Micado",n}` (`Condition` なし) が、選んだ nx 本の補正量でなく、全補正量の最小二乗解の先頭 nx 個を使う。ハウスホルダー変換のあとの `call tsvd(a,b,x,eps,svd)` で、新しい tsvd は配列の大きさを `size()` で取る (コメントアウトされた旧 `tsolva(a,b,x,nx,nx,mdim,eps)` は nx を渡していた) ので全 n 列を解き、x(nx+1:n) = 0 にする。
- 影響: 24 セル FODO (BPM 48 台、垂直ステアラ 24 台) の補正後の垂直 rms が補正前 9.41e-5 m に対し Micado n=1 で 1.46e-4 (悪化)、n=3 8.2e-5、n=6 1.19e-4、n=8 1.75e-4 (本数を増やしても単調に下がらない)。
- pysad での扱い: v2 で修正 (上三角の nx x nx だけを解く。n=1 4.74e-5 … 24 本 2.06e-5 と単調に下がる)。k64 モードは gs と 1e-6 以内で再現。`Condition` つき (CorrectLocal) の Micado は選んだ列だけで `psvdcond` を解く元の分岐で K64 でも正しい。水平・2 平面同時の Micado も gs の k64 と 5e-6 で一致し、v2 は単調に下がる。`SVDmode->1` は B157。`Bump` つきは未確認。

### B130 Emittance[]・EMIT の tradke が運動量の向きの磁場の積分を z 軸の向きに足す

- 現象: Emittance[]・EMIT の `tradke` は、運動量の向きの磁場の積分 (縦磁場 bz·al、端の ψ) を z 軸の向きの磁場として足す。運動量が z 軸から傾くと (傾いたソレノイド・軸を外れた粒子) (1) 向きの変化から作る B⊥ (すでに運動量に垂直) に垂直成分が二重に入り、(2) δ≠0 で (1+a)B∥ の歳差が 1/(1+δ) 倍にならない (追跡側は B81)。
- 影響: ずれて傾いたソレノイド (GEO=1 の SOL に DX DY DPX DPY) の POL: SpinTune の追跡との差 1.5e-4〜1.1e-3、n0 の向き 2.5e-3〜1.5e-2 rad (小さな FODO・大きなリング A・PF・ASTRID2・ASTRID2 + MPW で同じ)。
- 確度の根拠: 確定 (回転した縦磁場の歳差の閉じた式 (傾き 1〜50 mrad・1〜3 T・0.3〜1 GeV の 5 通り) と追跡が 5e-7、Emittance[] の srot が 1e-8。Thomas-BMT の数値積分と 3e-5)。
- pysad での扱い: v2 で修正 (B⊥ = 向きの変化 (asin)、B∥ = [bz·al + (bx px + by py)·al/pz + ψ]/(1+δ) を運動量の向きに分けて足す。SpinTune の差は 1e-13〜5e-7、n0 の差は 0〜1e-5 rad)。k64 モードは K64 の式 (`spin.SOL_BPAR = False` でも旧式)。1〜3 T・0.3〜3 GeV で確認、bz ≥ 3 1/m の QUAD・MULT は 1e-4 台。

### B133 WSPAC ON の CALC・CALC6D は入口以外の Twiss が NaN

- pysad での扱い: v2 は CALC6D と RFSW ON の CALC (4D) に空間電荷を入れる (6D の経路。Emittance[] のチューンと 2e-6、一次のラスレットと 0.15%)。K64 の `qwspac` の直訳ではないので gs との比較はできない。k64 モードは空間電荷を入れない (gs が NaN)。

### B135 追跡が BEND の座標の回転 (ROTATE) をスピンの系に掛けない

- 現象: 追跡 (track6: `tbshift`・`tent`) は、BEND (K1=0・K1≠0 の `tbshift`) と ANGLE=0 の BEND (挿入光源の極の `tsteer`) の座標の回転 (ROTATE) をスピンの系に掛けない (四極の `tsolrot` は回す)。スピンが回さない系の鉛直軸のまわりに歳差する。
- 影響: ROTATE≠0 の BEND の POL の追跡。ROTATE = 90°・K0 = 0.064・L = 0.0875 m の BEND 1 台で、追跡のスピン回転行列は y のまわりの回転 (R[0,2] = −0.1479)、厳密な Thomas-BMT の積分と Emittance[] の srot は x のまわり (R[1,2] = +0.1479)。水平磁場の挿入光源 (ROTATE = 90°) のリングの追跡のスピン。
- 確度の根拠: 確定 (pysad の k64 = K64 の翻訳が厳密な Thomas-BMT の積分と 0.1 以上違い、Emittance[] は一致。gs の追跡のスピンで同じかは未確認で、K64 の翻訳からの推定)。

### B136 偏向磁石の本体で、py ≠ 0 の粒子のスピン回転が厳密な値と違う

- 現象: 偏向磁石の本体で、鉛直方向の傾き py ≠ 0 の粒子のスピン回転が厳密な値と (2+a) θ py だけ違う。運動量の向きの磁場の歳差 (1+a) B∥ ds (B∥ = B·v̂) を入れない分 (1+a) θ py と、さらに θ py (フレームの回転と運動量の向きの外積の系の混在と推定。未確定)。K64・追跡・Emittance[] の 3 つとも同じ。
- 影響: 扇形 (E1=E2=0)・K1=0・L = 1.2 m・15°・0.5 GeV・py = 5e-3 で R[0,1] が厳密 −1.462e-3、追跡・Emittance[] −4.05e-3・−4.07e-3 (差 −2.58e-3 ≈ −(2+a) θ py)。D[z,py] の差は −(2+a)θ。n0 の傾き・SpinTune・脱偏極の D に効く。軸上・x・δ は 1e-12〜1e-7 で厳密に一致。Emittance[] の D と追跡の D が鉛直の軌道・分散が大きいリング (0.5 GeV・y 軌道 6 mm) で食い違う (追跡の δ キックへの応答 0.0963 に対し、Emittance[] の N の δ 列 0.0025) 原因の一部と推定。
- 確度の根拠: 確定 (厳密な Thomas-BMT の積分 [`example/16_spin_polarization/spin_bend_vertical_angle.py`](../example/16_spin_polarization/spin_bend_vertical_angle.py)。原因の分解のうち θ py の項は推定)。

### B137 追跡の K1=0 の BEND のスピン軌道結合 D が刻みに強く依存する

- 影響: 同じ BEND の D の行 0 の y・py 列が、刻みなし −0.075・0.054、0.05 m の刻み −0.032・0.099 (0.005 m まで収束)、Emittance[] −0.094・0.068。収束値は厳密な積分に近い (B135 を除く)。
- pysad での扱い: **v2 で修正** (原因は B342: 端の ψ の歳差を本体の回転と 1 回で回す合成の非可換。刻みの粗さそのものではない)。
- 再測定: B165・B235 の後の再測定 (0.5 GeV・15° 扇形・K1=0、Maxwell 場の基準を出口のフリンジ幅 w → 0 に外挿した ∂ω/∂y = (+0.063934, 0, +0.009567)・∂ω/∂py = (−0.043755, 0, +0.554514)。ω = 回転ベクトル): 追跡の D の y の列は、K64 の足し方で刻み n に対し誤差 −D/n (n = 53 で x 成分 −1.2e-3 = 1.9%)、v2 は n = 1 でも 3e-5 以内。py の列は x 成分 −7.4e-4 → 8e-5。断片に切ったときの P の刻み依存 (docs/31 の ASTRID2 + 傾いた MPW、P_dk が刻み 0.05 → 0.0125 m で 0.5877 → 0.6035) もこれ。v2 は 0.5821 → 0.5819。
- 限界: Emittance[] の py の列の z 成分に刻みの 1 次の誤差が残る (EMITDIV = 16 で 1.1%、原因未特定。P_eq への影響は 1e-4 以下)。

### B138 `tradke` の微分 (`irad > 6` の節) の 4 点の誤り・近似

- 現象: `tradke` の微分 (`irad > 6` の節) に 4 点の誤り・近似がある: (1) 区間の始点の座標に関する微分 `tr1` を、終点の座標に関する微分を要する D・B の更新 `D += tr1·(T + D)`・`B = (I+tr1) B (I+tr1)ᵀ` にそのまま使う (正しくは tr1 ← tr1·tr2⁻¹)、(2) `dddpx` の 2 項目が ddpx·ddg (正しくは dpx·ddg)、(3) `tr1(1,:)` の x' = x + ddpx·c1 の c1 = al1/(3 pr) の微分が無い、(4) `dxpa = (xp·dxp)/xpa/pr²` (正しくは /xpa/pr⁴) で δ≠0 の軌道に 2δ の相対誤差。
- 影響: 放射の減衰行列 D・拡散行列 B (Emittance[]・EMIT の減衰率・エミッタンス・チューンシフト) が区間が粗いとき 1e-3 程度ずれる。RADCOD の 1 周の解析 T + D と写像の数値微分 (4 次の中心差分) の差: BEND 1 台 5.1e-7、QF 1 台 1.1e-8、1 セル 1.9e-6、24 セルのリング 4.3e-6 (3 GeV の FODO)。WSPAC の Emittance[] のチューンシフトで 2e-3 (相対)。
- pysad での扱い: v2 で修正 (`perfkern.tradke_db` の `exactd`)。BEND 1 台 1.7e-10、QF 1 台 6.7e-16、1 セル 6.4e-9、24 セル 1.9e-7。k64 モードは K64 のまま。残る 6.4e-9・1.9e-7 は (z, δ) 成分だけで B139 による。

### B140 追跡の tsteer の出口の端の角 AE2 は fb2 ≠ 0 のときだけ入る

- 現象: 追跡の `tsteer` (ANGLE=0 の BEND) の出口の端の角 AE2 は、`if(n .eq. n2 .and. fb2 .ne. 0.d0)` の中でだけ tanp2 を設定し、**fb2 ≠ 0 のときだけ**入る。CALC・Emittance[] の `tsteee` は常に入れる。
- 影響: AE2 だけのステアリングの追跡の一周写像のチューン (gs) は AE なしと同じ 0.1340952 (FB2 = 1e-6 を付けると 0.1338835。CALC は AE2 を入れた値)。AE2 = 0.3・K0 = 0.0015 のステアリングで追跡と CALC のチューンが 1.2e-4、大きなリング A (AE2 = 0.3 の補正磁石) で 1.4e-4 違う。

### B142 K1≠0・K0≠0 の ANGLE=0 BEND の追跡が端の角を無視する

- 現象: K1≠0・K0≠0 の ANGLE=0 BEND の追跡 (`tbend`) が `tmulti` に端の角として psi = 0 を渡す (`0.d0,0.d0,0.d0,0.d0` = bz・phia・psi1・psi2)。CALC・Emittance[] の `tbende` は `tmulte` に AE (apsi) を渡す。
- 影響: この BEND の追跡が AE を無視し、CALC のチューンと 5e-4 以上違う。**gs のこの BEND は追跡がドリフト・CALC が SIGSEGV (B290) なので、AE の K64 の値は実行で確認できない**。

### B143 MULT の端の角の蹴りは、放射の場の中の行路を変えない

- pysad での扱い: v2 で修正 (追跡 `tsteer`・`tmulti` の `zr0` に x tan(e)、Emittance[] の `_tmulte` の `tradke` に tin・tout)。厳密な幾何と 3〜4%。残る 2.7% (AE に比例、極の長さ・間隔に依る) は K64 の誤りではなく、基準側の四極のフリンジ未導入と U0 の定義 (閉軌道のエネルギーの沈み込み) の差 (B222)。ANGLE=0 の BEND の極は D2 で厳密解と減衰率 1.2e-5 以内 (B220・B221)。k64 モードは K64 のまま。B108 の MULT への拡張。

### B144 補正磁石に ROTATE と DX・DY を同時に付けたときの CALC のチューン

- 現象: 補正磁石に ROTATE と DX・DY を同時に付けたとき、gs の CALC のチューンが gs の追跡 (pysad k64 と全桁一致) の一周写像のチューンと合わない (B09 と同じ型: ロール + ずれの tchge の行列)。
- 影響: 12 セルの FODO で ROTATE = 0.1・DX = 1e-4 のステアリング: gs の CALC の νy 0.1258111、追跡 0.13371 (νx は 0.2668346 対 0.2668366 で合う)。pysad の k64 の CALC は gs と 1e-4〜7e-4 違う (K64 を再現していない)。

### B146 SOL 領域内の端の縦磁場の積分 ψ が DISFRIN に関係なく入る

- 影響: フリンジなしの模型 (DISFRIN=1) の領域内の MULT・QUAD のスピンが Thomas-BMT の積分と 1e-4 ずれる (MULT は bz に依らず 2e-5〜1.6e-4)。
- 確度の根拠: 確定 (Thomas-BMT の積分。K64 の領域内の MULT は未対応なので、v2 の式 (E) が受け継いだ形。意図は未確認)。

### B148 PSPAC の C コードの不整合 (6 点)

- 現象: PSPAC の C コード (spch.c・tspch_.c) の不整合: (1) 電位・λ のメモリを PSPACNTURN 周で解放するのにその後の呼び出しが解放済みのメモリを読む (値は凍結した電位と同じだが未定義の動作)、(2) メッシュの端のセルの `makebcu` が配列の外を読む、(3) 縦のスプライン係数 `rhoz_sp[nz]` が未初期化、(4) 1 セッションの 2 回目の `TrackParticles` で PSPAC が働かない (SPC8、既出)、(5) `PSPACNZ = 1` で SIGSEGV (B93、既出)、(6) NPARA > 1 の `TrackParticles` は粒子を子プロセスに分け、PSPAC は各プロセスが自分の粒子だけで電位を作る (粒子数が 1/NPARA で、キックの係数 Kfac も子ごとの np で変わる。NPARA = 1 に替えると rms x 1.23379 → 1.23401 mm)。
- pysad での扱い: k64 は TrackParticles ごとに新しく始め、PSPACNZ < 3 をエラーにする (gs の SIGSEGV を再現しない)。端のセルの配列の外は 0 とする。NPARA = 1 でだけ gs と比べた。

### B149 追跡の WSPAC は Emittance[] のあとでは働かない。ビーム行列に MINCOUP の下限が入らない

- 現象: gs の `TrackParticles` は WSPAC ON でも `Emittance[]` のあとでは入力をそのまま返す (`CODPLOT; WSPAC; EMIT;` が要る。`beamsize` が EMIT の plot でだけ作られるため)。追跡の WSPAC のビーム行列には MINCOUP の下限が入らず、垂直のエミッタンスが 0 の平らなリングは NaN (ビームの高さ 0 のまま追跡する)。
- 影響: 追跡の WSPAC を使う台本が `CODPLOT; WSPAC; EMIT;` を要する。結合のある 0.5 GeV のリング (2e10 個) の試験粒子のチューンシフトは gs (−2.938e-5、−1.210e-3) で、MINCOUP の下限つきの空間電荷つきの行列 (−2.776e-5、−3.807e-4) と合わず、ゼロ電流の行列 (−2.982e-5、−1.201e-3) と 1〜2% で合う。
- 確度の根拠: 確定 (gs で再現: `flag_WSPAC_tracking_beam.gs.txt`)。
- pysad での扱い: 既定は K64 に合わせてゼロ電流の行列 (v2)。v2 のオプション `WSPACSC = 1;` が空間電荷つきの行列 (MINCOUP の下限つき) を使う (K64 にはない)。k64 は追跡に WSPAC を入れない。

### B151 MEASURE・TRCOD の追跡が先頭の要素より後ろを通ると全粒子を落とす

- 現象: `MEASURE`・`TRCOD` の追跡 (`tracker` の `tturn`) が、先頭の要素より後ろを通ると全粒子を落とす: 出力が出るのは位置が先頭の要素 (入口の MARK) のときだけ。それ以外の MEASURE は無出力 (`FFS["MEASURE"]` は np = 1)、TRCOD は SIGSEGV (B42 の更新: 先頭の MARK の位置は動く)。
- 確度の根拠: 確定 (gs の 10-19 ビルドで、小さな FODO・大きなリング A・PF・ASTRID2、エネルギー・エミッタンス・フラグを変えて再現。落ちる原因は未特定)。
- K64 を直した gs との照合 (§7): B42 の項。

### B153 入れ替わりをまたぐ 90 度回転の位相の跳びが丸め誤差の符号で決まる

- 現象: 入れ替わり (DETR ≥ 1) をまたぐ純粋な 90 度回転 (COORD CHI3 = ±π/2) の要素の位相の跳び ±π が、`atan2(y, x)` の x < 0 で y が丸め誤差 (0 か ±1e-31) になるため丸め誤差の符号で決まり、一周の NX・NY の整数部が不定 (`qtwiss.f` の `dpsix=atan2(u32,aa)` など)。
- 影響: pysad の k64 は 3 つのリング (ASTRID2・PF の INS・大きなリング A) で整数部が gs と +1・+1・−1 ずれる (小数部は 8 桁で一致)。gs は 3 つとも 2 つの跳びが打ち消し、本体の物理的なチューンを返す。

### B155 CorrectOrbit の Bump が CorrectOrbitBump に bumpset を渡さない

- 現象: `CorrectOrbit[…, Bump->b]` は `CorrectOrbitBump[kind,mon,str,opt,op]` と 5 引数で呼ぶが、定義は `CorrectOrbitBump[orbitkind_,bumpset_,bpm_,str_,opt_,options___]` (bumpset が抜けている)。

### B158 複素引数の特殊関数の gs の誤り・不正確

- 現象: 複素引数の特殊関数の gs の誤り・不正確 (732 式の走査で、pysad が独立な基準と合い gs が違う 91 式): `LogGamma` (Re z < 0 で虚部の分枝が 4π 違う)、`Erf`・`Erfc` (Re z < 0: `Erfc[−1.2+.7I]` gs −.0664+.1202I、真値 2.0664−.1202I)、`ExpIntegralEi` (複素引数 12 点すべて: `Ei[.3+.4I]` gs −.629+2.409I、級数 .1595+1.389I。D.n の式で、実引数の B44 と同じ系統)、`ArcCosh` (6 点で符号が逆)、`FresnelS`・`FresnelC` (|z| ≥ 12 で 1e38 や符号違い)、`BesselY` (複素引数は NaN)、`BesselK`・`AiryAi/Bi`・`ExpIntegralE`・`Factorial` (精度 1e-9〜1e-1)。
- pysad での扱い: v2 は真値。**k64 も真値** (gs の誤りを再現しない: 規則が単純な LogGamma の分枝・ArcCosh の符号・Erf/Erfc・ExpIntegralEi は再現できる可能性がある。要判断)。

### B159 MARK の DETR キーワードが INS の入口で期待どおりに効かない

- 現象: MARK の `DETR` キーワードが INS の入口で期待どおりに効かない: gs は `DETR=1` を書いても入口の DETR を R から計算し直した値 (R1 の値が出る) にし、伝搬も DETR を書かないときと途中まで同じ (QS の後で違う)。`DX` を書くと B40 の取り違えで 1e200 になる。

### B160 K1≠0 の BEND の K1 の暗黙の定義 (誤りではない)

- 内容: 誤りではなく K1 の暗黙の定義。K1≠0 の BEND の本体は、中央面の磁場 B_y = B0 + (K1/h) ln(r/ρ0)、B_r = K1 y ρ0/r (= (1 + hx)∂b/∂x が一様、B''(ρ0) = −h B'(ρ0)、x y² の項なし) の中の運動を厳密に実装している。elegant (CSBEND K2 = 0) など B' が x に一様な定義とは K1 が同じ記号でも別の磁石で、本体に K2 = −h K1 の6 極成分を足したのと同じ。SADHelp の BEND の K1 は B'L/Bρ とだけ書き B'' を指定しない。
- 場所: BEND の本体の写像 (`tbend.f` tbendiinit・tbendicorr・tbendibody、`tbendi.f`、CALC の `tbende.f` tbendecorr)。
- 影響: オフモメンタムのチューン (ξ・∂²ν/∂δ²)、LMA・DA・クロマティック ADTS を B' 一様の定義と比べるとき。δ = 0 の光学・エミッタンスには効かない。n = 0.4 の扇形磁石 16 台 (3 GeV) の dν/dδ は gs・pysad・独立な積分 'log' が (−0.17213、+0.21082)、B' 一様 (独立な積分・解析式・elegant) は (−0.60246、+0.73786)。ASTRID2 の自然な ξy は SAD −11.8、elegant −8.2。
- 重要度: 低 (仕様・癖。SAD → 他コードの変換は K2 = −h K1 を足す。docs/29 A59)。
- 確度の根拠: 実装の同定は確定 (ソース、導出、独立なローレンツ力の積分と 16 台の非線形の写像が 1e-10、MULT (ANGLE≠0) の別経路が 1e-12 で同じ)。「定義であって誤りではない」は中〜高 (BEND の K1 の B'' は文書にない)。
- pysad での扱い: 直さない (k64・v2 とも既定は K64 と同じ 'log')。**v2 のオプション: `compat.set_bend_k1_def('lin')` (環境変数 `PYSAD_BEND_K1_DEF=lin`) で B' 一様の定義 ('log' + 6 極 K2 = +hK1) にできる (k64 では無視)。n = 0.4 の 16 台の dν/dδ が (−0.60246、+0.73786) になり、独立な積分・解析式・elegant (K2 = 0) と一致。ASTRID2 の自然な ξ も elegant (K2 = 0、EDGE_ORDER = 2) と 4 桁で一致。`history/v23_U2.md`** CALC の tbendecorr の dk の不整合は B161。

### B161 CALC・Emittance[] の BEND (K1≠0) の解析行列 tbendecorr の dk の不整合

- 現象: CALC・Emittance[] の BEND (K1≠0) の解析行列 `tbendecorr` の dk = −K1 xr (1 − xr (1 − 2 xr)) (xr = x/ρ0) が、同じ関数の kick の導関数 −K1 xr (1 − xr/2 + xr²/3) と xr の 2 次の項が違う (xr = 0.001 で −0.05%、0.1 で −3.5%、0.3 でたまたま一致)。写像 (kick) と行列の不整合。
- 影響: CALC・Emittance[] の転送行列だけ (追跡は kick を使うので影響を受けない)。スライス 1 cm・K1 = −0.06 /m²・xr = 1e-3 で t[1,0] に 3e-10、リングのチューンで 1e-8 程度以下と見積もった (全体の量は見ていない)。
- 確度の根拠: 確定 (U2: CALC の行列が kick の数値微分と合わないことを `bendecorr` で確認、K1 の強い扇形磁石のリングで CALC のチューンが独立な積分と合わない: δ = 1% で 3e-5、2% で 1e-4、4% で 5e-4。K64 の作者の意図は不明。実際のリングへの影響は小さい: ASTRID2・大きなリング A で ξ に 4e-6、∂²ν/∂δ² に 0.01、ν(δ = 2%) に 5e-7、Emittance[] の EMITX・SIGE に 1e-9 (相対) 以内)。
- pysad での扱い: **v2 で直した (`compat.bend_dk_fix()`、`perfkern_bend.py` `bendecorr` の dk を kick の導関数 −K1 xr (1 − xr/2 + xr²/3) に)。k64 は K64 のまま。** `history/v23_U1.md` §8、`history/v23_U2.md`。

### B162 K64 の Touschek の損失率の式 touckf の適用範囲の限界

- 現象: K64 の Touschek の損失率 (`TouschekTable`・`TouschekLifetime[INF, INF, nz]`) の式の適用範囲の限界 (誤りというより近似)。
- 内容: `tintrb.f` の `touckf` (emit.n の `TouschekF`) は、平坦ビームの Bruck・Piwinski の関数 D(ε) の当てはめ (C(x)/x の有理式 × e^{−x} × log。厳密な関数との差は x = 1e-6〜10 で ±1%) に、運動量の広がりを ptrans² = (位置を固定した運動量の共分散 P の 3 固有値の和) として入れたもの。x-y 面の運動量の広がりが等方でない (結合が小さくない、丸いビーム) と、2 次元ガウス分布の厳密な積分 (Bessel I0) と合わない。
- 差の大きさ: ASTRID2 (0.58 GeV、IBS 込み PBUNCH 1e9、一様な受容 0.4〜1.6%)・KEK-LS (3 GeV、0.4〜2%) で、独立な式 (T2) に対する K64 の寿命の差は、結合 1% で +6%〜+0.1%、10% で +1〜+14%、100% (丸いビーム) で −14%〜+21% (受容が小さいほど平坦な式に近く、大きいほど過大)。
- 場所: `tintrb.f` touckf・`ptrans` (tintrb の `ptrans = sqrt(Σ eig)`)、emit.n `TouschekF`。
- 影響: 結合が 1% 以上のリングの Touschek 寿命・局所の受容の寿命の係数 (最大 ±20%)。TouschekTable の横の振幅の受容 (nx・ny が有限) も同じ式に依存。
- 確度の根拠: 確定 (独立な式・3 次元の一般の積分・実験室系の対のモンテカルロ (厳密な相対論) が互いに 0.3% 以内で一致し、K64 だけ違う。elegant (標本化を細かくしたとき) も独立な式と −1.6%〜+0.3%。T2、`history/v23_T2.md`)。
- pysad での扱い: k64 は K64 の式のまま。**v2 は `TouschekLifetime[INF, INF, nz]`・`TouschekLifetimeLMA[]` の既定を Piwinski 型の式 (`touschek.touschek_piwinski`) にし、`Formula->"K64"` で表に戻せる**。`TouschekTable` (EMIT の報告・横の振幅の受容) は K64 のまま。

### B163 K64 の tcod が収束しないまま Emittance[] の計算を続ける

- 現象: **K64 の `tcod` (RFSW ON・RADCOD ON の 6D 閉軌道) は、最初の Newton 法で運動量の誤差が大きい (`abs((dz−dtrf0·v0)·dvcacc/pgev) + abs(ddp) > dpthre`) と横方向の修正 `dcod(1:4)` を 0 にし、r が下がらないとその `dcod` を使い回して `fact` を半分にし続け、`fact < fmin` で `fndcod = .false.` のまま終わる。`temit` は `???-Emittance[]-closed orbit not found.` を出して、収束していない cod から Emittance[] の計算を続ける** (Stable = 0)。強い 6 極のあるリングで起きる (DDBA_15、ノーマルセルのリング: 6 極の強さを 0.5 倍にすると収束する)。結果は閉軌道が固定点でない状態で出るので、εx・σE・αc・U0 が数 1e-3 ずれる。
- 場所: tcod.f (`dcod(1:4)=0` と `r >= r0` の分岐の組み合わせ)、temit.f:148-152。
- 影響: DDBA_15 (5 GeV、731 m、6 極 600 台) の εx が gs 9.6006e-10、収束した閉軌道の値 9.632e-10 (+0.33%)。設計者のメモの値 9.6310e-10 は収束した値と一致。
- 確度の根拠: 確定 (gs の出力に "closed orbit not found"、pysad の `tcod` のトレースで同じ停止を再現、k64 の再現で gs と全桁一致)。
- pysad での扱い: k64 は gs と同じに収束しない軌道から続行し、メッセージを出す (`Stable` = 0)。v2 は放射込みの一周写像の 6D 固定点を Newton 法で解き、メッセージは出ない。試験 `test_k64_tcod_notfound.py`。

### B164 BEND の T[z, δ] (B139) は近似でなく微分の式の誤り

- 現象: **BEND の T[z, δ] (B139) の誤り**: `tbendebody0` の解析行列が使う ω = φ0 + da (da = 運動量の xz 射影の角の差 θ_i − θ_f) の運動量 p による微分 dodp が、厳密な ∂θ_i/∂p − ∂θ_f/∂p と px²・py² に比例する量だけ違う (T[y, δ] ∼ L py (px² + py²)、T[z, δ] ∼ L (px² + py²))。B139 の「近似」ではなく微分の式の誤り。
- 場所: tbende.f tbendebody0 (trans(3,6)・trans(5,6))、lattice `_tbendebody0_mat`・elkern `_tbendebody0`。
- 確度の根拠: 確定 (写像 `_tbendebody0_cod` の 4 次の中心差分と、v2 の行列が 1e-11 で一致。K64 の式は 1.2e-4〜1.1e-3)。
- pysad での扱い: **v2 で修正** (dω/dp を θ = atan2(px, pz) の p による微分で書く)。24 セルの 3 GeV の FODO で、写像の数値微分との差 1 セル 6.4e-9 → 4.5e-11。k64 は K64 のまま。試験 `test_v24_D_radbeta.py`。

### B165 磁石の本体の運動量の向きの磁場 (1+a)B∥ ds が入らない (BEND)

- 現象: 磁石の本体の運動量の向きの磁場 (1+a)B∥ ds が入らない (B136・B137 の原因の特定)。
- 原因: K64 の追跡 (tradk の sprot)・Emittance[] (tradke) は、運動量の向きの変化 (B⊥) と端の縦磁場 ψ (BEND・QUAD の入口 +ψ、出口 −ψ。ψ = y/ρ + k x y) だけでスピンを歳差させ、本体の中の B∥ = B·p̂ の積分を入れない。静磁場の ∫B∥ ds = ∫B·dr = ψ_出口 − ψ_入口 (スカラーポテンシャルの差) なので、本体 + 両端の B∥ の合計は 1 次で 0 になるはずが、K64 は端の ψ だけが残る (v2 で B58 により出口の ψ も入れたので、k64 の「出口の ψ の欠落」が偶然 B∥ の欠落を隠していた入口 y = 0 の場合を除き、k64・v2 とも合わない)。B136 の「厳密な値 (一様磁場が出口の面で急に切れる非 Maxwell 場) との差 (2+a)θ py」のうち θ py の部分は、この端の ψ (非 Maxwell の基準には無い)。
- 影響: py = 5e-3 の 15° 扇形 BEND (0.5 GeV) で R[0,1] が追跡 −4.08e-3・Emittance[] −4.07e-3、Maxwell 場つきの硬い端の Thomas-BMT の積分 −2.77e-3。dR/dpy の 3 要素 (R01・R10・R12・R21) の誤差 0.26 (R01・R10 の 47%)。
- 確度の根拠: 確定 (独立な基準: スカラーポテンシャル Φ = −b y G から作った Maxwell 場の中の Thomas-BMT の数値積分 `tests/_spin_maxwell_indep.py`。フリンジ幅 w = 4e-3〜5e-4 m で 1e-6 以内に収束。軌道 (y・py) は追跡と 1e-9 で一致)。
- pysad での扱い: **v2 で修正 (BEND の K1=0・K1≠0 の本体)**: 各放射・スピンの刻みに (ψ_終 − ψ_始)/(1+δ) を運動量の向きの磁場として足す (追跡 `p.bpadd`・Emittance[] `st.bpot`)。単一 BEND で dR/dpy の誤差: 追跡 R01 −8e-4 (K64 −0.26)、R12・R21 1e-2、Emittance[] (EMITDIV = 256) は全要素 4e-4。残る追跡の差は、端の ψ を刻みの中点の運動量の向きで分解する K64 の近似。k64 は K64 のまま。**QUAD・MULT・SOL 内の四極の本体の B∥ は対応済み (B230・B231・B234)。SEXT・ステアリングは端の ψ も本体も入れないので和が 0 で元から正しい。追跡の R12・R21 の 1e-2 の差は、端の ψ の分解でなく K64 の刻みの分け方の 1 次誤差で、刻みの偏向角を 5e-3 rad 以下にして 6e-4 (B235)**。
- 切り替え: `compat.set_spin_bpar(False)`・`PYSAD_SPIN_BPAR=0`。
- 試験: `test_v24_D_spin_bpar.py`。

### B167 放射の β の因子 (K64 の放射は β = 1 の式)

- 現象: **放射の β の因子 (B112 の β の部分)**: K64 の放射は β = 1 の式で、(1) 平均のエネルギー損失が古典式 (2/3) r mc² β³γ⁴ θ²/L の 1/β³ 倍、(2) 運動量の損失を Δp = ΔE/c (エネルギー保存 dE = v dp から Δp = ΔE/(βc))、(3) 量子励起の 2 次モーメント N<u²> が厳密なスペクトルと違う (陽子 γ = 1.5・2.5・4 で r2 = 0.238・0.646・0.850)。RADINT の COEFF・CO4 は電子の古典半径・質量固定。
- 確度の根拠: 確定 (U0: 古典式と 1e-6。スペクトル: 円軌道の遅延放射場の時間領域の数値積分から求めた第 n 高調波の放射パワーが Schott の閉じた式と 1e-14 で一致 (`tests/_rad_beta_indep.py`)、Σ n S_n = (2/3) β³γ⁴ (Larmor)。εx の β の因子 r2/β⁴ は Emittance[] と RADINT が 3e-3 で一致するが、独立な (x, px, δ) 写像との比較は未完: 陽子の減衰が 1e-17/周で数値的に条件が悪く、tcod が収束しない)。
- pysad での扱い: **v2 で修正** (`radbeta.py`: 光子数に a = β³/y、光子エネルギーに b = y/β (y = r2/β³、表と 1/γ² の漸近)。δ の損失 → β²、N<u²> → r2/β²、εx・σδ² → r2/β⁴。エネルギー損失 U0 = β·Δp c を `EnergyLossU0` に出す。RADINT は v2 で粒子の古典半径・質量・β の因子を使う)。γ ≥ 300 (電子の全部。補正は 3e-5 以下) には入れない (`emit6d.RAD_BETA_GAMMA_MAX`)。
- 適用範囲: 長い一様磁場 (n ≫ 1/θ)。硬い端の磁石の端の放射 (2 次モーメントが対数発散) は含まない。**RF の電圧の β の因子 (Δp = eV/(βc)) は直していない** (陽子の RF つきの平衡は未確認)。k64 は K64 のまま。
- 切り替え・試験: `compat.set_radiation_beta(False)`・`PYSAD_RAD_BETA=0`。試験 `test_v24_D_radbeta.py`。

### B180 ArcCosh[x] (−1 ≤ x < 1) の虚部の符号が逆

- pysad での扱い: v2 は +i arccos(x)。k64 は gs の値。
- gs 照合: (gs 10-19 ビルド、2026-11-22): gs が誤り (`ArcCosh[.5]` = −1.047 I、`ArcCosh[-.3]` = −1.875 I)。k64 は gs と同じ。

### B181 ArcTanh[x] (|x| > 1) が NaN

- pysad での扱い: v2 は複素数。k64 は NaN。
- gs 照合: gs が誤り (`ArcTanh[2.]`・`ArcTanh[-3.]` が NaN)。k64 は NaN。

### B182 ArcSin[x]・ArcCos[x] (x > 1) の虚部の符号が逆

- pysad での扱い: v2 は切断線の下側 (Mathematica)。k64 は gs の値。
- gs 照合: gs が誤り (`ArcSin[2.]` の虚部が +、`ArcCos[2.]` が −1.317 I)。k64 は gs と同じ。

### B183 数値の基本関数の端 (pysad 自身の誤り。gs は正しい)

- 現象: 数値の基本関数の端 (**pysad 自身の誤りで gs は正しい**): `(-2.)^1501.` が +INF (gs −INF)、`Floor[Infinity]`・`Round[−Infinity]`・`Mod[Infinity,2]` が OverflowError (gs INF・−INF・NaN)、`Round[1.5+2.5I]`・`Floor[1.5+2.5I]` が未評価 (gs 成分ごと 2+3I・1+2I)、`Sign[3+4I]` が TypeError (gs 0.6+0.8I)、`Exp[1000.+I]` が OverflowError (gs INF+INF I)。
- v2 だけの現象: `Sqrt[-4+0 I]` が実部に 1e-16 の雑音 (複素の冪 `x**0.5`)。
- pysad での扱い: **k64・v2 とも gs に合わせた** (pysad の誤り)。`Sqrt` の雑音は v2 のみ `cmath.sqrt`。gs との照合で gs が正しいことを確かめた。

### B184 Round の半整数の丸め方 (定義の違い) と、Mod の桁落ち

- 現象: `Round` は K64 が半整数を 0 から遠い方へ丸める (`Round[2.5]` = 3、`Round[0.5]` = 1、`Round[-2.5]` = −3)。Mathematica は偶数へ (2、0、−2)。誤りというより定義の違い。`Mod[x,y]` は `x − y Floor[x/y]` で、x/y が大きいと桁を失う (`Mod[1.e17+1.,3.]`)。
- pysad での扱い: v2 は Round が偶数へ・Mod が正確な剰余。k64 は gs の値。
- 利用者向け注意: v2 の Round[x+.5] 型の台本は半整数で結果が変わる。
- gs 照合: gs は半整数を 0 から遠い方へ (`Round[2.5]` = 3、`Round[1.5+2.5I]` = 2+3I)。Mod の桁落ちは gs も同じ式。

### B185 x < 0 の Bessel 関数 (J・I・K は pysad 自身の誤り、Y は gs の誤り)

- 現象: `BesselJ`・`BesselI`・`BesselY`・`BesselK` の x < 0 (非整数の次数) が NaN (真値は複素数。主値は x = |x| e^{iπ}: J, I は e^{iπν} 倍、Y は e^{−iπν} Y + 2i cos(πν) J、K は e^{−iπν} K − iπ I)。gs との照合で、J・I・K は pysad 自身の誤り (gs は正しい)、`BesselY[0,-1.5]` の NaN は gs の誤りと分かった。
- gs 照合: gs は J・I・K は x<0 でも正しい複素数 (`BesselJ[.5,-1.]` = .6714 I、`BesselK[0,-2.]` = .1139−7.1615 I、1e-14 で一致)。gs が誤り: `BesselY[0,-1.5]` が NaN (k64 は gs と同じ NaN、v2 は真値)。
- pysad での扱い: v2 は複素数 (真値)。k64 は J・I・K を gs に合わせて直した。`BesselY[0,-1.5]` は k64 が gs と同じ NaN。

### B186 CoshIntegral[x] (x < 0)・複素引数の SinhIntegral・CoshIntegral (pysad 自身の誤り)

- 現象 (pysad 自身の誤り。gs は正しい): `CoshIntegral[x]` (x < 0) は実部だけ (真値 Chi(|x|) + iπ)。`SinhIntegral`・`CoshIntegral` に複素数を渡すと虚部を捨てた実数 (pysad)。
- gs 照合: gs は正しい (`CoshIntegral[-2.5]` = 3.5244+πi、複素の Shi・Chi も 1e-15 で一致)。
- pysad での扱い: v2 は複素数に対応 (Shi(z) = −i Si(iz)、Chi(z) = Ci(iz) − iπ/2、Re z < 0 かつ Im z > 0 は + 3πi/2)。k64 も直した。

### B187 LogIntegral[z] (z < 0・複素) (pysad 自身の誤り)

- 現象 (pysad 自身の誤り。gs は正しい): `LogIntegral[z]` (z < 0 の実数) が NaN、複素数はエラー (pysad)。真値 li(z) = Ei(Log z)。
- gs 照合: gs は正しい (`LogIntegral[-2.]`・複素)。
- pysad での扱い: v2 は Ei(Log z) (複素)。k64 も直した。

### B188 ExpIntegralE[n, z] (z < 0) が NaN (pysad 自身の誤り)

- 現象 (pysad 自身の誤り。gs は正しい): `ExpIntegralE[n, z]` (z < 0) が NaN (真値は複素数: `ExpIntegralE[1,-2.5]` = −7.0738 − π i)。
- gs 照合: gs は正しい (`ExpIntegralE[1,-2.5]`・`ExpIntegralE[1.5,-1.]`)。
- pysad での扱い: v2 は複素数 (整数 n は E_n(z)、非整数 n は z^{n−1} Γ(1−n, z))。k64 も直した。

### B189 Hypergeometric2F1 の実数 z > 1 が INF (pysad 自身の誤り)

- 現象 (pysad 自身の誤り。gs は正しい): `Hypergeometric2F1[a,b,c,z]` の実数 z > 1 が INF (真値は複素数。切断線の下側: `Hypergeometric2F1[.5,.5,1.5,2.]` = ArcSin[√2]/√2 = 1.1107 − 0.6232 I)。
- gs 照合: gs は正しい (z > 1 の 2F1 を下側の複素数で返す、1e-15 で一致)。
- pysad での扱い: v2 は切断線の下側の複素数。k64 も直した。

### B190 Hypergeometric1F1 の複素の z で scipy が不正確 (pysad 自身の誤り)

- 現象 (pysad 自身の誤り。gs は正しい): `Hypergeometric1F1` の複素の z で |z| ≳ 12 から scipy が不正確 (|z| = 25〜30 で相対 1e-4〜1: `Hypergeometric1F1[.5,1.5,.1-30I]` = −.13+.117 I、真値 .096−.112 I)。これを使う `Gamma[a,z]`・`GammaRegularized[a,z]` (複素の z、1 − P の桁落ちも)、`WhittakerM` の複素の z も同じ誤差。
- gs 照合: gs は正しい (`Hypergeometric1F1[.5,1.5,25+3I]` が 1e-16、`.1−30I` は 1e-5、`Gamma[.5,25+3I]`・`Gamma[.5,12−20I]` は全桁、`WhittakerM` は 2e-9)。
- pysad での扱い: v2 は十進の多倍長のべき級数 (桁数 30 + 0.45|z|)・Q(a,z) の連分数 (Re z > 0 かつ |z| ≥ 10)。不完全ガンマ・WhittakerM (`specfn_cx2`) は k64 も真値 (gs の誤りを再現しない方針のまま)。k64 も直した。

### B191 HypergeometricU[a,b,z] (実数) の scipy の値の誤差

- pysad での扱い: v2 は a > 0 を積分表示 (`specfn_cx.hyperu_c`、1e-13)。k64 は K64 のまま。
- gs 照合: gs は z = 10 で正しい (`HypergeometricU[.5,.5,10.]` が全桁)、z = 30 は gs が誤り (`HypergeometricU[2.,2.5,30.]` = .001111、真値 .0010766)。pysad の scipy の 7e-11 は小さい差。v2 のみ。

### B192 HermiteH の複素の z、LegendreP の非整数 ν・正の整数 m

- pysad での扱い: v2 は漸化式・(ν)_m の積を使う公式。k64 は K64 のまま。
- gs 照合: gs が誤り (`HermiteH[3,1+I]` が NaN、`LegendreP[2.5,1,.3]`・`LegendreP[3.5,2,.3]` が 0)。k64 は NaN のまま。

### B193 ProductLog[z] (z < −1/e) が NaN (pysad 自身の誤り)

- 現象 (pysad 自身の誤り。gs は正しい): `ProductLog[z]` (z < −1/e) が NaN (真値は複素数の主枝)。分岐点 z = −1/e の近く (|ez+1| < 1e-6) は scipy が NaN を返す (`ProductLog[-1/E]` = −1)。
- gs 照合: gs は正しい (`ProductLog[-.5]`・`ProductLog[-1.]` が複素の主枝、`ProductLog[-1/E]` = −1)。
- pysad での扱い: v2 は複素数。分岐点の近くは p = √(2(ez+1)) のべき級数 (ez+1 は十進の多倍長で計算)。k64 も直した。

### B194 Gamma[a,z]・GammaRegularized[a,z] の a ≤ 0 が NaN (pysad 自身の誤り)

- 現象 (pysad 自身の誤り。gs は正しい): `Gamma[a,z]` の a ≤ 0、`GammaRegularized[a,z]` の a ≤ 0・実数 z < 0 が NaN (scipy の `gammaincc` が a < 0 を受けない。`Gamma[0,1.]` = E1(1) = .2194)。
- gs 照合: gs は正しい (`Gamma[0,1.]`・`Gamma[-.5,2.]`・`GammaRegularized[-.5,1.5]`・`GammaRegularized[3,-2.]`)。
- pysad での扱い: v2 は漸化式 (a = 0 は E1)。`GammaRegularized[−n,z]` = 0。k64 も直した。

### B195 LerchPhi[z,s,a] の z < −1 が NaN (pysad 自身の誤り)

- 現象 (pysad 自身の誤り。gs は正しい): `LerchPhi[z,s,a]` の z < −1 が NaN、0.9 ≤ |z| < 1 は 20000 項の級数で精度が落ちる。
- gs 照合: gs は正しい (`LerchPhi[-3,2,1]`・`LerchPhi[.95,2,1]` が 1e-16)。
- pysad での扱い: v2 は積分表示 (z < 1、s > 0、a > 0)。k64 も直した。

### B196 PolyLog・HarmonicNumber・Binomial の小さい引数・負の整数次

- 現象: `PolyLog[2,z]` が小さい z で spence(1−z) の桁落ちで相対 8e-8 (z = 1e-10)、`PolyLog[−n,z]` の 0.8 < |z| < 1 は相対 2e-11・|z| > 1 は NaN (`PolyLog[-2.,2.]` = −6)、`HarmonicNumber[x]` が小さい x で ψ(x+1)+γ の桁落ち (x = 1e-10 で相対 7e-8)、`Binomial[n, k]` の負の整数 k が NaN (真値 0)。
- gs 照合: `PolyLog[-3,-.9]`・`PolyLog[-2,2.]` と `Binomial[-5,-2]` = 0 は gs が正しい = pysad の誤り (k64 も直した)。gs が誤り: `PolyLog[2,1e-10]` が相対 2e-4、`HarmonicNumber[1e-10]` が相対 4e-6、`Binomial[3.5,-1.]` = .2222 (真値 0)。この 3 つは v2 のみ。
- pysad での扱い: v2 は級数・有理式 Li_{−n}(z) = N_n(z)/(1−z)^{n+1}・ζ(k) の級数・0。k64 は、gs が正しい分 (上の「gs 照合」) だけ直した。

### B197 Insert・StringInsert の負の位置が 1 つずれる

- 現象: `Insert[list, x, -1]` と `StringInsert[s, x, -1]` の負の位置が 1 つずれる (gs: `Insert[{1,2,3},x,-1]` = {1,2,x,3}、`StringInsert["abc","X",-1]` = "abXc"。Mathematica は末尾: {1,2,3,x}・"abcX")。pysad の `StringInsert` の負の位置は gs とも違っていた ("aXbc")。
- pysad での扱い: v2 は末尾から数える (len + n + 2)。k64 は gs (len + n + 1。pysad の StringInsert の gs との不一致も直した)。
- gs 照合: gs の `Insert[{1,2,3},x,-1]` = {1,2,x,3}、`StringInsert["abc","X",-1]` = "abXc" (Mathematica と違う)。

### B198 Table などの反復子の値のリスト、Take・Drop の All を gs が受けない

- pysad での扱い: v2 は受ける (i を各値に束縛、Take は全部・Drop は空)。k64 は gs と同じエラー。
- gs 照合: gs は `Table[i,{i,{a,b,c}}]`・`Take[l,All]` を General::wrongtype で拒否。

### B199 リスト・条件式の関数: pysad 自身の誤り 5 点と gs 側の誤り

- 現象 (pysad 自身の誤り。gs は正しい): (1) `Inner[f,{1,2},{3,4},g]` が `f[{1,2},{3,4}]` (gs は `g[f[1,3],f[2,4]]`)、(2) `MapIndexed[f,x,2]` が第 3 引数 (レベル) を無視、(3) `If[x,1,2]`・`x==y`・`x<y` で決まらない条件を Null・0 にした (gs・Mathematica は式のまま。`And[1,x]` = x、`x&&True` = x、`x==x` は v2 で True)、(4) 虚部が 0 の複素数を実数にしなかった (gs: `(1+I)(1-I)` = 2、`I^2` = −1)、(5) `StringTake[s,0]` が {} (空文字列でない)・範囲外が全体を返した。
- 現象 (gs 側の誤り): `Inner[Times,{{1,2},{3,4}},{5,6},Plus]` が {23,34} (Mathematica は {17,39}。gs は最上位の添字だけ対にする)、`{x,1}/.x:_Symbol->k` が `k[k,1]`、`Names["Sin*"]` が {"Single"}、`Sum[x^i,{i,0,2}]` が `x+x^0+x^2`。
- pysad での扱い: (1)〜(5) の pysad の誤りは **k64・v2 とも直した** (k64 の `Inner` は gs の行列の扱いを再現し、v2 は Mathematica)。gs 側の誤りは v2 が Mathematica の定義、k64 が gs。
- gs 照合: (1)〜(5) は gs が正しい。gs 側の誤り (`Inner` の行列・`x:_Symbol`・`Names`・`Sum[x^i,..]`) も gs で確認。

### B200 Touschek の損失率の基準がバンチ内の δ の分布を無視している

- 現象: Touschek の損失率の基準 δ_old = 0 (K64 の `TouschekTable`・`touckf`、Piwinski 型、elegant `touschekLifetime` も同じ) は、バンチ内の δ の分布を無視している。
- 原因: 散乱後の 2 粒子の δ は δ_c ± Δ (δ_c = 対の重心の δ ~ N(0, σδ²/2)、Δ は相対運動量の散乱だけで決まる) で、損失の条件 (δ' > 受容) は a ∓ δ_c を基準に判定すべきだが、K64 は元の δ = 0 の粒子を散乱させる kick の判定 (δ_new − 元の自分の δ) のため、a が σδ の 10 倍程度でも損失率が 1〜5% 小さく (寿命が長く) 出る。相対運動量の縦成分 q_s の効果も同じ基準で落ちる。
- 差の大きさ: a/σδ = 9 で ASTRID2 は損失率 +4.2〜4.5% (δ_c + q_s)、14 で +1.9%、23 で +0.7%、KEK-LS は 8 で +4.5%、13 で +1.8%。
- 影響: Touschek 寿命の絶対値 (受容が σδ の 5〜15 倍のとき 1〜5%)。受容が σδ の 3 倍以下では打ち切りの問題で意味がない。
- 確度の根拠: 確定 (実験室系の 2 粒子の対のモンテカルロ (厳密な相対論の運動学) で δ_c の効果が理論と 2% 以内、q_s の効果を含む全体が 3 次元の積分と 0.3% 以内。`v24_A.md` A3・A10、`example/15_lma_touschek/touschek_elegant/touschek_bunch_mc.py`)。
- pysad での扱い: k64 は K64 のまま (δ_c = 0)。**v2 は `TouschekLifetimeLMA[]`・`TouschekLifetime[INF, INF, nz]` (Piwinski 型) の既定を、バンチ内の δ の分布 (BunchDelta) と相対運動量の縦成分 (BunchQs) つきにした** (`->False` で δ_c = 0 の基準に戻せる)。elegant との比較 (T1・T2) は「δ_c = 0 の基準との差」になる (`docs/26` §4.4)。試験 `test_v24_F2_defaults.py`。

### B201 DynamicApertureSurvey の ExpandElementValues の既定 True が成分ごとの値を消す

- 現象: `DynamicApertureSurvey` の `ExpandElementValues` の既定 True は、補正磁石の成分ごとの値 (K0・位置ずれ DX・DY) をファミリーの代表の値に揃えて消す。
- 影響の例: 補正した状態のリング (軌道補正で成分ごとに K0 を変えた状態) の DA を、補正のない状態の値で測ってしまう (help の注意 'Machine errors may be reset' のとおり。既定のまま使うと誤差・補正の研究で DA が実際と違う): DDBA v07_14 の例で補正後の DA は 29〜36σ だが、既定では補正が消えて 0〜38σ の偶然の値になる (gs・pysad とも)。小さな FODO (QF.3 の DX = 5 mm) でも既定 True は DA が 15 → 51 (ずれが消える)。
- 確度の根拠: 確定 (gs で再現: `ExpandElementValues->False` で DA は 34σ・29σ、既定 True で 0〜1σ。`v24_A.md` A5)。
- pysad での扱い: k64 は既定 True のまま (gs と同じ)。**v2 は既定を False にした** (明示すれば両モードともその値。`->True` で従来どおり揃える)。試験 `test_v24_F2_defaults.py`・`test_v24_A5_dapert_options.py`。

### B220 端の面の手前・先の自由な飛行の行程が tan(e)·x の 1 次だけ

- 現象: 端の面の手前・先の自由な飛行の行程が tan(e)·x の 1 次だけ (硬い端の面 = 軸に対して角 e の平面、面の位置 z = X tan e の X は面を横切る点の x で px にも依る)。`tradke` の al1 = al − z + zr0 − tin·x₀ − tout·x、追跡の `zr0 −= tan e·x`。
- 場所: photons.f の tradke・tradk を呼ぶ tbende・tsteee・tmulte・tsteer ほか (pysad では v2 の `tin`・`tout` として入る部分)。
- 影響: 厳密な行程 ℓ₁ = x tan e/(1 − (px/pz) tan e)·p/pz (入口)、ℓ₂ = x tan e/(1 + (px/pz) tan e)·p/pz (出口) との差は px tan e · x tan e (K0 = 0.06 rad・AE = 0.3 の極で 1.8%)。1 つの極の放射のヤコビアンの δ の行 (dδ/dx) が 1% (8e-9) 違い、リングの減衰率は AE = 0.1 で 5e-5 (相対)。

### B221 追跡 tsteer と MULT の端が薄い蹴り (CALC の tsteee は厳密)

- 現象: 追跡 `tsteer` (ANGLE=0 の BEND = ステアリング・極) の端が x tan(e)/ρ の薄い蹴り (面は z = 0 の平面、本体は L の全長) で、CALC・Emittance[] の `tsteee` の端の鎖 (tbedgedrift → Maxwell → tbedgebody) と別の模型。MULT の端 (tmulke の apsi) も同じ薄い蹴り。
- 影響: `tsteee` の写像は硬い端の厳密な写像 (実験室の直線座標で面との交点を解く) と 1e-16 で一致する。追跡 `tsteer`・MULT は K0³ tan²e の次数で外れる (K0 = 0.06・AE = 0.3 で px が 1e-5、K0 = 0.006 で 1.7e-8) うえ、ヤコビアンが K0² tan²e 違う (FODO + ステアリング 2 台、AE = 0.3、K0 = 0.0015・0.003・0.006 で追跡と CALC のチューンが 6e-6・2.5e-5・1e-4。MULT の極 K0 = 0.06 で AE = 0.1・0.3 のチューンが厳密解より 2.9e-4・2.5e-3、減衰が 2.6e-4・3.2e-3)。
- pysad での扱い: v2 で修正: **tsteer** は端を CALC と同じ厳密な鎖にした (F1・FB1・FB2 なしのとき。追跡の写像が厳密解と 1e-13 以内、AE に依るチューンの差 2e-7 以下)。F1・FB1・FB2 つきも CALC と同じ順序 (tblfre → 厳密な鎖 → 断片) で厳密にした。MULT の端は B223。k64 は K64 のまま。

### B222 CALC の分散と K0 の極、AE のある極の Jx (誤りではないと確認)

- 内容: **誤りではないと確認 (B115・B143 の記述の訂正)**: 「K64 の CALC の分散は K0 の極の分散の発生 η' += K0 δ を含まない」「v2 が厳密な硬い端より AE² に比例して Jx が +1.0%・+2.0%・+2.7% 大きい (端の模型 tbedge の AE の 2 次の違い)」。
- 確認したこと: (1) CALC の EX・EPX は、全要素で閉軌道の δ 微分 d(cod)/dδ と 1e-8 以内で一致し、行列の δ 列も追跡のヤコビアンと 1e-9 以内で一致する (ステアリング・L=0 の薄いキック・MULT の K0・ANGLE≠0 + K0)。正準運動量の px の極の蹴りは δ に依らず (Δpx = −K0)、η' の発生 K0 は極の後の px_cod = ∓K0 に比例する後続のドリフトの T[x, δ] = −L px の中に入っている。EPX は正準運動量の分散で、角度の分散 η' = EPX − px_cod とは定義が違うだけ。(2) AE のある極の Jx の +1〜2.7% は、基準側の差だった: (a) 独立な基準のリングに四極のハードエッジの非線形フリンジ (tqfrie、K64 の既定) が無い (AE があると軌道が四極の中心から外れるので AE² に比例して効く: チューン 8e-5・9e-4。DISFRIN=1 で厳密解と 1e-6)、(b) 基準の U0 が RF なしの軌道上の値で、閉軌道のエネルギーの沈み込み (δ = −8.8e-4) の分 0.2% 違う (damping rate そのものを比べると AE = 0、0.1、0.3 で 3e-6・4e-6・1.2e-5 で一致)。
- pysad での扱い: 変更なし (CALC の δ 列に K0 を足すと追跡のヤコビアン・Emittance[] の 6D 行列と不整合になるので足さない。RADINT の極の補正 (B115) は、放射積分の線形の理論が光子放出で角度が変わらない (η' = EPX − px_cod) 前提だから別に要る。docs/history/v24_RAD.md・docs/31 の「CALC に発生が無い」の記述は、EPX が正準運動量の分散だという意味)。

### B223 MULT の端の角 AE1・AE2 が、面を z = 0 の平面にした薄い蹴りだけ

- 現象: MULT (tmulte・tmulti) の端の角 AE1・AE2 (`tmulke` の apsi・`tmulk`) が、面を z = 0 の平面にした薄い蹴り (fe = −tan(e)/L·(Σ K_n z^n/n!) z) だけ。実際の硬い端は面 z = X tan e1・L − X tan e2 で磁場が始まる・終わる。
- 影響: 面までの直進と磁場の領域の長さの粒子ごとの変化が入らず、K0³ tan²e の次数で外れる (K0 = 0.06・AE = 0.3 で px が 1e-5)。MULT 3 極のリング (16 セル、K0 = 0.06・−0.12・0.06) のチューンが厳密解より AE = 0.1・0.3 で 2.9e-4・2.5e-3、減衰が 2.6e-4・3.2e-3 違う。
- pysad での扱い: v2 で修正: 入口 Φ(−z_f)∘Drift(z_f)、出口 Drift(ℓ)∘Φ(−ℓ) (z_f = x tan e/(1 − (px/pz) tan e)、ℓ = 面を横切る点の x tan e は Φ(−ℓ) で戻した軌道の不動点。Φ は本体の場 (K0・K1・K2…) を長さ a だけ通す写像で、tsolque・tsolqu の半スライス + 薄い多極 + 半スライス)。CALC・Emittance[]・追跡 (python の tmulti) の 3 か所 (`lattice._mult_sequence`・`track6._mult_edge_exact`)。K1 = 0 で厳密解と 1e-15、K1 ≠ 0 で 3e-7 (本体の積分の差)、追跡と CALC は 1e-14。MULT 3 極のリングは厳密解とチューン 2.5e-6・減衰 1e-5〜5.5e-5 (AE = 0.1・0.3)。k64 は K64 のまま。

### B224 tradke の D・B の更新がシンプレクティックな行列を前提にしている

- 現象: `tradke` の D・B の更新 (photons.f の `trans`・`transr` から区間の写像 tr2 = T·transr⁻¹ を作り、`tinv6(r) = −J rᵀ J` (シンプレクティックの逆行列の式) を使う) は、区間の始点・終点の行列がシンプレクティックであることを前提にしている。K64 の写像は端の面が薄い蹴りで近似的にシンプレクティックなので問題が出ないが、厳密な硬い端 (B223) の MULT の端の写像は K1 ≠ 0 で運動学的運動量の写像として厳密である代わりにシンプレクティックでない (K1 = 0.05・AE = 0.3 で 5e-4、K1 = −0.01・K0 = 0.005 で 3e-2)。
- 影響: 逆行列の式が効かず、δ の行 (dδ/dy) が数値微分の 2〜3 倍ずれ、K1 < 0 の MULT の AE のある Emittance[] の ΔJx が −0.011 になっていた。MULT の厳密な端には縦方向の収束 (Maxwell) も無かった (K64 の薄い蹴りの縦成分 Δpy = fe·Im(cx) が抜けていた。ANGLE=0 の BEND の端の鎖と y・py が 8e-4 違った)。
- pysad での扱い: v2 で修正: `tradke_db` は v2 で厳密な逆行列 (`np.linalg.inv`) を使い、MULT の端に薄い蹴りの縦成分を足した (BEND の鎖と 2e-5 以内。B292 で θ 依存と ψ に直し、独立な Maxwell 場の基準と 2e-8 以内)。δ の行が数値微分と 1e-17 で一致し、K1 < 0 の MULT の ΔJx は 1e-5 以下。k64 は K64 のまま。

### B225 FRINGE = −1・−2 のステアリング: 追跡は反対側の端も入れる

- 現象: `FRINGE = −1` (入口だけ)・`−2` (出口だけ) のステアリング (ANGLE=0 の BEND): CALC・Emittance[] の `tsteee` は反対側の端の鎖 (面・縦収束) を飛ばす (`if(mfring .ne. -2) tbedge`・`if(mfring .ne. -1) tbedge`) のに、追跡の `tsteer` は両方の端の面の蹴り・縦収束を入れる。
- pysad での扱い: v2 で修正: 追跡は CALC と同じく反対側の端 (面・縦収束・面の行程) を飛ばす (磁石が隣と続く接合部の端では場が続き、縦収束を入れないのが FRINGE の意図で、CALC の側が正しい)。CALC の行程の補正 (tin・tout) も飛ばした端では入れない。追跡と CALC の差は四極の積分器の 6e-7 だけ。k64 は K64 のまま。

### B226 K64 の四極の本体の積分器 (tsolqu・tsolque) の刻みの限界

- 現象: **K64 の四極の本体の積分器 (tsolqu・tsolque) の刻みの限界**: [非線形ドリフトの半分 (tqente)] + [線形の本体 (厳密)] + [半分] の Strang 分割の 2 次の誤り。刻み数 1 + int(|L·K1L|/0.1) (CALC)・/0.2 (追跡) は軌道ずれの大きさに依らず、誤りは (aln²·k)·p² (p = 軌道の傾き) に比例する。
- 影響: 軌道が x = 3 mm・px = 2 mrad ずれた四極 (L = 0.3 m、K1 = −0.6) の 1 台のヤコビアンが厳密な写像と、CALC 1.8e-7・追跡 7e-7 違う (写像は 1e-9)。追跡と CALC のチューンが K0² で増える差 (K0 = 0.006 で 2.3e-6、0.012 で 9e-6) の原因。
- pysad での扱い: **v2 で直した**: 原因は Strang 分割の 2 次の誤り (H = H_lin + H_nl の D(h/2) B(h) D(h/2)。D = 運動学的な非線形ドリフト、B = 厳密な線形の本体) と、刻みの数が軌道のずれに依らないこと。v2 は **4 次の Yoshida の合成** S(w1 h) S(w0 h) S(w1 h) (w1 = 1/(2−2^(1/3))、w0 = 1−2 w1 < 0。D・B は厳密な流れなので 4 次のシンプレクティックな写像) にした。刻みの基準 ε は追跡が 0.2 → 0.1、CALC が 0.1 → 0.05 (B243)。11 か所に重複していた刻みの構造は `pysad/quadbody.py` に集約 (`group()`・`ndiv()`・`make_track()`。追跡 python 版・numba 版・MULT・放射つき・CALC python 版・numba 版 (`_quad_full`・`k_quad`)・解析ヤコビアン・MULT の `tsolque_pieces`・emit6d の放射の刻み)。**k64 は従来とビット単位で同じ** (追跡 python・numba、CALC・Emittance[] の numba・python、MULT、放射あり・なしの 146 量を従来の版と repr 比較して不一致 0)。
- 独立な基準との比較: 独立な基準 (運動方程式と変分方程式の DOP853 積分): 3 mm・2 mrad ずれた四極 (L = 0.3、K1L = −0.6) のヤコビアンの誤り CALC 1.8e-7 → 5e-10、追跡 7.1e-7 → 7.9e-9。1 要素の写像の誤り (10 mm・5 mrad): 3.4e-8 → 1.3e-10 (L = 0.3)、4.9e-9 → 4e-11 以下 (L = 0.5、K1L = 1.5)、2.2e-9 → 1e-11 以下 (L = 1.0、K1L = 1.5。刻み 1 つあたりの評価は 3 倍、刻みの数は 1〜2 倍)。刻み 2 倍で誤りは k64 が 1/4 (2 次)、v2 が 1/16 (4 次)。
- 残り: 追跡と CALC のチューンの差 (ステアリング K0 = ±0.006 の FODO。k64 は +2.3e-6、0.012 で +9.2e-6) は v2 で −6.3e-8 (0.012 で −2.5e-7) に減る (36 分の 1 だが 0 ではなく符号が変わる。CALC と追跡の刻みの基準の残りの違いと、1 刻みあたりの誤りが原因と推定。確認していない)。k·aln² > 1 の強い 1 刻み (L = 1 m・K1L = 1.5 で EPS を大きくして 1 刻みにした場合など) は Yoshida の方が Strang より悪い (6.8e-7 対 4.5e-7) ので、EPS を大きくしてはならない。
- 計算時間: v2 の追跡は四極 1 台の評価が numba で 2〜2.5 倍 (1 台 0.05〜0.1 µs → 0.1〜0.22 µs。刻みあたり本体 3 回・D 4 回で刻みの数は 1〜2 倍)。リング全体の追跡時間は測っていない。
- 試験: `test_v241_quad_integrator.py`。
- 対象外: SOL 内の四極 (bz ≠ 0 の `tsolqu`・`solemit`) と MULT ANGLE ≠ 0・偏向磁石の本体 (tbendebody) は別の積分器で、この変更の対象外。

### B227 追跡の放射の刻みが粗く、Jx が 0.27% 小さい

- 影響: 24 セルの FODO + 3 極 (3 GeV): 追跡の Jx は既定の刻みで 0.9272、EPS = 0.1 で 0.9292、0.01 で 0.9294。Emittance[] は EMITDIV = 1〜80 で 0.9296 に収束 (BEND の極でも MULT (K1 = 0・±0.01) でも同じ差)。

### B230 QUAD・MULT の本体の運動量の向きの磁場 (1+a)B∥ ds が入らない

- 現象: QUAD・MULT の本体の運動量の向きの磁場 (1+a)B∥ ds が入らない (B165 の続き)。
- 原因: K64 の追跡 (tsolqur・tmulti) と Emittance[] (tquade・tmulte) は QUAD・MULT の端の縦磁場 ψ (QUAD の k x y、MULT の Im Σ k_n z^(n+1)/(n+1)!) を入口 +ψ・出口 −ψ で足すが、本体の ∫B·dr = ψ_出 − ψ_入 を入れない。静磁場の全 ∫B∥ds (端 + 本体) は 0 のはずが −Δψ 残る (BEND と同じ)。
- 元から正しいもの: **SEXT・OCT など薄いキック (L ≠ 0) とステアリング (ANGLE = 0 の BEND) は端の ψ も本体も入れないので和が 0 で、元から正しい** (確認: 追跡 2e-8、Emittance[] の SEXT は spin 自体が入らない = K64 の tthine は放射しない)。
- 影響: 0.5 GeV・L = 0.4 m・座標 (2, 3, 2, 3) mm の QUAD (k = 1 1/m²) で z 軸まわりのスピン回転 R01 が Maxwell 場の積分と 1.0e-5、k = 8 で 3.9e-5、MULT (K1 = 0.4・K2 = 16) 6.5e-6 (座標の 2 乗に比例)。
- 確度の根拠: 確定 (独立な基準: 直線の磁石の Maxwell 場 (ソフトなフリンジ、スカラーポテンシャル + ラプラス方程式の高次項) の中の Thomas-BMT の数値積分 `tests/_spin_maxwell_indep2.py`、w = 8・4 mm の w² 外挿で 6e-8 以内)。
- pysad での扱い: **v2 で修正**: 追跡は刻みごとに (ψ_終 − ψ_始)/(1+δ) を `p.bpadd` (MULT は全次数の ψ に置き換え `bpar_on`)、Emittance[] は `st.bpot`。R01 の誤差 1e-5 → 3e-9 (QUAD)、6.5e-6 → 3e-9 (MULT、K0 つきも)。k64 は K64 のまま。試験 `test_v24_D3_spin_bpar_magnets.py`。

### B232 RF の同期位相の損失の比べ方 (運動量損失と電圧、電荷)

- 現象: **RF の同期位相の損失の比べ方: エネルギー損失でなく運動量損失 Δp c を空洞の電圧と比べ、電荷も掛けない**: K64 の空洞は tcave.f で kick がエネルギー (Δp = ΔE/(βc)) になっているが、同期位相 asin(U0/V) の U0 は δ の損失 Σδ·p0 c (運動量の損失)。β < 1 の粒子では dE = v dp から損失のエネルギーは β·Δp c なので同期位相が 1/β 倍ずれる (電子 γ ≳ 600 では 1e-6 以下)。さらに空洞は電荷 z の粒子に z V を与える (v = VOLT/amass |charge|) のに、vcacc・U0 の比べ方は電荷を割らない。
- 影響: 3 GeV/c の陽子 (z = 1000、V = 20 V): 同期位相 (RADCOD OFF の trf0) の 1 周の δ の閉じ方 ε = 1 周の δ の残り/(U0/p c) が 0.05 (β = 0.954 のぶん)、電荷の因子を含めると 1e3。
- 確度の根拠: 確定 (独立な基準: 同期位相の追跡 1 周 (RF + RAD) で δ が閉じる = 空洞の仕事 = 損失。v2 は 1e-6 以下)。
- pysad での扱い: **v2 で修正** (`emit6d._u0_energy`: U0·β/|電荷|、β < 1 の係数 (B167) が有効な γ < 300 のみ)。k64 は K64 のまま。試験 `test_v24_D3_rad_rf_sol.py::test_rf_synchronous_phase_closes_delta_for_proton`。

### B233 PhotonList の光子のエネルギーに β が無い

- 現象: **PhotonList の光子のエネルギーに β が無い**: 光子のエネルギー列は dp·m·γ (K64 は dp·m·βγ)。dp は粒子の δ の損失で、エネルギー保存 ΔE = v Δp から光子のエネルギー = β Δp c = dp·β p0 m (β = 1 の電子では γ と同じ)。β < 1 では 1/β² 倍。
- pysad での扱い: **v2 で修正** (電子 γ ≳ 600 には入れない)。**限界**: γ が低く軟らかい光子の放射角 σ/γ が 1 rad を超えると px² + py² ≥ 1 になり pz が決まらない (K64 の radangle1 は γ ≫ 1 の近似で、k64 の陽子では math domain error)。v2 は方向を単位球に載せる。試験 `test_photon_energies_sum_to_energy_loss_for_proton`。

### B234 SOL 領域内の四極の本体の運動量の向きの磁場が入らない

- 現象: **SOL 領域内の四極の本体の運動量の向きの磁場が入らない (B146 の続き)**: 領域内の QUAD (tsolqu の bz ≠ 0 の分岐・Emittance[] の solemit) の縦磁場の積分は螺旋の bz·al だけ (+ DISFRIN=0 の端の ψ)。本体の横磁場の B∥ = (bx px + by py) al/pz (∫B·dr = Δψ) が無い (領域内の MULT は hook で入っている)。DISFRIN=0 は ψ の端だけで和が −Δψ、DISFRIN=1 (端のフリンジなし = 硬い端) は本体の Δψ が欠ける。
- 影響: 0.3 GeV・BZ = 3 T・L = 0.4 m・K1 = 0.3 の QUAD (座標 3 倍の _P[1]) で、DISFRIN=0 が Maxwell 場の積分と 5.5e-6、DISFRIN=1 が硬い端の積分と 5.5e-6 (座標の 2 乗に比例。P4 の試験は座標が小さく分からなかった)。
- 確度の根拠: 確定 (独立な基準: 一様なソレノイド場 + Maxwell の四極 (ソフトなフリンジ) と 硬い端 (B_s なし) の Thomas-BMT の積分。**B146 の DISFRIN=0 の ψ は物理的に正しい (本体が入って和が 0)**)。
- pysad での扱い: **v2 で修正** (追跡は刻みごとに Δψ/(1+δ) を `p.bpar` に、Emittance[] は `solemit._quad_trk` が刻みの中点の (bx, by) = (kq y, kq x) を渡す)。DISFRIN=0 は Maxwell と、DISFRIN=1 は硬い端と追跡 1e-6・Emittance[] 5e-7 以内。k64 は K64 のまま。試験 `test_sol_quad_body_bpar_tracking_and_emittance`。

### B235 追跡の BEND のスピンの歳差の分け方が 1 次精度

- 現象: **追跡の BEND のスピンの歳差の分け方が 1 次精度 (刻みの偏向角に比例する誤差)**: スピンを回転ベクトル (B⊥ は刻みの向きの変化、B∥ は運動量の向き) で回した後に座標系の回転 (cphi0・sphi0) を掛ける分け方 (K64 の `sprot`) は、刻みの偏向角 φ に比例する誤差が残る。K64 の放射の刻み (ndivrad) は 0.5 GeV の 15° 扇形で 5° の 3 刻み。
- 影響: B165 を入れた後の dR/dpy の R12・R21 が単一 BEND (15°、L = 1.2 m、0.5 GeV) で 1.2e-2・1.3e-2 (刻み 0.087 → 0.017 → 0.0035 rad で 1.2e-2 → 2.7e-3 → 5.4e-4 と刻みに比例)。Emittance[] (EMITDIV = 256) は 3e-4。
- pysad での扱い: **v2 で修正** (POL ON の追跡は 1 刻みの偏向角を 5e-3 rad 以下に刻む: `track6._ndivrad`)。R12・R21 の誤差 1e-2 → 6e-4。k64 は K64 のまま。試験 `test_bend_default_slicing_converges`。

### B236 tsteer・tmulti の F1 (fb1 ≠ fb2) の x の差 (誤りではないと確認)

- 内容: **誤りではないと確認 (B145 の再分類)**: `tsteer`・tmulti の F1 (fb1 ≠ fb2) で x が厳密な Maxwell 場の運動と (K0/al)(fb1² − fb2²)/24 違う。px・δ 依存の部分は 1e-10 で一致。厳密な入口の変位は −dxfr1/(1+δ)、K64 は dxfr1 δ/(1+δ) = dxfr1 − dxfr1/(1+δ) で、差は δ = 0 の粒子の変位 dxfr1 (δ に依らない定数)。K64 は「フリンジが設計軌道を動かさない」と基準軌道を定義している (リングの幾何を決める硬い端の模型と一致)。大きさは実機で 2e-6 m 以下。
- 確度の根拠: 確定 (独立な基準: `_p3_indep.maxwell_steer`、試験 `test_f1_unequal_fringe_is_design_orbit_convention`)。

### B237 Bend.transfer_matrix が K0 ≠ 0 の BEND で場の角を使わない (pysad 自身の誤り)

- 現象: **pysad 自身の誤り (K64 のバグではない): `Bend.transfer_matrix` が K0 ≠ 0 かつ ANGLE ≠ 0 の BEND で場の角 ANGLE + K0 を使わない** (h = ANGLE/L のまま。CALC の tbende は正しい)。分散・端・K1 の行列が K0/ANGLE の分だけずれる。
- pysad での扱い: v2 で修正 (CALC の `_bend_element_cod_matrix` を返す。追跡の微分と 1e-12)。k64 は旧式のまま。K1 ≠ 0 は追跡の tbendi の数値積分の刻みとの差 8e-6。試験 `test_bend_transfer_matrix_with_k0_matches_tracking_jacobian`。

### B238 SOL 領域内の CAVI の TRPT の加速で POL が使えない

- 現象: **SOL 領域内の CAVI の TRPT の加速で POL (スピン追跡) が使えない** (SADError): track6 の経路 (POL + RAD) は空洞の後の基準運動量 p0・bz の規格化 (p0_ref/p0) を更新しなかった。高速追跡 (POL なし) は対応済み。
- 確度の根拠: 確定 (独立な基準: 一様な E_z (ソフトな端、E_r = −r E'/2) + 一様な B_z の中の運動方程式・Thomas-BMT (E×β の項を含む) の積分)。
- pysad での扱い: **v2 で実装** (`sol_mult_full` に TRPT を渡し、新しい ph を全粒子に、後続の要素の bz に p0_ref/p0)。0.02 GeV の電子で γ が 39.2 → 45.0 (15%) の加速で積分と 8e-6 (V = 0 では 4e-8)。
- 残る差とその原因: 残り (30% 加速で 1.4e-5) の**原因を特定**: 加速で運動量の向きが変わる分 (p_z の増加による px/p の減少) を K64 は磁場による曲げと同じに扱い、スピンを (1+aγ)θ 回すが、E 場の BMT (E×β の項) では θ に対する回転は (aγ + γ/(γ+1)) θ で、差は θ/(γ+1) (γ = 40 で 2.4%)。基準の E×β の係数をこの比 (1+aγ)/(aγ+γ/(γ+1)) 倍にすると残りが 78% (15% 加速)・57% (30%) 減る (7.8e-6 → 1.7e-6、1.4e-5 → 5.9e-6)。端 (tcavfrin・E_r) の模型の寄与ではない (DISFRIN=1・E_r なしで 6e-6 のまま)。γ ≳ 1000 の電子では θ/(γ+1) ≲ 1e-3 θ で無視できる。直していない (RF の向きの変化を磁場の曲げから分ける必要がある)。
- 試験: `test_sol_cavity_trpt_acceleration_spin_matches_integration`。

### B239 短い磁石と硬い端の磁石の端の放射 (直さない)

- 現象: **短い磁石 (偏向角 θ γ ≲ 1) と硬い端の磁石の端の放射**: K64 (v2 の B167 も) の放射の光子数・エネルギー分布は一様磁場の長い円軌道 (n ≫ 1/θ) の厳密なスペクトル。低い γ では 1 台の磁石の偏向角 θ が放射の円錐 1/γ より小さく (3 GeV/c の陽子で θγ = 0.87、1.5 GeV/c で 0.49)、1 台ごとの放射は短い磁石の放射 (端の放射・干渉)。古典の全エネルギー損失 U0 は Larmor の式の積分で端に依らず厳密 (B167 で確認)、2 次モーメント (量子励起: εx・σδ) は硬い端で対数発散し有限の立ち上がり幅 (F1) の模型に依る。
- 確度の根拠: 基準が取れない (硬い端は発散、立ち上がり幅の模型と干渉の入れ方に一意な基準が無い。独立な写像 (B167) は長い円軌道のスペクトルを前提にした輸送の確認)。

### B240 Emittance[] の 6 極・8 極 (L ≠ 0) が放射もスピンの歳差もしない

- 現象: **Emittance[] の 6 極・8 極 (L ≠ 0) が放射もスピンの歳差もしない**: 追跡 (tthin) は L ≠ 0 の SEXT・OCT… を 1 刻みで放射・歳差させる (基準点は入口、tradk(L))。K64 の tthine は enarad = .false. で、Emittance[] の spin (srot の歳差・スピン軌道結合)・D・B (減衰・量子励起) に 6 極が入らない。閉軌道が 6 極の中心を通る理想のリングでは効果は 0 だが、軌道のずれ・色収差の軌道 (x = η δ) がある 6 極は脱偏極・減衰分配に効く。
- 確度の根拠: 確定 (独立な基準: B230 と同じ Maxwell 場の Thomas-BMT。U0 は追跡の 1 刻みの損失と 4e-6)。
- pysad での扱い: **v2 で修正** (`emit6d._tthine(enarad=True)` が setr0 + tradke(L)。numba の k_thin は放射なしなので L ≠ 0・放射ありは Python の経路)。spin は基準と 2e-6 (残りは Emittance[] が 6 極のフリンジ ttfrin を入れない軌道の差)。k64 は K64 のまま。CALC・touschek の `_tthine` 呼び出しは放射なしのまま (emit_extra の呼び出しは B270 で直した)。

### B241 追跡の MULT の ROTATE がスピンを回さない (pysad 自身の欠け)

- 現象: **追跡の MULT の ROTATE (tsolrot) がスピンを回さない**: 追跡の QUAD (`_tquad_ens`)・Emittance[] の tmulte は座標の回転と同じ回転をスピンにも掛けるが、追跡の MULT (`_tmulti_ens`) の tsolrot は座標だけ回す (pysad 自身の欠け。K64 の tsolrot は calpol でスピンも回す)。

### B242 端の縦磁場の積分 ψ が運動量 (1+δ) で規格化されない

- 現象: **端の縦磁場の積分 ψ (bsi・bsir0) が運動量 (1+δ) で規格化されない (B58・B64・B165 の続き)**: K64 の tradk の sprot・tradke の bsi・bsir0 は p0 で規格化した ψ をそのまま足す。ψ ẑ の歳差角は (1+a)ψ/(1+δ) なので、v2 の本体の Δψ/(1+δ) (B165・B230) と合わせた和が δΔψ だけ 0 にならない (BEND・QUAD・MULT の追跡と Emittance[])。K64 では本体が無く、端 ψ の δ 依存だけが残っていた。
- 影響: δ = 0.02 の QUAD (k = 1 1/m²) で R01 が Maxwell 場の積分と 1.2e-7 (= δ × 6e-6)。スピン軌道結合の δ 微分 (∂n/∂δ・クロマティックな脱偏極) に効く。
- pysad での扱い: **v2 で修正** (`track6._sprot` と `spin.tradke_spin` で bsi・bsir0 を (1+δ) で割る。v2 かつ B165 が有効、SOL の bpar の経路は元から正しい)。δ = 0.02・−0.03 で追跡・Emittance[] とも 3e-9。k64 は K64 のまま。試験 `test_body_bpar_with_momentum_offset`。

### B243 CALC と追跡の四極の本体の刻みの基準が違う

- 現象: **K64 の CALC (tsolque) と追跡 (tsolqu) の四極の本体の刻みの基準が違う** (CALC ε = 0.1、追跡 ε = 0.2。ソースの定数)。同じ四極でも積分の誤り (B226) が CALC と追跡で違い (3 mm・2 mrad で CALC 1.8e-7・追跡 7.1e-7)、チューンの AE に依らない K0² の差の原因の 1 つ。

### B250 tbendi の xsxkx の符号が akxsq < 0 の枝で逆

- 現象: tbendi (K1≠0 の BEND の追跡・CALC) の `xsxkx` (xspx/akx/akxsq。行路 z の積分に入る) の符号が、akxsq < 0 の枝 (K1 > 0 の集束、通常の複合機能の偏向磁石) で akxsq → 0 の極限・akxsq > 0 の枝と逆。
- 原因: `xsxkx` は連続な整関数 (L − sxkx)/akxsq (= −∫dcxkx ds) で、akxsq > 0 の枝 (xspx = φ − sinh φ) と akxsq = 0 の枝 (−L³/6) は一致するが、akxsq < 0 の枝は `-xspx/akx/akxsq` で符号が逆 (akxsq = −1e-6 で +L³/6、+1e-6 で −L³/6)。
- 場所: tbendi.f の tbendiinit (K64 の追跡 `k_bendi`・Emittance[] の `tbendebody`・CALC の T[z, δ])。
- 影響: 行路 z だけ (x・y・px・py に影響しない)。1 スライスあたり δ alx³/(3 ρ²)、スライス数 ndiv = 1 + |ANGLE|/1e-3 の和で δ L³/(3 ρ² ndiv²): ASTRID2 の BH (0.85 m、0.52 rad) で 3e-7 δ m、θ < 1e-3 の 1 スライスの磁石で δ L θ²/3 (L = 1 m・θ = 5e-4 で 8e-10 m (δ = 0.01))。
- 確度の根拠: 確定 (連続な式との比較、`z(1 スライス) − z(64 分割)`: K1 = 0.3 の k64 が 8.1e-10、v2 が 1e-19。K1 = −2 (akxsq > 0) は k64 も 1e-19)。
- pysad での扱い: v2 で修正: **追跡 (`track6n.k_bendi`・`track6.py`)・Emittance[] の python 経路 (`emit6d.py`)・CALC の numba 版 (`perfkern_bend.bendebody`。`compat.bend_ecorr_flags()` の bit2 (値 4) = v2 を `bendebody` の旗に渡す。`elkern`・`emit6d` の呼び出し) を連続な式にした** (`test_v24_G_k0_ampnf.py::test_tbendi_xsxkx_sign`。CALC の出口の z の k64 − v2 の差が追跡と同じ 8.1e-10)。k64 は K64 のまま (旗なし = ビット単位で同じ)。

### B260 K64 の qcod (周期閉軌道の探索) は収束の保証がない

- 現象: **K64 の `qcod` (周期閉軌道の探索、`qtwiss.f`) は収束の保証がない**。反復は最大 10 回、大域化のない Newton 法 (後退のダンピングだけ)、途中の試行軌道で一周行列の跡が NaN になると後退せずに `Overflow & closed orbit not found` で打ち切り、収束しなければ最後に評価した点のまま (`codfnd = .false.`) 続行する。
- 例 (KEK-LS): 誤差の大きい低エミッタンスのリングで破綻する: KEK-LS v03_68 (3 GeV、570.72 m、3224 要素) に `KEKLS_correct_cod` の誤差 (位置ずれ 40 μm・強さ 4e-4・回転 100 μrad、種 111) を 1.5 倍で与えると、**gs でも `cell calc` の COD が 1e-17 m (ゼロ)・チューンが設計値のまま**になり、そのあとの COD の補正は設計の光学で空回りする。2 倍では gs が COD を見つけるが、pysad の K64 直訳が返す点は追跡の写像の不動点でない (1 周の残差 2e-3、線形写像の |固有値| = 5.3)。
- 基準: 追跡の写像 (track6n) の不動点 (残差 1e-10 m 以下) と、そこでの一周行列の固有値。
- pysad での扱い: **v2**: K64 の反復が収束しなかったときだけ `lattice._qcod_robust` にフォールバックする (信頼領域つきの Newton 法 + 線探索 + Levenberg–Marquardt、不動点が線形に不安定なら決まった乱数の初期値 24 個から安定な不動点を探す。収束しなければ K64 の結果のまま)。収束する場合 (誤差なし・小さい誤差) は K64 の反復の結果のまま (1 倍の COD は 1.3085727e-3 m で不変)。v2 は 1.5 倍で COD 1.9・3.4 mm を見つけ、補正が走る (補正後 COD 0.28 mm)。2 倍は安定な不動点 (1.2 mm) を見つけ補正が走る。k64 は不変 (gs と同じ失敗を再現)。`lattice._QCOD_ROBUST = False` で v2 でも切れる。
- 試験・記録: 試験 `test_v24_H3_qcod_robust.py`、記録 `docs/history/v24_H.md` H3-1・H4。

### B270 台本の Emittance[] が 6 極・8 極に B240 を渡さない (pysad 自身の誤り)

- 現象: **pysad 自身の誤り (K64 のバグではない): 台本の `Emittance[]` (`emit_extra._turn_record`) が、L ≠ 0 の 6 極・8 極に v2 の B240 (追跡と同じ 1 刻みの tradke) を渡さない** (`_tthine(st, el)` が enarad=False)。`emit6d.emittance6d` を直接呼ぶ経路は B240 が入るので、同じリングで台本の `SpinTune`・`PolarizationVector`・`Polarization`・`PolarizationTime` と `emittance6d` の値が違った。
- 影響: v2 で POL ON の台本の Emittance[] (6 極つきリング、軌道が 6 極の中心からずれるとき): ASTRID2 (縦ずれ rms 2 mm の四極、閉軌道 y 12 mm) の SpinTune が 0.31128 (正しくは 0.31491、差 3.6e-3)、PF (rms 0.4 mm) で 1e-3、小リング (6 極 K2L = 3、y 2.5 mm) で 3.2e-4。k64 は K64 と同じ (6 極の放射なし) で変わらない。
- 確度の根拠: 確定 (台本の `SpinTune` が `emittance6d` の nup と 1e-9 以内。追跡 (v2) のスピンチューンとの差は FODO 1.2e-5・ASTRID2 1.6e-5・PF 4e-5 に縮んだ)。

### B290 ANGLE=0・K1≠0・K0≠0 の BEND (B02) の原因: tmulti・tmulte の呼び出しの引数の誤り

- 現象: ANGLE=0・K1≠0・K0≠0 の BEND (B02) の原因 = tbend の tmulti 呼び出しと tbende の tmulte 呼び出しの引数の誤り。
- 原因 (1) 追跡: 追跡 `tbend` (tbend.f:584-593) は `tmulti` に `radius = 0.d0`・`rtaper = 0.d0` を渡す (tturn.f の MULT は rtaper = 1、これは K・端のフリンジに掛ける係数。`akr(0) = (akr0(0)+…)·rtaper`・`akr(1:nmmax) = akr0(1:nmmax)·rtaper`) ので K0・K1 の蹴りがすべて 0 になる。さらに `nmmax = merge(1, 0, ak == 0.d0)` は判定が逆 (ak ≠ 0 で 0)。
- 原因 (2) CALC・Emittance[]: CALC・Emittance[] の `tbende` (tbende.f:403) は `tmulte` に引数を 2 個 (alg・phig) 渡し忘れる (tmulte は `…theta, dtheta, alg, phig, eps0, enarad, fringe, f1in…` の 27 個を取るが、呼び出しは 25 個。以降の実引数が 2 つずつずれて logical に実数が入る)。
- 影響: **gs の追跡はこの BEND を長さ L のただのドリフトにする** (K0・K1 とも無視。x = 1.02e-3・px = 1e-4 の粒子が L = 0.2 m で変化なし、同じ K0・K1・L の MULT は px が −8e-5 など変わる)。**CALC (Twiss・Emittance[]) は SIGSEGV で落ちる** (USE・CELL は通る。B02 の原因。F1 つきも同じ)。
- 確度の根拠: 確定 (実行: ANGLE=0・K1 = 0.05・K0 = 0.0008・L = 0.2 の BEND の 1 要素の追跡、同じ MULT との比較。ソースの引数の数)。
- pysad での扱い: **直す (v2・k64 とも)**: gs の誤った値 (ドリフト・SIGSEGV) は再現せず、tbend が tmulti に渡すはずだった値 (akm(0) = K0、akm(1) = K1·L、rtaper = 1) で追跡・CALC・Emittance[] を計算する = **同じ K0・K1・L の MULT と同じ** (gs の MULT と追跡・CALC・Emittance[] が全桁一致。F1 は MULT の FB1・FB2 = F1 + FB)。v2 は端の角 AE も追跡に使う (B142)。numba の追跡 (K_MULT) に対応 (F1・FB・AE が無いとき)。
- 独立な基準: 一様な K0・K1 の運動方程式と 4e-9 (k64)・6e-10 (v2)。docs/31 に gs の動作を書く。
- 試験: `test_v241_A_bend_k1_k0.py`。

### B291 6 極・8 極と MULT の端の非線形フリンジ ttfrin が CALC・Emittance[] に入らない

- 現象: **6 極・8 極 (L≠0 の SEXT・OCT・DECA・DODECA) と MULT の n ≥ 2 の端の非線形フリンジ ttfrin が CALC・Emittance[] に入らない** (追跡の tthin・tmulti は入れる。DISFRIN=0 が既定)。K64 の `tthine`・`tmulte` はフリンジを持たない。フリンジの写像は座標の 3 次 (Lee-Whiting 型) なので、軌道が 6 極の中心を通るときはヤコビアンも COD も変わらない (理想のリングは影響なし)。軌道が中心からずれる (ステアリング・ずれた 6 極・誤差・分散軌道) と、CALC・Emittance[] の一周写像が追跡のものとずれる。
- 影響: 12 セルの FODO (3 GeV、6 極 K2 = ±6、L = 0.15 m) にステアリング K0 = 0.012 を足すと、追跡の一周写像から取ったチューンが CALC・Emittance[] と 1.9e-3 (K0 = 0.004 で 1.2e-5) 違う。MULT の K2 では 1.8e-3、K3 + ROTATE で 6.8e-3。DISFRIN=1 (フリンジなし) では 4e-5 (K0 = 0.012)。
- 確度の根拠: 確定 (追跡の一周写像の固有値と CALC・Emittance[] のチューン、1 要素のヤコビアンの DISFRIN の差)。
- pysad での扱い: **v2 で修正**: 追跡と同じ式 (`elkern._fringe_step`。実数の式を複素ステップ微分して解析ヤコビアン。numba の `k_thin` に `fringe` を追加、Python の経路・turnkern・emit6d・MULT の `_mult_sequence` にも) を入れる。K0 = 0.012 の差 1.9e-3 → 4e-5 (DISFRIN=1 と同じ)、1 要素のヤコビアンのフリンジ分は追跡と 4.4e-4 の比。k64 は K64 のまま (ビット同一)。
- 残る差: 残る差 2〜4e-5 は本体の積分の次数の違い (追跡は 4 次の α・β・γ、tthine は 2 回のキック。L = 0.01 では 9e-7)。
- 試験: `test_v241_B_sext_fringe.py`。

### B292 MULT (ANGLE=0) の硬い端の縦方向の収束 (Maxwell の項) の誤り

- 現象: **MULT (ANGLE=0) の硬い端 (AE1・AE2) の縦方向の収束 (Maxwell の項) の誤り** (B224 で足した K64 の薄い蹴りの縦成分 Δpy = −tan e·Im(z B(z))/L の 2 点)。
- 誤り (1): 面を横切る粒子の水平の傾き θ = atan(px/pz) への依存が無い。面を横切る薄い層の力の積分は Δpy ∝ ψ·tan(e + θ) (入口)・ψ·tan(e − θ) (出口) で、tan(±θ) の分は本体の双極の項 (tsolqu・tsolque) が既に持つので、足すのは tan(e ± θ) − tan(±θ)。
- 誤り (2): K1 以上は Im(z B(z)) (z B = Σ K_n z^(n+1)/n!) でなく横磁場のスカラーポテンシャル Im ψ (ψ = Σ K_n z^(n+1)/(n+1)!/L) が正しい。水平方向の運動は厳密な流れ (面までの余分な経路) が担うので、K1 の項は 2 倍に数えられていた。
- 場所: lattice._mult_sequence・track6._mult_edge_ykick (K64 の tmulke の薄い蹴りを v2 で厳密にしたもの)。
- 影響: K0 = 0.06・AE = 0.3 の MULT (L = 0.2 m) の出口で py/y が 1.9% 小さい (θ = −0.059)、K1 = 0.4 では py が 4e-7 ずれる (独立な Maxwell 場の基準との差)。docs/28 の「厳密な Maxwell と 2e-5」の原因。
- 確度の根拠: 確定 (独立な基準: 面が z = x tan e の滑らかな階段の Maxwell 場 B = ∇(ψ(x, y) f) の中のローレンツ力の数値積分、w の外挿。ANGLE=0 の BEND の端の鎖 (tbedge) も基準と px 1e-11・py/y 5e-8 で一致して基準を確認)。
- pysad での扱い: **v2 で修正**: 蹴りを面の上で、−(tan(e + sgn·θ) − tan(sgn·θ))·Im ψ に直す (追跡・CALC・Emittance[] 共通)。基準との差 py 5e-7 → 1.6e-8、K1 = 0.4 で 4e-7 → 2e-10。k64 は K64 の薄い蹴りのまま。試験 `test_v241_C_mult_edge_ykick.py`。

### B320 WSPAC ON の CALC・CALC6D の NaN と、4 次元 CALC の Unstable の原因

- 現象: WSPAC ON の CALC・CALC6D の NaN と 4 次元 CALC の `Horizontal/Vertical Unstable` の原因 (B133 の追究)。
- 原因 (1): K64 の `twspace` (tintrb.f) は `sy = sqrt(sx − a/2)` (σ² の主軸の小さい方) を、垂直のエミッタンスが 0 の (結合のない) リングで丸めの負の値 (εy ≈ −9e-31) から計算して NaN にする。kick の f = 2 N r0 L/(p1² h1 (sx+sy) √(2π) σz) が NaN。結合を入れて εy ≠ 0 にすると gs の CALC6D は有限の値を返す (0.2 GeV・PBUNCH = 1e8・四極 1 本を 45° 回転して εy = 2.2e-11: NX 2.8119763、NY 1.9003734、NZ −0.0176484)。
- 原因 (2): 結合があっても **4 次元の CALC (`qwspac`) は PBUNCH = 1e4 の弱い空間電荷でも `Horizontal/Vertical Unstable` と報告して Twiss を更新しない** (gs で確認: PBUNCH = 1e4・1e6・1e8 とも)。`qwspac` の直訳は、基準が存在しないので作らない (原因は qtwiss.f の呼び出し `rlist(ifsize+(l1−1)*21)` の大きさの表か、qwspac の行列の掛け方 (`trans` に右から 1 回 K を掛け、coup = F では (3,2)・(4,2)・(1,4)・(2,4) を 0 にする) と推定、確かめていない)。
- 確度の根拠: 確定 (gs で再現。(1) は原因まで特定、(2) は原因未特定)。
- pysad での扱い: v2 は CALC6D と RFSW ON の CALC (4D) に空間電荷を 6D の経路で入れる (`spch.WSpace`・`calc6d`)。εy = 0 では `SpaceChargeError` で理由を出して止める (NaN を返さない)。k64 は入れない。試験は既存の WSPAC の試験。

### B321 領域の外の SOL (BOUND=0) を、追跡は領域の始点として扱い、幾何・光学は扱わない

- 現象: **領域の外の SOL (BOUND=0、BZ≠0) を、追跡 (tsol) は領域の始点として扱い、幾何 (tsgeo)・光学は扱わない** (K64 の内部の不整合)。
- 原因: `tturn.f` の icSOL は `tsol` を呼び、`tsol` は始点の SOL の BOUND を見ずに次の BOUND≠0 の SOL (無ければ `???-TRACK-?Missing end of solenoid` を出して格子の終わり) までを領域として追う。一方 `tsgeo.f` は BOUND≠0 の SOL だけを始点とみなして ` Missing BOUND of Solenoid` を出し、領域の幾何を作らない。CALC は SIGSEGV。
- gs での確認: gs の追跡は、始点を BOUND=0 にしても BOUND=1 にしても 18 個の座標が全桁一致 (1.7 GeV、BZ = 0.8 T、QUAD ×4)。
- pysad での扱い: **追跡は gs と同じ (BOUND=0 でも次の BOUND≠0 の SOL までを領域として追う。両モード)**。Twiss・CALC・幾何は NotImplementedError (基準が無い)。試験 `test_v2_F4_sol_bound0.py` (gs と 10 桁、k64・v2)。

### B322 MAIN の FOURIER 解析 (wjfit) の表の範囲外参照と、共鳴項の埋め残し

- 現象: MAIN の FOURIER 解析 (`wjfit`) の係数の表の範囲外参照と、共鳴項の埋め残し。
- 内容 (1): 当てはめの係数の数が 16 本に満たないとき (MAXORDER が小さい: 2 次元で MAXORDER = 3 は 12 本)、`Big 16 coefficients` の表は `ibigb(k) = 0` の添字で `iord(j, 0)`・`b(−ndim − 1)` を読み、範囲外のゴミ (例 `0 305 0`) を書く。
- 内容 (2): `ADDTERMS` が大きく `wfres` が分解能内の組を ADDTERMS 本集められないと、`iord` の末尾の未初期化の領域をそのまま共鳴項の指数に使う。K64 のバグではなく未定義の読み出し。
- 基準: gs は MAIN の TRACK が SIGSEGV (tracka → tinip。`ON FOURIER` でも同じ) で動かず、基準は K64 の Fortran 自体を gfortran で組んだもの (`wjfit`・`wfres`・`wfbin`・`wiord`。wtune は素朴な DFT)。
- pysad での扱い: pysad は範囲外参照を再現せず、表の空きは `0 0 0` と 0、埋め残しの共鳴項は `(0, 0, 0)` の組にする (両モード)。試験 `test_fourier_fit.py` (Fortran の出力と全行一致、係数 1e-7)。

### B323 四極・K1≠0 の MULT の線形フリンジの係数 F1 の符号を、追跡が捨てる

- 現象: 四極・K1≠0 の MULT の線形フリンジの係数 F1 の符号を、追跡 (`tsetfringep`) が捨てる (CALC の `tqlfre` は残す)。
- 原因: 端で K(s) が立ち上がるとき、K の 1 次の摂動から線形フリンジの係数は a = K0·I1/p。ヘルプの定義 F1 = sgn(α)√|α|、α = 24(I0²/2 − I1) (I0 = 0 なら F1·|F1| = −24·I1) から a = −K0·F1·|F1|/(24p) で、F1 の符号が a の符号を決める (F1 < 0 は I1 > 0: 立ち上がりが硬い端より内側へ偏る・過剰に突き出る)。CALC (`tqlfre.f:12` の `af1 = -ak/al*f1*abs(f1)/24`) はこの形だが、追跡の係数 (`tffs.f:969` の `-abs(akk*f1in*f1in)/24`) は常に a ≤ 0 にする。F1 < 0 では追跡と CALC が食い違う (K1 = 0.6・L = 0.3 m・FRINGE = 3・F1 = −0.1 で 4×4 が 2.1e-3)。F1 > 0 は一致 (1.8e-13)。
- gs での確認: FODO の 1 セル (3 GeV/c、QF・QD の L = 0.3 m、K1 = ±0.6、FRINGE = 3、DISFRIN = 1) の TrackParticles 1 周 (±1e-6 の 9 粒子) の 4×4 は F1 = −0.15 と +0.15 で全桁同じ (符号が捨てられる)。追跡の 1 周写像のチューン角と CALC の NX は F1 = +0.15・0 で 2e-12 以下で合い、F1 = −0.15 (QF・QD) で 1.85e-2 食い違う (QF だけ 1.3e-2・QD だけ 5.3e-3)。
- 独立な基準: 独立な数値積分 (tanh の端 + 内側のガウス状の盛り上がり: I0 = 0 の s0 = −0.0106 m、I1 = +5.47e-4 m²、F1 = −0.1146 m) の 2×2 行列は、CALC の式 (符号を残す) と K の 2 次の差 (K0 = 2e-3 /m² で 2.8e-10) で合い、追跡の式 (符号を捨てる) とは 2.6e-6 食い違う。
- 同型の誤りの調査: 追跡の係数の計算は `tsetfringep` 1 か所 (QUAD と K1≠0 の MULT の両方が使う。MULT のヘルプの F1・F2 の定義は QUAD と同じ) だけ。BEND・ANGLE=0 の BEND・MULT の FB1/FB2 の `tblfre` は F1 の定義が別 (F1 = 6∫(b − b²) ds の長さで、式の F1² と F1 の項が定義どおりに符号を持つ) で同型ではない。SOL の F1 は放射の長さだけ。
- 影響: F1 < 0 の四極・MULT (K1≠0) の追跡。CALC・Emittance[] との 1 周写像の不一致 (チューン・β の差)、`TrackParticles` の結果。
- pysad での扱い: **v2 は直した** (`track6._tsetfringep` が f1 = −|akk|·F1·|F1|/24。F1 ≥ 0 は k64 とビット同一。numba 版は同じ関数の値を使う)。k64 は K64 のまま (gs と同じ)。放射の `tradk` の長さの引数 (K64 の癖で係数 f1 を渡す) は従来のまま −|f1|。
- 試験: `test_v244_quad_linear_fringe_f1.py`。

### B324 偏向磁石の端の Maxwell フリンジの COD の更新が、因子 p = 1+δ を落とす

- 現象: 偏向磁石の端の Maxwell フリンジ (`tbedgemaxwell`) の COD の更新が、因子 p = 1+δ を Δx と Δz で落とす (追跡 `tbendcore` と CALC 自身の解析行列は落とさない)。
- 原因: `tbfrie.f:209` の `cod(1)=cod(1)+bf*pr` と `:211` の `cod(5)=cod(5)-bf*pxi` (bf = b·y²/ρ/pv³) は、端の磁場 (Maxwell を y⁴ まで満たす) 中のローレンツ力の積分・追跡 (`tbend.f` の `f`・`fa`・`ff`)・ヘルプの式の Δx = bf·p²、Δz = −bf·px·p より因子 p が 1 つ小さい (Δpy = −af·px は正しい)。同じ関数の解析行列 `trans(1,3) = af*pr**2/pvi2` は p² の式の微分なので、COD の更新の数値微分と 1+δ 倍食い違い (δ = 0.1 で 1.7e-5。δ = 0 でも δ の列で 1e-6)、COD の更新のヤコビアンはシンプレクティックでない。δ ≠ 0 で y ≠ 0 のとき CALC の閉軌道・Twiss・Emittance[] の COD の更新が、追跡の写像と δ·y²/(2ρ) 程度食い違う (y = 10 mm、δ = 0.05、ρ = 10 m で 2e-8)。
- gs での確認: 4 台の BEND (ANGLE ±0.2、L = 1 m、ρ = ±5 m、FRINGE = 1、DISFRIN = 0、E1 = E2 = 0・0.05) と QUAD 2 台 (DY = ±3 mm の垂直の閉軌道、y = 4〜8 mm) の 1 周 (3 GeV/c、`NORFSW`)。`DP0` を与えた `CALC` の閉軌道から `TrackParticles` を 1 周して追跡の閉軌道 (不動点) を求め、CALC の閉軌道との差 dc を比べた。dc の (x, px) は δ = 0 で 5e-13 以下、δ = 0.05 で px 8.5e-8、δ = 0.2 で 3.8e-7、δ = −0.1 で −1.5e-7、δ = 0.1・y = 8 mm で 6.9e-7。pysad の k64 は gs と COD が 1e-15、dc が 1e-16 以下で一致。p² 型 (v2) にすると dc の px は δ = 0.05 で 3.8e-10、0.2 で 3.2e-8、0.1・y = 8 mm で 5.3e-9 に下がる (k64 の 0.5〜9%)。残り (δ = 0.2 で x 3e-8) は端の Maxwell 以外の δ の項で原因は未特定。
- 限界: 4 次元の閉軌道。Δz は 4 次元の CALC に効かないので (5.36) の閉じた式と解析行列の数値微分で確認し、gs の 6 次元の量とは比べていない。DISFRIN は K1 = 0 の BEND の Maxwell フリンジを止めない (B134 の関連、変更なし)。ここでは F1 = 0 だけ確認した。
- 影響: CALC・Emittance[] の BEND (K1 = 0 を含め Maxwell フリンジを持つ端) の COD の更新・Twiss・分散・軌道応答 (δ ≠ 0 かつ y ≠ 0 のとき)。追跡と CALC の閉軌道の不一致。
- 重要度: 低 (δ y²/(2ρ): y = 10 mm・δ = 0.05・ρ = 10 m で 2e-8)。
- pysad での扱い: **v2 は直した** (`lattice._tbedgemaxwell_cod` が Δx = bf·p²、Δz = −bf·px·p。numba の `elkern._tbedgemaxwell(c, rhob, p2)` の `p2` は `compat.v2()` (CALC の `k_bend`・`_tsteee` の `edgefix`)、v2 だけが使う追跡の端 (`track6n._edge_maxwell1`・`steer_edge_exact1`、`ampnf_k0`) は常に p² 型。δ = 0 は k64 とビット同一)。k64 は K64 のまま (gs と同じ)。解析行列 (`_tbedgemaxwell_mat`) は両モードで変更なし。
- 試験: `test_v250_bend_maxwell_calc_p.py`。

### B325 CHROMATICITY コマンドは BEND を数えず、単位が 4π·ξ

- 現象: `CHROMATICITY` コマンド (`tfchro`) は BEND を数えず、単位が 4π·ξ なので、偏向磁石のあるリングの色収差 dν/dδ にならない (pysad 側の `Lattice.chromaticity()` も同じ理由で追跡・gs とずれていた)。
- 内容: ヘルプは「QUAD と SEXT だけの simplest formula」と書き、K64 はそのとおり (仕様どおりで、K64 の誤りではない)。TOTAL は四極だけなら 4π·dν/dδ (3 GeV、周長 41.6 m、8 セルの FODO + 偏向のリング: BEND を drift にすると gs の TOTAL = (−15.260, −14.827)、dν/dδ = (−1.2144, −1.1799) の 4π 倍と 2e-3 で一致)。BEND を入れると、分散で動いた閉軌道が BEND の端面 (実効の端面角 e + η'δ)・本体・K1 を通るときの δ 依存が落ち、gs の dν/dδ = (−0.7797, −0.8787) に対し TOTAL/4π = (−0.8446, −1.1799) (垂直は BEND の寄与 0.30 を落とす)。
- pysad の旧い実装: pysad の `Lattice.chromaticity()` (旧い実装) は、閉軌道 = 0 の線形行列 `transfer_matrix(δ)` のトレースの微分 + 6 極の解析式 K2 η β L/4π で、同じ BEND の寄与を落とし (−1.4563, −1.1799)。
- 確認: gs の `Twiss["NX",-1]` の DP0 = ±1e-4 の差分・追跡の 1 周写像のヤコビアン (閉軌道まわり)・pysad の `twiss_table(δ)` の 3 つは 1e-6 (相対) 以内で一致 (BEND なし・端面 E1 = E2 = 0.1・K1 = 0.02・それらと 6 極の 5 構成。6 極つきの追跡とは 4e-4。gs とは 1e-8)。
- 影響: CHROMATICITY の TOTAL を色収差として読むと偏向磁石のあるリングで違う (水平 8%、垂直 34%)。`Lattice.chromaticity()` の値 (水平 −1.456 対 −0.780、垂直 −1.180 対 −0.879)。
- pysad での扱い: **コマンドは両モードとも変えない** (ヘルプの定義。色収差が要るときは DP0 の差分、docs/29 C20)。**`Lattice.chromaticity()` は両モードとも直した** (`twiss_table(±δ)` の位相進みの中心差分。閉軌道・BEND・6 極を含み、RF は無視)。試験 `test_v250_chromaticity_bend.py`。

### B326 CALC・Emittance[] の厚い 6 極 (2 次の分割) が追跡 (4 次) とずれる

- 現象: CALC・Emittance[] の厚い 6 極 (`tthine`、L/6・キック/2・2L/3・キック/2・L/6 の 2 次) は、動いた閉軌道のまわりの線形化で、追跡 (`tthin`、4 次の力勾配型) とずれる。
- 原因: 6 極の本体を 2 次で分割するので、軌道が 6 極の中で傾いて (x' = η'δ) ずれるときのフィードダウンの四極 K2·x(s) の積分に O(L²) の誤差が残る。
- 数値: 3 GeV、周長 41.6 m、8 セル (QF D1 B D2 SF QD D1 B D2、偏向 E1=E2=0)、SF の K2 = 2 で、δ = ±1e-4 の dν/dδ は、追跡のヤコビアン (3.32017, −19.99798)、SF を 40〜80 個の薄い 6 極に分けた厳密な極限 (3.32016, −19.99794。追跡と 2e-6 以内)、CALC (3.32163, −19.99773。gs の `Twiss["NX",-1]` の差分と 1e-8 で同じ) で、CALC だけが 1.46e-3 (水平 4.4e-4 (相対)) 離れる。差は K2 に比例し (K2 = 0.5〜4)、L² に比例 (L = 0.2 で 1.46e-3、0.1 で 3.6e-4、比 4.0)、薄い 6 極 (L = 0) では消える (2e-5 以内)。非線形フリンジ (B291) は原因ではない (k64 と v2 で差が同じ)。追跡側は正しい: pysad の追跡は gs の `TrackParticles` 1 周 (5 粒子、δ = 1e-3 を含む) と k64 で 1e-16 で一致。
- 影響: 厚い 6 極のあるリングで、CALC の dν/dδ・フィードダウン (軌道のずれ × K2) が追跡と O(K2·x_co·L²) ずれる (K2 L = 0.4 で 4e-4 (相対))。δ = 0 の線形光学や 6 極のない部分には出ない。
- pysad での扱い: **v2 で修正 (k64 は K64 のまま)**: v2 は CALC・Emittance[] の厚い多極 (SEXT・OCT・DECA・DODECA、L ≠ 0) の COD の写像と解析ヤコビアンを、追跡 `tthin` と同じ 4 次の力勾配型の分割 (L(1/2−α)・キック/2・αL・補正キック・αL・キック/2・L(1/2−α)、α = 1/√12、補正キックの係数は `tquad.f` の f1〜f5) にした (`lattice._tthine_cod`・`_thin4_corr`、`emit6d._jac_thin4`、`elkern._tthine_map`・`_jac_thin4`。行列は 4 次の写像の COD まわりの微分を連鎖律の解析式の積で作る)。L = 0 は変えない。
- 確認: CALC の写像は追跡の 1 刻みと 1e-14 以内で一致、行列は厳密な運動方程式の積分と L⁵ で一致 (k64 は L³)、dν/dδ は追跡と 3e-6 (相対) 以内。
- 強い 6 極のある小さなリングの例: ASTRID2 (0.58 GeV、周長 45.7 m。6 極は L = 0.15 m・0.075 m、K2 = −11.7・8.7) では、k64 の CALC の dν/dδ が、微小振幅の追跡と x で −0.028、y で −0.040 違う (δ = ±2% のチューンの差 (3.5e-4〜1.6e-3) の、δ に比例する部分)。要素ごとの CALC の行列と追跡のヤコビアンの差は、δ = 2% で 6 極 1 台あたり 1e-4。v2 では 3e-6 以下になり、δ に比例する差が消える。k64 の CALC の値は、受け取ったままの K64 の gs と 2e-7 以内で同じ。残る δ² の差は B345。
- 対象外・試験: MULT (`tmulke` の分割) と BEND の 6 極成分は対象外。試験 `test_v250_calc_thick_sext_4th.py`・`test_v250_chromaticity_bend.py`。

### B330 CAVI の端の収束・端のエネルギー変化に 1/β が無い

- 現象: CAVI の端の収束・端のエネルギー変化に 1/β が無い。
- 原因: `tcavfrin` (`tcav.f:219`。CALC・Emittance は `tcave.f` の `tcavfrie`) は Δ(p_x/p0) = x·v/(2 L p0)·(sin(ωt − dphis) + s0)、端のエネルギー変化 −ω·p0·vf·(x² + y²)/2·cos(…) で、粒子の速度 β = p/h の因子を持たない。軸の近くの Maxwell の場 (E_r = −(r/2)∂_zE_z、B_θ = (r/2c²)∂_tE_z、E_z の r² の項) の中の電子のローレンツ力の数値積分 (DOP853、端の幅 1e-5 m) では、端を通る間 ∫F_r dt = ∫F_r ds/(βc) で Δp_x/p0 = x·v/(2 L p0 β)·(…)、エネルギー変化も 1/β。
- 数値積分との比: 追跡 / 数値積分の比は k64 が 0.6 MeV/c (β = 0.761) で 0.754〜0.760、2 MeV/c (β = 0.969) で 0.962〜0.968、エネルギー変化の x² の項は 0.762・0.970 (β 倍)。δ ≠ 0 の粒子は設計の β でなく粒子の β に追随 (0.6 MeV/c、δ = −0.05〜+0.15 で 0.7372〜0.7953)。
- gs での確認: L = 1e-4 m・VOLT = 10 V・FREQ = 500 MHz・PHI = 0.3 の CAVI 1 要素の TrackParticles の端の px (FRINGE = 1 と DISFRIN = 1 の差、x = 1e-5) は、x·v·sin(PHI)/(2 L p0) と 3 GeV/c・2 MeV/c・0.6 MeV/c の全部で比 1.000000 (1/β が入っていない)。k64 の追跡と 12 桁一致。3 GeV/c では 1/β − 1 = 1.5e-8 で見えない。
- 効く条件: 入口と出口の端が同じ位相なら打ち消し合うので、効くのは端 1 つ (FRINGE = 1 か 2)・粒子ごとに入口と出口で位相が違う場合 (δ ≠ 0 や z ≠ 0 の ωL/β の分)。
- pysad での扱い: **v2 は直した** (`track6._tcavfrin`・`track6n.tcavfrin1`・`emit6d._tcavfrie_map`・`trptacc._cavfrie_piece`。粒子の β = p/h の 1/β を kick とエネルギー変化にかけ、H_f ∝ 1/β(E) の整合の時間のずれ −(x² + y²)κ0/(2p³) を入れる)。k64 は K64 のまま (gs と同じ)。試験 `test_v250_cavi_edge_beta.py`。

### B331 ANGLE ≠ 0 の MULT で、FB1・FB2 による長さ L' の補正が二重に入る

- 現象: ANGLE ≠ 0 の MULT で、FB1・FB2 による長さ L' の補正が二重に入る。
- 原因: K64 は L' = L − ((φ FB1)² + (φ FB2)²)/(48 L)·sin(w/2)/sin(φ/2) を `tffs.f:1368` で `p_L_MULT` に入れる (BEND は `tffs.f:1282` で 1 回だけ) が、`tmulta.f:82-90` が受け取った al (すでに L') からスライス長 `aln = al/ndiv` をもう一度同じ式で引く (`tmulta.f:327-333` の CALC `tmultae` も同じ式)。
- gs での確認: 3 GeV/c、L = 1 m、ANGLE = 0.3、E1 = 0.5、E2 = 0.3、F1 (FB1 = FB2) = 0.5、FRINGE = 3 の BEND と MULT の TrackParticles (x・px・y・py・δ = 1e-2 の 5 粒子) は x で 2.78e-7、z で 2.46e-8 違う (ANGLE = 0.1・F1 = 0.2 でも δ = 1e-3 の x が 8.32e-10 違い、これは二重の分の L の短縮 1.67e-5 m × dispersion の予想 8.3e-10 と一致)。MULT の L を二重の補正の分だけ先に伸ばした (L − c(L) − c(L − c(L)) = BEND の L'、L = 1.00018814134845) MULT は、gs の BEND と全成分で差 0 (ビット単位) で一致する。ヘルプの L' の式 (BEND の F1) を 1 回とすれば MULT も 1 回。F1 なし (FB = 0) の MULT は BEND と差 0。pysad の k64 は gs と 1e-15 以内で一致 (BEND・MULT・伸ばした MULT)。
- 関連 (仕様の違い・別の誤り): BEND と MULT の FRINGE = 1・2 の x の食い違い (3e-5 級) は誤りではなく仕様の違い (BEND の FRINGE ≠ 0 は F1 を両端に、MULT の FRINGE = 1・2 は片側。`tffs.f:1263-1277`・`1346-1364`。対にすれば差は B331 の分だけ)。K1 ≠ 0 の y の食い違いは別の誤り (B340)。
- 影響: FB1・FB2 ≠ 0 かつ FRINGE = 1・2・3 の ANGLE ≠ 0 の MULT の追跡 (本体が二重に短くなり、x・z が F1 = 0.5・φ = 0.3 で 3e-7・2e-8、分散のある粒子で効く)。
- pysad での扱い: **v2 は直した** (`multa.k_multa` の 2 回目の補正を `b2` で省く。MULT が BEND と全桁一致)。k64 は K64 のまま (gs と同じ)。CALC・Emittance[] の ANGLE ≠ 0 の MULT の FB1/FB2 は `multae.py` に実装済み (docs/31 §2。試験 `test_mult_angle_fb.py`)。試験 `test_v250_mult_angle_fb_double.py`。

### B332 CAVI の端 (tcavfrin) が q = p_x/p を再スケールしない

- 現象: CAVI の端 (`tcavfrin`) が、端のエネルギー変化で p を変えるのに q = p_x/p を再スケールしない。
- 原因: `tcav.f:218-247` の `tcavfrin` は dh で `g(i)` (δ)・z・dv を更新するが、`px`・`py` (q = p/p の横成分、正準運動量 p_x が保存量) に p1r/p2r をかけない (本体の `tcav.f` do 20 と `ttcav` は `px = px*p1r/p2r` とする)。端付きの空洞 (FRINGE ≥ 0、DISFRIN = 0) の追跡写像が、dh の x² の項 ∝ x·q·ω·p0·v_f のぶんシンプレクティックでない。
- gs での確認: CAVI (L = 0.1 m、VOLT = 1e5 V、500 MHz、PHI = 0.5、FRINGE = 1) の TrackParticles の 13 点 (点 (x, px, y, py, z, δ) = (1e-3, 1e-2, −5e-4, 5e-3, −0.02, 0.01) と各成分 ±1e-6) から作った 6×6 ヤコビアンの |JᵀSJ − S| は、gs で 3 GeV/c が 1.30e-8、0.6 MeV/c が 8.09e-5 (pysad の k64 は 13 点の追跡が gs と全桁一致)。q の再スケールを入れた v2 は 0.6 MeV/c で 5.8e-8、3 GeV/c で 4e-10 以下 (中心差分の丸め) に下がる (0.6 MeV/c・L = 1 mm・VOLT = 1 kV・x = 3 mm・δ = 0.03 の端 1 つでは k64 6.0e-5 対 v2 1.7e-6。B330 の時間のずれを除くと v2 は 6.9e-4)。端なし (DISFRIN = 1) は変わらない。
- 補足: q と p の関係: 本体・TCAVI と同じ規則 (正準運動量を保つ) に揃えるだけで、符号・係数の導出に依らない。
- 場所: tcav.f `tcavfrin`・(CALC の `tcavfrie` は px を p0 規格化で持つので該当しない)。
- 影響: 端付き CAVI の追跡の δ・px の高次 (欠陥は x·q の積で 0.6 MeV/c・x = 1 mm・px = 1e-2 で 8e-5)。リングの空洞 (3 GeV/c) では 1e-8。
- pysad での扱い: **v2 は直した** (`track6._tcavfrin`・`track6n.tcavfrin1` で dh のあと `px *= p1r/p2r`、`py` も)。k64 は K64 のまま (gs と同じ)。試験 `test_v250_cavi_edge_symplectic.py`。

### B333 SOL 領域内の QUAD の ΔH の運動量の回転が、更新後の px を py の更新に使う

- 現象: SOL 領域内の QUAD (`tsolqu`・`tsolqum`) の ΔH の運動量の回転が、更新後の px を py の更新に使う。
- 原因: `tsolqu.f:122-123` (`tsolqum` の `:302-303` も同じ) は `pxi = a22*pxi + a24*py(i)` のあとに `pyi = -a24*pxi + a22*py(i)` と書き、2 行目の pxi は更新後の値。正しい回転は py' = −a24·px_old + a22·py で、K64 の写像は行列式 a22² = cos²(wℓ) (w = bz(−dpz)/(1+dpz)、ℓ = スライスの長さ) となり、運動量の面積が縮む (シンプレクティックでない)。位置 x・y の更新は正しい。
- gs での確認: 3 GeV/c、SOL (BZ = 13 T、bz = 1.3 /m、BOUND = 1) + QUAD (L = 0.4 m、K1 = 0.36 /m²) + SOL の TrackParticles の 13 点 (±1e-6) の中心差分ヤコビアンの 4×4 ブロック (x, px, y, py) の |JᵀSJ − S| は、点 (1e-3, 0.05, −5e-4, 0.02) で 1.54e-7、(1e-3, 0.1, −5e-4, 0.05) で 3.39e-6、det J − 1 は −1.50e-7、−3.23e-6 (回転の角 θ = wℓ の θ² の和 3.0e-6 の見積りと同じ大きさ)。k64 の追跡は gs と全桁一致。v2 は 4×4 の欠陥が 4e-10 以下 (中心差分の丸め)、det J − 1 が −6e-11・−5e-10 に下がる。
- 残る欠陥: (y, δ)・(x, δ) の欠陥 (px = 0.1 で 7.7e-6・1.7e-6) は v2 でも残る (別の原因。z の更新の近似などと思われる。未調査)。小さな傾き (px ~ 3e-3) では θ² ~ 1e-11 で見えない。
- 影響: SOL 領域内の QUAD (bz ≠ 0、MULT の K1 も) の追跡の傾きが大きい粒子 (px = 0.1・bz = 1.3 /m・ℓ = 0.4 m で運動量の面積が 3e-6 縮む。bz = 10 /m では 9e-5)。
- pysad での扱い: **v2 は直した** (`track6._tsolqu`・`track6n_ext.tz_step1` (引数 `v2f`。`tsolqu_bz_all` が `rs[1]` から渡す。`solemit` の Emittance[] の写像も同じ) で pyi を更新前の pxi で計算)。k64 は K64 のまま (gs と同じ)。試験 `test_v250_sol_quad_rotation.py`。

### B334 UND の z の更新に −dv·L が無い

- 現象: UND の z の更新に −dv·L が無い。
- 原因: K64 `undulator.f:109` の z の更新は −(fgx² + fgy²)·dpds²/(2 ds) (横の運動の経路の長さ) だけで、速度の差による −dv·ds の項が無い (DRIFT の `tdrift` は `z += dpz·al1 − dv·al` で持つ)。磁場を与えない UND (`B0X`・`B0Y` が 0) は DRIFT と同じはずだが、δ ≠ 0 の粒子の z が dv·L だけ違う (R56 = L/γ² が欠ける)。
- gs での確認: UND (L = 1 m、KX = 0.1、QY = 0.2、POLE = 10、SLICE = 4、PHI = 30) と DRIFT (L = 1 m) の TrackParticles の 5 粒子 (δ = 1e-3・1e-3・1e-2・−1e-2・0) の z の差 (UND − DRIFT) は、3 GeV/c で −2.90e-11・−2.90e-11・−2.86e-10・+2.95e-10・0、10 MeV/c で −2.60e-6・−2.60e-6・−2.57e-5・+2.64e-5・0 (= dv·L。自由飛行の式 L(h0/p0 − h/p) の符号を変えたものと相対 2e-3 以内で一致)。k64 の追跡は gs と全桁一致。v2 は UND の z が DRIFT と 1e-14 以内で一致する。ビームのエネルギーが低いほど大きい (10 MeV/c・δ = 1e-2 で 2.6e-5 m)。
- 補足: 意図的かどうかは K64 のコメントに無い (UND は磁場なしでは何もしない DRIFT とみなすのが自然)。
- pysad での扱い: **v2 は直した** (`und.k_und`・`und.k_und_field` の最後に `z −= dv·L` (引数 `b2`)。放射つきの python 版は刻みごとに −dv·ds)。k64 は K64 のまま (gs と同じ)。試験 `test_v250_und_dv.py`。

### B335 ビームストラールングの光子エネルギーの逆引き表の累積が矩形則

- 現象: ビームストラールングの光子エネルギーの逆引き表の累積が矩形則で、soft な裾を捨てて規格化する。
- 原因: `bbstrhl.f` の `mkbesseltab` は、光子数のスペクトル dN/dξ ∝ Sw(ξ) = ∫_ξ^∞ K_{5/3} (Sw は Simpson で正確) の累積 SwI を、格子 ξ_i = 1.1^40/1.02^i で `SwI(i) = SwI(i−1) + Sw(i)·(x0 − x)` (区間の下端 ξ_i の Sw = 矩形則。Sw は ξ の減少関数なので各区間で過大) と作り、最後に `SwI(lbtab)` で規格化する (ξ_min = 1.1e-7 より下の裾 = 全体の 0.6% を捨てる)。乱数 u を ln ξ の線形補間で ξ に直す (`bbstrhl.f:394-410`)。
- 誤差の大きさ: 表から (線形補間込みで区間ごとに厳密に積分して) 求めた u 一様のモーメントは、理論値 ⟨ξ⟩ = 0.307920、⟨ξ²⟩ = 0.407407 (scipy の K_{5/3} の数値積分) に対し K64 の表が +1.601%・+2.617%。累積を台形則にすると +0.62%・+0.65%、残りの +0.6% は捨てた裾による規格化 (厳密な CDF を格子の点で使っても +0.60%・+0.61%)。
- gs での確認: BEAMBEAM (BSTRL = 1、1.7 GeV、4000 粒子 × 7 周) の PhotonList の 422 個の光子のエネルギーが pysad の k64 (K64 の表の再実装) と相対 1.6e-7 以内で一致する (表が gs と同じ)。表の誤差は光子エネルギーの平均を +1.6%、2 次モーメント (量子励起) を +2.6% 大きくする (BSTRL の平均エネルギー損失 +1.6%、エネルギー広がりの二乗 +2.6%)。
- pysad での扱い: **v2 は直した** (`beambeam._besseltab_v2`: 台形則 + 小 x の漸近形 3·ξ_min·Sw(ξ_min) の裾を全体に入れる。SwI(1000) = 0.994、u がそれより大きい光子は ξ → 0。+0.016%・+0.046%)。k64 は K64 のまま (gs と同じ)。試験 `test_v250_bstrl_table.py`。

### B336 tradke のスピンの回転ベクトルの z 成分の微分 dbtz が pr で割る

- 現象: `tradke` のスピンの回転ベクトルの z 成分の微分 `dbtz` が pr² でなく pr で割る。
- 原因: `photons.f:1537-1550` で btx = xpx/pr² − blx、bty = xpy/pr² − bly、btz = xpzb/pr² − blz だが、微分は dbtx = dxpx/pr² − dblx (δ の列に −2·xpx/pr³)、dbty も同じ、dbtz = dxpzb/pr − dblz (δ の列に −2·xpzb/pr³)。z 成分だけ pr で割るのは自分の btz の微分として不整合 (誤植)。δ ≠ 0 の軌道 (pr ≠ 1) で、Emittance[] (POL) のスピン軌道結合 D = srot(:,4:9) の z の行 (縦の歳差) が δ に比例して誤る。
- 独立な基準との比較: 独立な基準 (追跡のスピン回転の中心差分から作る D) と比べた最大値の相対誤差: 3 GeV/c、K1 = 0 の矩形の偏向磁石 (15°、L = 1.2 m)・軌道 (x, px, y, py) = (8e-3, 1e-3, 6e-3, −1e-3) の周りで、δ = 0.05 で pr で割る式 13.2%・pr² で割る式 1.20%、δ = 0.10 で 26.9% 対 2.24%。K1 = 0.3 の偏向磁石は δ = 0.05 で 6.3% 対 0.18%、δ = 0.10 で 12.4% 対 0.15%。δ = 0 は同じ (0.8%、0.24%)。四極は δ に依らず 0.2%。TrackParticles のスピン追跡 (別のコード) には影響しない。
- gs での確認: **gs では確認できない**: K64 の Polarization は NaN (B55) で、srot の微分列 (4:9) は Emittance[] の他の出力 (SpinPrecessionMatrix は srot(:,1:3)) に出ない。pysad の k64 は誤植をそのまま写している。
- pysad での扱い: **v2 は直した** (`spin.tradke_spin` の `dbtz = dxpzb/pr² − dblz`。`spin.DBTZ_PR2` で戻せる)。k64 は K64 のまま。試験 `test_v250_spin_dbtz.py`。

### B337 tsolrot の傾いた枝で、位置・運動量の更新の dcosphi の符号が逆

- 現象: `tsolrot` の傾いた枝 (SOL 領域内の MULT・QUAD の CHI1・CHI2・DZ、Bz ≠ 0) で、位置・運動量の更新の dcosphi の符号が面の条件の式と逆。
- 原因: `tsol.f:83-100` は `xsincos` の dcosphi = cos θ − 1 を、面の条件 `s = plz*xsinphi + pz0*sinphi - pbz*dcosphi` では + pbz (1 − cos θ) の正しい符号で使い、更新 `x += (plx*phi + ptx*sinphi + pbx*dcosphi)*alb`・`px -= ptx*dcosphi + pbx*sinphi ...` では 1 − cos θ の想定の符号 (古い `dcosphi = 2 sin²(θ/2)` の名残とみられる) で使う。同じらせん運動 u(θ) = u_l + u_t cos θ + u_b sin θ の式の中で符号が逆。
- 独立な基準 (長さ 0 の傾いた要素は恒等写像): 入口 (`ent`) と出口の写像を numpy に写して合成すると、更新を Fortran のまま (cos − 1) にしたものは恒等から 2.2e-7・3.9e-7・1.4e-6・6.5e-6 (px 最大 0.05 の 4 粒子) ずれ、更新の符号を反転したものは 1e-17 で恒等。
- gs での確認: 3 GeV/c、SOL (BZ = 13 T、bz = 1.3 /m) → MULT (L = 0、K2 = 1e-9、CHI1 = 0.03、CHI2 = −0.02、DZ = 0.01) → SOL (BZ = 0) の TrackParticles は入力に戻らず、同じ 2.2e-7・3.9e-7・1.4e-6・6.5e-6 (numpy の as と 3% 以内) ずれる (傾きなしは 5e-16〜6e-15 で戻る)。ずれの大きさは θ² p_t の程度。
- 補足: K64 自身の誤りで、pysad の翻訳の誤りではない。
- MULT の CHI1・CHI2 の符号 (誤りではない): gs の MULT (L = 1 m、K1 = 0.3) の軸上の粒子の出口は CHI1 = +0.05 で x = +1.1939e-3・px = −1.8396e-4、CHI2 = +0.05 で y = −1.3064e-3・py = −1.9141e-4 (符号を変えると反転)。ヘルプの R₁・R₂ (3×3 の式) が与える軸の向き (R の 3 行目: CHI1 で (−sin χ1, 0, cos χ1)、CHI2 で (0, −sin χ2, cos χ2)) の周りの厚い四極の ODE の 1.1954e-3・−1.8393e-4・−1.3080e-3・−1.9144e-4 と 0.13% 以内で一致 (`tmulti` が −chi を `tsolrot` に渡すのは内部の規約)。
- pysad での扱い: **v2 は直した** (領域内の傾いた MULT を実装し、入口の更新の dcosphi の符号を `tdrift` と同じにした。入口 + 出口が L=0 で恒等 1e-17)。k64 は K64 のまま (gs と同じ。docs/28 §2、docs/17 §5.4)。試験 `test_v250_tsolrot_tilt.py`。

### B340 K1 ≠ 0・ANGLE ≠ 0 の MULT で、FB1・FB2 の端が MULT の途中にも入る

- 現象: K1 ≠ 0・ANGLE ≠ 0 の MULT で、FB1・FB2 の端 (線形のフリンジ) が MULT の途中にも入る。
- 原因: `tmulta.f` は MULT を半スライス (入口。fb1・fb2・mfr = -1)・中間のスライス・半スライス (出口。fb1・fb2・mfr = -2) の `tbend` の列で作る。K1 = 0 の `tbend` は mfr で fb を選ぶ (`tbend.f:400,415`) が、K1 ≠ 0 は `tbendi` に行き (`tbend.f:595`)、`tbendi.f:73,159` は mfr を見ずに fb1 を入口に・fb2 を出口に入れる。このため、MULT の前半の終わり (FB2) と後半の始め (FB1) にも端のキック (x の dp 依存・y の立方の項・z) が入る。
- gs での確認: 3 GeV/c、L = 1 m、ANGLE = 0.3、K1 = 0.3、E1 = 0.5、E2 = 0.3、F1 (FB1 = FB2) = 0.5、NORAD・NORFSW の TrackParticles (7 粒子)。F1 = 0 では BEND と MULT は 2.2e-11 で一致。F1 ≠ 0 では両端 (BEND FRINGE = 3・MULT FRINGE = 3) で最大 1.41e-4 (y・py)、入口のみ (BEND -1・MULT 1)・出口のみ (BEND -2・MULT 2) で各 7.0e-5 (途中の余計な端 1 つぶん) 違う。E1・E2 の有無、DISFRIN の 0・1 によらず同じ大きさ (1.4〜1.5e-4)。pysad の k64 は BEND・MULT とも gs と 1e-15 以内。
- 場所: tmulta.f:148,236 (tbend への fb1・fb2 の渡し方)・tbend.f:595・tbendi.f:73,159。
- 影響: ANGLE ≠ 0・K1 ≠ 0・FB1・FB2 ≠ 0 (F1 の端) の MULT の追跡 (端の強さは F1 = 0.5・φ = 0.3 で y が 7e-5 級)。
- 確度の根拠: 確定 (gs。v2 の修正後に MULT が gs の BEND と一致する (1e-13 で BEND と同じ) ことを確認)。
- pysad での扱い: **v2 は直した** (`multa.k_multa` が前半に fb2、後半に fb1 を渡さない。v2 の MULT は BEND と 1e-12 以内)。k64 は K64 のまま (gs と同じ)。
- 限界: RAD ON の `tbendi` の first・last の扱い、CALC `tmultae` → `tbende` は未確認。
- 試験: `test_v250_mult_k1_fringe.py`。

### B341 Polarization の側帯の和が、減衰の弱いリングで打ち切られる (pysad 自身の誤り)

- 現象: pysad 自身の誤り (K64 のバグではない): Polarization の側帯の和 (`spin.sideband_depolarization`) が、放射減衰の弱いリングで kmax = 3e5 周で打ち切られ、打ち切りの残りの位相でチューンの 1e-6 の変化に P が数 % 動く。
- 原因: 和 Σ e^{-iμk} G M^k u は K = min(kmax, ln tol / ln|λ|max) 項で切る。ASTRID2 (0.58 GeV) は |λ|max = 0.9999927 (減衰時間 1.4e5 周) で tol = 1e-7 に 2.2e6 周が要るのに kmax = 3e5 で切れ、残り e^{-K/τ} ≈ 0.1 の位相 e^{-iμK}λ^K が 1e-6 のチューンの変化で回る。変調なしの線形の和が厳密値 (1.4274e-12) から +6.4%、B326 の前の 6 極の線形化では +1.3% ずれた。B326 (CALC の厚い 6 極を 4 次にする) が傾いた MPW (ROTATE = 0.3) の P_eq/P_dk − 1 を −1.16% → −1.94% に広げて見えたのはこれで、B326 の物理ではない (B326 が 6 極の線形化を 1e-5 動かしただけ)。
- 場所: pysad/spin.py (`sideband_depolarization`・`slim_depolarization`)。
- 影響: v2 の Polarization (SIDEBAND ON、既定) で、|λ|max が 1 に近い (減衰が弱い) リング: 傾いた MPW の ASTRID2 は脱偏極率が 0.2080 → 0.2176 (緩和率の比) に動いた。収束させた和 (kmax = 2.5e6) は変調あり/なし = 1.0002 (側帯の効果は 0.02%)。
- 重要度: 中 (P が 1% 動く。K > CHROM_KMAX では色収差の項は元々切る)。
- 確度の根拠: 確定 (kmax = 1e5〜2.5e6 で和を収束させ、厳密な線形の脱偏極率 1.4274e-12 に一致 (6 桁)。模型のリングでも再現)。
- pysad での扱い: **v2 で修正**: 打ち切られたとき同じ K・同じ試料の線形の和 (`rate_lin_sameK`・`spread_lin_sameK`) を返し、脱偏極率・n の広がりは「変調あり − 変調なし (同じ K)」の差だけを厳密な線形の値に足す。補正後 P_eq/P_dk − 1 は B326 後 −0.87%・B326 の前 −0.95%。
- 限界: 打ち切りの残りは変調の有無で完全には打ち消さない (kmax = 3e5 で脱偏極率の 0.4%)。収束は K を増やせば (計算が K に比例して重い)。
- 試験: `test_v250_sideband_truncation.py`。

### B342 端の縦磁場 ψ の歳差を本体の回転と 1 回で回す (B137 の原因)

- 現象: 端の縦磁場 ψ の歳差を本体の回転と 1 回で回す (B137 の原因の特定)。
- 原因: K64 の追跡 (tbend の bsi → tradk の sprot)・Emittance[] (tbende の bsir0 → tradke) は、BEND の入口の ψ (+y/ρ) を最初の刻みの、出口の ψ (−y/ρ) を最後の刻みの 回転ベクトル (B⊥ + B∥) に足して 1 回で回す。入口の端は物理的には刻みの本体の前の瞬間的な回転、出口の端は後の瞬間的な回転で、回転は非可換なので、1 刻みの偏向角 θ_n に比例する誤差 (ψ θ_n の 1 次) が残る。BEND を断片 (要素) に切ると、隣り合う断片の出口の −ψ と入口の +ψ が互いに打ち消さず、断片の数に応じて D が動く。
- 影響: B137 の項。BEND 1 本を 2・8・24 本に切ったときの R (y = 3 mm・py = 1e-3) の差は K64 の足し方で 4e-6・3e-5・7e-5、v2 は 2e-9・5e-9・2e-8。
- 確度の根拠: 確定 (Maxwell 場の基準 `_spin_maxwell_indep.maxwell_R` に y0 を足して D の y の列を比べた)。
- pysad での扱い: **v2 で修正**: 入口の ψ を最初の刻みの本体の前に、出口の ψ を最後の刻みの本体の後に、運動量の向きの成分に (1+a)・垂直な成分に (1+aγ) の独立な回転として掛ける (追跡 `track6._sprot_edge`、Emittance[] `spin._edge_rot` (srot の D の列の微分も)。BEND K1=0・K1≠0)。QUAD・MULT・SOL の端の ψ は同じ型の誤りがあり得るが未確認で未対応。k64 は K64 のまま。
- 切り替え: `compat.set_spin_edge_split(False)`・`PYSAD_SPIN_EDGE_SPLIT=0` (v2 かつ B165 が有効なときだけ効く)。
- 試験: `test_v250_spin_edge_split.py`。

### B343 Emittance[] の BEND の出口のフリンジ F1 の断片の放射

- 現象: フリンジ F1 のある BEND (K1 = 0) で、Emittance[]・EMIT の放射損失 U0 が小さい。24 台の偏向磁石のリング (3 GeV、L = 1 m、ANGLE = π/24) で、F1 = 0.1 のとき 438764.6 eV、F1 = 0.2 のとき 408554.2 eV。線形の立ち上がりの式 U0 ∝ L − F1/3 は 453347・437714 eV。
- 原因: K64 は、F1 の立ち上がり 1 つを、長さ (F1/2)·rbl と (F1/2)·rbh の 2 つの断片 (rbh = 1/2 + 1/√12、rbl = 1/(6 rbh)) に置き換え、それぞれに放射の長さ F1/2 で放射させる。rbl + rbh = 1、rbl² + rbh² = 2/3、rbl³ + rbh³ = 1/2 なので、線形の立ち上がりの ∫g ds = F1/2、∫g² ds = F1/3、∫g³ ds = F1/4 が再現される。入口と、K1 ≠ 0 の分岐はこのとおりだが、K1 = 0 の分岐の出口は、2 つの断片を放射なし (`tbendef1` の `enarad = .false.`) で通し、最後の放射の呼び出しが 2 つめの断片 (rbl) の角だけを使う。1 つめの断片の放射 (∫g² の rbh²·F1/2 = 0.311 F1) が落ちる。
- 影響: U0 が、出口のフリンジ 1 つにつき 0.311·F1/L の割合で小さくなる (上の例は 1 − F1 + F1/3 + rbl²·F1/2 = 1 − 0.644 F1 で、3e-5 まで合う)。エネルギー幅 σE の減りも足りない (同じリングで、F1 = 0.2 のとき 9.209e-4。式は 9.067e-4)。入口だけのフリンジ (FRINGE = −1) は正しい。
- 確度の根拠: 確定。(1) 線形の立ち上がりの式。(2) K64 の中の不整合: 同じ BEND に K1 = 1e-9 を付けると別の分岐を通り、U0 が 453344.0 eV になる (K1 = 0 は 438764.6。3% 跳ぶ)。(3) K64 自身の追跡 (RAD) の損失は、式のとおり (1 − F1/3L) 倍。
- pysad での扱い: **v2 で修正** (`emit6d._tbende_core`: 出口の 1 つめの断片も放射する)。v2 の U0 は、FRINGE = 3・1・−1・−2、FB1・FB2 つき、端の角つきで、式と 1e-5。σE は、I3/(Jz I2) の比 (Jz は縦の減衰率から) と 2e-5。k64 モードは K64 のまま (U0 が gs と同じ)。
- 試験: `test_v2_bend_f1_emit_radiation.py`。導出と数値は物理ガイド 13 章 §4.7。main trunk はこの項が正しい ([39_k64_vs_main_trunk.md](39_k64_vs_main_trunk.md) §3.3)。
- 限界: ANGLE = 0 の BEND (`tsteee`)・ANGLE つきの MULT の F1 の放射は、同じ比較をしていない。

### B344 追跡の QUAD の線形フリンジ F1 の放射

- 現象: FRINGE・F1 つきの QUAD の追跡 (RAD) の放射損失が、F1 なしのときとほぼ同じで、勾配が端を中心に幅 F1 で線形に立ち上がる模型より大きい (L = 0.4 m、K1 = 0.8、F1 = 0.1、3 粒子で 1.088〜1.094 倍。一様な振幅なら (L − F1/3)/L の逆数 1.091 に当たる)。
- 原因 (読み): K64 の `tquad.f` は、入口・出口の線形フリンジの写像のあとに放射の呼び出し `tradk` を置くが、長さの引数にフリンジの係数 f1in = −|K·F1²|/24 (長さではない) を渡している。本体の放射は硬い端の長さ L で計算するので、立ち上がりの分 (端 1 つにつき F1/6) の減りが入らない。
- 確度の根拠: 推定。硬い端の QUAD では、追跡の損失は軌道に沿った古典放射の積分と 0.03% (v2)・0.1% (k64) で合う。F1 の場の形 (線形の立ち上がり) は、BEND の追跡が式に合うことと、四極の線形フリンジの F1 の定義からの読み。
- Emittance[] の経路も同じ: QUAD 1 台 (L = 0.4 m、K1 = 0.8、3 GeV。入口 x = 5 mm、y = 3 mm) の放射損失 Δδ を、追跡 (RAD ON・NOFLUC) と Emittance[]・CALC6D の経路 (`calc6d._turn`、RADCOD) で比べると、F1 = 0・0.05・0.1・0.2 m のどれでも 0.2% 以内で同じ (v2・k64 とも)。F1 = 0 に対する比は、追跡が 0.9998・0.9991・0.9962、Emittance[] の経路が 0.9998・0.9994・0.9975 で、線形の立ち上がりの式 1 − F1/(3L) = 0.958・0.917・0.833 のような減りは、どちらにも無い (`physics_guide/scripts/rad_06_quad_f1_tracking_vs_emit.py`)。つまり、K64 の中では追跡と Emittance[] は整合していて、両方が同じ向きに模型と違う。
- pysad での扱い: **未修正** (両モードとも K64 と同じ値)。直すには、追跡 (Python と numba のカーネル)・Emittance[]・MULT の F1・光子の記録の位置を、同じ模型でそろえて変える必要がある。効くのは、QUAD の中を軌道がずれて通るときの放射だけ (設計軌道では QUAD は放射しない)。
- 数値: 物理ガイド 13 章 §4.7 の表 (`rad_04_fringe_f1_ramp.py` の (d))。main trunk は F1 による減りが入る ([39_k64_vs_main_trunk.md](39_k64_vs_main_trunk.md) §3.5)。

### B345 CALC・Emittance[] の K1 ≠ 0 の BEND に、両端の四極成分の非線形フリンジが無い

- 現象: 複合機能の偏向磁石 (ANGLE ≠ 0、K1 ≠ 0) のあるリングで、δ ≠ 0 の CALC のチューンが、微小振幅の追跡 (NAFF) のチューンと δ² に比例して違う。ASTRID2 (0.58 GeV、周長 45.7 m。偏向磁石 12 台: L = 0.85 m、30°、K1 L = −1.426) で、6 極の分 (B326) を除いた差は、δ = ±1% で (νx, νy) = (1.2e-5, 1.5e-4)、±2% で (4.9e-5, 6.2e-4)。δ = 0 の設計の光学には出ない。
- 原因: 追跡の `tbendi.f` は、K1 ≠ 0 の BEND の入口と出口で、四極の硬い端の非線形フリンジ `ttfrin` (nord = 4。入口 +K1、出口 −K1。条件は DISFRIN = 0、FRINGE > −4、入口は FRINGE ≠ 2、出口は FRINGE ≠ 1) を掛ける。CALC・Emittance[] の `tbende.f` は、これに当たるもの (QUAD の `tqfrie`) を呼ばない。フリンジは x0 = y0 = 0 では恒等写像だが、閉軌道が x0 ≠ 0 のとき、そのまわりの線形化は x 面で [[1 + a, 0], [−g, 1 − a]]、y 面で [[1 − a, 0], [−g, 1 + a]] (a = ±K1 x0²/(4L(1 + δ))、g = 2a px0/x0) になる。
- 確度の根拠: 確定。(1) 受け取ったままの K64 のソース (`tbendi.f` に `ttfrin` の呼び出しが 2 つ、`tbende.f` には無い)。(2) 要素ごとの比較: δ = 2% の閉軌道のまわりで、偏向磁石 1 台の CALC の 2×2 の行列と、追跡の写像の差分のヤコビアンが 9e-5 (x)・4e-5 (y) 違い、差は δ² に比例 (δ = 0.5%・1%・2% で 4.0e-6・1.6e-5・6.5e-5)。(3) 偏向磁石 1 台の CALC の写像は、同じ磁場の定義 (docs/29 A59) の運動方程式の独立な数値積分 (フリンジなし) と 1e-10 で合い、追跡から `ttfrin` の 2 回を除いた写像も同じ値になる。違いは端のフリンジの有無だけ。(4) 解析式 Δνx = Σ (a/2π)(βx px0/x0 − αx)、Δνy = Σ (a/2π)(βy px0/x0 + αy) が、追跡と CALC の差を、垂直で 1〜2%、水平で 3〜8% (絶対値で 4e-6 以下) で再現する (物理ガイド 12 章 §7 の (12.12b))。(5) k64 モードの CALC の値は、受け取ったままの K64 の gs の CALC (`DP0` = ±0.02 の `Twiss["NX"・"NY", "$$$"]`) と 2e-7 以内で同じ。(6) 大きなリング A (3 GeV、周長 603.1 m、3563 要素。K1 ≠ 0 の偏向磁石 160 台) でも同じ形になる: δ = +2% の CALC − 追跡 (νx, νy) は、k64 が (−7.3e-5, −6.6e-5)、フリンジを入れない v2 が (−8.3e-6, −2.6e-5)、v2 が (4.7e-7, 1.1e-7)。 (7) 端の角つきの K1 ≠ 0 の BEND 1 台 (端の角 0.25・0.5 × ANGLE、K1 = −0.05・0.3、軌道のずれ 1〜3 mm) で、ローレンツ力を積分した硬い端の厳密な写像の前後に同じフリンジを掛けたものが、追跡と 1e-9、v2 の CALC と 3e-10 で合う (`test_v2_P2_rad.py`。フリンジを掛けないと、K1 = 0.3・x = 3 mm で 7e-10 違う)。
- 影響: δ ≠ 0 (クロマティシティの 2 次、δ ごとの線形のチューン) と、COD のある閉軌道 (誤差つき) のまわりの CALC・Emittance[] の線形の光学。大きさは K1 x0²/(4L) で、軌道のずれが数 mm のとき行列の成分で 1e-5〜1e-4。設計軌道の光学・エミッタンスには出ない。乱数の誤差つきの KEK-LS (3 GeV、周長 570.7 m。補正なし、COD は x 1.3 mm・y 2.7 mm) では、CALC のチューンにこの項が 2e-4 効く (この項だけを切った v2 は、追跡のヤコビアンと (+2.1e-4, +2.9e-5) 違う。入れた v2 は (−2.5e-7, −4.2e-8))。
- pysad での扱い: **v2 で修正** (`compat.bend_k1_fringe_calc()`。`compat.set_bend_k1_fringe_calc(False)` で切って、修正の有無の差を測れる)。`lattice._bend_k1_fringe_bits` が追跡と同じ条件を旗 (8 = 入口、16 = 出口) にし、CALC の 3 つの経路 (numba の `elkern._bend_core`、Python の `lattice._bend_k1_cod_matrix`、Emittance[] の `emit6d._tbende_core`) が、QUAD と同じ `tqfrie` の写像と解析ヤコビアンを両端に掛ける。v2 の CALC のチューンは、δ = ±2% で追跡と (3e-7, 6e-6) で合う (偏向磁石 1 台の行列は 4e-7。残りは、追跡の端が薄い写像であること: B117)。k64 モードは K64 のまま。
- 試験: `test_v2_bend_k1_fringe_calc.py` (11 件: v2 の CALC と追跡のヤコビアンの一致 (FRINGE = 0・1・2、端の角つき、ANGLE つきの MULT)、k64 の値が gs と同じこと、旗の条件、3 つの経路の一致、設計の光学が変わらないこと、同じ Lattice で互換モードを切り替えたときの追従)。確認スクリプトと出力は `example/14_nonlinear_dynamics/frequency_map/rerun_20261203/` と `physics_guide/scripts/opt_06_bend_k1_fringe_tune.py`。
- 限界: 要素ごとの比較は ASTRID2 と、その偏向磁石に FRINGE・端の角を足した変形だけ (チューンの比較は大きなリング A でも行った)。F1 つき (FRINGE = 3) の K1 ≠ 0 の BEND には、これとは別の F1 の 2 乗に比例する差がある (B346。v2 で修正)。DISFRIN = 1 の BEND は、CALC が DISFRIN を見ない (B134) ので合わない。ANGLE ≠ 0・K1 ≠ 0 の MULT は、pysad では BEND と同じ本体を通るので同じ結果になる (ASTRID2 の偏向磁石を MULT に替えた変形で、v2 は 4e-7、k64 は 9e-5)。gs の MULT の CALC とは比べていない。SOL 領域内の BEND は比べていない。main trunk の扱いは調べていない。

### B346 CALC・Emittance[] の F1 つきの K1 ≠ 0 の BEND は、K1 を長さの補正の前の長さで配る

- 現象: フリンジ F1 つき (FRINGE ≠ 0) の複合機能の偏向磁石 (ANGLE ≠ 0、K1 ≠ 0) のあるリングで、設計軌道 (δ = 0) の CALC のチューンが、同じ gs の TrackParticles から出したチューンと合わない。ASTRID2 (0.58 GeV、周長 45.7 m) の偏向磁石 12 台 (L = 0.85 m、30°、K1 L = −1.426) に F1 と FRINGE = 3 を足した変形で、受け取ったままの K64 の gs (NORFSW・NORAD):

  | F1 [m] | gs の CALC (νx, νy の端数) | gs の TrackParticles の 1 周の差分のヤコビアンのトレースから | 差 |
  |---|---|---|---|
  | 0 (F1 なし) | 0.1799899、0.1401776 | 0.1799899、0.1401777 | 6e-8、9e-8 (差分の誤差) |
  | 0.05 | 0.1799371、0.0825076 | 0.1798980、0.0830949 | 3.9e-5、5.9e-4 |
  | 0.2 | 0.1793513、0.0937374 | 0.1785196、0.0864149 | 8.3e-4、7.3e-3 |

  (端数は 0〜0.5 に折り返した値。F1 = 0.2 の gs の `NY` は 1.9063。) 偏向磁石 1 台の CALC の行列と追跡のヤコビアンの差は、F1 = 0.05 で 7.1e-5、0.2 で 9.6e-4 (F1 の 2 乗に比例)。
- 原因: K64 は、F1 つきの BEND の軌道の長さを al = al0 − ((φ0·fb1)² + (φ0·fb2)²)/(48 al0)·sin((φ0 − e1 − e2)/2)/sin(φ0/2) に補正する (`alcorr`。al0 は入力の L)。追跡の `tbendi.f` は、断片 (放射があるときは本体 alc = al − f1r − f2r と F1 の領域の断片、無いときは al の等分) の長さの和が al で、断片ごとの積分した K1 を `akxn(n) = ak·alx(n)/al` で配るので、和は入力の K1 (= ak) になる。CALC・Emittance[] の `tbende.f` は、`rbc = 1 − fs/al0`・`alc = al·rbc`・`akx = ak·alx/al0` と、補正の前の al0 で割る。断片の長さの和は al·rbc + fs で al にならず、積分した K1 の和は ak·(al·rbc + fs)/al0 になる (上の偏向磁石で、F1 = 0.05・0.1・0.2 m のとき入力の K1 より 3.72e-5・1.40e-4・4.84e-4 だけ小さい。ΔK1L = 5.3e-5・2.0e-4・6.9e-4。導出と表は物理ガイド 05 章 §8)。
- 確度の根拠: 確定。(1) 上の表 (gs だけでの CALC と追跡の比較。F1 = 0 では合う)。(2) 受け取ったままのソースの 3 行。(3) pysad の k64 モードは、CALC も追跡も gs と同じ値 (CALC 2e-7、追跡 5e-7 以内) を出し、同じ差を再現する。(4) CALC の配り方を追跡と同じにすると (v2)、δ = 0 で偏向磁石 1 台の行列が追跡のヤコビアンと 4e-12、チューンが 3e-11 で合う。 (5) 放射 (Emittance[] の U0) でも整合する: 偏向磁石 24 台のリング (3 GeV、L = 1 m、F1 = 0.1 m、FRINGE = 3) で、K1 = 1e-9 を付けた BEND (K1 ≠ 0 の分岐) の U0 が、K1 = 0 の分岐 (角で配る。断片の角の和が ANGLE) の U0 と、v2 では 2.5e-7 で合う。K64 の配り方では、断片の角の和が ANGLE·al/al0 になり、1.4e-5 小さい (gs の値 453344.04 eV。v2 は 453350.18 eV)。
- 影響: フリンジ F1 を FRINGE ≠ 0 で効かせた複合機能の偏向磁石の、CALC・Emittance[] の設計の光学。F1 の 2 乗と K1 L に比例する。F1 = 0 または FRINGE = 0、K1 = 0 の BEND には出ない。
- pysad での扱い: **v2 で修正** (`emit6d._tbende_core` の K1 ≠ 0 の分岐: 本体の長さを al − f1r − f2r、K1 と角の配り方を al で割る)。v2 の CALC のチューンは、gs の TrackParticles から出したチューンと 5e-7 以内。k64 モードは K64 のまま (gs の CALC と同じ値)。F1 つきの K1 ≠ 0 の BEND は Python の経路だけを通る (numba の核は F1 = 0 のときだけ)。
- 試験: `test_v2_bend_k1_fringe_calc.py` (B346 の 3 件: v2 の一致、k64 が gs と同じこと、FRINGE = 0 では変わらないこと)。
- 限界: 確認は ASTRID2 の偏向磁石に F1 を足した変形だけ (実在の値ではない)。v2 でも、δ = 2% では F1 = 0.2 m のとき行列の成分で 7e-6、チューンで 2e-5 の差が残る (F1 = 0.05 m では 4e-7。原因は未確認)。K1 = 0 の分岐 (角で配る) は変えていない。放射つきは U0 だけを比べた (上の (5))。減衰・エミッタンスへの影響は比べていない。main trunk の扱いは調べていない。

### B347 追跡の FLUC の光子数のポアソン抽出の打ち切り

- 現象: RAD ON・FLUC ON の追跡で、放射の平均のエネルギー損失が、FLUC OFF (決定論的) の損失より小さい。受け取ったままの K64 の gs (0.58 GeV・周長 45.7 m のリング、NORFSW・RAD、設計軌道から 1 周): NOFLUC の Δδ = −1.06321451e-5、FLUC (20 万粒子) の平均 −1.05690961e-5。比 0.99407 ± 0.00053 (0.59% 小さい。11σ)。δ の分散は 6.397e-12 で、偏向磁石 12 台の励起の和 (Emittance[] の励起の行列から 6.467e-12) の 0.989 ± 0.003。
- 原因: `tdusrn` は、一様乱数 p を 1 つ引き、累積確率 P_n = Σ_{k≤n} e^{−N} N^k/k! が p 以上になるまで光子を 1 個ずつ足す (ポアソン分布の逆関数)。ただし、光子を足したあとに P_n > 0.9999 なら、p がまだ P_n より大きくても止める。出す光子数は min(n*, K) (n* = ポアソン分布の逆関数の値、K = P_K > 0.9999 となる最小の K ≥ 1) に切り詰められる。N < √(2·10⁻⁴) = 0.0141 では P_1 > 0.9999 なので K = 1 (1 刻みに最大 1 個)。
- 大きさ: K = 1 のとき、光子数の平均は 1 − e^{−N} = N (1 − N/2 + …)、1 刻みの損失の分散は N m₂ (1 − N (1/2 + m₁²/m₂)) (m₁ = 8/(15√3)、m₂ = 11/27、m₁²/m₂ = 0.2327)。不足は平均で N/2、分散で 0.733 N。K = 2 (N < 0.084) では平均の不足は N²/6 (最大 0.12%)、K = 3 (N < 0.22) では N³/24 (最大 0.05%)。上のリングの偏向磁石は光子 6.260 個・524 刻みで N = 0.01195: 予想は平均 0.99405、分散 0.99124 で、gs の値 (0.99407、0.989) と合う。導出は物理ガイド 13 章 §4.9。
- どこで効くか: 1 刻みの期待光子数が 0.014 より少ないとき。K1 ≠ 0 の BEND は 1 mrad ごとに分割するので、1 刻みの光子数は 1.053e-5 γ で、γ < 1340 (0.69 GeV 以下) のとき K = 1 になる。3 GeV では N = 0.062 (K = 2) で不足は 0.06%、8 GeV では 0.02%。K1 = 0 の BEND は、放射の分割 (1 刻みの光子数が 1 程度) なので 1e-4 の桁。QUAD・MULT の中の放射 (軌道がずれたとき) は N が小さいが、もとの損失も小さい。
- 確度の根拠: 確定。(1) 上の gs の FLUC と NOFLUC の比較。(2) 切り詰めたポアソン分布の式が、平均・分散とも gs・pysad の k64 モードの統計を再現する (pysad の k64 モード、偏向磁石 1 台、200 万粒子: 平均 0.99406 ± 0.0006、⟨δ²⟩ 0.9901 ± 0.001)。(3) 光子のエネルギーの抽出の式 `drndsr` のモーメントは、数値積分で ⟨x⟩ = 0.307924 (厳密 0.307920)、⟨x²⟩ = 0.407414 (厳密 0.407407) で、偏りの原因ではない。(4) 打ち切りを外すと (v2)、平均の損失が決定論的な値と 0.9999 ± 0.0002 で合う (種を変えた 6 回、計 600 万粒子)。
- pysad での扱い: **v2 で修正** (`sadrandom.tdusrn`・`tdusrnpl`、numba の `track6n.tdusrn`: v2 では `pn > 0.9999` で止めない。上限 10000 個の安全弁は残す)。v2 の ⟨δ²⟩ は、Emittance[] の励起の行列の 0.9992 ± 0.0010 倍 (偏向磁石 1 台、種を変えた 6 回)。k64 モードは K64 のまま (乱数の引き方も同じ)。**v2 の FLUC の追跡は、同じ種でも、打ち切りが効く場合 (1 回の抽出につき 1e-4 以下の確率) から先の乱数の列が k64 と変わる**。
- 試験: `test_v2_fluc_photon_count.py` (10 件: 打ち切りの有無、光子数の期待値 (N = 0.002〜2)、偏向磁石 1 台の追跡の平均の損失と励起)。確認スクリプト `physics_guide/scripts/rad_07_photon_sampler_moments.py`。
- 限界: gs での確認は 1 つのリングの 1 周だけ。光子を 1 個ずつ記録する経路 (`tdusrnpl`) は、抽出の関数の試験だけで、光子のリストの統計は比べていない。BSTRL (ビーム・ビームの放射) の抽出は別の関数 (B335)。

## 5. 開発者への依頼の要点

優先して直してほしい順に:

1. B01, B02, B03 (落ちる。再現が最小で、原因がソースから追える)。
2. B06, B07, B12, B13 (RADINT。INTGRL.f の中で閉じていて、修正が小さい)。
3. B08, B09, B10, B14 (追跡・行列の結果が変わる)。
4. B15, B16, B23 (綴り・未初期化・引数の並び。修正は 1 行)。

なお、v1 系の pysad は「SAD の数値を再現する」ことが目的なので、上記のうち結果が変わるものは修正されても再現を外す必要がある (対応箇所は各項の「pysad での扱い」)。v2 系の pysad は互換モードで両方を持つ (`PYSAD_COMPAT=k64` が K64 の動作、既定の `v2` が修正した動作)。

## 6. 本レポートに含めなかったもの (参考)

- pysad 側の誤りだったもの: fmincube の `m_euler` (SAD はオイラー定数 γ、pysad がネイピア数 e を入れていた)、MASS の既定値、`MINCOUP` の既定値、`Cavity.PHI` の既定値、`lattice._tbendebody0_mat` の z 行の符号。
  作業で見つかった pysad 自身の不具合 (MULT のスキュー成分、`CalculateOptics` の TRPT、加速区間の分散、`LegendreP` の符号、EMITDIV ほか) の v2 の動作は、[`28_v2_vs_k64.md`](28_v2_vs_k64.md) の表にある。
- 仕様・癖: docs/29_sad_quirks.md の A1〜A60 のうち上記 (B63〜B71 ほか、各行に B 番号を付けたもの) 以外、B1〜B7、C1〜C28、D1〜D5。

## 7. K64 を直した gs で確かめた項目

運転用の SAD (main trunk) と K64 の違いと、どちらが正しいかの判定は [39_k64_vs_main_trunk.md](39_k64_vs_main_trunk.md) にある (そこで K64 の側の誤りと判定された、EMIT の BEND の F1 は B343、追跡の QUAD の F1 の放射は B344)。

受け取ったままの gs が落ちる・無出力・誤るために、pysad の v2 の動作を gs と比べられない項目がある。そのうち次の項目は、K64 の側の原因を直した実行ファイルを別に作り、その gs と比べた。K64 の側の修正 (patch)・再現の台本・修正前後の出力は、pysad のリポジトリには入れていない (K64 の作者への報告のために、別に保管している)。受け取った K64 は書き換えていない。

| 項目 (B 番号) | K64 の側で直したこと | pysad と比べた結果 | 合わない・比べていないこと |
|---|---|---|---|
| wake の SIGSEGV (B31・B32) | wake の表の有無の判定と、SOL 領域の始点のウェイクの呼び出しの順 (`history/sad_patch/wake_sigsegv_fixes.patch`) | 始点だけのウェイクでも、領域内との併用でも、追跡が 10 桁以上一致 | — |
| SOL 領域内の SEXT・OCT (B35) | `tsol` の呼び出しの引数と、領域内の SEXT・OCT の枝 | SEXT・OCT、BZ = 0 と 0.8、3 GeV、4 粒子の追跡で、k64 は 1e-15、v2 は 1e-6 以内 (docs/17 §3) | COORD・BEAMBEAM は直した gs でも未対応 |
| PHSROT (B38) | `matrix.f` の行列の積 (出力が入力と重なる) | 位相の回転だけの PHSROT の追跡 (4 粒子) が、v2 と表示の全桁で一致 | CALC・Emittance[] (K64 は PHSROT を無視する)、RAD・FLUC |
| MEASURE・TRCOD (B42・B151) | 追跡の呼び出し (3 ファイル) | MEASURE の統計が v2 と表示の全桁で一致 (2 例)。`TRCOD` の `FIXCOD`・`MVCOD`・`STNCOD` は、k64 モードが 9 手順の出力の全行で一致 | v2 の `FIXCOD`・`MVCOD`・`STNCOD` (参照を更新する v2 の拡張で、gs と違う)。`TRCOD;` だけの統計 (粒子数が gs 1000・v2 500)。MAIN の `TRACK` (B01) は未修正 |
| `RadiationField` (B49) | `tlcalc` の番地の計算 (1 行) | ドリフトだけの軌道で、観測時刻が全点で一致、`RadiationField` の場が相対 1e-6 以内 (docs/18 §5.1) | BEND を含む軌道 |
| 複素の `FindRoot` (B61) | `Fit.n` の `FR$Newton` に複素の Newton 法 | 複素の初期値の根が一致 (1 変数 2 例は 1e-11 以内、2 変数 1 例は 13 桁) | 正則でない式 |
| `MessageName` の関数形 (B70) | `MessageName.n` に 1 行 | 関数形 `MessageName[f,"usage"]` が本文を返す点が v2 と同じ | 組み込みの本文・未定義のときの表示・変数の tag (docs/31 §4) |
| `For` の本体 (B71) | `functions.n` の `For` の定義 (1 行) | 4 引数の `For` の動作が v2 と一致 | 3 引数の `For` (直した gs は未評価、v2 はループ) |
| L≠0 の TCAVI の Emittance[] (B36) | `ttcave.f` のキックの後のドリフトに渡す放射の長さ (1 行) | k64 モードの U0 が 1e-10、εx・エネルギー広がり・バンチ長・チューン・運動量圧縮因子が 1e-9 以内で一致 (3 GeV、12 セル、L = 0.4 ほか 5 例。`test_tcav_emit_fixed_gs.py`) | v2 (EMITDIV の既定の違いで εx が 0.2% 違う)。FLUC、ずれ・ROTATE つきの TCAVI |
| `CSRSetupOY`・`CSROYMatrix` (B59・B60) | `tfcsroysetup` の zj・dpj の配列の先頭の位置 (2 行) | `CSRSetupOY` の出力 (J・ω・ρ_J・zj) が v2 と 14 桁で一致。インピーダンス 0 の `CSROYMatrix` の対角 ((nω)²) は両モードで全桁一致 | インピーダンスが効く場合の行列の値 (比べた 2 例は、どちらも対角の (nω)² だけになる)、`OYStability` の成長率。k64 モードの zj・dpj は K64 の取り違え (B59) のままで、直した gs とは違う |
| SOL 領域内の CAVI の電圧 (B 番号なし。docs/17 §5.4) | 領域内の厚い多極の追跡・行列の呼び出しの引数 (2 つずれていて、電圧が入らない) | v2 の追跡が 1e-10 以内で一致 (L = 0・0.5、BZ = 0 と 0.8、3 GeV、4 粒子)。Emittance[] の縦のチューンが 1e-9 以内で一致 (BZ = 0.5 のリング。`test_sol_cavi_fixed_gs.py`) | 放射つき。εx・SIGZ の全桁 (εx は EMITDIV の既定の違いで 5e-4 違う)。k64 モードは電圧が入らない K64 の動作のままで、BZ ≠ 0 では直した gs と違う |
| SPAC の力 (B89) | 静止系の場を実験室系の力に直す γ の因子 (1 ファイル) | 直した gs の蹴りは、直す前の γ 倍。**v2 とは合わない**: 3 次元ガウス束の 1 例 (200 MeV/c、N = 1e11、σ = 1 mm、σz = 2 mm、`RADIUS` = 0.02) で、直した gs の横の傾きは v2 の 0.74 倍、縦の傾きは 2.5 倍。v2 は、導体の管の中の解析式と傾きが 0.5% 以内で合う (物理ガイド 17 章 §7.5) | 直した gs と v2 の差の原因 (K64 の格子の粗さ、管の壁の扱い) は調べていない |
| UND の軸外の収束 (B78) | `undulator.f` の dpds の二重掛け (2 行) | 軸外の粒子の出口の y・py・x が v2 と 10 桁で一致 (6 例) | 光学・放射 (K64 は UND を光学で恒等にする) |
| WSPAC の最後のスライス (B127) | (修正ではなく、`tintrb.f` の複製に出力を足して再ビルド) | 一周の最後のスライスだけレンズが 8.0 倍になることを確認 | — |

- v2 で直した誤りのうち 18 件 (B02・B290、B323、B324、B326、B340、特殊関数の B43〜B47・B53・B54・B118・B119・B158 の一部) は、同じ修正を K64 に当てた gs が v2 と一致することも確かめてある。v2 と K64 の修正は同じ分析から書いたので、これは独立な証明ではなく照合の 1 つで、独立な根拠は各項の「確度の根拠」にある。
- EPICS の関数 (`CaGet`・`CaPut`・`CaMonitor` など。B 番号は付けていない): EPICS ありでビルドしたままの K64 は、`CaGet` が最初の読み出しで落ちる。EPICS の部分の 4 ファイルを直したビルドの gs と pysad を、同じ偽の IOC・同じ台本で比べた (docs/38 §6.1)。
- 直した gs と比べても、基準が K64 の式そのものである点は変わらない。物理として正しいかの根拠は、各項の解析式・数値積分との比較である。
