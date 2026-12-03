# ラティスの書き出し・読み込みの RF の位相の符号の修正 (2026-12-03)

docs/37_lattice_io.md §3 の「RF 空洞の位相」の根拠の記録。現在の状態は docs/37 に書いてある。ここには、見つけた経過と、確かめたときの数値・台本を残す。

## 何が違っていたか

SAD (K64・pysad) の空洞 CAVI のキックは

$$
\Delta\delta = \frac{V}{p_0c}\,\sin(kz - \varphi),\qquad k = \frac{2\pi f}{c}
$$

である ($z > 0$ が先行。$\varphi$ = `PHI`)。$\varphi = 0$ では、先行する粒子がエネルギーを得る (遷移エネルギーより上で安定)。$\varphi > 0$ では、基準の粒子がエネルギーを失う。

pysad 2.7.5 までの書き出し・読み込みは、SAD のキックを $\sin(\varphi - kz)$ (全体の符号が逆) と読み、他のコードの時間の向きも逆に読んで式を作っていた。2 つの読み違いは $\varphi = 0$ では打ち消し合うので、$\varphi = 0$ の確認 (MAD-X の PTC で縦方向が安定) では見つからなかった。$\varphi \ne 0$ では $\varphi$ の符号が逆になる。Ocelot は、位相の原点 (電圧の山) の違いも入っていなかった。

| 形式 | 2.7.5 まで | 直した後 |
|---|---|---|
| MAD-X | `lag = 0.5 − φ/2π` | `lag = 0.5 + φ/2π` |
| elegant | `PHASE = 180° − φ` | `PHASE = 180° + φ` |
| AT | `TimeLag = +(φ/2π) c/f` | `TimeLag = −(φ/2π) c/f` |
| Ocelot | `phi = φ` [度] | `phi = 90° + φ` [度] |

## 確かめ方と数値

条件: 電子、3 GeV/c、V = 1 MV、f = 500 MHz、空洞 1 台 (L = 0。Ocelot は L = 0.1 m)、放射なし。粒子 3 個 (z = 0、+1 mm、−1 mm。横の座標は 0) を 1 回通し、$\Delta\delta$ (MAD-X は `pt`) を読む。

**SAD の側** (台本は下)。pysad (v2・k64) と、受け取ったままの K64 の gs (パッチを当てる前の実行ファイルと `Packages`) は、表示の全桁で同じ。

| `PHI` | z = 0 | z = +1 mm | z = −1 mm |
|---|---|---|---|
| 0 | 0 | +3.493011206763e-6 | −3.49301120676e-6 |
| 0.1 | −3.32778060317e-5 | −2.98004181611e-5 | −3.67515395613e-5 |

式 $(V/p_0c)\sin(kz - \varphi)$ の値は、`PHI` = 0.1 で −3.32778055e-5・−2.98004178e-5・−3.67515390e-5 (差は相対 1.4e-8。SAD は位相を $kz/\beta$ で作る)。

```
MOMENTUM = 3 GEV;
CAVI CA0 = (VOLT=1e6 FREQ=500e6 PHI=0);
CAVI CA1 = (VOLT=1e6 FREQ=500e6 PHI=0.1);
MARK ST = ();
LINE LA0 = (ST CA0);
LINE LA1 = (ST CA1);
FFS;
NPARA=1;
NORAD; RFSW;
USE LA0;
b = {1, {{0,0,0},{0,0,0},{0,0,0},{0,0,0},{0,1e-3,-1e-3},{0,0,0},{1,1,1}}};
r = TrackParticles[b, 1, 1, 1];
$FORM = "18.10";
Print["TAG0 ", r[[2, 6]]];
USE LA1;
r = TrackParticles[b, 1, 1, 1];
Print["TAG1 ", r[[2, 6]]];
Exit;
```

**他のコード**。SAD の `PHI` = 0.1 に当たる値を 2 通り (直した後の式と、2.7.5 までの式) 入れた結果。

| コード | 入れた値 | Δδ (z = 0・+1 mm・−1 mm) | SAD と |
|---|---|---|---|
| MAD-X 5.09.01 (`track`、薄い `rfcavity`) | `lag` = 0.5159154943 (= 0.5 + 0.1/2π) | −3.327780555e-5・−2.980041778e-5・−3.675153898e-5 | 同じ (8 桁) |
| | `lag` = 0.4840845057 (= 0.5 − 0.1/2π) | +3.327780555e-5・+3.675153898e-5・+2.980041778e-5 | 逆 |
| elegant (`RFCA`、L = 0) | `PHASE` = 185.7296 (= 180° + 0.1 rad) | −3.327780e-5・−2.980041e-5・−3.675153e-5 | 同じ (表示の桁) |
| | `PHASE` = 174.2704 (= 180° − 0.1 rad) | +3.327780e-5・+3.675153e-5・+2.980041e-5 | 逆 |
| pyAT 0.9.0 (`RFCavity`、L = 0) | `TimeLag` = −9.542690e-3 m | −3.327781e-5・−2.980042e-5・−3.675154e-5 | 同じ (表示の桁) |
| | `TimeLag` = +9.542690e-3 m | +3.327781e-5・+3.675154e-5・+2.980042e-5 | 逆 |
| Ocelot 24.12 (`Cavity`、l = 0.1 m、`track`) | `phi` = 95.7296° (= 90° + 0.1 rad) | −3.327781e-5・−2.980042e-5・−3.675154e-5 | 同じ (表示の桁) |
| | `phi` = 0° | 基準のエネルギーが +1 MeV (山の位相) | — |

- 粒子の時間の座標は、MAD-X は `t` = +z (先行が正)、elegant は `t` = −z/c [s]、pyAT は `ct` = −z、Ocelot は `tau` = +z とした。
- `PHASE` = 180°・`lag` = 0.5・`TimeLag` = 0 では、どのコードも 0・+3.49301e-6・−3.49301e-6 で、SAD の `PHI` = 0 と同じ。
- Ocelot 24.12 の `track` は、`phi` がちょうど 90° の `Cavity` で NaN を返す (`phi` = 90° + 1e-9 では 0・+3.493011e-6・−3.493011e-6)。行列 (`R`) は有限。

elegant の入力 (粒子は `plaindata2sdds` で作った `x xp y yp t p` の 3 行。`p` = 3000/0.51099895):

```
RF: RFCA, L=0, VOLT=1e6, FREQ=500e6, PHASE=185.72957795130823
BL: LINE=(RF)

&run_setup lattice="rf.lte", p_central_mev=3000, use_beamline="BL", output="out.sdds" &end
&run_control n_passes=1 &end
&sdds_beam input="in.sdds", input_type="elegant" &end
&track &end
```

MAD-X の入力:

```
beam, particle=electron, pc=3.0;
rf: rfcavity, l=0, volt=1.0, freq=500, lag=0.5159154943091895;
seq: sequence, l=1; rf, at=0.5; endsequence;
use, sequence=seq;
track, onepass=true, dump=false, onetable=true;
start, x=0, px=0, y=0, py=0, t=0, pt=0;
start, x=0, px=0, y=0, py=0, t=1e-3, pt=0;
start, x=0, px=0, y=0, py=0, t=-1e-3, pt=0;
run, turns=1;
endtrack;
write, table=trackone, file="trackone.txt";
```

## 直した所

- `pysad/lio_madx.py`: 書き出しの `lag`、読み込みの `phi = (lag − 0.5)·2π`。
- `pysad/lio_elegant.py`: 書き出しの `PHASE`、読み込みの `phi = PHASE − 180°`。
- `pysad/lio_at.py`: 書き出しの `TimeLag`、読み込みの `phi = −2πf·TimeLag/c`。
- `pysad/lio_ocelot.py`: 書き出しの `phi = 90° + φ` と、加速なしの位相のときの警告。読み込みの `phi − 90°`。「RF の位相の規約は未確認」の警告は外した (`TWCavity`・`TDCavity` を空洞として読んだときだけ警告する)。
- 試験 `pysad/tests/script_tests/test_lattice_io_rf_phase.py` (26 件): SAD の側の式と gs の値、4 形式の書き出しの値、往復、各コードの山の位相が SAD の φ = −π/2 に読めること、Ocelot の警告、MAD-X・pyAT・Ocelot での Δδ の比較 (あるときだけ)。

## 確かめていないこと

- 放射つきのリングの同期位相・シンクロトロン振動数 (νs) を、書き出したファイルで他のコードと比べてはいない。確かめたのは空洞 1 台のキックだけ。
- 電荷の符号を変えた粒子 (K64 は位相に電荷の符号を掛ける)、`HARM` で周波数を決める空洞、長さのある空洞の中の位相の進み。
- elegant の `RFCW`・`RFDF` など、`RFCA` 以外の空洞。Ocelot の `TWCavity`・`TDCavity`。
- Matlab 版の AT (pyAT と同じ `RFCavityPass` と仮定)。
