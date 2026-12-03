# SAD と Python を行き来する (SAD の中で Python、Python の中で SAD)

この文書で分かること: SAD の台本の**途中の 1 か所だけ**を Python にする方法 (`sad.register`・`PythonEval["式"]`) と、Python の中から SAD を動かして結果を受け取る方法 (`%%sad`・`pysad.run`・`sad.value`・`sad.set`) を、実際に動かした出力つきで説明します。
前提: pysad の notebook の対応 ([`12_pysad_api.md`](12_pysad_api.md) §11b) を使えること。仕様の細目と限界は [`12_pysad_api.md`](12_pysad_api.md) §11e (実装は `pysad/pyfunc.py`)。
実例の notebook (出力つきで保存してある): [`example/17_notebook/sad_and_python.ipynb`](../example/17_notebook/sad_and_python.ipynb) (この文書の A・B・C)、[`python_in_sad.ipynb`](../example/17_notebook/python_in_sad.ipynb) (`CaGet`・`CaPut`・matplotlib・例外)。
用語: **「SAD の中で Python」** は、SAD の台本が主で、Python の関数が部品。**「Python の中で SAD」** は、Python が主で、SAD の計算が部品。

## 1. 動機 — 何のために行き来するか

台本全体を書き直さずに、**必要な 1 か所だけ**を入れ替える、またはつなぐためです。

| やりたいこと | 向き | 使うもの | 実例 |
|---|---|---|---|
| SAD の台本の中の `CaGet[]`・`CaPut[]` の部分だけを、pyepics (Python の EPICS のライブラリ) にしたい | SAD の中で Python | `sad.register('CaGet', 関数)` | §6.1 |
| 台本の中の描画 (`Plot`・`DRAW` などの Tk) の部分だけを、matplotlib で直接書きたい | SAD の中で Python | `sad.register('名前', 関数)` (関数の中で matplotlib)、または `OpticsPlot` + `mpl_display.render` | §6.2 |
| Python で書いた制御プログラムに、SAD のシミュレーションの結果を反映したい | Python の中で SAD | `sad.value`・`sad.set`・`pysad.run` | §6.3 |

運転用の台本の多くは、EPICS には `CaGet[PV名]` と `CaPut[PV名, 値]` しか使いません。その 2 つの名前を、Python の関数にするだけで、台本の残り (繰り返し・分岐・SAD の計算) は、そのまま動きます。

## 2. 全体像

```
Python のセル  ──  %%sad・pysad.run・sad.value・sad.set・sad.run  ──▶  SAD の台本
Python のセル  ◀──  sad.register・PythonEval["式"]  ──────────────    SAD の台本
```

| 向き | 書き方 | 内容 |
|---|---|---|
| Python → SAD | `%%sad lattice`・`%%sad`・`%%sad --continue` | セルに SAD のラティスと台本を貼って実行 ([`12`](12_pysad_api.md) §11b) |
| Python → SAD | `pysad.run(src, lattice=None, cont=False, reset=False, out=None, quiet=None)` | 文字列の SAD を実行 (マジックなし) |
| Python → SAD | `sad.value('式')` | SAD の式を評価して、Python の値で受け取る (数は `float`、並びは `list`、`Null` は `None`) |
| Python → SAD | `sad.set('名前', 値)` | Python の値を SAD の変数に入れる (台本の `名前 = 値;` と同じ経路) |
| Python → SAD | `sad.run(src, cont=True)` | 前の状態の続きに台本を流す (`%%sad --continue` と同じ) |
| SAD → Python | `sad.register('名前', 関数)`・`@sad.function('名前')` | Python の関数を、台本の `名前[引数]` で呼ぶ |
| SAD → Python | `PythonEval["式"]` (台本の中) | 登録せずに、Python の式を notebook の名前空間で評価 |

## 3. 準備

最初のセルで拡張を読み込み、ラティスを貼ります。以下の実例は、すべて、このラティスです (FODO リング。3 GeV、24 セル、周長 105.6 m、偏向磁石 1 セルに 1 台、六極は強さ 0、RF 空洞つき)。

```
%load_ext pysad.notebook
```
```
%%sad lattice
MOMENTUM = 3GEV;
DRIFT D1 = (L=1.0) D2 = (L=0.5) DS = (L=0.1);
QUAD  QF = (L=0.3 K1=0.7) QD = (L=0.3 K1=-0.6);
SEXT  SF = (L=0.2 K2=0) SD = (L=0.2 K2=0);
BEND  B  = (L=1.2 ANGLE=0.2617993877991494 E1=0.1308996938995747 E2=0.1308996938995747);
MARK  ORIGIN = ();
CAVI RF = (L=0 VOLT=1.5E6 FREQ=5.0E8 PHI=0);
LINE CELL = (SF DS QF D2 B D2 QD DS SD D1);
LINE RING = (ORIGIN RF 24*CELL);
```

## 4. A. Python の中で SAD (Python が主)

### 4.1 SAD を実行して、結果を Python の値で受け取る
```
%%sad
FFS;
USE RING; CELL; CALC;
Print["NX (位相進み, rad) = ", Twiss["NX","$$$"]];
```
```
NX (位相進み, rad) = 42.07427561351298
```
```python
import numpy as np
qx = sad.value('Twiss["NX","$$$"]') / (2 * np.pi)          # SAD の式の値が、Python の float で返る
print('水平チューン Qx = %.6f' % qx)
```
```
水平チューン Qx = 6.696329
```

### 4.2 全要素の値を取り出して、matplotlib で描く
```python
import matplotlib.pyplot as plt
s  = sad.value('Twiss["S","*"]')                             # 全要素の s [m] (Python の list)
bx = sad.value('Twiss["BX","*"]')
by = sad.value('Twiss["BY","*"]')
plt.figure(figsize=(6, 2.4))
plt.plot(s, bx, label='betax'); plt.plot(s, by, label='betay')
plt.xlabel('s [m]'); plt.ylabel('beta [m]'); plt.legend(); plt.tight_layout(); plt.show()
print(len(s), '要素')                                         # → 243 要素
```

![SAD で求めたベータ関数を Python の matplotlib で描いた図](figures/38_sad_python_beta.png)

### 4.3 Python のループで四極の K1 を振り、SAD に計算させる

`sad.set('kqf', 値)` で Python の値を SAD の変数に入れ、`sad.run(台本, cont=True)` で、前の状態の続きに台本を流します。
```python
import io
ks, qs = [], []
for k in np.linspace(0.66, 0.74, 5):
    sad.set('kqf', k)                                         # Python の値 → SAD の変数
    sad.run('LINE["K1","QF"] = kqf; CALC;', cont=True, out=io.StringIO())   # 出力は捨てる
    ks.append(k); qs.append(sad.value('Twiss["NX","$$$"]') / (2 * np.pi))
for k, q in zip(ks, qs):
    print('K1(QF) = %.3f   Qx = %.5f' % (k, q))
```
```
K1(QF) = 0.660   Qx = 6.18602
K1(QF) = 0.680   Qx = 6.44044
K1(QF) = 0.700   Qx = 6.69633
K1(QF) = 0.720   Qx = 6.95491
K1(QF) = 0.740   Qx = 7.21752
```
Qx = 7.0 になる K1 は、0.72 と 0.74 の間にあります。

- `sad.set` は、台本の `名前 = 値;` と同じ経路で入れるので、FFS の変数 (`LOSSAMPL` など) にも効きます。名前に使えるのは、英字か `$` で始まる英数字と `$` だけです。実行前に呼ぶと `RuntimeError`、名前が不正だと `ValueError`、SAD の値にできない型は `TypeError`。
- `%%sad` を `--continue` なしで実行し直すと、解釈器が新しくなるので、`sad.set` で入れた値は消えます。

## 5. B. SAD の中で Python (SAD の台本が主)

Python の関数を登録すると、台本の `名前[引数]` が、その関数を呼びます。**式の単位**で呼ぶので、`Do[]`・`If[]`・`Module[]` の中でも、SAD の構造と評価の順序は、そのままです。

### 5.1 Python の関数を登録する
```python
def secant(kp, qp, kc, qc, target):
    """割線法の次の K1: (kp, qp)・(kc, qc) の 2 点から、q = target になる k"""
    return kc + (target - qc) * (kc - kp) / (qc - qp)

history = []
def logstep(i, k, q):
    history.append((int(i), k, q))                            # 台本の値 (float) が Python の値で届く
    return len(history)                                       # 戻り値は SAD の値になる

sad.register('Secant', secant)                                # 台本の Secant[...] が、この関数を呼ぶ
sad.register('LogStep', logstep);
```

### 5.2 台本の `Do[]`・`If[]` の中から呼ぶ

水平チューンを 7.0 に合わせます。繰り返し・分岐・`Break[]` は SAD のままで、`Secant` と `LogStep` の部分だけが Python です。
```
%%sad --continue
target = 7.0;
kp = 0.70; LINE["K1","QF"] = kp; CALC; qp = Twiss["NX","$$$"] / (2 Pi);
kc = 0.74; LINE["K1","QF"] = kc; CALC; qc = Twiss["NX","$$$"] / (2 Pi);
Do[
  kn = Secant[kp, qp, kc, qc, target];                        ! Python の割線法
  kp = kc; qp = qc; kc = kn;
  LINE["K1","QF"] = kc; CALC; qc = Twiss["NX","$$$"] / (2 Pi);
  LogStep[i, kc, qc];                                         ! Python で記録
  Print["iter ", i, "   K1=", kc, "   Qx=", qc];
  If[Abs[qc - target] < 1e-6, Break[], Null],                 ! 合ったら止める (許容は 1e-6。下の注意)
  {i, 1, 10}];
```
```
iter 1   K1=.723306091556883   Qx=6.998000993412001
iter 2   K1=.7234581138466938   Qx=6.999985309082413
iter 3   K1=.7234592393465143   Qx=7.000000014999274
```
`iter 3` で `Qx` が 7 に 1.5e-8 まで合い、`Break[]` で止まりました。

**注意 (許容)**: 許容を `1e-9` にすると、`Break[]` せずに `iter 3` のあとも繰り返し、チューンの計算の雑音 (約 1e-8。`CALC` の閉軌道の収束判定が緩く、出発点の取り方で光学がわずかに動くことが原因の候補: [29_sad_quirks.md](29_sad_quirks.md) の A13。この例で確かめてはいない) を割線法が拾って、`K1` が飛びました (`iter 6` で戻る。この実例の ラティスで確認)。Qx の変化より小さい K1 の差で割ると、雑音が増幅されます。許容は、`CALC` の精度 (約 1e-8) より、緩くします。

### 5.3 結果を Python に戻す (A と B がつながる)
```python
print('合った K1(QF) = %.10f   Qx = %.10f' % (sad.value('kc'), sad.value('qc')))
print('Python に残った記録:', len(history), '行')
```
```
合った K1(QF) = 0.7234592393   Qx = 7.0000000150
Python に残った記録: 3 行
```

![割線法の収束 (|Qx − 7| が繰り返しごとに小さくなる)](figures/38_sad_python_convergence.png)

### 5.4 Python の関数から、SAD の変数を読み書きする (`interp` 引数)

関数が `interp` という名前の引数を持つと、今の解釈器が渡ります。台本の途中で、SAD の変数を、Python の側から読み書きできます。
```python
def report(interp):
    k, q = interp.get('kc'), interp.get('qc')                 # SAD の変数を読む
    interp.assign('converged', 1.0 if abs(q - 7.0) < 1e-6 else 0.0)   # SAD の変数を書く
    return 'K1=%.6f, Qx=%.6f' % (k, q)

sad.register('Report', report);
```
```
%%sad --continue
text = Report[];
Print[text, "   converged=", converged];
```
```
K1=0.723459, Qx=7.000000   converged=1
```

### 5.5 そのほか

- **キーワード引数**: 引数の最後の `名前->値` は、Python の `名前=値` になります (`ShowOrbit[pos, title->"over"]` → `show_orbit(pos, title='over')`)。
- **登録せずに 1 行**: `PythonEval["式"]` は、notebook の名前空間で、Python の式を評価します。式でなければ、文として実行します (代入など。値は `Null`)。
- **例外**: Python の関数が例外を出すと、`???Python::error: 名前[...]: 型: 内容` を表示して、`$Failed` を返し、台本は続きます (SAD のエラーと同じ流儀)。実例は [`python_in_sad.ipynb`](../example/17_notebook/python_in_sad.ipynb)。
- 値の変換・名前の規則 (`_` は使えない、SAD がすでに持つ名前の登録は `override=True` が要る) の表は [`12`](12_pysad_api.md) §11e。

## 6. 3 つの動機の実例

### 6.1 台本の `CaGet`・`CaPut` の部分だけを、pyepics にする

下の「制御系」は、辞書で作った**偽のもの**で、PV の名前も偽です。本物にするときは、`fake_caget`・`fake_caput` の中身を、`epics.caget`・`epics.caput` に替えます。
```python
# 偽の制御系 (辞書)。本物は epics.caget(pv)・epics.caput(pv, v, wait=True) に替える
PV = {'DEMO:BPM:X': [0.1, 0.2, 0.3, 0.4], 'DEMO:MAG:CUR': 10.0}

def fake_caget(pv):
    return PV[pv]

def fake_caput(pv, v):
    PV[pv] = v                      # 偽なので、実際に書き込んでよい (本物では、確認してから)
    return PV[pv]                   # 書いたあとの値を返す

sad.register('CaGet', fake_caget)   # SAD の自動読み込みの名前 (CaGet) も、登録が優先される
sad.register('CaPut', fake_caput)
```
```
%%sad --continue
Do[
  x = CaGet["DEMO:BPM:X"][1];                        ! 戻り値のリストの 1 番目
  r = CaPut["DEMO:MAG:CUR", x * 10 + i];
  If[r > 4, Print["i=", i, " r=", r, "  -> Break"]; Break[], Print["i=", i, " r=", r]],
  {i, 1, 5}];
```
```
i=1 r=2
i=2 r=3
i=3 r=4
i=4 r=5  -> Break
```
`Do[]`・`If[]`・`Break[]` は SAD のもので、`CaGet`・`CaPut` の部分だけが Python です。本物の pyepics に替えたときの形 (**本物の EPICS では確認していません**):
```python
import epics
DRY_RUN = True                                       # True の間は、書き込まない (記録だけ)

def caget(pv):
    return epics.caget(pv)

def caput(pv, v):
    if DRY_RUN:
        print('[dry-run] caput', pv, v); return epics.caget(pv)
    epics.caput(pv, v, wait=True)                    # 書き込み。確認してから DRY_RUN を False にする
    return epics.caget(pv)                           # 書いたあとの値を返す (SAD の CaWrite と同じ形)

sad.register('CaGet', caget)
sad.register('CaPut', caput)
```
書き込みを伴う関数の安全 (`DRY_RUN`・確認) は、Python の関数の側に書きます。pysad は、EPICS を知りません (必須の依存でもありません)。

**登録を済ませた部品: `pysad.epicssad`。** 上の `caget`・`caput` を、毎回自分で書かなくてよいように、SAD の `CaSad.n` と同じ形 (戻り値・名前) の部品にしてあります。
```python
import pysad.epicssad as ep
ep.install()                                         # 読み取りだけ。CaPut は、表示と記録だけで、書かない
ep.install(write=True, allow=('DEMO:MAG:',))        # 書き込みを許す。allow は、書いてよい PV の前置き (省くと全部)
```
- 登録する名前: `CaGet`・`CaPut`・`CaRead`・`CaWrite`・`CaOpen`・`CaClose` (`CaGet[PV]` は `CaRead`、`CaPut[PV, 値]` は `CaWrite` と同じ)。台本は、そのままです。
- **戻り値は、サーバの gs の `CaGet` と同じ 4 要素の形 `{値, 状態, 重大度, 時刻}`**: 値は、要素数 1 の PV は数値 (string・char・enum は文字列。enum は選択肢の文字列)、2 以上の PV は、そのリスト。台本の `CaGet[PV][1]` が値で、**配列の PV では、配列全体**です (`Length[CaGet[PV]]` は、配列でも 4)。状態 (alarm status)・重大度 (alarm severity) は、アラームなしで 0、時刻は EPICS の基準時 (1990 年) からの秒です。PV のリストを渡すと、リストのリストです。
  `CaPut[PV, 値]` は、書いたあとに読み直した値 (`CaGet` と同じ形) を返す。値は、実数・文字列 (enum は選択肢の文字列)・実数のリスト (配列の PV)。
- **書き込みは既定で実行しません。** `[EPICS 書き込みなし] CaPut[PV, 値]` を表示して `epicssad.LOG` に記録し、現在の値を返します。書くには `install(write=True)` か、環境変数 `PYSAD_EPICS_WRITE=1`。
- 失敗 (つながらない・書き込み禁止・型が合わない) は、`???Python::error` と `$Failed` で、台本は続きます (SAD のエラーと同じ流儀)。
- pyepics が無いと、`install()` が分かりやすいエラーを出します (pyepics は必須の依存ではありません)。
- **読み取り専用版 `pysad.epicssad_readonly`** (同梱): 制御系に近い計算機では、書き込みの処理そのものを持たない、こちらを import します: `import pysad.epicssad_readonly as ep`。使い方 (`install()`・`CaGet`・`CaPut`) は `pysad.epicssad` と同じで、import の 1 行で切り替えます。フラグや環境変数ではなく、ファイルが違うので、`CaPut`・`CaWrite` は、環境変数・`write=True`・`allow` のどれでも必ずエラーになります (`install(write=True)` も `ValueError`)。元の `epicssad.py` から `py -3.12 tools/build_epicssad_readonly.py pysad/epicssad_readonly.py` で作り (出力に `.put(` が残っていないことを、作るたびに確かめます)、試験 `test_epicssad_readonly.py` が、元との一致を確かめます。監視 `CaMonitor` は、`install()` のあとで使えます (下の「監視 (`CaMonitor`)」。読み取り専用版も同じ。`install()` の前に呼ぶと、`???EPICS::notimplemented` と使い方を出して `$Failed` を返します)。`CaOpenMonitor` は実装していません。
- **pyepics が無い・読み込めないとき**: `install()` が、`pyepics が入っていません (pip install pyepics)`、または `pyepics を読み込めません (libca が見つからない…)` の `EpicsSadError` を出します。`install()` を呼ぶ前に、台本で `CaGet`・`CaPut` を使うと、`???EPICS::notinstalled` と使い方を表示して `$Failed` を返します (台本は続きます)。

**偽の IOC での確認** (`pysad/tests/script_tests/test_epics_pyepics.py` 24 件。caproto で作った偽の IOC (PV は `DEMO:` の偽の名前だけ) を、手元 `127.0.0.1` の空いているポートで別のプロセスに立て、pyepics が探す相手もそこに閉じます。環境変数 `EPICS_CA_ADDR_LIST=127.0.0.1`・`EPICS_CA_AUTO_ADDR_LIST=NO`。手元の外へは、探索も流しません):
- **読み出し**: スカラー・配列・整数・short・float・大きな long・文字列・char・enum。大きな配列 (4000 点 32 kB・20000 点 160 kB。CA の既定の配列の上限 16 kB より大きい) も欠けずに読めます。別の実装 (caproto の純 Python のクライアント) で読んだ値と一致。読むたびに IOC に問い合わせます (監視の値のキャッシュを使いません)。
- **書き込み**: 既定で実行しない・`allow` の前置き・配列・文字列・enum。**NaN・無限大は拒否します** (電源の設定などに入ると危険なので。配列の中にあっても)。書き込みの完了が `timeout` より遅いと、`CA::write ... 時間切れ` のエラーにします (pyepics は、このとき例外でなく `-1` を返すので、見落とすと成功に見えます。IOC には届いていて、あとで反映される可能性があります)。
- **失敗**: 書き込み禁止の PV・つながらない PV・読み出しの時間切れ・enum にない文字列・数に直せない文字列・長すぎる文字列は、pyepics の素の例外でなく、SAD 流の `???Python::error: ... CA::read` または `CA::write` と `$Failed` で、台本は続きます。IOC が止まると失敗し、戻ると、つなぎ直さずに読めます。
- **速度** (手元の Windows、偽の IOC): 300 個の PV を 1 つのリストで読むと、並列に接続し、数値の PV は一括で読んで 0.4 秒程度です。1 つずつ接続して読むと 17 秒かかります (PV のリストを渡す形 `CaGet[{...}]` にすると速い)。1 回ずつの `CaGet` は、約 15 ms かかります (手元の Windows の `libca` の待ち。pyepics の `caget` と同じ)。
- Python 3.12 (NumPy 2.5) と、サーバと同じ版の Python 3.9.6 (NumPy 1.20.3。pyepics・caproto は別の環境の 3.12 用の wheel を同じ版のまま使った) で、23 件とも通りました。サーバの pyepics の版は未確認です。
- 整数の PV に小数を書くと、0 の方へ切り捨てます (3.7 → 3。2.7.2 から pysad が変換します。gs と同じ)。
- **読み取り専用版**: テキストに `.put(` が無いこと、環境変数・`write=True`・`allow` のどれでも書けないこと、書き込みの関数を直接呼んでもエラーになること、読み出しはできて IOC の値が変わらないことを、試験しています。
**本物の制御系で、読み取りだけを確認した**

- **環境**: (実際の EPICS の制御系に届く Linux の計算機の Jupyter。Python 3.9.6・pysad 2.6.4・pyepics 3.5.0。**読み取り専用版**で、実在の PV (`cainfo` で型を確認): 実数 (double) のスカラー・double の配列 (78 点。値は 0 でない)・float の配列 (260 点・130 点。値はどちらも全部 0)・short・文字列 (DBF_STRING。中身のある `.DESC` と `.RTYP`)・enum (`.SEVR`。`['NO_ALARM']` のように選択肢の文字列のリストで出る))。
- **値の一致**: `CaGet` の値が `epics.caget` と一致 (配列は全点。2.7.0 での確認で、このときの戻り値の形は `[値]` だったが、gs の形と違ったので、2.7.1 で `[値, 状態, 重大度, 時刻]` に直した)、`CaGet[...][1]` と `Do[]` の中での読み出し、存在しない PV の `CA::open` のエラー (台本は続く)、`CaPut` の `CA::write` のエラー (値は変わらない) が、手元の偽の IOC と同じ動き。
- **pysad 2.7.1 (戻り値を gs と同じ 4 要素に直した版) でも、同じ環境 (Python 3.9.6・pyepics 3.5.0) で確認した**: スカラー・double の配列 (78 点)・float の配列 (130 点。全部 0)・short・文字列で、`CaGet` が `epics.caget` と一致し、状態・重大度は 0 (アラームなし)、時刻は EPICS の基準時からの秒 (1.16e9 台)。 台本の出力 (スカラーは `{値,0,0,時刻}`、配列は `Length[v]=4`・`v[1]` が配列全体、文字列は `{"…",0,0,時刻}`) が、サーバの gs の出力と同じ形になり、`CaPut` はエラーで値は変わらなかった。
- 未確認: アラームのある PV (実際の制御系で。状態・重大度の順序は、偽の IOC で確認)・0 でない値の float の配列。
未確認 (本物で): **0 でない値の float の配列** (確認した float の配列は、値が全部 0)、char の配列、多数の PV を 1 つのリストで読むときの速さ、レコードの機能 (alarm・scan)・`CaMonitor`・接続が切れるときの動作、alarm の状態・重大度が 0 でない PV。**戻り値の形は、サーバの gs (SAD Ver.1.0.10.5.14a5) の出力と、C のソース (`CaSearch_.c`) で確かめて合わせました** (スカラー・配列 (78 点)・整数・文字列・enum)。違うのは、存在しない PV のときの流れです: gs は、その文を中断 (`General::abort`) し、pysad は `???Python::error` を出して `$Failed` を返し、続けます (メッセージも違います)。偽の IOC は、caproto が作る、単純な PV です。

**K64 の gs との照合 (pysad 2.7.2)**: EPICS ありでビルドした K64 の gs (SAD Ver.1.4.4.2k64。WSL) と pysad を、**同じ偽の IOC に対して、同じ台本で動かして、出力を比べた** (読み出し 20 項目・ハンドル 17 項目・書き込み 23 項目 (1 項目 1 台本)・char 7 項目・失敗の経路・多数の PV)。リポジトリの中で再現できるのは、pysad の側だけである: 偽の IOC (caproto) の試験 `test_epics_pyepics.py` (30 件) が、gs と合わせた動作 (下の箇条) を固定している。gs の側の台本と出力 (上の 67 項目) は、利用者の手元の記録にだけあり、リポジトリには入れていない (gs の側を再現するには、EPICS ありでビルドした、下の修正つきの K64 が要る)。この gs は、K64 の EPICS の部分の誤りを直したビルドである: EPICS ありでビルドしたままの K64 は、`CaGet` が最初の読み出しで落ちるので (引数の入出力の指定の誤り)、比べられない。直したのは 4 ファイル (読み出しの引数、失敗したときのメモリの解放、文字列の終端など) で、修正は pysad のリポジトリには入れていない。これで、2.7.1 までの読み出しの形に、3 か所の違いが見つかったので、直した:
- **配列は、PV の要素数まで 0 で埋めて返す**: gs は、PV の要素数 (CA の native count) の配列を作り、サーバが返した分だけ入れる。2.7.1 までの pysad は、返ってきた分だけ (偽の IOC で、要素数 8 の PV に 4 点を入れたとき 4 点) だった。
- **char の配列は、1 文字の文字列のリスト**: コード 0 は空文字列、PV の要素数まで空文字列で埋める (gs と同じ)。2.7.1 までは、1 つの文字列だった。要素数 1 の char は 1 文字の文字列 (どちらも同じ)。
- **書き込みの型変換を、gs に合わせた**: 実数は、整数の PV に 0 の方へ切り捨て (12.7 → 12)、配列の PV に実数 1 つは先頭の 1 要素、文字列の PV には Python の表記 (`'12.0'`。**本物の IOC の変換とは、書き方が違うことがあります**)、char の PV には数 (1 文字の文字列で読める)。長い文字列は、39 文字で切って書く (エラーにしない)。
一致した主なもの: スカラー (double・long・short・float・文字列・enum・char)・アラームの状態と重大度・PV のリスト・`CaOpen` が同じ PV に同じハンドルを返すこと・`CaClose`・`CaWrite`・リストの書き込み・`CaPut` の戻り値 (書いたあとに読み直した 4 要素)。書き込み 23 項目のうち、19 項目が gs と同じです。

**gs と違うままにしたもの** (安全のため、または意図した差):
- **存在しない PV**: gs は、エラーを 4 行出して、その文 (`Do[]` の中なら繰り返し全体) を打ち切ります。pysad は、エラーを 1 行出して `$Failed` を返し、台本は続きます (SAD のほかの関数のエラーと同じ流儀)。**`Do[]` の中で `CaGet` が失敗したとき、gs は止まるが pysad は続く**ので、失敗したら止めたい台本は、戻り値が `$Failed` でないかを、台本で確かめてください。
- **書き込めない PV (書き込み禁止)**: gs は、CA の警告を出して、読み直した値を返します。pysad は、エラーと `$Failed` です。
- **NaN・無限大**: gs は、そのまま書きます。pysad は拒否します (制御系に書くと危険なので)。
- **型の範囲の外** (`short` に 70000 など)・**enum の選択肢の外の番号**・**enum にない文字列**: pysad は、書かずにエラーにします (2.7.1 までは、範囲外の整数が黙って丸められました)。gs は、書かない、または別の動きをします。
- **char の配列に文字列**: pysad は書きます。gs は、書き込みが通らず、値が変わりません。
- **待ち時間**: gs は、0.5 秒から始めて、数回やり直します (1.5 秒かかる PV の読み出しは失敗し、遅い書き込みは、完了を待たずに古い値を返します)。pysad は、`timeout` (既定 2 秒) まで待ちます。
- **ハンドル**: `CaOpen` の戻り値は、gs では大きな数 (ポインタに由来)、pysad は 1 からの番号です (どちらも、`CaRead[ハンドル]` に渡せます)。`CaClose[]`・`CaOpen[]` (引数なし) は、gs は式のまま、pysad は `Null`・`{}` です。
- **制御文字を含む文字列の表示**: gs は `"\001"` のように書き、pysad は文字そのものを出します (pysad の文字列の表示の違い)。

**監視 (`CaMonitor`)**:
- **`CaMonitor`** (値が変わると `ValueCommand` を実行する監視) は、`CaGet` などと同じ `install()` で使えます (`pysad/epicsmon.py`。**画面の接点が要ります**: 環境変数 `PYSAD_GUI=1`。`After`・`TkWait`・`TkReturn` が SAD の `Tkinter.n` の関数だからです)。SAD の `Packages/CaSad2c.n` をそのまま使い、その下の組み込み関数 (`EPICS$CaOpen`・`EPICS$CaAddEvent` など) を pyepics で作っています:
  ```
  mon = CaMonitor["DEMO:CNT", ValueCommand:>Print[mon@Value[], " ", mon@Severity[]], ConStatCommand:>Print["connection ", mon@ConStat[]]];
  mon@WaitValue[5];                (* 最初の値が来るまで、最長 5 秒待つ *)
  After[10, TkReturn[]]; TkWait[]; (* 待つあいだ、値が変わるたびに ValueCommand が走る *)
  mon@Stop[];  mon@Start[];        (* 監視をやめる・再開する (再開すると今の値が届く) *)
  ```
  PV のリスト (`CaMonitor[{PV1, PV2}, …]`・`ValueL[]`・`NameL[]`・`PositionL[]`)・`CaMonitor@CheckConStat[]` も動きます。確認したのは、偽の IOC (caproto) に対する、WSL の K64 の gs (EPICS ありのビルド) と同じ台本の出力との照合です (初期値・接続の通知・値の更新・`WaitValue`・`Stop`・リスト)。違い: 複数の PV の `PositionL[]` は、gs は 0 を返し (K64 の癖)、pysad は `CaSad2c.n` のとおり PV の番号 (1 から)。**書き込み (`mon@Put[]`) は対応しません** (「未対応」と出るだけ)。画面が無い計算機では動きません。本物の制御系・enum の PV・多数の PV・接続が切れるときの動作は、確認していません。
**この照合は、偽の IOC (caproto) に対してです。本物の IOC (R3.13 など) との照合は、していません** (要素数より短い配列の PV の返り方・型の変換の書き方は、IOC の実装で違いうる)。

### 6.2 描画の部分だけを、matplotlib で直接書く

**(a) 台本の途中から、matplotlib を直接呼ぶ。** 図は、そのセルの出力に出ます (X サーバは要りません。`Do[]` の繰り返しごとに 1 枚)。
```python
import matplotlib.pyplot as plt

def show_orbit(pos, title='orbit'):
    plt.figure(figsize=(5, 2.2))
    plt.plot(pos, 'o-'); plt.title(title); plt.xlabel('BPM'); plt.ylabel('x [mm]')
    plt.tight_layout(); plt.show()
    return len(pos)                 # 戻り値は SAD の値になる (数)

sad.register('ShowOrbit', show_orbit);
```
```
%%sad --continue
Do[
  n = ShowOrbit[{0.1, 0.3, 0.2, 0.5, 0.4 * i}, title->"step"//ToString[i]];
  Print["step ", i, ": ", n, " points"],
  {i, 1, 2}];
```
(2 枚の図と、`step 1: 5 points`・`step 2: 5 points` が出ます。)

**(b) SAD の描画関数 `OpticsPlot` の図を、notebook に残す。** `DisplayFunction->Identity` で、描かずに、描画の式 (`Graphics`) を変数に入れ、Python のセルで matplotlib の図にします。
```
%%sad --continue
g = OpticsPlot[{{"BX","BY"},{"EX"}}, PlotLabel->"FODO ring 3 GeV", DisplayFunction->Identity];
```
```python
from pysad import mpl_display
mpl_display.render(sad.interp, sad.interp.get('g'))          # セルの最後の式にすると、図が出る
```
`DRAW`・`OpticsPlot` を `%%sad` のセルに直接書いたときは、図がセルの下にそのまま出ます (`%load_ext pysad.notebook` のあと。PNG にして出すので、matplotlib の backend に依りません。[`12_pysad_api.md`](12_pysad_api.md) §11b、[`21_graphics.md`](21_graphics.md) §5)。上の (b) は、図を Python の側で受け取って、加工・保存したいときの形です。

### 6.3 Python の制御プログラムに、SAD のシミュレーションの結果を反映する

Python で書いた制御プログラムが、SAD のシミュレーションで求めた値を、機器の設定値にして、制御系に書く形です。ここでは、5.2 で合わせた K1 を、電流に直して、偽の PV に書きます (`DRY_RUN` の間は、書きません)。
```python
PV = {'DEMO:QF:CUR': 10.0}                     # 偽の制御系 (四極の電源の電流の設定値)
DRY_RUN = True                                 # True の間は、書かない (記録だけ)
AMP_PER_K1 = 14.0                              # 仮の換算 [A / (1/m^2)]。本物は励磁曲線から決める

def apply_to_magnet(k1):
    current = k1 * AMP_PER_K1
    if DRY_RUN:
        print('[dry-run] caput DEMO:QF:CUR %.3f   (今の設定値 %.3f)' % (current, PV['DEMO:QF:CUR']))
        return current
    PV['DEMO:QF:CUR'] = current                # 本物では epics.caput(pv, current, wait=True)
    return current

k1 = sad.value('kc')                           # SAD のシミュレーションの結果 (5.2 で合わせた K1)
apply_to_magnet(k1)
```
```
[dry-run] caput DEMO:QF:CUR 10.128   (今の設定値 10.000)
```
換算の係数 `AMP_PER_K1` は、この実例の仮の値です (電源・磁石の特性で決まるもので、pysad は知りません)。`apply_to_magnet` を `sad.register('ApplyMagnet', apply_to_magnet)` で登録すれば、台本の中から `ApplyMagnet[kc]` と呼ぶこともできます (5.1 の形)。

## 7. どう動くか

- `sad.register` は、Python の関数を、プロセスで 1 つの登録の表 (`pysad.pyfunc.REGISTRY`) に入れます。`%%sad` は、実行のたびに、新しい SAD の解釈器 (`Interp`) を作りますが、`Interp.__init__` の最後で、その表の関数を、解釈器の組み込み関数の表 (`builtins`) に入れます。実行ずみの解釈器 (`--continue` の続き) には、登録のときに入れます。
- 台本が `名前[引数]` を評価するとき、引数が評価されて、Python の値に直され (`to_py`)、関数が呼ばれ、戻り値が SAD の値に直されます (`to_sad`)。ですから、`Do[]`・`If[]` の評価の順序は、SAD のままです。
- `sad.set` は、値を一時の変数に入れ、台本の `名前 = 値;` を実行します (値を文字列にしません)。
- `PythonEval["式"]` は、`eval` で評価し、`SyntaxError` なら `exec` で文として実行します。名前空間は、notebook では IPython の名前空間です (`%load_ext pysad.notebook` で結びつき、`%unload_ext` で元に戻ります)。

## 8. 注意・限界・未確認

- **使った条件**: Windows、Python 3.12.4、IPython 9.19.1、NumPy 2.5.4、matplotlib 3.11.2。ラティスは §3 (FODO リング、3 GeV、周長 105.6 m)。Python 3.9 (サーバと同じ古い版: NumPy 1.20.3・SciPy 1.7.1・Numba 0.54.0・IPython 7.27.0) でも、試験 (`test_python_in_sad.py`) は通りました。この文書の notebook の実行は、3.12 だけです。
- **任意の Python のコードが動きます** (notebook に自分で書くコードと同じ)。信頼できない台本を、`PythonEval[...]` や、登録した関数を呼ぶ形で、動かさないでください。
- **本物の EPICS での確認は、読み取りだけ・数個の PV だけです** (§6.1)。§6.1 の実例の制御系は辞書で作った偽のもので、PV の名前も偽です。書き込みは、本物では試していません (読み取り専用版は、書き込みの処理を持ちません)。
- VS Code の notebook・Colab の画面での図の表示は未確認です (確認した環境は JupyterLab 4.6 と Notebook 6.4: docs/31 §9.7)。`Return[]`・`Catch[]`・`Throw[]`・評価されない引数 (`Hold` 系) を渡す形、スレッドからの呼び出しは、確認していません。評価前の式は渡りません (評価した値だけが渡ります)。
- Python の関数の中から、同じ解釈器に `sad.run(...)` で、台本を流す (入れ子の実行) ことは、確認していません。台本の途中の Python の関数からは、`interp.get`・`interp.assign` で変数を読み書きするだけにしてください。
- 登録は、プロセスで 1 つの表です。カーネルを再起動すると消えるので、最初のセルの近くに書きます。
- SAD 自身の Python の組み込み (C のソース `tfPyInter_.c` の `PyEvalString[]`、`Tkinter.n` の `Python` (対話)) は、pysad では翻訳していません。名前がぶつからないよう、pysad の式の評価は `PythonEval` にしました。
- チューンを台本の中で合わせるとき、`CALC` の精度 (約 1e-8) より厳しい許容にしないでください (§5.2 の注意)。
- `sad.help('登録した名前')` は、まだ引けません (ヘルプの索引にあるのは `PythonEval` だけです)。

## 9. 関連

- [`12_pysad_api.md`](12_pysad_api.md) §11b (`%%sad`・`sad.value`・`sad.set`)・§11e (`sad.register`・`PythonEval`、規則と限界)
- [`21_graphics.md`](21_graphics.md) (`OpticsPlot`・`DRAW`・`MatplotlibDrawer`)
- 試験: `pysad/tests/script_tests/test_python_in_sad.py` (22 件。EPICS・matplotlib は偽の関数と Agg)、`test_epics_pyepics.py` (24 件。偽の IOC と pyepics。pyepics・caproto が無ければ skip)
- 表示まわりの便利機能 (`%%sad -q`・`sad.table`・図の表示・`sad.zoom`・`sad.explore`): [`12_pysad_api.md`](12_pysad_api.md) §11b、例 `example/17_notebook/notebook_convenience.ipynb`
- 例: [`example/17_notebook/`](../example/17_notebook/README.md)
