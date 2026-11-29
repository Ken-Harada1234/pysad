# 18. 他のコードのラティスの読み書き (MAD-X・elegant・Ocelot・AT)

pysad のラティスを、MAD-X・elegant・Ocelot・AT の形式で書き出し、他のコードで同じラティスの光学を計算して比べる (互換チェック) 例です。逆に、他のコードのラティスを読み込んで pysad で計算することもできます。
使い方・単位と SAD との対応・確認した範囲・限界は [`docs/37_lattice_io.md`](../../docs/37_lattice_io.md)、API は [`docs/12_pysad_api.md`](../../docs/12_pysad_api.md) §11d です。

| ファイル | 内容 |
|---|---|
| [`k2_tracking/`](k2_tracking) | 六極 K2 の符号と大きさの確認。六極の有無の差 Δξ を、MAD-X の PTC・elegant・pyAT・Ocelot の追跡 (δ = ±2e-3) + FFT のチューンの傾きで比べる (`gen.py` → `orbit.py` → `run_*.py`。使い方は docs/37 §4) |
| [`compare_codes.py`](compare_codes.py) | FODO・ASTRID2・PF・KEK-LS のラティスを各形式で書き、見つかった外部のコード (MAD-X の PTC・elegant・pyAT・Ocelot) で光学を計算して、pysad と比べる。書いて読み直した結果も出す |

## 使い方

Python から:

```python
import pysad
lat = pysad.import_lattice('ring.madx', line='ring')        # MAD-X の deck を読む (形式は拡張子で判定)
lat.export('ring.lte', momentum_eV=3e9)                      # elegant の .lte に書く (戻り値は警告の一覧)
pysad.convert_lattice('ring.madx', 'ring.json')              # AT (pyAT) の JSON に変換
```

SAD の台本から (FFS):

```
FFS;
ImportLattice["ring.madx", Format->"MADX", Line->"ring", Name->"RING", Use->True];
CELL; CALC;
ExportLattice["ring.lte", Momentum->3e9];
```

コマンドから:

```
pysad-convert ring.sad ring.madx --momentum 3e9
```

## 比較の再現

```
py -3.12 compare_codes.py FODO,ASTRID2,PF,KEKLS 出力フォルダ
```

外部のコードは、環境変数 `PYSAD_MADX` (MAD-X の実行ファイル。PTC つきの 5.x)・`PYSAD_PYAT_PYTHON` (pyAT の入った python)・`PYSAD_OCELOT_PYTHON` (Ocelot の入った python) で場所を指定します (elegant は WSL の `~/elegant/env.sh`)。
見つからないコードは skip します。

## 確認した範囲と限界

- 条件: Windows、MAD-X 5.09.01 (PTC つき)・elegant 2026.4.0 (WSL)・pyAT 0.9.0・Matlab AT 2.6・Ocelot 24.12.0。4 つのリング (電子、0.58〜3 GeV、周長 45.7〜570.7 m)。
- チューンは、全コードで 3e-8 以内で一致します (AT は積分の刻み数 `steps=100`。既定の 10 では 3e-6)。
- クロマティシティは、MAD-X の PTC・elegant の `SBEN` と 2e-5 以内で一致します。MAD-X の通常の `twiss`・elegant の `CSBEND`・Xsuite・AT の既定の BEND は、偏向磁石の端や模型の違いで差が出ます (docs/37 §4)。
- Ocelot は、チューンと、六極の寄与 Δξ (追跡 + FFT。2 次の写像) を比べました。RF の位相は φ = 0 だけ確認しました。Matlab 版 AT は pysad が書いた `.m` を読めて、チューンが一致することを確認しました (このスクリプトは Matlab を使いません)。
- 要素の誤差・スキュー成分・tilt・ソレノイド・キッカーなどは書きません (警告します)。外部のラティスの BEND の K1 は B' 一様の定義で、pysad で使うには `compat.set_bend_k1_def('lin')` (v2 のみ) が要ります。
- 他の OS、陽子・イオン、RF・放射・スピンの解析は未確認です。
