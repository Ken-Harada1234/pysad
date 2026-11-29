# 六極 K2 の符号と大きさの確認 (追跡 + FFT)

六極をすべて 0 にしたリングとの差 Δξ = ξ(六極あり) − ξ(六極なし) を、δ = ±2e-3 の粒子の追跡 (RF なし、4 次元、2048 周、閉軌道から 1e-5 m) と窓つき FFT のチューンの傾きで求め、行列の値と比べます。結果と読み方は [`docs/37_lattice_io.md`](../../../docs/37_lattice_io.md) §4 です。

| ファイル | 内容 |
|---|---|
| `gen.py` | pysad のラティス (ASTRID2・PF。RF なし、六極あり・なし) を、各形式で書く |
| `orbit.py` | pyAT で δ = ±2e-3 の閉軌道 (出発点) を求める (pyAT の入った python で走らせる) |
| `run_madx.py`・`run_elegant.py`・`run_ocelot.py` | 各コードで追跡して Δξ を出す (MAD-X は PTC の `ptc_track`、elegant は WSL、Ocelot は 2 次の写像 `SecondTM`) |
| `common.py` | FFT のチューン・設定 (δ・周回数・振幅) |

```
py -3.12 gen.py ASTRID2 PF
C:\Users\coding\venvs\collective312\Scripts\python.exe orbit.py ASTRID2 PF
py -3.12 run_madx.py ASTRID2 PF
py -3.12 run_elegant.py ASTRID2 PF
py -3.12 run_ocelot.py ASTRID2 PF        (PF は約 35 分)
```

作業フォルダは環境変数 `PYSAD_K2T` (既定は一時フォルダの `pysad_k2_tracking`)。MAD-X の実行ファイルは `PYSAD_MADX`。
限界: 振幅 1e-5 m の追跡なので、振幅依存のチューンシフトは見ていない。八極・薄い MULT の符号は確認していない。MAD-X・elegant・Ocelot の追跡は、ASTRID2・PF の 2 リングだけ。
