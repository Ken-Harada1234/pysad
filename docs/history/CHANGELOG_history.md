# CHANGELOG.md の履歴 (書き換えた節の変更前の全文)

以下は、2026-11-29 の整理で CHANGELOG.md の最後の節を書き換えたときの、変更前の全文 (v2.1.0 のころの「次の版」の候補)。文書番号は旧い (対応は docs_renumbering.md)。

## 次の版 (v2 系の続き)

v2.1.0 の続きは `main` で進める。v1 系の保守 (翻訳の漏れ・誤りの修正) が必要になったら、`v1.0.0` から `v1` ブランチを切る。

- 今後の候補 ([`docs/47_v2_changes.md`](docs/47_v2_changes.md) の v2.1.0 の (d) の要判断・未解決と、[`docs/46_unimplemented_and_unverified.md`](docs/46_unimplemented_and_unverified.md) の残り):
  - 要判断: tradke の符号 (B111) と RADTAPER の追跡の重み (K64 の作者の意図の裏づけが無い)、複素の特殊関数の k64 モードの値 (gs の誤った値を再現するか)、`Polarization` の追跡との差 (軌道の非線形をどう式に入れるか)、`SynchroBetaEmittance` の大きなリング A の不一致 (B128)、v2 の Emittance[] と RADINT の矩形磁石の差、DELCOR の規格化の意図 (B99)、MEASURE・TRCOD と gs の比較 (gs が動かないので別の参照が要る)、CSROYMatrix の gs の wrongtype を k64 で再現するか。
  - 未対応: TrackParticles の F1 (ANGLE=0 の BEND・MULT)、MULT の AE1・AE2・`FB1/FB2` の `tblfre`、SOL 領域内の光子・領域内の四極のずれの POL の追跡、POL + TRPT + 加速の SOL 領域内・RF つき MULT・TCAVI、`DAPWIDTH` の窓、MAIN の TRACK の FOURIER (NAFF で代用)、`Parallelize` の Windows の並列、UND の端の磁極の整形、BOUND=0 の SOL の CALC。
  - 残る gs との差と未確認 (docs/46): gs 側の問題で比べられないもの (B49・B51・B60・B68・B133 ほか)、DETR ≥ 1 の INS と MEASURE、SP8 (大きなリング B、8 GeV) の確認、K3 が強い MULT リングの CALC の閉軌道、PSPAC の粗いメッシュの gs との差。
- v1 との差は、v2 のリリースノートに「v1 と結果が変わるもの」として一覧にする (v2.0.0 は上の節と docs/47 の v2.0.0 の節、v2.1.0 は docs/47 の v2.1.0 の節)。
