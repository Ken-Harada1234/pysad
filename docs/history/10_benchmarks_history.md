# docs/27_benchmarks.md の履歴 (整理で書き換えた行の変更前の全文)


## 2026-11-29 の整理 (文書の点検で書き換えた行の変更前の全文)


### 元の節: 27. ベンチマーク一覧 — SAD (K64) と pysad の照合

最終更新: 2026-11-17 の表 (§3)。§5.1 の試験件数は最新の通し。


### 元の節: 5.1 最新の通し (回帰と全試験)

- 全試験 (pytest。`py -3.12 -m pytest pysad/tests -q --ignore=pysad/tests/script_tests/test_bend_feeddown.py --ignore=pysad/tests/script_tests/test_coord.py --ignore=pysad/tests/script_tests/test_sext_radiation.py`): **2842 通過・14 skip・失敗 0** (2856 件収集。2026-11-26、ファイル単位の 8 並列 (約 15 分) と、遅い `test_fitp_final_solution_matches_gs_k64[five]` (約 48 分) の単独の実行の合計)。gs との数値比較の試験は k64 モード (既定の v2 でなく `PYSAD_COMPAT=k64`) で走る (`pysad/tests/script_tests/conftest.py` が既定を k64 にする。docs/28)。

  - `PYSAD_SLOW=1` で遅い試験 (CSR の MakeZL、約 7 分) も走る。通常の全試験 (2521 通過) にはこれは含まれない。

