# -*- coding: utf-8 -*-
"""K64 の既定の乱数 (プラグイン "SAD": seed ← 48828125·seed mod 2^32) だけを取り出して、追跡の量子励起 (FLUC ON) と同じ手順で光子を
抽出し、「刻み w 個ぶんの光子のエネルギーの和」の統計を、理想的な値 (複合ポアソン分布) と比べる (13 章 §6.4 の (7))。

手順 (K64 の tdusrn の v2 の形。光子数の打ち切り (§4.9) は無し): 刻みごとに一様乱数 p を 1 個引き、ポアソン分布の逆関数で光子数を決める。
光子 1 個ごとに、エネルギーの抽出の式 drndsr に乱数を 1 個、位置の乱数を 1 個引く。1 刻みの期待光子数は ASTRID2 の偏向磁石 (0.58 GeV、
1 mrad の刻み) の 0.011947。w = 524 が偏向磁石 1 台、w = 6288 がリング 1 周 (12 台) にあたる。

調べること:
  (a) 乱数の周期 (奇数の種から元の種に戻るまでの回数)。
  (b) w を変えたときの、和の分散 / (期待光子数 × <x²>)。理想は 1。周期のほぼ全部を使う個数で調べる。
  (b2) 周期より多く引いたとき (同じ列の繰り返し) に、分散の比が列ごとに決まった値に留まること。
  (c) 同じ統計を numpy の乱数 (PCG64) で取ったもの (手順の確認)。
  (d) 実際の追跡 (ASTRID2・PF の 1 周) が引く乱数の数。

使い方: py -3.12 physics_guide/scripts/rad_11_k64_random_generator_fluc_statistics.py   (出力は physics_guide/outputs/ の同じ名前の .out.txt。1〜2 分)
"""
import io
import math
import os
import sys

import numpy as np
from numba import njit

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'outputs', 'rad_11_k64_random_generator_fluc_statistics.out.txt')
lines = []


def out(s=''):
    lines.append(s)
    print(s)
    sys.stdout.flush()


@njit(cache=False)
def period(seed):
    s = seed
    n = 0
    while True:
        s = (48828125 * s) % 4294967296
        n += 1
        if s == seed or n > 5000000000:
            return n


@njit(cache=False)
def drndsr_p(p):
    if p < 0.658:
        p2 = p * p
        return (((0.41841680 * p2 + 0.14175015) * p2 + 0.30528148) * p2 + 0.53520052) * p2 * p
    q = 1.0 - p
    if q > 0.0297:
        return (((-0.32809490 * q + 0.20653610) * q + 0.011920005) / (((q + 0.88765651) * q + 0.19270658) * q + 0.0033141692))
    t = -math.log(q)
    return (674.99117 * t + 148.32871) / ((t - 225.45670) * t - 692.23986) + t


@njit(cache=False)
def run_lcg(seed, anp, w, nwin):
    """w 刻みの和を nwin 個。戻り値: 和の平均・分散、光子数の平均・分散、光子 1 個の <x>・<x²>、引いた乱数の数"""
    s = seed
    p0 = math.exp(-anp)
    s1 = 0.0
    s2 = 0.0
    n1 = 0.0
    n2 = 0.0
    e1 = 0.0
    e2 = 0.0
    ndraw = 0
    for iw in range(nwin):
        tot = 0.0
        cnt = 0.0
        for k in range(w):
            s = (48828125 * s) % 4294967296
            p = ((s - 4294967296 if s >= 2147483648 else s) + 2147483648.0) * (1.0 / 4294967296.0)
            ndraw += 1
            pn = p0
            x = 1.0
            an = 0.0
            for _ in range(10000):
                if p <= pn:
                    break
                an += 1.0
                x = x * anp / an
                pn = pn + x * p0
                s = (48828125 * s) % 4294967296
                e = drndsr_p(((s - 4294967296 if s >= 2147483648 else s) + 2147483648.0) * (1.0 / 4294967296.0))
                s = (48828125 * s) % 4294967296
                ndraw += 2
                tot += e
                e1 += e
                e2 += e * e
                cnt += 1.0
        s1 += tot
        s2 += tot * tot
        n1 += cnt
        n2 += cnt * cnt
    m = s1 / nwin
    mn = n1 / nwin
    return m, s2 / nwin - m * m, mn, n2 / nwin - mn * mn, e1 / n1, e2 / n1, ndraw


@njit(cache=False)
def _drn_vec(u):
    o = np.empty(u.size)
    for i in range(u.size):
        o[i] = drndsr_p(u[i])
    return o


def run_good(rng, anp, w, nwin):
    cnt = rng.poisson(anp * w, nwin)
    idx = np.repeat(np.arange(nwin), cnt)
    e = _drn_vec(rng.random(idx.size))
    tot = np.zeros(nwin)
    np.add.at(tot, idx, e)
    return tot.mean(), tot.var(), cnt.mean(), cnt.var(), e.mean(), (e * e).mean()


ANP = 0.011947
M1, M2 = 0.3079241, 0.4074140      # drndsr の <x>・<x²> (数値積分。rad_07)
P30 = 2 ** 30
out('K64 の既定の乱数 (seed ← 48828125·seed mod 2^32) での、FLUC の光子の抽出の統計')
out()
out('(a) 周期 (元の種に戻るまでの回数)')
for seed in (17, 12345, 3, 20261207):
    n = period(seed)
    out('  種 %9d (mod 8 = %d): %d = 2^%.3f' % (seed, seed % 8, n, math.log2(n)))
out('  (種を 8 で割った余りが 1・5 の列と 3・7 の列の 2 本があり、どちらも長さ 2^30 = %d)' % P30)
out()
out('(b) 刻み w 個の和の統計 (1 刻みの期待光子数 %.6f)。個数は、引く乱数が周期のほぼ 1 回ぶんになるように選ぶ' % ANP)
out('    w       個数     乱数/2^30  種          光子数: 平均/期待  分散/平均   光子 1 個: <x>/式  <x²>/式    和: 平均/期待   分散/(N<x²>)')
for w in (100, 524, 2000, 6288, 20000, 60000):
    nwin = int(P30 / (w * (1.0 + 2.0 * ANP)))
    for seed in ((17, 12345, 3) if w in (524, 6288) else (17,)):
        m, v, mn, vn, e1, e2, nd = run_lcg(seed, ANP, w, nwin)
        ex = ANP * w
        out('  %6d  %8d   %.3f     %-9d   %.5f            %.4f      %.5f           %.5f    %.5f        %.4f' % (
            w, nwin, nd / P30, seed, mn / ex, vn / mn, e1 / M1, e2 / M2, m / (ex * M1), v / (ex * M2)))
out()
out('(b2) 周期より多く引いたとき (同じ乱数列の繰り返し)。w = 6288、列 A (種 mod 8 = 1・5) と列 B (3・7)')
for seed, lab in ((17, 'A'), (12345, 'A'), (20261205, 'A'), (3, 'B'), (20261207, 'B')):
    row = []
    for nwin in (160000, 300000, 600000):
        m, v, mn, vn, e1, e2, nd = run_lcg(seed, ANP, 6288, nwin)
        row.append('%d 個 (周期の %.2f 倍) %.4f' % (nwin, nd / P30, v / (ANP * 6288 * M2)))
    out('  列 %s、種 %-9d: 和の分散/(N<x²>) = %s' % (lab, seed, '、'.join(row)))
out('  (理想的な乱数なら、個数を増やすと 1 に近づく: 統計の誤差は 16 万個で ±0.36%、60 万個で ±0.19%。この乱数では、列ごとに決まった値に留まる)')
out()
out('(c) numpy の PCG64 で同じ統計 (光子数はポアソン分布、エネルギーは同じ式)')
rng = np.random.default_rng(20261204)
for w in (524, 6288, 60000):
    nwin = int(P30 / (w * (1.0 + 2.0 * ANP)))
    m, v, mn, vn, e1, e2 = run_good(rng, ANP, w, nwin)
    ex = ANP * w
    out('  %6d  %8d                           %.5f            %.4f      %.5f           %.5f    %.5f        %.4f' % (
        w, nwin, mn / ex, vn / mn, e1 / M1, e2 / M2, m / (ex * M1), v / (ex * M2)))
# (d) 追跡が 1 周で引く乱数の数: 種の進み (合同法を何回進めたか) から数える
@njit(cache=False)
def steps(s0, s1, nmax):
    s = s0 % 4294967296
    t = s1 % 4294967296
    for n in range(nmax):
        if s == t:
            return n
        s = (48828125 * s) % 4294967296
    return -1


ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, ROOT)
os.environ.setdefault('PYSAD_QUIET', '1')
import warnings
warnings.simplefilter('ignore')
from pysad import compat
from pysad.trksetup import TrackSetup
import pysad.track6 as T6

out()
out('(d) FLUC ON の追跡が 1 周で引く乱数の数 (粒子 2000 個を 1 周追跡して、種が何回進んだかを数える。RFSW ON)')
for lab, rel in (('ASTRID2 (0.58 GeV。偏向磁石 12 台が勾配つき)', ('example', 'astrid', 'lattice', 'ASTRID2_v01_01.sad')),
                 ('PF (2.5 GeV。偏向磁石 28 台が勾配なし)', ('example', 'pf', 'lattice', 'pf_2005_036nmrad.sad'))):
    src = io.open(os.path.join(ROOT, *rel), encoding='utf8', errors='replace').read()
    for mode in ('v2', 'k64'):
        compat.set_mode(mode)
        st, ffs = TrackSetup.from_source(src, 'RING', rad=True, rfsw=True, fluc=True, alost=0.1)
        st.seed = None
        T6.RNG.restore(20261205)
        s0 = int(T6.RNG.seed)
        tr = st.make_run(np.zeros((2000, 6)), alost=1e30, zlost=1e30)
        with np.errstate(all='ignore'):
            tr.segment(1, len(st.els) + 1)
        s1 = int(tr.rs[0]) if hasattr(tr, 'rs') else int(T6.RNG.seed)          # 追跡の中の乱数の状態
        n = steps(s0, s1, P30)
        out('  %s、%s: 粒子 1 個・1 周あたり %.0f 個。周期 2^30 を使い切るのは %.1f 万粒子・1 周' % (lab, mode, n / 2000.0, P30 / (n / 2000.0) / 1e4))
compat.set_mode('v2')
io.open(OUT, 'w', encoding='utf8', newline='\n').write('\n'.join(lines) + '\n')
