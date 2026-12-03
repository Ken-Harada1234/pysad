"""Literal translation of the default `SAD` random-number plugin of K64 (`random_plugin_sad.c`), including Random and GaussRandom.
sadrandom.py — SAD (K64) の既定の乱数プラグイン "SAD" の直訳 (src/random_plugin_sad.c)

- 32 bit 符号付き合同法: seed ← 48828125·seed (mod 2^32, int32 で折り返し)。SeedRandom[n] は
  seed = |n/2|·2+1 (奇数化)。FFS 開始時の種は 17 (SADHelp: 「初期値 17」)。
- Random[] / tran(): [0,1) = (seed + 2^31)/2^32
- GaussRandom[] / tgauss(): Box–Muller。φ = seed·π/2^31、ρ = sqrt(−2 log(seed/2^32 + 0.5))。
  ρ cos φ を返し、ρ sin φ を次回用に保持 (filled/next)。|値| > GCUT は棄却。
- SeedRandom[] の戻り {"SAD", seed, filled, next(2 語)} に対応する dump()。

追跡の FLUC (tradkfn / tdusrn / drndsr) はこの一様乱数を引く。SAD と同じ順で引けば同じ数列になる。
"""
from __future__ import annotations

import math

_A = 48828125
_M32 = 1 << 32
_M31 = 1 << 31


def _lcg(seed: int) -> int:
    s = (_A * seed) % _M32
    return s - _M32 if s >= _M31 else s


class SadRandom:
    """Reproduction of the SAD random number generator (linear congruential, with Gaussian pairs); seed is an integer.
    SAD の乱数発生器の再現 (線形合同法、ガウス分布は 2 個組)。seed は整数。"""
    def __init__(self, seed: int = 17):
        self.restore(seed)

    # random_plugin_sad.c restore_internal_state (length 1)
    def restore(self, seed: int):
        """Reset the generator state from the integer seed (as random_plugin_sad.c restore_internal_state); discards a cached Gaussian value.
        整数 seed から発生器の状態を戻す (random_plugin_sad.c の restore_internal_state と同じ)。保存していたガウス値は捨てる。"""
        seed = int(seed)
        if seed < 0:
            self.seed = -(abs(seed // 2 if seed % 2 == 0 else -(-seed // 2)) * 2 + 1)
        else:
            self.seed = abs(seed // 2) * 2 + 1
        # C の seed/2 は 0 方向への切り捨て
        q = abs(seed) // 2
        self.seed = -(q * 2 + 1) if seed < 0 else q * 2 + 1
        self.filled = False
        self.next = 0.0

    def dump(self):
        """Return the numeric part {seed, filled, next} of the value returned by `SeedRandom[]`.
        SeedRandom[] の戻りの数値部分 {seed, filled, next} 相当"""
        return (self.seed, 1 if self.filled else 0, self.next)

    # RANDOM_UNIFORM0: [0, 1)   (tran(), Random[])
    def uniform0(self) -> float:
        """Return one uniform random number in [0, 1) (RANDOM_UNIFORM0).
        [0, 1) の一様乱数を 1 つ返す (RANDOM_UNIFORM0)。"""
        self.seed = _lcg(self.seed)
        return (self.seed + 2147483648.0) * (1.0 / 4294967296.0)

    tran = uniform0

    # RANDOM_UNIFORM: (0, 1)
    def uniform(self) -> float:
        """Return one uniform random number in the open interval (0, 1) (RANDOM_UNIFORM).
        (0, 1) の一様乱数を 1 つ返す (RANDOM_UNIFORM)。"""
        self.seed = _lcg(self.seed)
        return (self.seed + 2147483648.5) * (1.0 / 4294967296.0)

    # RANDOM_GAUSS (GCUT 付き)。n 個まとめて生成 (length の扱いが C と同じになるように)
    def gauss(self, n: int = 1, gcut: float = 1.0e300):
        """Return n Gaussian random numbers (a list; values with |x| > gcut are redrawn); the second of each pair is cached.
        ガウス乱数を n 個返す (リスト。|x| が gcut を超えた値は引き直す)。2 個組の残りは保存する。"""
        out = []
        i = 0
        while i < n:
            if not self.filled:
                self.seed = _lcg(self.seed)
                x = self.seed * (math.pi / 2147483648.0)
                self.seed = _lcg(self.seed)
                y = math.sqrt(-2.0 * math.log(self.seed * (1.0 / 4294967296.0) + 0.5))
                out.append(y * math.cos(x))
                i += 1
                if abs(out[-1]) > gcut:
                    out.pop()
                    i -= 1
                if i < n:
                    out.append(y * math.sin(x))
                    i += 1
                    if abs(out[-1]) > gcut:
                        out.pop()
                        i -= 1
                else:
                    self.next = y * math.sin(x)
                    self.filled = True
            else:
                out.append(self.next)
                self.filled = False
                self.next = 0.0
                i += 1
                if abs(out[-1]) > gcut:
                    out.pop()
                    i -= 1
        return out if n != 1 else out[0]

    tgauss = gauss

    # RANDOM_PARABOLA (random_plugin_sad.c, USE_PARABOLA_TRANSFORM なし): x∈[-1,1), y∈[0,1) を x² ≤ y まで引き直す
    def parabola(self, n: int = 1):
        """Return n random numbers from the parabolic distribution (a single float when n is 1, else a list).
        放物線分布の乱数を n 個返す (n=1 なら数 1 つ、それ以外はリスト)。"""
        out = []
        for _ in range(n):
            while True:
                self.seed = _lcg(self.seed)
                x = self.seed * (1.0 / 2147483648.0)
                self.seed = _lcg(self.seed)
                y = self.seed * (1.0 / 4294967296.0) + 0.5
                if not (x * x > y):
                    break
            out.append(x)
        return out if n != 1 else out[0]


# ---------------------------------------------------------------------------
# drndsr.f: 放射スペクトルの乱数 (横谷の逆関数近似) と光子数 (tdusrn)
# ---------------------------------------------------------------------------

def drndsr(rng: SadRandom) -> float:
    """Draw a random x = (photon energy)/(critical energy) with drndsr, consuming one tran() call.
    drndsr: x = (光子エネルギー)/(臨界エネルギー) の乱数。tran() を 1 回引く"""
    p = rng.tran()
    if p < 0.658:
        p2 = p * p
        return (((0.41841680 * p2 + 0.14175015) * p2 + 0.30528148) * p2 + 0.53520052) * p2 * p
    q = 1.0 - p
    if q > 0.0297:
        return (((-0.32809490 * q + 0.20653610) * q + 0.011920005)
                / (((q + 0.88765651) * q + 0.19270658) * q + 0.0033141692))
    t = -math.log(q)
    return (674.99117 * t + 148.32871) / ((t - 225.45670) * t - 692.23986) + t


_CUTOFF = 0.9999
_NPMAX = 10000


def tdusrn(rng: SadRandom, anp: float):
    """Emit photons for the expected photon number anp (Poisson) as in tdusrn; return dph, r1, r2 and the photon count an.
    tdusrn: 期待光子数 anp のポアソン分布で光子を出し、
    dph = Σ u_n/uc, r1 = Σ r_n u_n / Σ u_n, r2 = Σ r_n² u_n / Σ r_n u_n / 2, an = 光子数。
    乱数は p (1 回) と光子ごとに drndsr (1 回) + r (1 回)。"""
    from . import compat
    if compat.v2() and not math.isfinite(anp):
        rng.tran()              # v2 (B10): 非有限の anp では光子を出さない (K64 は NaN で 10000 回まわる)
        return 0.0, 0.0, 0.0, 0.0
    v2 = compat.v2()
    p0 = math.exp(-anp)
    pn = p0
    p = rng.tran()
    r1 = r2 = an = dph = 0.0
    x = 1.0
    for _ in range(_NPMAX):
        if p <= pn:
            break
        an += 1.0
        x = x * anp / an
        pn = pn + x * p0
        dph1 = drndsr(rng)
        dph += dph1
        r = rng.tran()
        r1 += r * dph1
        r2 += r * r * dph1
        # v2 (B347): 打ち切りを外す。K64 は、光子を 1 個足したあと累積確率 pn が 0.9999 を超えると止めるので、期待光子数 anp が小さい刻み
        # (anp < 0.0141 では 1 刻みに最大 1 個) で、光子数の平均が anp (1 − anp/2) に減り、放射の損失と量子励起が最大 0.7%・1% 小さくなる
        if pn > _CUTOFF and not v2:
            break
    if r1 != 0.0:
        r2 = r2 / r1 * 0.5
        r1 = r1 / dph
    return dph, r1, r2, an


def tdusrnpl(rng: SadRandom, anp: float):
    """Same as tdusrn (drndsr.f tdusrnpl), also returning per-photon energy dpr (in uc units) and position rph (0..1).
    drndsr.f tdusrnpl (tdusrn と同じ乱数の引き方で、光子ごとのエネルギー dpr (uc 単位) と位置 rph (0..1) も返す)。
    戻り (dph, r1, r2, an, dpr, rph)"""
    from . import compat
    if compat.v2() and not math.isfinite(anp):
        rng.tran()
        return 0.0, 0.0, 0.0, 0.0, [], []
    v2 = compat.v2()
    p0 = math.exp(-anp)
    pn = p0
    p = rng.tran()
    r1 = r2 = an = dph = 0.0
    x = 1.0
    dpr = []
    rph = []
    for _ in range(_NPMAX):
        if p <= pn:
            break
        an += 1.0
        x = x * anp / an
        pn = pn + x * p0
        dph1 = drndsr(rng)
        dph += dph1
        r = rng.tran()
        r1 += r * dph1
        r2 += r * r * dph1
        dpr.append(dph1)
        rph.append(r)
        # v2 (B347): 打ち切りを外す。K64 は、光子を 1 個足したあと累積確率 pn が 0.9999 を超えると止めるので、期待光子数 anp が小さい刻み
        # (anp < 0.0141 では 1 刻みに最大 1 個) で、光子数の平均が anp (1 − anp/2) に減り、放射の損失と量子励起が最大 0.7%・1% 小さくなる
        if pn > _CUTOFF and not v2:
            break
    if r1 != 0.0:
        r2 = r2 / r1 * 0.5
        r1 = r1 / dph
    return dph, r1, r2, an, dpr, rph
