# -*- coding: utf-8 -*-
r"""スピンの側帯の項 (位相の変調を入れた脱偏極率) の導出の各段の確認 (15_spin.md §8.1)。

玩具の 1 周の模型: 軌道 x_{n+1} = M x_n + ξ_n (M: 減衰つきの 3 つの回転、ξ ~ N(0, B))、
スピン s_{n+1} = exp(-[D x_n]×) R s_n (R: n0 のまわりの角 μ の回転、D: 3×6 の行列)。
減衰の強さを f 倍 (1 周の減衰と励起 B をともに f 倍。平衡の分布は同じ)、位相の変調の大きさを mod 倍にできる。

(a) 1 要素の式: α = s·(m + i l) について α' = e^{i p·x} α + g·x (p = -n·D、g = i (m + i l)·D)。厳密な回転との差は 2 次。
(b) 不変な場 α*(x) = -Σ_k e^{-iμk} e^{-iS_k} G·M^k x が α*(M x) = e^{iμ} (e^{iP·x} α*(x) + G·x) を満たす。
(c) 勾配 ∂α*/∂x = -Σ_k e^{-iμk} e^{-iS_k} [G M^k - i (G M^k x) Q_k] と数値微分。
(d) 変調なし (P = 0) の極限: α* = -G (1 - e^{-iμ} M)^{-1} x。
(e) 跳び 1 回の応答: 1/2 <|α*(x+ξ) - α*(x)|²> と、勾配の 1 次の式 1/2 <(∂α*/∂x) B (∂α*/∂x)†>。
(f) モンテカルロ: 1/2 <|α_n - α*(x_n)|²> の 1 周あたりの増え方と式の比を、減衰の強さ f を変えて。
(g) 同じ模型を pysad の spin.sideband_depolarization (要素 1 個) に渡した値。
実行時間は数分 ((f) の f = 0.1 が長い)。
"""
import math
import _common as C

C.start(__file__)
import numpy as np


def rot2(mu, a):
    c, s = math.cos(mu), math.sin(mu)
    return math.exp(-a) * np.array([[c, s], [-s, c]])


def expm3(w):
    """回転 exp([w]×) (Rodrigues の式)"""
    th = np.linalg.norm(w)
    if th == 0:
        return np.eye(3)
    k = w / th
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + math.sin(th) * K + (1 - math.cos(th)) * K @ K


TUNES = (0.31, 0.22, 0.03)


class Model:
    def __init__(self, f=1.0, mod=1.0, tol=1e-10):
        rng0 = np.random.default_rng(20261203)
        self.damps = (0.010 * f, 0.012 * f, 0.020 * f)
        M = np.zeros((6, 6))
        for j in range(3):
            M[2 * j:2 * j + 2, 2 * j:2 * j + 2] = rot2(2 * math.pi * TUNES[j], self.damps[j])
        self.M = M
        self.B = np.diag([1.0, 1.0, 0.5, 0.5, 2.0, 2.0]) * 1e-8 * f      # 1 周の量子励起の共分散
        self.n0 = np.array([0.0, 1.0, 0.0])
        self.m0 = np.array([1.0, 0.0, 0.0])
        self.l0 = np.cross(self.n0, self.m0)
        self.mu = 2 * math.pi * 0.236
        self.R = expm3(self.mu * self.n0)                                # m1 = R m0 = cos μ m0 + sin μ l0
        self.m1, self.l1 = self.R @ self.m0, self.R @ self.l0
        D = rng0.normal(size=(3, 6)) * 3.0
        D[:, 4:] *= 8.0                                                  # 縦 (z, δ) への依存を大きくする
        D[1, 4:] *= 25.0 * mod                                           # n0 (= y) 成分の縦への依存 = 位相の変調 p
        self.D = D
        self.P = -(self.n0 @ D)                                          # 要素 1 個: P = p (R n0 = n0)
        self.G = 1j * ((self.m1 + 1j * self.l1) @ D)                     # G = g
        Sig = np.zeros((6, 6))
        for _ in range(int(6000 / f)):
            Sig = M @ Sig @ M.T + self.B                                 # 平衡の共分散 Σ = M Σ M^T + B
        self.Sig = Sig
        w, V = np.linalg.eig(M)
        self.Vi = np.linalg.inv(V)
        self.K = int(math.log(tol) / math.log(np.abs(w).max())) + 1
        kk = np.arange(self.K)
        self.lamk = w[None, :] ** kk[:, None]
        self.geo = (1 - w[None, :] ** (kk[:, None] + 1)) / (1 - w[None, :])    # Σ_{t≤k} λ^t
        self.GV, self.PV = self.G @ V, self.P @ V
        self.GMk = (self.lamk * self.GV[None, :]) @ self.Vi              # G M^k
        self.Qk = (self.geo * self.PV[None, :]) @ self.Vi                # Σ_{t≤k} P M^t
        self.phs = np.exp(-1j * self.mu * kk)
        self.index = math.sqrt(self.P @ Sig @ self.P) / (2 * math.pi * TUNES[2])

    def astar(self, xs, modulate=True, grad=False, nb=200):
        """α*(x) と、grad が真なら ∂α*/∂x"""
        out = np.zeros(len(xs), complex)
        Gr = np.zeros((len(xs), 6), complex)
        for b in range(0, len(xs), nb):
            c = xs[b:b + nb] @ self.Vi.T
            gk = (c * self.GV[None, :]) @ self.lamk.T                    # G M^k x
            if modulate:
                ph = self.phs[None, :] * np.exp(-1j * np.real((c * self.PV[None, :]) @ self.geo.T))
            else:
                ph = np.broadcast_to(self.phs[None, :], gk.shape)
            out[b:b + nb] = -(ph * gk).sum(1)
            if grad:
                Gr[b:b + nb] = -(ph @ self.GMk)
                if modulate:
                    Gr[b:b + nb] += (1j * (ph * gk)) @ self.Qk
        return (out, Gr) if grad else out


rng = np.random.default_rng(7)
mdl = Model(f=0.3, mod=1.0)
M, B, Sig, P, G, mu = mdl.M, mdl.B, mdl.Sig, mdl.P, mdl.G, mdl.mu
print('模型: チューン %s、スピンの歳差 μ/2π = %.3f。(a)〜(e) は減衰 ×0.3 (1 周の減衰 %s)' % (TUNES, mu / (2 * math.pi), tuple(round(d, 4) for d in mdl.damps)))
print('  平衡の rms: ' + ' '.join('%.2e' % math.sqrt(Sig[i, i]) for i in range(6)))
print('  位相の変調: rms(P·x) = %.3f rad、変調指数 rms(P·x)/(2π νs) = %.2f' % (math.sqrt(P @ Sig @ P), mdl.index))

print('\n== (a) 1 要素: α\' = e^{i p·x} α + g·x と、厳密な回転 s\' = exp(-[D x]×) R s ==')
for scale in (1.0, 0.1):
    x = rng.normal(size=6) * np.sqrt(np.diag(Sig)) * scale
    al = (0.02 + 0.015j) * scale
    s = math.sqrt(1 - abs(al)**2) * mdl.n0 + al.real * mdl.m0 + al.imag * mdl.l0
    s1 = expm3(-(mdl.D @ x)) @ (mdl.R @ s)
    a_exact = s1 @ (mdl.m1 + 1j * mdl.l1)                               # 運ばれた基底 (m1, l1) で読む
    a_form = np.exp(1j * (P @ x)) * al + G @ x
    print('  振幅 ×%.1f: 厳密 %.8e%+.8ej   式 %.8e%+.8ej   差 %.1e (|α\'| = %.1e)'
          % (scale, a_exact.real, a_exact.imag, a_form.real, a_form.imag, abs(a_exact - a_form), abs(a_exact)))
print('  (振幅を 1/10 にすると差は 1/100 程度: 落とした項は 2 次)')

print('\n== (b) 不変性: α*(M x) = e^{iμ} (e^{iP·x} α*(x) + G·x)   (和は %d 項) ==' % mdl.K)
xs = rng.multivariate_normal(np.zeros(6), Sig, size=4)
lhs = mdl.astar(xs @ M.T)
rhs = np.exp(1j * mu) * (np.exp(1j * (xs @ P)) * mdl.astar(xs) + xs @ G)
for i in range(4):
    print('  試料 %d: 左辺 %.10e%+.10ej   右辺 %.10e%+.10ej   差 %.1e' % (i, lhs[i].real, lhs[i].imag, rhs[i].real, rhs[i].imag, abs(lhs[i] - rhs[i])))

print('\n== (c) 勾配の式と数値微分 ==')
a0, G0 = mdl.astar(xs, grad=True)
h = 1e-7
err = 0.0
for j in range(6):
    e = np.zeros(6); e[j] = h
    err = max(err, np.abs((mdl.astar(xs + e) - mdl.astar(xs - e)) / (2 * h) - G0[:, j]).max())
print('  ∂α*/∂x の最大の差 (4 試料 × 6 成分) = %.1e   (|∂α*/∂x| の最大 %.2e)' % (err, np.abs(G0).max()))

print('\n== (d) 変調なし: α* = -G (1 - e^{-iμ} M)^{-1} x ==')
Nlin = -G @ np.linalg.inv(np.eye(6) - np.exp(-1j * mu) * M)
print('  和と閉じた形の差 (4 試料) = %.1e' % np.abs(mdl.astar(xs, modulate=False) - xs @ Nlin).max())

print('\n== (e) 跳び 1 回の応答 (平衡分布 4000 点) ==')
Lc = np.linalg.cholesky(B)
big = rng.multivariate_normal(np.zeros(6), Sig, size=4000)
xi = rng.normal(size=(len(big), 6)) @ Lc.T
ab, Gb = mdl.astar(big, grad=True)
ex = 0.5 * np.mean(np.abs(mdl.astar(big + xi) - ab)**2)
lin1 = 0.5 * np.mean(np.abs(np.einsum('si,si->s', Gb, xi))**2)
rate_sb = 0.5 * np.mean(np.einsum('si,ij,sj->s', Gb, B, Gb.conj()).real)
rate_lin = 0.5 * (Nlin @ B @ Nlin.conj()).real
print('  厳密 1/2<|α*(x+ξ) - α*(x)|²> = %.4e   勾配の 1 次 (同じ ξ) = %.4e   1/2<G B G†> = %.4e' % (ex, lin1, rate_sb))
print('  変調なしの式 1/2 N B N† = %.4e   (変調ありはその %.2f 倍)' % (rate_lin, rate_sb / rate_lin))


def mc(m_, npart, nturn, n0t, every, seed=11):
    r = np.random.default_rng(seed)
    bg = r.multivariate_normal(np.zeros(6), m_.Sig, size=4000)
    _, Gg = m_.astar(bg, grad=True)
    form = 0.5 * np.mean(np.einsum('si,ij,sj->s', Gg, m_.B, Gg.conj()).real)
    Nl = -m_.G @ np.linalg.inv(np.eye(6) - np.exp(-1j * m_.mu) * m_.M)
    lin = 0.5 * (Nl @ m_.B @ Nl.conj()).real
    Lc_ = np.linalg.cholesky(m_.B)
    x = r.multivariate_normal(np.zeros(6), m_.Sig, size=npart)
    al = m_.astar(x)                                                     # 軸の上から始める
    pts = []
    for n in range(nturn + 1):
        if n >= n0t and (n - n0t) % every == 0:
            pts.append((n, 0.5 * np.mean(np.abs(al - m_.astar(x))**2), 0.5 * np.mean(np.abs(al)**2)))
        al = np.exp(1j * m_.mu) * (np.exp(1j * (x @ m_.P)) * al + x @ m_.G)
        x = x @ m_.M.T + r.normal(size=(npart, 6)) @ Lc_.T
    pts = np.array(pts)
    return lin, form, np.polyfit(pts[:, 0], pts[:, 1], 1)[0], np.polyfit(pts[:, 0], pts[:, 2], 1)[0]


print('\n== (f) モンテカルロ: 1 周あたりの 1/2<|α - α*(x)|²> の増え方と式 ==')
print('  減衰   変調指数  跳び/σ   変調なしの式   式 (変調あり)   追跡の傾き (α-α*)   追跡の傾き (α)   式/追跡')
for (f, mod, npart, nturn, n0t, every) in ((1.0, 1.0, 3000, 1500, 300, 100), (0.3, 1.0, 3000, 5000, 1000, 400),
                                            (0.1, 1.0, 2000, 15000, 3000, 1000), (0.3, 0.4, 3000, 5000, 1000, 400)):
    m_ = Model(f=f, mod=mod, tol=1e-9)
    lin, form, s_d, s_a = mc(m_, npart, nturn, n0t, every)
    print('  ×%-4g  %.2f      %.3f    %.3e      %.3e       %.3e           %.3e        %.2f'
          % (f, m_.index, math.sqrt(m_.B[5, 5] / m_.Sig[5, 5]), lin, form, s_d, s_a, form / s_d))

print('\n== (g) pysad の spin.sideband_depolarization (要素 1 個の模型、減衰 ×0.3) ==')
try:
    from pysad import spin as _sp
    r = _sp.sideband_depolarization([(M, B, mdl.R, mdl.D)], mdl.n0, Sig, us=big, tol=1e-10)
    print('  pysad: rate = %.4e /周   この台本の 1/2<G B G†> = %.4e /周   比 %.4f' % (r['rate'], rate_sb, r['rate'] / rate_sb))
    r0 = _sp.sideband_depolarization([(M, B, mdl.R, mdl.D)], mdl.n0, Sig, us=big, tol=1e-10, modulate=False)
    print('  pysad (modulate=False): %.4e /周   1/2 N B N† = %.4e /周   比 %.6f' % (r0['rate'], rate_lin, r0['rate'] / rate_lin))
    print('  (pysad は要素の出口 (x\' = M x) での勾配を使うので、平衡分布の点の取り方がこの台本とわずかに違う)')
except Exception as ex_:                                                 # pysad が無くても (a)〜(f) は動く
    print('  pysad を読めない:', ex_)
