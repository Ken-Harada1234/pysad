# -*- coding: utf-8 -*-
r"""ダクトの中の CSR の場の方程式 (K64 の CSRMatrix の差分行列) の確認 (17_collective.md §10.5)。

K64 の csrtest.f の行列 (pysad の直訳 csr.csrmat) を、導出した演算子と比べる。
  E_y (mode 33):  A = (1/(2k)) (r/ρ)² [∂_x² + (1/r) ∂_x + ∂_y²] + (k/2) ((r/ρ)² - 1),   r = ρ + x
  直線 (ρ = 0 と書く):  A = (1/(2k)) [∂_x² + ∂_y²]
場は ∂E/∂s = i A E で進む (固有値 ev に対して e^{i ev s})。

(a) 直線・矩形のダクト: 行列の固有値と、導波管のモードの式 ev = -(1/2k) [(pπ/a)² + (qπ/2b)²] (E_y: q は奇数、E_r: p ≥ 0・q は偶数でない…は (a) の表のとおり)。
(b) 曲がったダクト (E_y): 行列の内部の点の係数と、導出した演算子の差分の係数。
(c) 曲がったダクト (E_y): 行列の固有値と、動径方向の常微分方程式を独立に解いた固有値。直線からのずれと 1 次の摂動 k<x>/ρ。
(d) E_r (mode 22) と結合 (mode 23) の係数: 導出した (3/r) ∂_x と (2/r) ∂_y E_y。K64 の定数との差 (相対 1/(kρ)²)。
"""
import math
import _common as C

C.start(__file__)
import numpy as np
from pysad import csr

FUD = (1.0, 1.0, 1.0, 1.0)            # fudge0..3 = 1 (境界の補正なしの素の差分)


def mat(m, n, dx, dy, k, rho, mode, ic=None):
    pipe = [float(n)] * m
    ind, mm, n1 = csr.csrind(pipe)
    if ic is None:
        ic = m // 2
    A = csr.csrmat(ind, dx, dy, k, rho, FUD[0], FUD[1], FUD[2], FUD[3], 0.0, mode, mm, m, n1, ic)
    return np.array(A, dtype=float), ind, ic


print('== (a) 直線・矩形のダクト (幅 a = m dx、高さの半分 b = n dy、中央面 y = 0 で対称) ==')
m, n, a, b, k = 40, 20, 0.06, 0.02, 2000.0
dx, dy = a / m, b / n
for mode, name in ((33, 'E_y'), (22, 'E_r')):
    A, ind, ic = mat(m, n, dx, dy, k, 0.0, mode)
    ev = np.sort(np.linalg.eigvals(A).real)[::-1]
    # 離散の厳密な固有値。E_y: x は両端で 0 (sin)、y は中央面で奇・上の壁で ∂y = 0 → q 奇数。E_r: x は両端で ∂x = 0 (cos、p ≥ 0)、y は中央面で偶・上の壁で 0 → q 奇数
    lst = []
    for p in range(0, m + 1):
        for q in range(1, 2 * n, 2):
            if mode == 33 and p == 0:
                continue
            if mode == 22 and p == m:
                continue
            lam = -(1 / (2 * k)) * (4 / dx**2 * math.sin(p * math.pi / (2 * m))**2 + 4 / dy**2 * math.sin(q * math.pi / (4 * n))**2)
            cont = -(1 / (2 * k)) * ((p * math.pi / a)**2 + (q * math.pi / (2 * b))**2)
            lst.append((lam, cont, p, q))
    lst.sort(reverse=True)
    print('  %s (mode %d): 点の数 %d' % (name, mode, A.shape[0]))
    for i in range(4):
        print('    %d 番目: 行列 %.10f   離散の式 %.10f (p=%d, q=%d)   連続の式 -(1/2k)[(pπ/a)²+(qπ/2b)²] = %.10f'
              % (i + 1, ev[i], lst[i][0], lst[i][2], lst[i][3], lst[i][1]))
    print('    全固有値の、離散の式との最大の差 = %.1e' % np.abs(ev - np.array([t[0] for t in lst])[:len(ev)]).max())

print('\n== (b) 曲がったダクト、E_y (mode 33): 内部の点の係数 ==')
rho, k = 5.0, 2000.0
A, ind, ic = mat(m, n, dx, dy, k, rho, 33)
i, j = 27, 9
jm = ind[i, j] - 1
x = (i - ic - 0.5) * dx
r = rho + x
c2 = (r / rho)**2 / (2 * k)
pred = {'中心': -2 * c2 / dx**2 - 2 * c2 / dy**2 + (k / 2) * ((r / rho)**2 - 1),
        'x+': c2 / dx**2 + c2 / (2 * r * dx), 'x-': c2 / dx**2 - c2 / (2 * r * dx), 'y±': c2 / dy**2}
got = {'中心': A[jm, jm], 'x+': A[jm, ind[i + 1, j] - 1], 'x-': A[jm, ind[i - 1, j] - 1], 'y±': A[jm, ind[i, j + 1] - 1]}
for key in pred:
    print('  %s: 行列 %.10e   導出した演算子の差分 %.10e   比-1 %+.1e' % (key, got[key], pred[key], got[key] / pred[key] - 1))

print('\n== (c) 曲がったダクト、E_y: 固有値と動径の常微分方程式 ==')
ev = np.sort(np.linalg.eigvals(A).real)[::-1]
A0, _, _ = mat(m, n, dx, dy, k, 0.0, 33)
ev0 = np.sort(np.linalg.eigvals(A0).real)[::-1]
# 独立な計算: y 方向は q = 1 の離散の固有値 κ² を使い、x 方向を細かい格子 (10 倍) の差分で解く
kap2 = 4 / dy**2 * math.sin(math.pi / (4 * n))**2


def radial(mf):
    h = a / mf
    xs = (np.arange(mf) + 0.5) * h - (ic * dx)          # K64 と同じ壁の位置: 左の壁は x = -ic dx
    rs = rho + xs
    L = np.zeros((mf, mf))
    for t in range(mf):
        c = (rs[t] / rho)**2 / (2 * k)
        L[t, t] = -2 * c / h**2 - c * kap2 + (k / 2) * ((rs[t] / rho)**2 - 1)
        up, dn = c / h**2 + c / (2 * rs[t] * h), c / h**2 - c / (2 * rs[t] * h)
        if t + 1 < mf:
            L[t, t + 1] = up
        else:
            L[t, t] -= up                                # 壁で 0 (奇の鏡映)
        if t > 0:
            L[t, t - 1] = dn
        else:
            L[t, t] -= dn
    return np.sort(np.linalg.eigvals(L).real)[::-1]


e1, e2 = radial(400), radial(800)
rich = [e2[t] + (e2[t] - e1[t]) / 3 for t in range(3)]     # Richardson (2 次の誤差を消す)
# 行列の側も格子を 2 倍にして外挿する
A2, _, ic2 = mat(2 * m, n, dx / 2, dy, k, rho, 33, ic=2 * ic)
ev2 = np.sort(np.linalg.eigvals(A2).real)[::-1]
print('  最低次の 3 つ (y 方向 q = 1 の系列。K64 の行列 (m = %d と %d) の外挿 / 独立な動径の計算 (400 と 800 点) の外挿)' % (m, 2 * m))
# q = 1 の系列だけを取り出す: 動径の計算に最も近い固有値を選ぶ
for t in range(3):
    c1 = ev[np.argmin(np.abs(ev - e2[t]))]
    c2_ = ev2[np.argmin(np.abs(ev2 - e2[t]))]
    kmat = c2_ + (c2_ - c1) / 3
    print('    %d: 行列 %.8f   動径の計算 %.8f   差 %.1e   (直線の値 %.8f、曲がりによるずれ %.6f)' % (t + 1, kmat, rich[t], kmat - rich[t], ev0[np.argmin(np.abs(ev0 - e2[t] + 0))], rich[t] - (-(1 / (2 * k)) * ((t + 1)**2 * math.pi**2 / a**2 + kap2))))
print('  曲がりの項 (k/2)((r/ρ)² - 1) ≈ k x/ρ は、ダクトの内側の壁 (x = %.3f m) で %.2f、外側の壁 (x = %.3f m) で %.2f' % (-ic * dx, k * (-ic * dx) / rho, a - ic * dx, k * (a - ic * dx) / rho))
print('  (直線の固有値の間隔より大きいので、最低次のモードは外側の壁に寄る。)')

print('\n== (d) E_r (mode 22) と結合 (mode 23) の係数 ==')
A22, ind, ic = mat(m, n, dx, dy, k, rho, 22)
A23, _, _ = mat(m, n, dx, dy, k, rho, 23)
jm = ind[i, j] - 1
den_k64 = (k * rho)**2 - 1
ac_k64 = 0.5 * k / den_k64
ac_der = 1 / (2 * k * rho**2)
d1 = (A22[jm, ind[i + 1, j] - 1] - A22[jm, ind[i - 1, j] - 1]) * dx          # 中心差分 (E+ - E-)/(2dx) の係数 × 2dx = ∂_x の係数
print('  1 階の x 微分の係数 (x+ と x- の成分の差 × dx): 行列 %.10e   導出 (3/r) × r² × ac = %.10e   比-1 %+.1e' % (d1, 3 * r * ac_der, d1 / (3 * r * ac_der) - 1))
d2 = (A23[jm, ind[i, j + 1] - 1] - A23[jm, ind[i, j - 1] - 1]) * dy
print('  結合 (E_y の y 微分) の係数 (y+ と y- の成分の差 × dy): 行列 %.10e   導出 (2/r) × r² × ac = %.10e   比-1 %+.1e' % (d2, 2 * r * ac_der, d2 / (2 * r * ac_der) - 1))
diag_k64 = A22[jm, jm]
diag_der = ac_der * (1 + k**2 * (r**2 - rho**2)) - 2 * ac_der * r**2 * (1 / dx**2 + 1 / dy**2)
print('  対角の成分: 行列 %.10e   導出 (定数 1、分母 (kρ)²) %.10e   比-1 %+.1e   (1/(kρ)² = %.1e)'
      % (diag_k64, diag_der, diag_k64 / diag_der - 1, 1 / (k * rho)**2))
print('  K64 の係数 ac = k/(2((kρ)²-1)) と導出の 1/(2kρ²) の比-1 = %.1e' % (ac_k64 / ac_der - 1))
