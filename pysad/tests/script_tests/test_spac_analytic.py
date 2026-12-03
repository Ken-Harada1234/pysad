# -*- coding: utf-8 -*-
"""v2 の SPAC (3 次元) の横の傾きを、3 次元ガウス束の静止系の電位の厳密な積分 (解析値) と照合する。
条件: p=200 MeV/c (γ=391.39)、PBUNCH=1e11、σx=σy=1 mm、σz=2 mm、DRIFT L=0.5 m RADIUS=0.02、RFSW ON、6000 粒子 (乱数の種は固定)。
解析値 <x px>/<x²> = 1.6573e-4 (長い束の極限の式 r_e N L/(4√π γ³β² σz σ²) = 1.6573e-4 と 1e-5 で一致。docs 見直しセッションの検算、physics_guide の 17 章 §7.5)。
v2 は 1.66e-4 (解析値より +0.3〜+0.5 パーセント。粒子数の雑音 ±1.5 パーセントの範囲)。許容は 3 パーセント。PBUNCH に比例し、半径 RADIUS に依らない (横)。
限界: 縦 (RADIUS に依る) と、K64 の SPAC (直した gs は横が解析値より約 27 パーセント小さい。格子の粗さとみられる) との比較は別。k64 モードは SPAC を追跡に入れない。"""
import io
import re

SRC = r'''MOMENTUM = 0.2 GEV;
DRIFT D = (L=0.5 RADIUS=0.02);
MARK ST = ();
LINE LA = (ST D);
FFS;
NORAD; RFSW;
NP = 6000;
PBUNCH = 1e11;
SPAC;
USE LA;
n = 6000; sx = 1e-3; sz = 2e-3;
SeedRandom[12345];
x = sx*GaussRandom[n]; y = sx*GaussRandom[n]; z = sz*GaussRandom[n];
zer = Table[0, {n}];
b = {1, {x, zer, y, zer, z, zer, Table[1, {n}]}};
r = TrackParticles[b, 1, 1, 1];
xf = r[[2, 1]]; pxf = r[[2, 2]]; yf = r[[2, 3]]; pyf = r[[2, 4]]; zf = r[[2, 5]]; dpf = r[[2, 6]];
Print["TAG_N ", Length[xf]];
Print["TAG_SLOPE_X ", (Plus @@ (x*pxf))/(Plus @@ (x*x)), " Y ", (Plus @@ (y*pyf))/(Plus @@ (y*y))];
Print["TAG_SUMS sxx ", Plus @@ (x*x), " sxp ", Plus @@ (x*pxf), " syy ", Plus @@ (y*y), " syp ", Plus @@ (y*pyf)];
Print["TAG_PXPY_RMS ", Sqrt[Plus @@ (pxf^2)/n], " ", Sqrt[Plus @@ (pyf^2)/n], " DP_RMS ", Sqrt[Plus @@ (dpf^2)/n]];
Exit;
'''
ANALYTIC = 1.6573e-4


def _slopes(src):
    from pysad import compat
    from pysad.ffscmd import run_sad_string
    old = compat._mode
    compat.set_mode('v2')
    try:
        buf = io.StringIO()
        run_sad_string(src, out=buf)
    finally:
        compat.set_mode(old)
    m = re.search(r'TAG_SLOPE_X (\S+) Y (\S+)', buf.getvalue())
    return float(m.group(1)), float(m.group(2))


def test_spac_transverse_slope_matches_analytic():
    sx, sy = _slopes(SRC)
    assert abs(sx - ANALYTIC) < 0.03 * ANALYTIC and abs(sy - ANALYTIC) < 0.03 * ANALYTIC, (sx, sy)


def test_spac_transverse_slope_scales_with_pbunch_and_not_with_radius():
    sx, _ = _slopes(SRC)
    sx_half, _ = _slopes(SRC.replace('PBUNCH = 1e11;', 'PBUNCH = 5e10;'))
    sx_wide, _ = _slopes(SRC.replace('RADIUS=0.02', 'RADIUS=0.2'))
    assert abs(sx_half / sx - 0.5) < 0.01
    assert abs(sx_wide / sx - 1.0) < 0.01
