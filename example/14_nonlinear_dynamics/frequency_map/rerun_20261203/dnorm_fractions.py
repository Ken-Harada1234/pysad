# -*- coding: utf-8 -*-
"""周回数の検証の配列 (fmap_check_data/nturn_*.npz) から、D > −5 の割合 (固定の閾値) と、1024 周に換算した D_norm = D + log2(N/1024) > −5 の割合を出す。
保存済み (一つ上のフォルダの fmap_check_data) と、引数で渡した取り直しの配列。規則的な点の D の周回数 2 倍あたりの変化 (中央値・ばらつき) も出す。
使い方: py -3.12 dnorm_fractions.py [取り直しの fmap_check_data の場所]
"""
import io, os, sys, math
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf8')
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OLD = os.path.join(HERE, '..', 'fmap_check_data')          # 保存済み (リポジトリ)
NEW = sys.argv[1] if len(sys.argv) > 1 else OLD              # 取り直しの fmap_check_data の場所 (台本を複製して走らせたフォルダ)。省くと保存済みだけ
for name in ('nturn_astrid2', 'nturn_kekls'):
    for lab, base in (('保存済み', OLD), ('取り直し', NEW)):
        z = np.load(os.path.join(base, name + '.npz'))
        ns = sorted(int(k[1:]) for k in z.keys() if k.startswith('D') and k[1:].isdigit())
        fix, nrm = [], []
        for n in ns:
            d = z['D%d' % n]
            ok = np.isfinite(d)
            fix.append(np.mean(d[ok] > -5))
            nrm.append(np.mean(d[ok] + math.log2(n / 1024.0) > -5))
        steps = []
        for a, b in zip(ns[:-1], ns[1:]):
            da, db = z['D%d' % a], z['D%d' % b]
            ok = np.isfinite(da) & np.isfinite(db) & (z['D1024'] < -7)
            steps.append(np.median(db[ok] - da[ok]))
        print('%s %s: N = %s' % (name, lab, ns))
        print('   D > −5 の割合 (固定): ' + ', '.join('%.3f' % v for v in fix))
        print('   D_norm > −5 の割合 (換算): ' + ', '.join('%.3f' % v for v in nrm))
        print('   規則的な点 (D_1024 < −7) の、周回数 2 倍あたりの D の変化の中央値: ' + ', '.join('%.2f' % v for v in steps))
