# -*- coding: utf-8 -*-
"""文書 (md) とコード・試験・例の食い違いを調べる (読むだけ。何も書き換えない)。

使い方 (リポジトリのルートで):
    py -3.12 tools/check_docs.py             # 全部の点検
    py -3.12 tools/check_docs.py --collect   # 上に加えて、pytest --collect-only で試験の件数も照合する (約 30 秒)

点検の内容:
  1. 追跡している md のリンク先・バッククォートで書いた pysad/・docs/・example/・tools/ のパスの実在
     (docs/history/ と CHANGELOG.md は履歴なので、旧い名前のままのものは数えない)
  2. docs/01_overview.md のモジュール表: pysad/*.py の全部が載っているか、行数・ファイル数が今と合っているか
  3. 文書の中の環境変数 `PYSAD_*` がコード (pysad/*.py と試験) に実在するか。コードにあって文書に無いもの
  4. 文書の中の `from pysad... import ...` が import できるか
  5. 文書が参照する B 番号が docs/30 に行を持つか
  6. docs/ の本数が、README・docs/01 の「全 N 本」と合っているか
  7. (--collect) pysad/tests/script_tests/README.md の件数の表が、収集した件数と合っているか

出力の「要確認」は、文書を直すかどうかを人が判断する材料。誤検出もある (略記 `docs/24`、拡張子なしの名前、`as` つきの import など)。
"""
from __future__ import annotations

import collections
import importlib
import pathlib
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))


def git_ls(pattern: str):
    out = subprocess.run(['git', 'ls-files', pattern], cwd=ROOT, capture_output=True, text=True, encoding='utf-8').stdout
    return [f for f in out.split('\n') if f]


MDS = git_ls('*.md')
NONHIST = [f for f in MDS if not f.startswith('docs/history/') and f != 'CHANGELOG.md']
problems = 0


def say(title):
    print('\n== ' + title)


def note(msg):
    global problems
    problems += 1
    print('  ' + msg)


def check_links():
    say('1. リンク先・パスの実在 (docs/history と CHANGELOG.md を除く)')
    tracked = set(git_ls('*'))
    dirs = set()
    for t in tracked:
        parts = t.split('/')
        for i in range(1, len(parts)):
            dirs.add('/'.join(parts[:i]))

    def exists(p):
        p = p.strip('/')
        return p in tracked or p in dirs or (ROOT / p).exists()

    link = re.compile(r'\]\(([^)#\s]+)(?:#[^)]*)?\)')
    tick = re.compile(r'`((?:pysad|docs|example|tools|physics_guide|guide_images)/[A-Za-z0-9_./\-]+)`')
    for f in NONHIST:
        if f.startswith('example/tools/kek_ls_src/'):   # 別の場所に置いて使う生成用の断片
            continue
        txt = (ROOT / f).read_text(encoding='utf-8')
        base = (ROOT / f).parent
        for m in link.finditer(txt):
            u = m.group(1)
            if re.match(r'[a-z]+:', u) or u in ('相対パス', 'xxx.md') or '^' in u or u.startswith('z_'):   # 説明用の仮の書き方・数式
                continue
            try:
                rel = (base / u).resolve().relative_to(ROOT).as_posix()
            except ValueError:
                note('%s: リンクがリポジトリの外: %s' % (f, u)); continue
            if not exists(rel):
                note('%s: リンク切れ: %s' % (f, u))
        for m in tick.finditer(txt):
            u = m.group(1).rstrip('.')
            if '*' in u or '<' in u or re.fullmatch(r'docs/\d+', u) or 'xxx' in u:   # 略記 (docs/24)・仮の名前
                continue
            if not exists(u) and not any(exists(u + e) for e in ('.md', '.sad', '.py')):
                note('%s: 存在しないパス: %s' % (f, u))


def check_modules():
    say('2. docs/01_overview.md のモジュール表')
    mods = {p.stem: sum(1 for _ in p.open(encoding='utf-8', errors='replace')) for p in (ROOT / 'pysad').glob('*.py')}
    doc = (ROOT / 'docs/01_overview.md').read_text(encoding='utf-8')
    m = re.search(r'`pysad/` の (\d+) 本の Python ファイル \(計 (\d+) 行', doc)
    if not m:
        note('docs/01: 「N 本の Python ファイル (計 M 行)」の行が見つからない')
    elif int(m.group(1)) != len(mods) or int(m.group(2)) != sum(mods.values()):
        note('docs/01: 本数・行数が違う: 文書 %s 本 %s 行、実測 %d 本 %d 行' % (m.group(1), m.group(2), len(mods), sum(mods.values())))
    for n in sorted(mods):
        if n in ('__init__', '__main__'):
            continue
        if not re.search(r'\b' + re.escape(n) + r'(\.py|\b)', doc):
            note('docs/01 に載っていないモジュール: %s.py' % n)
    for row in re.finditer(r'^\| ([^|]*\.py[^|]*)\| ([0-9 /]+) \|', doc, re.M):
        names = re.findall(r'([A-Za-z0-9_]+)\.py', row.group(1))
        nums = re.findall(r'\d+', row.group(2))
        if len(names) == len(nums):
            for n, c in zip(names, nums):
                if n in mods and int(c) != mods[n]:
                    note('docs/01: %s.py の行数 文書 %s 実測 %d' % (n, c, mods[n]))
    rd = (ROOT / 'README_detail.md').read_text(encoding='utf-8')
    for n in sorted(mods):
        if n in ('__init__', '__main__'):
            continue
        if n + '.py' not in rd:
            note('README_detail.md の pysad/ の表に載っていないモジュール: %s.py' % n)


def check_env():
    say('3. 環境変数 PYSAD_*')
    code = ''
    for p in (q for q in ROOT.rglob('*.py') if '.git' not in q.parts and 'sad_copy' not in q.parts):
        code += p.read_text(encoding='utf-8', errors='replace')
    envs = set(re.findall(r'PYSAD_[A-Z0-9_]+', code))
    alldoc = ''
    for f in NONHIST:
        t = (ROOT / f).read_text(encoding='utf-8')
        alldoc += t
        for e in sorted(set(re.findall(r'PYSAD_[A-Z0-9_]+', t))):
            if e not in envs:
                note('%s: コードに無い環境変数 %s' % (f, e))
    for e in sorted(envs):
        if e not in alldoc:
            print('  (情報) 文書に書いていない環境変数: %s' % e)


def check_imports():
    say('4. 文書の中の from pysad... import ...')
    cache = {}
    frm = re.compile(r'^\s*from (pysad(?:\.[A-Za-z0-9_]+)*) import ([A-Za-z0-9_, ()*]+?)\s*(?:#.*)?$', re.M)
    for f in NONHIST:
        txt = (ROOT / f).read_text(encoding='utf-8')
        for m in frm.finditer(txt):
            mod = m.group(1)
            if mod not in cache:
                try:
                    cache[mod] = importlib.import_module(mod)
                except Exception as e:  # noqa: BLE001
                    cache[mod] = None
            if cache[mod] is None:
                note('%s: import できない: %s' % (f, mod)); continue
            for n in [x.strip() for x in m.group(2).replace('(', '').replace(')', '').split(',') if x.strip() and x.strip() != '*']:
                if ' as ' in n:
                    n = n.split(' as ')[0]
                if not hasattr(cache[mod], n):
                    try:
                        importlib.import_module(mod + '.' + n)
                    except Exception:  # noqa: BLE001
                        note('%s: %s に %s が無い' % (f, mod, n))


def check_bnumbers():
    say('5. B 番号')
    d30 = (ROOT / 'docs/30_sad_bug_report.md').read_text(encoding='utf-8')
    defined = set(int(x) for x in re.findall(r'^\| B(\d+) \|', d30, re.M))
    ref = collections.defaultdict(set)
    for f in NONHIST:
        if f.endswith('30_sad_bug_report.md'):
            continue
        for m in re.finditer(r'\bB(\d{2,3})\b', (ROOT / f).read_text(encoding='utf-8')):
            if int(m.group(1)) not in defined:
                ref[int(m.group(1))].add(f)
    for n, v in sorted(ref.items()):
        note('B%d は docs/30 に行が無い (参照: %s)' % (n, ', '.join(sorted(v)[:3])))
    print('  docs/30 の行: %d 件、最大 B%d' % (len(defined), max(defined)))


def check_docs_count():
    say('6. docs/ の本数')
    n = len([p for p in (ROOT / 'docs').glob('*.md')])
    for f, pat in (('README_detail.md', r'`docs/` \((\d+) 本の解説文書\)'), ('docs/01_overview.md', r'全 (\d+) 本')):
        txt = (ROOT / f).read_text(encoding='utf-8')
        for m in re.finditer(pat, txt):
            if int(m.group(1)) != n:
                note('%s: docs の本数 文書 %s 実測 %d' % (f, m.group(1), n))
    print('  docs/*.md: %d 本' % n)


def check_collect():
    say('7. 試験の件数 (pytest --collect-only)')
    r = subprocess.run([sys.executable, '-m', 'pytest', 'pysad/tests/script_tests', '--collect-only', '-q', '-p', 'no:cacheprovider',
                        '--ignore=pysad/tests/script_tests/test_bend_feeddown.py', '--ignore=pysad/tests/script_tests/test_coord.py',
                        '--ignore=pysad/tests/script_tests/test_sext_radiation.py'], cwd=ROOT, capture_output=True, text=True, encoding='utf-8', errors='replace')
    cnt = collections.Counter()
    for l in r.stdout.splitlines():
        m = re.match(r'pysad/tests/script_tests/(test_[A-Za-z0-9_]+\.py)::', l)
        if m:
            cnt[m.group(1)] += 1
    rd = (ROOT / 'pysad/tests/script_tests/README.md').read_text(encoding='utf-8')
    rows = dict((n, int(c)) for n, c in re.findall(r'^\| \[`(test_[A-Za-z0-9_]+\.py)`\]\([^)]*\) \| (\d+) \|', rd, re.M))
    for n, c in sorted(cnt.items()):
        if n not in rows:
            note('script_tests/README.md に行が無い: %s (%d 件)' % (n, c))
        elif rows[n] != c:
            note('script_tests/README.md の件数 %s 文書 %d 実測 %d' % (n, rows[n], c))
    print('  収集 %d ファイル %d 件' % (len(cnt), sum(cnt.values())))


def main():
    check_links()
    check_modules()
    check_env()
    check_imports()
    check_bnumbers()
    check_docs_count()
    if '--collect' in sys.argv:
        check_collect()
    print('\n要確認: %d 件' % problems)
    return 0


if __name__ == '__main__':
    sys.exit(main())
