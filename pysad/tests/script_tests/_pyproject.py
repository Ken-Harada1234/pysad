# -*- coding: utf-8 -*-
"""試験用: pyproject.toml を、Python のどの版でも読む。

`tomllib` は Python 3.11 以降の標準ライブラリ。無い版 (3.9・3.10) では `tomli` (同じ作りの別パッケージ)、それも無ければ、
このファイルの簡易の読み取り (`mini_toml`) を使う。簡易版は、pyproject.toml の `[表]`・`キー = "文字列"`・`キー = ["文字列", ...]`
(複数行も可)・その他の値 (生の文字列のまま) だけを読む。試験で見るキーのための最小限で、TOML 全体の読み取りではない。
"""
import json
import os


def _strip_comment(line):
    """文字列の外の `#` から後ろを落とす"""
    out, in_str, esc = [], False, False
    for ch in line:
        if in_str:
            out.append(ch)
            if esc:
                esc = False
            elif ch == '\\':
                esc = True
            elif ch == '"':
                in_str = False
        else:
            if ch == '#':
                break
            out.append(ch)
            if ch == '"':
                in_str = True
    return ''.join(out).strip()


def _split_items(body):
    """リストの中身を、文字列の外の `,` で分ける"""
    items, cur, in_str, esc = [], [], False, False
    for ch in body:
        if in_str:
            cur.append(ch)
            if esc:
                esc = False
            elif ch == '\\':
                esc = True
            elif ch == '"':
                in_str = False
        elif ch == ',':
            items.append(''.join(cur).strip())
            cur = []
        else:
            cur.append(ch)
            if ch == '"':
                in_str = True
    if ''.join(cur).strip():
        items.append(''.join(cur).strip())
    return items


def _value(text):
    text = text.strip()
    if text.startswith('"') and text.endswith('"'):
        return json.loads(text)
    if text.startswith('[') and text.endswith(']'):
        return [_value(x) for x in _split_items(text[1:-1])]
    return text


def mini_toml(text):
    """pyproject.toml の簡易の読み取り (上の説明の範囲だけ)。入れ子の表 `[a.b]` は dict の入れ子にする"""
    root, cur = {}, None
    cur = root
    pending = None            # 複数行のリストを読んでいる途中: [キー, それまでの文字列]
    for raw in text.splitlines():
        line = _strip_comment(raw)
        if pending is not None:
            pending[1] += ' ' + line
            if line.endswith(']'):
                cur[pending[0]] = _value(pending[1])
                pending = None
            continue
        if not line:
            continue
        if line.startswith('[') and line.endswith(']') and '=' not in line:
            cur = root
            for part in line.strip('[]').split('.'):
                cur = cur.setdefault(part.strip().strip('"'), {})
            continue
        if '=' in line:
            key, val = line.split('=', 1)
            key, val = key.strip().strip('"'), val.strip()
            if val.startswith('[') and not val.endswith(']'):
                pending = [key, val]
                continue
            cur[key] = _value(val)
    return root


def load_pyproject(root):
    """`root/pyproject.toml` を dict で返す。tomllib → tomli → 簡易の読み取り の順"""
    path = os.path.join(root, 'pyproject.toml')
    lib = None
    try:
        import tomllib as lib                # Python 3.11 以降
    except ImportError:
        try:
            import tomli as lib              # 3.9・3.10 で入っていれば
        except ImportError:
            lib = None
    if lib is not None:
        with open(path, 'rb') as f:
            return lib.load(f)
    with open(path, encoding='utf-8') as f:
        return mini_toml(f.read())
