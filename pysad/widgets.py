# -*- coding: utf-8 -*-
"""ipywidgets for notebooks: move parameters with sliders (`sad.explore`) and zoom the optics plot with the magnet layout (`sad.zoom`).
notebook 用の ipywidgets の部品: スライダーでパラメータを動かして結果を更新する (`sad.explore`)、磁石配置つきの光学関数の図の範囲を拡大・縮小・移動する (`sad.zoom`)。

使い方 (`%load_ext pysad.notebook` のあと。ipywidgets が要る。サーバの ipywidgets 7.6.3・クラシックの Notebook 6.4 でも動くよう、7 系の機能だけを使う):

    # 1. スライダーで K1 を動かし、SAD で CALC して、チューンとベータ関数の図を更新する
    sad.explore({'kqf': (0.60, 0.80, 0.005, 0.70)},                 # 名前: (最小, 最大, 刻み, 初期値)。SAD の変数 kqf に入る
                'LINE["K1","QF"] = kqf; CALC;')                     # 値を入れたあとに流す SAD の文

    # 2. 磁石配置つきの図の、見たい範囲だけを拡大・縮小・移動する (局所バンプの DX・DY を、バンプの近傍だけ見る、など)
    sad.zoom('DX DY & BX BY')                                       # DRAW と同じ書き方。範囲のスライダーとボタンが付く

- `explore` は、スライダーを動かすたびに、`sad.set(名前, 値)` → `sad.run(文, cont=True)` (CALC の表は隠す) → 結果の表示、を行う。
  `plot=` に、`plot(sad)` という関数を渡せば、図を自分で描ける (Figure を返すか、自分で表示する)。`expressions=['Twiss["NX","$$$"]', ...]` で、SAD の式の値を並べて出せる。
- `zoom` は、`DRAW` と同じ図 (`pysad/draw_mpl.py`) を、範囲 (`region`) を変えて描き直す。縦軸も、見えている範囲に合わせて変わる。範囲は、スライダー (s [m])、
  ボタン (全周・拡大・縮小・◀ ▶)、要素の名前の入力 (`QF.10` から `QF.20`) で動かせる。
- どちらも、`CALC` (USE・CALC のあと) をしたあとの、`sad` の状態で動く。更新のたびに、図を描き直す (画像)。
限界: 画面での動きは、クラシックの Notebook 6.4・ipywidgets 7.6.3 では、スライダーの表示と更新だけ確認 (pysad の部品としては、手元の環境で確認)。
JupyterLab・VS Code の画面は未確認。図は画像なので、plotly のような、マウスでの拡大はできない。
"""
from __future__ import annotations

import bisect
import io
import math
import re
from typing import Callable, Dict, List, Optional, Sequence


def _widgets():
    try:
        import ipywidgets as w
    except ImportError as e:                                                  # pragma: no cover
        raise ImportError('ipywidgets が要ります (サーバには入っています。手元では `pip install ipywidgets`)。') from e
    return w


def _pyplot():
    try:
        import matplotlib.pyplot as plt
    except ImportError as e:                                                  # pragma: no cover
        raise ImportError('matplotlib が要ります (`pip install matplotlib`)。') from e
    return plt


def _show_figure(fig) -> None:
    """Figure を、今の Output の中に出して、閉じる (pyplot の図を残さない)"""
    from IPython.display import display
    plt = _pyplot()
    display(fig)
    plt.close(fig)


def _beta_plot(sad):
    """既定の図: 全要素の s に対する BX・BY (と EX)。Figure を返す"""
    plt = _pyplot()
    s = sad.value('Twiss["S","*"]')
    fig, ax = plt.subplots(figsize=(6.5, 2.6))
    ax.plot(s, sad.value('Twiss["BX","*"]'), label='betax')
    ax.plot(s, sad.value('Twiss["BY","*"]'), label='betay')
    ax.set_xlabel('s [m]')
    ax.set_ylabel('beta [m]')
    ax.legend(loc='upper right')
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------- explore: スライダーでパラメータを動かす
def explore(sad, params: Dict[str, Sequence[float]], command: str, plot='beta', tunes: bool = True,
            expressions: Optional[Sequence[str]] = None, continuous: bool = False, quiet: bool = True):
    """Build sliders for `params` ({name: (min, max, step, value)}); each change sets the SAD variables, runs `command` (SAD statements) and redraws.
    `params` のスライダー ({名前: (最小, 最大, 刻み, 初期値)}) を作る。動かすたびに、SAD の変数に値を入れ、`command` (SAD の文) を流し、結果を出し直す。
    戻り値は ipywidgets の VBox (`.sliders` に名前 → スライダー、`.update()` で今の値で再計算、`.output` に表示)。作った直後に 1 回、計算して出す。
    plot: 'beta' (BX・BY の図)・None (図なし)・`plot(sad)` という関数 (Figure を返すか、自分で表示する)。tunes: Qx・Qy を出す。
    expressions: 値を出す SAD の式の並び。continuous: True なら、ドラッグ中も更新する (重い計算では False のまま)。quiet: CALC の光学の表を隠す。"""
    w = _widgets()
    if sad.interp is None:
        raise RuntimeError('まだ SAD を実行していません (先に `%%sad` のセルで USE・CALC を実行してください)')
    if not params:
        raise ValueError('params が空です ({名前: (最小, 最大, 刻み, 初期値)})')
    sliders: Dict[str, object] = {}
    for name, spec in params.items():
        if not re.match(r'^[A-Za-z$][A-Za-z0-9$]*$', str(name)):
            raise ValueError('SAD の変数の名前が不正です: %r' % (name,))
        if len(spec) != 4:
            raise ValueError('%s: (最小, 最大, 刻み, 初期値) の 4 つを渡してください: %r' % (name, spec))
        lo, hi, step, val = (float(x) for x in spec)
        sliders[name] = w.FloatSlider(min=lo, max=hi, step=step, value=val, description=str(name), continuous_update=continuous,
                                      readout_format='.4f', layout=w.Layout(width='460px'), style={'description_width': '70px'})
    out = w.Output()
    box = w.VBox(list(sliders.values()) + [out])
    state = {'count': 0, 'error': None}                                       # 更新の回数と、直近のエラー (None なら成功)。試験・デバッグ用

    def update(*_):
        from IPython.display import clear_output
        with out:
            clear_output(wait=True)
            state['error'] = None
            state['count'] += 1
            try:
                for name, sl in sliders.items():
                    sad.set(name, sl.value)
                buf = io.StringIO()
                sad.run(command, cont=True, out=buf, quiet=quiet)
                for ln in buf.getvalue().split('\n'):
                    if ln.startswith('???'):
                        print(ln)
                if tunes:
                    qx = sad.value('Twiss["NX","$$$"]') / (2 * math.pi)
                    qy = sad.value('Twiss["NY","$$$"]') / (2 * math.pi)
                    print('Qx = %.5f    Qy = %.5f' % (qx, qy))
                for e in expressions or ():
                    print('%s = %s' % (e, sad.value(e)))
                if plot == 'beta':
                    _show_figure(_beta_plot(sad))
                elif callable(plot):
                    fig = plot(sad)
                    if fig is not None:
                        _show_figure(fig)
            except Exception as e:                                           # noqa: BLE001  更新の失敗を画面に出す (スライダーを壊さない)
                import traceback
                state['error'] = '%s: %s' % (type(e).__name__, e)
                print('更新できません: %s: %s' % (type(e).__name__, e))
                print(traceback.format_exc())

    for sl in sliders.values():
        sl.observe(update, names='value')
    box.state = state
    box.sliders = sliders
    box.output = out
    box.update = update
    update()
    return box


# ---------------------------------------------------------------------- zoom: 磁石配置つきの図の範囲を動かす
def _element_index(names: List[str], key: str) -> Optional[int]:
    """要素の名前 (`QF.10`) から、位置 (1 から) を返す。無ければ None"""
    try:
        return names.index(key) + 1
    except ValueError:
        return None


def _name_hint(names: List[str], key: str) -> str:
    """見つからない要素の名前に、似た名前 (`.` の前の部分が同じもの) を添えた説明。SAD は、同じ名前の要素が複数あるときだけ `.1`・`.2` を付ける"""
    base = str(key).split('.')[0]
    near = [n for n in names if n.split('.')[0] == base][:5] or [n for n in names if n.upper().startswith(base.upper()[:2])][:5]
    ex = ', '.join(near if near else names[:4])
    return "要素 %r が見つかりません (似た名前: %s。同じ要素が複数あるときだけ `.1`・`.2` が付きます)" % (key, ex)


def zoom(sad, spec: str = 'BX BY & EX', lattice: bool = True, names='*', title: Optional[str] = None, figsize=None,
         region: Optional[Sequence] = None):
    """Draw the optics (with the magnet layout) for a range of the ring and let you zoom/pan it with a range slider, buttons, and element names.
    磁石配置つきの光学関数の図 (`DRAW` と同じ) を、リングの一部の範囲で描き、範囲スライダー・ボタン・要素の名前で、拡大・縮小・移動する。
    spec: `DRAW` の書き方 (`'DX DY & BX BY'`。`&` は枠の区切り)。lattice: 磁石配置の枠を付ける。names: 配置図の名前のパターン (False で名前なし)。
    region: 最初の範囲 (s [m] の組か、要素の名前の組。無ければ全周)。戻り値は VBox (`.range` が範囲のスライダー、`.output`、`.update()`、`.set_range(s1, s2)`)。"""
    w = _widgets()
    from . import draw_mpl
    if sad.ffs is None or sad.interp is None:
        raise RuntimeError('まだ SAD を実行していません (先に `%%sad` のセルで USE・CALC を実行してください)')
    elem = sad.value('LINE["NAME","*"]')
    s_all = sad.value('Twiss["S","*"]')
    if not isinstance(elem, list) or not isinstance(s_all, list) or len(elem) != len(s_all) or len(s_all) < 2:
        raise RuntimeError('要素の位置を取り出せません (USE と CALC のあとに呼んでください)')
    s0, s1 = float(s_all[0]), float(s_all[-1])
    step = max((s1 - s0) / 2000.0, 1e-3)
    lo, hi = s0, s1
    if region is not None:
        a, b = region
        ia = _element_index(elem, a) if isinstance(a, str) else None
        ib = _element_index(elem, b) if isinstance(b, str) else None
        for key, idx in ((a, ia), (b, ib)):
            if isinstance(key, str) and idx is None:
                raise ValueError(_name_hint(elem, key))
        lo = float(s_all[ia - 1]) if ia else float(a)
        hi = float(s_all[ib - 1]) if ib else float(b)
    rng = w.FloatRangeSlider(min=s0, max=s1, step=step, value=(max(lo, s0), min(hi, s1)), description='範囲 s [m]', continuous_update=False,
                             readout_format='.1f', layout=w.Layout(width='620px'), style={'description_width': '80px'})
    txt = w.Text(value=spec, description='関数', layout=w.Layout(width='360px'), continuous_update=False,
                 style={'description_width': '40px'})
    b_all, b_in, b_out, b_left, b_right = (w.Button(description=d, layout=w.Layout(width='64px')) for d in ('全周', '拡大', '縮小', '◀', '▶'))
    f_from = w.Text(value='', description='から', placeholder='QF.10', layout=w.Layout(width='170px'), style={'description_width': '36px'})
    f_to = w.Text(value='', description='まで', placeholder='QF.20', layout=w.Layout(width='170px'), style={'description_width': '36px'})
    b_names = w.Button(description='名前で範囲', layout=w.Layout(width='96px'))
    label = w.Label(value='')
    out = w.Output()
    box = w.VBox([w.HBox([txt, b_all, b_in, b_out, b_left, b_right]), rng, w.HBox([f_from, f_to, b_names]), label, out])
    state = {'count': 0, 'error': None}                                       # 描き直しの回数と、直近のエラー (None なら成功)。試験・デバッグ用

    def indices():
        a, b = rng.value
        i1 = bisect.bisect_left(s_all, a - 1e-9) + 1                            # a 以上の最初の要素 (1 から)
        i2 = bisect.bisect_right(s_all, b + 1e-9)                               # b 以下の最後の要素
        i1 = min(max(i1, 1), len(s_all) - 1)
        i2 = min(max(i2, i1 + 1), len(s_all))
        return i1, i2

    def update(*_):
        from IPython.display import clear_output
        with out:
            clear_output(wait=True)
            state['error'] = None
            state['count'] += 1
            try:
                i1, i2 = indices()
                label.value = '範囲: s = %.2f 〜 %.2f m (要素 %s 〜 %s、%d 個)' % (s_all[i1 - 1], s_all[i2 - 1], elem[i1 - 1], elem[i2 - 1], i2 - i1 + 1)
                full = txt.value.strip()
                if lattice and 'LAT' not in full.upper().split():
                    full += ' LAT'
                fig = draw_mpl.draw(sad.ffs, full, region=(i1, i2), lattice=bool(lattice), names=names, title=title, show=False, info=False,
                                    figsize=figsize)
                _show_figure(fig)
            except Exception as e:                                           # noqa: BLE001
                import traceback
                state['error'] = '%s: %s' % (type(e).__name__, e)
                print('描けません: %s: %s' % (type(e).__name__, e))
                print(traceback.format_exc())

    def set_range(a: float, b: float) -> None:
        a, b = max(float(a), s0), min(float(b), s1)
        if b - a < step * 2:                                                      # 狭すぎる範囲は、少し広げる
            mid = (a + b) / 2
            a, b = max(mid - step, s0), min(mid + step, s1)
        rng.value = (a, b)                                                        # 値が変わると update が呼ばれる

    def on_all(_):
        set_range(s0, s1)

    def on_in(_):
        a, b = rng.value
        mid, half = (a + b) / 2, (b - a) / 4
        set_range(mid - half, mid + half)

    def on_out(_):
        a, b = rng.value
        mid, half = (a + b) / 2, (b - a)
        set_range(mid - half, mid + half)

    def on_left(_):
        a, b = rng.value
        d = (b - a) / 2
        set_range(a - d, b - d)

    def on_right(_):
        a, b = rng.value
        d = (b - a) / 2
        set_range(a + d, b + d)

    def on_names(_):
        ia, ib = _element_index(elem, f_from.value.strip()), _element_index(elem, f_to.value.strip())
        with out:
            if ia is None or ib is None:
                for k, i in ((f_from.value.strip(), ia), (f_to.value.strip(), ib)):
                    if i is None:
                        print(_name_hint(elem, k) if k else '要素の名前が空です (例: %s)' % ', '.join(elem[:3]))
                return
        a, b = sorted((float(s_all[ia - 1]), float(s_all[ib - 1])))
        set_range(a, b)

    rng.observe(update, names='value')
    txt.observe(update, names='value')
    for btn, fn in ((b_all, on_all), (b_in, on_in), (b_out, on_out), (b_left, on_left), (b_right, on_right), (b_names, on_names)):
        btn.on_click(fn)
    box.state = state
    box.range = rng
    box.spec = txt
    box.output = out
    box.update = update
    box.set_range = set_range
    box.label = label
    update()
    return box
