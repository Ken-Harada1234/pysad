# -*- coding: utf-8 -*-
"""SADScript functions `FrequencyMap` and `MomentumAcceptance` (local momentum acceptance).
SAD の台本から使う周波数マップ・局所運動量アクセプタンスの関数 (v2.3.0 Q1。K64 にない pysad の追加機能)。

  FrequencyMap[ls, nturn, X->{xmin, xmax, n}, Y->{...}, DP->{...}, opts]
      位置 ls (番号または名前) から (x, y) (または x–DP、y–DP) の格子を nturn 周追跡し、前半・後半のチューンから拡散 D を出す。
      X・Y・DP: 数 (固定)、{min, max, n} (n 点の等間隔)、または値のリスト (長さ ≠ 3 のとき)。単位は m・m・δ (閉軌道からのずれ)。
      オプション: Window->1 (NAFF の窓の次数)、Workers->1、Output->"file" (表)、Plot->"file.png" (図)、Order->4 (図の共鳴線の次数)。
      追跡の条件: v2.3.0 S2 から既定は RFSW OFF・RAD OFF・FLUC OFF (現在のフラグは使わない。使うには UseFlags->True。そのとき RF・放射・FLUC の警告が出る)。LOSSAMPL・LOSSDZ は現在の値。
      信頼できない・信頼度の低い条件 (周回数が少ない、失われた点が多い、作動点が共鳴に近い、など) の警告は標準出力に ` FrequencyMap: WARNING [コード] …` で出る。
      戻り: {X->…, Y->…, DP->…, NuX->…, NuY->…, NuX2->…, NuY2->…, Diffusion->…, LostTurn->…} (点ごとのリスト。NuX・NuY は前半、
      NuX2・NuY2 は後半の端数のチューン。失われた点は Diffusion = Indeterminate ではなく −99、LostTurn > 0)。

  MomentumAcceptance[locations, Turns->n, NSynch->2, ...]
      位置ごとの局所運動量アクセプタンス δ+(s)・δ−(s) (放射・RF つき)。locations は位置のリスト (番号・名前・パターン)。省略すると
      Range->{ls, le}、Step->k (k 要素おき)、Distance->ds (間隔 ds [m] 以上) で選ぶ要素の境界。Cell->True は、並びが n 回の繰り返しの
      リングの 1 周期 (最初のセル) の位置だけ。
      オプション: Turns (既定: NSynch 周期分、NSynch の既定は 2)、DPMax、Tolerance (1e-4)、Coarse (粗い走査の点数 12)、Sub (二分 1 回の点数 3。1 で二分法)、
      Bucket->True (RF バケットから出た粒子も失われたとする)、Workers (子プロセスの数、既定 2)、Aperture (|x|,|y| の限界。既定 LOSSAMPL)、CheckEvery (損失の判定の間隔、要素の数。**既定 1 = 要素ごと**。0 = SAD の tapert のまま (15 要素ごと、gs の TrackParticles と同じ判定。アパーチャが限界のとき δ を大きく見積もる))、
      Verify (限界の手前を n 点で再追跡して狭い損失の窓を探す。既定 0)、TurnCheck (限界の粒子を周回数のこの倍率で追跡し周回数依存を調べる。既定 2。0 で無効)、
      Output->"file" (表)、Plot->"file.png" (図)。
      戻り: {S->…, Loc->…, DPPlus->…, DPMinus->…} (δ− は負)。結果はセッションに残る (TouschekLifetimeLMA が使う)。

  TouschekLifetimeLMA[]    直前の MomentumAcceptance の結果を、INTRA ON の Emittance[] が作った TouschekTable に渡した Touschek 寿命 [s]
      (位置ごとの δ+(s)・δ−(s) から補間。Cell->True の結果は周期的に延ばす)。v2.3.0 T2: v2 の既定は Piwinski 型の式 (touschek.touschek_piwinski)、
      Formula->"K64" と k64 モードは K64 の表 (TouschekLifetime[INF, INF, nz] と同じ表)。
      NormalFormTune[Order->5, BendCubic->True, Kinematic->True, Fringe->True]  (v2.4.0 A8、pysad のみ。gs には無い) 振幅・δ に依るチューン ν(Jx, Jy, δ) のべき級数 (J²・δ 依存・交差項。pysad/ampnf.py、docs/25 §13)。
      v2.4.0 A3: BunchQs->True を足すと相対運動量の縦成分 q_s の効果も入れる (3 次元の積分。12 スライスで求めて補間、数十秒)。BunchDelta->True でバンチ内の δ の分布 (対の重心の δ_c ~ N(0, σδ²/2)) を入れる (Piwinski 型のみ。**v2.4.0 F2: v2 の既定は True (BunchQs も True)、k64 は False。->False で切る**。損失率が増え寿命が短くなる: a/σδ ≈ 9 で ASTRID2 で約 3%。pysad/touschek_bunch.py)。
"""
import math
import os

import numpy as np

from .sadscript import Rule, Sym, S, SADError, is_num, truthy


def _opts(args):
    opts = {}
    rest = []
    for a in args:
        for r in (a if isinstance(a, list) else [a]):
            if isinstance(r, Rule) and isinstance(r.lhs, Sym):
                opts[r.lhs.name.upper()] = r.rhs
            else:
                rest.append(r)
    return opts, rest


def _axis(v, name):
    """X・Y・DP の指定 → 値のリスト"""
    if v is None:
        return [0.0]
    if is_num(v):
        return [float(v)]
    if isinstance(v, list):
        if len(v) == 3 and all(is_num(t) for t in v) and float(v[2]) >= 1 and float(v[2]) == int(v[2]) and float(v[1]) != float(v[0]) \
                and name != '_list':
            n = int(v[2])
            return [float(v[0])] if n == 1 else list(np.linspace(float(v[0]), float(v[1]), n))
        return [float(t) for t in v]
    raise SADError('FrequencyMap: %s must be a number, {min, max, n} or a list' % name)


def _num(opts, key, default):
    v = opts.get(key)
    return default if v is None or not is_num(v) else float(v)


def _str(opts, key):
    v = opts.get(key)
    return v if isinstance(v, str) else None


def install(ffs, B):
    state = {'lma': None, 'period': None}

    def _spread():
        """ファミリーの代表の値への揃え (SAD の CALEXP。CALC と同じ規則)。v2.4.0 F2 (pysad 自身の不具合、docs/28): NOCALEXP の台本は成分ごとの値 (補正した K0・位置ずれ) をそのまま TrackSetup に渡す
        (以前は NOCALEXP でも無条件に揃えて補正後の状態を消した)。既定 (CALEXP) は従来どおり揃える"""
        if hasattr(ffs, 'spread_pending') and ffs.flags.get('CALEXP', True):
            ffs.spread_pending()

    def _setup():
        from .trksetup import TrackSetup
        _spread()
        if ffs.lat is None:
            raise SADError('No beam line (USE first)')
        return TrackSetup.from_ffs(ffs)

    def _loc1(a):
        r = ffs._resolve_loc(a)
        if len(r) != 1:
            raise SADError('General::wrongtype: Argument must be one location in FrequencyMap')
        return int(r[0][0])

    def fn_frequency_map(args):
        from .freqmap import frequency_map
        opts, rest = _opts(args)
        if len(rest) < 2:
            raise SADError('FrequencyMap[location, nturn, X->{xmin, xmax, n}, Y->…, DP->…]')
        loc = _loc1(rest[0])
        nturn = int(rest[1])
        if truthy(opts.get('USEFLAGS')) is True:
            st = _setup()
        else:
            # v2.3.0 S2: 既定は RFSW OFF・RAD OFF・FLUC OFF (FFS に入ると RFSW は ON なので、台本に NORFSW を書き忘れると D が 0.03 → 0.57 の割合になる。S2 の記録)。現在のフラグを使うには UseFlags->True
            from .trksetup import TrackSetup
            _spread()
            if ffs.lat is None:
                raise SADError('No beam line (USE first)')
            st = TrackSetup.from_ffs(ffs, rad=False, rfsw=False)
            fl = ffs.flags
            if fl.get('RFSW') or fl.get('RAD'):      # FLUC は SAD の既定が ON (RAD OFF では効かない) なので、RFSW・RAD のどちらかが ON のときだけ知らせる
                ffs.write((' FrequencyMap: the current flags (RFSW=%s RAD=%s FLUC=%s) are not used: the map is made with RFSW OFF, RAD OFF, FLUC OFF. UseFlags->True uses them.\n') % (
                    'ON' if fl.get('RFSW') else 'OFF', 'ON' if fl.get('RAD') else 'OFF', 'ON' if fl.get('FLUC') else 'OFF'))
        res = frequency_map(st, loc, x=_axis(opts.get('X'), 'X'), y=_axis(opts.get('Y'), 'Y'), dp=_axis(opts.get('DP'), 'DP'), nturn=nturn,
                            window=int(_num(opts, 'WINDOW', 1)), workers=int(_num(opts, 'WORKERS', 1)))
        out = _str(opts, 'OUTPUT')
        if out:
            res.save(out)
        pl = _str(opts, 'PLOT')
        if pl:
            res.plot(pl, order=int(_num(opts, 'ORDER', 4)))
        ffs.write(' FrequencyMap: loc=%d (s=%.4f m) %d points, %d lost, nturn=%d, RFSW=%s RAD=%s\n' % (
            loc, st.s_of(loc), len(res), int((res.lost_turn > 0).sum()), res.cond['nturn'], 'ON' if st.rfsw else 'OFF', 'ON' if st.rad else 'OFF'))
        for (code, msg) in getattr(res, 'warnings', []):
            ffs.write(' FrequencyMap: WARNING [%s] %s\n' % (code, msg))
        D = np.where(np.isfinite(res.D), res.D, -99.0)
        return [Rule(S('X'), [float(v) for v in res.x]), Rule(S('Y'), [float(v) for v in res.y]), Rule(S('DP'), [float(v) for v in res.dp]),
                Rule(S('NuX'), [float(v) for v in res.nux1]), Rule(S('NuY'), [float(v) for v in res.nuy1]),
                Rule(S('NuX2'), [float(v) for v in res.nux2]), Rule(S('NuY2'), [float(v) for v in res.nuy2]),
                Rule(S('Diffusion'), [float(v) for v in D]), Rule(S('LostTurn'), [float(v) for v in res.lost_turn])]

    def fn_lma(args):
        from .lma import momentum_acceptance
        from . import trksetup as ts
        opts, rest = _opts(args)
        st = _setup()
        period = None
        if rest:
            locs = []
            for a in rest:
                locs.extend(int(k) for k, _fr in ffs._resolve_loc(a))
        else:
            rg = opts.get('RANGE')
            ls, le = 1, None
            if isinstance(rg, list) and len(rg) == 2:
                ls, le = _loc1(rg[0]), _loc1(rg[1])
            if truthy(opts.get('CELL')) is True:
                per = ts.find_periodicity(st.els, st.rows)
                from .lma import periodicity_report
                rep = periodicity_report(st, warn=False)
                if rep['periodic']:
                    ls, le = per['starts'][0], per['starts'][1] - 1
                    period = (per['cell_length'], per['s_starts'][0])
                else:
                    ffs.write(' MomentumAcceptance: the beam line is not periodic (%s); Cell->True ignored, the whole ring is used\n' % '; '.join(rep['messages']))
                    import warnings as _w
                    _w.warn('MomentumAcceptance: Cell->True ignored: ' + '; '.join(rep['messages']))
            locs = ts.select_locations(st, ls, le, int(_num(opts, 'STEP', 1)), _num(opts, 'DISTANCE', 0.0))
        nt = opts.get('TURNS')
        bk = opts.get('BUCKET')
        res = momentum_acceptance(st, locs, nturn=int(nt) if is_num(nt) else None, nsynch=_num(opts, 'NSYNCH', 2.0),
                                  dpmax=_num(opts, 'DPMAX', None) if is_num(opts.get('DPMAX')) else None,
                                  ncoarse=int(_num(opts, 'COARSE', 12)), nsub=int(_num(opts, 'SUB', 3)), tol=_num(opts, 'TOLERANCE', 1e-4),
                                  bucket=True if bk is None else truthy(bk) is True, workers=int(_num(opts, 'WORKERS', 2)),
                                  alost=_num(opts, 'APERTURE', None) if is_num(opts.get('APERTURE')) else None,
                                  check_every=int(_num(opts, 'CHECKEVERY', 1)) if is_num(opts.get('CHECKEVERY')) else None,
                                  verify=int(_num(opts, 'VERIFY', 0)), turncheck=_num(opts, 'TURNCHECK', 2.0))
        state['lma'] = res
        state['period'] = period
        out = _str(opts, 'OUTPUT')
        if out:
            res.save(out)
        pl = _str(opts, 'PLOT')
        if pl:
            res.plot(pl)
        ffs.write(' MomentumAcceptance: %d positions, nturn=%d, min dp+ = %.5f, min dp- = %.5f\n' % (
            len(res), res.cond['nturn'], res.dp_plus.min(), res.dp_minus.max()))
        return [Rule(S('S'), [float(v) for v in res.s]), Rule(S('Loc'), [float(v) for v in res.loc]),
                Rule(S('DPPlus'), [float(v) for v in res.dp_plus]), Rule(S('DPMinus'), [float(v) for v in res.dp_minus])]

    def fn_touschek_lma(args):
        from .lma import touschek_lifetime_local, touschek_lifetime_local_piwinski
        from . import compat as _compat
        opts, _rest = _opts(args)
        fm = opts.get('FORMULA')
        explicit = isinstance(fm, str)
        fm = fm.lower() if explicit else ('k64' if _compat.k64() else 'piwinski')      # v2.3.0 T2: v2 の既定は Piwinski 型の式 (docs/history/v23_T2.md)
        if fm not in ('k64', 'piwinski'):
            raise SADError('TouschekLifetimeLMA: Formula must be "K64" or "Piwinski"')
        tt = getattr(ffs, 'touschek', None)
        if tt is None or tt.get('table') is None:
            raise SADError('Touschek::undef:  TouschekTable Undefined; Do Emittance[] with INTRA;')
        if state['lma'] is None:
            raise SADError('TouschekLifetimeLMA: run MomentumAcceptance[] first')
        per = state['period']
        kw = dict(period=per[0] if per else None, s0=per[1] if per else 0.0)
        # v2.4.0 F2 (B200): BunchDelta・BunchQs の既定は v2 = True (Piwinski 型で TouschekTable に rest があるとき)、k64 = False。->False で切る
        bd_given = opts.get('BUNCHDELTA') is not None
        bd = (truthy(opts.get('BUNCHDELTA')) is True) if bd_given else bool(_compat.v2() and fm == 'piwinski' and 'rest' in tt)
        if bd and not (fm == 'piwinski' and 'rest' in tt):
            raise SADError('TouschekLifetimeLMA: BunchDelta->True is only for Formula->"Piwinski" (v2)')
        bq = (truthy(opts.get('BUNCHQS')) is True) if opts.get('BUNCHQS') is not None else bool(_compat.v2())
        if fm == 'piwinski' and 'rest' in tt:
            r = touschek_lifetime_local_piwinski(tt, state['lma'], bunch_delta=bd, bunch_qs=bq, **kw)
        else:
            r = touschek_lifetime_local(tt['table'], state['lma'], **kw)
        return float(r['lifetime'])

    def fn_normal_form_tune(args):
        """NormalFormTune[opts] (v2.4.0 A8、pysad のみ。gs には無い): 振幅・δ に依るチューン ν(Jx, Jy, δ) のべき級数 (pysad/ampnf.py、docs/25 §13)。
        opts: Order->D (写像の次数、既定 5)、BendCubic->True|False (既定 True)、Kinematic->True|False (既定 True)、Fringe->True|False (既定 True)、
        Slices->n (6 極・8 極の分割、既定 8)、BendSlices->n (既定 4)、QuadSlices->n (既定 2)。
        戻り: {Tunes->{νx, νy} (端数)、ADTS->{∂νx/∂Jx, ∂νx/∂Jy, ∂νy/∂Jy}、J2->{x20, x11, x02, y20, y11, y02}、
               Chromaticity->{{ξ1x, ξ1y}, {ξ2x, ξ2y}, ...} (δ の p 次の微分 ∂ᵖν/∂δᵖ、p = 1 … D−1)、DeltaADTS->{{∂(xx)/∂δ, ∂(xy)/∂δ, ∂(yy)/∂δ}, ...} (p = 1 … )、MinDenominator->最小の共鳴の分母}"""
        from . import ampnf
        opts, _rest = _opts(args)
        if ffs.lat is None:
            raise SADError('No beam line (USE first)')
        _spread()

        def flag(k, d=True):
            v = opts.get(k)
            return d if v is None else (truthy(v) is True)
        D = int(_num(opts, 'ORDER', 5))
        r = ampnf.amplitude_tune(ffs.lat, D=D, nslice=int(_num(opts, 'SLICES', 8)), nslice_bend=int(_num(opts, 'BENDSLICES', 4)), nslice_quad=int(_num(opts, 'QUADSLICES', 2)),
                                 bend_cubic=flag('BENDCUBIC'), kin=flag('KINEMATIC'), fringe=flag('FRINGE'))
        a = r.adts
        j2 = r.adts2
        P = max(1, (D - 1))
        out = [Rule(Sym('Tunes'), [float(r.nu0[0]), float(r.nu0[1])]),
               Rule(Sym('ADTS'), [float(a['xx']), float(a['xy']), float(a['yy'])]),
               Rule(Sym('J2'), [float(j2[k]) for k in ('x20', 'x11', 'x02', 'y20', 'y11', 'y02')]),
               Rule(Sym('Chromaticity'), [[float(r.chrom(0, p)), float(r.chrom(1, p))] for p in range(1, P + 1)]),
               Rule(Sym('DeltaADTS'), [[float(r.adts_delta(0, 1, 0, p)), float(r.adts_delta(0, 0, 1, p)), float(r.adts_delta(1, 0, 1, p))] for p in range(1, max(1, (D - 3) // 1) + 1)]),
               Rule(Sym('MinDenominator'), float(r.min_den))]
        return out

    def fn_import_lattice(args):
        """ImportLattice["file", Format->"MADX"|"Elegant"|"Ocelot"|"AT"|"SAD", Line->"name", Name->"RING", Momentum->p0 [eV], Use->True]
        他のコードのラティスのファイルを読み、要素とビームライン (Name。既定は Line か RING) を SAD の環境に定義する (READ で .sad を読んだ状態。`USE` で使う。Use->True で USE まで)。
        戻り値はビームラインの名前。MOMENTUM は、ファイルにあるか Momentum-> があれば設定する。変換できなかった要素・パラメータは、画面に警告を出す"""
        from . import latticeio as _lio
        from .lio_sad import define_in_env
        opts, rest = _opts(args)
        if not rest or not isinstance(rest[0], str):
            raise SADError('ImportLattice["file", Format->"MADX", Line->"RING", Name->"RING", Momentum->p0, Use->True]')
        try:
            data = _lio.read_data(rest[0], _str(opts, 'FORMAT'), _str(opts, 'LINE'))
        except Exception as ex:
            raise SADError('ImportLattice: %s: %s' % (type(ex).__name__, ex))
        mom = opts.get('MOMENTUM')
        if mom is not None and is_num(mom):
            data.momentum_eV = float(mom)
        name = (_str(opts, 'NAME') or _str(opts, 'LINE') or 'RING')
        nm, warns = define_in_env(ffs.env, data, name)
        for w in list(data.warnings) + warns:
            ffs.write(' ImportLattice: ' + w + chr(10))
        if data.momentum_eV:
            ffs.I.globals['MOMENTUM'] = float(data.momentum_eV)
        if truthy(opts.get('USE')) is True:
            ffs.use(nm)
        ffs.write(' ImportLattice: %d elements, L = %.6f m, beam line %s%s' % (len(data.elements), data.length, nm,
                  ('' if truthy(opts.get('USE')) is True else ' (USE %s で使う)' % nm)) + chr(10))
        return nm

    def fn_export_lattice(args):
        """ExportLattice["file", Format->"MADX"|"Elegant"|"Ocelot"|"AT"|"SAD", Momentum->p0 [eV], KDefinition->"log"|"lin"]
        いま USE している (または CALC した) ラインを、他のコードの形式で書く。拡張子で形式を判定 (Format-> で指定)。Momentum の既定は MOMENTUM。
        戻り値は書いた要素の数。変換できなかった要素・パラメータは、画面に警告を出す"""
        from . import latticeio as _lio
        opts, rest = _opts(args)
        if not rest or not isinstance(rest[0], str):
            raise SADError('ExportLattice["file", Format->"MADX", Momentum->p0, KDefinition->"log"]')
        _spread()
        if ffs.lat is None:
            raise SADError('No beam line (USE first)')
        mom = opts.get('MOMENTUM')
        if mom is None or not is_num(mom):
            mom = ffs.I.get('MOMENTUM', None)
        kd = _str(opts, 'KDEFINITION')
        try:
            warns = _lio.export_lattice(ffs.lat, rest[0], _str(opts, 'FORMAT'), float(mom) if is_num(mom) else None, kdef=kd.lower() if kd else None,
                                        name=_str(opts, 'NAME') or ffs.name)
        except Exception as ex:
            raise SADError('ExportLattice: %s: %s' % (type(ex).__name__, ex))
        for w in warns:
            ffs.write(' ExportLattice: ' + w + chr(10))
        ffs.write(' ExportLattice: %d elements written to %s' % (len(ffs.lat.elements), rest[0]) + chr(10))
        return len(ffs.lat.elements)

    B['NormalFormTune'] = fn_normal_form_tune
    B['ImportLattice'] = fn_import_lattice
    B['ExportLattice'] = fn_export_lattice
    B['FrequencyMap'] = fn_frequency_map
    B['MomentumAcceptance'] = fn_lma
    B['TouschekLifetimeLMA'] = fn_touschek_lma
