"""Additional analyses for the R1 revision (Cardio-Oncology).

Outputs (RESULTS_DIR/r1_*.csv):
  r1_2x2.csv                 contingency counts for every ROR of the main table
  r1_ror_sensitivity.csv     RORs: main / excl. myocarditis+vasospasm / CASEID-only dedup / MH-adjusted /
                             oncology-restricted multivariable OR
  r1_profiles.csv            anticancer vs comparator TTS under several definitions
  r1_japan_interaction.csv   FAERS: Japanese vs non-Japanese RORs and ratio-of-RORs test
  r1_onset_missing.csv       anticancer TTS with vs without onset information
  r1_death_models.csv        logistic and Firth models for reported death
  r1_indications.csv         indication categories by group
  r1_female_background.csv   % women: all reports vs TTS reports by class
  r1_misc.txt                5-FU route, S-1 counts, overlap counts, misc
"""
import os, re, sys
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm

sys.path.insert(0, '/home/claude/repo_restore/repo/analysis')
os.environ.setdefault('WORK_DIR', '/home/claude/rt/work'); os.environ.setdefault('RESULTS_DIR', '/home/claude/rt/results')
from common import CLASSES, CLASS_NAMES, OTHER_AC, ALL_AC, SINGLE_DRUGS, TTS_PT_JA, ror

W = lambda n: os.path.join('/home/claude/rt/work', n)
R = lambda n: os.path.join('/home/claude/rt/results', n)
ID, GN = '識別番号', '医薬品（一般名）'
misc = []
EXPOS = list(CLASSES.items()) + list(SINGLE_DRUGS.items())

# ---------------------------------------------------------------- load FAERS
bg = pd.read_parquet(W('faers_bg_covars.parquet'))
valid_mask = ~bg.deleted.values
rep_jp = bg.jp.values
valid = bg.id.values[valid_mask].astype(np.int64)
order = np.argsort(valid); vsorted = valid[order]
v_age = bg.age_y.values[valid_mask]; v_fem = bg.female.values[valid_mask]; v_year = bg.year.values[valid_mask]
jp_ids = set(bg.id.values[valid_mask & rep_jp].tolist())
del bg
import gc; gc.collect()
NF = len(valid)


def vpos(ids):
    ids = np.asarray(sorted(ids), dtype=np.int64)
    p = np.searchsorted(vsorted, ids)
    ok = (p < len(vsorted)) & (vsorted[np.minimum(p, len(vsorted) - 1)] == ids)
    return order[p[ok]]
T = pd.read_parquet(W('cases_faers.parquet'))
Tall = pd.read_parquet(W('cases_faers_all.parquet'))
ac = pd.read_parquet(W('faers_ac_suspect.parquet'))
ac = ac[ac.id.isin(valid)]
DR = pd.read_parquet(W('faers_tts_drug.parquet'))
IN = pd.read_parquet(W('faers_tts_indi.parquet'))

fexp = {}          # exposure -> set of valid report ids (PS/SS)
for k, (en, _) in EXPOS:
    fexp[k] = set(ac.id[ac.name.str.contains(en, regex=True)].unique())
ac_any = set(ac.id.unique())


def faers_case_flag(df, k):
    if k in CLASSES:
        return df[k].astype(bool)
    en = SINGLE_DRUGS[k][0]
    sel = DR[DR.role.isin(['PS', 'SS']) & DR.name.str.contains(en, na=False)].id
    return pd.Series(df.index.isin(set(sel)), index=df.index)

# ---------------------------------------------------------------- load JADER
jd = pd.read_parquet(W('jader_drug.parquet'))
jr = pd.read_parquet(W('jader_reac.parquet'))
jm = pd.read_parquet(W('jader_demo.parquet')).drop_duplicates(ID).set_index(ID)
J = pd.read_parquet(W('cases_jader.parquet'))
js = jd[jd['医薬品の関与'] == '被疑薬']
jall = jr[ID].unique(); NJ = len(jall)
jexp = {k: set(js[ID][js[GN].str.contains(ja, na=False)].unique()) for k, (_, ja) in EXPOS}
jac_any = set(js[ID][js[GN].str.contains(ALL_AC[1], na=False)].unique())


def jader_case_flag(df, k):
    if k in CLASSES:
        return df[k].astype(bool)
    return pd.Series(df.index.isin(jexp[k]), index=df.index)

# ================================================================ 1. 2x2 tables
rows = []
for db, cases, N, expd, flagf in [('FAERS', T, NF, fexp, faers_case_flag), ('JADER', J, NJ, jexp, jader_case_flag)]:
    for k, _ in EXPOS:
        a = int(flagf(cases, k).sum()); e = len(expd[k]); c = len(cases) - a; b = e - a; d = N - a - b - c
        o, l, u = ror(a, e, len(cases), N)
        rows.append(dict(db=db, exposure=k, a=a, b=b, c=c, d=d, ROR=o, CI_low=l, CI_high=u))
pd.DataFrame(rows).to_csv(R('r1_2x2.csv'), index=False)

# ================================================================ 2. ROR sensitivity analyses
sens = []


def add(db, analysis, k, a, e, t, n):
    o, l, u = ror(a, e, t, n)
    sens.append(dict(db=db, analysis=analysis, exposure=k, cases=a, exposed=e, tts=t, N=n, ROR=o, CI_low=l, CI_high=u))


for k, _ in EXPOS:
    add('FAERS', 'main', k, int(faers_case_flag(T, k).sum()), len(fexp[k]), len(T), NF)
    add('JADER', 'main', k, int(jader_case_flag(J, k).sum()), len(jexp[k]), len(J), NJ)

# 2a. excluding TTS reports with co-reported myocarditis or vasospasm (reports dropped from the dataset)
for db, cases, N, expd, flagf in [('FAERS', T, NF, fexp, faers_case_flag), ('JADER', J, NJ, jexp, jader_case_flag)]:
    ex = cases[(cases.myocarditis == 1) | (cases.vasospasm == 1)]
    keep = cases.drop(ex.index)
    exset = set(ex.index)
    misc.append(f'{db}: TTS reports with myocarditis or vasospasm excluded = {len(ex)} '
                f'(anticancer {int(ex.anticancer.sum())}, comparator {int((~ex.anticancer.astype(bool)).sum())})')
    for k, _ in EXPOS:
        a = int(flagf(keep, k).sum()); e = len(expd[k] - exset)
        add(db, 'excl. myocarditis/vasospasm', k, a, e, len(keep), N - len(ex))

# 2b. CASEID-only deduplication (no secondary patient-level deduplication)
Tc = Tall[~Tall.deleted.astype(bool)]
misc.append(f'FAERS CASEID-only TTS reports = {len(Tc)} (anticancer {int(Tc.anticancer.sum())})')
for k, _ in EXPOS:
    add('FAERS', 'CASEID-only deduplication', k, int(faers_case_flag(Tc, k).sum()), len(fexp[k]), len(Tc), NF)

# 2c. Mantel-Haenszel ROR stratified by age band, sex and report period
def age_band(a):
    b = np.floor(np.asarray(a, dtype=float) / 10)
    b = np.where(np.isnan(b), -1, np.clip(b, 0, 9))
    return b.astype(int)


def period(y):
    y = np.asarray(y, dtype=float)
    return np.select([y <= 2009, y <= 2014, y <= 2019, y >= 2020], [0, 1, 2, 3], 4)


def mh(stratum, exposed, event):
    """Mantel-Haenszel OR with Robins-Breslow-Greenland CI. Arrays over all reports."""
    s = pd.factorize(stratum)[0]; K = s.max() + 1
    a = np.bincount(s, weights=(exposed & event), minlength=K)
    b = np.bincount(s, weights=(exposed & ~event), minlength=K)
    c = np.bincount(s, weights=(~exposed & event), minlength=K)
    d = np.bincount(s, weights=(~exposed & ~event), minlength=K)
    n = a + b + c + d; ok = n > 0
    a, b, c, d, n = a[ok], b[ok], c[ok], d[ok], n[ok]
    Rr = a * d / n; Ss = b * c / n
    if Ss.sum() == 0 or Rr.sum() == 0:
        return np.nan, np.nan, np.nan
    orr = Rr.sum() / Ss.sum()
    P = (a + d) / n; Q = (b + c) / n
    var = (P * Rr).sum() / (2 * Rr.sum() ** 2) + ((P * Ss + Q * Rr)).sum() / (2 * Rr.sum() * Ss.sum()) + (Q * Ss).sum() / (2 * Ss.sum() ** 2)
    se = np.sqrt(var)
    return orr, np.exp(np.log(orr) - 1.96 * se), np.exp(np.log(orr) + 1.96 * se)


f_ab = age_band(v_age); f_sx = np.nan_to_num(v_fem, nan=2).astype(int); f_pd = period(v_year)
f_str = f_ab * 100 + f_sx * 10 + f_pd
f_event = np.zeros(NF, bool); f_event[vpos(T.index.values)] = True
for k, _ in EXPOS:
    ex = np.zeros(NF, bool); ex[vpos(fexp[k])] = True
    o, l, u = mh(f_str, ex, f_event)
    sens.append(dict(db='FAERS', analysis='MH-adjusted (age, sex, period)', exposure=k, cases=int((ex & f_event).sum()),
                     exposed=int(ex.sum()), tts=int(f_event.sum()), N=NF, ROR=o, CI_low=l, CI_high=u))

jmv = jm.reindex(jall)
j_age = jmv['年齢'].str.extract(r'(\d+)')[0].astype(float).values
j_age = np.where(jmv['年齢'].str.contains('未満', na=False).values, 5, j_age)
j_ab = age_band(j_age)
j_sx = np.where(jmv['性別'].values == '女性', 1, np.where(jmv['性別'].values == '男性', 0, 2))
j_yr = pd.to_numeric(jmv['報告年度・四半期'].str[:4], errors='coerce').values
j_str = j_ab * 100 + j_sx * 10 + period(j_yr)
j_event = np.asarray(pd.Index(jall).isin(J.index))
for k, _ in EXPOS:
    ex = np.asarray(pd.Index(jall).isin(jexp[k]))
    o, l, u = mh(j_str, ex, j_event)
    sens.append(dict(db='JADER', analysis='MH-adjusted (age, sex, period)', exposure=k, cases=int((ex & j_event).sum()),
                     exposed=int(ex.sum()), tts=int(j_event.sum()), N=NJ, ROR=o, CI_low=l, CI_high=u))

# 2d. Oncology-restricted multivariable logistic regression (all classes entered together + age, sex, period)
def onc_model(db, ids, expd, event_ids, ab, sx, pdd):
    X = pd.DataFrame({k: pd.Index(ids).isin(expd[k]).astype(float) for k in CLASS_NAMES})
    for v, name, ref in [(ab, 'age', None), (sx, 'sex', None), (pdd, 'period', None)]:
        dm = pd.get_dummies(pd.Series(v).astype(str), prefix=name, drop_first=True, dtype=float)
        X = pd.concat([X, dm.reset_index(drop=True)], axis=1)
    y = pd.Index(ids).isin(event_ids).astype(float)
    X = sm.add_constant(X)
    fit = sm.Logit(y, X).fit(disp=0, maxiter=200)
    ci = fit.conf_int()
    for k in CLASS_NAMES:
        sens.append(dict(db=db, analysis='Oncology-restricted multivariable OR', exposure=k,
                         cases=int(((X[k] == 1) & (y == 1)).sum()), exposed=int(X[k].sum()), tts=int(y.sum()), N=len(y),
                         ROR=np.exp(fit.params[k]), CI_low=np.exp(ci.loc[k, 0]), CI_high=np.exp(ci.loc[k, 1])))


oids = np.array(sorted(ac_any), dtype=np.int64)
op = vpos(oids)
onc_model('FAERS', oids, fexp, set(T.index), age_band(v_age[op]), np.nan_to_num(v_fem[op], nan=2).astype(int), period(v_year[op]))
joids = np.array(sorted(jac_any), dtype=object)
pos = pd.Index(jall).get_indexer(joids)
onc_model('JADER', joids, jexp, set(J.index), j_ab[pos], j_sx[pos], period(j_yr[pos]))
pd.DataFrame(sens).to_csv(R('r1_ror_sensitivity.csv'), index=False)

# ================================================================ 3. Japan vs non-Japan within FAERS
rows = []
for k, _ in EXPOS:
    res = {}
    for lab, sub in [('Japan', jp_ids), ('non-Japan', set(valid) - jp_ids if False else None)]:
        pass
    # explicit computation
    Tj = T[T.jp == 1]; Tn = T[T.jp == 0]
    Nj = len(jp_ids); Nn = NF - Nj
    ej = len(fexp[k] & jp_ids); en_ = len(fexp[k]) - ej
    aj = int(faers_case_flag(Tj, k).sum()); an = int(faers_case_flag(Tn, k).sum())
    oj, lj, uj = ror(aj, ej, len(Tj), Nj); on, ln, un = ror(an, en_, len(Tn), Nn)
    p = np.nan; ratio = np.nan
    if aj >= 3 and an >= 3:
        def se(a, e, t, n):
            b, c = e - a, t - a; d = n - a - b - c
            return np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
        z = (np.log(oj) - np.log(on)) / np.sqrt(se(aj, ej, len(Tj), Nj) ** 2 + se(an, en_, len(Tn), Nn) ** 2)
        p = 2 * stats.norm.sf(abs(z)); ratio = oj / on
    rows.append(dict(exposure=k, japan_cases=aj, japan_ROR=oj, japan_low=lj, japan_high=uj,
                     nonjapan_cases=an, nonjapan_ROR=on, nonjapan_low=ln, nonjapan_high=un,
                     ratio_of_RORs=ratio, p_interaction=p))
pd.DataFrame(rows).to_csv(R('r1_japan_interaction.csv'), index=False)
misc.append(f'FAERS Japanese reports (valid) = {len(jp_ids)}; Japanese TTS = {int((T.jp == 1).sum())}; '
            f'Japanese anticancer TTS = {int(((T.jp == 1) & T.anticancer.astype(bool)).sum())}; JADER anticancer TTS = {int(J.anticancer.sum())}')

# ================================================================ 4. profiles under several definitions
def pval(x, y, cont=False):
    x, y = pd.Series(x).dropna(), pd.Series(y).dropna()
    if len(x) == 0 or len(y) == 0:
        return np.nan
    if cont:
        return stats.mannwhitneyu(x, y).pvalue
    t = np.array([[x.sum(), len(x) - x.sum()], [y.sum(), len(y) - y.sum()]])
    return stats.fisher_exact(t)[1] if t.min() < 5 else stats.chi2_contingency(t)[1]


prof = []


def profile(db, label, df, grp):
    g = df[grp.values]; o = df[~grp.values]
    for var, cont in [('female', False), ('age', True), ('death', False), ('myocarditis', False), ('cardiogenic_shock', False), ('cardiac_arrest', False)]:
        if var not in df:
            continue
        if cont:
            fa, fb = f'{g[var].median():.0f}', f'{o[var].median():.0f}'
        else:
            fa = f'{int(g[var].sum())}/{int(g[var].notna().sum())} ({100 * g[var].mean():.1f}%)'
            fb = f'{int(o[var].sum())}/{int(o[var].notna().sum())} ({100 * o[var].mean():.1f}%)'
        prof.append(dict(db=db, analysis=label, variable=var, anticancer=fa, comparator=fb, n_anticancer=len(g), n_comparator=len(o),
                         p=pval(g[var], o[var], cont)))


for db, df in [('FAERS', T), ('JADER', J)]:
    profile(db, 'main', df, df.anticancer.astype(bool))
    k2 = df[(df.myocarditis == 0) & (df.vasospasm == 0)]
    profile(db, 'excl. myocarditis/vasospasm', k2, k2.anticancer.astype(bool))
profile('FAERS', 'CASEID-only deduplication', Tc, Tc.anticancer.astype(bool))

# ICI clinical profile with/without myocarditis-excluded
for db, df in [('FAERS', T), ('JADER', J)]:
    for lab, sub in [('ICI, all', df[df.ICI.astype(bool)]), ('ICI, excl. myocarditis/vasospasm', df[df.ICI.astype(bool) & (df.myocarditis == 0) & (df.vasospasm == 0)])]:
        misc.append(f'{db} {lab}: n={len(sub)}, female={100 * sub.female.mean():.1f}%, death={100 * sub.death.mean():.1f}%, '
                    f'median onset={sub.tto.median()} days (n={sub.tto.notna().sum()})')

# ---- indications
CANCER_EN = r'cancer|carcinoma|tumou?r|neoplasm|lymphoma|leuk|myeloma|melanoma|sarcoma|malignan|metasta|glioma|blastoma|mesothelioma|myelodysplas|adenocarcinoma|nsclc|sclc|seminoma|thymoma'
CANCER_JA = r'癌|がん|ガン|腫|リンパ腫|白血病|骨髄腫|肉腫|悪性|転移|芽腫|骨髄異形成'
UNK_EN = r'unknown indication|product used for unknown|^$'


def faers_indi_cat(ids):
    ii = IN[IN.id.isin(ids)].copy()
    ii['indi'] = ii.indi.fillna('').str.strip()
    out = {}
    for i, s in ii.groupby('id').indi:
        txt = [x for x in s if not re.search(UNK_EN, x)]
        out[i] = 'malignant' if any(re.search(CANCER_EN, x) for x in txt) else ('non-malignant' if txt else 'unknown')
    return pd.Series([out.get(i, 'unknown') for i in ids], index=ids)


jtd = jd[jd[ID].isin(J.index)]


def jader_indi_cat(ids):
    out = {}
    for i, s in jtd.groupby(ID)['使用理由']:
        txt = [x for x in s.fillna('') if x and '不明' not in x]
        out[i] = 'malignant' if any(re.search(CANCER_JA, x) for x in txt) else ('non-malignant' if txt else 'unknown')
    return pd.Series([out.get(i, 'unknown') for i in ids], index=ids)


T['indication'] = faers_indi_cat(T.index).values
J['indication'] = jader_indi_cat(J.index).values
rows = []
for db, df in [('FAERS', T), ('JADER', J)]:
    for grp, sub in [('anticancer', df[df.anticancer.astype(bool)]), ('comparator', df[~df.anticancer.astype(bool)])]:
        vc = sub.indication.value_counts()
        for cat in ['malignant', 'non-malignant', 'unknown']:
            rows.append(dict(db=db, group=grp, category=cat, n=int(vc.get(cat, 0)), pct=100 * vc.get(cat, 0) / len(sub)))
pd.DataFrame(rows).to_csv(R('r1_indications.csv'), index=False)

# ---- rituximab/cyclophosphamide with non-malignant indication removed from the anticancer group
RC_EN, RC_JA = 'RITUXIMAB|RITUXAN|MABTHERA|CYCLOPHOSPHAMIDE', 'リツキシマブ|シクロホスファミド'
other_en = ALL_AC[0].replace('|RITUXIMAB|RITUXAN|MABTHERA', '').replace('|CYCLOPHOSPHAMIDE', '')
other_ja = ALL_AC[1].replace('|リツキシマブ', '').replace('|シクロホスファミド', '')
fs = DR[DR.role.isin(['PS', 'SS'])]
f_rc_only = set(fs.id[fs.name.str.contains(RC_EN, na=False)]) - set(fs.id[fs.name.str.contains(other_en, na=False)])
jss = jtd[jtd['医薬品の関与'] == '被疑薬']
j_rc_only = set(jss[ID][jss[GN].str.contains(RC_JA, na=False)]) - set(jss[ID][jss[GN].str.contains(other_ja, na=False)])
for db, df, rc in [('FAERS', T, f_rc_only), ('JADER', J, j_rc_only)]:
    drop = df.index[df.anticancer.astype(bool) & df.index.isin(rc) & (df.indication != 'malignant')]
    misc.append(f'{db}: anticancer TTS with only rituximab/cyclophosphamide and non-malignant/unknown indication removed = {len(drop)}')
    sub = df.drop(drop)
    profile(db, 'excl. non-malignant rituximab/cyclophosphamide', sub, sub.anticancer.astype(bool))

# ---- strict comparator: exclude comparator reports with any broad anticancer drug (any role) or malignant indication
BROAD_EN = ALL_AC[0] + '|' + '|'.join("""BORTEZOMIB CARFILZOMIB IXAZOMIB LENALIDOMIDE POMALIDOMIDE THALIDOMIDE IBRUTINIB ACALABRUTINIB ZANUBRUTINIB
IMATINIB DASATINIB NILOTINIB BOSUTINIB PONATINIB AZACITIDINE DECITABINE CYTARABINE BENDAMUSTINE IFOSFAMIDE BLEOMYCIN MITOMYCIN
MELPHALAN BUSULFAN FLUDARABINE CLADRIBINE TEMOZOLOMIDE TAMOXIFEN LETROZOLE ANASTROZOLE EXEMESTANE FULVESTRANT LEUPROLIDE LEUPRORELIN
GOSERELIN DEGARELIX ABIRATERONE ENZALUTAMIDE APALUTAMIDE DAROLUTAMIDE BICALUTAMIDE PALBOCICLIB RIBOCICLIB ABEMACICLIB OLAPARIB
NIRAPARIB RUCAPARIB TALAZOPARIB CRIZOTINIB ALECTINIB BRIGATINIB LORLATINIB CERITINIB DABRAFENIB TRAMETINIB VEMURAFENIB ENCORAFENIB
BINIMETINIB COBIMETINIB SACITUZUMAB ENFORTUMAB BRENTUXIMAB POLATUZUMAB BLINATUMOMAB TECLISTAMAB DARATUMUMAB ELOTUZUMAB OBINUTUZUMAB
TISAGENLECLEUCEL AXICABTAGENE IDECABTAGENE CILTACABTAGENE LISOCABTAGENE BREXUCABTAGENE VENETOCLAX TEMSIROLIMUS VANDETANIB SELPERCATINIB
PRALSETINIB LAROTRECTINIB ENTRECTINIB CAPMATINIB TEPOTINIB SOTORASIB ADAGRASIB AMIVANTAMAB MOBOCERTINIB TOPOTECAN ERIBULIN IXABEPILONE
TRABECTEDIN LURBINECTEDIN MITOXANTRONE VINBLASTINE GEMTUZUMAB INOTUZUMAB ARSENIC CARMUSTINE LOMUSTINE DACARBAZINE PROCARBAZINE
CHLORAMBUCIL MERCAPTOPURINE THIOGUANINE PEMIGATINIB ERDAFITINIB MARGETUXIMAB MIRVETUXIMAB TISOTUMAB BELANTAMAB MOGAMULIZUMAB""".split())
BROAD_JA = ALL_AC[1] + '|' + '|'.join("""ボルテゾミブ カルフィルゾミブ イキサゾミブ レナリドミド ポマリドミド サリドマイド イブルチニブ アカラブルチニブ ザヌブルチニブ
イマチニブ ダサチニブ ニロチニブ ボスチニブ ポナチニブ アザシチジン デシタビン シタラビン ベンダムスチン イホスファミド ブレオマイシン
マイトマイシン メルファラン ブスルファン フルダラビン クラドリビン テモゾロミド タモキシフェン レトロゾール アナストロゾール エキセメスタン
フルベストラント リュープロレリン ゴセレリン デガレリクス アビラテロン エンザルタミド アパルタミド ダロルタミド ビカルタミド パルボシクリブ
アベマシクリブ オラパリブ ニラパリブ クリゾチニブ アレクチニブ ブリグチニブ ロルラチニブ セリチニブ ダブラフェニブ トラメチニブ
ベムラフェニブ エンコラフェニブ ビニメチニブ サシツズマブ エンホルツマブ ブレンツキシマブ ポラツズマブ ブリナツモマブ テクリスタマブ
ダラツムマブ エロツズマブ オビヌツズマブ チサゲンレクルユーセル アキシカブタゲン イデカブタゲン シルタカブタゲン リソカブタゲン
ベネトクラクス テムシロリムス バンデタニブ セルペルカチニブ ラロトレクチニブ エヌトレクチニブ カプマチニブ テポチニブ ソトラシブ
アミバンタマブ ノギテカン トポテカン エリブリン トラベクテジン ミトキサントロン ビンブラスチン ゲムツズマブ イノツズマブ 三酸化ヒ素
カルムスチン ダカルバジン プロカルバジン メルカプトプリン ペミガチニブ エルダフィチニブ モガムリズマブ""".split())
f_broad = set(DR.id[DR.name.str.contains(BROAD_EN, na=False)])
j_broad = set(jtd[ID][jtd[GN].str.contains(BROAD_JA, na=False)])
for db, df, br in [('FAERS', T, f_broad), ('JADER', J, j_broad)]:
    comp = df[~df.anticancer.astype(bool)]
    drop = comp.index[comp.index.isin(br) | (comp.indication == 'malignant')]
    misc.append(f'{db}: comparator TTS removed for strict comparator = {len(drop)} of {len(comp)} ({100 * len(drop) / len(comp):.1f}%)')
    sub = df.drop(drop)
    profile(db, 'strict comparator', sub, sub.anticancer.astype(bool))
pd.DataFrame(prof).to_csv(R('r1_profiles.csv'), index=False)

# ================================================================ 5. onset available vs not (anticancer TTS)
rows = []
for db, df in [('FAERS', T), ('JADER', J)]:
    A = df[df.anticancer.astype(bool)]
    has = A.tto.notna()
    misc.append(f'{db}: anticancer TTS with onset = {int(has.sum())}/{len(A)}')
    for var, cont in [('female', False), ('age', True), ('death', False), ('myocarditis', False), ('year', True), ('jp', False)]:
        if var == 'jp' and db == 'JADER':
            continue
        g, o = A[has], A[~has]
        if cont:
            fa, fb = f'{g[var].median():.0f}', f'{o[var].median():.0f}'
        else:
            fa, fb = f'{100 * g[var].mean():.1f}%', f'{100 * o[var].mean():.1f}%'
        rows.append(dict(db=db, variable=var, with_onset=fa, without_onset=fb, n_with=len(g), n_without=len(o), p=pval(g[var], o[var], cont)))
    for k in CLASS_NAMES:
        s = A[A[k].astype(bool)]
        rows.append(dict(db=db, variable=f'onset available: {k}', with_onset=int(s.tto.notna().sum()), without_onset=int(s.tto.isna().sum()),
                         n_with=np.nan, n_without=np.nan, p=np.nan))
pd.DataFrame(rows).to_csv(R('r1_onset_missing.csv'), index=False)

# ================================================================ 6. death models (logistic and Firth)
def firth(y, X, maxiter=100, tol=1e-8):
    X = np.asarray(X, float); y = np.asarray(y, float); beta = np.zeros(X.shape[1])
    for _ in range(maxiter):
        p = 1 / (1 + np.exp(-X @ beta)); w = p * (1 - p)
        XtWX = X.T @ (X * w[:, None]); inv = np.linalg.inv(XtWX)
        h = np.einsum('ij,jk,ik->i', X * np.sqrt(w)[:, None], inv, X * np.sqrt(w)[:, None])
        U = X.T @ (y - p + h * (0.5 - p))
        step = inv @ U
        beta_new = beta + step
        if np.max(np.abs(step)) < tol:
            beta = beta_new; break
        beta = beta_new
    p = 1 / (1 + np.exp(-X @ beta)); w = p * (1 - p)
    se = np.sqrt(np.diag(np.linalg.inv(X.T @ (X * w[:, None]))))
    return beta, se


rows = []
for db, df in [('FAERS', T), ('JADER', J)]:
    A = df[df.anticancer.astype(bool)].dropna(subset=['age', 'female']).copy()
    A['age_per_10y'] = A.age / 10
    cols = ['age_per_10y', 'female', 'myocarditis'] + [k for k in CLASS_NAMES if A[k].sum() >= 10]
    Z = sm.add_constant(A[cols].astype(float))
    misc.append(f'{db} death model: n={len(A)} (excluded for missing age/sex {int(df.anticancer.sum()) - len(A)}), deaths={int(A.death.sum())}')
    try:
        fit = sm.Logit(A.death.astype(float), Z).fit(disp=0, maxiter=200)
        ci = fit.conf_int()
        for c in cols:
            rows.append(dict(db=db, model='logistic', term=c, OR=np.exp(fit.params[c]), low=np.exp(ci.loc[c, 0]), high=np.exp(ci.loc[c, 1]), p=fit.pvalues[c]))
    except Exception as e:
        misc.append(f'{db} logistic failed: {e}')
    b, se = firth(A.death.values, Z.values)
    for j, c in enumerate(Z.columns):
        if c == 'const':
            continue
        z = b[j] / se[j]
        rows.append(dict(db=db, model='Firth', term=c, OR=np.exp(b[j]), low=np.exp(b[j] - 1.96 * se[j]), high=np.exp(b[j] + 1.96 * se[j]), p=2 * stats.norm.sf(abs(z))))
pd.DataFrame(rows).to_csv(R('r1_death_models.csv'), index=False)

# ================================================================ 7. % women: all reports vs TTS by class
rows = []
jfem = pd.Series(np.where(jmv['性別'].values == '女性', 1.0, np.where(jmv['性別'].values == '男性', 0.0, np.nan)), index=jall)
for k in CLASS_NAMES:
    fa = pd.Series(v_fem[vpos(fexp[k])]); ft = T[T[k].astype(bool)].female
    ja = jfem.reindex(list(jexp[k])); jt = J[J[k].astype(bool)].female
    rows.append(dict(exposure=k, faers_all_reports_female_pct=100 * fa.mean(), faers_tts_female_pct=100 * ft.mean(), faers_p=pval(ft, fa),
                     jader_all_reports_female_pct=100 * ja.mean(), jader_tts_female_pct=100 * jt.mean(), jader_p=pval(jt, ja)))
rows.append(dict(exposure='All anticancer (study drugs)', faers_all_reports_female_pct=100 * np.nanmean(v_fem[vpos(ac_any)]),
                 faers_tts_female_pct=100 * T[T.anticancer.astype(bool)].female.mean(),
                 jader_all_reports_female_pct=100 * jfem.reindex(list(jac_any)).mean(), jader_tts_female_pct=100 * J[J.anticancer.astype(bool)].female.mean()))
rows.append(dict(exposure='All reports', faers_all_reports_female_pct=100 * np.nanmean(v_fem), faers_tts_female_pct=100 * T.female.mean(),
                 jader_all_reports_female_pct=100 * jfem.mean(), jader_tts_female_pct=100 * J.female.mean()))
pd.DataFrame(rows).to_csv(R('r1_female_background.csv'), index=False)

# ================================================================ 8. 5-FU route and S-1 counts
raw = []
with open('/home/claude/rt/faers_r1/tts_drug.txt', encoding='latin-1') as fh:
    for l in fh:
        r = l.rstrip('\r\n').split('$')
        if len(r) == 14:
            raw.append((r[1], r[3], r[4].upper(), r[6].upper()))
        else:
            raw.append((r[1], r[4], (r[5] + ' ' + r[6]).upper(), r[8].upper() if len(r) > 8 else ''))
RD = pd.DataFrame(raw, columns=['id', 'role', 'name', 'route']).drop_duplicates()
RD['id'] = RD.id.astype(np.int64)
fu = RD[RD.id.isin(T.index) & RD.role.isin(['PS', 'SS']) & RD.name.str.contains('FLUOROURACIL')]
misc.append('FAERS TTS 5-FU suspect rows by route: ' + fu.groupby('route').id.nunique().sort_values(ascending=False).to_dict().__repr__())
misc.append(f'FAERS TTS reports with 5-FU suspect: {fu.id.nunique()}; with any topical/cutaneous route: '
            f'{fu[fu.route.str.contains("TOPICAL|CUTANEOUS|TRANSDERMAL|DERMAL", na=False)].id.nunique()}')
s1_en = 'GIMERACIL|OTERACIL|TS-1|TEYSUNO'
misc.append(f'S-1 (any suspect) TTS: FAERS {T.index.isin(set(DR.id[DR.role.isin(["PS", "SS"]) & DR.name.str.contains(s1_en, na=False)])).sum()}, '
            f'JADER {J.index.isin(set(js[ID][js[GN].str.contains("テガフール・ギメラシル", na=False)])).sum()}')
misc.append(f'S-1 (any suspect) all reports: JADER {len(set(js[ID][js[GN].str.contains("テガフール・ギメラシル", na=False)]))}')
open(R('r1_misc.txt'), 'w').write('\n'.join(misc) + '\n')
print('\n'.join(misc))
