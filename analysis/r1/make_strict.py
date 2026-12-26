import os, re, sys, numpy as np, pandas as pd
sys.path.insert(0, '/home/claude/repo_restore/repo/analysis')
from common import CLASSES, CLASS_NAMES, OTHER_AC, ALL_AC
W = lambda n: os.path.join('/home/claude/rt/work', n)
ID, GN = '識別番号', '医薬品（一般名）'
misc=[]; STRICT_DROP={}
T = pd.read_parquet(W('cases_faers.parquet')); J = pd.read_parquet(W('cases_jader.parquet'))
DR = pd.read_parquet(W('faers_tts_drug.parquet')); IN = pd.read_parquet(W('faers_tts_indi.parquet'))
jd = pd.read_parquet(W('jader_drug.parquet'))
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
    STRICT_DROP[db] = list(drop)



print(misc)
import json
os.makedirs('/home/claude/rt/work_strict', exist_ok=True)
for f in os.listdir('/home/claude/rt/work'):
    dst=os.path.join('/home/claude/rt/work_strict', f)
    if not os.path.exists(dst): os.symlink(os.path.join('/home/claude/rt/work', f), dst)
for db, df, fn in [('FAERS', T, 'cases_faers.parquet'), ('JADER', J, 'cases_jader.parquet')]:
    p=os.path.join('/home/claude/rt/work_strict', fn)
    if os.path.islink(p): os.unlink(p)
    df.drop(columns=['indication']).drop(STRICT_DROP[db]).to_parquet(p)
    pd.Series(STRICT_DROP[db]).to_csv(f'/home/claude/rt/results/r1_strict_drop_{db}.csv', index=False)
print({k:len(v) for k,v in STRICT_DROP.items()})
