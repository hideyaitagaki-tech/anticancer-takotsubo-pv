"""Build revised Tables 1-4 and Additional file 1 (Tables S1-S8) for the R1 revision."""
import copy, re, sys
import numpy as np, pandas as pd
from scipy import stats
import docx
from docx.shared import Pt, Cm
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

RS = '/home/claude/rt/results/'; RT = '/home/claude/rt/results_strict/'; WS = '/home/claude/rt/work_strict/'
OUT = sys.argv[1] if len(sys.argv) > 1 else '/home/claude/rt/r1/out/'
import os; os.makedirs(OUT, exist_ok=True)
M = '\x00'
OLD_AF = '/mnt/user-data/outputs/Additional_file_1.docx'

LAB = {'EGFR-TKI': 'EGFR-TKIs', 'Anti-HER2': 'Anti-HER2 agents', 'Taxane': 'Taxanes', 'Platinum': 'Platinum agents',
       'Fluoropyrimidine': 'Fluoropyrimidines', 'ICI': 'ICIs', 'Anti-VEGF': 'Anti-VEGF/VEGFR agents',
       'Anti-EGFR mAb': 'Anti-EGFR antibodies', 'Anthracycline': 'Anthracyclines',
       'Osimertinib': '   Osimertinib', 'Trastuzumab': '   Trastuzumab', '5-FU (intravenous)': '   5-FU (intravenous)'}
CLS = ['EGFR-TKI', 'Anti-HER2', 'Taxane', 'Platinum', 'Fluoropyrimidine', 'ICI', 'Anti-VEGF', 'Anti-EGFR mAb', 'Anthracycline']
EXP = CLS + ['Osimertinib', 'Trastuzumab', '5-FU (intravenous)']


from decimal import Decimal, ROUND_HALF_UP
def hu(x, nd=0):
    q = Decimal(1).scaleb(-nd)
    return str(Decimal(repr(float(x))).quantize(q, rounding=ROUND_HALF_UP))


def pv(p):
    if p is None or (isinstance(p, float) and np.isnan(p)): return ''
    return '<0.001' if p < 0.001 else f'{p:.3f}'


def ci(r, l, h, sig=None, cases=None):
    if r is None or (isinstance(r, float) and np.isnan(r)): return '—'
    s = f'{r:.2f} ({l:.2f}–{h:.2f})'
    if sig is None: sig = (cases is None or cases >= 3) and l > 1
    return s + (' *' if sig else '')


# ---------------------------------------------------------------- docx helpers
def new_doc(landscape=True):
    d = docx.Document()
    st = d.styles['Normal']; st.font.name = 'Times New Roman'; st.font.size = Pt(10)
    st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Times New Roman')
    s = d.sections[0]
    if landscape:
        s.orientation = WD_ORIENT.LANDSCAPE; s.page_width, s.page_height = Cm(29.7), Cm(21.0)
    else:
        s.page_width, s.page_height = Cm(21.0), Cm(29.7)
    for m in ('left_margin', 'right_margin', 'top_margin', 'bottom_margin'): setattr(s, m, Cm(2.0))
    return d


def border(cell, edges):
    tcPr = cell._tc.get_or_add_tcPr()
    b = tcPr.find(qn('w:tcBorders'))
    if b is None: b = OxmlElement('w:tcBorders'); tcPr.append(b)
    for e in edges:
        el = OxmlElement(f'w:{e}'); el.set(qn('w:val'), 'single'); el.set(qn('w:sz'), '8'); el.set(qn('w:color'), '000000')
        b.append(el)


def para(d, text, bold_prefix=None, size=10, after=6):
    p = d.add_paragraph()
    if bold_prefix:
        r = p.add_run(bold_prefix); r.bold = True; r.font.size = Pt(size)
    r = p.add_run(text); r.font.size = Pt(size)
    p.paragraph_format.space_after = Pt(after)
    return p


def table(d, title, header_rows, rows, note, size=8, bold_rows=()):
    """header_rows: list of lists (strings; '' merged with left if prefixed by M)."""
    t_title = d.add_paragraph(); r = t_title.add_run(title); r.bold = True; r.font.size = Pt(10)
    t_title.paragraph_format.space_before = Pt(4); t_title.paragraph_format.space_after = Pt(5)
    ncol = max(len(h) for h in header_rows + rows)
    t = d.add_table(rows=0, cols=ncol)
    allrows = header_rows + rows
    for i, rr in enumerate(allrows):
        cells = t.add_row().cells
        for j in range(ncol):
            txt = rr[j] if j < len(rr) else ''
            cells[j].text = ''
            p = cells[j].paragraphs[0]
            run = p.add_run('' if txt == M else txt)
            run.font.size = Pt(size)
            if i < len(header_rows) or (i - len(header_rows)) in bold_rows: run.bold = True
            p.paragraph_format.space_after = Pt(0)
            if j > 0: p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        # merges
        j = 0
        while j < ncol:
            if j + 1 < ncol and j + 1 < len(rr) and rr[j + 1] == M:
                k = j + 1
                while k + 1 < ncol and k + 1 < len(rr) and rr[k + 1] == M: k += 1
                cells[j].merge(cells[k]); j = k + 1
            else:
                j += 1
    t.autofit = False
    W = (d.sections[0].page_width - d.sections[0].left_margin - d.sections[0].right_margin)
    first = int(W * (0.22 if ncol > 6 else 0.35)); rest = int((W - first) / max(ncol - 1, 1))
    for j, col in enumerate(t.columns): col.width = first if j == 0 else rest
    grid = t._tbl.tblGrid
    for j, gc in enumerate(grid.findall(qn('w:gridCol'))): gc.set(qn('w:w'), str(int((first if j == 0 else rest) / 635)))
    for row in t.rows:
        for j, c in enumerate(row.cells): c.width = first if j == 0 else rest
    for c in t.rows[0].cells: border(c, ['top'])
    for c in t.rows[len(header_rows) - 1].cells: border(c, ['bottom'])
    for c in t.rows[-1].cells: border(c, ['bottom'])
    if note:
        p = d.add_paragraph(); r = p.add_run(note); r.font.size = Pt(8); p.paragraph_format.space_before = Pt(4)
    d.add_paragraph()
    return t


# ---------------------------------------------------------------- data
J = pd.read_parquet(WS + 'cases_jader.parquet'); F = pd.read_parquet(WS + 'cases_faers.parquet')
for x in (J, F): x['anticancer'] = x.anticancer.astype(bool)
DB = {'JADER': J, 'FAERS': F, 'FAERS excluding Japan': F[F.jp == 0]}


def p_bin(a, b):
    t = np.array([[a.sum(), len(a) - a.sum()], [b.sum(), len(b) - b.sum()]])
    return stats.fisher_exact(t)[1] if t.min() < 5 else stats.chi2_contingency(t)[1]


def npct(s):
    s = s.dropna(); return f'{int(s.sum())} ({hu(100 * s.mean(), 1)})'


# ================================================================ Table 1
hdr = [['', 'JADER', M, M, 'FAERS', M, M, 'FAERS excluding Japan', M, M],
       ['Characteristic'] + ['Anticancer drug-associated TTS', 'Comparator TTS reports', 'p'] * 3]
items = [('No. of reports', None), ('Age, median (IQR), years', 'agemed'), ('Female sex, n (%)', 'female'),
         ('Age ≥70 years, n (%)', 'age70'), ('Co-reported myocarditis, n (%)', 'myocarditis'),
         ('Co-reported coronary vasospasm, n (%)', 'vasospasm'), ('Co-reported cardiogenic shock, n (%)', 'cardiogenic_shock'),
         ('Co-reported cardiac arrest, n (%)', 'cardiac_arrest'), ('Reported death, n (%)', 'death'),
         ('Life-threatening event, n (%)', 'life_threatening'), ('Hospitalization, n (%)', 'hospitalised'),
         ('Severe composite outcome, n (%)', 'severe_composite')]
rows = []
T1 = {}
for lab, v in items:
    r = [lab]
    for db, x in DB.items():
        A, O = x[x.anticancer], x[~x.anticancer]
        if v is None: r += [str(len(A)), str(len(O)), '']; continue
        if v == 'agemed':
            if db == 'JADER': r += ['—', '—', '']; continue
            a, o = A.age.dropna(), O.age.dropna()
            r += [f'{a.median():.0f} ({a.quantile(.25):.0f}–{a.quantile(.75):.0f})', f'{o.median():.0f} ({o.quantile(.25):.0f}–{o.quantile(.75):.0f})', pv(stats.mannwhitneyu(a, o)[1])]; continue
        if v == 'age70':
            a, o = (A.age.dropna() >= 70).astype(int), (O.age.dropna() >= 70).astype(int)
        else:
            if v not in x or (db == 'JADER' and v in ('life_threatening', 'hospitalised')): r += ['—', '—', '']; continue
            a, o = A[v].dropna(), O[v].dropna()
        r += [npct(a), npct(o), pv(p_bin(a, o))]
        T1[(db, v)] = (a, o)
    rows.append(r)
hist = pd.read_csv(RT + 'table_history_jader.csv')
rows.append(['Medical history (JADER only), n (%)'] + [''] * 9)
nA, nO = int((J.anticancer).sum()), int((~J.anticancer).sum())
hmap = {'Hypertension': 'Hypertension', 'Diabetes': 'Diabetes', 'Dyslipidaemia': 'Dyslipidemia', 'Psychiatric disorder': 'Psychiatric disorders',
        'Neurological disorder': 'Neurological disorders', 'Coronary disease': 'Coronary artery disease', 'Asthma/COPD': 'Asthma/COPD'}
for _, h in hist.iterrows():
    a = int(h.anticancer.split()[0]); o = int(h.other.split()[0])
    rows.append(['   ' + hmap[h.history], f'{a} ({hu(100 * a / nA, 1)})', f'{o} ({hu(100 * o / nO, 1)})', pv(h.p)] + ['—', '—', '', '—', '—', ''])
d = new_doc()
table(d, 'Table 1. Characteristics of anticancer drug-associated Takotsubo syndrome and comparator Takotsubo syndrome reports in JADER, FAERS, and FAERS excluding reports from Japan',
      hdr, rows,
      'Anticancer drug-associated TTS: TTS reports with any of the nine study classes or other major anticancer drugs (gemcitabine, pemetrexed, irinotecan, etoposide, cyclophosphamide, vincristine, vinorelbine, or rituximab) as a suspect drug. Comparator TTS reports: TTS reports without these drugs as suspect drugs, excluding reports containing any anticancer drug in any role or a malignant indication (JADER, 68 reports; FAERS, 357 reports excluded). Results using the comparison group before this exclusion are shown in Table S8B. JADER records age in 10-year bands; the median age was therefore not calculated. Life-threatening events and hospitalization are recorded only in FAERS. The severe composite outcome comprised co-reported cardiogenic shock, co-reported cardiac arrest, reported death, or (FAERS only) a life-threatening event. Reported death was a report outcome of death (FAERS) or an outcome of death for the TTS event (JADER). Medical history is recorded only in JADER; psychiatric disorders included depression, anxiety, schizophrenia, bipolar disorder, and panic disorder, and neurological disorders included epilepsy, cerebral infarction, intracranial hemorrhage, Parkinson disease, and dementia. Percentages were calculated among reports with available data. COPD, chronic obstructive pulmonary disease; FAERS, US Food and Drug Administration Adverse Event Reporting System; IQR, interquartile range; JADER, Japanese Adverse Drug Event Report database; TTS, Takotsubo syndrome.',
      size=8)
d.save(OUT + 'Table1.docx')

# ================================================================ Table 2 (class profiles; unchanged except labels)
cp = pd.read_csv(RS + 'table_class_profiles.csv')
def med(x):
    return hu(x, 1) if abs(x * 2 - round(x * 2)) < 1e-9 and (x * 2) % 2 == 1 else hu(x, 0)
Jall = pd.read_parquet('/home/claude/rt/work/cases_jader.parquet'); Fall = pd.read_parquet('/home/claude/rt/work/cases_faers.parquet')
hdr = [['Drug class', 'n', 'Female, %', 'Age, median (years)', 'Time to onset, median (IQR) [n], days', 'Weibull β (95% CI)', 'Reported death, %', 'Co-reported myocarditis, %', 'Co-reported cardiogenic shock, %']]
rows = []; bold = []
for db, X in [('FAERS', Fall), ('JADER', Jall)]:
    bold.append(len(rows)); rows.append([db] + [''] * 8)
    for k in CLS + ['All anticancer']:
        r = cp[(cp.db == db) & (cp.cls == k)].iloc[0]
        S = X[X.anticancer.astype(bool)] if k == 'All anticancer' else X[X[k].astype(bool)]
        assert len(S) == r.n
        lab = 'All anticancer drugs' if k == 'All anticancer' else LAB[k]
        t = S.tto.dropna(); t = t[t >= 0]
        tto = f'{med(t.median())} ({hu(t.quantile(.25))}–{hu(t.quantile(.75))}) [{len(t)}]' if len(t) else '—'
        wb = f'{r.weibull_beta:.2f} ({r.weibull_low:.2f}–{r.weibull_high:.2f})' if not np.isnan(r.weibull_beta) else '—'
        pc_ = lambda v: hu(100 * S[v].dropna().mean(), 1)
        rows.append([lab, str(len(S)), pc_('female'), '—' if db == 'JADER' else hu(S.age.dropna().median()), tto, wb,
                     pc_('death'), pc_('myocarditis'), pc_('cardiogenic_shock')])
d = new_doc()
table(d, 'Table 2. Clinical profiles and time to onset of Takotsubo syndrome by anticancer drug class', hdr, rows,
      'Reports with more than one suspect class are counted in each class. Time to onset was calculated from the earliest start date of a suspect anticancer drug to the event date for reports with complete dates (year, month, and day); negative intervals were excluded and same-day onset was set to 0.5 days. The Weibull shape parameter β was estimated by maximum likelihood when at least 10 reports were available, with 95% CIs from 300 bootstrap resamples; the distribution describes reported cases and does not estimate the hazard among treated patients. Characteristics of reports with and without calculable onset are compared in Table S8D. Age is not shown for JADER because it is recorded in 10-year bands. CI, confidence interval; EGFR-TKI, epidermal growth factor receptor tyrosine kinase inhibitor; FAERS, US Food and Drug Administration Adverse Event Reporting System; ICI, immune checkpoint inhibitor; IQR, interquartile range; JADER, Japanese Adverse Drug Event Report database.',
      size=8, bold_rows=bold)
d.save(OUT + 'Table2.docx')

# ================================================================ Table 3 (regimens)
rg = pd.read_csv(RS + 'table_ror_regimens.csv')
order = rg.exposure.drop_duplicates().tolist()
order = [o for o in order if not o.startswith('Any ')]
def rname(s):
    s = s.replace(' monotherapy', ' without other study drugs').replace('+/-', '±')
    return s
hdr = [['', 'FAERS', M, 'JADER', M], ['Regimen', 'Cases', 'ROR (95% CI)', 'Cases', 'ROR (95% CI)']]
rows = []
for o in order:
    r = [rname(o)]
    for db in ['FAERS', 'JADER']:
        x = rg[(rg.exposure == o) & (rg.db == db)].iloc[0]
        r += [str(int(x.cases)), ci(x.ROR, x.CI_low, x.CI_high, cases=x.cases) if x.cases >= 3 else '—']
    rows.append(r)
d = new_doc(landscape=False)
table(d, 'Table 3. Reporting odds ratios for Takotsubo syndrome by treatment regimen (exploratory analysis)', hdr, rows,
      'Regimens were identified when all component drugs were reported as suspect drugs in the same report, which cannot confirm simultaneous administration; additional drugs were allowed unless a regimen is labeled "without other study drugs," in which no other study drug was reported as a suspect drug (other drugs may have been recorded as concomitant). Intravenous 5-FU was identified by the generic name fluorouracil. RORs were calculated when at least 3 cases were reported. * Disproportionality signal (≥3 cases and lower 95% CI limit > 1). AC, doxorubicin plus cyclophosphamide; CAPOX, capecitabine plus oxaliplatin; FOLFIRI, fluorouracil, leucovorin, and irinotecan; FOLFOX, fluorouracil, leucovorin, and oxaliplatin; FP, fluoropyrimidine; ICI, immune checkpoint inhibitor; R-CHOP, rituximab, cyclophosphamide, doxorubicin, vincristine, and prednisone; ROR, reporting odds ratio; SOX, S-1 plus oxaliplatin.',
      size=8)
d.save(OUT + 'Table3.docx')

# ================================================================ Table 4
a, o = T1[('FAERS', 'female')]
def pc(k):
    a, o = T1[('FAERS', k)]; return f'{hu(100 * o.mean(), 1)}%', f'{hu(100 * a.mean(), 1)}%'
tr = pd.read_csv(RT + 'table_triggers_anticancer_vs_other.csv')
def trg(name):
    x = tr[(tr.trigger == name) & (tr.db == 'FAERS')].iloc[0]
    g = lambda s: re.search(r'\(([\d.]+%)\)', s).group(1)
    return g(x.other), g(x.anticancer)
Fa, Fo = F[F.anticancer].age.dropna(), F[~F.anticancer].age.dropna()
hdr = [['', 'InterTAK registry', M, 'Present study (FAERS)', M],
       ['Characteristic', 'Typical TTS [2]', 'Cancer-associated TTS [3]', 'Comparator TTS reports', 'Anticancer drug-associated TTS']]
rows = [['Female', '89.8%', '87.6%', *pc('female')],
        ['Age', 'Mean 66.4 years', 'Mean 69.5 years', f'Median {Fo.median():.0f} years', f'Median {Fa.median():.0f} years'],
        ['Emotional trigger / psychological stress', '27.7%', '18.0%', *trg('Psychological stress')],
        ['Physical trigger', '36.0%', '47.9%', '—', '—'],
        ['Neurological event', '—', '—', *trg('Neurological event')],
        ['Cardiogenic shock', '9.9%', '11.7%', *pc('cardiogenic_shock')],
        ['Cardiopulmonary resuscitation / cardiac arrest', '8.6%', '9.8%', *pc('cardiac_arrest')],
        ['Death', '4.1% (in-hospital)', '6.7% (in-hospital)', *pc('death')]]
d = new_doc(landscape=False)
table(d, 'Table 4. Comparison of typical Takotsubo syndrome, cancer-associated Takotsubo syndrome, and Takotsubo syndrome reports in the present study', hdr, rows,
      'Data for InterTAK are from Templin et al. [2] and Cammann et al. [3]. InterTAK is a registry of confirmed cases, whereas the present study used a spontaneous reporting database; because data collection methods and definitions differ, values cannot be directly compared. Comparator TTS reports exclude reports with cancer or anticancer drugs and are not representative of typical TTS. Triggers in InterTAK were categorized as emotional or physical, whereas those in the present study were based on co-reported adverse events. Death in the present study is the reported outcome and is not limited to in-hospital death. —, not applicable. FAERS, US Food and Drug Administration Adverse Event Reporting System; InterTAK, International Takotsubo Registry; TTS, Takotsubo syndrome.',
      size=8)
d.save(OUT + 'Table4.docx')

# ================================================================ Additional file 1
old = docx.Document(OLD_AF)
d = new_doc()
for i, ptxt in enumerate(['Additional file 1', 'Agent-Specific Clinical Profiles of Anticancer Drug-Associated Takotsubo Syndrome: A Dual-Database Pharmacovigilance Study Using JADER and FAERS',
                          'Cardio-Oncology', 'Hideya Itagaki', 'Division of Emergency and Disaster Medicine, Tohoku Medical and Pharmaceutical University Hospital, Sendai, Japan',
                          'Corresponding author: Hideya Itagaki (hideya.itagaki@gmail.com)']):
    p = d.add_paragraph(); r = p.add_run(ptxt); r.bold = i < 2; r.font.size = Pt(12 if i < 2 else 10)
d.add_page_break()


def copy_old(idx, title_contains, fix=None):
    """copy the title paragraph, table idx and following note paragraph from the old Additional file."""
    body = old.element.body
    tbl = old.tables[idx]._tbl
    prev = tbl.getprevious(); nxt = tbl.getnext()
    for ei, el in enumerate((prev, tbl, nxt)):
        e = copy.deepcopy(el)
        if fix:
            for tnode in e.iter(qn('w:t')):
                for a_, b_ in fix: tnode.text = (tnode.text or "").replace(a_, b_)
        v = '20' if ei == 0 else '16'
        for sz in e.iter(qn('w:sz')):
            if sz.getparent().tag == qn('w:rPr'): sz.set(qn('w:val'), v)
        for sz in e.iter(qn('w:szCs')): sz.set(qn('w:val'), v)
        d.element.body.insert(len(d.element.body) - 1, e)
    d.add_paragraph()


copy_old(0, 'S1a', fix=[('anticancer-associated', 'anticancer drug-associated')])
copy_old(1, 'S1b', fix=[(' monotherapy', ' without other study drugs'), ('labeled as monotherapy', 'labeled "without other study drugs"'),
                        ('as the only study drug', 'with no other study drug as a suspect drug')])
# fix S1b note
for p in d.paragraphs:
    if p.text.startswith('Additional drugs were allowed'):
        for r in p.runs[1:]: r.text = ''
        p.runs[0].text = ('Regimens were defined by co-reported suspect drugs, which cannot confirm simultaneous administration. Additional drugs were allowed unless a regimen is labeled "without other study drugs," in which no other study drug (Table S1a and the drugs used to define regimens) was reported as a suspect drug; other drugs may have been recorded as concomitant. FP, fluoropyrimidine; ICI, immune checkpoint inhibitor; PD-1/PD-L1, programmed cell death 1/programmed death-ligand 1.')

# --- S2a
rc = pd.read_csv(RS + 'table_ror_classes.csv')
x2 = pd.read_csv(RS + 'r1_2x2.csv')
hdr = [['', 'JADER (main)', M, M, 'FAERS (main)', M, M, 'FAERS excluding Japan', M, M, 'FAERS, PS only', M, M],
       ['Class / drug'] + ['Cases', 'Exposed reports', 'ROR (95% CI)'] * 4]
rows = []
for k in EXP:
    r = [LAB[k]]
    for db, an in [('JADER', 'main'), ('FAERS', 'main'), ('FAERS', 'excluding Japan'), ('FAERS', 'PS only')]:
        x = rc[(rc.db == db) & (rc.analysis == an) & (rc.exposure == k)].iloc[0]
        r += [str(int(x.cases)), f'{int(x.exposed_reports):,}', ci(x.ROR, x.CI_low, x.CI_high, cases=x.cases)]
    rows.append(r)
table(d, 'Table S2a. Reporting odds ratios: main analysis and sensitivity analyses (1) and (2), with contingency counts', hdr, rows,
      'Cases, TTS reports with exposure; exposed reports, all reports with exposure. Total TTS reports and total reports were 670 and 1,049,684 in JADER, 5390 and 20,586,715 in FAERS, and 4788 and 19,946,107 in FAERS excluding Japan; the remaining cells of each 2 × 2 table can be derived from these totals. Reports with more than one suspect class contribute as exposed to each class. * Disproportionality signal (≥3 cases and lower 95% CI limit > 1). Indented rows show representative drugs. CI, confidence interval; PS, primary suspect; ROR, reporting odds ratio.',
      size=8)

# --- S2b (copied, unchanged; note updated)
copy_old(3, 'S2b', fix=[('Death, %', 'Reported death, %'), ('Excluding cases with co-reported catecholamine administration (3 cases in JADER and 7 in FAERS) did not change the clinical profiles (data not shown).',
                         'Sensitivity analyses (3) and (4). Excluding cases with co-reported catecholamine administration (3 in JADER and 7 in FAERS) did not change the clinical profiles (data not shown).')])
# --- S3 (copied)
copy_old(4, 'S3', fix=[('anticancer-associated', 'anticancer drug-associated')])

# --- S4 (Firth)
dm = pd.read_csv(RS + 'r1_death_models.csv')
vl = {'age_per_10y': 'Age (per 10 years)', 'female': 'Female sex', 'myocarditis': 'Co-reported myocarditis', **{k: LAB[k] for k in CLS}}
hdr = [['', 'FAERS', M, 'JADER (reference only)', M], ['Variable', 'Odds ratio (95% CI)', 'p', 'Odds ratio (95% CI)', 'p']]
rows = []
for v, lab in vl.items():
    r = [lab]
    for db in ['FAERS', 'JADER']:
        x = dm[(dm.db == db) & (dm.model == 'Firth') & (dm.term == v)]
        if len(x) == 0: r += ['—', '—']; continue
        x = x.iloc[0]; r += [f'{x.OR:.2f} ({x.low:.2f}–{x.high:.2f})', pv(x.p)]
    rows.append(r)
table(d, 'Table S4. Factors associated with reported death in anticancer drug-associated Takotsubo syndrome (Firth penalized logistic regression)', hdr, rows,
      'FAERS: n = 813 reports with available age and sex (114 reported deaths; 129 reports with missing age or sex excluded). JADER: n = 176 (20 reported deaths); because of the small number of deaths and classes without deaths, estimates are unstable and are shown for reference only. Reported death was a report outcome of death (FAERS) or an outcome of death for the TTS event (JADER). Age was entered per 10 years; drug classes with at least 10 reports were entered as separate binary indicators (each vs not exposed), so that each report contributed one observation. Firth regression was used to reduce small-sample bias; conventional logistic regression gave similar FAERS estimates (fluoropyrimidines, 0.18 [0.09–0.36]). —, not included in the model. CI, confidence interval.',
      size=8)

# --- S5 combos
cb = pd.read_csv(RS + 'table_ror_class_combinations.csv')
def cname(s):
    for k in CLS: s = re.sub(r'(?<![\w-])' + re.escape(k) + r'(?![\w])', LAB[k], s)
    return s
rows = [[cname(x.exposure), str(int(x.cases)), ci(x.ROR, x.CI_low, x.CI_high, cases=x.cases)] for _, x in cb.iterrows()]
table(d, 'Table S5. Reporting odds ratios for two-class combinations compared with each class alone (FAERS)', [['Exposure', 'Cases', 'ROR (95% CI)']], rows,
      'Pairs with at least 3 Takotsubo syndrome cases exposed to both classes are shown. "Without" denotes reports in which the other class was not a suspect drug. * Disproportionality signal. ROR, reporting odds ratio.',
      size=8)
# --- S6 (copied)
copy_old(7, 'S6')

# --- S7 triggers (strict comparator)
nm = [('Potential precipitants', None), ('Any potential precipitant', 'Any potential precipitant'), ('Infection or sepsis', 'Infection/sepsis'),
      ('Hypersensitivity or anaphylaxis', 'Hypersensitivity/anaphylaxis'), ('Endocrine disorders (thyroid or adrenal)', 'Endocrine (thyroid/adrenal)'),
      ('Myositis or myasthenia gravis', 'Myositis/myasthenia gravis'), ('Bleeding or anemia', 'Bleeding/anaemia'),
      ('Electrolyte or metabolic disturbance', 'Electrolyte/metabolic disturbance'), ('Neurological event', 'Neurological event'),
      ('Psychological stress', 'Psychological stress'), ('Surgery or procedure', 'Surgery/procedure'),
      ('Symptoms possibly reflecting TTS itself', None), ('Dyspnea or respiratory failure', 'Respiratory failure/distress'),
      ('Nausea, vomiting, or diarrhea', 'Vomiting/diarrhoea/dehydration'), ('Pain (including chest pain)', 'Pain')]
nJ = (int(J.anticancer.sum()), int((~J.anticancer).sum())); nF = (int(F.anticancer.sum()), int((~F.anticancer).sum()))
hdr = [['', 'JADER', M, M, 'FAERS', M, M],
       ['Event', f'Anticancer drug-associated (n = {nJ[0]}), n (%)', f'Comparator (n = {nJ[1]}), n (%)', 'p',
        f'Anticancer drug-associated (n = {nF[0]}), n (%)', f'Comparator (n = {nF[1]}), n (%)', 'p']]
rows = []; bold = []
def fmt(s):
    m = re.match(r'(\d+)/\d+ \(([\d.]+)%\)', s); return f'{m.group(1)} ({m.group(2)})'
for lab, key in nm:
    if key is None: bold.append(len(rows)); rows.append([lab] + [''] * 6); continue
    r = ['   ' + lab]
    for db in ['JADER', 'FAERS']:
        x = tr[(tr.trigger == key) & (tr.db == db)].iloc[0]; r += [fmt(x.anticancer), fmt(x.other), pv(x.p)]
    rows.append(r)
table(d, 'Table S7. Co-reported events: anticancer drug-associated Takotsubo syndrome vs comparator Takotsubo syndrome reports', hdr, rows,
      'An event was counted when any co-reported preferred term contained the corresponding terms listed in the analysis code (GitHub). Co-reporting does not establish the temporal relationship with TTS, and the absence of a report does not indicate the absence of the event. Dyspnea or respiratory failure, nausea, vomiting, or diarrhea, and pain (including chest pain) cannot be distinguished from symptoms of TTS itself and were therefore not counted as potential precipitants. Class-specific proportions are shown in Figure 3. TTS, Takotsubo syndrome.',
      size=8, bold_rows=bold)

# --- S8A
se = pd.read_csv(RS + 'r1_ror_sensitivity.csv')
ans = [('excl. myocarditis/vasospasm', 'Excluding myocarditis/vasospasm (5)'), ('CASEID-only deduplication', 'CASEID-level deduplication only (6)'),
       ('MH-adjusted (age, sex, period)', 'MH-adjusted ROR (7)'), ('Oncology-restricted multivariable OR', 'Within oncology reports, adjusted OR (8)')]
for db in ['FAERS', 'JADER']:
    use = [a for a in ans if not (db == 'JADER' and a[0] == 'CASEID-only deduplication')]
    hdr = [['Class / drug'] + sum([[lab, M, M] for _, lab in use], []),
           [''] + ['Cases', 'Exposed reports', 'Estimate (95% CI)'] * len(use)]
    rows = []
    for k in EXP:
        r = [LAB[k]]
        for an, _ in use:
            x = se[(se.db == db) & (se.analysis == an) & (se.exposure == k)]
            if len(x) == 0: r += ['', '', '—']; continue
            x = x.iloc[0]
            sig = None if an != 'Oncology-restricted multivariable OR' else (x.CI_low > 1)
            r += [str(int(x.cases)), f'{int(x.exposed):,}', ci(x.ROR, x.CI_low, x.CI_high, sig=sig, cases=x.cases)]
        rows.append(r)
    tot = {'FAERS': 'Total TTS reports/total reports: (5) 5299/20,586,624; (6) 5686/20,586,715; (7) 5390/20,586,715; (8) 942/1,486,712 (oncology reports only).',
           'JADER': 'Total TTS reports/total reports: (5) 645/1,049,659; (7) 670/1,049,684; (8) 183/236,117 (oncology reports only).'}[db]
    note = (f'Numbers in parentheses refer to the sensitivity analyses listed in the Methods. {tot} '
            '(5) Reports with a co-reported preferred term containing "myocarditis," "coronary artery spasm," "vasospasm," or "Prinzmetal" were excluded. '
            '(6) Secondary patient-level deduplication not applied (FAERS only). (7) Mantel–Haenszel ROR stratified by age group, sex, and reporting period. '
            '(8) Logistic regression restricted to reports with a suspect study anticancer drug, with all nine classes, age group, sex, and reporting period entered simultaneously; the estimate is an odds ratio vs other anticancer drugs, not an ROR, and representative drugs were not modelled. '
            '* ROR signal (≥3 cases and lower 95% CI limit > 1) or OR with lower 95% CI limit > 1. CI, confidence interval; MH, Mantel–Haenszel; OR, odds ratio; ROR, reporting odds ratio.')
    table(d, f'Table S8A{"" if db == "FAERS" else " (continued)"}. Additional sensitivity analyses of disproportionality, {db}', hdr, rows, note, size=8)

# --- S8B clinical-profile sensitivity + women
pr = pd.read_csv(RS + 'r1_profiles.csv')
def prow(db, an, var):
    x = pr[(pr.db == db) & (pr.analysis == an) & (pr.variable == var)]
    if len(x) == 0: return ['—', '—', '']
    x = x.iloc[0]
    f = (lambda s: re.sub(r'(\d+)/(\d+) \(([\d.]+)%\)', r'\1/\2 (\3)', str(s)))
    return [f(x.anticancer), f(x.comparator), pv(x.p)]
# strict comparator excluding myocarditis/vasospasm: compute directly
def strict_excl(x, var):
    x = x[(x.myocarditis == 0) & (x.vasospasm == 0)]
    A, O = x[x.anticancer][var].dropna(), x[~x.anticancer][var].dropna()
    return [f'{int(A.sum())}/{len(A)} ({hu(100 * A.mean(), 1)})', f'{int(O.sum())}/{len(O)} ({hu(100 * O.mean(), 1)})', pv(p_bin(A, O))]
def strict_main(x, var):
    A, O = x[x.anticancer][var].dropna(), x[~x.anticancer][var].dropna()
    return [f'{int(A.sum())}/{len(A)} ({hu(100 * A.mean(), 1)})', f'{int(O.sum())}/{len(O)} ({hu(100 * O.mean(), 1)})', pv(p_bin(A, O))]
an_list = [('Main analysis (comparator excluding cancer/anticancer drugs)', 'strict', None),
           ('Excluding myocarditis/vasospasm (5)', 'strict_excl', None),
           ('Comparison group before excluding cancer/anticancer drugs (10)', 'pr', 'main'),
           ('Excluding non-malignant rituximab/cyclophosphamide reports (9)', 'pr', 'excl. non-malignant rituximab/cyclophosphamide'),
           ('CASEID-level deduplication only (6)', 'pr', 'CASEID-only deduplication')]
hdr = [['Analysis', 'Variable', 'JADER', M, M, 'FAERS', M, M],
       ['', '', 'Anticancer drug-associated, n/N (%)', 'Comparator, n/N (%)', 'p', 'Anticancer drug-associated, n/N (%)', 'Comparator, n/N (%)', 'p']]
rows = []
for lab, kind, an in an_list:
    for var, vlab in [('female', 'Female'), ('death', 'Reported death'), ('myocarditis', 'Co-reported myocarditis')]:
        if kind == 'strict_excl' and var == 'myocarditis': continue
        r = [lab if var == 'female' else '', vlab]
        for db, x in [('JADER', J), ('FAERS', F)]:
            if kind == 'strict': r += strict_main(x, var)
            elif kind == 'strict_excl': r += strict_excl(x, var)
            else:
                if db == 'JADER' and an == 'CASEID-only deduplication': r += ['—', '—', '']
                else: r += prow(db, an, var)
        rows.append(r)
fb = pd.read_csv(RS + 'r1_female_background.csv')
table(d, 'Table S8B. Sensitivity analyses of clinical profiles and proportion of women among all reports and TTS reports', hdr, rows,
      'Numbers in parentheses refer to the sensitivity analyses listed in the Methods. In (6), (9), and (10), the comparison group before exclusion of reports with cancer or anticancer drugs was used. In (9), 24 FAERS and 1 JADER anticancer drug-associated reports involving only rituximab or cyclophosphamide with a non-malignant or unknown indication were excluded. Indications of anticancer drug-associated reports: malignant, 89.5% (FAERS) and 93.4% (JADER); comparator reports before exclusion: malignant, 6.6% and 11.7%.',
      size=8)
hdr = [['Exposure', 'FAERS, all reports, % women', 'FAERS, TTS reports, % women', 'p', 'JADER, all reports, % women', 'JADER, TTS reports, % women', 'p']]
rows = []
for _, x in fb.iterrows():
    lab = LAB.get(x.exposure, x.exposure).strip()
    lab = {'All anticancer (study drugs)': 'All study anticancer drugs'}.get(lab, lab)
    rows.append([lab, f'{x.faers_all_reports_female_pct:.1f}', f'{x.faers_tts_female_pct:.1f}', pv(x.faers_p),
                 f'{x.jader_all_reports_female_pct:.1f}', f'{x.jader_tts_female_pct:.1f}', pv(x.jader_p)])
table(d, 'Table S8B (continued). Proportion of women among all adverse event reports and among TTS reports, by class', hdr, rows,
      'Percentages were calculated among reports with known sex. TTS, Takotsubo syndrome.', size=8)

# --- S8C Japan vs non-Japan within FAERS
ji = pd.read_csv(RS + 'r1_japan_interaction.csv')
hdr = [['', 'Japanese reports', M, 'Non-Japanese reports', M, '', ''],
       ['Class / drug', 'Cases', 'ROR (95% CI)', 'Cases', 'ROR (95% CI)', 'Ratio of RORs', 'p for interaction']]
rows = [[LAB[x.exposure], str(int(x.japan_cases)), ci(x.japan_ROR, x.japan_low, x.japan_high, cases=x.japan_cases),
         str(int(x.nonjapan_cases)), ci(x.nonjapan_ROR, x.nonjapan_low, x.nonjapan_high, cases=x.nonjapan_cases),
         f'{x.ratio_of_RORs:.2f}', pv(x.p_interaction)] for _, x in ji.iterrows()]
table(d, 'Table S8C. Reporting odds ratios in Japanese and non-Japanese reports within FAERS', hdr, rows,
      'Japanese reports: Japan recorded as the reporter or occurrence country (640,608 reports; 602 TTS reports, of which 200 were anticancer drug-associated). Reports with both fields missing were classified as non-Japanese. RORs were calculated within each subset, and heterogeneity was assessed with a z-test for the ratio of RORs over the whole study period. * Disproportionality signal. FAERS, US Food and Drug Administration Adverse Event Reporting System; ROR, reporting odds ratio.',
      size=8)

# --- S8D onset missingness
om = pd.read_csv(RS + 'r1_onset_missing.csv')
vlab = {'female': 'Female, %', 'age': 'Age, median (years)', 'death': 'Reported death, %', 'myocarditis': 'Co-reported myocarditis, %',
        'year': 'Report year, median', 'jp': 'Japanese reports, %'}
hdr = [['', 'FAERS', M, M, 'JADER', M, M],
       ['Variable', f'With onset (n = 303)', f'Without onset (n = 639)', 'p', 'With onset (n = 95)', 'Without onset (n = 88)', 'p']]
rows = []
for v, lab in vlab.items():
    r = [lab]
    for db in ['FAERS', 'JADER']:
        x = om[(om.db == db) & (om.variable == v)]
        if len(x) == 0: r += ['—', '—', '']; continue
        x = x.iloc[0]; r += [str(x.with_onset).replace('%', ''), str(x.without_onset).replace('%', ''), pv(float(x.p))]
    rows.append(r)
rows.append(['Reports with onset data by class, n/N'] + [''] * 6)
for k in CLS:
    r = ['   ' + LAB[k]]
    for db in ['FAERS', 'JADER']:
        x = om[(om.db == db) & (om.variable == f'onset available: {k}')].iloc[0]
        w, wo = int(x.with_onset), int(x.without_onset)
        r += [f'{w}/{w + wo}', '', '']
    rows.append(r)
table(d, 'Table S8D. Characteristics of anticancer drug-associated reports with and without calculable time to onset', hdr, rows,
      'Time to onset was calculable when both the start date of a suspect anticancer drug and the event date were complete (year, month, and day) and the interval was not negative. JADER records age in 10-year bands (median band midpoint shown).',
      size=8)

d.save(OUT + 'Additional_file_1.docx')
print('done')
