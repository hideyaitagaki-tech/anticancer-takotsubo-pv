"""Fig. 1 (flowchart) and Fig. 2 (forest plot) for the R1 revision."""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
plt.rcParams['font.family'] = 'Liberation Serif'
OUT = sys.argv[1] if len(sys.argv) > 1 else '/home/claude/rt/r1/out/'
RS = '/home/claude/rt/results/'

# ---------------------------------------------------------------- Fig 1
fig, ax = plt.subplots(figsize=(11.5, 10.6)); ax.set_xlim(0, 112); ax.set_ylim(0, 106); ax.axis('off')
def box(x, y, w, h, txt, fc='white', bold=False, fs=12):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=0.8', fc=fc, ec='#333333', lw=1.6))
    ax.text(x + w / 2, y + h / 2, txt, ha='center', va='center', fontsize=fs, fontweight='bold' if bold else 'normal', linespacing=1.25)
def arrow(x1, y1, x2, y2):
    ax.annotate('', xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle='-|>', color='#333333', lw=1.5, mutation_scale=14))
def line(x1, y1, x2, y2): ax.plot([x1, x2], [y1, y2], color='#333333', lw=1.5)

# JADER column (x 2-30)
box(3, 95, 27, 9, 'JADER\n(release of August 2026)', fc='#EAF2FB', bold=True, fs=13)
arrow(16.5, 95, 16.5, 88)
box(3, 79, 27, 9, 'Reports\nn = 1,049,684')
arrow(16.5, 79, 16.5, 52)
box(3, 43, 27, 9, 'Takotsubo syndrome\n(PT: stress cardiomyopathy)\nn = 670')
arrow(11, 43, 9, 30); arrow(22, 43, 24, 30)
box(2, 18, 14, 12, 'Anticancer\ndrug-associated\nTTS\nn = 183')
box(17.5, 18, 14, 12, 'Other TTS\nreports\nn = 487')
arrow(24.5, 18, 24.5, 10)
box(17.5, 1, 14, 9, 'Comparator\nTTS reports\nn = 419')
box(1, 1, 15.5, 11, 'Excluded: cancer\nor anticancer drug\nin any role\nn = 68', fc='#F4F4F2', fs=10)
line(24.5, 14.5, 9, 14.5); arrow(9, 14.5, 9, 12)

# FAERS column (x 36-66)
box(37, 95, 29, 9, 'FAERS\n(2004 Q1 – 2026 Q2)', fc='#FCEEE6', bold=True, fs=13)
arrow(51.5, 95, 51.5, 88)
box(37, 78, 29, 10, 'Reports after case-level\ndeduplication\nn = 20,690,897')
line(66, 83, 84, 83); arrow(84, 83, 84, 72.5)
ax.annotate('', xy=(89, 77.7), xytext=(84, 77.7), arrowprops=dict(arrowstyle='-|>', color='#333333', lw=1.5, mutation_scale=14))
box(89, 74, 22, 7.5, 'Deleted cases\nn = 104,182', fc='#F4F4F2', fs=11)
box(71, 63.5, 26, 9, 'Background reports\n(for RORs)\nn = 20,586,715')
arrow(51.5, 78, 51.5, 70)
box(37, 61, 29, 9, 'Takotsubo syndrome\n(PT: stress cardiomyopathy)\nn = 5,721')
arrow(51.5, 61, 51.5, 52)
line(51.5, 56.5, 69, 56.5); arrow(69, 56.5, 71, 56.5)
box(71, 51, 26, 10.5, 'Duplicate reports of the\nsame patient, n = 296\nDeleted cases, n = 35', fc='#F4F4F2', fs=11)
box(37, 43, 29, 9, 'Takotsubo syndrome analyzed\nn = 5,390')
arrow(46, 43, 43.5, 30); arrow(57, 43, 59.5, 30)
box(36, 18, 15, 12, 'Anticancer\ndrug-associated\nTTS\nn = 942')
box(52.5, 18, 15, 12, 'Other TTS\nreports\nn = 4,448')
arrow(60, 18, 60, 10)
box(52.5, 1, 15, 9, 'Comparator\nTTS reports\nn = 4,091')
line(60, 14, 69, 14); arrow(69, 14, 71, 14)
box(71, 9.5, 18, 9, 'Excluded: cancer or\nanticancer drug\nin any role, n = 357', fc='#F4F4F2', fs=10)
plt.savefig(OUT + 'Fig1.png', dpi=150, bbox_inches='tight')
plt.savefig(OUT + 'Fig1.tif', dpi=600, bbox_inches='tight', pil_kwargs={'compression': 'tiff_lzw'})
plt.close()

# ---------------------------------------------------------------- Fig 2
rc = pd.read_csv(RS + 'table_ror_classes.csv')
order = [('Anti-HER2', 'Anti-HER2 agents'), ('Taxane', 'Taxanes'), ('EGFR-TKI', 'EGFR-TKIs'), ('Osimertinib', 'EGFR-TKIs: osimertinib'),
         ('Platinum', 'Platinum agents'), ('Fluoropyrimidine', 'Fluoropyrimidines'), ('5-FU (intravenous)', 'Fluoropyrimidines: 5-FU (i.v.)'),
         ('ICI', 'ICIs'), ('Anti-VEGF', 'Anti-VEGF/VEGFR agents'), ('Anti-EGFR mAb', 'Anti-EGFR antibodies'), ('Anthracycline', 'Anthracyclines')]
series = [('JADER', 'main', '#2C6FD1', 'o'), ('FAERS', 'main', '#EE6A35', 's'), ('FAERS', 'excluding Japan', '#1BA37A', '^')]
fig, ax = plt.subplots(figsize=(10, 8.6))
for i, (k, lab) in enumerate(order):
    y0 = len(order) - i
    for j, (db, an, col, mk) in enumerate(series):
        x = rc[(rc.db == db) & (rc.analysis == an) & (rc.exposure == k)].iloc[0]
        y = y0 + 0.25 - j * 0.25
        sig = x.cases >= 3 and x.CI_low > 1
        ax.plot([x.CI_low, x.CI_high], [y, y], color=col, lw=2)
        ax.plot(x.ROR, y, marker=mk, ms=10, color=col, mfc=col if sig else 'white', mew=2)
        ax.text(1.03, y, f'{x.ROR:.2f} ({x.CI_low:.2f}–{x.CI_high:.2f})  n={int(x.cases)}', transform=ax.get_yaxis_transform(), va='center', fontsize=10, color='#333333')
ax.text(1.03, len(order) + 0.75, 'ROR (95% CI)  cases', transform=ax.get_yaxis_transform(), fontsize=10, fontweight='bold')
ax.axvline(1, color='#555555', lw=1.2)
ax.set_xscale('log'); ax.set_xlim(0.35, 30)
ticks = [0.5, 1, 2, 5, 10, 20]; ax.set_xticks(ticks); ax.set_xticklabels([str(t) for t in ticks], fontsize=12)
ax.minorticks_off()
for t in ticks: ax.axvline(t, color='#e5e5e5', lw=0.8, zorder=0)
ax.set_yticks([len(order) - i for i in range(len(order))]); ax.set_yticklabels([l for _, l in order], fontsize=12)
ax.set_ylim(0.5, len(order) + 0.6)
ax.set_xlabel('Reporting odds ratio (95% CI), log scale', fontsize=12)
for s in ['top', 'right']: ax.spines[s].set_visible(False)
h = [Line2D([], [], color=c, marker=m, ms=10, lw=2, label=l) for (_, _, c, m), l in zip(series, ['JADER', 'FAERS', 'FAERS excluding Japan'])]
h.append(Line2D([], [], color='#555555', marker='o', mfc='white', ms=9, lw=0, mew=2, label='No signal (lower 95% CI ≤ 1)'))
ax.legend(handles=[h[0], h[1], h[2], h[3]], loc='upper center', bbox_to_anchor=(0.45, -0.09), ncol=2, frameon=False, fontsize=11)
plt.subplots_adjust(left=0.25, right=0.66, bottom=0.17, top=0.95)
plt.savefig(OUT + 'Fig2.png', dpi=150)
plt.savefig(OUT + 'Fig2.tif', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
print('figs done')
