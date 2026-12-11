#!/usr/bin/env python3
"""Draw the five mtDNA panels from input/mtDNA_plot_data.357.tsv.gz."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter, LogLocator, NullLocator

ALLELE = ['CHROM', 'POS', 'REF', 'ALT']
SBS = ['T>C', 'C>T', 'C>A', 'C>G', 'T>G', 'T>A']
SBS_LABELS = ['A:T>G:C', 'C:G>T:A', 'G:C>T:A', 'G:C>C:G', 'T:A>G:C', 'T:A>A:T']
SBS_COLORS = ['#2f8e44', '#66bc4f', '#f48c06', '#ffba08', '#014f86', '#2a6f97']
FUNCTIONS = {'D-loop': '#ADB5BD', 'Synonymous': '#2D898B', 'Missense': '#ffb703',
             'LoF': '#E5383B', 'rRNA': '#E4C1F9', 'tRNA': '#b9dce8', 'Intergenic': '#e8e8e8',
             'Incomplete terminal codon': '#827397'}
REGIONS = {'D-loop': '#ffdc57', 'Protein coding': '#9dbfdc',
           'rRNA': '#c9a2cf', 'tRNA': '#fcac55'}
NAMES = {
    'Esophagus': 'Esophagus', 'Trachea': 'Trachea', 'Thoracic_Aorta': 'Thoracic',
    'Aortic_Arch': 'Aortic arch', 'Heart_Right_Atrium': 'Heart - atrial (right)',
    'Lung_Apex': 'Lung apex', 'Lung_Base': 'Lung base', 'Diaphragm': 'Diaphragm',
    'Liver': 'Liver', 'Gallbladder': 'GallBladder', 'Adrenal_Gland': 'Adrenal gland',
    'Muscle': 'Muscle', 'Stomach': 'Stomach', 'Pancreas_Head': 'Pancreas head',
    'Pancreas_Body': 'Pancreas body', 'Pancreas_Tail': 'Pancreas tail',
    'Small_Intestine': 'Small intestine', 'Colon': 'Colon',
    'Heart_Left_Atrium': 'Heart - atrial (left)',
    'Heart_Right_Ventricle': 'Heart - ventricle (right)',
    'Heart_Left_Ventricle': 'Heart - ventricle (left)',
    'Heart_Mitral_Valve': 'Heart - mitral valve',
    'Heart_Tricuspid_Valve': 'Heart - tricuspid valve',
    'Spleen': 'Spleen', 'Skin': 'Non-sun exposed skin', 'Ovary': 'Ovary',
    'Uterus': 'Uterus', 'Adipose': 'Adipose',
    'Common_Iliac_Artery': 'Common iliac artery', 'Whole_Blood': 'Whole blood',
}
# A single long-format table. Each record_type uses the corresponding columns.
COLUMNS = {
    'coverage': ['Tissue', 'POS', 'mean_coverage', 'samples'],
    'copy_number': ['sample', 'Tissue', 'mtDNA_CN'],
    'snv': ['sample', 'Tissue'] + ALLELE + ['Mutect2_AF', 'SBS6', 'functional_category'],
    'gene': ['POS', 'end', 'region'],
    'blacklist': ['POS'],
    'tissue_color': ['Tissue', 'color'],
    'vaf_density': ['VAF_percent', 'density_per_log10_VAF'],
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load_data(path):
    table = pd.read_csv(path, sep='\t', dtype={'sample': str},
                        float_precision='round_trip', low_memory=False)
    require(set(table.record_type) == set(COLUMNS), 'Unexpected record types in the plotting table.')
    data = {}
    for kind, columns in COLUMNS.items():
        data[kind] = table.loc[table.record_type.eq(kind), columns].copy()
        require(not data[kind].isna().any().any(), f'Missing plotting values in {kind}.')
    calls = data['snv']
    unique = calls[ALLELE + ['SBS6', 'functional_category']].drop_duplicates()
    require(len(calls) == 907 and not calls.duplicated(['sample'] + ALLELE).any(),
            'Expected 907 sample-SNV pairs.')
    require(calls.Mutect2_AF.between(.005, .95, inclusive='neither').all(),
            'Mutect2 VAF must be strictly between 0.5% and 95%.')
    require(len(unique) == 357 and not unique.duplicated(ALLELE).any(),
            'Expected 357 consistently annotated SNVs.')
    require(unique.SBS6.isin(SBS).all() and unique.functional_category.isin(FUNCTIONS).all(),
            'Unknown substitution or functional category.')
    cn = data['copy_number']
    require(len(cn) == cn['sample'].nunique() == 353 and set(cn.Tissue) == set(NAMES),
            'Expected 353 samples across 30 tissues.')
    coverage = data['coverage']
    tissue_n = cn.groupby('Tissue').size()
    require(len(coverage) == len(NAMES) * 16569 and not coverage.duplicated(['Tissue', 'POS']).any()
            and set(coverage.POS) == set(range(1, 16570))
            and coverage.samples.eq(coverage.Tissue.map(tissue_n)).all(),
            'Coverage grid or per-tissue sample counts disagree with the 353-sample copy-number panel.')
    colors = data['tissue_color']
    require(colors.Tissue.is_unique and set(cn.Tissue) <= set(colors.Tissue),
            'Missing or duplicated tissue colors.')
    return data


def configure_font(folder):
    if folder:
        for path in sorted(folder.glob('*.ttf')):
            font_manager.fontManager.addfont(str(path))
    # Arial is the study typeface, but this machine has no Arial: fall back to
    # Liberation Sans, which is metric-compatible with it and is what the earlier
    # rendering of this figure already embedded. Without this fallback the script
    # aborts on a machine without Arial instead of producing the figure.
    try:
        font_manager.findfont(font_manager.FontProperties(family='Arial'),
                              fallback_to_default=False)
        family = 'Arial'
    except ValueError:
        family = 'Liberation Sans'
        font_manager.findfont(font_manager.FontProperties(family=family),
                              fallback_to_default=True)
    plt.rcParams.update({'font.family': family, 'font.size': 8, 'axes.labelsize': 8.5,
        'xtick.labelsize': 7.2, 'ytick.labelsize': 7.2, 'axes.linewidth': .6,
        'xtick.major.width': .6, 'ytick.major.width': .6,
        'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'path',
        'savefig.facecolor': 'white', 'savefig.bbox': None})


def axes(fig, x, y, width, height):
    return fig.add_axes([x / 180, y / 200, width / 180, height / 200])


def clean(ax):
    ax.spines[['top', 'right']].set_visible(False)
    ax.tick_params(width=.8, length=4)
    ax.set_axisbelow(True)


def plot_coverage(fig, data, colors):
    ax = axes(fig, 19, 160, 111, 34)
    for tissue, group in data['coverage'].groupby('Tissue', sort=True):
        group = group.sort_values('POS')
        blood = tissue == 'Whole_Blood'
        ax.plot(group.POS, group.mean_coverage.where(group.mean_coverage.gt(0)),
                color=colors[tissue], lw=.65 if blood else .45, alpha=1,
                zorder=4 if blood else 2, label=NAMES[tissue])
    ax.set(yscale='log', ylabel='mtDNA coverage')
    ax.yaxis.labelpad = 3
    ax.tick_params(axis='x', labelbottom=False, bottom=False)
    ax.yaxis.set_major_locator(LogLocator(base=10, subs=[1], numticks=8))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f'{value:,.0f}'))
    ax.yaxis.set_minor_locator(NullLocator())
    clean(ax)
    ax.spines['bottom'].set_visible(False)
    track = axes(fig, 19, 155.5, 111, 2)
    for lo, hi in [(1, 576), (16024, 16569)]:
        track.axvspan(lo - .5, hi + .5, color=REGIONS['D-loop'], lw=0)
    for gene in data['gene'].itertuples():
        track.axvspan(gene.POS - .5, gene.end + .5, color=REGIONS[gene.region], lw=0)
    track.axis('off')
    black = axes(fig, 19, 151, 111, 2)
    positions = np.sort(data['blacklist'].POS.to_numpy(dtype=int))
    groups = np.split(positions, np.flatnonzero(np.diff(positions) != 1) + 1)
    intervals = [(int(group[0]), int(group[-1])) for group in groups if len(group)]
    black.broken_barh([(lo - .5, hi - lo + 1) for lo, hi in intervals], (0, 1),
                     facecolors='#555555', edgecolors='none', rasterized=False)
    black.vlines([(lo + hi) / 2 for lo, hi in intervals if hi - lo + 1 <= 5], 0, 1,
                 colors='#555555', linewidth=.4, rasterized=False)
    black.set(ylim=(0, 1), yticks=[], xlabel='chrM coordinate')
    black.xaxis.labelpad = 2
    black.set_xticks([1, 4000, 8000, 12000, 16000], ['1', '4,000', '8,000', '12,000', '16,000'])
    black.spines[['left', 'right', 'top']].set_visible(False)
    for panel in [ax, track, black]:
        panel.set_xlim(.5, 16569.5)
    regions = [Patch(color=color, label=name) for name, color in REGIONS.items()]
    regions.append(Patch(color='#555555', label='Blacklisted regions'))
    fig.legend(handles=regions, loc='center', bbox_to_anchor=(74.5 / 180, 136 / 200),
               ncol=5, frameon=False, fontsize=6.5, handlelength=.85,
               columnspacing=.75, handletextpad=.4, borderaxespad=0)
    fig.legend(*ax.get_legend_handles_labels(), loc='upper left',
               bbox_to_anchor=(139 / 180, 194 / 200), ncol=1, frameon=False,
               fontsize=6.5, labelspacing=.65, handlelength=1.1, handletextpad=.45, borderaxespad=0)


def plot_copy_number(fig, data, colors):
    ax = axes(fig, 19, 91, 111, 38)
    cn = data['copy_number']
    order = cn.groupby('Tissue').mtDNA_CN.median().sort_values(ascending=False).index
    rng = np.random.default_rng(20261021)
    for i, tissue in enumerate(order):
        values = cn.loc[cn.Tissue.eq(tissue)].sort_values('sample').mtDNA_CN.to_numpy()
        if len(values) >= 2:
            ax.boxplot([values], positions=[i], widths=.5, showfliers=False,
                patch_artist=True, manage_ticks=False,
                boxprops={'facecolor': 'none', 'edgecolor': 'black', 'linewidth': .65},
                medianprops={'color': 'black', 'linewidth': .8},
                whiskerprops={'color': 'black', 'linewidth': .65},
                capprops={'color': 'black', 'linewidth': .65})
        ax.scatter(i + rng.uniform(-.16, .16, len(values)), values, s=7,
                   facecolors=colors[tissue], edgecolors='black', linewidths=.25, alpha=1, zorder=3)
    ax.set_xticks(range(30), [NAMES[t] for t in order], fontsize=6.5, rotation=90)
    ax.set(xlim=(-.7, 29.7), yscale='log', ylabel='mtDNA-CN')
    ax.set_yticks([100, 1000, 10000], ['100', '1,000', '10,000'])
    clean(ax)
    ax.yaxis.tick_left()
    ax.yaxis.set_label_position('left')
    ax.tick_params(axis='y', labelrotation=0, labelsize=6.5, pad=2)
    ax.yaxis.labelpad = 3
    ax.tick_params(axis='x', pad=2, length=2.5)
    ax.grid(False, which='both', axis='both')


def plot_vaf(fig, data):
    ax = axes(fig, 14, 14, 45, 38)
    curve = data['vaf_density']
    ax.fill_between(curve.VAF_percent, curve.density_per_log10_VAF, color='#b2cadc', alpha=1)
    ax.plot(curve.VAF_percent, curve.density_per_log10_VAF, color='#315d7e', lw=1)
    peak = curve.density_per_log10_VAF.max()
    ax.set(xscale='log', xlim=(.40, 100), ylim=(-.055 * peak, 1.06 * peak),
           xlabel='Heteroplasmy (%)', ylabel='Density')
    ax.set_xticks([.5, 1, 2, 5, 10, 50], ['0.5', '1', '2', '5', '10', '50'])
    ax.xaxis.set_minor_locator(NullLocator())
    clean(ax)


def plot_pies(fig, data):
    unique = data['snv'].drop_duplicates(ALLELE)
    spectra = unique.SBS6.value_counts().reindex(SBS, fill_value=0)
    functions = unique.functional_category.value_counts().reindex(FUNCTIONS, fill_value=0)
    if functions['Incomplete terminal codon'] == 0:
        functions = functions.drop('Incomplete terminal codon')
    for centre, counts, colors, labels in [
        (86, spectra, SBS_COLORS, SBS_LABELS),
        (147, functions, [FUNCTIONS[name] for name in functions.index], functions.index),
    ]:
        ax = axes(fig, centre - 21.5, 20, 43, 43)
        ax.pie(counts, colors=colors, startangle=90, counterclock=False,
               wedgeprops={'edgecolor': 'white', 'linewidth': .5},
               autopct=lambda value: f'{value:.1f}%' if value >= 5 else '',
               pctdistance=.70, textprops={'fontsize': 7.6})
        ax.set(xlim=(-1.04, 1.04), ylim=(-1.04, 1.04), aspect='equal')
        fig.legend(handles=[Patch(facecolor=c, label=t) for c, t in zip(colors, labels)],
                   loc='upper center', bbox_to_anchor=(centre / 180, 18.5 / 200),
                   ncol=2, frameon=False, fontsize=7, handlelength=.85, handletextpad=.4,
                   labelspacing=.30, columnspacing=.9, borderaxespad=0, borderpad=0)


def main():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=root / 'input/mtDNA_plot_data.357.tsv.gz')
    parser.add_argument('--font-dir', type=Path, help='Directory containing Arial TTF files')
    parser.add_argument('--out', type=Path, default=root,
                        help='Output directory; defaults to the figure root so the '
                             'panel lands next to the other deliverables')
    parser.add_argument('--dpi', type=int, default=400)
    args = parser.parse_args()
    data = load_data(args.data)
    configure_font(args.font_dir)
    colors = data['tissue_color'].set_index('Tissue').color.to_dict()
    fig = plt.figure(figsize=(180 / 25.4, 200 / 25.4))
    plot_coverage(fig, data, colors)
    plot_copy_number(fig, data, colors)
    plot_vaf(fig, data)
    plot_pies(fig, data)
    for letter, x, y in [('a', 3, 198), ('b', 3, 131), ('c', 3, 59), ('d', 63, 59), ('e', 118, 59)]:
        fig.text(x / 180, y / 200, letter, fontsize=11, fontweight='bold', va='top')
    args.out.mkdir(parents=True, exist_ok=True)
    stem = 'Extended_Figure_3'
    for extension in ['pdf', 'png', 'svg']:
        fig.savefig(args.out / f'{stem}.{extension}', dpi=args.dpi)
    plt.close(fig)
    print(f'Figure saved to {args.out.resolve()} (PDF, PNG and SVG).')


if __name__ == '__main__':
    main()
