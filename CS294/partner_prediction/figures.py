import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from study import STUDIES

COLORS = ['#245981', '#BC552D']


def canvas(n, titles):
    fig, axes = plt.subplots(1, n, figsize=(9, 3.1), layout='constrained')
    for ax, title in zip(axes, titles):
        ax.spines[['right', 'top']].set_visible(False)
        ax.set_title(title, loc='left', fontsize=11, weight='bold', pad=9)
        ax.tick_params(labelsize=9)
        ax.grid(axis='y', color='#E6EBEF')
        ax.set_axisbelow(True)
    return fig, axes


def plot_ranking(panel, direct, path):
    fig, (a, b) = canvas(2, ['A   Fixed predictions, two readouts', 'B   Single-partner ranking'])
    for name, color in zip(STUDIES, COLORS):
        values = panel.loc[name, ['withheld', 'measured']]
        a.plot([0, 1], values, 'o-', color=color, label=name)
        for x, value in enumerate(values):
            dy = -14 if (x == 0) == (name == 'ProCan') else 7
            a.annotate(f'{value:.2f}', (x, value), xytext=(0, dy), textcoords='offset points',
                       ha='center', color=color, fontsize=9)
    a.set(xticks=[0, 1], xticklabels=['No measured protein', '64-protein panel'],
          ylabel='Near-RNA accuracy (%)', xlim=(-.22, 1.22), ylim=(54, 69))
    a.legend(frameon=False, fontsize=9)
    bars = b.bar(['Same run', 'Separate runs', 'Across studies'], direct-50,
                 bottom=50, color=[COLORS[0], '#398284', COLORS[1]], width=.64)
    b.bar_label(bars, labels=[f'{x:.2f}' for x in direct], padding=4, fontsize=9)
    b.set(ylabel='Ranking accuracy (%)', ylim=(50, 63))
    fig.savefig(path)
    plt.close(fig)


def plot_quality(pairs, means, correlation, path):
    fig, (a, b, c) = canvas(3, ['A   QC similarity', 'B   Cell-line profiles', 'C   Partner replacement'])
    a.scatter(pairs.qc, pairs.difference, s=9, alpha=.5, color=COLORS[0], linewidths=0)
    a.text(.05, .92, f'ρ = {correlation:.3f}', transform=a.transAxes)
    a.set(xlabel='QC co-fluctuation', ylabel='Within − across')
    for ax, fields, labels, ylabel in [(b, ['within', 'across'], ['Within', 'Across'], 'Mean cosine'),
                                       (c, STUDIES, STUDIES, 'Extra loss (pp)')]:
        for field, label, color in zip(fields, labels, COLORS):
            ax.plot(means.index, means[field], 'o-', color=color, label=label)
        ax.set(xticks=means.index, xticklabels=['Q1', 'Q2', 'Q3', 'Q4'],
               xlabel='QC quartile', ylabel=ylabel)
        ax.legend(frameon=False, fontsize=9)
    fig.savefig(path)
    plt.close(fig)
