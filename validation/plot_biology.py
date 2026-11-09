"""Plot the prespecified seed-0 ROC/PR curves and automatic operating points."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from sklearn.metrics import precision_recall_curve, roc_curve


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results-dir', type=Path, default=Path('validation_results/bio'))
    parser.add_argument('--output', type=Path, default=Path('validation_results/biology.png'))
    args = parser.parse_args()
    datasets = ['J293t-dm', 'pbmc-1A-dm', 'pbmc-ch']
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.2), layout='constrained')
    for column, name in enumerate(datasets):
        for config, color, style, label in [('optimized', '#008c95', '-', 'Optimized'),
                                            ('original', '#222222', '--', 'Original')]:
            with np.load(args.results_dir / (name + '_' + config + '_seed0.npz')) as values:
                truth, scores, calls = values['labels'], values['scores'], values['predictions']
            fpr, tpr, _ = roc_curve(truth, scores)
            precision, recall, _ = precision_recall_curve(truth, scores)
            axes[0, column].plot(fpr, tpr, color=color, linestyle=style, label=label, linewidth=1.5)
            axes[1, column].plot(recall, precision, color=color, linestyle=style, label=label, linewidth=1.5)
            if config == 'optimized' and calls.shape == truth.shape:
                tp, fp = np.sum(calls & truth), np.sum(calls & ~truth)
                sensitivity = tp / truth.sum()
                ppv = tp / calls.sum() if calls.sum() else 0
                axes[0, column].plot(fp / np.sum(~truth), sensitivity, '^', color='#ce6235',
                                      markersize=7, label='Automatic threshold')
                axes[1, column].plot(sensitivity, ppv, '^', color='#ce6235', markersize=7)
        axes[0, column].plot([0, 1], [0, 1], ':', color='#999999', linewidth=1)
        axes[1, column].axhline(truth.mean(), linestyle=':', color='#999999', linewidth=1)
        axes[0, column].set_title('{} | n={:,}, doublets={:,}'.format(name, len(truth), truth.sum()), fontsize=10)
        for row in (0, 1):
            axes[row, column].set(xlim=(-.02, 1.02), ylim=(-.02, 1.02))
            axes[row, column].spines[['top', 'right']].set_visible(False)
            axes[row, column].grid(alpha=.16)
        axes[0, column].set(xlabel='False positive rate', ylabel='True positive rate')
        axes[1, column].set(xlabel='Recall', ylabel='Precision')
    axes[0, 0].legend(loc='lower right', fontsize=8)
    fig.suptitle('Experimental-label validation | seed 0 fixed in advance\n'
                 'Original and optimized curves overlap; thresholds can still have low recall', fontsize=12)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    main()
