"""Label-based metrics kept separate from model fitting and parameter selection."""
import numpy as np
from scipy.stats import spearmanr
from sklearn.metrics import (average_precision_score, confusion_matrix,
                             precision_score, recall_score, f1_score, roc_auc_score)


def detection_metrics(labels, scores, predictions):
    labels, scores = np.asarray(labels, dtype=bool), np.asarray(scores, dtype=float)
    if labels.shape != scores.shape or not np.isfinite(scores).all() or len(np.unique(labels)) != 2:
        raise ValueError('aligned finite scores and both label classes are required')
    result = dict(auroc=float(roc_auc_score(labels, scores)),
                  average_precision=float(average_precision_score(labels, scores)),
                  prevalence=float(labels.mean()))
    if predictions is None:
        result['classification'] = None
    else:
        predictions = np.asarray(predictions, dtype=bool)
        if predictions.shape != labels.shape:
            raise ValueError('predictions must align with labels')
        tn, fp, fn, tp = confusion_matrix(labels, predictions, labels=[False, True]).ravel()
        result['classification'] = dict(
            precision=float(precision_score(labels, predictions, zero_division=0)),
            recall=float(recall_score(labels, predictions, zero_division=0)),
            f1=float(f1_score(labels, predictions, zero_division=0)),
            tn=int(tn), fp=int(fp), fn=int(fn), tp=int(tp),
            predicted_doublets=int(predictions.sum()))
    return result


def neighbor_recall(approximate, exact):
    approximate, exact = np.asarray(approximate), np.asarray(exact)
    if approximate.shape != exact.shape or approximate.ndim != 2 or exact.shape[1] == 0:
        raise ValueError('neighbor arrays must have matching nonempty rows')
    if any(len(np.unique(row)) != len(row) for row in approximate):
        raise ValueError('duplicate neighbor indices')
    return float(np.mean([len(np.intersect1d(a, b)) / len(b)
                          for a, b in zip(approximate, exact)]))


def paired_comparison(labels, reference, current, threshold, bootstrap_replicates=200, seed=2718):
    labels = np.asarray(labels, dtype=bool)
    a, b = reference['scores'], current['scores']
    original = detection_metrics(labels, a, None)
    updated = detection_metrics(labels, b, None)
    if np.array_equal(a, b):
        rho = 1.0
    else:
        value = float(spearmanr(a, b).statistic)
        rho = value if np.isfinite(value) else None
    result = dict(max_abs_score_difference=float(np.max(np.abs(a - b))),
                  spearman=rho,
                  delta_auroc=updated['auroc'] - original['auroc'],
                  delta_average_precision=updated['average_precision'] - original['average_precision'],
                  fixed_threshold_agreement=float(np.mean((a > threshold) == (b > threshold))))
    if reference['predictions'].shape == labels.shape and current['predictions'].shape == labels.shape:
        result['automatic_call_agreement'] = float(np.mean(reference['predictions'] == current['predictions']))
    else:
        result['automatic_call_agreement'] = None
    # Preserve pairing and class counts; these are not independent sample/donor CIs.
    rng = np.random.RandomState(seed)
    classes = [np.flatnonzero(labels == value) for value in (False, True)]
    differences = []
    for _ in range(bootstrap_replicates):
        ix = np.concatenate([rng.choice(group, len(group), replace=True) for group in classes])
        differences.append([
            roc_auc_score(labels[ix], b[ix]) - roc_auc_score(labels[ix], a[ix]),
            average_precision_score(labels[ix], b[ix]) - average_precision_score(labels[ix], a[ix])])
    intervals = np.percentile(differences, [2.5, 97.5], axis=0)
    result['paired_cell_bootstrap_95_percent'] = dict(
        delta_auroc=intervals[:, 0].tolist(), delta_average_precision=intervals[:, 1].tolist())
    return result
