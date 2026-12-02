import io
import zipfile

import numpy as np
import pytest
from numpy.testing import assert_allclose

from validation.metrics import detection_metrics, neighbor_recall, paired_comparison
from validation.prepare_data import download_member


def test_detection_metrics_known_ranking_and_calls():
    result = detection_metrics([0, 0, 1, 1], [.1, .4, .35, .8], [0, 0, 0, 1])
    assert result['auroc'] == .75
    assert_allclose(result['average_precision'], 5 / 6)
    assert result['classification']['precision'] == 1
    assert result['classification']['recall'] == .5
    assert result['classification']['tp'] == 1
    assert result['classification']['fn'] == 1


def test_constant_scores_equal_random_baseline_and_failed_threshold_is_explicit():
    result = detection_metrics([0, 0, 0, 1], [.5] * 4, None)
    assert result['auroc'] == .5
    assert result['average_precision'] == .25
    assert result['classification'] is None


def test_paired_identical_scores_have_zero_difference_and_intervals():
    labels = np.array([False, False, True, True])
    output = dict(scores=np.array([.1, .2, .3, .4]), predictions=np.array([0, 0, 1, 1]))
    result = paired_comparison(labels, output, output, .25, bootstrap_replicates=10)
    assert result['delta_auroc'] == 0
    assert result['delta_average_precision'] == 0
    assert result['automatic_call_agreement'] == 1
    assert result['paired_cell_bootstrap_95_percent']['delta_auroc'] == [0, 0]


def test_recall_measures_set_overlap_and_rejects_duplicates():
    assert neighbor_recall([[1, 2], [0, 2]], [[2, 3], [0, 2]]) == .75
    with pytest.raises(ValueError):
        neighbor_recall([[1, 1]], [[1, 2]])


def test_partial_download_checks_crc_and_range(monkeypatch):
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, 'w', compression=zipfile.ZIP_DEFLATED) as archive:
        archive.writestr('data/test.rds', b'verified example data')
    raw = buffer.getvalue()
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        info = archive.getinfo('data/test.rds')
        part = raw[:archive.start_dir]
    entry = dict(member=info.filename, range=[0, len(part) - 1],
                 compressed_size=info.compress_size, size=info.file_size, crc32=info.CRC)

    class Response:
        status = 206
        headers = {'Content-Range': 'bytes 0-{}/{}'.format(len(part) - 1, len(raw))}

        def __enter__(self):
            return self

        def __exit__(self, *args):
            pass

        def read(self, n):
            return part[:n]

    monkeypatch.setattr('urllib.request.urlopen', lambda *args, **kwargs: Response())
    registry = dict(archive_url='https://example.invalid/public.zip')
    assert download_member(registry, entry) == b'verified example data'
    entry['crc32'] ^= 1
    with pytest.raises(ValueError, match='CRC'):
        download_member(registry, entry)
    Response.status = 200
    with pytest.raises(RuntimeError, match='byte range'):
        download_member(registry, entry)
