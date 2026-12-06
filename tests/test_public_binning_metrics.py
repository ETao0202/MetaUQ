from math import comb

import pandas as pd
import pytest

from benchmark.public_controls.tables_only import amber_rand_index


def test_amber_rand_index_with_sparse_large_base_pair_counts():
    confusion = pd.DataFrame({
        'BINID': ['bin', 'bin'],
        'genome_id': ['source-a', 'source-b'],
        'genome_length': pd.Series([90_000, 50_000], dtype='uint32'),
    })
    rand, adjusted = amber_rand_index(confusion, 'BINID', 'genome_id', 'genome_length')
    assert rand == pytest.approx((comb(90_000, 2) + comb(50_000, 2)) / comb(140_000, 2))
    assert adjusted == pytest.approx(0.0)
