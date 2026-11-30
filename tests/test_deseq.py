import numpy as np
import pandas as pd
import anndata as ad
from screenpro.phenoscore.deseq import runDESeq, extractDESeqResults


def _results(adata):
    dds = runDESeq(adata, ['replicate', 'condition'], n_cpus=1, quiet=True)
    _, res = extractDESeqResults(dds, 'condition', 'A', 'B', n_cpus=1, quiet=True)
    return res


def test_runDESeq_integer_factor_is_categorical():
    rng = np.random.default_rng(0)
    counts = rng.poisson(rng.gamma(2.0, 100.0, 30) * np.array([[0.8], [1.0], [1.35]] * 2))
    obs = pd.DataFrame(
        {'condition': ['A'] * 3 + ['B'] * 3, 'replicate': [1, 2, 3] * 2},
        index=['sample_' + str(i) for i in range(6)]
    )
    var = pd.DataFrame(
        {'target': ['targetID_' + str(i) for i in range(30)]},
        index=['guide_' + str(i) for i in range(30)]
    )
    as_int = ad.AnnData(X=counts.astype(float), obs=obs, var=var)
    as_str = as_int.copy()
    as_str.obs['replicate'] = as_str.obs['replicate'].astype(str)

    pd.testing.assert_frame_equal(_results(as_int), _results(as_str))
    assert as_int.obs['replicate'].dtype.kind == 'i'
