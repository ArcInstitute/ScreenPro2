"""
deseq module: adapt pyDESeq2 for use in ScreenPro2 package
"""

import numpy as np
import pandas as pd
import anndata as ad
import os, contextlib

from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats


def runDESeq(adata, design, n_cpus=8,quiet=False):
    """Fit pydeseq2 on `adata`. `design` is an `adata.obs` column or a list of
    them. Integer columns (such as `replicate`) are treated as categorical;
    float columns stay numeric covariates."""

    inference = DefaultInference(n_cpus=n_cpus)

    print(f'\tcreating `dds` object...')
    
    factors = design if isinstance(design, list) else [design]
    # pydeseq2 0.5+ fits integer columns as continuous; keep them categorical
    metadata = adata.obs.copy()
    for factor in factors:
        if pd.api.types.is_integer_dtype(metadata[factor]):
            metadata[factor] = metadata[factor].astype(str)
    dds = DeseqDataSet(
        counts=adata.to_df().astype(int),
        metadata=metadata,
        design="~" + " + ".join(factors),  # compare samples based on the "condition"
        refit_cooks=True,
        inference=inference,
        quiet=quiet
    )
    dds.var = adata.var.copy()

    dds.deseq2()

    return dds


def extractDESeqResults(dds, design, ref_level, tested_level, n_cpus=8, quiet=False):

    inference = DefaultInference(n_cpus=n_cpus)

    result_name = f'{tested_level}_vs_{ref_level}'

    print(f'\t{tested_level}_vs_{ref_level}')

    stat_res = DeseqStats(
        dds, 
        contrast=[design, tested_level, ref_level], 
        inference=inference,
        quiet=quiet
    )
    
    with open(os.devnull, 'w') as devnull:
        with contextlib.redirect_stdout(devnull):
            stat_res.summary()

    results = pd.concat([dds.var['target'], stat_res.results_df], axis=1)

    return result_name, results
