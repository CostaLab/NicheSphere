"""Input normalization for scverse-compatible function signatures.

These helpers let Nichesphere functions accept a plain :class:`pandas.DataFrame`,
an :class:`anndata.AnnData`, or a :class:`mudata.MuData` interchangeably, without
taking a hard dependency on ``mudata`` (it is detected by duck typing).
"""
from __future__ import annotations

import pandas as pd


def is_scverse(data) -> bool:
    """True if *data* is an AnnData/MuData-like object rather than a pandas one."""
    return not isinstance(data, (pd.DataFrame, pd.Series))


def resolve_adata(data, modality=None):
    """Return the AnnData to read from: a modality of a MuData, or *data* itself.

    MuData is duck-typed via its ``.mod`` mapping so importing ``mudata`` is not
    required.
    """
    if hasattr(data, "mod"):  # MuData
        if modality is None:
            raise ValueError(
                "`modality` is required for a MuData object "
                f"(available: {list(data.mod)})."
            )
        return data.mod[modality]
    return data


def get_ct_props(data, obsm_key="ct_props", modality=None) -> pd.DataFrame:
    """Return a ``spots x cell_types`` DataFrame of cell-type probabilities.

    A DataFrame is returned as-is. For AnnData/MuData the probabilities are read
    from ``.obsm[obsm_key]``, which must be a DataFrame so cell-type names are
    preserved.
    """
    if isinstance(data, pd.DataFrame):
        return data

    adata = resolve_adata(data, modality)
    if obsm_key not in adata.obsm:
        raise KeyError(
            f"'{obsm_key}' not found in .obsm (available: {list(adata.obsm)})."
        )
    props = adata.obsm[obsm_key]
    if not isinstance(props, pd.DataFrame):
        raise TypeError(
            f".obsm['{obsm_key}'] must be a DataFrame with cell-type columns, "
            f"got {type(props).__name__}."
        )
    return props


def get_obs_series(data, key, modality=None) -> pd.Series:
    """Return ``.obs[key]`` from an AnnData/MuData as a Series indexed by spot id."""
    adata = resolve_adata(data, modality)
    if key not in adata.obs:
        raise KeyError(
            f"'{key}' not found in .obs (available: {list(adata.obs.columns)})."
        )
    return adata.obs[key]
