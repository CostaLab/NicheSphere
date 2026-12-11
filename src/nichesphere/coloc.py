# %%
import warnings

import pandas as pd
import numpy as np
import scipy
import scipy.sparse as sp
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import networkx as nx
import scanpy as sc

from statsmodels.stats.multitest import multipletests
from sklearn.neighbors import NearestNeighbors

from . import _accessors
from . import _utils
from ._utils import cellCatContained  # noqa: F401  (public: nichesphere.coloc.cellCatContained)


# %%

class ColocProbs(pd.DataFrame):
    """Cell-type co-localization results: a pairs x samples DataFrame + lazy queries.

    A ``ColocProbs`` **is** a :class:`pandas.DataFrame`, the canonical
    **cell-type-pair (columns) x sample (rows)** table produced by
    :func:`getColocProbs` for every method. Anything that takes a DataFrame
    takes it (arithmetic, ``np.log2``, seaborn, ``isinstance(..., pd.DataFrame)``).
    Operations that derive a new table (slicing, arithmetic, ``.T``...) return
    a plain DataFrame; :meth:`copy` keeps the ``ColocProbs`` extras.

    For ``method="proportions"`` the per-spot probabilities are also kept (when
    ``lazy=True``). They enable higher-order joint probabilities (trios and
    beyond, repeats allowed) on demand via :meth:`joint`, memoized because the
    full order-*k* tensor is too large to build. ``joint`` is not defined for the
    neighbourhood methods and raises there.

    Only the table is written to ``.uns[uns_key]``. The parameters needed to
    rebuild the object (see :meth:`from_anndata`) go in
    ``.uns[uns_key + "_params"]``.
    """

    _metadata = [
        "params", "_cp_props", "_cp_values", "_cp_sample_rows", "_cp_weights", "_cp_cache",
        "_cp_col_pos", "_cp_joint_reason",
    ]

    @property
    def _constructor(self):
        # Tables derived from this one are plain DataFrames: they no longer
        # match the per-spot data that joint() relies on.
        return pd.DataFrame

    def __init__(self, pair_sample=None, props=None, samples=None, weights=None,
                 params=None, lazy=True):
        super().__init__(pair_sample)
        self.params = dict(params or {})
        self._cp_cache = {}
        method = self.params.get("method", "proportions")
        self._cp_props = None
        self._cp_values = None
        self._cp_sample_rows = None
        self._cp_weights = None
        if props is None:
            # Neighbourhood methods: no per-spot probabilities, so higher-order
            # joint() is undefined.
            self._cp_col_pos = {}
            self._cp_joint_reason = (
                f"joint() is only available for method='proportions' "
                f"(this object was built with method={method!r})."
            )
            return
        self._cp_col_pos = {c: i for i, c in enumerate(props.columns)}
        if not lazy:
            self._cp_joint_reason = (
                "joint() needs the per-spot probabilities, which were dropped "
                "because getColocProbs(..., lazy=False). Recompute with lazy=True."
            )
            return
        # Keep the per-spot data once, as arrays, plus the row positions of
        # every sample, so each joint() query is a single slice.
        self._cp_joint_reason = None
        self._cp_props = props
        self._cp_values = props.to_numpy(dtype=float)
        if samples is None:
            samples = pd.Series("all", index=props.index)
        codes, uniques = pd.factorize(samples.reindex(props.index))
        self._cp_sample_rows = {
            s: np.flatnonzero(codes == i) for i, s in enumerate(uniques)
        }
        if weights is not None:
            self._cp_weights = np.asarray(
                weights.reindex(props.index).to_numpy(), dtype=float
            )

    @property
    def pair_sample(self):
        """The pairs x samples table as a plain :class:`pandas.DataFrame`."""
        return pd.DataFrame(self)

    @property
    def cell_types(self):
        """Cell types available for :meth:`joint` (empty for knn/radius/graph)."""
        return list(self._cp_col_pos)

    def copy(self, deep=True):
        """Copy the table, keeping the ``ColocProbs`` extras (per-spot data shared)."""
        out = ColocProbs(pd.DataFrame(self).copy(deep=deep))
        for name in self._metadata:
            object.__setattr__(out, name, getattr(self, name, None))
        out.params = dict(self.params)
        out._cp_cache = dict(self._cp_cache or {})
        return out

    def joint(self, cell_types, sample=None):
        """Joint co-localization probability of a set of cell types.

        Computes ``mean_spots(prod_j P(cell_type_j in spot))`` per sample (weighted
        when spot weights were provided). The order is the number of entries in
        *cell_types*; repeated entries raise the corresponding probability to that
        power (e.g. ``("A", "A", "B")`` contributes ``P(A)**2 * P(B)``).

        Parameters
        ----------
        cell_types : sequence of str
            Cell types to co-localize. Order is irrelevant; repeats are allowed.
        sample : str or None, default None
            If given, return the scalar probability for that sample; otherwise a
            Series over all samples (the rows of the table).

        Returns
        -------
        float or pd.Series
        """
        if self._cp_joint_reason is not None:
            raise RuntimeError(self._cp_joint_reason)
        key = tuple(sorted(cell_types))
        try:
            cols = [self._cp_col_pos[c] for c in key]
        except KeyError as exc:
            raise KeyError(f"unknown cell type {exc.args[0]!r}") from None

        if sample is not None:
            return self._joint_one(key, cols, sample)
        return pd.Series(
            {s: self._joint_one(key, cols, s) for s in self.index},
            name="-".join(key),
        )

    def _joint_one(self, key, cols, sample):
        cache_key = (sample, key)
        if cache_key not in self._cp_cache:
            rows = self._cp_sample_rows.get(sample)
            if rows is None or rows.size == 0:
                value = float("nan")
            else:
                prod = self._cp_values[np.ix_(rows, cols)].prod(axis=1)
                if self._cp_weights is None:
                    value = prod.mean()
                else:
                    w = self._cp_weights[rows]
                    denom = w.sum()
                    value = (prod * w).sum() / denom if denom else float("nan")
            self._cp_cache[cache_key] = float(value)
        return self._cp_cache[cache_key]

    @classmethod
    def from_anndata(cls, data, modality=None, uns_key="coloc"):
        """Rebuild a :class:`ColocProbs` from an AnnData/MuData written by
        :func:`getColocProbs`.

        Reads the pairs x samples table from ``.uns[uns_key]`` and the rebuild
        parameters from ``.uns[uns_key + "_params"]``. For
        ``method="proportions"`` the per-spot data is re-read from
        ``.obsm``/``.obs`` so :meth:`joint` works again; the neighbourhood
        methods restore the table only."""
        adata = _accessors.resolve_adata(data, modality)
        pair_sample = adata.uns[uns_key]
        params = dict(adata.uns.get(uns_key + "_params", {}))
        props = samples = weights = None
        if params.get("method", "proportions") == "proportions":
            obsm_key = params.get("obsm_key", "ct_props")
            props = _accessors.get_ct_props(data, obsm_key, modality)
            sample_key = params.get("sample_key")
            weights_key = params.get("weights_key")
            samples = (
                _accessors.get_obs_series(data, sample_key, modality)
                if sample_key is not None
                else pd.Series("all", index=props.index)
            )
            weights = (
                _accessors.get_obs_series(data, weights_key, modality)
                if weights_key is not None
                else None
            )
        return cls(pair_sample, props=props, samples=samples, weights=weights,
                   params=params)


# %%  Per-sample cell type x cell type quantifiers

def _coloc_proportions(group_props, weights=None):
    """Per-sample ct x ct matrix = ``mean_spots(P_i * P_j)``, weighted if given.

    Normalized so the matrix sums to 1 when per-spot proportions sum to 1.
    """
    cols = group_props.columns
    n_ct = len(cols)
    values = group_props.to_numpy(dtype=float)
    if weights is None:
        mat = (values.T @ values) / len(values)
    else:
        w = np.asarray(weights.to_numpy(), dtype=float)
        w_sum = w.sum()
        if w_sum:
            mat = (values.T @ (values * w[:, None])) / w_sum
        else:
            mat = np.full((n_ct, n_ct), np.nan)
    return _square_df(mat, cols)


def _square_df(mat, categories):
    df = pd.DataFrame(mat, index=categories, columns=categories)
    df.index.name = None
    df.columns.name = None
    return df


def _neighbor_counts_to_df(mat, categories):
    """Normalize a neighbourhood count matrix to a probability DataFrame."""
    total = mat.sum()
    mat = mat / total if total else np.full_like(mat, np.nan, dtype=float)
    return _square_df(mat, categories)


def _label_codes(labels, categories):
    """Integer code of every label in *categories*; -1 for missing/unknown."""
    return pd.Categorical(np.asarray(labels), categories=categories).codes


def _pair_counts(adjacency, codes, n_ct):
    """Cell-type x cell-type neighbour counts: ``L.T @ A @ L``.

    ``A`` is a sparse cells x cells neighbour graph and ``L`` the sparse
    one-hot label matrix, so this is linear in the number of edges. Cells
    with a missing label (code -1) are ignored.
    """
    onehot = _utils.onehot(codes, n_ct)
    return np.asarray((onehot.T @ (adjacency @ onehot)).todense(), dtype=float)


def _undefined(categories, reason):
    warnings.warn(
        f"{reason}; its co-localization matrix is undefined (NaN).", stacklevel=4
    )
    n_ct = len(categories)
    return _square_df(np.full((n_ct, n_ct), np.nan), categories)


def _knn_graph(coords, k, n_jobs=None):
    """Sparse k-nearest-neighbour graph without self loops."""
    nn = NearestNeighbors(n_neighbors=k, algorithm="ball_tree", n_jobs=n_jobs).fit(coords)
    # X=None: each point's neighbours exclude the point itself.
    return nn.kneighbors_graph(None, n_neighbors=k, mode="connectivity")


def _radius_graph(coords, radius, n_jobs=None):
    """Sparse fixed-radius neighbour graph without self loops."""
    nn = NearestNeighbors(radius=radius, algorithm="kd_tree", n_jobs=n_jobs).fit(coords)
    return nn.radius_neighbors_graph(None, radius=radius, mode="connectivity")


def _coloc_knn(coords, labels, categories, k=5, n_jobs=None):
    """Per-sample ct x ct matrix from k nearest spatial neighbours.

    Entry (i, j) is the normalized count of cluster j among the k-NN of cells
    of cluster i. The matrix is **not** symmetric in general.
    """
    categories = pd.Index(categories)
    n_cells = len(coords)
    if n_cells <= k:
        return _undefined(
            categories, f"a sample has {n_cells} cell(s), not enough for k={k} neighbours"
        )
    adjacency = _knn_graph(np.asarray(coords), k, n_jobs)
    mat = _pair_counts(adjacency, _label_codes(labels, categories), len(categories))
    return _neighbor_counts_to_df(mat, categories)


def _coloc_radius(coords, labels, categories, radius=40.0, n_jobs=None):
    """Per-sample ct x ct matrix from neighbours within a fixed radius.

    Counts are symmetrized (A->B and B->A pooled) and normalized.
    """
    categories = pd.Index(categories)
    n_cells = len(coords)
    if n_cells < 2:
        return _undefined(categories, f"a sample has {n_cells} cell(s)")
    adjacency = _radius_graph(np.asarray(coords), radius, n_jobs)
    mat = _pair_counts(adjacency, _label_codes(labels, categories), len(categories))
    mat = (mat + mat.T) / 2
    return _neighbor_counts_to_df(mat, categories)


def _coloc_graph(adjacency, labels, categories):
    """Per-sample ct x ct matrix from a precomputed neighbour graph.

    Edge weights are summed (a binary connectivity graph gives counts); self
    loops are ignored.
    """
    categories = pd.Index(categories)
    adjacency = sp.csr_matrix(adjacency, dtype=float)
    adjacency.setdiag(0)
    adjacency.eliminate_zeros()
    mat = _pair_counts(adjacency, _label_codes(labels, categories), len(categories))
    return _neighbor_counts_to_df(mat, categories)


# %%  Pairs x samples table

def _as_pair_list(oneCTinteractions):
    """``oneCTinteractions`` as a list ('' / None mean "none")."""
    if oneCTinteractions is None or isinstance(oneCTinteractions, str):
        return [oneCTinteractions] if oneCTinteractions else []
    return list(oneCTinteractions)


def _sorted_labels(labels):
    """Sample labels in sorted order, also when they mix types (``1`` and ``"b"``).

    Mixed labels cannot be compared directly; they are ordered numbers first,
    then text, then anything else, as pandas' groupby orders them.
    """
    labels = list(labels)
    try:
        return sorted(labels)
    except TypeError:
        def key(v):
            if isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool):
                return (0, float(v), "")
            if isinstance(v, str):
                return (1, 0.0, v)
            return (2, 0.0, str(v))
        return sorted(labels, key=key)


def _pair_table(matrices, cell_types, complete=1, oneCTinteractions=None):
    """Turn per-sample ct x ct matrices into the pairs (columns) x samples table.

    Same result as concatenating the matrices with a ``sample`` column and
    calling :func:`reshapeColoc`, without the melt/pivot round trip. With
    ``complete=0`` each matrix is first symmetrized, ``(M + M.T) / 2``, so the
    kept upper triangle pools A->B and B->A. That changes nothing for the
    symmetric methods (proportions, radius) and keeps asymmetric ones (knn,
    directed graphs) summing to 1.
    """
    cell_types = [str(c) for c in cell_types]
    n_ct = len(cell_types)
    if complete == 0:
        rows, cols = np.triu_indices(n_ct)
    else:
        rows, cols = np.divmod(np.arange(n_ct * n_ct), n_ct)
    pairs = [_utils.pair_name(cell_types[i], cell_types[j]) for i, j in zip(rows, cols)]
    samples = list(matrices)

    def flat(mat):
        mat = np.asarray(mat, dtype=float)
        if complete == 0:
            mat = (mat + mat.T) / 2
        return mat[rows, cols]

    values = (
        np.vstack([flat(matrices[s]) for s in samples])
        if samples else np.empty((0, len(pairs)))
    )
    table = pd.DataFrame(values, index=pd.Index(samples, dtype=object), columns=pairs)
    table = table.reindex(_sorted_labels(samples))  # reshapeColoc's pivot sorts samples
    table.index = pd.Index(list(table.index))  # back to the labels' natural dtype
    table.index.name = None
    table.columns.name = None
    oneCT = _as_pair_list(oneCTinteractions)
    if complete == 0 and oneCT:
        doubled = np.setdiff1d(table.columns, oneCT)
        table[doubled] = table[doubled] * 2
    return table


_METHODS = ("proportions", "knn", "radius", "graph")


def getColocProbs(CTprobs, spotSamples=None, spotweights=None, *,
                  method="proportions", obsm_key="ct_props",
                  sample_key=None, weights_key=None,
                  cluster_col=None, spatial_key="spatial", k=5, radius=40.0,
                  obsp_key="spatial_connectivities", n_jobs=None,
                  modality=None, store=True, uns_key="coloc",
                  complete=1, oneCTinteractions="", lazy=True) -> ColocProbs:
    """Cell-type co-localization per sample, as a cell-type-pair x sample table.

    One entry point for spot/deconvolution data and single-cell-resolution
    spatial data. Each sample is reduced to a ``cell type x cell type`` matrix
    (normalized to sum to 1). The matrices are then laid out as a
    **cell-type-pair (columns) x sample (rows)** table. For scverse inputs that
    table is written to ``.uns[uns_key]`` (see ``store``). The returned
    :class:`ColocProbs` *is* that table (a DataFrame subclass) and, for
    ``method="proportions"``, also offers lazy higher-order
    :meth:`ColocProbs.joint`.

    Methods
    -------
    ``"proportions"`` (default, Visium-like)
        ``mean_spots(P(ct_i) * P(ct_j))`` from per-spot cell-type proportions
        (e.g. from deconvolution), weighted by ``spotweights``/``weights_key``
        when given. Proportions come from a ``spots x cell_types`` DataFrame
        (pandas mode) or ``.obsm[obsm_key]`` (scverse mode).
    ``"knn"`` / ``"radius"`` (single-cell resolution: Xenium, CODEX, ...)
        Neighbourhood co-occurrence of the cluster labels in
        ``.obs[cluster_col]`` using spatial coordinates in ``.obsm[spatial_key]``:
        the k nearest neighbours (``k``) or all neighbours within ``radius``
        (counts symmetrized). The neighbour search runs per sample.
    ``"graph"`` (single-cell resolution, precomputed graph)
        Same counting on a neighbour graph already stored in
        ``.obsp[obsp_key]``, e.g. ``squidpy.gr.spatial_neighbors(adata)``'s
        ``"spatial_connectivities"``. Edge weights are summed and self loops
        ignored; edges between samples are dropped.

    For ``knn``/``radius``/``graph`` cells are grouped by ``sample_key`` (one
    slide per value); with no ``sample_key`` the whole object is one sample.
    Cells with no sample label are dropped with a warning.

    Parameters
    ----------
    CTprobs : pd.DataFrame, AnnData or MuData
        The data. For ``method="proportions"`` a ``spots x cell_types`` DataFrame
        or an object carrying it in ``.obsm[obsm_key]``. For the neighbourhood
        methods an AnnData/MuData with cluster labels and coordinates or a graph.
    spotSamples, spotweights : pd.Series, optional
        Per-spot sample labels and weights (pandas ``proportions`` mode only).
        Rejected together with a scverse object; use
        ``sample_key``/``weights_key``.
    method : {"proportions", "knn", "radius", "graph"}, default "proportions"
        Quantification method (see above).
    obsm_key : str, default "ct_props"
        ``.obsm`` key with the proportions DataFrame (scverse ``proportions`` mode).
    sample_key, weights_key : str, optional
        ``.obs`` columns giving sample labels / per-spot weights (scverse mode).
    cluster_col : str, optional
        ``.obs`` column of cell-type labels (``knn``/``radius``/``graph``).
        Category order is kept when it is categorical.
    spatial_key : str, default "spatial"
        ``.obsm`` key with spatial coordinates (``knn``/``radius``).
    k : int, default 5
        Number of nearest neighbours (``method="knn"``).
    radius : float, default 40.0
        Neighbourhood radius in coordinate units (``method="radius"``).
    obsp_key : str, default "spatial_connectivities"
        ``.obsp`` key with the neighbour graph (``method="graph"``).
    n_jobs : int, optional
        Parallel jobs for the neighbour search (``knn``/``radius``), passed to
        :class:`sklearn.neighbors.NearestNeighbors`; ``-1`` uses all cores.
    modality : str, optional
        MuData modality to read from / write to.
    store : bool, default True
        In scverse mode, write the pairs x sample table to ``.uns[uns_key]`` and
        the rebuild parameters to ``.uns[uns_key + "_params"]``.
    uns_key : str, default "coloc"
        Destination key in ``.uns``.
    complete : {0, 1}, default 1
        1 keeps every ordered pair (``A-B`` and ``B-A``). 0 keeps each
        unordered pair once: off-diagonal pairs get ``P(A-B) + P(B-A)`` (twice
        the value for the symmetric methods), so each sample still sums to 1.
    oneCTinteractions : list, optional
        Same-cell-type pairs exempt from the ``complete=0`` doubling. Defaults
        to every ``X-X`` pair.
    lazy : bool, default True
        Keep per-spot probabilities so :meth:`ColocProbs.joint` works
        (``method="proportions"`` only); ``False`` frees that memory.

    Returns
    -------
    ColocProbs
        The cell-type-pair x sample DataFrame; offers :meth:`ColocProbs.joint`
        for ``method="proportions"``.
    """
    method = method.lower()
    if method not in _METHODS:
        raise ValueError(
            f"unknown method {method!r}; expected one of {', '.join(map(repr, _METHODS))}."
        )

    props = samples = weights = None
    matrices = {}

    if method == "proportions":
        if _accessors.is_scverse(CTprobs) and (
            spotSamples is not None or spotweights is not None
        ):
            raise ValueError(
                "With an AnnData/MuData, pass sample labels and weights via "
                "sample_key=/weights_key= (columns in .obs) rather than "
                "spotSamples=/spotweights= Series, so the stored summary is "
                "sufficient for ColocProbs.from_anndata() to rebuild the object."
            )

        props = _accessors.get_ct_props(CTprobs, obsm_key, modality)
        cell_types = props.columns

        if spotSamples is not None:
            samples = spotSamples
        elif sample_key is not None:
            samples = _accessors.get_obs_series(CTprobs, sample_key, modality)
        else:
            samples = pd.Series("all", index=props.index)
        samples = samples.reindex(props.index)
        _warn_unlabeled(samples, "spot")

        if spotweights is not None:
            weights = spotweights
        elif weights_key is not None:
            weights = _accessors.get_obs_series(CTprobs, weights_key, modality)
        if weights is not None:
            weights = weights.reindex(props.index)

        for smple, group in props.groupby(samples, observed=True, sort=False):
            if len(group) == 0:
                continue
            gw = None if weights is None else weights.loc[group.index]
            if gw is not None and not np.asarray(gw.to_numpy(), dtype=float).sum():
                warnings.warn(
                    f"sample {smple!r} has zero total weight; its co-localization "
                    "matrix is undefined (NaN).",
                    stacklevel=2,
                )
            matrices[smple] = _coloc_proportions(group, gw).to_numpy()
    else:
        adata, labels_ser, cell_types = _sc_inputs(CTprobs, method, cluster_col,
                                                   modality)
        if method == "graph":
            if obsp_key not in adata.obsp:
                raise KeyError(
                    f"'{obsp_key}' not found in .obsp (available: "
                    f"{list(adata.obsp)}). Build it with e.g. "
                    "squidpy.gr.spatial_neighbors, or use method='knn'/'radius'."
                )
            graph_all = sp.csr_matrix(adata.obsp[obsp_key])
        else:
            if spatial_key not in adata.obsm:
                raise KeyError(
                    f"'{spatial_key}' not found in .obsm (available: "
                    f"{list(adata.obsm)})."
                )
            coords_all = np.asarray(adata.obsm[spatial_key])
        labels_all = np.asarray(labels_ser.to_numpy())

        if sample_key is not None:
            samples = _accessors.get_obs_series(adata, sample_key)
            samples = pd.Series(np.asarray(samples.to_numpy()), index=adata.obs_names)
        else:
            samples = pd.Series("all", index=adata.obs_names)
        _warn_unlabeled(samples, "cell")

        codes, uniques = pd.factorize(samples)
        for i, smple in enumerate(uniques):
            idx = np.flatnonzero(codes == i)
            labels = labels_all[idx]
            if method == "knn":
                mat = _coloc_knn(coords_all[idx], labels, cell_types, k=k, n_jobs=n_jobs)
            elif method == "radius":
                mat = _coloc_radius(coords_all[idx], labels, cell_types, radius=radius,
                                    n_jobs=n_jobs)
            else:
                mat = _coloc_graph(graph_all[idx][:, idx], labels, cell_types)
            matrices[smple] = mat.to_numpy()

    if complete == 0 and not _as_pair_list(oneCTinteractions):
        oneCTinteractions = [_utils.pair_name(c, c) for c in cell_types]
    pair_sample = _pair_table(matrices, cell_types, complete=complete,
                              oneCTinteractions=oneCTinteractions)

    params = {
        "method": method, "obsm_key": obsm_key, "sample_key": sample_key,
        "weights_key": weights_key, "cluster_col": cluster_col,
        "spatial_key": spatial_key, "k": k, "radius": radius,
        "obsp_key": obsp_key, "complete": complete,
    }
    if store and _accessors.is_scverse(CTprobs):
        adata = _accessors.resolve_adata(CTprobs, modality)
        adata.uns[uns_key] = pair_sample.copy()
        adata.uns[uns_key + "_params"] = params

    return ColocProbs(pair_sample, props=props, samples=samples,
                      weights=weights, params=params, lazy=lazy)


def _warn_unlabeled(samples, what):
    n_missing = int(samples.isna().sum())
    if n_missing:
        warnings.warn(
            f"{n_missing} {what}(s) have no sample label and were dropped "
            "from the co-localization computation.",
            stacklevel=3,
        )


def _sc_inputs(data, method, cluster_col, modality):
    """Validate and unpack the inputs of the single-cell-resolution methods."""
    if not _accessors.is_scverse(data):
        raise ValueError(
            f"method={method!r} requires an AnnData/MuData with cluster labels "
            "in .obs[cluster_col] and coordinates in .obsm (knn/radius) or a "
            "neighbour graph in .obsp (graph)."
        )
    if cluster_col is None:
        raise ValueError(
            f"method={method!r} requires cluster_col (an .obs column of "
            "cell-type labels)."
        )
    adata = _accessors.resolve_adata(data, modality)
    labels_ser = _accessors.get_obs_series(adata, cluster_col)
    cell_types = (
        labels_ser.cat.categories if isinstance(labels_ser.dtype, pd.CategoricalDtype)
        else pd.Index(pd.unique(labels_ser.dropna()))
    )
    return adata, labels_ser, cell_types

# %%

def compute_sc_spatial_knn_coloc_matrix(adata, cluster_col, k=5):

    """
    Compute a kNN-based co-localization probability matrix between cell type pairs.

    For each cell, the k nearest spatial neighbors are identified. The co-localization
    matrix counts how often each cluster appears in the neighborhood of each other
    cluster, then normalizes counts to obtain interaction probabilities.

    Parameters
    ----------
    adata : anndata.AnnData
        Spatial AnnData object. Must contain cell centroid coordinates in
        ``adata.obsm['spatial']`` and a categorical cluster annotation column in
        ``adata.obs``.
    cluster_col : str
        Name of the categorical column in ``adata.obs`` containing cluster labels.
    k : int, default 5
        Number of nearest spatial neighbors to consider per cell (excluding self).

    Returns
    -------
    pd.DataFrame
        Co-localization probability matrix of shape (n_clusters, n_clusters).
        Entry (i, j) is the probability of finding cluster j in the k-nearest
        neighborhood of cluster i, normalized so that all entries sum to 1.
        kNN is not a symmetric relation, so the matrix is generally **not**
        symmetric.

    Notes
    -----
    The ``cluster_col`` column must be of dtype ``category``; cluster order
    follows ``adata.obs[cluster_col].cat.categories``. To compute this for
    every sample at once, use ``getColocProbs(adata, method="knn", ...)``.

    Examples
    --------
    >>> coloc = compute_sc_spatial_knn_coloc_matrix(adata, cluster_col='cell_type', k=10)
    >>> sns.heatmap(coloc, cmap='Blues')
    """
    # Thin wrapper over the shared quantifier used by getColocProbs(method="knn").
    coords = np.asarray(adata.obsm['spatial'])
    labels = adata.obs[cluster_col]
    categories = labels.cat.categories
    return _coloc_knn(coords, np.asarray(labels.values), categories, k=k)

# %%

def compute_sc_spatial_radius_coloc_matrix(adata, cluster_col, radius=40.0):

    """
    Compute a radius-based co-localization probability matrix between cell type pairs.

    For each cell, all neighbors within a fixed spatial radius are identified.
    Interaction counts are symmetrized (so that A→B and B→A are treated equally)
    and normalized to obtain interaction probabilities.

    Parameters
    ----------
    adata : anndata.AnnData
        Spatial AnnData object. Must contain cell centroid coordinates in
        ``adata.obsm['spatial']`` and a categorical cluster annotation column in
        ``adata.obs``.
    cluster_col : str
        Name of the categorical column in ``adata.obs`` containing cluster labels.
    radius : float, default 40.0
        Spatial radius within which two cells are considered co-localized.
        Units match those of ``adata.obsm['spatial']`` (e.g. pixels or micrometers).

    Returns
    -------
    pd.DataFrame
        Symmetric co-localization probability matrix of shape
        (n_clusters, n_clusters). Entry (i, j) is the symmetrized probability
        of finding cluster j within ``radius`` of cluster i, normalized so
        that all entries sum to 1.

    Notes
    -----
    The ``cluster_col`` column must be of dtype ``category``; cluster order
    follows ``adata.obs[cluster_col].cat.categories``. To compute this for
    every sample at once, use ``getColocProbs(adata, method="radius", ...)``.

    Unlike ``compute_sc_spatial_knn_coloc_matrix``, this function uses a fixed spatial
    radius rather than a fixed number of neighbors, making it more suitable for
    datasets where cell density varies across the tissue.

    Examples
    --------
    >>> coloc = compute_sc_spatial_radius_coloc_matrix(adata, cluster_col='cell_type', radius=300.0)
    >>> sns.heatmap(coloc, cmap='Blues')
    """

    # Thin wrapper over the shared quantifier used by getColocProbs(method="radius").
    coords = np.asarray(adata.obsm['spatial'])
    labels = adata.obs[cluster_col]
    categories = labels.cat.categories
    return _coloc_radius(coords, np.asarray(labels.values), categories, radius=radius)


# %%
def reshapeColoc(CTcoloc, oneCTinteractions='', complete=1):
    """Transform per-sample co-localization matrices into a cell type pairs x samples table.

    ``getColocProbs`` already returns this table, so ``reshapeColoc`` is only
    needed for per-sample ``cell type x cell type`` matrices you build yourself
    (stacked, with a ``sample`` column). Passing it a table that is already
    pairs x samples (e.g. a ``getColocProbs`` result, as in code written for
    older versions) returns that table with a ``FutureWarning``.

    Parameters
    ----------
    CTcoloc : pd.DataFrame
        Concatenated cell type x cell type co-localization matrices, one block
        per sample, with the sample in a ``sample`` column.
    oneCTinteractions : list
        list of single cell interactions (celltype-celltype)
    complete : flag (default: 1)
        indicates if the co-localization matrices are complete (1) (not just half) , with repeated values at ct1_x_ct2 and ct2_x_ct1
        or half matrices are used as input (0)

    Returns
    -------
    colocPerSample1 : pd.DataFrame
        Probabilities of each cell type pair per sample
    """
    oneCT = _as_pair_list(oneCTinteractions)
    if "sample" not in CTcoloc.columns:
        if _is_pair_table(CTcoloc):
            return _reshape_pair_table(CTcoloc, oneCT, complete)
        raise ValueError(
            "CTcoloc needs a 'sample' column naming the sample of each row "
            "(stacked cell type x cell type matrices, one block per sample). "
            "For a single matrix, add it with CTcoloc['sample'] = '<name>'."
        )

    # 1. Identify cell type columns while excluding 'sample'
    ct_cols = [c for c in CTcoloc.columns if c != "sample"]

    # 2. Extract cell-type 1 from index and prepare long format
    df = CTcoloc.rename_axis("ct1").reset_index()

    df_long = df.melt(
        id_vars=["sample", "ct1"],
        value_vars=ct_cols,
        var_name="ct2",
        value_name="prob",
    )

    # 3. Create 'ct1-ct2' interaction pair string
    df_long["pair"] = df_long["ct1"].astype(str) + _utils.PAIR_SEP + df_long["ct2"].astype(str)

    # 4. Column order: ct-major, all pairs (complete=1) or the upper triangle (0)
    ordered_pairs = []
    for i, ct in enumerate(ct_cols):
        for ct2 in (ct_cols[i:] if complete == 0 else ct_cols):
            ordered_pairs.append(_utils.pair_name(ct, ct2))
    if complete == 0:
        df_long = df_long[df_long["pair"].isin(set(ordered_pairs))]

    # 5. Pivot and reindex columns to guarantee original exact column ordering
    colocPerSample1 = df_long.pivot(
        index="sample", columns="pair", values="prob"
    )
    existing_pairs = [p for p in ordered_pairs if p in colocPerSample1.columns]
    colocPerSample1 = colocPerSample1[existing_pairs]

    # Clean up index metadata
    colocPerSample1.index.name = None
    colocPerSample1.columns.name = None

    # 6. Apply *2 multiplier for complete == 0 on non-single CT interactions
    if complete == 0 and oneCT:
        diff_cols = np.setdiff1d(colocPerSample1.columns, oneCT)
        colocPerSample1[diff_cols] = colocPerSample1[diff_cols] * 2

    return colocPerSample1


def _is_pair_table(table):
    """True for a pairs (columns) x samples table, False for a ct x ct matrix."""
    if isinstance(table, ColocProbs):
        return True
    if set(map(str, table.columns)) == set(map(str, table.index)):
        return False  # square cell type x cell type matrix
    return bool(_utils.diagonal_cell_types(map(str, table.columns)))


def _reshape_pair_table(table, oneCT, complete):
    """reshapeColoc on a table that already is pairs x samples."""
    warnings.warn(
        "reshapeColoc received a table that is already cell type pairs x samples "
        "(getColocProbs returns this table directly now); returning it as is. "
        "Drop the reshapeColoc call, or pass complete=0 to getColocProbs.",
        FutureWarning,
        stacklevel=3,
    )
    out = pd.DataFrame(table).copy()
    already_half = isinstance(table, ColocProbs) and table.params.get("complete") == 0
    if complete != 0 or already_half:
        return out
    cell_types = _utils.diagonal_cell_types(out.columns)
    # Pool A-B and B-A (a no-op for symmetric tables), as getColocProbs does.
    pooled = {}
    for i, a in enumerate(cell_types):
        for b in cell_types[i:]:
            ab, ba = _utils.pair_name(a, b), _utils.pair_name(b, a)
            if ab in out.columns:
                pooled[ab] = (out[ab] + out[ba]) / 2 if ba in out.columns else out[ab]
    out = pd.DataFrame(pooled, index=out.index)
    if oneCT:
        doubled = np.setdiff1d(out.columns, oneCT)
        out[doubled] = out[doubled] * 2
    return out

# %%
def diffColoc_test(coloc_pair_sample, sampleTypes=None, exp_condition=None,
                   ctrl_condition=None, *, condition_key=None, sample_key=None,
                   uns_key="coloc", key_added="coloc_diff", modality=None):
    """ Differential co-localization test with table of scores and p-values as output

    Wilcoxon rank-sum test per cell type pair between the samples of two
    conditions. Samples are matched to conditions **by name**, so
    ``sampleTypes`` may list the samples in any order.

    Parameters
    ----------
    coloc_pair_sample : pd.DataFrame, AnnData or MuData
        coloc per cell type pair per sample table (e.g. from
        :func:`getColocProbs`), or an AnnData/MuData holding it in
        ``.uns[uns_key]``.
    sampleTypes : pd.DataFrame, optional
        dataframe with sample names and sample types columns named "sample" and
        "sampleType". Without a "sample" column its rows must be in the same
        order as the table's rows. With an AnnData it can be omitted in favour
        of ``condition_key``.
    exp_condition : string
        non control phenotype to test
    ctrl_condition : string
        control phenotype
    condition_key : str, optional
        AnnData mode: ``.obs`` column with each spot's/cell's condition, used
        with ``sample_key`` to build ``sampleTypes``.
    sample_key : str, optional
        AnnData mode: ``.obs`` column of sample labels. Defaults to the one
        recorded by :func:`getColocProbs` in ``.uns[uns_key + "_params"]``.
    uns_key : str, default "coloc"
        AnnData mode: where the pairs x samples table is stored.
    key_added : str or None, default "coloc_diff"
        AnnData mode: also store the result in ``.uns[key_added]``
        (``None`` to skip).
    modality : str, optional
        MuData modality.

    Returns
    -------
    df : pd.DataFrame
        Dataframe of ranksums test statistic and p-value per cell type pair,
        with columns ``pairs``, ``statistic`` and ``p-value``.
    """
    adata = None
    if _accessors.is_scverse(coloc_pair_sample):
        adata = _accessors.resolve_adata(coloc_pair_sample, modality)
        table = pd.DataFrame(adata.uns[uns_key])
        if sampleTypes is None:
            sampleTypes = _sample_types_from_obs(adata, uns_key, sample_key,
                                                 condition_key)
    else:
        table = pd.DataFrame(coloc_pair_sample)
    if sampleTypes is None:
        raise ValueError("sampleTypes is required (or pass an AnnData with condition_key).")
    if exp_condition is None or ctrl_condition is None:
        raise ValueError("exp_condition and ctrl_condition are required.")

    condition = _condition_per_sample(table.index, sampleTypes)
    groups = {}
    for cond in (exp_condition, ctrl_condition):
        rows = (condition == cond).to_numpy()
        if not rows.any():
            raise ValueError(
                f"no sample of the table has condition {cond!r} "
                f"(conditions found: {sorted(condition.dropna().unique().tolist())})."
            )
        groups[cond] = table.to_numpy(dtype=float)[rows]

    # One vectorized call over all pairs (columns) instead of two per pair.
    res = scipy.stats.ranksums(groups[exp_condition], groups[ctrl_condition], axis=0)
    df = pd.DataFrame(
        {
            "pairs": table.columns,
            "statistic": np.atleast_1d(res.statistic),
            "p-value": np.atleast_1d(res.pvalue),
        },
        index=pd.Index(table.columns, name="pairs"),
    )
    if adata is not None and key_added is not None:
        # anndata cannot write an index whose name is also a column.
        adata.uns[key_added] = df.rename_axis(None)
    return df


def _condition_per_sample(samples, sampleTypes):
    """Condition of every sample in *samples*, matched by name when possible."""
    if "sample" in sampleTypes.columns:
        mapping = sampleTypes[["sample", "sampleType"]].drop_duplicates()
        if mapping["sample"].duplicated().any():
            dup = mapping.loc[mapping["sample"].duplicated(), "sample"].tolist()
            raise ValueError(f"samples with more than one sampleType: {dup}")
        mapping = mapping.set_index("sample")["sampleType"]
        if pd.Index(samples).isin(mapping.index).all():
            return mapping.reindex(samples)
    # No usable names: fall back to row order, as older versions did.
    if len(sampleTypes) != len(samples):
        raise ValueError(
            f"sampleTypes has {len(sampleTypes)} rows but the table has "
            f"{len(samples)} samples, and its 'sample' column does not name "
            "every sample of the table."
        )
    if "sample" in sampleTypes.columns:
        warnings.warn(
            "sampleTypes['sample'] does not name every sample of the table; "
            "matching samples to conditions by row order instead.",
            stacklevel=3,
        )
    return pd.Series(sampleTypes["sampleType"].to_numpy(), index=samples)


def _sample_types_from_obs(adata, uns_key, sample_key, condition_key):
    if condition_key is None:
        raise ValueError(
            "With an AnnData, pass condition_key= (the .obs column of conditions) "
            "or a sampleTypes DataFrame."
        )
    if sample_key is None:
        sample_key = dict(adata.uns.get(uns_key + "_params", {})).get("sample_key")
    if sample_key is None:
        raise ValueError("sample_key is required (none recorded by getColocProbs).")
    obs = adata.obs[[sample_key, condition_key]].dropna().drop_duplicates()
    obs.columns = ["sample", "sampleType"]
    return obs

#%%  Spatial plots

def _plot_adata(adata):
    """Lightweight AnnData for plotting: obs is copied, everything else shared.

    ``adata.copy()`` also copies the expression matrix and images, which is
    expensive for large slides and not needed to color spots.
    """
    import anndata as ad

    return ad.AnnData(
        obs=adata.obs.copy(),
        obsm={k: adata.obsm[k] for k in adata.obsm.keys()},
        uns=dict(adata.uns),
    )


def _ct_probs_for(adata, CTprobs, obsm_key):
    """Cell-type probabilities aligned to ``adata.obs_names``.

    Taken from ``CTprobs`` if given, else ``adata.obsm[obsm_key]``. Rows are
    matched by spot id (so a table covering every sample can be passed with a
    one-sample ``adata``), falling back to row order when ids differ.
    """
    if CTprobs is None:
        CTprobs = _accessors.get_ct_props(adata, obsm_key)
    obs_names = adata.obs_names
    if CTprobs.index.equals(obs_names):
        return CTprobs
    if obs_names.isin(CTprobs.index).all():
        return CTprobs.reindex(obs_names)
    if len(CTprobs) == len(obs_names):
        warnings.warn(
            "CTprobs spot ids do not match adata.obs_names; matching rows by "
            "order instead. Index CTprobs by spot id to be safe (Visium "
            "barcodes repeat across slides).",
            stacklevel=3,
        )
        return CTprobs.set_axis(obs_names)
    raise ValueError(
        "CTprobs rows do not match adata.obs_names (neither by spot id nor by length)."
    )


def _argmax_labels(values_df):
    """Column name of each row's maximum (first one on ties), as np.argmax does."""
    return values_df.columns[values_df.to_numpy().argmax(axis=1)]


def spatialNichePlot(adata, niche_dict, CTprobs=None, spot_size=1, legend_fontsize=7, title="", legend_loc='right margin', save_name='test.pdf', niche_colors=None, ax=None, vmin=0, vmax=None, obsm_key="ct_props"):
    """ Plot niches in spatial data (MERFISH / visium slices)

    Parameters
    ----------
    adata : AnnData
        sample specific spatial anndata object
    niche_dict : dict
        dictionary with niche names as keys and lists of their corresponding cell types as values
    CTprobs : pd.DataFrame (default: None)
        cell type probabilities per spot. Rows are matched to
        ``adata.obs_names`` by spot id. If None, read from ``adata.obsm[obsm_key]``.
    spot_size : int (default: 1)
        size of spots in the spatial plot
    legend_fontsize : int (default: 7)
    title : str
    legend_loc : str (default: 'right margin')
         legend location , can switch to  'on data'
    save_name : str (default: 'test.pdf')
    niche_colors : pd.Series
        series of colors with niche names as indexes
    ax : matplotlib.axes.Axes (default: None)
        The axes object to draw the plot onto.
    vmin : int (default: 0)
        Minimum value in the color scale
    vmax : int (default: None)
        Maximum value in the color scale
    obsm_key : str (default: 'ct_props')
        ``.obsm`` key with the probabilities when ``CTprobs`` is None.

    Returns
    -------
    Spatial plot where spots are colored by cell type with highest proportion
    """
    CTprobs = _ct_probs_for(adata, CTprobs, obsm_key)
    tmp = _plot_adata(adata)
    niches = list(niche_dict.keys())
    for niche in niches:
        tmp.obs[niche] = CTprobs[niche_dict[niche]].sum(axis=1)
    tmp.obs['max_niche'] = pd.Categorical(
        _argmax_labels(tmp.obs[niches]), categories=niches
    )

    if niche_colors is not None:
        tmp.uns['max_niche_colors'] = niche_colors

    sc.pl.spatial(tmp, color='max_niche', img_key=None, library_id=None, spot_size=spot_size, legend_fontsize=legend_fontsize, title = title,legend_loc=legend_loc,
                  save=save_name, ax=ax)

#%%

def spatialCTPlot(adata, cell_types=None, CTprobs=None, maxCT_col=None, spot_size=1, legend_fontsize=7, title="", legend_loc='right margin', save_name='test.pdf', ax=None, obsm_key="ct_props"):
    """ Plot cell types in spatial data (MERFISH / visium slices)

    Parameters
    ----------
    adata : AnnData
        sample specific spatial anndata object
    cell_types : pd.Series or list (default: None)
        categorical series (or list) of cell types, fixing the legend order.
        Defaults to the columns of the probabilities.
    CTprobs : pd.DataFrame (default: None)
        cell type probabilities per spot, matched to ``adata.obs_names`` by spot
        id. If None (and no ``maxCT_col``), read from ``adata.obsm[obsm_key]``.
    maxCT_col : string (default: None)
        cell type column in anndata object
    spot_size : int (default: 1)
        size of spots in the spatial plot
    legend_fontsize : int (default: 7)
    title : str
    legend_loc : str (default: 'right margin')
         legend location , can switch to  'on data'
    save_name : str (default: 'test.pdf')
    ax : matplotlib.axes.Axes (default: None)
        The axes object to draw the plot onto.
    obsm_key : str (default: 'ct_props')
        ``.obsm`` key with the probabilities when ``CTprobs`` is None.

    Returns
    -------
    Spatial plot where spots are colored by cell type with highest proportion
    """
    tmp = _plot_adata(adata)

    if maxCT_col is None:
        CTprobs = _ct_probs_for(adata, CTprobs, obsm_key)
        if cell_types is None:
            categories = list(CTprobs.columns)
        elif isinstance(getattr(cell_types, "dtype", None), pd.CategoricalDtype):
            categories = list(cell_types.cat.categories)
        else:
            categories = list(pd.unique(pd.Series(cell_types)))
        max_ct = _argmax_labels(CTprobs)
        categories += [c for c in pd.unique(max_ct) if c not in categories]
        tmp.obs['maxCT'] = pd.Categorical(max_ct, categories=categories)
    else:
        tmp.obs['maxCT'] = tmp.obs[maxCT_col]

    sc.pl.spatial(tmp, color='maxCT', img_key=None, library_id=None, spot_size=spot_size, legend_fontsize=legend_fontsize, title = title,legend_loc=legend_loc,
                  save=save_name, ax=ax)

#%%
def spatialSingleCTPlot(adata, cell_type, CTprobs=None, spot_size=1, legend_fontsize=7, title="", legend_loc='right margin', save_name='test.pdf', ax=None, vmin=0, vmax=None, cmap='magma', obsm_key="ct_props"):
    """ Plot a single cell type proportions in spatial data (MERFISH / visium slices)

    Parameters
    ----------
    adata : AnnData
        sample specific spatial anndata object
    cell_type : str
        cell type to plot
    CTprobs : pd.DataFrame (default: None)
        cell type probabilities per spot, matched to ``adata.obs_names`` by spot
        id. If None, read from ``adata.obsm[obsm_key]``.
    spot_size : int (default: 1)
        size of spots in the spatial plot
    legend_fontsize : int (default: 7)
    title : str
    legend_loc : str (default: 'right margin')
         legend location , can switch to  'on data'
    save_name : str (default: 'test.pdf')
    ax : matplotlib.axes.Axes (default: None)
        The axes object to draw the plot onto.
    vmin : int (default: 0)
        Minimum value in the color scale
    vmax : int (default: None)
        Maximum value in the color scale
    cmap : str (default: 'magma')
        Name of the color map to be used
    obsm_key : str (default: 'ct_props')
        ``.obsm`` key with the probabilities when ``CTprobs`` is None.

    Returns
    -------
    Spatial plot where spots are colored by probability of the selected cell type
    """
    CTprobs = _ct_probs_for(adata, CTprobs, obsm_key)
    tmp = _plot_adata(adata)
    tmp.obs['cell_to_plot'] = CTprobs[cell_type]
    sc.pl.spatial(tmp, color='cell_to_plot', img_key=None, library_id=None, spot_size=spot_size, legend_fontsize=legend_fontsize, title = title,legend_loc=legend_loc,
                  save=save_name, ax=ax, vmin=vmin, vmax=vmax, cmap=cmap)


#%%

def OvsE_coloc_test(observedColocProbs, expectedColocProbs, cell_types, testDistribution, oneCTinteractions, p=0.05):
    """ Observed vs Expected log2 ratios filtered by p-value obtained from comparing them against a background distribution
    
    Parameters
    ----------
    observedColocProbs : pd.Series
        observed cell type pair co-localization probabilities in a sample/condition
    expectedColocProbs : pd.Series
        expected cell type pair co-localization probabilities in a sample/condition
    cell_types : list 
        list of cell types (sorted as in observedColocProbs)
    testDistribution : list
        distribution of log2 observed vs expected ratios obtained from random sampling pairs of single cells
        from scRNA data from the same sample/condition (obtained generally from function 'PIC_OEratios_BGdist')
        from the tl module
    oneCTinteractions : list
        list of single cell interactions (celltype-celltype)
    p : float (default: 0.05)
        values must have a p-value lower than this to be considered significant
    Returns
    -------
    OvsE_HMdf : pd.DataFrame
        cell types x cell types data frame of log2 observed/expected significant values (scores) for each cell cell interaction
    """
    
    OvsE=observedColocProbs/expectedColocProbs
    OvsE_HM=np.log2(OvsE)
    
    OvsE_HM[(OvsE_HM>np.quantile(np.log2(testDistribution), p/2)) & (OvsE_HM<np.quantile(np.log2(testDistribution), 1-(p/2)))]=0
    OvsE_HM[oneCTinteractions]=0
    
    OvsE_HMdf=pd.DataFrame(np.array(OvsE_HM).reshape(-1, len(cell_types)))
    OvsE_HMdf.columns=cell_types
    OvsE_HMdf.index=cell_types
    return OvsE_HMdf

#%%

def OvsE_coloc_test_adjPval(observedColocProbs, expectedColocProbs, testDistribution_df, cell_types,
                    oneCTinteractions, p=0.05, MTcorrection='fdr_bh', pseudocount=1e-10):
    """Observed vs Expected log2 ratios filtered by adjusted p-value from a per-pair background distribution.

    Parameters
    ----------
    observedColocProbs : pd.Series
        Observed cell type pair co-localization probabilities in a sample/condition.
    expectedColocProbs : pd.Series
        Expected cell type pair co-localization probabilities in the same sample/condition.
    testDistribution_df : pd.DataFrame
        Background distribution of O/E ratios: rows are bootstrap iterations, columns are cell type
        pairs (as returned by ``nichesphere.tl.get_PIC_BG_OEratios_DF``).
    cell_types : list
        List of cell types in the same order as ``observedColocProbs``.
    oneCTinteractions : list
        List of same-cell-type interactions (``cellType-cellType``) to exclude from scoring.
    p : float, default 0.05
        Adjusted p-value threshold; pairs above this are set to 0.
    MTcorrection : str, default 'fdr_bh'
        Multiple-testing correction method passed to ``statsmodels.multipletests``.
    pseudocount : float, default 1e-10
        Small value added to numerator and denominator before computing O/E ratios to avoid
        division by zero or log(0).

    Returns
    -------
    OvsE_HMdf : pd.DataFrame
        Cell types × cell types matrix of log2(O/E) scores; non-significant and
        same-cell-type values are set to 0.
    statsDF : pd.DataFrame
        Per-pair statistics with columns ``statistic`` (log2 O/E), ``pvalue``, and
        ``adjusted_pvalue``.
    """
    OvsE = (observedColocProbs + pseudocount) / (expectedColocProbs + pseudocount)
    OvsE_HM = np.log2(OvsE)

    pvals = pd.Series([
        scipy.stats.percentileofscore(np.log2(testDistribution_df[x] + pseudocount),
                                      OvsE_HM[x], kind='weak') / 100
        for x in OvsE_HM.index
    ])
    pvals[pvals > 0.5] = 1 - pvals[pvals > 0.5]
    pvals = pvals * 2
    pvals_corr = multipletests(pvals, alpha=0.05, method=MTcorrection,
                               maxiter=1, is_sorted=False, returnsorted=False)[1]

    OvsE_HM[pvals_corr > p] = 0
    OvsE_HM[oneCTinteractions] = 0

    OvsE_HMdf = pd.DataFrame(np.array(OvsE_HM).reshape(-1, len(cell_types)))
    OvsE_HMdf.columns = cell_types
    OvsE_HMdf.index = cell_types

    statsDF = pd.DataFrame({
        'statistic': list(OvsE_HM),
        'pvalue': list(pvals),
        'adjusted_pvalue': list(pvals_corr)
    })
    statsDF.index = observedColocProbs.index

    return OvsE_HMdf, statsDF
#%%



def colocNW(x_diff,adj, cell_group, group=None, group_cmap='tab20', ncols=20, clist=None,
            nodeSize=None, legend_ax=[0.7, 0.05, 0.15, 0.2], layout='neato', lab_spacing=9, thr=0, alpha=1, fsize=(8,8), pos=None,
            edge_scale=1):
    """ (Differential) co-localization network

    Parameters
    ----------
    xdiff : pd.DataFrame
        cell types x cell types data frame of significant
        scores for each cell cell interaction
    adj : pd.DataFrame
        cell types x cell types adjacency matrix (calculated from the cell cell
        interaction scores)
    cell_group : dict
        dictionary with niche names as keys and lists of their corresponding cell types as values
    group : list (default: None)
        list of nodes whose interaction will be highlighted (edges with neither
        end in the group are drawn gray)
    group_cmap : str (default: 'tab20')
        name of the color map from which the niche colors will be taken
    ncols : int (default: 20)
        number of colors for the group_cmap
    clist : list (default: None)
        alternatively , one can input a list of niche colors
    nodeSize : str (default: None)
        value that will define the size of the nodes. Options are 'betweeness',
        'pagerank' , 'signed_betweeness', 'signed_pagerank' (network statistics;
        the 'signed_*' options size nodes by |log2((pos+eps)/(neg+eps))|,
        matching nichesphere.tl.compute_network_stats)
    legend_ax : list (default: [0.7, 0.05, 0.15, 0.2])
        legend position in the form [x0, y0, width, height]
    layout : str (default: 'neato')
        name of the layout to be used when ``pos`` is not given. Options are
        'neato', 'dot', 'kamada_kawai', 'spring', 'spectral', 'circular',
        'force_atlas2', 'fruchterman_reingold' and 'random'
    lab_spacing : int (default: 9)
        spacing between labels and nodes
    thr : float (default: 0)
        edge weights absolute value must be above this value for the edge to be shown
    alpha : float (default: 1)
        edge transparency (from 0 to 1)
    fsize : tuple
        figure size in the form (x,y)
    pos : dict
        dictionary containing the calculated 2D positions (x, y coordinates)
        for every node. When given it is used as is and ``layout`` is ignored.
    edge_scale : float
        factor to scale the edge width

    Returns
    -------
    gCol : nx.Graph
        Graph object with cell cell interaction scores as weights
    Network plot
    """
    cmap3, cmap4, mymap, graycmp = _utils.diff_edge_cmaps(alpha)

    #cell groups cmap
    if clist is None:
        cmap = plt.colormaps[group_cmap].resampled(ncols)
        cgroup_cmap = [mcolors.rgb2hex(cmap(i)[:3]) for i in range(cmap.N)]
    else:
        cgroup_cmap = clist

    gCol = nx.from_pandas_adjacency(adj, create_using=nx.Graph)

    ## Edge thickness
    for u, v in gCol.edges:
        gCol[u][v]['weight'] = np.abs(x_diff.loc[u, v])

    ## Node colors: each node takes the color of its niche (in dict key order)
    node_to_color = {}
    for i, members in enumerate(cell_group.values()):
        for node in members:
            node_to_color[node] = cgroup_cmap[i]
    color_group = pd.Series([node_to_color.get(node, '#cccccc') for node in gCol.nodes],
                            index=list(gCol.nodes))

    if pos is None:
        pos = _utils.graph_layout(gCol, layout)

    ## Label positions
    pos_attrs = {node: (coords[0], coords[1] + lab_spacing) for node, coords in pos.items()}

    gCol.remove_edges_from(
        [(a, b) for a, b, attrs in gCol.edges(data=True) if np.abs(attrs["weight"]) <= thr]
    )

    ## Edge colors based on diff coloc (gray: outside the highlighted group)
    edges, edge_colors = _utils.edge_groups(
        gCol, [x_diff.loc[u, v] for u, v in gCol.edges], group
    )
    inter = np.array([gCol[u][v]['weight'] for u, v in edges], dtype=float)
    vmax = inter.max() if inter.size else 1.0

    # network plot
    f,ax1 = plt.subplots(1,1,figsize=fsize,dpi=100)
    #nodes
    sizes = _utils.node_sizes(gCol, nodeSize, x_diff)
    if sizes is None:
        nx.draw_networkx_nodes(gCol, pos, node_color=color_group, ax=ax1)
    else:
        nx.draw_networkx_nodes(gCol, pos, node_size=sizes, node_color=color_group, ax=ax1)

    #edges
    styles = [('lightblue', cmap3), ('orange', cmap4)]
    if group is not None:
        styles.insert(0, ('lightgray', graycmp))
    for color, edge_cmap in styles:
        mask = edge_colors == color
        if not mask.any():
            continue
        nx.draw_networkx_edges(gCol, pos=pos, edge_color=inter[mask],
            connectionstyle="arc3,rad=0.15", arrowstyle='<->',
            width=inter[mask]*edge_scale, ax=ax1,
            edgelist=[e for e, m in zip(edges, mask) if m],
            edge_cmap=edge_cmap, edge_vmin=-1*vmax, edge_vmax=vmax)
    nx.draw_networkx_labels(gCol,pos_attrs, font_size=12, font_weight='bold', clip_on=False,ax=ax1)

    #color bar
    sm = plt.cm.ScalarMappable(cmap=mymap)
    sm._A = []
    sm.set_clim(-1*vmax, vmax)

    cax = ax1.inset_axes(legend_ax)
    cax.set_xticks([])
    cax.set_yticks([])

    cax.axis('off')
    x=plt.colorbar(sm, ax=cax, fraction=0.2)
    x.set_label('diffColoc. score', rotation=270, labelpad=15, size=10, weight='normal')
    x.set_alpha(alpha)

    #assign cell cell interaction scores as edge weights
    for u, v in gCol.edges:
        gCol[u][v]['weight'] = x_diff.loc[u, v]

    gCol.remove_edges_from(
        [(a, b) for a, b, attrs in gCol.edges(data=True) if np.abs(attrs["weight"]) <= thr]
    )
    return gCol

# %%
