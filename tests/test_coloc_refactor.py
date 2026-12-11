"""Tests for the coloc refactor: ColocProbs as a DataFrame, the sparse
neighbourhood methods, the precomputed-graph method, the reshapeColoc
compatibility path, diffColoc_test sample matching and the spatial plots.
"""
import copy
import pickle
import warnings

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd
import pytest
import scipy
import scipy.sparse as sp
from sklearn.neighbors import NearestNeighbors

import nichesphere.coloc as coloc

anndata = pytest.importorskip("anndata")

CELL_TYPES = ["CM", "Fib", "T-cell", "EC"]  # one name contains the pair separator

PANDAS_3 = int(pd.__version__.split(".")[0]) >= 3


@pytest.fixture(autouse=True)
def _allow_pandas3_strings():
    """pandas 3 stores text as string arrays, which anndata < 0.13 only writes
    when opted in. No-op on pandas 2."""
    if PANDAS_3 and hasattr(anndata.settings, "allow_write_nullable_strings"):
        with anndata.settings.override(allow_write_nullable_strings=True):
            yield
    else:
        yield


def assert_same_table(left, right):
    """Equal values and labels; label dtype flavours may differ after a
    write/read round trip (pandas 3 string dtypes)."""
    pd.testing.assert_frame_equal(pd.DataFrame(left), pd.DataFrame(right),
                                  check_index_type=False, check_column_type=False)


# ─────────────────────────────────────────────────────────────────────────────
# Reference implementations: the per-cell loops the sparse code replaced
# ─────────────────────────────────────────────────────────────────────────────

def _loop_knn(coords, labels, categories, k):
    pos = {c: i for i, c in enumerate(categories)}
    lab = np.array([pos[l] for l in labels])
    nbrs = NearestNeighbors(n_neighbors=k + 1, algorithm="ball_tree").fit(coords)
    _, idx = nbrs.kneighbors(coords)
    mat = np.zeros((len(categories),) * 2)
    for i, neighbors in enumerate(idx):
        for nb in neighbors[1:]:
            mat[lab[i], lab[nb]] += 1
    return mat / mat.sum()


def _loop_radius(coords, labels, categories, radius):
    pos = {c: i for i, c in enumerate(categories)}
    lab = np.array([pos[l] for l in labels])
    nbrs = NearestNeighbors(radius=radius, algorithm="kd_tree").fit(coords)
    idx = nbrs.radius_neighbors(coords, return_distance=False)
    mat = np.zeros((len(categories),) * 2)
    for i, neighbors in enumerate(idx):
        for nb in neighbors:
            if i != nb:
                mat[lab[i], lab[nb]] += 1
    mat = (mat + mat.T) / 2
    return mat / mat.sum()


def _flatten(mat, categories):
    return {f"{a}-{b}": mat[i, j] for i, a in enumerate(categories)
            for j, b in enumerate(categories)}


# ─────────────────────────────────────────────────────────────────────────────
# Fixtures
# ─────────────────────────────────────────────────────────────────────────────

@pytest.fixture
def props():
    rng = np.random.default_rng(0)
    n = 90
    return pd.DataFrame(
        rng.dirichlet(np.ones(len(CELL_TYPES)), n),
        columns=CELL_TYPES, index=[f"spot{i}" for i in range(n)],
    )


@pytest.fixture
def samples(props):
    labels = (["s_b"] * 30) + (["s_a"] * 30) + (["s_c"] * 30)
    return pd.Series(labels, index=props.index)


@pytest.fixture
def cp(props, samples):
    return coloc.getColocProbs(props, spotSamples=samples)


@pytest.fixture
def sc_adata():
    rng = np.random.default_rng(11)
    n = 400
    obs = pd.DataFrame(
        {
            "ct": pd.Categorical(rng.choice(CELL_TYPES, n), categories=CELL_TYPES),
            "slide": np.repeat(["s1", "s2"], n // 2),
            "condition": np.repeat(["ctrl", "exp"], n // 2),
        },
        index=[f"cell{i}" for i in range(n)],
    )
    adata = anndata.AnnData(np.zeros((n, 1)), obs=obs)
    adata.obsm["spatial"] = rng.uniform(0, 200, size=(n, 2))
    return adata


@pytest.fixture
def visium_adata(props, samples):
    adata = anndata.AnnData(
        np.zeros((len(props), 1)),
        obs=pd.DataFrame({
            "patient": samples.values,
            "condition": samples.map({"s_a": "ctrl", "s_b": "exp", "s_c": "ctrl"}).values,
        }, index=props.index),
    )
    adata.obsm["ct_props"] = props
    adata.obsm["spatial"] = np.random.default_rng(1).uniform(0, 10, (len(props), 2))
    return adata


# ─────────────────────────────────────────────────────────────────────────────
# ColocProbs is a real DataFrame
# ─────────────────────────────────────────────────────────────────────────────

class TestColocProbsIsDataFrame:
    def test_isinstance(self, cp):
        assert isinstance(cp, pd.DataFrame)
        assert isinstance(cp, coloc.ColocProbs)

    def test_arithmetic_and_ufuncs(self, cp):
        # These raised TypeError when ColocProbs only wrapped a DataFrame.
        doubled = cp * 2
        assert np.allclose(doubled.to_numpy(), cp.to_numpy() * 2)
        normalized = cp.div(cp.sum(axis=1), axis=0)
        assert np.allclose(normalized.sum(axis=1), 1.0)
        ratio = cp.sum(axis=1).to_numpy()[:, None] / cp
        assert ratio.shape == cp.shape
        assert np.log2(cp).shape == cp.shape

    def test_derived_tables_are_plain_dataframes(self, cp):
        # Derived tables must not drag the per-spot data along.
        for derived in (cp * 2, cp.iloc[:2], cp[["CM-Fib"]], cp.T, pd.concat([cp, cp])):
            assert type(derived) is pd.DataFrame
            assert not hasattr(derived, "_cp_props")

    def test_pair_sample_is_plain_dataframe_with_same_values(self, cp):
        ps = cp.pair_sample
        assert type(ps) is pd.DataFrame
        pd.testing.assert_frame_equal(ps, pd.DataFrame(cp))

    def test_copy_keeps_joint(self, cp):
        for clone in (cp.copy(), copy.copy(cp), copy.deepcopy(cp)):
            assert isinstance(clone, coloc.ColocProbs)
            assert np.isclose(clone.joint(["CM", "Fib"], sample="s_a"),
                              cp.joint(["CM", "Fib"], sample="s_a"))

    def test_copy_is_independent(self, cp):
        clone = cp.copy()
        clone.iloc[0, 0] = -1.0
        assert cp.iloc[0, 0] != -1.0

    def test_pickle_roundtrip_keeps_joint(self, cp):
        cp.joint(["CM", "EC", "EC"])  # populate the cache
        restored = pickle.loads(pickle.dumps(cp))
        assert isinstance(restored, coloc.ColocProbs)
        pd.testing.assert_frame_equal(pd.DataFrame(restored), pd.DataFrame(cp))
        assert np.isclose(restored.joint(["CM", "EC", "EC"], sample="s_c"),
                          cp.joint(["CM", "EC", "EC"], sample="s_c"))

    def test_joint_series_follows_table_rows(self, cp):
        series = cp.joint(["CM", "Fib"])
        assert list(series.index) == list(cp.index)
        assert np.allclose(series.to_numpy(), cp["CM-Fib"].to_numpy())

    def test_joint_unknown_sample_is_nan(self, cp):
        assert np.isnan(cp.joint(["CM", "Fib"], sample="nope"))

    def test_joint_categorical_samples_with_unused_categories(self, props, samples):
        cats = pd.Series(pd.Categorical(samples, categories=["s_a", "s_b", "s_c", "unused"]),
                         index=samples.index)
        with warnings.catch_warnings():
            warnings.simplefilter("error")  # no pandas observed= FutureWarning
            result = coloc.getColocProbs(props, spotSamples=cats)
        assert list(result.index) == ["s_a", "s_b", "s_c"]
        assert set(result.joint(["CM", "EC"]).index) == {"s_a", "s_b", "s_c"}

    def test_mixed_type_sample_labels(self, props):
        # 1 < "b" raises TypeError; main ordered numbers first, then text.
        labels = pd.Series(([2] * 30) + (["b"] * 30) + ([1] * 30), index=props.index)
        result = coloc.getColocProbs(props, spotSamples=labels)
        assert list(result.index) == [1, 2, "b"]
        assert np.isclose(result.joint(["CM", "EC"], sample=1), result.loc[1, "CM-EC"])

    def test_numeric_sample_labels_keep_dtype(self, props):
        labels = pd.Series(np.repeat([3, 1, 2], 30), index=props.index)
        result = coloc.getColocProbs(props, spotSamples=labels)
        assert list(result.index) == [1, 2, 3]
        assert result.index.dtype.kind == "i"

    def test_cell_types_property(self, cp, sc_adata):
        assert cp.cell_types == CELL_TYPES
        knn = coloc.getColocProbs(sc_adata, method="knn", cluster_col="ct")
        assert knn.cell_types == []


# ─────────────────────────────────────────────────────────────────────────────
# Sparse knn / radius == the old per-cell loops
# ─────────────────────────────────────────────────────────────────────────────

class TestSparseNeighbourhoods:
    @pytest.mark.parametrize("k", [1, 5, 12])
    def test_knn_matches_loop(self, sc_adata, k):
        result = coloc.getColocProbs(sc_adata, method="knn", cluster_col="ct",
                                     sample_key="slide", k=k)
        for s in ("s1", "s2"):
            sub = sc_adata[sc_adata.obs.slide == s]
            ref = _flatten(_loop_knn(sub.obsm["spatial"], sub.obs.ct.values,
                                     CELL_TYPES, k), CELL_TYPES)
            for pair, val in ref.items():
                assert result.loc[s, pair] == pytest.approx(val, abs=1e-12)

    @pytest.mark.parametrize("radius", [5.0, 15.0, 40.0])
    def test_radius_matches_loop(self, sc_adata, radius):
        result = coloc.getColocProbs(sc_adata, method="radius", cluster_col="ct",
                                     sample_key="slide", radius=radius)
        for s in ("s1", "s2"):
            sub = sc_adata[sc_adata.obs.slide == s]
            ref = _flatten(_loop_radius(sub.obsm["spatial"], sub.obs.ct.values,
                                        CELL_TYPES, radius), CELL_TYPES)
            for pair, val in ref.items():
                assert result.loc[s, pair] == pytest.approx(val, abs=1e-12)

    def test_wrappers_match_loops(self, sc_adata):
        knn = coloc.compute_sc_spatial_knn_coloc_matrix(sc_adata, "ct", k=4)
        assert np.allclose(knn.to_numpy(),
                           _loop_knn(sc_adata.obsm["spatial"], sc_adata.obs.ct.values,
                                     CELL_TYPES, 4))
        rad = coloc.compute_sc_spatial_radius_coloc_matrix(sc_adata, "ct", radius=20)
        assert np.allclose(rad.to_numpy(),
                           _loop_radius(sc_adata.obsm["spatial"], sc_adata.obs.ct.values,
                                        CELL_TYPES, 20))
        assert np.allclose(rad.to_numpy(), rad.to_numpy().T)  # radius: symmetric

    def test_n_jobs_gives_same_result(self, sc_adata):
        a = coloc.getColocProbs(sc_adata, method="knn", cluster_col="ct", k=6)
        b = coloc.getColocProbs(sc_adata, method="knn", cluster_col="ct", k=6, n_jobs=2)
        pd.testing.assert_frame_equal(pd.DataFrame(a), pd.DataFrame(b))
        assert sc_adata.uns["coloc_params"]["method"] == "knn"

    def test_unlabeled_cells_are_ignored(self, sc_adata):
        # Used to raise KeyError (NaN not in the label lookup).
        labels = sc_adata.obs.ct.copy()
        labels.iloc[:10] = np.nan
        sc_adata.obs["ct"] = labels
        result = coloc.getColocProbs(sc_adata, method="radius", cluster_col="ct",
                                     radius=30)
        keep = sc_adata[~sc_adata.obs.ct.isna()]
        ref_counts = np.zeros((len(CELL_TYPES),) * 2)
        nn = NearestNeighbors(radius=30, algorithm="kd_tree").fit(sc_adata.obsm["spatial"])
        idx = nn.radius_neighbors(sc_adata.obsm["spatial"], return_distance=False)
        lab = sc_adata.obs.ct.cat.codes.to_numpy()
        for i, nbs in enumerate(idx):
            for nb in nbs:
                if i != nb and lab[i] >= 0 and lab[nb] >= 0:
                    ref_counts[lab[i], lab[nb]] += 1
        ref = (ref_counts + ref_counts.T) / 2
        ref = ref / ref.sum()
        assert len(keep) == len(sc_adata) - 10
        assert np.allclose(result.loc["all"].to_numpy(), ref.ravel())

    def test_unlabeled_samples_are_dropped_with_warning(self, sc_adata):
        slides = sc_adata.obs.slide.astype(object).copy()
        slides.iloc[:5] = np.nan
        sc_adata.obs["slide"] = slides
        with pytest.warns(UserWarning, match="no sample label"):
            result = coloc.getColocProbs(sc_adata, method="knn", cluster_col="ct",
                                         sample_key="slide")
        assert list(result.index) == ["s1", "s2"]  # no NaN row

    def test_non_categorical_labels(self, sc_adata):
        sc_adata.obs["ct_str"] = sc_adata.obs.ct.astype(str)
        result = coloc.getColocProbs(sc_adata, method="knn", cluster_col="ct_str")
        assert np.isclose(result.sum(axis=1).iloc[0], 1.0)

    def test_hyphenated_cell_type_pairs(self, sc_adata):
        result = coloc.getColocProbs(sc_adata, method="knn", cluster_col="ct")
        assert "T-cell-T-cell" in result.columns
        assert "CM-T-cell" in result.columns

    def test_tiny_sample_is_nan_with_warning(self, sc_adata):
        sc_adata.obs["slide"] = ["tiny"] * 3 + ["big"] * (sc_adata.n_obs - 3)
        with pytest.warns(UserWarning, match="not enough"):
            result = coloc.getColocProbs(sc_adata, method="knn", cluster_col="ct",
                                         sample_key="slide", k=5)
        assert result.loc["tiny"].isna().all()
        assert np.isclose(result.loc["big"].sum(), 1.0)


# ─────────────────────────────────────────────────────────────────────────────
# method="graph" (precomputed neighbour graph in .obsp)
# ─────────────────────────────────────────────────────────────────────────────

class TestGraphMethod:
    def test_graph_equals_radius_on_radius_graph(self, sc_adata):
        nn = NearestNeighbors(radius=25.0).fit(sc_adata.obsm["spatial"])
        graph = nn.radius_neighbors_graph(sc_adata.obsm["spatial"], mode="connectivity")
        sc_adata.obsp["spatial_connectivities"] = graph  # contains self loops
        via_graph = coloc.getColocProbs(sc_adata, method="graph", cluster_col="ct",
                                        sample_key="slide")
        assert sc_adata.uns["coloc_params"]["method"] == "graph"
        assert sc_adata.uns["coloc_params"]["obsp_key"] == "spatial_connectivities"
        via_radius = coloc.getColocProbs(sc_adata, method="radius", cluster_col="ct",
                                         sample_key="slide", radius=25.0, store=False)
        # The graph spans both slides (they overlap in space); getColocProbs
        # keeps only within-sample edges and ignores self loops, so it matches
        # the per-sample radius search. The radius graph is symmetric, so the
        # radius method's symmetrization changes nothing.
        assert np.allclose(via_graph.to_numpy(), via_radius.to_numpy())

    def test_cross_sample_edges_dropped(self, sc_adata):
        n = sc_adata.n_obs
        # Only edges between the two slides: nothing left within a sample.
        rows = np.arange(n // 2)
        graph = sp.coo_matrix((np.ones(n // 2), (rows, rows + n // 2)), shape=(n, n))
        sc_adata.obsp["g"] = graph.tocsr()
        result = coloc.getColocProbs(sc_adata, method="graph", cluster_col="ct",
                                     sample_key="slide", obsp_key="g")
        assert result.isna().all().all()

    def test_weights_are_summed(self):
        obs = pd.DataFrame({"ct": pd.Categorical(["A", "B", "A"])},
                           index=["c0", "c1", "c2"])
        adata = anndata.AnnData(np.zeros((3, 1)), obs=obs)
        adata.obsp["w"] = sp.csr_matrix(np.array([[5.0, 1.0, 0.0],
                                                  [1.0, 0.0, 3.0],
                                                  [0.0, 3.0, 0.0]]))
        result = coloc.getColocProbs(adata, method="graph", cluster_col="ct",
                                     obsp_key="w")
        # self loop (5.0) ignored; A-B: 1 + 3 = 4, B-A: 1 + 3 = 4; total 8
        assert result.loc["all", "A-B"] == pytest.approx(0.5)
        assert result.loc["all", "B-A"] == pytest.approx(0.5)
        assert result.loc["all", "A-A"] == 0.0

    def test_missing_obsp_key(self, sc_adata):
        with pytest.raises(KeyError, match="squidpy"):
            coloc.getColocProbs(sc_adata, method="graph", cluster_col="ct")

    def test_requires_scverse_and_cluster_col(self, props, sc_adata):
        with pytest.raises(ValueError, match="AnnData"):
            coloc.getColocProbs(props, method="graph")
        with pytest.raises(ValueError, match="cluster_col"):
            coloc.getColocProbs(sc_adata, method="graph")


# ─────────────────────────────────────────────────────────────────────────────
# Storage in .uns survives h5ad / zarr
# ─────────────────────────────────────────────────────────────────────────────

class TestUnsStorage:
    @pytest.mark.parametrize("method", ["proportions", "knn", "radius"])
    def test_h5ad_roundtrip(self, tmp_path, visium_adata, method):
        visium_adata.obs["ct"] = pd.Categorical(
            visium_adata.obsm["ct_props"].idxmax(axis=1)
        )
        kwargs = {"cluster_col": "ct"} if method != "proportions" else {}
        result = coloc.getColocProbs(visium_adata, method=method, sample_key="patient",
                                     radius=3.0, **kwargs)
        path = tmp_path / "x.h5ad"
        visium_adata.write_h5ad(path)
        back = anndata.read_h5ad(path)
        assert_same_table(back.uns["coloc"], result)
        rebuilt = coloc.ColocProbs.from_anndata(back)
        assert_same_table(rebuilt, result)
        if method == "proportions":
            assert np.isclose(rebuilt.joint(["CM", "Fib", "EC"], sample="s_a"),
                              result.joint(["CM", "Fib", "EC"], sample="s_a"))

    def test_zarr_roundtrip(self, tmp_path, visium_adata):
        pytest.importorskip("zarr")
        coloc.getColocProbs(visium_adata)  # params with None values
        path = tmp_path / "x.zarr"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            visium_adata.write_zarr(path)
        back = anndata.read_zarr(path)
        assert back.uns["coloc_params"]["sample_key"] is None

    def test_uns_table_independent_of_returned_object(self, visium_adata):
        result = coloc.getColocProbs(visium_adata, sample_key="patient")
        result.iloc[0, 0] = -5.0
        assert visium_adata.uns["coloc"].iloc[0, 0] != -5.0


# ─────────────────────────────────────────────────────────────────────────────
# complete=0 and reshapeColoc
# ─────────────────────────────────────────────────────────────────────────────

class TestCompleteAndReshape:
    def test_complete0_rows_sum_to_one_by_default(self, props, samples):
        half = coloc.getColocProbs(props, spotSamples=samples, complete=0)
        n = len(CELL_TYPES)
        assert half.shape[1] == n * (n + 1) // 2
        assert np.allclose(half.sum(axis=1), 1.0)

    def test_complete0_knn_pools_both_directions(self, sc_adata):
        full = coloc.getColocProbs(sc_adata, method="knn", cluster_col="ct",
                                   sample_key="slide", k=4, store=False)
        half = coloc.getColocProbs(sc_adata, method="knn", cluster_col="ct",
                                   sample_key="slide", k=4, complete=0, store=False)
        # kNN is asymmetric: keeping only A->B (doubled) broke the sum to 1.
        assert not np.allclose(full["CM-Fib"], full["Fib-CM"])
        assert np.allclose(half.sum(axis=1), 1.0)
        assert np.allclose(half["CM-Fib"], full["CM-Fib"] + full["Fib-CM"])
        assert np.allclose(half["CM-CM"], full["CM-CM"])

    def test_complete0_unchanged_for_symmetric_methods(self, sc_adata):
        full = coloc.getColocProbs(sc_adata, method="radius", cluster_col="ct",
                                   radius=20, store=False)
        half = coloc.getColocProbs(sc_adata, method="radius", cluster_col="ct",
                                   radius=20, complete=0, store=False)
        assert np.allclose(half["CM-Fib"], 2 * full["CM-Fib"])

    def test_shim_complete0_on_knn_table(self, sc_adata):
        full = coloc.getColocProbs(sc_adata, method="knn", cluster_col="ct", store=False)
        half = coloc.getColocProbs(sc_adata, method="knn", cluster_col="ct",
                                   complete=0, store=False)
        with pytest.warns(FutureWarning):
            out = coloc.reshapeColoc(full, oneCTinteractions=[f"{c}-{c}" for c in CELL_TYPES],
                                     complete=0)
        assert_same_table(out, half)

    def test_complete0_matches_reshape_of_stacked_matrices(self, props, samples):
        stacked = []
        for s, grp in props.groupby(samples):
            m = coloc._coloc_proportions(grp)
            m["sample"] = s
            stacked.append(m)
        oneCT = pd.Index(CELL_TYPES) + "-" + pd.Index(CELL_TYPES)  # an Index, as tutorials build it
        ref = coloc.reshapeColoc(pd.concat(stacked), oneCTinteractions=oneCT, complete=0)
        half = coloc.getColocProbs(props, spotSamples=samples, complete=0)
        pd.testing.assert_frame_equal(pd.DataFrame(half), ref)

    def test_reshape_accepts_index_oneCT(self, props):
        # `if oneCTinteractions:` raised "truth value of an Index is ambiguous".
        m = coloc._coloc_proportions(props)
        mat = m.to_numpy()
        m["sample"] = "x"
        out = coloc.reshapeColoc(m, oneCTinteractions=pd.Index(["CM-CM"]), complete=0)
        expected = {}
        for i, a in enumerate(CELL_TYPES):
            for j in range(i, len(CELL_TYPES)):
                pair = f"{a}-{CELL_TYPES[j]}"
                expected[pair] = mat[i, j] * (1 if pair == "CM-CM" else 2)
        assert list(out.columns) == list(expected)
        assert np.allclose(out.loc["x"].to_numpy(), list(expected.values()))

    def test_reshape_with_named_index(self, props):
        m = coloc._coloc_proportions(props)
        m.index.name = "cell_type"  # broke reset_index().rename({"index": ...})
        m["sample"] = "x"
        out = coloc.reshapeColoc(m, complete=1)
        assert out.shape == (1, len(CELL_TYPES) ** 2)

    def test_single_matrix_without_sample_column_is_rejected(self, props):
        # Used to be mistaken for a finished pairs table and returned unchanged.
        m = coloc._coloc_proportions(props)
        with pytest.raises(ValueError, match="'sample' column"):
            coloc.reshapeColoc(m)

    def test_pairs_table_read_back_still_shimmed(self, cp):
        plain = pd.DataFrame(cp).copy()  # e.g. adata.uns['coloc'] after reading
        with pytest.warns(FutureWarning):
            out = coloc.reshapeColoc(plain)
        assert_same_table(out, cp)

    def test_old_pipeline_still_works_with_warning(self, cp):
        with pytest.warns(FutureWarning, match="already cell type pairs x samples"):
            out = coloc.reshapeColoc(cp, complete=1)
        assert type(out) is pd.DataFrame
        pd.testing.assert_frame_equal(out, pd.DataFrame(cp))

    def test_old_pipeline_complete0(self, cp, props, samples):
        oneCT = [f"{c}-{c}" for c in CELL_TYPES]
        with pytest.warns(FutureWarning):
            out = coloc.reshapeColoc(cp, oneCTinteractions=oneCT, complete=0)
        expected = coloc.getColocProbs(props, spotSamples=samples, complete=0)
        pd.testing.assert_frame_equal(out, pd.DataFrame(expected))

    def test_shim_on_already_half_table(self, props, samples):
        half = coloc.getColocProbs(props, spotSamples=samples, complete=0)
        with pytest.warns(FutureWarning):
            out = coloc.reshapeColoc(half, complete=0)
        pd.testing.assert_frame_equal(out, pd.DataFrame(half))


# ─────────────────────────────────────────────────────────────────────────────
# diffColoc_test
# ─────────────────────────────────────────────────────────────────────────────

def _old_diffColoc(table, sampleTypes, exp, ctrl):
    """The previous per-column, positional implementation."""
    pv = [scipy.stats.ranksums(table.loc[table.index[sampleTypes.sampleType == exp], c],
                               table.loc[table.index[sampleTypes.sampleType == ctrl], c]).pvalue
          for c in table.columns]
    st = [scipy.stats.ranksums(table.loc[table.index[sampleTypes.sampleType == exp], c],
                               table.loc[table.index[sampleTypes.sampleType == ctrl], c]).statistic
          for c in table.columns]
    return np.array(st, dtype=float), np.array(pv, dtype=float)


@pytest.fixture
def six_samples():
    rng = np.random.default_rng(5)
    pairs = [f"{a}-{b}" for a in CELL_TYPES for b in CELL_TYPES]
    names = ["c1", "c2", "c3", "e1", "e2", "e3"]
    table = pd.DataFrame(rng.dirichlet(np.ones(len(pairs)), 6), index=names, columns=pairs)
    table.iloc[3:, :3] += 0.5  # an effect in the first pairs
    types = pd.DataFrame({"sample": names, "sampleType": ["ctrl"] * 3 + ["exp"] * 3},
                         index=names)
    return table, types


class TestDiffColoc:
    def test_matches_previous_implementation_when_aligned(self, six_samples):
        table, types = six_samples
        res = coloc.diffColoc_test(table, types, "exp", "ctrl")
        st, pv = _old_diffColoc(table, types, "exp", "ctrl")
        assert np.allclose(res["statistic"].to_numpy(), st)
        assert np.allclose(res["p-value"].to_numpy(), pv)
        assert list(res.columns) == ["pairs", "statistic", "p-value"]
        assert list(res.index) == list(table.columns)
        assert res["statistic"].dtype == float

    def test_sample_order_does_not_matter(self, six_samples):
        table, types = six_samples
        shuffled = types.iloc[[4, 0, 5, 2, 1, 3]]
        a = coloc.diffColoc_test(table, types, "exp", "ctrl")
        b = coloc.diffColoc_test(table, shuffled, "exp", "ctrl")
        pd.testing.assert_frame_equal(a, b)
        # The positional code silently mixed up the conditions here.
        st_old, _ = _old_diffColoc(table, shuffled, "exp", "ctrl")
        assert not np.allclose(st_old, a["statistic"].to_numpy())

    def test_extra_samples_in_sampleTypes(self, six_samples):
        table, types = six_samples
        extra = pd.concat([types, pd.DataFrame({"sample": ["z"], "sampleType": ["exp"]},
                                               index=["z"])])
        pd.testing.assert_frame_equal(coloc.diffColoc_test(table, extra, "exp", "ctrl"),
                                      coloc.diffColoc_test(table, types, "exp", "ctrl"))

    def test_positional_fallback_without_sample_column(self, six_samples):
        table, types = six_samples
        pos = types[["sampleType"]].reset_index(drop=True)
        pd.testing.assert_frame_equal(coloc.diffColoc_test(table, pos, "exp", "ctrl"),
                                      coloc.diffColoc_test(table, types, "exp", "ctrl"))
        with pytest.raises(ValueError, match="rows"):
            coloc.diffColoc_test(table, pos.iloc[:4], "exp", "ctrl")

    def test_unmatched_names_fall_back_to_order_with_warning(self, six_samples):
        table, types = six_samples
        renamed = types.assign(sample=[f"x{i}" for i in range(6)])
        with pytest.warns(UserWarning, match="row order"):
            res = coloc.diffColoc_test(table, renamed, "exp", "ctrl")
        pd.testing.assert_frame_equal(res, coloc.diffColoc_test(table, types, "exp", "ctrl"))

    def test_conflicting_sample_types_raise(self, six_samples):
        table, types = six_samples
        bad = pd.concat([types, pd.DataFrame({"sample": ["c1"], "sampleType": ["exp"]})])
        with pytest.raises(ValueError, match="more than one"):
            coloc.diffColoc_test(table, bad, "exp", "ctrl")

    def test_missing_condition_raises(self, six_samples):
        table, types = six_samples
        with pytest.raises(ValueError, match="no sample"):
            coloc.diffColoc_test(table, types, "exp", "nope")

    def test_accepts_colocprobs(self, cp):
        types = pd.DataFrame({"sample": ["s_a", "s_b", "s_c"],
                              "sampleType": ["x", "y", "x"]})
        res = coloc.diffColoc_test(cp, types, "y", "x")
        assert len(res) == cp.shape[1]

    def test_anndata_mode(self, tmp_path, visium_adata):
        coloc.getColocProbs(visium_adata, sample_key="patient")
        res = coloc.diffColoc_test(visium_adata, exp_condition="exp",
                                   ctrl_condition="ctrl", condition_key="condition")
        types = pd.DataFrame({"sample": ["s_a", "s_b", "s_c"],
                              "sampleType": ["ctrl", "exp", "ctrl"]})
        pd.testing.assert_frame_equal(
            res, coloc.diffColoc_test(visium_adata.uns["coloc"], types, "exp", "ctrl")
        )
        assert "coloc_diff" in visium_adata.uns
        visium_adata.write_h5ad(tmp_path / "d.h5ad")  # stored result is writable
        back = anndata.read_h5ad(tmp_path / "d.h5ad")
        assert np.allclose(back.uns["coloc_diff"]["statistic"], res["statistic"])

    def test_anndata_mode_needs_condition(self, visium_adata):
        coloc.getColocProbs(visium_adata, sample_key="patient")
        with pytest.raises(ValueError, match="condition_key"):
            coloc.diffColoc_test(visium_adata, exp_condition="exp", ctrl_condition="ctrl")


# ─────────────────────────────────────────────────────────────────────────────
# Spatial plots: obsm input, alignment, no full copy
# ─────────────────────────────────────────────────────────────────────────────

@pytest.fixture
def captured(monkeypatch):
    calls = []
    monkeypatch.setattr(coloc.sc.pl, "spatial",
                        lambda adata, **kw: calls.append((adata, kw)))
    return calls


class TestSpatialPlots:
    def test_ct_plot_reads_obsm(self, visium_adata, captured):
        coloc.spatialCTPlot(visium_adata, save_name=None)
        tmp, kw = captured[0]
        expected = visium_adata.obsm["ct_props"].idxmax(axis=1)
        assert list(tmp.obs["maxCT"].astype(str)) == list(expected)
        assert list(tmp.obs["maxCT"].cat.categories) == CELL_TYPES
        assert kw["color"] == "maxCT"

    def test_plot_does_not_copy_expression_or_mutate_input(self, visium_adata, captured):
        obs_cols = list(visium_adata.obs.columns)
        coloc.spatialNichePlot(visium_adata, {"n1": ["CM", "Fib"], "n2": ["T-cell", "EC"]},
                               niche_colors=pd.Series({"n1": "red", "n2": "blue"}),
                               save_name=None)
        tmp, _ = captured[0]
        assert tmp.X is None  # expression matrix not copied
        assert list(visium_adata.obs.columns) == obs_cols
        assert "max_niche_colors" not in visium_adata.uns
        assert list(tmp.obs["max_niche"].cat.categories) == ["n1", "n2"]

    def test_niche_argmax(self, visium_adata, captured):
        niches = {"n1": ["CM", "Fib"], "n2": ["T-cell", "EC"]}
        coloc.spatialNichePlot(visium_adata, niches, save_name=None)
        tmp, _ = captured[0]
        p = visium_adata.obsm["ct_props"]
        expected = np.where(p[["CM", "Fib"]].sum(1) >= p[["T-cell", "EC"]].sum(1), "n1", "n2")
        assert list(tmp.obs["max_niche"].astype(str)) == list(expected)

    def test_full_table_with_subset_adata(self, visium_adata, captured):
        # A table covering every sample, aligned by spot id to one sample.
        sub = visium_adata[visium_adata.obs.patient == "s_c"]
        coloc.spatialSingleCTPlot(sub, "CM", CTprobs=visium_adata.obsm["ct_props"],
                                  save_name=None)
        tmp, _ = captured[0]
        assert np.allclose(tmp.obs["cell_to_plot"],
                           visium_adata.obsm["ct_props"].loc[sub.obs_names, "CM"])

    def test_reordered_table_is_aligned_by_id(self, visium_adata, captured):
        shuffled = visium_adata.obsm["ct_props"].iloc[::-1]
        coloc.spatialCTPlot(visium_adata, CTprobs=shuffled, save_name=None)
        tmp, _ = captured[0]
        expected = visium_adata.obsm["ct_props"].idxmax(axis=1)
        assert list(tmp.obs["maxCT"].astype(str)) == list(expected)

    def test_positional_fallback_and_mismatch(self, visium_adata, captured):
        renamed = visium_adata.obsm["ct_props"].set_axis(
            [f"other{i}" for i in range(visium_adata.n_obs)]
        )
        with pytest.warns(UserWarning, match="matching rows by order"):
            coloc.spatialSingleCTPlot(visium_adata, "EC", CTprobs=renamed, save_name=None)
        assert np.allclose(captured[0][0].obs["cell_to_plot"], renamed["EC"])
        with pytest.raises(ValueError, match="do not match"):
            coloc.spatialSingleCTPlot(visium_adata, "EC", CTprobs=renamed.iloc[:5],
                                      save_name=None)

    def test_cell_types_order_kept(self, visium_adata, captured):
        order = pd.Series(pd.Categorical(["EC"], categories=["EC", "T-cell", "Fib", "CM"]))
        coloc.spatialCTPlot(visium_adata, cell_types=order, save_name=None)
        assert list(captured[0][0].obs["maxCT"].cat.categories) == ["EC", "T-cell", "Fib", "CM"]

    def test_real_scanpy_render(self, visium_adata):
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots()
        coloc.spatialCTPlot(visium_adata, spot_size=0.5, save_name=None, ax=ax)
        coloc.spatialNichePlot(visium_adata, {"n1": ["CM"], "n2": ["Fib", "T-cell", "EC"]},
                               spot_size=0.5, save_name=None, ax=ax)
        coloc.spatialSingleCTPlot(visium_adata, "CM", spot_size=0.5, save_name=None, ax=ax)
        plt.close(fig)
