"""
NicheSphere test suite
======================
Tests cover core functions in nichesphere.coloc, nichesphere.tl,
nichesphere.comm, and nichesphere.niche_stats using small synthetic datasets
that require no external files.
"""

import numpy as np
import pandas as pd
import networkx as nx
import pytest

import nichesphere
import nichesphere.coloc as coloc
import nichesphere.tl as tl
import nichesphere.comm as comm
import nichesphere.niche_stats as niche_stats


# ─────────────────────────────────────────────────────────────────────────────
# Shared fixtures
# ─────────────────────────────────────────────────────────────────────────────

CELL_TYPES = ["CM", "Fib", "Mac", "EC"]
N_CTS = len(CELL_TYPES)
SAMPLES = ["ctrl_1", "ctrl_2", "ctrl_3", "exp_1", "exp_2", "exp_3"]
N_SPOTS = 20


@pytest.fixture
def ct_props():
    """Synthetic cell type proportion matrix (spots × cell types)."""
    rng = np.random.default_rng(42)
    props = rng.dirichlet(alpha=np.ones(N_CTS), size=N_SPOTS)
    spot_ids = [f"spot_{i}" for i in range(N_SPOTS)]
    return pd.DataFrame(props, index=spot_ids, columns=CELL_TYPES)


@pytest.fixture
def spot_samples(ct_props):
    """Sample label per spot — first half ctrl_1, second half exp_1."""
    labels = ["ctrl_1"] * (N_SPOTS // 2) + ["exp_1"] * (N_SPOTS // 2)
    return pd.Series(labels, index=ct_props.index)


@pytest.fixture
def coloc_probs(ct_props, spot_samples):
    """CTcolocalizationP as returned by getColocProbs."""
    return coloc.getColocProbs(CTprobs=ct_props, spotSamples=spot_samples)


@pytest.fixture
def coloc_per_sample(coloc_probs):
    """The cell-type-pair x sample table (now produced directly by getColocProbs)."""
    return coloc_probs.pair_sample


@pytest.fixture
def sample_types_df():
    """Sample–condition mapping DataFrame."""
    return pd.DataFrame({
        "sample":     SAMPLES,
        "sampleType": ["ctrl", "ctrl", "ctrl", "exp", "exp", "exp"]
    })


@pytest.fixture
def multi_sample_coloc():
    """Larger colocPerSample with all 6 samples for diffColoc_test."""
    rng = np.random.default_rng(0)
    pairs = [f"{a}-{b}" for a in CELL_TYPES for b in CELL_TYPES]
    data = rng.dirichlet(alpha=np.ones(len(pairs)), size=len(SAMPLES))
    return pd.DataFrame(data, index=SAMPLES, columns=pairs)


@pytest.fixture
def niches_dict():
    return {
        "NicheA": ["CM", "Fib"],
        "NicheB": ["Mac", "EC"],
    }


@pytest.fixture
def niches_df(niches_dict):
    niche_colors = pd.Series(["#ff0000", "#0000ff"], index=["NicheA", "NicheB"])
    return tl.cells_niche_colors(
        CTs=CELL_TYPES,
        niche_colors=niche_colors,
        niche_dict=niches_dict
    )


@pytest.fixture
def adj():
    """Small signed adjacency matrix."""
    data = np.array([
        [ 0.0,  0.5, -0.3,  0.0],
        [ 0.5,  0.0,  0.2, -0.1],
        [-0.3,  0.2,  0.0,  0.4],
        [ 0.0, -0.1,  0.4,  0.0],
    ])
    return pd.DataFrame(data, index=CELL_TYPES, columns=CELL_TYPES)


@pytest.fixture
def signed_graph(adj):
    """NetworkX graph built from the signed adjacency matrix."""
    G = nx.from_pandas_adjacency(adj)
    return G


@pytest.fixture
def partition():
    return {"CM": "NicheA", "Fib": "NicheA", "Mac": "NicheB", "EC": "NicheB"}


# ─────────────────────────────────────────────────────────────────────────────
# 1. Import
# ─────────────────────────────────────────────────────────────────────────────

class TestImport:
    def test_package_imports(self):
        import nichesphere
        assert hasattr(nichesphere, "coloc")
        assert hasattr(nichesphere, "tl")
        assert hasattr(nichesphere, "comm")
        assert hasattr(nichesphere, "niche_stats")

    def test_submodule_functions_exist(self):
        assert callable(coloc.getColocProbs)
        assert callable(coloc.reshapeColoc)
        assert callable(coloc.diffColoc_test)
        assert callable(tl.cells_niche_colors)
        assert callable(tl.get_pairCatDFdir)
        assert callable(tl.compute_network_stats)
        assert callable(comm.equalizeScoresTables)
        assert callable(comm.diffCcommStats)
        assert callable(niche_stats.community_edge_stats_df)


# ─────────────────────────────────────────────────────────────────────────────
# 2. nichesphere.coloc
# ─────────────────────────────────────────────────────────────────────────────

class TestGetColocProbs:
    def test_returns_colocprobs(self, coloc_probs):
        assert isinstance(coloc_probs, coloc.ColocProbs)
        assert isinstance(coloc_probs.pair_sample, pd.DataFrame)

    def test_index_is_samples(self, coloc_probs, spot_samples):
        assert set(coloc_probs.pair_sample.index) == set(spot_samples.unique())

    def test_columns_are_ct_pairs(self, coloc_probs):
        for pair in (f"{a}-{b}" for a in CELL_TYPES for b in CELL_TYPES):
            assert pair in coloc_probs.columns

    def test_values_non_negative(self, coloc_probs):
        assert (coloc_probs.pair_sample.fillna(0) >= 0).all().all()

    def test_rows_sum_to_one(self, coloc_probs):
        assert (coloc_probs.pair_sample.sum(axis=1) - 1.0).abs().max() < 1e-6


class TestReshapeColoc:
    def test_returns_dataframe(self, coloc_per_sample):
        assert isinstance(coloc_per_sample, pd.DataFrame)

    def test_index_is_samples(self, coloc_per_sample, spot_samples):
        for s in spot_samples.unique():
            assert s in coloc_per_sample.index

    def test_columns_are_ct_pairs(self, coloc_per_sample):
        expected_pairs = [f"{a}-{b}" for a in CELL_TYPES for b in CELL_TYPES]
        for pair in expected_pairs:
            assert pair in coloc_per_sample.columns

    def test_rows_sum_to_one(self, coloc_per_sample):
        row_sums = coloc_per_sample.sum(axis=1)
        assert (row_sums - 1.0).abs().max() < 1e-6

    def test_reshape_raw_ctxct_matrix(self):
        # reshapeColoc turns a per-sample ct x ct matrix (tagged with a 'sample'
        # column) into a pairs x samples table; still public though getColocProbs
        # now calls it internally.
        cts = ["A", "B"]
        blocks = []
        for s, vals in [("s1", [[0.4, 0.1], [0.1, 0.4]]),
                        ("s2", [[0.25, 0.25], [0.25, 0.25]])]:
            b = pd.DataFrame(vals, index=cts, columns=cts)
            b["sample"] = s
            blocks.append(b)
        out = coloc.reshapeColoc(pd.concat(blocks), complete=1)
        assert list(out.index) == ["s1", "s2"]
        assert set(out.columns) == {"A-A", "A-B", "B-A", "B-B"}
        assert np.isclose(out.loc["s1", "A-B"], 0.1)
        assert (out.sum(axis=1) - 1.0).abs().max() < 1e-6


class TestDiffColocTest:
    def test_returns_dataframe(self, multi_sample_coloc, sample_types_df):
        result = coloc.diffColoc_test(
            coloc_pair_sample=multi_sample_coloc,
            sampleTypes=sample_types_df,
            exp_condition="exp",
            ctrl_condition="ctrl"
        )
        assert isinstance(result, pd.DataFrame)

    def test_has_required_columns(self, multi_sample_coloc, sample_types_df):
        result = coloc.diffColoc_test(
            coloc_pair_sample=multi_sample_coloc,
            sampleTypes=sample_types_df,
            exp_condition="exp",
            ctrl_condition="ctrl"
        )
        assert "statistic" in result.columns
        assert "p-value" in result.columns

    def test_one_row_per_pair(self, multi_sample_coloc, sample_types_df):
        result = coloc.diffColoc_test(
            coloc_pair_sample=multi_sample_coloc,
            sampleTypes=sample_types_df,
            exp_condition="exp",
            ctrl_condition="ctrl"
        )
        assert len(result) == len(multi_sample_coloc.columns)

    def test_pvalues_in_range(self, multi_sample_coloc, sample_types_df):
        result = coloc.diffColoc_test(
            coloc_pair_sample=multi_sample_coloc,
            sampleTypes=sample_types_df,
            exp_condition="exp",
            ctrl_condition="ctrl"
        )
        pvals = result["p-value"].astype(float)
        assert (pvals >= 0).all() and (pvals <= 1).all()


class TestColocProbsObject:
    """Lazy higher-order queries and DataFrame drop-in behavior."""

    def test_behaves_like_dataframe(self, coloc_probs):
        # Attribute, item, len, iteration and membership delegate to the
        # pairs x samples table (the object's public face).
        ps = coloc_probs.pair_sample
        assert list(coloc_probs.columns) == list(ps.columns)
        assert len(coloc_probs) == len(ps)
        assert list(coloc_probs) == list(ps)  # iteration yields column (pair) labels
        assert "CM-Fib" in coloc_probs
        assert "not_a_pair" not in coloc_probs
        # Indexing a pair column returns the per-sample Series.
        assert coloc_probs["CM-Fib"].shape[0] == ps.shape[0]

    def test_joint_order2_matches_pair_sample(self, coloc_probs):
        s = coloc_probs.pair_sample.index[0]
        expected = coloc_probs.pair_sample.loc[s, "CM-Fib"]
        assert np.isclose(coloc_probs.joint(["CM", "Fib"], sample=s), expected)
        # Order of arguments is irrelevant.
        assert np.isclose(
            coloc_probs.joint(["Fib", "CM"], sample=s),
            coloc_probs.joint(["CM", "Fib"], sample=s),
        )

    def test_joint_all_samples_is_series(self, coloc_probs, spot_samples):
        out = coloc_probs.joint(["CM", "Fib", "Mac"])
        assert isinstance(out, pd.Series)
        assert set(out.index) == set(spot_samples.unique())

    def test_joint_repeats_raise_to_power(self, coloc_probs, ct_props, spot_samples):
        s = "ctrl_1"
        mask = spot_samples == s
        manual = (ct_props.loc[mask, "CM"] ** 2 * ct_props.loc[mask, "Fib"]).mean()
        assert np.isclose(coloc_probs.joint(["CM", "CM", "Fib"], sample=s), manual)

    def test_joint_unknown_cell_type(self, coloc_probs):
        with pytest.raises(KeyError):
            coloc_probs.joint(["CM", "Nope"], sample="ctrl_1")

    def test_weighted_joint(self, ct_props, spot_samples):
        rng = np.random.default_rng(3)
        w = pd.Series(rng.uniform(0.5, 2, len(ct_props)), index=ct_props.index)
        cp = coloc.getColocProbs(CTprobs=ct_props, spotSamples=spot_samples, spotweights=w)
        s = "exp_1"
        mask = spot_samples == s
        prod = ct_props.loc[mask, "CM"] * ct_props.loc[mask, "Mac"]
        expected = (prod * w[mask]).sum() / w[mask].sum()
        assert np.isclose(cp.joint(["CM", "Mac"], sample=s), expected)


class TestGetColocProbsScverse:
    """AnnData/MuData input, equivalence with the pandas path, and .uns storage."""

    def _anndata(self, ct_props, spot_samples):
        anndata = pytest.importorskip("anndata")
        adata = anndata.AnnData(
            np.zeros((len(ct_props), 2)),
            obs=pd.DataFrame({"patient": spot_samples.values}, index=ct_props.index),
        )
        adata.obsm["ct_props"] = ct_props
        return adata

    def test_anndata_matches_pandas(self, ct_props, spot_samples, coloc_probs):
        adata = self._anndata(ct_props, spot_samples)
        cp = coloc.getColocProbs(adata, sample_key="patient")
        a = cp.pair_sample.sort_index()
        b = coloc_probs.pair_sample.sort_index()
        assert list(a.columns) == list(b.columns)
        assert np.allclose(a.values, b.values, equal_nan=True)

    def test_stores_pair_sample_in_uns(self, ct_props, spot_samples):
        adata = self._anndata(ct_props, spot_samples)
        coloc.getColocProbs(adata, sample_key="patient")
        stored = adata.uns["coloc"]
        assert isinstance(stored, pd.DataFrame)  # table only, not a dict
        assert "CM-Fib" in stored.columns
        assert adata.uns["coloc_params"]["method"] == "proportions"
        assert adata.uns["coloc_params"]["sample_key"] == "patient"

    def test_store_false_skips_uns(self, ct_props, spot_samples):
        adata = self._anndata(ct_props, spot_samples)
        coloc.getColocProbs(adata, sample_key="patient", store=False)
        assert "coloc" not in adata.uns
        assert "coloc_params" not in adata.uns

    def test_from_anndata_roundtrip(self, ct_props, spot_samples):
        adata = self._anndata(ct_props, spot_samples)
        cp = coloc.getColocProbs(adata, sample_key="patient")
        rebuilt = coloc.ColocProbs.from_anndata(adata)
        # Table restored...
        pd.testing.assert_frame_equal(rebuilt.pair_sample, cp.pair_sample)
        # ...and joint() works again from the re-read per-spot data.
        assert np.isclose(
            rebuilt.joint(["CM", "EC"], sample="ctrl_1"),
            cp.joint(["CM", "EC"], sample="ctrl_1"),
        )

    def test_mudata_modality(self, ct_props, spot_samples):
        mudata = pytest.importorskip("mudata")
        adata = self._anndata(ct_props, spot_samples)
        mdata = mudata.MuData({"visium": adata})
        cp = coloc.getColocProbs(mdata, sample_key="patient", modality="visium")
        assert "coloc" in mdata["visium"].uns
        assert cp.pair_sample.shape[0] == spot_samples.nunique()

    def test_loose_series_with_anndata_rejected(self, ct_props, spot_samples):
        # Passing spotSamples/spotweights Series with a scverse object would
        # produce an object that from_anndata() cannot faithfully rebuild.
        adata = self._anndata(ct_props, spot_samples)
        with pytest.raises(ValueError, match="sample_key"):
            coloc.getColocProbs(adata, spotSamples=spot_samples)
        with pytest.raises(ValueError, match="sample_key"):
            coloc.getColocProbs(
                adata, sample_key="patient",
                spotweights=pd.Series(1.0, index=ct_props.index),
            )


class TestGetColocProbsFixes:
    """Guards and edge cases: lazy memory, zero weights, unlabeled spots."""

    def test_lazy_false_drops_props_and_joint_raises(self, ct_props, spot_samples):
        cp = coloc.getColocProbs(
            CTprobs=ct_props, spotSamples=spot_samples, lazy=False
        )
        # The pairs x samples table is still fully available...
        assert isinstance(cp.pair_sample, pd.DataFrame)
        assert cp._cp_props is None
        # ...but higher-order queries are refused with a clear error.
        with pytest.raises(RuntimeError, match="lazy=True"):
            cp.joint(["CM", "Mac"])

    def test_lazy_true_is_default(self, coloc_probs):
        assert coloc_probs._cp_props is not None
        # joint still works on the default object.
        assert np.isfinite(coloc_probs.joint(["CM", "Mac"], sample="ctrl_1"))

    def test_zero_weight_sample_is_nan_not_inf(self, ct_props, spot_samples):
        # All weights zero for exp_1 -> that sample's row is NaN, not inf.
        w = pd.Series(1.0, index=ct_props.index)
        w[spot_samples == "exp_1"] = 0.0
        with pytest.warns(UserWarning, match="zero total weight"):
            cp = coloc.getColocProbs(
                CTprobs=ct_props, spotSamples=spot_samples, spotweights=w
            )
        assert cp.pair_sample.loc["exp_1"].isna().all()
        # joint on the degenerate sample is NaN, not inf.
        assert np.isnan(cp.joint(["CM", "Mac"], sample="exp_1"))
        # The healthy sample is unaffected.
        assert np.isfinite(cp.pair_sample.loc["ctrl_1"].values).all()

    def test_unlabeled_spots_warn(self, ct_props, spot_samples):
        samples = spot_samples.copy()
        samples.iloc[:3] = np.nan  # three spots with no sample label
        with pytest.warns(UserWarning, match="no sample label"):
            coloc.getColocProbs(CTprobs=ct_props, spotSamples=samples)

    def test_cell_type_named_sample_is_fine(self, ct_props, spot_samples):
        # The pairs table is built directly now, so "sample" is no longer a
        # reserved name (it used to clash with the internal sample column).
        renamed = ct_props.rename(columns={CELL_TYPES[0]: "sample"})
        cp = coloc.getColocProbs(CTprobs=renamed, spotSamples=spot_samples)
        assert "sample-Fib" in cp.columns
        assert np.allclose(cp.sum(axis=1), 1.0)

    def test_unknown_method_raises(self, ct_props, spot_samples):
        with pytest.raises(ValueError, match="unknown method"):
            coloc.getColocProbs(
                CTprobs=ct_props, spotSamples=spot_samples, method="nope"
            )


class TestGetColocProbsSC:
    """Unified single-cell-resolution methods (knn/radius) via getColocProbs."""

    def _sc_anndata(self):
        anndata = pytest.importorskip("anndata")
        rng = np.random.default_rng(7)
        n = 120
        obs = pd.DataFrame(
            {
                "ct": pd.Categorical(
                    rng.choice(CELL_TYPES, size=n), categories=CELL_TYPES
                ),
                "slide": (["s1"] * (n // 2)) + (["s2"] * (n // 2)),
            },
            index=[f"cell{i}" for i in range(n)],
        )
        adata = anndata.AnnData(np.zeros((n, 2)), obs=obs)
        adata.obsm["spatial"] = rng.uniform(0, 100, size=(n, 2))
        return adata

    def test_knn_pairs_by_sample(self):
        adata = self._sc_anndata()
        cp = coloc.getColocProbs(
            adata, method="knn", cluster_col="ct", sample_key="slide", k=5
        )
        assert set(cp.pair_sample.index) == {"s1", "s2"}
        assert "CM-Fib" in cp.pair_sample.columns
        assert np.allclose(cp.pair_sample.sum(axis=1).values, 1.0)
        assert isinstance(adata.uns["coloc"], pd.DataFrame)
        assert adata.uns["coloc_params"]["method"] == "knn"

    def test_radius_pairs_by_sample(self):
        adata = self._sc_anndata()
        cp = coloc.getColocProbs(
            adata, method="radius", cluster_col="ct", sample_key="slide",
            radius=40.0,
        )
        assert set(cp.pair_sample.index) == {"s1", "s2"}
        assert np.allclose(cp.pair_sample.sum(axis=1).values, 1.0)
        assert adata.uns["coloc_params"]["method"] == "radius"

    def test_no_sample_key_single_sample(self):
        adata = self._sc_anndata()
        cp = coloc.getColocProbs(adata, method="knn", cluster_col="ct", k=5)
        assert list(cp.pair_sample.index) == ["all"]

    def test_sc_method_rejects_joint(self):
        adata = self._sc_anndata()
        cp = coloc.getColocProbs(adata, method="knn", cluster_col="ct", k=5)
        with pytest.raises(RuntimeError, match="method='proportions'"):
            cp.joint(["CM", "Fib"])

    def test_knn_requires_cluster_col(self):
        adata = self._sc_anndata()
        with pytest.raises(ValueError, match="cluster_col"):
            coloc.getColocProbs(adata, method="knn")

    def test_sc_method_requires_scverse(self, ct_props, spot_samples):
        with pytest.raises(ValueError, match="requires an AnnData"):
            coloc.getColocProbs(ct_props, method="knn", cluster_col="ct")

    def test_legacy_knn_wrapper_matches(self):
        adata = self._sc_anndata()
        legacy = coloc.compute_sc_spatial_knn_coloc_matrix(adata, "ct", k=5)
        assert legacy.shape == (N_CTS, N_CTS)
        assert np.isclose(np.nansum(legacy.values), 1.0)


# ─────────────────────────────────────────────────────────────────────────────
# 3. nichesphere.tl
# ─────────────────────────────────────────────────────────────────────────────

class TestCellsNicheColors:
    def test_returns_dataframe(self, niches_df):
        assert isinstance(niches_df, pd.DataFrame)

    def test_has_required_columns(self, niches_df):
        for col in ["cell", "niche", "color"]:
            assert col in niches_df.columns

    def test_all_cell_types_present(self, niches_df):
        assert set(niches_df.cell) == set(CELL_TYPES)

    def test_niche_assignment(self, niches_df, niches_dict):
        for niche, members in niches_dict.items():
            for ct in members:
                assert niches_df.loc[ct, "niche"] == niche

    def test_niche_is_categorical(self, niches_df):
        assert hasattr(niches_df["niche"], "cat")


class TestPvalFilteredHMdf:
    def test_returns_square_dataframe(self, multi_sample_coloc, sample_types_df):
        test_df = coloc.diffColoc_test(
            coloc_pair_sample=multi_sample_coloc,
            sampleTypes=sample_types_df,
            exp_condition="exp",
            ctrl_condition="ctrl"
        )
        one_ct_ints = pd.Index([f"{ct}-{ct}" for ct in CELL_TYPES])
        hm = tl.pval_filtered_HMdf(
            testDF=test_df, oneCTinteractions=one_ct_ints,
            p=1.0, cell_types=CELL_TYPES
        )
        assert hm.shape == (N_CTS, N_CTS)

    def test_same_ct_pairs_are_zero(self, multi_sample_coloc, sample_types_df):
        test_df = coloc.diffColoc_test(
            coloc_pair_sample=multi_sample_coloc,
            sampleTypes=sample_types_df,
            exp_condition="exp",
            ctrl_condition="ctrl"
        )
        one_ct_ints = pd.Index([f"{ct}-{ct}" for ct in CELL_TYPES])
        hm = tl.pval_filtered_HMdf(
            testDF=test_df, oneCTinteractions=one_ct_ints,
            p=1.0, cell_types=CELL_TYPES
        )
        for ct in CELL_TYPES:
            assert hm.loc[ct, ct] == 0.0

    def test_strict_pval_zeroes_all(self, multi_sample_coloc, sample_types_df):
        """With p=0 everything should be zeroed out."""
        test_df = coloc.diffColoc_test(
            coloc_pair_sample=multi_sample_coloc,
            sampleTypes=sample_types_df,
            exp_condition="exp",
            ctrl_condition="ctrl"
        )
        one_ct_ints = pd.Index([f"{ct}-{ct}" for ct in CELL_TYPES])
        hm = tl.pval_filtered_HMdf(
            testDF=test_df, oneCTinteractions=one_ct_ints,
            p=0.0, cell_types=CELL_TYPES
        )
        assert (hm == 0).all().all()


class TestGetPairCatDFdir:
    def test_returns_dataframe(self, niches_df):
        result = tl.get_pairCatDFdir(niches_df)
        assert isinstance(result, pd.DataFrame)

    def test_has_required_columns(self, niches_df):
        result = tl.get_pairCatDFdir(niches_df)
        assert "cell_pairs" in result.columns
        assert "niche_pairs" in result.columns

    def test_n_rows(self, niches_df):
        result = tl.get_pairCatDFdir(niches_df)
        assert len(result) == N_CTS ** 2

    def test_intra_niche_pairs_correct(self, niches_df, niches_dict):
        result = tl.get_pairCatDFdir(niches_df)
        # CM->CM should map to NicheA->NicheA
        row = result[result.cell_pairs == "CM->CM"]
        assert row["niche_pairs"].values[0] == "NicheA->NicheA"


class TestGetColocFilter:
    def test_returns_dataframe(self, niches_df, adj):
        pair_cat = tl.get_pairCatDFdir(niches_df)
        # Subset adj to only CT pairs in pairCatDF
        one_ct_ints = pd.Index([f"{ct}->{ct}" for ct in CELL_TYPES])
        result = tl.getColocFilter(pairCatDF=pair_cat, adj=adj, oneCTints=one_ct_ints)
        assert isinstance(result, pd.DataFrame)

    def test_filter_column_is_binary(self, niches_df, adj):
        pair_cat = tl.get_pairCatDFdir(niches_df)
        one_ct_ints = pd.Index([f"{ct}->{ct}" for ct in CELL_TYPES])
        result = tl.getColocFilter(pairCatDF=pair_cat, adj=adj, oneCTints=one_ct_ints)
        assert set(result["filter"].astype(int).unique()).issubset({0, 1})


class TestProcessCTKRoutput:
    def test_removes_suffixes(self):
        df = pd.DataFrame({
            "gene_A":  ["FN1|L",  "COL1A1|L", "TGFB1|L"],
            "gene_B":  ["ITGA5|R", "DDR1|R",   "TGFBR1|R"],
            "allpair": ["FN1|L/ITGA5|R/CellA/CellB",
                        "COL1A1|L/DDR1|R/CellA/CellB",
                        "TGFB1|L/TGFBR1|R/CellA/CellB"],
            "source":  ["CellA", "CellA", "CellB"],
            "target":  ["CellB", "CellB", "CellA"],
            "MeanLR":  [1.0, 0.5, 0.8],
        })
        result = tl.processCTKRoutput(df)
        assert not result["gene_A"].str.contains(r"\|L").any()
        assert not result["gene_B"].str.contains(r"\|R").any()
        assert not result["allpair"].str.contains(r"\|L|\|R|\|TF").any()


class TestComputeNetworkStats:
    def test_returns_dataframe(self, signed_graph):
        result = tl.compute_network_stats(signed_graph)
        assert isinstance(result, pd.DataFrame)

    def test_has_required_columns(self, signed_graph):
        result = tl.compute_network_stats(signed_graph)
        for col in ["betweenness", "pagerank", "degree_positive", "degree_negative"]:
            assert col in result.columns

    def test_index_matches_nodes(self, signed_graph):
        result = tl.compute_network_stats(signed_graph)
        assert set(result.index) == set(signed_graph.nodes)

    def test_degree_non_negative(self, signed_graph):
        result = tl.compute_network_stats(signed_graph)
        assert (result["degree_positive"] >= 0).all()
        assert (result["degree_negative"] >= 0).all()


# ─────────────────────────────────────────────────────────────────────────────
# 4. nichesphere.comm
# ─────────────────────────────────────────────────────────────────────────────

def _make_scores_table(condition, cell_pairs, categories, seed=0):
    """Helper: build a minimal lr_ctPairScores table."""
    rng = np.random.default_rng(seed)
    rows = []
    for pair in cell_pairs:
        for cat in categories:
            rows.append({
                "cell_pairs":  pair,
                "niche_pairs": "NicheA->NicheB",
                "LRcat":       cat,
                "LRscores":    rng.uniform(-1, 1),
                "condition":   condition,
            })
    df = pd.DataFrame(rows)
    df.index = [f"{r['cell_pairs']}/{r['LRcat']}" for _, r in df.iterrows()]
    return df


CELL_PAIRS  = ["CM->Fib", "Fib->Mac", "Mac->EC"]
LR_CATS     = ["ECM", "Cytokine"]


@pytest.fixture
def scores_ctrl():
    return _make_scores_table("ctrl", CELL_PAIRS, LR_CATS, seed=0)


@pytest.fixture
def scores_exp():
    return _make_scores_table("exp", CELL_PAIRS, LR_CATS, seed=1)


class TestEqualizeScoresTables:
    def test_returns_two_dataframes(self, scores_ctrl, scores_exp):
        ctrl_out, exp_out = comm.equalizeScoresTables(
            ctrlTbl=scores_ctrl, expTbl=scores_exp,
            ctrlCondition="ctrl", expCondition="exp"
        )
        assert isinstance(ctrl_out, pd.DataFrame)
        assert isinstance(exp_out, pd.DataFrame)

    def test_same_index_after_equalization(self, scores_ctrl, scores_exp):
        ctrl_out, exp_out = comm.equalizeScoresTables(
            ctrlTbl=scores_ctrl, expTbl=scores_exp,
            ctrlCondition="ctrl", expCondition="exp"
        )
        assert set(ctrl_out.index) == set(exp_out.index)


class TestDiffCcommStats:
    def test_returns_dataframe(self, scores_ctrl, scores_exp):
        ctrl_eq, exp_eq = comm.equalizeScoresTables(
            ctrlTbl=scores_ctrl, expTbl=scores_exp,
            ctrlCondition="ctrl", expCondition="exp"
        )
        result = comm.diffCcommStats(
            c1CTpairScores_byCat=exp_eq,
            c2CTpairScores_byCat=ctrl_eq,
            cellCatCol="cell_pairs"
        )
        assert isinstance(result, pd.DataFrame)

    def test_has_required_columns(self, scores_ctrl, scores_exp):
        ctrl_eq, exp_eq = comm.equalizeScoresTables(
            ctrlTbl=scores_ctrl, expTbl=scores_exp,
            ctrlCondition="ctrl", expCondition="exp"
        )
        result = comm.diffCcommStats(
            c1CTpairScores_byCat=exp_eq,
            c2CTpairScores_byCat=ctrl_eq,
            cellCatCol="cell_pairs"
        )
        for col in ["wilcoxStat", "wilcoxPval", "cellCat", "LRcat"]:
            assert col in result.columns

    def test_one_row_per_pair_per_category(self, scores_ctrl, scores_exp):
        ctrl_eq, exp_eq = comm.equalizeScoresTables(
            ctrlTbl=scores_ctrl, expTbl=scores_exp,
            ctrlCondition="ctrl", expCondition="exp"
        )
        result = comm.diffCcommStats(
            c1CTpairScores_byCat=exp_eq,
            c2CTpairScores_byCat=ctrl_eq,
            cellCatCol="cell_pairs"
        )
        assert len(result) == len(CELL_PAIRS) * len(LR_CATS)


# ─────────────────────────────────────────────────────────────────────────────
# 5. nichesphere.niche_stats
# ─────────────────────────────────────────────────────────────────────────────

class TestCommunityEdgeStatsDf:
    def test_returns_dataframe(self, signed_graph, partition):
        result = niche_stats.community_edge_stats_df(signed_graph, partition)
        assert isinstance(result, pd.DataFrame)

    def test_index_is_communities(self, signed_graph, partition):
        result = niche_stats.community_edge_stats_df(signed_graph, partition)
        assert set(result.index) == {"NicheA", "NicheB"}

    def test_has_count_and_weight_columns(self, signed_graph, partition):
        result = niche_stats.community_edge_stats_df(signed_graph, partition)
        for col in ["internal_pos_count", "internal_neg_count",
                    "external_pos_count", "external_neg_count"]:
            assert col in result.columns

    def test_counts_non_negative(self, signed_graph, partition):
        result = niche_stats.community_edge_stats_df(signed_graph, partition)
        count_cols = [c for c in result.columns if "count" in c]
        assert (result[count_cols] >= 0).all().all()


class TestPairwiseRanksumsIntExt:
    def test_returns_dataframe(self):
        data_int = [[0.5, 0.6, 0.7, 0.8], [0.1, 0.2, 0.3, 0.4]]
        data_ext = [[0.1, 0.2, 0.3, 0.4], [0.5, 0.6, 0.7, 0.8]]
        communities = ["NicheA", "NicheB"]
        result = niche_stats.pairwise_ranksums_int_ext(data_int, data_ext, communities)
        assert isinstance(result, pd.DataFrame)

    def test_has_required_columns(self):
        data_int = [[0.5, 0.6, 0.7, 0.8], [0.1, 0.2, 0.3, 0.4]]
        data_ext = [[0.1, 0.2, 0.3, 0.4], [0.5, 0.6, 0.7, 0.8]]
        communities = ["NicheA", "NicheB"]
        result = niche_stats.pairwise_ranksums_int_ext(data_int, data_ext, communities)
        for col in ["niche", "statistic", "p_value", "p_value_corrected"]:
            assert col in result.columns

    def test_pvalues_in_range(self):
        data_int = [[0.5, 0.6, 0.7, 0.8], [0.1, 0.2, 0.3, 0.4]]
        data_ext = [[0.1, 0.2, 0.3, 0.4], [0.5, 0.6, 0.7, 0.8]]
        communities = ["NicheA", "NicheB"]
        result = niche_stats.pairwise_ranksums_int_ext(data_int, data_ext, communities)
        assert (result["p_value"] >= 0).all() and (result["p_value"] <= 1).all()
        assert (result["p_value_corrected"] >= 0).all() and (result["p_value_corrected"] <= 1).all()

    def test_skips_communities_with_too_few_edges(self):
        """Communities with < 2 edges in either distribution should be skipped."""
        data_int = [[0.5], [0.1, 0.2, 0.3, 0.4]]   # NicheA has only 1 value
        data_ext = [[0.1], [0.5, 0.6, 0.7, 0.8]]
        communities = ["NicheA", "NicheB"]
        result = niche_stats.pairwise_ranksums_int_ext(data_int, data_ext, communities)
        assert "NicheA" not in result["niche"].values
        assert "NicheB" in result["niche"].values


# ─────────────────────────────────────────────────────────────────────────────
# 6. nichesphere.database
# ─────────────────────────────────────────────────────────────────────────────

class TestLoadDB:
    def test_load_db_returns_dataframe(self):
        db = nichesphere.load_DB()
        assert isinstance(db, pd.DataFrame)

    def test_load_db_not_empty(self):
        db = nichesphere.load_DB()
        assert len(db) > 0

    def test_load_db_has_expected_columns(self):
        db = nichesphere.load_DB()
        assert "Ligand" in db.columns
        assert "category" in db.columns
