"""Tests for the shared helpers, the tl fixes and the network plots."""
import importlib.metadata
import random
from collections import Counter

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
import pytest
from sklearn.neighbors import NearestNeighbors

import nichesphere
import nichesphere._utils as _utils
import nichesphere.coloc as coloc
import nichesphere.comm as comm
import nichesphere.tl as tl

anndata = pytest.importorskip("anndata")


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


# ─────────────────────────────────────────────────────────────────────────────
# Shared helpers
# ─────────────────────────────────────────────────────────────────────────────

class TestUtils:
    def test_helpers_defined_once(self):
        for mod in (tl, comm, coloc):
            assert mod.cellCatContained is _utils.cellCatContained
        assert tl.unique is comm.unique is _utils.unique

    def test_unique_keeps_order(self):
        assert list(_utils.unique(np.array(["b", "a", "b", "c", "a"]))) == ["b", "a", "c"]

    def test_cellCatContained(self):
        assert _utils.cellCatContained(["A", "B"], ["B", "Z"])
        assert not _utils.cellCatContained(["A", "B"], ["Z"])

    @pytest.mark.parametrize("pair, known, expected", [
        ("A-B", {"A", "B"}, ("A", "B")),
        ("CD4-T-B", {"CD4-T", "B"}, ("CD4-T", "B")),
        ("B-CD4-T", {"CD4-T", "B"}, ("B", "CD4-T")),
        ("T-cell-T-cell", {"T-cell"}, ("T-cell", "T-cell")),
    ])
    def test_split_pair(self, pair, known, expected):
        assert _utils.split_pair(pair, known) == expected

    def test_split_pair_errors(self):
        with pytest.raises(ValueError, match="no split"):
            _utils.split_pair("A-B", {"A"})
        with pytest.raises(ValueError, match="ambiguous"):
            _utils.split_pair("A-B-C", {"A", "B-C", "A-B", "C"})

    def test_diagonal_cell_types(self):
        pairs = ["A-A", "A-T-cell", "T-cell-A", "T-cell-T-cell", "B-B"]
        assert _utils.diagonal_cell_types(pairs) == ["A", "T-cell", "B"]

    def test_onehot_skips_missing(self):
        m = _utils.onehot(np.array([0, 2, -1, 1]), 3).toarray()
        assert m.tolist() == [[1, 0, 0], [0, 0, 1], [0, 0, 0], [0, 1, 0]]

    def test_graph_layout(self):
        G = nx.path_graph(3)
        assert set(_utils.graph_layout(G, "circular")) == {0, 1, 2}
        with pytest.raises(ValueError, match="unknown layout"):
            _utils.graph_layout(G, "nope")

    def test_node_sizes(self):
        G = nx.complete_graph(3)  # betweenness is 0 everywhere
        sizes = _utils.node_sizes(G, "betweeness")
        assert np.all(np.isfinite(sizes)) and np.allclose(sizes, 50)
        assert _utils.node_sizes(G, None) is None
        with pytest.raises(ValueError, match="nodeSize"):
            _utils.node_sizes(G, "degree")

    def test_diff_edge_cmaps_low_alpha(self):
        # alpha < 0.2 used to give the gray map negative transparency.
        *_, gray = _utils.diff_edge_cmaps(alpha=0.1)
        assert gray(1.0)[-1] == 0.0


def test_version_matches_package_metadata():
    assert nichesphere.__version__ == importlib.metadata.version("NicheSphere")


# ─────────────────────────────────────────────────────────────────────────────
# tl fixes
# ─────────────────────────────────────────────────────────────────────────────

def _manual_pic_ratios(labels, pairs, seed, pseudocount=1e-10):
    random.seed(seed)
    lst = [str(x) for x in labels]
    random.shuffle(lst)
    it = iter(lst)
    obs = Counter(zip(it, it))
    total = sum(obs.values())
    counts, n = Counter(lst), len(lst)
    out = {}
    for a, b in pairs:
        expected = counts[a] / n * (counts[b] - (a == b)) / (n - 1) * total
        out[f"{a}-{b}"] = (obs.get((a, b), 0) + pseudocount) / (expected + pseudocount)
    return pd.Series(out)


class TestPICBackground:
    def _adata(self, labels):
        return anndata.AnnData(
            np.zeros((len(labels), 1)),
            obs=pd.DataFrame({"ct": labels}, index=[str(i) for i in range(len(labels))]),
        )

    def test_hyphenated_cell_types(self):
        # 'T-cell-B'.split('-') has 3 parts, so these pairs used to get 0.0.
        labels = ["T-cell"] * 40 + ["B"] * 30 + ["NK"] * 30
        adata = self._adata(labels)
        tuples = [("T-cell", "B"), ("B", "T-cell"), ("T-cell", "T-cell"), ("B", "NK")]
        pairs = [f"{a}-{b}" for a, b in tuples]
        result = tl.PIC_BGdoubletsOEratios_parallel(3, adata, "ct", pairs)
        expected = _manual_pic_ratios(labels, tuples, 3)
        assert (result > 0).all()
        assert np.allclose(result[pairs].to_numpy(), expected[pairs].to_numpy())

    def test_absent_cell_type_behaves_as_before(self):
        adata = self._adata(["A"] * 10 + ["B"] * 10)
        result = tl.PIC_BGdoubletsOEratios_parallel(0, adata, "ct", ["A-Missing", "A-B"])
        # Expected 0 and observed 0 -> pseudocount/pseudocount, as before.
        assert result["A-Missing"] == pytest.approx(1.0)

    def test_driver_runs(self):
        adata = self._adata(["A-1"] * 10 + ["B"] * 10)
        df = tl.get_PIC_BG_OEratios_DF(adata, "ct", ["A-1-B", "B-A-1"], nreps=3, njobs=1)
        assert df.shape == (3, 2) and (df > 0).all().all()


def _loop_radius_bg(coords, codes, n_ct, radius, perms):
    nn = NearestNeighbors(radius=radius, algorithm="kd_tree").fit(coords)
    idx = nn.radius_neighbors(coords, return_distance=False)
    out = []
    for perm in perms:
        mat = np.zeros((n_ct, n_ct))
        for i, nbs in enumerate(idx):
            for nb in nbs:
                if i != nb and perm[i] >= 0 and perm[nb] >= 0:
                    mat[perm[i], perm[nb]] += 1
        mat = (mat + mat.T) / 2
        out.append((mat / mat.sum()).ravel())
    return np.array(out)


class TestSpatialBackground:
    @pytest.fixture
    def adata(self):
        rng = np.random.default_rng(2)
        n = 250
        adata = anndata.AnnData(
            np.zeros((n, 1)),
            obs=pd.DataFrame({"ct": pd.Categorical(rng.choice(["A", "B", "C"], n))},
                             index=[str(i) for i in range(n)]),
        )
        adata.obsm["spatial"] = rng.uniform(0, 100, (n, 2))
        return adata

    def test_matches_loop_with_global_seed(self, adata):
        codes = adata.obs.ct.cat.codes.to_numpy()
        np.random.seed(7)
        perms = [np.random.permutation(codes) for _ in range(5)]
        np.random.seed(7)
        result = tl.get_spatial_radius_BG_OEratios_DF(adata, "ct", radius=12, n_permutations=5)
        ref = _loop_radius_bg(adata.obsm["spatial"], codes, 3, 12, perms)
        assert np.allclose(result.to_numpy(), ref)
        assert list(result.columns) == [f"{a}-{b}" for a in "ABC" for b in "ABC"]

    def test_seed_argument(self, adata):
        a = tl.get_spatial_radius_BG_OEratios_DF(adata, "ct", 12, 4, seed=1)
        b = tl.get_spatial_radius_BG_OEratios_DF(adata, "ct", 12, 4, seed=1)
        c = tl.get_spatial_radius_BG_OEratios_DF(adata, "ct", 12, 4, seed=2)
        pd.testing.assert_frame_equal(a, b)
        assert not np.allclose(a.to_numpy(), c.to_numpy())

    def test_missing_labels_not_counted_as_last_category(self, adata):
        labels = adata.obs.ct.copy()
        labels.iloc[::3] = np.nan
        adata.obs["ct"] = labels
        codes = adata.obs.ct.cat.codes.to_numpy()
        perms = [np.random.default_rng(9).permutation(codes)]
        result = tl.get_spatial_radius_BG_OEratios_DF(adata, "ct", 12, 1, seed=9)
        ref = _loop_radius_bg(adata.obsm["spatial"], codes, 3, 12, perms)
        assert np.allclose(result.to_numpy(), ref)


class TestPairCatDFdir:
    def test_substring_names_get_their_own_niche(self):
        # "T" is a substring of "NK T": the old substring match put NK T pairs
        # into T's niche.
        niches = pd.DataFrame({"cell": ["NK T", "CM", "T"],
                               "niche": pd.Categorical(["a", "a", "z"])})
        niches.index = niches.cell
        out = tl.get_pairCatDFdir(niches).set_index("cell_pairs")["niche_pairs"]
        assert out["NK T->NK T"] == "a->a"
        assert out["NK T->CM"] == "a->a"
        assert out["NK T->T"] == "a->z"
        assert out["T->T"] == "z->z"
        assert len(out) == 9

    def test_with_cells_niche_colors(self):
        niche_df = tl.cells_niche_colors(
            ["A", "B", "C"], pd.Series({"n1": "red", "n2": "blue"}),
            {"n1": ["A", "B"], "n2": ["C"]},
        )
        out = tl.get_pairCatDFdir(niche_df)
        assert list(out.columns) == ["cell_pairs", "niche_pairs"]
        assert out.set_index("cell_pairs").loc["C->A", "niche_pairs"] == "n2->n1"


# ─────────────────────────────────────────────────────────────────────────────
# Network plots
# ─────────────────────────────────────────────────────────────────────────────

@pytest.fixture
def diff():
    nodes = ["A", "B", "C"]
    x = pd.DataFrame([[0, 2.0, 0.5], [2.0, 0, -1.5], [0.5, -1.5, 0]], index=nodes, columns=nodes)
    adj = (x != 0).astype(float)
    return x, adj


@pytest.fixture
def drawn_edges(monkeypatch):
    calls = []
    real = nx.draw_networkx_edges

    def record(G, pos=None, **kw):
        calls.append(kw)
        return real(G, pos=pos, **kw)

    monkeypatch.setattr(nx, "draw_networkx_edges", record)
    return calls


def _edges_by_cmap(calls, cmaps):
    out = {}
    for kw in calls:
        for name, cm in cmaps.items():
            probe = np.linspace(0, 1, 7)
            if kw.get("edge_cmap") is not None and np.allclose(kw["edge_cmap"](probe), cm(probe)):
                out[name] = {frozenset(e) for e in kw.get("edgelist", [])}
    return out


class TestColocNW:
    def test_group_highlight_checks_both_ends(self, diff, drawn_edges):
        x, adj = diff
        coloc.colocNW(x, adj, {"n": ["A", "B", "C"]}, group=["B"], layout="circular")
        blue, red, _, gray = _utils.diff_edge_cmaps(1)
        got = _edges_by_cmap(drawn_edges, {"gray": gray, "blue": blue, "red": red})
        # A-B has B as its *second* end: the old code only checked the first.
        assert got["gray"] == {frozenset({"A", "C"})}
        assert got["red"] == {frozenset({"A", "B"})}
        assert got["blue"] == {frozenset({"B", "C"})}

    def test_pos_is_used_and_layout_skipped(self, diff, monkeypatch):
        x, adj = diff
        monkeypatch.setattr(_utils, "graph_layout",
                            lambda *a, **k: pytest.fail("layout recomputed"))
        pos = {"A": (0, 0), "B": (1, 0), "C": (0, 1)}
        g = coloc.colocNW(x, adj, {"n": ["A", "B", "C"]}, pos=pos)  # layout='neato' default
        assert set(g.nodes) == {"A", "B", "C"}

    def test_returns_signed_thresholded_graph(self, diff):
        x, adj = diff
        g = coloc.colocNW(x, adj, {"n": ["A"]}, layout="circular", thr=1.0,
                          nodeSize="signed_pagerank")
        weights = {frozenset(e): d["weight"] for *e, d in g.edges(data=True)}
        assert weights == {frozenset({"A", "B"}): 2.0, frozenset({"B", "C"}): -1.5}

    @pytest.mark.parametrize("size", [None, "betweeness", "pagerank", "signed_betweeness"])
    def test_node_size_options(self, diff, size):
        x, adj = diff
        coloc.colocNW(x, adj, {"n": ["A", "B"]}, layout="circular", nodeSize=size)

    def test_bad_options(self, diff):
        x, adj = diff
        with pytest.raises(ValueError, match="layout"):
            coloc.colocNW(x, adj, {"n": ["A"]}, layout="nope")
        with pytest.raises(ValueError, match="nodeSize"):
            coloc.colocNW(x, adj, {"n": ["A"]}, layout="circular", nodeSize="nope")

    def test_all_edges_below_threshold(self, diff):
        x, adj = diff
        g = coloc.colocNW(x, adj, {"n": ["A"]}, layout="circular", thr=10)
        assert g.number_of_edges() == 0


class TestCatNW:
    def test_group_highlight_and_pos(self, diff, drawn_edges, monkeypatch):
        x, adj = diff
        g_coloc = nx.from_pandas_adjacency(adj)
        monkeypatch.setattr(_utils, "graph_layout",
                            lambda *a, **k: pytest.fail("layout recomputed"))
        pos = {"A": (0, 0), "B": (1, 0), "C": (0, 1)}
        G = comm.catNW(x, g_coloc, {"n": ["A", "B", "C"]}, group=["B"], pos=pos,
                       nodeSize="pagerank")
        blue, red, _, gray = _utils.diff_edge_cmaps(1)
        got = _edges_by_cmap(drawn_edges, {"gray": gray, "blue": blue, "red": red})
        assert got["gray"] == {frozenset({"A", "C"})}
        assert got["red"] == {frozenset({"A", "B"})}
        assert got["blue"] == {frozenset({"B", "C"})}
        assert G.is_directed()

    def test_layout_without_pos(self, diff):
        x, adj = diff
        G = comm.catNW(x, nx.from_pandas_adjacency(adj), {"n": ["A"]}, layout="circular")
        assert G.number_of_edges() == 6  # both directions of the three edges

    def test_old_functions_removed(self):
        for mod, name in [(comm, "lr_ctPairScores_perCat_dir_old"),
                          (comm, "diffCcommStats_old"), (comm, "getDiffComm_old"),
                          (coloc, "colocNW_old"),
                          (tl, "get_spatial_radius_BG_OEratios_DF_old")]:
            assert not hasattr(mod, name)


class TestPandasDeprecations:
    """Code that pandas warns will break in a future version."""

    def test_cells_niche_colors_no_positional_getitem(self):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("error", FutureWarning)
            df = tl.cells_niche_colors(["A", "B"], pd.Series({"n1": "red", "n2": "blue"}),
                                       {"n2": ["B"]})
        assert df.loc["A", "color"] == "red" and df.loc["B", "color"] == "blue"

    def test_getColocFilter_float_adjacency(self):
        import warnings
        cells = ["A", "B", "C"]
        niche_df = tl.cells_niche_colors(cells, pd.Series({"n": "red"}), {"n": cells})
        pairs = tl.get_pairCatDFdir(niche_df)
        adj = pd.DataFrame([[0, .5, -.3], [.4, 0, 0], [-.3, .2, 0]], index=cells, columns=cells)
        with warnings.catch_warnings():
            warnings.simplefilter("error", FutureWarning)
            out = tl.getColocFilter(pairs, adj, ["A->A", "B->B", "C->C"])
        assert out.index.name == "cell_pairs"
        # 'A->B' reads adj[B, A]; positives become 1, negatives are kept as is
        assert out.loc["A->B", "filter"] == 1
        assert out.loc["A->C", "filter"] == pytest.approx(-0.3)
        assert out.loc["B->C", "filter"] == 1
        assert out.loc["C->B", "filter"] == 0
        assert out.loc["A->A", "filter"] == 1
