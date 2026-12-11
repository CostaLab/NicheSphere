"""Small helpers shared by the coloc, tl and comm modules.
"""
from __future__ import annotations

import numpy as np
import networkx as nx
import scipy.sparse as sp

#: Separator used to name cell-type pairs, e.g. ``"CM-Fib"``.
# THis is important to define carefully, because some cell-type names contain hyphens (e.g. "CD4-T-B").
PAIR_SEP = "-"

_LAYOUTS = (
    "neato", "dot", "kamada_kawai", "spring", "spectral", "circular",
    "force_atlas2", "fruchterman_reingold", "random",
)


def unique(array):
    """get unique elements in array without re-sorting

    Parameters
    ----------
    array : np.array

    Returns
    -------
    uniq[index.argsort()] : np.array of unique elements of the original array in original order
    """
    uniq, index = np.unique(array, return_index=True)
    return uniq[index.argsort()]


def cellCatContained(pair, cellCat):
    """Check if a cell group (niche/type/category) is contained in a cell type pair

    Parameters
    ----------
    pair : list
        cell type list (usually cell type pairs in the form [cellTypeA,cellTypeB]).
        A plain string is matched by substring, so pass a list for exact
        matching.
    cellCat : list
        list of cell types in a cell group (niche/type/category)

    Returns
    -------
    True or False
    """
    return any(cellType in pair for cellType in cellCat)


def pair_name(a, b, sep=PAIR_SEP):
    """Name of the cell-type pair ``(a, b)``, e.g. ``"CM-Fib"``."""
    return f"{a}{sep}{b}"


def split_pair(pair, cell_types, sep=PAIR_SEP):
    """Split a pair name back into its two cell types.

    ``pair.split(sep)`` is wrong when a cell-type name itself contains the
    separator (``"CD4-T-B"``). This tries every split point and keeps the one
    where both sides are known cell types.

    Parameters
    ----------
    pair : str
        Pair name such as ``"CD4-T-B"``.
    cell_types : collection of str
        Known cell types (a set is fastest).
    sep : str, default "-"

    Returns
    -------
    tuple of str

    Raises
    ------
    ValueError
        If no split, or more than one split, gives two known cell types.
    """
    hits = []
    start = 0
    while True:
        i = pair.find(sep, start)
        if i < 0:
            break
        a, b = pair[:i], pair[i + len(sep):]
        if a in cell_types and b in cell_types:
            hits.append((a, b))
        start = i + 1
    if len(hits) != 1:
        what = "no" if not hits else "an ambiguous"
        raise ValueError(
            f"{pair!r} has {what} split into two known cell types {hits or ''}"
        )
    return hits[0]


def diagonal_cell_types(pairs, sep=PAIR_SEP):
    """Cell types ``x`` for which ``"x-x"`` is among *pairs*, in order.

    Same-cell-type pairs can be recognized without knowing the cell types, so
    this recovers the cell-type order of a complete pairs table.
    """
    out = []
    for p in pairs:
        n = len(p) - len(sep)
        if n > 0 and n % 2 == 0:
            half = n // 2
            if p[:half] == p[half + len(sep):] and p[half:half + len(sep)] == sep:
                out.append(p[:half])
    return out


def onehot(codes, n_categories):
    """Sparse ``cells x categories`` indicator matrix from integer label codes.

    Negative codes (missing labels) get an all-zero row.
    """
    codes = np.asarray(codes)
    keep = codes >= 0
    rows = np.flatnonzero(keep)
    return sp.csr_matrix(
        (np.ones(rows.size), (rows, codes[keep])),
        shape=(codes.size, n_categories),
    )


def graph_layout(G, layout):
    """Node positions for *G* using one of the layouts the network plots support."""
    if layout in ("neato", "dot"):
        return nx.drawing.nx_agraph.graphviz_layout(G, prog=layout)
    if layout == "kamada_kawai":
        return nx.drawing.kamada_kawai_layout(G)
    if layout == "spring":
        return nx.drawing.spring_layout(G)
    if layout == "spectral":
        return nx.drawing.spectral_layout(G)
    if layout == "circular":
        return nx.drawing.circular_layout(G)
    if layout == "force_atlas2":
        return nx.drawing.forceatlas2_layout(G)
    if layout == "fruchterman_reingold":
        return nx.drawing.fruchterman_reingold_layout(G)
    if layout == "random":
        return nx.drawing.random_layout(G)
    raise ValueError(
        f"unknown layout {layout!r}; pass pos= or one of {', '.join(_LAYOUTS)}."
    )


def diff_edge_cmaps(alpha=1):
    """Colormaps of the differential network plots.

    Returns ``(blue, red, diverging, gray)``: transparency ramps of ``RdBu`` /
    ``RdBu_r`` for negative / positive edges, the matching diverging map for the
    colorbar, and a white-to-gray ramp for edges outside a highlighted group.
    """
    import matplotlib.pyplot as plt
    import matplotlib.colors as mcolors

    def ramp(cmap, top):
        colors = cmap(np.arange(cmap.N))
        colors[:, -1] = np.linspace(0, max(top, 0), cmap.N)
        return colors

    c1 = ramp(plt.cm.RdBu, alpha)
    c2 = ramp(plt.cm.RdBu_r, alpha)
    diverging = mcolors.LinearSegmentedColormap.from_list(
        'my_colormap', np.vstack((np.flip(c1[128:256], axis=0), c2[128:256]))
    )
    gray = mcolors.LinearSegmentedColormap.from_list("WhiteGray", ['white', 'lightgrey'])
    return (
        mcolors.ListedColormap(c1),
        mcolors.ListedColormap(c2),
        diverging,
        mcolors.ListedColormap(ramp(gray, alpha - 0.2)),
    )


def node_sizes(G, nodeSize, x_diff=None):
    """Node sizes for the network plots (None: networkx default size)."""
    if nodeSize is None:
        return None
    if nodeSize == 'betweeness':
        npg = np.array(list(nx.betweenness_centrality(G).values()))
    elif nodeSize == 'pagerank':
        npg = np.array(list(nx.pagerank(G, max_iter=1000, weight=None).values()))
    elif nodeSize in ('signed_betweeness', 'signed_pagerank'):
        G_signed = G.copy()
        if x_diff is not None:
            # G holds abs(x_diff) for edge thickness; restore the signs.
            for u, v in G_signed.edges:
                G_signed[u][v]['weight'] = x_diff.loc[u, v]
        G_pos = G_signed.copy()
        G_pos.remove_edges_from(
            [(a, b) for a, b, attrs in G_pos.edges(data=True) if attrs['weight'] <= 0]
        )
        G_neg = G_signed.copy()
        G_neg.remove_edges_from(
            [(a, b) for a, b, attrs in G_neg.edges(data=True) if attrs['weight'] >= 0]
        )
        if nodeSize == 'signed_betweeness':
            s_pos, s_neg = nx.betweenness_centrality(G_pos), nx.betweenness_centrality(G_neg)
        else:
            s_pos, s_neg = nx.pagerank(G_pos), nx.pagerank(G_neg)
        # size by magnitude of imbalance
        npg = np.abs([np.log2((1e-10 + s_pos[n]) / (1e-10 + s_neg[n])) for n in G.nodes])
    else:
        raise ValueError(
            f"unknown nodeSize {nodeSize!r}; expected None, 'betweeness', 'pagerank', "
            "'signed_betweeness' or 'signed_pagerank'."
        )
    top = np.max(npg) if len(npg) else 0
    return 50 + 1000 * (npg / top if top else np.zeros_like(npg, dtype=float))


def edge_groups(G, signs, group=None):
    """Edges split into 'orange' (>=0), 'lightblue' (<0) and, when a highlight
    *group* is given, 'lightgray' (edges with neither end in the group)."""
    edges = list(G.edges)
    colors = np.array(['lightblue' if s < 0 else 'orange' for s in signs], dtype=object)
    if group is not None:
        outside = np.array(
            [not cellCatContained(pair=[u, v], cellCat=group) for u, v in edges], dtype=bool
        )
        if outside.size:
            colors[outside] = 'lightgray'
    return edges, colors
