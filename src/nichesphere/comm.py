# %%
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import networkx as nx
from scipy.stats import ranksums

from . import _utils
from ._utils import unique, cellCatContained  # noqa: F401  (public API)

# %%
def calculate_LR_CT_pair_scores_dir(ccommTable, LRscoresCol):
    """Get cell communication scores per cell type pair per LR pair by summing that LR pair scores for that cell type pair. 
    
    Parameters
    ----------
    ccommTable : pd.DataFrame
        Condition specific cell - cell communication table (output from CrossTalkeR)
    LRscoresCol : str
        name of the ccommTable column where the LR scores are (usually 'MeanLR' for CrossTalkeR)
    Returns
    -------
    scores : pd.Series
        cell communication scores per cell type / LR pair (allpair in CrossTalkeR)
    """
    
   
    scores = ccommTable[LRscoresCol].groupby(ccommTable['allpair']).sum()
    return scores
#%%

def lr_ctPairScores_perCat_dir(ccommTable, db, dbCatCol, dbMatchCol, ccommMatchCol, ccommLRscoresCol, oneCTinteractions, condition, pairCatDF):
    """Calculate cell communication scores per ligand category from a database
    
    Parameters
    ----------
    ccommTable : pd.DataFrame
        Condition specific cell - cell communication table (output from CrossTalkeR)
    db : pd.DataFrame
        database table with information about element (ligand or receptor or both) category (eg: biological processes)
    dbCatCol : str
        column in the database table containing the category (eg: biological process) with which the ligands/receptors/LR pairs are associated
    dbMatchCol : str
        column in the database table containing the elements (ligands/receptors/LR pairs) associated to the categories
    ccommMatchCol : str
        column in the ccommTable table containing the elements (ligands/receptors/LR pairs) associated to the categories
    ccommLRscoresCol : str
        name of the ccommTable column where the LR scores are (usually 'MeanLR' for CrossTalkeR)
    oneCTinteractions : list
        list of single cell interactions (celltype@celltype)
    condition : str
        name of the analyzed condition (a column with this string will be added to the resulting table)
    pairCatDF : pd.DataFrame
        dataframe of cell pairs and corresponding co-localization niche pairs
    Returns
    -------
    CTpairScores_byCat : pd.DataFrame
        cell communication table with new columns 'cell_pairs', 'niche_pairs', 'LRcat' and 'condition'
    """

    # 1. Prepare pairCatDF lookup indexed by cell_pairs
    pairCat_indexed = pairCatDF.set_index("cell_pairs", drop=False)

    # 2. Filter ccommTable against oneCTinteractions
    ccomm_filtered = ccommTable[
        ~ccommTable["cellpair"].isin(oneCTinteractions)
    ].copy()

    if ccomm_filtered.empty:
        return pd.DataFrame()

    ccomm_filtered["match_key"] = (
        ccomm_filtered[ccommMatchCol].astype(str).str.lower()
    )

    # Clean db match keys
    db_clean = db[[dbCatCol, dbMatchCol]].drop_duplicates().copy()
    db_clean[dbMatchCol] = db_clean[dbMatchCol].astype(str).str.lower()

    # 3. Preserve EXACT category iteration order from original function
    unique_cats = db[dbCatCol].unique()

    category_dfs = []

    # Iterate through unique categories in original sequence
    for cat in unique_cats:
        # Get matching elements for this category
        cat_matches = db_clean.loc[
            db_clean[dbCatCol] == cat, dbMatchCol
        ].tolist()
        sub_ccomm = ccomm_filtered[
            ccomm_filtered["match_key"].isin(cat_matches)
        ]

        if sub_ccomm.empty:
            continue

        # Compute LR scores (returns pandas Series/DataFrame indexed by allpair)
        ccommScores_plt = pd.DataFrame(
            calculate_LR_CT_pair_scores_dir(
                ccommTable=sub_ccomm, LRscoresCol=ccommLRscoresCol
            )
        )

        if ccommScores_plt.empty:
            continue

        # Extract cellpair format (ct1->ct2) exactly as in original code
        split_idx = ccommScores_plt.index.str.split("/")
        ct1 = split_idx.str[0]
        ct2 = split_idx.str[1].str.split("@").str[1]
        ccommScores_plt["cellpair"] = ct1 + "->" + ct2

        # Look up corresponding rows from pairCatDF
        boxplotDF = pairCat_indexed.loc[ccommScores_plt["cellpair"]].copy()

        # Re-assign index to match ccommScores_plt.index (allpair index)
        boxplotDF.index = ccommScores_plt.index

        # Add remaining columns in exact order of original code
        boxplotDF["LRscores"] = ccommScores_plt[ccommLRscoresCol]
        boxplotDF["LRcat"] = cat

        category_dfs.append(boxplotDF)

    # 4. Concatenate and attach condition column at the end
    if category_dfs:
        CTpairScores_byCat = pd.concat(category_dfs)
    else:
        CTpairScores_byCat = pd.DataFrame()

    CTpairScores_byCat["condition"] = condition

    return CTpairScores_byCat
# %%

def equalizeScoresTables(ctrlTbl, expTbl, ctrlCondition, expCondition):
    """Makes communication score tables contain the same interactions through adding 0s to be compared
    
    Parameters
    ----------
    ctrlTbl : pd.DataFrame
        Condition specific (control) processed cell - cell communication table
    expTbl : pd.DataFrame
        Condition specific (exp) processed cell - cell communication table
    ctrlCondition : str
        name of the control condition (a column with this string will be added to the resulting table)
    expCondition : str
        name of the exp condition (a column with this string will be added to the resulting table)
    
    Returns
    -------
    ctrlTbl,expTbl
    ctrlTbl : pd.DataFrame
        control cell communication table with all interactions
    expTbl : pd.DataFrame
        exp cell communication table with all interactions
    """
    t=ctrlTbl.loc[np.setdiff1d(ctrlTbl.index, expTbl.index)]
    t.LRscores=0
    t.condition=expCondition
    expTbl=pd.concat([expTbl, t])

    t=expTbl.loc[np.setdiff1d(expTbl.index, ctrlTbl.index)]
    t.LRscores=0
    t.condition=ctrlCondition
    ctrlTbl=pd.concat([ctrlTbl, t])

    return ctrlTbl, expTbl
#%%

def diffCcommStats(c1CTpairScores_byCat, c2CTpairScores_byCat, cellCatCol):
    """Differential cell communication per LR category (eg: biological process)
    
    Parameters
    ----------
    c1CTpairScores_byCat : pd.DataFrame
        exp cell communication table with all interactions
    c2CTpairScores_byCat : pd.DataFrame
        control cell communication table with all interactions
    cellCatCol : str
        name of the column in the communication tables containing the cell pair grouping we would like to compare
        (eg: 'niche_pairs', 'cell_pairs')
    Returns
    -------
    diffCommTable : pd.DataFrame
        dataframe of Wilcoxon statictics and p-values for each cell pair grouping in each LR category (eg: biological process)
        columns are named 'wilcoxStat', 'wilcoxPval', 'cellCat' and 'LRcat'
    
    """

    # 1. Pre-group data into lookup dictionaries keyed by (LRcat, cellCat)
    # This extracts matching score arrays in O(1) time without repeated boolean masks
    g1 = dict(
        tuple(
            c1CTpairScores_byCat.groupby(["LRcat", cellCatCol])["LRscores"]
        )
    )
    g2 = dict(
        tuple(
            c2CTpairScores_byCat.groupby(["LRcat", cellCatCol])["LRscores"]
        )
    )

    # 2. Pre-extract unique values once
    lr_categories = c1CTpairScores_byCat["LRcat"].unique()
    cell_categories = c1CTpairScores_byCat[cellCatCol].unique()

    # Empty array/list to collect results in one pass
    records = []

    # 3. Iterate through category pairs with O(1) dictionary lookups
    for lr_cat in lr_categories:
        for cell_cat in cell_categories:
            # Grab scores or empty array if key combination doesn't exist
            scores1 = g1.get((lr_cat, cell_cat), pd.Series(dtype=float)).values
            scores2 = g2.get((lr_cat, cell_cat), pd.Series(dtype=float)).values

            # Only compute ranksums if both groups have observations
            if len(scores1) > 0 and len(scores2) > 0:
                # Call ranksums ONCE per pair
                stat, pval = ranksums(scores1, scores2)
            else:
                stat, pval = np.nan, np.nan

            records.append(
                {
                    "wilcoxStat": stat,
                    "wilcoxPval": pval,
                    "cellCat": cell_cat,
                    "LRcat": lr_cat,
                }
            )

    # 4. Construct final DataFrame at once
    return pd.DataFrame(records)

# %%

def plotDiffCcommStatsHM(diffCommTable, min_pval, vmin=None, vmax=None):
    """Plot heatmap of differential cell communication statistics
    
    Parameters
    ----------
    diffCommTable : pd.DataFrame
        dataframe of Wilcoxon statictics and p-values for each cell pair grouping in each LR category
        (obtained with diffCcommStats function)
    min_pval : float
        scores with p-values higher than this won't be shown
    vmin : float (default: None)
        minimum value for the color map
    vmax : float (default: None)
        maximum value for the color map

    Returns
    -------
    x_hm : pd.DataFrame
        differential communication scores dataframe of cell pair groupings x LR categories
    plot : sns.matrix.ClusterGrid
        seaborn clustermap as an object
    """
    x=pd.Series(diffCommTable.wilcoxStat)
    ## Remove non significant values and NaNs
    x[[i>min_pval for i in np.array(diffCommTable.wilcoxPval)]]=0
    x[np.isnan(x)]=0
    ## Make dataframe to plot heatmap
    x_hm=pd.DataFrame(np.array(x).reshape(-1, len(diffCommTable.cellCat.unique())))
    x_hm.columns=diffCommTable.cellCat.unique()
    x_hm.index=diffCommTable.LRcat.unique()
    ## Plot heatmap
    sns.set_theme(font_scale=1.5)
    plot=sns.clustermap(x_hm, cmap='RdBu_r', center=0, vmin=vmin, vmax=vmax)
    plt.setp(plot.ax_heatmap.yaxis.get_majorticklabels(), rotation=1)
    return x_hm, plot

#%%

def getDiffComm(diffCommTbl, pairCatDF, ncells, cat):
    """get the differential communication scores for a specific LR category
    
    Parameters
    ----------
    diffCommTbl : pd.DataFrame
        differential communication scores dataframe of cell pairs (or groupings) x LR categories
        (obtained with plotDiffCcommStatsHM function)
    pairCatDF : pd.DataFrame
    ncells : int
        number of cells or groups
    cat : str 
        LR category to be tested
    Returns
    -------
    x_chem : pd.DataFrame
        cells x cells or groups x groups dataframe of differential communication scores for a specific LR category
    """

    # 1. Extract the specific category series from diffCommTbl
    cat_scores = (
        diffCommTbl.loc[cat] if cat in diffCommTbl.index else diffCommTbl[cat]
    )

    # 2. Map scores directly to cell_pairs using vector mapping
    scores = pairCatDF["cell_pairs"].map(cat_scores).fillna(0.0).values

    # 3. Reshape into (ncells x ncells) matrix
    x_chem = pd.DataFrame(scores.reshape(-1, ncells))

    # 4. Extract unique cell type names in PRESERVED appearance order using pd.unique
    cell_names = pd.unique(pairCatDF["cell_pairs"].str.split("->").str[0])

    # 5. Assign row and column labels
    x_chem.columns = cell_names
    x_chem.index = cell_names

    return x_chem
# %%

def catNW(x_chem,colocNW, cell_group, group=None, group_cmap='tab20', ncols=20, color_group=None, plot_title='', 
          clist=None, nodeSize=None, legend_ax=[0.7, 0.05, 0.15, 0.2], layout='neato', thr=0, fsize=(8,8), alpha=1, lab_spacing=7, edge_scale=1, pos=None):    
    """(Differential) communication network
    
    Parameters
    ----------
    xchem : pd.DataFrame
        cell types x cell types data frame of significant 
        scores for each cell cell interaction (for a specific LR category)
    colocNW : nx.Graph
        Graph object with (differential) co-localization scores as weights 
    cell_group : dict
        dictionary with niche names as keys and lists of their corresponding cell types as values 
    group : list (default: None)
        list of nodes whose interaction will be highlighted
    group_cmap : str (default: 'tab20')
        name of the color map from which the niche colors will be taken
    ncols : int (default: 20)
        number of colors for the group_cmap
    color_group : list
        list of colors (one color per node)
    plot_title : str (default: '')
        plot title to be shown at the top of the network plot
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
        name of the layout to be used. Options are 'neato', 'dot', 'kamada_kawai', 
        'spring', 'spectral', 'circular', 'force_atlas2', 'fruchterman_reingold' and 'random')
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
    G : nx.Graph
        Graph object with (differential) cell communication scores as weights
    Network plot
    """

    cmap3, cmap4, mymap, graycmp = _utils.diff_edge_cmaps(alpha)

    #cell group cmap
    if clist is None:
        cmap = plt.colormaps[group_cmap].resampled(ncols)
        cgroup_cmap=[mcolors.rgb2hex(cmap(i)[:3]) for i in range(cmap.N)]
    else:
        cgroup_cmap=clist

    # create comm network
    G=nx.Graph()
    G.add_nodes_from(colocNW)
    G.add_edges_from(colocNW.edges())
    G=G.to_directed()

    ## Node color groups: each node takes its niche's color (dict key order)
    if color_group is None:
        node_to_color = {}
        for i, members in enumerate(cell_group.values()):
            for node in members:
                node_to_color[node] = cgroup_cmap[i]
        color_group = pd.Series([node_to_color.get(node, '#cccccc') for node in G.nodes], index=list(G.nodes))

    ## Edge thickness
    for u, v in G.edges:
        G[u][v]['weight'] = x_chem.loc[u, v]

    if pos is None:
        pos = _utils.graph_layout(G, layout)
    pos_edges = pos

    ## Label positions
    pos_attrs = {node: (coords[0], coords[1]+lab_spacing) for node, coords in pos.items()}

    G.remove_edges_from([(a,b) for a, b, attrs in G.edges(data=True) if np.abs(attrs["weight"]) <= thr])
    f,ax1 = plt.subplots(1,1,figsize=fsize,dpi=100) 

    ## Edge colors based on diff comm (gray: outside the highlighted group)
    edges, edgeCols = _utils.edge_groups(G, [x_chem.loc[u, v] for u, v in G.edges], group)
    inter = np.abs(np.array([G[u][v]['weight'] for u, v in edges], dtype=float))
    vmax = inter.max() if inter.size else 1.0
    orange_edges = [e for e, c in zip(edges, edgeCols) if c == 'orange']
    blue_edges = [e for e, c in zip(edges, edgeCols) if c == 'lightblue']
    gray_edges = [e for e, c in zip(edges, edgeCols) if c == 'lightgray']

    sizes = _utils.node_sizes(G, nodeSize)
    if sizes is None:
        nx.draw_networkx_nodes(G,pos,node_color=color_group,ax=ax1)
    else:
        nx.draw_networkx_nodes(G,pos,node_size=sizes,node_color=color_group,ax=ax1)

    ##########################################
    if group is not None and gray_edges:
        nx.draw_networkx_edges(G,pos=pos,edge_color=inter[edgeCols=='lightgray'],
            connectionstyle="arc3,rad=0.15", arrowstyle='<->',
            width=inter[edgeCols=='lightgray']*edge_scale,ax=ax1, edgelist=gray_edges, edge_cmap=graycmp, edge_vmin=-1*vmax, edge_vmax=vmax)
    ##########################################
    nx.draw_networkx_edges(G,pos=pos_edges,edge_color=inter[edgeCols=='lightblue'],
            connectionstyle="arc3,rad=0.15",
            width=inter[edgeCols=='lightblue']*edge_scale,ax=ax1, edgelist=blue_edges, edge_cmap=cmap3,edge_vmin=-1*vmax, 
            edge_vmax=vmax, arrowsize=20)
    nx.draw_networkx_edges(G,pos=pos_edges,edge_color=inter[edgeCols=='orange'],
            connectionstyle="arc3,rad=0.15",
            width=inter[edgeCols=='orange']*edge_scale,ax=ax1, edgelist=orange_edges, edge_cmap=cmap4,edge_vmin=-1*vmax, 
            edge_vmax=vmax, arrowsize=20)
    nx.draw_networkx_labels(G,pos_attrs,verticalalignment='bottom',
        font_size=12,clip_on=False,ax=ax1, font_weight='bold')
    f.suptitle(plot_title)
    
    sm = plt.cm.ScalarMappable(cmap=mymap)
    sm._A = []
    sm.set_clim(-1*vmax, vmax)

    cax = ax1.inset_axes(legend_ax)
    cax.set_xticks([])
    cax.set_yticks([])
    cax.patch.set_alpha(alpha)
    cax.axis('off')
    x=plt.colorbar(sm, ax=cax, fraction=0.2)
    x.set_label('diffComm. score', rotation=270, labelpad=15, size=10, weight='normal')

    ax1.axis('off') 

    return G
