import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import mannwhitneyu
from itertools import combinations


def cell_fraction_multiple_boxplot(
    adata,
    target_col: str,
    target_category: str,
    groupby: str,
    patient: str,
    *,
    min_cells: int = 10,
    order: list[str] | None = None,
    pairs: list[tuple] | str = "all",
    p_cutoff: float = 0.05,
    alternative: str = "two-sided",
    figsize: tuple | None = None,
    jitter: float = 0.1,
    show: bool = True,
    return_fig: bool = False,
    report: bool = True,
    filter_dict: dict | None = None,
    symbol_by: str | None = None,
    symbol_map: dict | None = None,
    symbol_separation: float = 0.06,
    palette: dict | None = None,
    random_seed: int = 42,
):
    """
    Boxplot of CELL FRACTIONS (Proportions) for multiple groups with stats.
    Calculation: (Count of target_category) / (Total cells in sample after filtering).
    """
    
    if groupby not in adata.obs.columns:
        raise KeyError(f"Column '{groupby}' not in adata.obs.")
    if patient not in adata.obs.columns:
        raise KeyError(f"Column '{patient}' not in adata.obs.")
    if target_col not in adata.obs.columns:
        raise KeyError(f"Column '{target_col}' not in adata.obs.")

    if filter_dict:
        obs = adata.obs
        mask = np.ones(adata.n_obs, dtype=bool)
        desc_parts = []
        for k, v in filter_dict.items():
            if k not in obs.columns:
                raise KeyError(f"Filter column '{k}' not found.")
            if np.iterable(v) and not isinstance(v, str):
                vv = set(v)
                mask &= obs[k].isin(vv).to_numpy()
                desc_parts.append(f"{k}∈{list(vv)}")
            else:
                mask &= (obs[k] == v).to_numpy()
                desc_parts.append(f"{k}={v}")
        if mask.sum() == 0:
            raise ValueError("Filter resulted in 0 cells.")
        obs_df = adata.obs[mask].copy()
        filter_text = "; ".join(desc_parts)
    else:
        obs_df = adata.obs.copy()
        filter_text = "None"

    totals = (
        obs_df.groupby([patient, groupby], observed=True)
        .size()
        .reset_index(name="total_cells")
    )

    kept_bins = totals[totals["total_cells"] >= min_cells]
    dropped_count = len(totals) - len(kept_bins)
    
    target_counts = (
        obs_df[obs_df[target_col] == target_category]
        .groupby([patient, groupby], observed=True)
        .size()
        .reset_index(name="target_count")
    )

    df = kept_bins.merge(target_counts, on=[patient, groupby], how="left")
    df["target_count"] = df["target_count"].fillna(0)
    
    df["fraction"] = df["target_count"] / df["total_cells"]
    
    ycol = "fraction"

    if symbol_by and symbol_by in obs_df.columns:
        sym_mode = (
            obs_df.groupby([patient, groupby], observed=True)[symbol_by]
            .agg(lambda x: x.mode()[0] if not x.mode().empty else np.nan)
            .reset_index().rename(columns={symbol_by: "symbol_cat"})
        )
        df = df.merge(sym_mode, on=[patient, groupby], how="left")
    else:
        df["symbol_cat"] = None

    present_groups = df[groupby].unique()
    
    if order is None:
        if pd.api.types.is_categorical_dtype(adata.obs[groupby]):
            cats = adata.obs[groupby].cat.categories
            group_order = [c for c in cats if c in present_groups]
        else:
            group_order = sorted(present_groups)
    else:
        group_order = [g for g in order if g in present_groups]
        
    if len(group_order) < 1:
        raise ValueError("No groups left to plot (check filtering or order list).")

    def _get_color(g):
        if palette and g in palette: return palette[g]
        if f"{groupby}_colors" in adata.uns:
            if pd.api.types.is_categorical_dtype(adata.obs[groupby]):
                all_cats = list(adata.obs[groupby].cat.categories)
                if g in all_cats:
                    idx = all_cats.index(g)
                    if idx < len(adata.uns[f"{groupby}_colors"]):
                        return adata.uns[f"{groupby}_colors"][idx]
        return "#333333"
        
    group_colors = {g: _get_color(g) for g in group_order}

    if symbol_by:
        cats_sym = df["symbol_cat"].dropna().unique()
        if symbol_map is None:
            markers = ["o", "X", "^", "s", "D", "P", "*", "v", "<", ">"]
            symbol_map = {c: markers[i % len(markers)] for i, c in enumerate(sorted(cats_sym))}
        
        sym_sorted = sorted(symbol_map.keys())
        def _sym_offset(cat):
            if cat not in sym_sorted: return 0
            idx = sym_sorted.index(cat)
            if idx == 0: return 0
            direction = -1 if idx % 2 != 0 else 1
            mag = (idx + 1) // 2
            return direction * mag * symbol_separation
    else:
        symbol_map = {}
        def _sym_offset(c): return 0

    stats_data = []
    if pairs == "all":
        test_pairs = list(combinations(group_order, 2))
    elif isinstance(pairs, list):
        test_pairs = pairs
    else:
        test_pairs = []

    significant_results = []
    for g1, g2 in test_pairs:
        if g1 not in group_order or g2 not in group_order: continue
        
        vals1 = df.loc[df[groupby] == g1, ycol].values
        vals2 = df.loc[df[groupby] == g2, ycol].values
        
        if len(vals1) > 0 and len(vals2) > 0:
            try:
                U, p = mannwhitneyu(vals1, vals2, alternative=alternative)
            except ValueError:
                p = 1.0
            
            stats_data.append({"g1": g1, "g2": g2, "p": p, "n1": len(vals1), "n2": len(vals2)})
            
            if p < p_cutoff:
                if p < 0.0001: star = "****"
                elif p < 0.001: star = "***"
                elif p < 0.01:  star = "**"
                else:           star = "*"
                significant_results.append((g1, g2, p, star))

    if figsize is None:
        figsize = (max(3, len(group_order) * 1.2), 5)
        
    fig, ax = plt.subplots(figsize=figsize, dpi=120)

    plot_data = [df.loc[df[groupby]==g, ycol].values for g in group_order]
    
    bp = ax.boxplot(plot_data, positions=range(len(group_order)), 
                    widths=0.6, patch_artist=False, 
                    showfliers=False,
                    medianprops={'color': 'black', 'linewidth': 1.5},
                    boxprops={'linewidth': 1.2},
                    whiskerprops={'linewidth': 1.2},
                    capprops={'linewidth': 1.2})

    rng = np.random.default_rng(random_seed)
    
    for i, g in enumerate(group_order):
        sub = df[df[groupby] == g]
        y_vals = sub[ycol].values
        cats = sub["symbol_cat"].values
        
        x_vals = np.full(len(y_vals), i, dtype=float) + rng.uniform(-jitter, jitter, size=len(y_vals))
        
        for j in range(len(y_vals)):
            marker = symbol_map.get(cats[j], "o") if symbol_by else "o"
            offset = _sym_offset(cats[j]) if symbol_by else 0
            ax.scatter(x_vals[j] + offset, y_vals[j], 
                       marker=marker, color=group_colors[g], 
                       alpha=0.8, s=40, edgecolors="white", linewidth=0.5)

    ax.set_xticks(range(len(group_order)))
    ax.set_xticklabels([f"{g}\n(n={len(df[df[groupby]==g])})" for g in group_order])
    ax.set_ylabel(f"Fraction of {target_category}")
    
    title_str = f"Fraction: {target_category} in {target_col}\n"
    if filter_dict:
        title_str += f"(Subset: {filter_text})"
    ax.set_title(title_str, fontsize=10)
    
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    if significant_results:
        y_max = df[ycol].max()
        y_min = 0 
        y_range = y_max - y_min if y_max != y_min else 0.1
        
        step_h = y_range * 0.08
        text_offset = y_range * 0.02
        
        g_idx = {g: i for i, g in enumerate(group_order)}
        
        bars_to_draw = []
        for g1, g2, p, star in significant_results:
            i1, i2 = g_idx[g1], g_idx[g2]
            if i1 > i2: i1, i2 = i2, i1
            dist = abs(i2 - i1)
            bars_to_draw.append({'i1': i1, 'i2': i2, 'star': star, 'dist': dist})
        
        bars_to_draw.sort(key=lambda x: x['dist'])

        current_heights = [y_max + (y_range*0.05)] * len(group_order)
        
        for b in bars_to_draw:
            i1, i2 = b['i1'], b['i2']
            base_h = max(current_heights[i1 : i2+1])
            bar_h = base_h + step_h
            
            line_x = [i1, i1, i2, i2]
            line_y = [base_h + (step_h*0.3), bar_h, bar_h, base_h + (step_h*0.3)]
            
            ax.plot(line_x, line_y, lw=1, c="black")
            ax.text((i1+i2)/2, bar_h + text_offset, b['star'], 
                    ha='center', va='bottom', color='black', fontsize=10)
            
            new_h = bar_h + step_h
            for x in range(i1, i2+1):
                current_heights[x] = new_h

        ax.set_ylim(bottom=0, top=max(current_heights) + (y_range*0.1))
    else:
        ax.set_ylim(bottom=0)

    plt.tight_layout()

    if symbol_by:
        handles = []
        for c, m in symbol_map.items():
            handles.append(Line2D([0], [0], marker=m, color='w', label=c, 
                                  markerfacecolor='k', markersize=8))
        ax.legend(handles=handles, title=symbol_by, loc='upper left', bbox_to_anchor=(1,1), frameon=False)

    if report:
        print(f"--- Report for {target_category} Fraction ---")
        if filter_dict:
            print(f"Subset filter: {filter_text}")
        print(f"Groups: {group_order}")
        print(f"Dropped small bins (<{min_cells} total cells): {dropped_count}")
        if not significant_results:
            print("Significant pairs: None")
        else:
            print("Significant pairs (p < 0.05):")
            for r in significant_results:
                print(f"  {r[0]} vs {r[1]}: p={r[2]:.2e} ({r[3]})")

    if show:
        plt.show()

    out_stats = pd.DataFrame(stats_data)
    out_df = df[[patient, groupby, ycol, "total_cells", "target_count"]].rename(columns={groupby: "group"})

    if return_fig:
        return out_df, out_stats, (fig, ax)
    return out_df, out_stats
