"""peptide_dotplots_batch.py: protein x dataset peptide-count dot plots for the parsimony (greedy set
cover) protein set, for every match CSV in --input-dir and every custom_taxonomic_label in it.
Writes <stem>__<label>__dotplot_clustered.<ext> and <stem>__<label>__peptide_table.csv
(each matched peptide, its assigned protein, unique or shared, and whether the protein is shown).

Rows: the top N proteins (default 30). Columns: datasets with at least MIN_PEP peptides (default 2)
for at least one of those proteins.

  python peptide_dotplots_batch.py --input-dir Match_results/ --output-dir dotplots/ --top-n 40

Needs: pandas numpy plotly scipy kaleido pillow
"""

import argparse
import io
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from PIL import Image
from scipy.cluster.hierarchy import linkage, leaves_list


def _publication_colorscale(name, upper=0.9):
    """Sample `name` over [0, upper] so the pale/yellow end (invisible on white) is never used."""
    from plotly.colors import sample_colorscale
    pts = [i / 8 for i in range(9)]
    cols = sample_colorscale(name, [p * upper for p in pts])
    return [[p, c] for p, c in zip(pts, cols)]


# ---------------------------------------------------------------------------
# Protein-name cleanup
# ---------------------------------------------------------------------------

def clean_protein_name(raw):
    """Turn a description like 'VTDB \u2014 Vitamin D-binding protein' into
    just 'Vitamin D-binding protein': drop a trailing bracketed/parenthesised
    species annotation, then repeatedly drop leading short gene/protein codes
    followed by a dash (handles duplicated codes like 'ACC \u2014 ACC \u2014 Name').
    Accepts a plain hyphen, en-dash, or em-dash as the separator, since
    different sources use different characters here."""
    if not raw:
        return raw
    name = str(raw).strip()
    name = re.sub(r"\s*[\[\(][^\[\]\(\)]{2,80}[\]\)]\s*$", "", name).strip()
    for _ in range(3):
        m = re.match(r"^([A-Za-z0-9_.]{2,20})\s+[-\u2013\u2014]\s+(.+)$", name)
        if not m:
            break
        name = m.group(2).strip()
    return name


# ---------------------------------------------------------------------------
# Parsimony (greedy set cover); it
# also returns the peptide -> assigned-protein map, since that assignment is
# both what determines the dot plot's rows *and* what goes in the peptide
# table's "protein match" column.
# ---------------------------------------------------------------------------

def greedy_set_cover(peptide_to_proteins):
    """Returns (selected_proteins, assignment) where `assignment` maps each
    peptide to the protein that "claimed" it: the protein selected (in
    greedy order) that first covered that peptide."""
    uncovered = set(peptide_to_proteins.keys())
    prot_map = defaultdict(set)
    for pep, prots in peptide_to_proteins.items():
        for p in prots:
            prot_map[p].add(pep)

    selected = []
    assignment = {}
    while uncovered:
        # sorted(): deterministic tie-break (alphabetical accession) so runs are reproducible
        best = max(sorted(prot_map), key=lambda p: len(prot_map[p] & uncovered))
        newly_covered = prot_map[best] & uncovered
        if not newly_covered:
            break
        selected.append(best)
        for pep in newly_covered:
            assignment[pep] = best
        uncovered -= newly_covered
    return selected, assignment


# ---------------------------------------------------------------------------
# Build the protein x dataset matrix used for the dot plot, plus everything
# needed for the peptide table (pep -> matching proteins, pep -> assigned
# protein, protein name lookup).
# ---------------------------------------------------------------------------

def build_protein_dataset_matrix(df, label, top_n=30, min_peptides=2, max_datasets=None):
    """
    Returns a dict with:
      piv_sub    : DataFrame (proteins x datasets) of unique-peptide counts,
                   restricted to the top-N parsimony proteins and to datasets
                   with >= min_peptides for at least one of those proteins,
                   further capped to the max_datasets most abundant of those
                   (by total peptides across the top-N proteins) if given.
      y_labels   : row labels "ACC  -  name [proteome]"
      hover      : 2D list of hover strings, same shape as piv_sub.
      pep_to_prots : dict peptide -> set of all matching proteins (for this label)
      assignment   : dict peptide -> protein assigned by the parsimony algorithm
      name_lookup  : dict protein accession -> cleaned protein name

    Returns None if there isn't enough data.
    """
    sub = df[df["custom_taxonomic_label"] == label].copy() if label else df.copy()
    if "match_type" not in sub.columns or "matched_protein" not in sub.columns:
        return None
    matched = sub[sub["match_type"] != "no_match"].copy()
    if matched.empty or "Dataset" not in matched.columns:
        return None

    def lookup(col):
        if col not in matched.columns:
            return {}
        tmp = matched.dropna(subset=["matched_protein", col])
        return dict(zip(tmp["matched_protein"], tmp[col]))

    name_lookup = {acc: clean_protein_name(n) for acc, n in lookup("protein_name").items()}
    species_lookup = lookup("protein_species")
    proteome_id_lu = lookup("proteome_id")
    proteome_name_lu = lookup("proteome_name")

    # total peptide coverage per protein, used to rank the parsimony set
    prot_coverage = (
        matched.groupby("matched_protein")["peptide"]
               .nunique().reset_index()
               .rename(columns={"peptide": "n_peptides"})
               .sort_values("n_peptides", ascending=False)
    )

    # peptide -> set of matching proteins, for this label
    pep_to_prots = defaultdict(set)
    for pep, prot in zip(matched["peptide"], matched["matched_protein"]):
        pep_to_prots[pep].add(prot)

    # parsimony / greedy set cover, with peptide -> assigned-protein map
    parsimony_proteins, assignment = greedy_set_cover(pep_to_prots)
    if not parsimony_proteins:
        return None

    pars_df = (
        prot_coverage[prot_coverage["matched_protein"].isin(parsimony_proteins)]
        .sort_values("n_peptides", ascending=False)
    )
    # Collapse isoforms: parsimony proteins that share the same cleaned name become ONE
    # row (representative = the accession with most peptides). Without this, distinct
    # accessions with identical names land on the same y-label and their dots overlap
    # (the darker "dot inside a dot").
    pars_accs = pars_df["matched_protein"].tolist()          # best-first
    name_to_accs = {}
    for acc in pars_accs:
        name_to_accs.setdefault(name_lookup.get(acc) or acc, []).append(acc)
    acc_groups = {accs[0]: accs for accs in name_to_accs.values()}
    acc_to_rep = {a: rep for rep, accs in acc_groups.items() for a in accs}
    top_prots = list(acc_groups)[:top_n]
    if not top_prots:
        return None

    # protein x dataset peptide-count pivot -- restricted to peptides in the
    # dataset that were actually ASSIGNED to that protein by the parsimony
    # algorithm, so a peptide shared between two top-N proteins is only
    # counted once (toward its assigned protein), not in both cells.
    pep_dataset = matched[["peptide", "Dataset"]].drop_duplicates().copy()
    pep_dataset["assigned_protein"] = pep_dataset["peptide"].map(assignment).map(acc_to_rep)
    pep_dataset = pep_dataset.dropna(subset=["assigned_protein"])

    counts = (
        pep_dataset.groupby(["assigned_protein", "Dataset"])["peptide"]
                   .nunique().reset_index().rename(columns={"peptide": "n"})
    )
    piv = (
        counts.pivot(index="assigned_protein", columns="Dataset", values="n")
              .fillna(0).astype(int)
    )
    piv_sub = piv.loc[piv.index.isin(top_prots)].reindex(top_prots).fillna(0).astype(int)

    # keep a dataset iff it gives >= min_peptides peptides to at least one
    # of the top-N proteins (rather than "top 30 datasets by total")
    keep_cols = [c for c in piv_sub.columns if piv_sub[c].max() >= min_peptides]
    if not keep_cols:
        return None
    piv_sub = piv_sub[keep_cols]

    # optionally cap to the N most abundant remaining datasets (by total
    # peptides across the top-N proteins), for a cleaner publication figure
    if max_datasets is not None and piv_sub.shape[1] > max_datasets:
        col_totals = piv_sub.sum(axis=0).sort_values(ascending=False)
        piv_sub = piv_sub[col_totals.head(max_datasets).index.tolist()]
        # proteins with no peptides left in the kept datasets would be empty rows
        piv_sub = piv_sub.loc[piv_sub.sum(axis=1) > 0]

    # row labels: protein name only (no species tag) -- accession is dropped
    # from the visible label (it's still in hover text and every CSV output)
    # since two proteins can share the same cleaned name, this can make
    # otherwise-distinct rows look identical; the proteome tag helps
    # disambiguate, but check hover / the peptide table if a name is unclear
    y_labels = []
    for acc in piv_sub.index:
        pname = str(name_lookup.get(acc, "") or "")
        label = pname if pname else acc  # fall back to accession only if no name is known
        if len(label) > 45:
            label = label[:42] + "\u2026"
        y_labels.append(label)       # species / proteome are in the hover text and peptide table

    dash = "\u2014"
    hover = []
    for i, acc in enumerate(piv_sub.index):
        row_hover = []
        for j, ds in enumerate(piv_sub.columns):
            n_pep = piv_sub.loc[acc, ds]
            row_hover.append(
                f"Protein: {acc}<br>Name: {name_lookup.get(acc, '') or dash}"
                f"<br>Accessions: {', '.join(acc_groups.get(acc, [acc]))}"
                f"<br>Species: {species_lookup.get(acc, '') or dash}"
                f"<br>Reference proteome: "
                f"{proteome_name_lu.get(acc, '') or proteome_id_lu.get(acc, '') or dash}"
                f"<br>Dataset: {ds}<br>Peptides: {n_pep}"
            )
        hover.append(row_hover)

    return {
        "piv_sub": piv_sub,
        "y_labels": y_labels,
        "hover": hover,
        "pep_to_prots": pep_to_prots,
        "assignment": assignment,
        "name_lookup": name_lookup,
        "acc_groups": acc_groups,
    }


# ---------------------------------------------------------------------------
# Peptide-level table: protein match used (parsimony assignment) + unique flag
# ---------------------------------------------------------------------------

def build_peptide_table(pep_to_prots, assignment, name_lookup, dotplot_proteins):
    """One row per peptide (for this label):
      peptide, n_proteins_matched, unique, assigned_protein,
      assigned_protein_name, in_dotplot
    `unique` = peptide matches exactly one protein overall.
    `in_dotplot` = the assigned protein is one of the rows actually shown
    in this dot plot (i.e. made the top-N cut and survived any dataset
    filtering upstream doesn't affect rows, only columns, so this is just
    membership in the top-N protein set)."""
    dotplot_set = set(dotplot_proteins)
    rows = []
    for pep, prots in pep_to_prots.items():
        n_matches = len(prots)
        assigned = assignment.get(pep)
        row = {
            "peptide": pep,
            "n_proteins_matched": n_matches,
            "unique": n_matches == 1,
            "assigned_protein": assigned,
            "assigned_protein_name": name_lookup.get(assigned, "") if assigned else "",
            "in_dotplot": assigned in dotplot_set if assigned else False,
        }
        rows.append(row)

    table = pd.DataFrame(rows)
    if not table.empty:
        table = table.sort_values(["in_dotplot", "unique", "peptide"],
                                   ascending=[False, False, True])
    return table


# ---------------------------------------------------------------------------
# Dot plot figure (clustered)
# ---------------------------------------------------------------------------

def _log_colorbar_ticks(max_n):
    tick_vals, tick_text = [], []
    n = 1
    while n <= max(max_n, 1):
        tick_vals.append(np.log10(n + 1))
        tick_text.append(str(n))
        n *= 10
    if max_n and tick_vals[-1] < np.log10(max_n + 1):
        tick_vals.append(np.log10(max_n + 1))
        tick_text.append(str(max_n))
    return tick_vals, tick_text


def _layout_dims(y_labels, n_cols, tick_fontsize, col_width=28, row_height=24,
                  right_margin=140, top_margin=70, bottom_margin=160,
                  min_plot_width=300):
    """Shared width/height/margin calculation, so the total figure width
    always includes room for the left margin (driven by row-label length)
    PLUS the actual plot area PLUS the colorbar."""
    max_label_len = max((len(l) for l in y_labels), default=10)
    left_margin = min(650, max(160, int(max_label_len * tick_fontsize * 0.62) + 40))
    plot_width = max(min_plot_width, col_width * n_cols)
    width = left_margin + plot_width + right_margin
    height = max(350, row_height * len(y_labels) + top_margin + bottom_margin)
    margin = dict(t=top_margin, b=bottom_margin, l=left_margin, r=right_margin - 100)
    return width, height, margin


#def cluster_order(piv_sub):
#    """Row/col order from hierarchical clustering using cosine distance."""
#    z = np.log10(piv_sub.values.astype(float) + 1)
#
#    # Use cosine metric to cluster by abundance profile patterns rather than raw magnitude
#    row_order = (
#        list(leaves_list(linkage(z, method="average", metric="cosine")))
#        if z.shape[0] > 2
#        else list(range(z.shape[0]))
#    )
#    col_order = (
#        list(leaves_list(linkage(z.T, method="average", metric="cosine")))
#        if z.shape[1] > 2
#        else list(range(z.shape[1]))
#    )
#
#    return row_order, col_order

#def cluster_order(piv_sub):
#    """Row/col order from hierarchical clustering on log-transformed counts.
#    Handles zero vectors cleanly to avoid non-finite distance matrix errors."""
#    z = np.log10(piv_sub.values.astype(float) + 1)
#    
#    # 1. Row ordering
#    if z.shape[0] > 2:
#        # Keep non-zero rows for linkage calculation
#        row_mask = (z.sum(axis=1) > 0)
#        if row_mask.sum() > 2:
#            z_row = z[row_mask]
#            # Replace any NaNs/Infs that might arise from edge cases
#            linkage_matrix = linkage(z_row, method="average", metric="cosine")
#            linkage_matrix = np.nan_to_num(linkage_matrix)
#            sub_order = leaves_list(linkage_matrix)
#            
#            # Map back to original row indices
#            valid_indices = np.where(row_mask)[0]
#            zero_indices = np.where(~row_mask)[0]
#            row_order = list(valid_indices[sub_order]) + list(zero_indices)
#        else:
#            row_order = list(range(z.shape[0]))
#    else:
#        row_order = list(range(z.shape[0]))
#
#    # 2. Column ordering
#    if z.shape[1] > 2:
#        col_mask = (z.sum(axis=0) > 0)
#        if col_mask.sum() > 2:
#            z_col = z[:, col_mask]
#            linkage_matrix = linkage(z_col.T, method="average", metric="cosine")
#            linkage_matrix = np.nan_to_num(linkage_matrix)
#            sub_order = leaves_list(linkage_matrix)
#            
#            valid_indices = np.where(col_mask)[0]
#            zero_indices = np.where(~col_mask)[0]
#            col_order = list(valid_indices[sub_order]) + list(zero_indices)
#        else:
#            col_order = list(range(z.shape[1]))
#    else:
#        col_order = list(range(z.shape[1]))
#
#    return row_order, col_order

from scipy.cluster.hierarchy import linkage, leaves_list, optimal_leaf_ordering

def cluster_order(piv_sub):
    """Cluster datasets by protein profile similarity, but orient rows 
    so high-abundance proteins remain near the top."""
    z = np.log10(piv_sub.values.astype(float) + 1)
    
    # 1. Row ordering (Proteins)
    if z.shape[0] > 2:
        row_mask = (z.sum(axis=1) > 0)
        if row_mask.sum() > 2:
            z_row = z[row_mask]
            link = linkage(z_row, method="average", metric="cosine")
            link = np.nan_to_num(link)
            
            # Re-orient tree branches so similar rows are adjacent, 
            # prioritizing overall abundance trajectory
            link_opt = optimal_leaf_ordering(link, z_row)
            sub_order = leaves_list(link_opt)
            
            valid_indices = np.where(row_mask)[0]
            zero_indices = np.where(~row_mask)[0]
            row_order = list(valid_indices[sub_order]) + list(zero_indices)
            
            # Flip row order if the top-most row isn't the highest abundance
            if piv_sub.iloc[row_order[0]].sum() < piv_sub.iloc[row_order[-1]].sum():
                row_order.reverse()
        else:
            row_order = np.argsort(-piv_sub.sum(axis=1).values).tolist()
    else:
        row_order = np.argsort(-piv_sub.sum(axis=1).values).tolist()

    # 2. Column ordering (Datasets clustered by protein presence)
    if z.shape[1] > 2:
        col_mask = (z.sum(axis=0) > 0)
        if col_mask.sum() > 2:
            z_col = z[:, col_mask]
            link_col = linkage(z_col.T, method="average", metric="cosine")
            link_col = np.nan_to_num(link_col)
            
            # Group datasets with similar protein presence patterns together
            sub_order_col = leaves_list(link_col)
            
            valid_indices = np.where(col_mask)[0]
            zero_indices = np.where(~col_mask)[0]
            col_order = list(valid_indices[sub_order_col]) + list(zero_indices)
        else:
            col_order = list(range(z.shape[1]))
    else:
        col_order = list(range(z.shape[1]))

    return row_order, col_order


def make_dotplot_figure(piv_sub, y_labels, hover, title, *,
                         colorscale="Viridis", font_family="Arial",
                         title_fontsize=20, tick_fontsize=13,
                         colorbar_fontsize=13, x_tick_step=1, max_marker_size=20,
                         single_colour="#0072B2"):
    """Bubble/dot-plot: peptide count is encoded as both marker size and
    color (log scale), and zero-count cells are simply blank rather than a
    washed-out background color.
    """
    x_labels = piv_sub.columns.tolist()
    vals = piv_sub.values
    log_vals = np.log10(vals.astype(float) + 1)
    max_log = float(log_vals.max()) if log_vals.size else 1.0
    max_n = int(vals.max()) if vals.size else 0

    xs, ys, sizes, colors, hover_text, border_colors, border_widths = [], [], [], [], [], [], []
    for i, _acc in enumerate(piv_sub.index):
        for j, ds in enumerate(x_labels):
            v = vals[i, j]
            if v <= 0:
                continue
            xs.append(ds)
            ys.append(y_labels[i])
            lv = log_vals[i, j]
            sizes.append(4 + (lv / max_log if max_log else 0) * max_marker_size)
            colors.append(lv)
            hover_text.append(hover[i][j])
            border_colors.append("#888")
            border_widths.append(0.6)

    tick_vals, tick_text = _log_colorbar_ticks(max_n)
    x_tickvals = x_labels if x_tick_step <= 1 else x_labels[::x_tick_step]

    if single_colour:
        # size carries the count (log-scaled); one Okabe-Ito colour, plus a size legend
        fig = go.Figure(go.Scatter(
            x=xs, y=ys, mode="markers", showlegend=False,
            marker=dict(size=sizes, sizemode="diameter", color=single_colour, opacity=0.8,
                        line=dict(width=border_widths, color=border_colors)),
            customdata=hover_text, hovertemplate="%{customdata}<extra></extra>",
        ))
        legend_ns = sorted({1, 10, 100, 1000, max_n} & set(range(1, max_n + 1))) if max_n else [1]
        if max_n and max_n not in legend_ns:
            legend_ns.append(max_n)
        legend_ns = [n for n in legend_ns if n == 1 or n == max_n or n in (10, 100, 1000)]
        for n in legend_ns:
            size = 4 + (np.log10(n + 1) / max_log if max_log else 0) * max_marker_size
            fig.add_trace(go.Scatter(
                x=[None], y=[None], mode="markers", name=f"{n:,}",
                marker=dict(size=size, sizemode="diameter", color=single_colour, opacity=0.8,
                            line=dict(width=0.6, color="#888")),
                hoverinfo="skip"))
        fig.update_layout(showlegend=True, legend=dict(
            title=dict(text="Peptides", font=dict(size=colorbar_fontsize + 1)),
            font=dict(size=colorbar_fontsize, family=font_family),
            itemsizing="trace", yanchor="top", y=1.0, xanchor="left", x=1.01,
            bgcolor="rgba(255,255,255,0)", tracegroupgap=6))
    else:
        fig = go.Figure(go.Scatter(
            x=xs, y=ys, mode="markers",
            marker=dict(
                size=sizes, sizemode="diameter",
                color=colors, colorscale=_publication_colorscale(colorscale),
                line=dict(width=border_widths, color=border_colors),
                colorbar=dict(title="Peptides", thickness=12,
                              tickvals=tick_vals, ticktext=tick_text,
                              tickfont=dict(size=colorbar_fontsize, family=font_family),
                              title_font=dict(size=colorbar_fontsize + 1, family=font_family)),
            ),
            customdata=hover_text,
            hovertemplate="%{customdata}<extra></extra>",
        ))

    width, height, margin = _layout_dims(y_labels, len(piv_sub.columns), tick_fontsize)

    fig.update_layout(
        title=dict(text=title, font=dict(size=title_fontsize, family=font_family)),
        font=dict(family=font_family),
        paper_bgcolor="white",
        plot_bgcolor="white",
        xaxis=dict(
            categoryorder="array", categoryarray=x_labels,
            tickmode="array", tickvals=x_tickvals,
            tickangle=-45, tickfont=dict(size=tick_fontsize, family=font_family),
            showgrid=True, gridcolor="#eee",
        ),
        yaxis=dict(
            categoryorder="array", categoryarray=y_labels,
            autorange="reversed",
            tickfont=dict(size=tick_fontsize, family=font_family),
            showgrid=True, gridcolor="#eee",
        ),
        margin=margin,
        height=height,
        width=width,
    )
    return fig


def make_clustered_dotplot_figure(piv_sub, y_labels, hover, title, **style_kwargs):
    row_order, col_order = cluster_order(piv_sub)
    piv_ord = piv_sub.iloc[row_order, col_order]
    y_ord = [y_labels[i] for i in row_order]
    hover_ord = [[hover[i][j] for j in col_order] for i in row_order]
    return make_dotplot_figure(piv_ord, y_ord, hover_ord, title, **style_kwargs)


# ---------------------------------------------------------------------------
# Static image export
# ---------------------------------------------------------------------------

VALID_FORMATS = {"png", "jpeg", "jpg", "tiff", "tif", "svg", "pdf"}
RASTER_FORMATS = {"png", "jpeg", "jpg", "tiff", "tif"}


def save_figure(fig, out_path_no_ext, formats, scale=2):
    """Render `fig` to each format in `formats`, writing <out_path_no_ext>.<ext>.

    - png/jpeg/tiff are raster: rendered once to PNG bytes at the given
      `scale` (kaleido), then jpeg/tiff are converted from that with Pillow
      (kaleido doesn't emit TIFF directly).
    - svg/pdf are vector: rendered directly, so `scale` doesn't apply.

    Requires the 'kaleido' package, and 'pillow' for the TIFF conversion.
    """
    written = []
    formats = [f.lower().lstrip(".") for f in formats]

    png_bytes = None
    if any(f in RASTER_FORMATS for f in formats):
        png_bytes = fig.to_image(format="png", scale=scale)

    for fmt in formats:
        if fmt not in VALID_FORMATS:
            print(f"    \u26a0 unknown format '{fmt}', skipping")
            continue

        if fmt == "png":
            path = out_path_no_ext.with_suffix(".png")
            path.write_bytes(png_bytes)
        elif fmt in ("jpeg", "jpg"):
            path = out_path_no_ext.with_suffix(".jpg" if fmt == "jpg" else ".jpeg")
            img = Image.open(io.BytesIO(png_bytes)).convert("RGB")  # jpeg has no alpha
            img.save(path, format="JPEG", quality=95)
        elif fmt in ("tiff", "tif"):
            path = out_path_no_ext.with_suffix(".tiff" if fmt == "tiff" else ".tif")
            img = Image.open(io.BytesIO(png_bytes))
            img.save(path, format="TIFF")
        else:  # svg / pdf -- rendered directly, no scale/resolution concept
            path = out_path_no_ext.with_suffix(f".{fmt}")
            path.write_bytes(fig.to_image(format=fmt))

        written.append(path)

    return written


# ---------------------------------------------------------------------------
# Per-file / batch processing
# ---------------------------------------------------------------------------

def process_file(csv_path, output_dir, top_n, min_peptides, max_datasets, formats, scale,
                  style_kwargs):
    print(f"Loading {csv_path.name} \u2026")
    try:
        df = pd.read_csv(csv_path, low_memory=False)
    except Exception:
        df = pd.read_csv(csv_path, low_memory=False, on_bad_lines="warn", engine="python")
        print("  \u26a0 some malformed rows were skipped.")

    if "custom_taxonomic_label" in df.columns:
        labels = sorted(df["custom_taxonomic_label"].dropna().unique().tolist())
    else:
        labels = [None]

    stem = csv_path.stem

    for label in labels:
        label_name = label if label else "All"
        result = build_protein_dataset_matrix(
            df, label, top_n=top_n, min_peptides=min_peptides, max_datasets=max_datasets
        )
        if result is None:
            print(f"  [{label_name}] not enough data for a plot, skipping.")
            continue

        safe_label = str(label_name).replace(" ", "_").replace("/", "_")

        title = (
            f"<b>{label_name}</b>: peptides per protein \u00d7 dataset<br>"
            f"<sup>parsimony set, top {top_n} proteins; dot size = log peptide count; "
            f"rows and columns hierarchically clustered</sup>"
        )
        fig = make_clustered_dotplot_figure(
            result["piv_sub"], result["y_labels"], result["hover"], title, **style_kwargs
        )

        img_stem = output_dir / f"{stem}__{safe_label}__dotplot_clustered"
        written = save_figure(fig, img_stem, formats, scale=scale)

        table = build_peptide_table(
            result["pep_to_prots"], result["assignment"], result["name_lookup"],
            dotplot_proteins=[a for rep in result["piv_sub"].index
                              for a in result["acc_groups"].get(rep, [rep])],
        )
        table_path = output_dir / f"{stem}__{safe_label}__peptide_table.csv"
        table.to_csv(table_path, index=False)

        img_names = ", ".join(p.name for p in written)
        n_unique = int(table["unique"].sum()) if not table.empty else 0
        print(
            f"  [{label_name}] wrote {img_names}, {table_path.name} "
            f"({result['piv_sub'].shape[0]} proteins x {result['piv_sub'].shape[1]} datasets, "
            f"{len(table)} peptides, {n_unique} unique)"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                      formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-dir", required=True,
                         help="Folder containing match CSV files")
    parser.add_argument("--output-dir", required=True,
                         help="Folder to write dot plot images and peptide tables into")
    parser.add_argument("--top-n", type=int, default=25,
                         help="Number of top parsimony proteins for the y-axis (default: 30)")
    parser.add_argument("--min-peptides", type=int, default=2,
                         help="Minimum peptides a dataset must contribute to at least one "
                              "top-N protein to be kept as a column (default: 2)")
    parser.add_argument("--max-datasets", type=int, default=None,
                         help="Cap the number of dataset columns shown, keeping the ones "
                              "with the highest total peptide count (summed across the "
                              "top-N proteins) after the --min-peptides filter is applied. "
                              "Default: no cap.")
    parser.add_argument("--pattern", default="*.csv",
                         help="Glob pattern for input files within --input-dir (default: *.csv)")
    parser.add_argument("--formats", default="png,jpeg,tiff",
                         help="Comma-separated output formats: png, jpeg, tiff, svg, pdf "
                              "(default: png,jpeg,tiff). For a journal submission, svg or "
                              "pdf (vector, no resolution loss when resized) is usually the "
                              "better choice -- e.g. --formats pdf,png")
    parser.add_argument("--scale", type=float, default=None,
                         help="Resolution multiplier for raster formats (png/jpeg/tiff). "
                              "Ignored for svg/pdf. Overridden by --dpi if both are given.")
    parser.add_argument("--dpi", type=float, default=600,
                         help="Target DPI for raster formats, converted to a kaleido scale "
                              "factor assuming a 96-dpi base figure (default: 600). "
                              "Ignored for svg/pdf.")
    parser.add_argument("--single-colour", default="#0072B2",
                         help="One marker colour (size alone encodes the count, with a size legend). "
                              "Pass 'none' to use --colorscale instead (default: #0072B2, Okabe-Ito blue).")
    parser.add_argument("--colorscale", default="Viridis",
                         help="Plotly colorscale name, e.g. Blues, Viridis, Cividis, YlGnBu "
                              "(default: Viridis, sampled over its darker 90%%). Viridis/Cividis are colorblind-safe and give "
                              "more contrast at low values than Blues.")
    parser.add_argument("--font-family", default="Arial",
                         help="Font family for titles/labels/colorbar (default: Arial)")
    parser.add_argument("--title-fontsize", type=int, default=20, help="Title font size (default: 16)")
    parser.add_argument("--tick-fontsize", type=int, default=13,
                         help="Axis tick label font size (default: 10)")
    parser.add_argument("--colorbar-fontsize", type=int, default=13,
                         help="Colorbar label font size (default: 10)")
    parser.add_argument("--x-tick-step", type=int, default=1,
                         help="Show every Nth dataset label on the x-axis to reduce clutter "
                              "when there are many datasets (default: 1, show all)")
    args = parser.parse_args()

    scale = args.scale if args.scale is not None else args.dpi / 96.0
    style_kwargs = dict(
        colorscale=args.colorscale,
        single_colour=None if args.single_colour.lower() == "none" else args.single_colour,
        font_family=args.font_family,
        title_fontsize=args.title_fontsize,
        tick_fontsize=args.tick_fontsize,
        colorbar_fontsize=args.colorbar_fontsize,
        x_tick_step=args.x_tick_step,
    )

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    formats = [f.strip() for f in args.formats.split(",") if f.strip()]

    csv_files = sorted(input_dir.glob(args.pattern))
    if not csv_files:
        print(f"No files matching '{args.pattern}' found in {input_dir}")
        return

    for csv_path in csv_files:
        process_file(csv_path, output_dir, args.top_n, args.min_peptides, args.max_datasets,
                     formats, scale, style_kwargs)


if __name__ == "__main__":
    main()
