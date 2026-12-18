#!/usr/bin/env python3
"""
sankey_per_dataset.py

Interactive Sankey diagram per dataset showing the taxonomic composition
of foreign peptides: Domain -> Phylum -> Custom Label.

Output: Figures/sankey_per_dataset.html
  A single HTML file with a dropdown that lets you browse all datasets.
  Colors follow the domain (Eukaryota = blue, Bacteria = orange,
  Viruses = aqua, Archaea = yellow).

Usage:
    python sankey_per_dataset.py
"""

from pathlib import Path as _Path
_ROOT = _Path(__file__).resolve().parents[1]  # repo root
import json
import os
import sys

import pandas as pd

# --- Paths ---
INPUT_CSV = str(_ROOT / "Labelled_results" / "all_datasets_labelled.csv")
META_CSV = str(_ROOT / "Text_mining_results" / "metadata_simplified.csv")
OUTPUT_DIR = "Figures"
OUTPUT_FILE = os.path.join(OUTPUT_DIR, "sankey_per_dataset.html")

# --- Grouping limits ---
TOP_N_PHYLUM = 8   # phyla shown before collapsing remainder to "Other (phylum)"
TOP_N_LABEL = 12   # custom labels shown before collapsing to "Other (label)"

# Calm colour-blind-safe palette: Paul Tol "muted" for phyla (flows are coloured by phylum),
# desaturated darks for the domain bars. Phylum colours are fixed over ALL datasets.
TOL_MUTED = ["#332288", "#7BA7BD", "#44AA99", "#117733", "#999933",
             "#C4B684", "#CC6677", "#882255", "#AA4499"]
DOMAIN_COLORS = {
    "Bacteria":  "#4F5D75",
    "Eukaryota": "#85708F",
    "Viruses":   "#5F8575",
    "Archaea":   "#B59F5B",
}
MUTED = "#B8B8B8"   # "Other" nodes
RARE = "#A39E93"    # phyla beyond the 18 most abundant overall
LINK_ALPHA = 0.40
PNG_DPI = 600       # download button: Plotly scale is relative to 96 dpi
PHYLUM_COLORS: dict = {}   # filled in main() from the whole dataset


def _tint(hex_c: str, mix: float = 0.45) -> str:
    h = hex_c.lstrip("#")
    r, g, b = (int(h[i:i + 2], 16) for i in (0, 2, 4))
    r, g, b = (round(c + (255 - c) * mix) for c in (r, g, b))
    return f"#{r:02x}{g:02x}{b:02x}"


# fixed colours for the most common phyla (same colour in every dataset, figure and HTML)
FIXED_PHYLA = {
    "Pseudomonadota": "#332288",   # indigo
    "Bacillota":      "#CC6677",   # rose
    "Bacteroidota":   "#44AA99",   # teal
    "Actinomycetota": "#999933",   # olive
    "Fusobacteriota": "#AA4499",   # purple
    "Streptophyta":   "#117733",   # green (plants)
    "Chordata":       "#7BA7BD",   # soft blue
}


def assign_phylum_colors(df: pd.DataFrame) -> dict:
    """Fixed colours for the common phyla; the remaining palette colours, then tints of the whole
    palette, follow by overall abundance; the rarest phyla are grey-brown."""
    ph = df["phylum_name"].fillna(df["domain_name"]).value_counts().index.tolist()
    spare = [c for c in TOL_MUTED if c not in FIXED_PHYLA.values()]
    pool = spare + [_tint(c) for c in TOL_MUTED]
    out = dict(FIXED_PHYLA)
    rest = [x for x in ph if x not in FIXED_PHYLA]
    for i, name in enumerate(rest):
        out[name] = pool[i] if i < len(pool) else RARE
    out["Other (phylum)"] = MUTED
    return out


def hex_rgba(hex_c: str, alpha: float = 0.38) -> str:
    h = hex_c.lstrip("#")
    r, g, b = int(h[:2], 16), int(h[2:4], 16), int(h[4:], 16)
    return f"rgba({r},{g},{b},{alpha})"


def build_sankey(df: pd.DataFrame) -> dict:
    """
    Build Sankey node/link data for one dataset (plain dict, JSON-serialisable).

    Nodes are ordered so flows run mostly in parallel: phyla are grouped by domain and sorted by
    size, taxon labels are grouped under their main phylum. Flows are coloured by phylum.
    """
    d = df.copy()
    d["phylum_name"] = d["phylum_name"].fillna(d["domain_name"])      # keep all rows in the flow

    top_p = d["phylum_name"].value_counts().nlargest(TOP_N_PHYLUM).index
    d["ph"] = d["phylum_name"].where(d["phylum_name"].isin(top_p), "Other (phylum)")
    top_l = d["custom_taxonomic_label"].value_counts().nlargest(TOP_N_LABEL).index
    d["lb"] = d["custom_taxonomic_label"].where(d["custom_taxonomic_label"].isin(top_l), "Other (label)")

    domains = d["domain_name"].value_counts().index.tolist()
    ph_dom = d.groupby("ph")["domain_name"].agg(lambda x: x.value_counts().index[0])
    ph_n = d["ph"].value_counts()
    phyla = sorted(ph_n.index, key=lambda p: (p == "Other (phylum)", domains.index(ph_dom[p]), -ph_n[p]))
    lb_ph = d.groupby("lb")["ph"].agg(lambda x: x.value_counts().index[0])
    lb_n = d["lb"].value_counts()
    labels = sorted(lb_n.index, key=lambda l: (l == "Other (label)", phyla.index(lb_ph[l]), -lb_n[l]))

    all_nodes = domains + phyla + labels
    level = [0] * len(domains) + [1] * len(phyla) + [2] * len(labels)
    idx = {(lv, n): i for i, (lv, n) in enumerate(zip(level, all_nodes))}

    pc = lambda ph: PHYLUM_COLORS.get(ph, RARE)
    node_colors = ([DOMAIN_COLORS.get(x, MUTED) for x in domains]
                   + [pc(x) for x in phyla]
                   + [MUTED if x == "Other (label)" else pc(lb_ph[x]) for x in labels])

    srcs, tgts, vals, link_colors = [], [], [], []
    for (dom, ph), g in d.groupby(["domain_name", "ph"], sort=False):
        srcs.append(idx[(0, dom)]); tgts.append(idx[(1, ph)]); vals.append(len(g))
        link_colors.append(hex_rgba(pc(ph), LINK_ALPHA))
    for (ph, lb), g in d.groupby(["ph", "lb"], sort=False):
        srcs.append(idx[(1, ph)]); tgts.append(idx[(2, lb)]); vals.append(len(g))
        link_colors.append(hex_rgba(pc(ph), LINK_ALPHA))

    return {
        "nodes":       all_nodes,
        "colors":      node_colors,
        "sources":     srcs,
        "targets":     tgts,
        "values":      vals,
        "link_colors": link_colors,
        "total":       len(df),
    }


def build_html(datasets: list, payload: dict, subtitles: dict) -> str:
    data_js      = json.dumps(payload,    separators=(",", ":"))
    subtitles_js = json.dumps(subtitles,  separators=(",", ":"))
    datasets_js  = json.dumps(datasets,   separators=(",", ":"))

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Taxonomic Sankey &mdash; per dataset</title>
<script src="https://cdn.plot.ly/plotly-2.35.2.min.js" crossorigin="anonymous"></script>
<style>
  :root {{
    --surface: #fcfcfb;
    --page:    #f9f9f7;
    --ink:     #0b0b0b;
    --ink2:    #52514e;
    --muted:   #898781;
    --border:  #e1e0d9;
    --accent:  #2a78d6;
  }}
  *, *::before, *::after {{ box-sizing: border-box; margin: 0; padding: 0; }}
  body {{
    font-family: system-ui, -apple-system, "Segoe UI", sans-serif;
    background: var(--page);
    color: var(--ink);
    min-height: 100vh;
    display: flex;
    flex-direction: column;
    align-items: center;
    padding: 24px 16px 40px;
  }}
  .header {{
    width: 100%;
    max-width: 1120px;
    margin-bottom: 16px;
  }}
  h1 {{
    font-size: 1.1rem;
    font-weight: 600;
    letter-spacing: -0.01em;
    margin-bottom: 3px;
  }}
  .subtitle {{
    font-size: 0.8rem;
    color: var(--ink2);
    margin-bottom: 14px;
    min-height: 1.1em;
  }}
  .controls {{
    display: flex;
    align-items: center;
    gap: 10px;
    flex-wrap: wrap;
  }}
  label {{
    font-size: 0.8rem;
    color: var(--ink2);
    font-weight: 500;
    white-space: nowrap;
  }}
  select {{
    font-family: inherit;
    font-size: 0.82rem;
    color: var(--ink);
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 6px;
    padding: 5px 30px 5px 10px;
    appearance: none;
    -webkit-appearance: none;
    background-image: url("data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' width='12' height='8'%3E%3Cpath d='M1 1l5 5 5-5' stroke='%23898781' stroke-width='1.5' fill='none' stroke-linecap='round'/%3E%3C/svg%3E");
    background-repeat: no-repeat;
    background-position: right 8px center;
    cursor: pointer;
    max-width: 360px;
    min-width: 200px;
  }}
  button {{
    font-family: inherit;
    font-size: 0.8rem;
    color: var(--ink);
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 6px;
    padding: 5px 12px;
    cursor: pointer;
  }}
  button:hover {{ border-color: var(--muted); }}
  button:focus-visible {{ outline: 2px solid var(--accent); outline-offset: 2px; }}
  select:focus {{ outline: 2px solid var(--accent); outline-offset: 2px; border-radius: 6px; }}
  .badge {{
    font-size: 0.76rem;
    color: var(--muted);
    margin-left: auto;
    white-space: nowrap;
  }}
  .chart-wrap {{
    width: 100%;
    max-width: 1120px;
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 8px;
    overflow: hidden;
  }}
  #plot {{ width: 100%; height: 640px; }}
  .legend-row {{
    display: flex;
    gap: 22px;
    padding: 10px 18px;
    border-top: 1px solid var(--border);
    flex-wrap: wrap;
    background: var(--surface);
  }}
  .legend-item {{
    display: flex;
    align-items: center;
    gap: 6px;
    font-size: 0.76rem;
    color: var(--ink2);
  }}
  .swatch {{
    width: 11px; height: 11px;
    border-radius: 2px;
    flex-shrink: 0;
  }}
  .level-labels {{
    display: flex;
    justify-content: space-between;
    padding: 4px 42px 0;
    pointer-events: none;
  }}
  .level-labels span {{
    font-size: 0.72rem;
    color: var(--muted);
    font-weight: 500;
    letter-spacing: 0.03em;
    text-transform: uppercase;
  }}
</style>
</head>
<body>

<div class="header">
  <h1>Taxonomic composition of foreign peptides &mdash; per dataset</h1>
  <div class="subtitle" id="subtitle"></div>
  <div class="controls">
    <label for="ds-select">Dataset</label>
    <select id="ds-select" aria-label="Select dataset"></select>
    <button id="dl-png" type="button" title="Download the current Sankey as a {PNG_DPI} dpi PNG">Download PNG ({PNG_DPI} dpi)</button>
    <span class="badge" id="badge"></span>
  </div>
</div>

<div class="chart-wrap">
  <div class="level-labels">
    <span>Domain</span>
    <span>Phylum</span>
    <span>Taxonomic label</span>
  </div>
  <div id="plot"></div>
  <div class="legend-row">
    <div class="legend-item">
      <span class="swatch" style="background:#85708F"></span>Eukaryota
    </div>
    <div class="legend-item">
      <span class="swatch" style="background:#4F5D75"></span>Bacteria
    </div>
    <div class="legend-item">
      <span class="swatch" style="background:#5F8575"></span>Viruses
    </div>
    <div class="legend-item">
      <span class="swatch" style="background:#B59F5B"></span>Archaea
    </div>
    <div class="legend-item">
      <span class="swatch" style="background:#B8B8B8"></span>Other
    </div>
    <div class="legend-item" style="margin-left:auto; color: var(--muted)">
      Domain bars as shown; flows and downstream nodes are coloured by phylum (same colour in every dataset) · Top {TOP_N_PHYLUM} phyla · Top {TOP_N_LABEL} labels shown; remainder collapsed to Other
    </div>
  </div>
</div>

<script>
const DATASETS  = {datasets_js};
const DATA      = {data_js};
const SUBTITLES = {subtitles_js};

const PNG_SCALE = {PNG_DPI} / 96;   // Plotly sizes are CSS px at 96 dpi
const sel      = document.getElementById("ds-select");
const badge    = document.getElementById("badge");
const subtitle = document.getElementById("subtitle");

// Populate dropdown
DATASETS.forEach(ds => {{
  const opt = document.createElement("option");
  opt.value = opt.textContent = ds;
  sel.appendChild(opt);
}});

function renderSankey(ds) {{
  const d = DATA[ds];
  const trace = {{
    type: "sankey",
    orientation: "h",
    arrangement: "snap",
    node: {{
      label:     d.nodes,
      color:     d.colors,
      pad:       16,
      thickness: 20,
      line: {{ color: "rgba(11,11,11,0.07)", width: 0.5 }},
      hovertemplate: "<b>%{{label}}</b><br>%{{value:,}} peptides<extra></extra>",
    }},
    link: {{
      source:         d.sources,
      target:         d.targets,
      value:          d.values,
      color:          d.link_colors,
      hovertemplate:  "%{{source.label}} \u2192 %{{target.label}}<br><b>%{{value:,}} peptides</b><extra></extra>",
    }},
  }};

  const layout = {{
    paper_bgcolor: "#fcfcfb",
    plot_bgcolor:  "#fcfcfb",
    font: {{
      family: "system-ui, -apple-system, 'Segoe UI', sans-serif",
      size:   12,
      color:  "#0b0b0b",
    }},
    margin: {{ l: 8, r: 8, t: 16, b: 8 }},
  }};

  Plotly.react("plot", [trace], layout, {{
    responsive:   true,
    displaylogo:  false,
    modeBarButtonsToRemove: ["lasso2d", "select2d", "autoScale2d"],
    toImageButtonOptions: {{ format: "png", filename: ds + "_sankey_{PNG_DPI}dpi",
                             scale: PNG_SCALE }},
  }});

  badge.textContent = d.total.toLocaleString() + " peptides";
  subtitle.textContent = SUBTITLES[ds] || "";
}}

document.getElementById("dl-png").addEventListener("click", async () => {{
  const el = document.getElementById("plot");
  const opts = {{ format: "png", filename: sel.value + "_sankey_{PNG_DPI}dpi",
                 width: el.clientWidth, height: el.clientHeight }};
  try {{
    await Plotly.downloadImage(el, Object.assign({{ scale: PNG_SCALE }}, opts));
  }} catch (e) {{                       // very large canvases can fail on some browsers: retry smaller
    await Plotly.downloadImage(el, Object.assign({{ scale: PNG_SCALE / 2 }}, opts));
  }}
}});

sel.addEventListener("change", () => renderSankey(sel.value));
sel.value = DATASETS[0];
renderSankey(DATASETS[0]);
</script>
</body>
</html>"""


def load_metadata(meta_csv: str) -> dict:
    """Return dict: Dataset -> {organism, material} from simplified metadata."""
    try:
        m = pd.read_csv(meta_csv)
        out = {}
        for _, row in m.iterrows():
            parts = []
            org = str(row.get("Organism", "")).strip()
            mat = str(row.get("MaterialType", "")).strip()
            if org and org.lower() not in ("nan", ""):
                parts.append(org)
            if mat and mat.lower() not in ("nan", ""):
                parts.append(mat)
            out[str(row["Dataset"]).strip()] = " · ".join(parts)
        return out
    except Exception as e:
        print(f"  Warning: could not load metadata ({e})", file=sys.stderr)
        return {}


def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    print("Loading data ...")
    df = pd.read_csv(INPUT_CSV, low_memory=False)
    print(f"  {len(df):,} rows, {df['Dataset'].nunique()} datasets")

    meta = load_metadata(META_CSV)
    PHYLUM_COLORS.update(assign_phylum_colors(df))

    datasets = sorted(df["Dataset"].unique())
    print(f"Building Sankey data for {len(datasets)} datasets ...")

    payload = {}
    for i, ds in enumerate(datasets, 1):
        if i % 50 == 0:
            print(f"  {i}/{len(datasets)}")
        payload[ds] = build_sankey(df[df["Dataset"] == ds])

    subtitles = {ds: meta.get(ds, "") for ds in datasets}

    print("Writing HTML ...")
    html = build_html(datasets, payload, subtitles)
    with open(OUTPUT_FILE, "w", encoding="utf-8") as fh:
        fh.write(html)

    size_kb = os.path.getsize(OUTPUT_FILE) / 1024
    print(f"Saved -> {OUTPUT_FILE}  ({size_kb:.0f} KB)")


if __name__ == "__main__":
    main()
