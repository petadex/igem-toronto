"""Figures for one component.

    python scripts/04_plots.py --component 2

plots/c<K>_msta_heatmap.png      sequence and structure variation per residue over the MSTA, catalytic
                                 columns labelled, rows in guide-tree order
plots/c<K>_tm_heatmap.png        all-vs-all TM-score, clustered, with the catalytic verdict per row
plots/c<K>_structure_tracks.png  per-residue entropy, RMSF and LDDT along the reference, catalytic marked
plots/c<K>_structure.html        3D reference coloured by each metric (3Dmol.js), catalytic as sticks
plots/c<K>_chimerax.cxc          ChimeraX script for publication renders of the same colouring
"""
import argparse
import csv
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.patches import Patch
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform

ROOT = Path(__file__).resolve().parent.parent

# reference palette (dataviz skill): sequential blue 100-700, categorical slots 1-3, neutral gray
BLUE = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
SEQ = LinearSegmentedColormap.from_list("seq", BLUE)
SURFACE, GAP, INK, INK2, GRID = "#fcfcfb", "#ecebe7", "#0b0b0b", "#52514e", "#d9d8d3"
VERDICT_COLOURS = {
    "canonical": "#2a78d6",
    "canonical, HMM call differs": "#2a78d6",
    "canonical, His displaced": "#2a78d6",
    "substitution, structure and HMM agree": "#eb6834",
    "no residue at a catalytic site": "#1baf7a",
    "substitution, structure and HMM disagree": "#8a8984",
    "not superposed": "#8a8984",
}
VERDICT_LABELS = {
    "#2a78d6": "canonical triad",
    "#eb6834": "substitution (structure and HMM agree)",
    "#1baf7a": "no residue at a catalytic site",
    "#8a8984": "other / disagree",
}

plt.rcParams.update({
    "font.family": "sans-serif", "font.size": 8, "axes.edgecolor": GRID, "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2, "axes.titlecolor": INK, "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
})


def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return np.nan


def leaf_order(newick):
    return re.findall(r"[(,]\s*([^(),:;]+)", newick)


def tidy(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--component", type=int, required=True)
    ap.add_argument("--max-rows", type=int, default=300,
                    help="heatmap rows: every non-canonical centroid, then the largest clusters")
    a = ap.parse_args()
    K = a.component
    D = ROOT / "data" / f"c{K}"
    A = D / "analysis"
    P = ROOT / "plots"
    P.mkdir(exist_ok=True)

    ref = json.load(open(D / "reference.json"))
    cols = tsv(A / "column_metrics.tsv")
    calls = {r["name"]: r for r in tsv(A / "catalytic_calls.tsv")}
    dev = tsv(A / "residue_deviation.tsv")
    msa = {}
    name = None
    for line in open(D / "msta" / "msta_aa.fa"):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
            msa[name] = ""
        else:
            msa[name] += line

    # rows: guide-tree order, reference first; columns: those with a reference residue
    order = [n for n in leaf_order(open(D / "msta" / "msta.nw").read()) if n in calls]
    if len(order) > a.max_rows:
        flagged = [n for n in order if calls[n]["verdict_geo"] != "canonical"][:a.max_rows]
        rest = sorted((n for n in order if n not in set(flagged)), key=lambda n: -int(calls[n]["members"]))
        shown = set(flagged) | set(rest[:a.max_rows - len(flagged)])
        order = [n for n in order if n in shown]
    rows = [ref["name"]] + order
    min_res = 0.10 * len(order)
    keep = [i for i, c in enumerate(cols) if c["ref_pos"] and int(c["n_res"]) >= min_res]
    refpos = [int(cols[i]["ref_pos"]) for i in keep]
    cat = {k: cols[i]["catalytic"] for k, i in enumerate(keep) if cols[i]["catalytic"]}
    # letters panel follows the reference's listed order, like geo_triad in catalytic_calls.tsv
    pos_k = {p: k for k, p in enumerate(refpos)}
    cat_order = [pos_k[int(c[1:])] for c in ref["catalytic"] if int(c[1:]) in pos_k]

    # matrices: identity to the reference residue, and CA deviation after superposition
    ident = np.full((len(rows), len(keep)), np.nan)
    devm = np.full((len(rows), len(keep)), np.nan)
    col_to_k = {int(cols[i]["col"]): k for k, i in enumerate(keep)}
    for r, n in enumerate(rows):
        for k, i in enumerate(keep):
            ch, rc = msa[n][i], msa[ref["name"]][i]
            ident[r, k] = np.nan if ch == "-" else float(ch == rc)
    row_of = {n: r for r, n in enumerate(rows)}
    for d in dev:
        k = col_to_k.get(int(d["col"]))
        if k is not None and d["name"] in row_of:
            devm[row_of[d["name"]], k] = float(d["ca_dev"])

    # ---- figure 1: MSTA heatmap, sequence panel over structure panel ------------------------------
    tracks = [("AA entropy", "entropy", (0, 1)), ("CA RMSF (A)", "rmsf", (0, 12)),
              ("column LDDT", "lddt", (0, 1))]
    h_rows = len(rows) * 0.085 + 0.3
    fig = plt.figure(figsize=(13, 1.9 + 2 * h_rows + 1.1))
    gs = fig.add_gridspec(5, 4, height_ratios=[0.55, 0.55, 0.55, h_rows, h_rows],
                          width_ratios=[0.012, 1, 0.07, 0.012], hspace=0.1, wspace=0.015,
                          left=0.07, right=0.94, top=0.95, bottom=0.05)
    x = np.arange(len(keep))
    for t, (label, key, lim) in enumerate(tracks):
        ax = fig.add_subplot(gs[t, 1])
        vals = np.array([fnum(cols[i][key]) for i in keep])
        ax.bar(x, np.nan_to_num(vals), width=0.8, color="#a8a7a0", linewidth=0)
        for k in cat:
            ax.bar(k, np.nan_to_num(vals[k]), width=0.8, color=INK, linewidth=0)
        ax.set_xlim(-0.5, len(keep) - 0.5)
        ax.set_ylim(*lim)
        ax.set_ylabel(label, rotation=0, ha="right", va="center", fontsize=7)
        ax.set_xticks([])
        ax.yaxis.set_major_locator(plt.MaxNLocator(2))
        tidy(ax)
        if t == 0:
            for k, lab in cat.items():
                ax.annotate(lab, (k, lim[1]), xytext=(0, 4), textcoords="offset points",
                            ha="center", va="bottom", fontsize=7, color=INK)
            ax.set_title(f"Component {K} 30% centroids aligned on structure (FoldMason), reference "
                         f"{ref['pl']} numbering", loc="left", fontsize=10, pad=18)

    ident_cmap = ListedColormap([BLUE[5], BLUE[1]])  # different = dark, same as reference = light
    panels = [(ident, ident_cmap, (0, 1), "Residue identical to reference"),
              (devm, SEQ, (0, 8), "CA deviation from column mean after superposition (A); blank rows: MSTA row misregistered")]
    for p, (mat, cmap, (vmin, vmax), title) in enumerate(panels):
        ax = fig.add_subplot(gs[3 + p, 1])
        cmap = cmap.copy()
        cmap.set_bad(GAP)
        im = ax.imshow(np.ma.masked_invalid(mat), aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax,
                       interpolation="nearest")
        for k in cat:
            ax.add_patch(plt.Rectangle((k - 0.5, -0.5), 1, len(rows), fill=False, lw=0.6, ec=INK))
        ax.set_yticks([])
        # catalytic residues as letters: what the MSTA column holds, and what sits there in 3D
        lax = fig.add_subplot(gs[3 + p, 2])
        lax.set_ylim(len(rows) - 0.5, -0.5)
        lax.set_yticks([])
        lax.set_xlim(-0.5, 6.5)
        for r, n in enumerate(rows):
            msta3 = "".join(msa[n][keep[k]] for k in cat_order)
            geo3 = calls[n]["geo_triad"] if n in calls else msta3
            for c, ch in enumerate(msta3):
                lax.text(c, r, ch, ha="center", va="center", fontsize=5, color=INK, family="monospace")
            for c, ch in enumerate(geo3):
                lax.text(4 + c, r, ch, ha="center", va="center", fontsize=5,
                         color=INK if ch == msta3[c] else "#eb6834", family="monospace",
                         weight="normal" if ch == msta3[c] else "bold")
        lax.set_xticks([1, 5])
        lax.set_xticklabels(["MSTA", "3D"] if p == 1 else [], fontsize=6)
        lax.tick_params(length=0)
        lax.set_title("triad\n(orange: 3D\ndiffers)", fontsize=6, color=INK2)
        for sp in lax.spines.values():
            sp.set_visible(False)
        ticks = [k for k, pos in enumerate(refpos) if pos % 20 == 0]
        ax.set_xticks(ticks)
        ax.set_xticklabels([refpos[k] for k in ticks] if p == 1 else [])
        ax.set_title(title, loc="left", fontsize=8, color=INK2)
        for s in ax.spines.values():
            s.set_visible(False)
        # verdict strip on the left
        sax = fig.add_subplot(gs[3 + p, 0])
        strip = [VERDICT_COLOURS.get(calls[n]["verdict_geo"], "#8a8984") if n in calls else INK
                 for n in rows]
        sax.imshow(np.array([[matplotlib.colors.to_rgb(c)] for c in strip]), aspect="auto",
                   interpolation="nearest")
        sax.set_xticks([])
        sax.set_yticks([0])
        sax.set_yticklabels([ref["pl"]], fontsize=6)
        sax.tick_params(length=0)
        for sp in sax.spines.values():
            sp.set_visible(False)
        if p == 1:
            ax.set_xlabel(f"{ref['pl']} residue")
            cax = fig.add_subplot(gs[3 + p, 3])
            cb = fig.colorbar(im, cax=cax)
            cb.outline.set_visible(False)
            cb.ax.tick_params(labelsize=6)
    fig.legend(handles=[Patch(color=BLUE[1], label="same residue as reference"),
                        Patch(color=BLUE[5], label="different residue"),
                        Patch(color=GAP, label="gap")]
               + [Patch(color=c, label=l) for c, l in VERDICT_LABELS.items()],
               loc="lower center", ncol=7, frameon=False, fontsize=7)
    fig.savefig(P / f"c{K}_msta_heatmap.png", dpi=220)
    plt.close(fig)

    # ---- figure 2: all-vs-all TM-score, clustered ------------------------------------------------
    names = [ref["name"]] + sorted(calls)
    idx = {n: i for i, n in enumerate(names)}
    tm = np.eye(len(names))
    for line in open(D / "msta" / "allvall.m8"):
        q, t, qtm, ttm, *_ = line.split("\t")
        q, t = q.replace(".pdb", ""), t.replace(".pdb", "")
        if q in idx and t in idx and q != t:
            v = (float(qtm) + float(ttm)) / 2
            tm[idx[q], idx[t]] = max(tm[idx[q], idx[t]], v)
    tm = np.maximum(tm, tm.T)
    o = leaves_list(linkage(squareform(1 - tm, checks=False), "average"))
    tmo = tm[np.ix_(o, o)]
    fig = plt.figure(figsize=(7.4, 6.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.03, 1, 0.03], wspace=0.09, left=0.08, right=0.88,
                          top=0.9, bottom=0.1)
    ax = fig.add_subplot(gs[0, 1])
    im = ax.imshow(tmo, cmap=SEQ, vmin=0.2, vmax=1, interpolation="nearest")
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title(f"Component {K}: pairwise TM-score (mean of both normalisations), average-linkage order",
                 loc="left", fontsize=9)
    sax = fig.add_subplot(gs[0, 0], sharey=ax)
    strip = [VERDICT_COLOURS.get(calls[names[i]]["verdict_geo"], "#8a8984") if names[i] in calls else INK
             for i in o]
    sax.imshow(np.array([[matplotlib.colors.to_rgb(c)] for c in strip]), aspect="auto",
               interpolation="nearest")
    sax.set_axis_off()
    cax = fig.add_subplot(gs[0, 2])
    cb = fig.colorbar(im, cax=cax, label="TM-score")
    cb.outline.set_visible(False)
    fig.legend(handles=[Patch(color=c, label=l) for c, l in VERDICT_LABELS.items()]
               + [Patch(color=INK, label=f"reference {ref['pl']}")],
               loc="lower center", ncol=3, frameon=False, fontsize=7)
    fig.savefig(P / f"c{K}_tm_heatmap.png", dpi=220)
    plt.close(fig)

    # ---- figure 3: per-residue variation along the reference -------------------------------------
    fig, axes = plt.subplots(3, 1, figsize=(11, 4.6), sharex=True)
    for ax, (label, key, lim) in zip(axes, tracks):
        vals = np.array([fnum(cols[i][key]) for i in keep])
        ax.fill_between(refpos, np.nan_to_num(vals), step="mid", color=BLUE[2], lw=0)
        ax.plot(refpos, vals, drawstyle="steps-mid", color=BLUE[5], lw=1)
        for k, lab in cat.items():
            ax.axvline(refpos[k], color=INK, lw=0.8, ls=(0, (2, 2)))
            if ax is axes[0]:
                ax.annotate(lab, (refpos[k], lim[1]), xytext=(0, 3), textcoords="offset points",
                            ha="center", fontsize=7, color=INK)
        ax.set_ylim(*lim)
        ax.set_ylabel(label, fontsize=7)
        ax.grid(axis="y", color=GRID, lw=0.5)
        tidy(ax)
    axes[-1].set_xlabel(f"{ref['pl']} residue")
    axes[0].set_title(f"Component {K}: variation per residue, mapped onto {ref['pl']}", loc="left",
                      fontsize=10, pad=14)
    fig.tight_layout()
    fig.savefig(P / f"c{K}_structure_tracks.png", dpi=220)
    plt.close(fig)

    # ---- 3D views ---------------------------------------------------------------------------------
    cat_pos = [int(c[1:]) for c in ref["catalytic"]]
    pdbs = {m: (A / f"ref_{m}.pdb").read_text() for m in ("rmsf", "entropy", "lddt")}
    ranges = {"rmsf": (0, 8), "entropy": (0, 1), "lddt": (0, 0.8)}
    html = HTML.format(title=f"Component {K} variation on {ref['pl']}", pdbs=json.dumps(pdbs),
                       ranges=json.dumps(ranges), cat=json.dumps(cat_pos), ramp=json.dumps(BLUE),
                       labels=json.dumps(ref["catalytic"]), pl=ref["pl"], k=K)
    (P / f"c{K}_structure.html").write_text(html)
    sel = " | ".join(f":{p}" for p in cat_pos)
    (P / f"c{K}_chimerax.cxc").write_text(
        f"# ChimeraX: open from the experiment folder\n"
        f"open data/c{K}/analysis/ref_rmsf.pdb\n"
        f"color bfactor palette {BLUE[0]}:{BLUE[3]}:{BLUE[6]} range 0,8 noValueColor {GAP}\n"
        f"cartoon style width 1.6 thick 0.4\nshow {sel} atoms\nstyle {sel} stick\n"
        f"color {sel} & C {INK}\nlabel {sel} residues text \"{{0.name}}{{0.number}}\" height 1.2\n"
        f"lighting soft\ngraphics silhouettes true\nset bgColor white\n"
        f"save plots/c{K}_structure_rmsf.png width 1600 supersample 3\n")
    print("wrote", *sorted(p.name for p in P.glob(f"c{K}_*")))


HTML = """<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title}</title>
<script src="https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.4.0/3Dmol-min.js"></script>
<style>
:root {{ --surface:#fcfcfb; --ink:#0b0b0b; --ink2:#52514e; --line:#d9d8d3; }}
@media (prefers-color-scheme: dark) {{ :root:not([data-theme="light"]) {{ --surface:#1a1a19; --ink:#f0efec; --ink2:#c3c2b7; --line:#3a3a37; }} }}
:root[data-theme="dark"] {{ --surface:#1a1a19; --ink:#f0efec; --ink2:#c3c2b7; --line:#3a3a37; }}
body {{ margin:0; padding:16px; background:var(--surface); color:var(--ink); font:14px system-ui,sans-serif; }}
h1 {{ font-size:18px; margin:0 0 4px; }} p {{ color:var(--ink2); margin:0 0 12px; max-width:70ch; }}
.bar {{ display:flex; gap:8px; flex-wrap:wrap; margin-bottom:10px; }}
button {{ font:inherit; padding:6px 12px; border:1px solid var(--line); border-radius:6px; background:transparent; color:var(--ink); cursor:pointer; }}
button[aria-pressed=true] {{ background:var(--ink); color:var(--surface); }}
#v {{ width:100%; height:min(70vh,640px); position:relative; border:1px solid var(--line); border-radius:8px; }}
.key {{ display:flex; align-items:center; gap:8px; margin-top:8px; color:var(--ink2); font-size:12px; }}
.ramp {{ width:200px; height:10px; border-radius:2px; }}
</style></head><body>
<h1>{title}</h1>
<p>Reference {pl} as a cartoon, coloured by the variation of each residue's MSTA column across the component {k} 30% centroids.
Grey: no aligned column. Catalytic residues are drawn as sticks.</p>
<div class="bar" role="group" aria-label="metric">
<button data-m="rmsf" aria-pressed="true">CA RMSF</button><button data-m="entropy" aria-pressed="false">AA entropy</button><button data-m="lddt" aria-pressed="false">column LDDT</button></div>
<div id="v"></div>
<div class="key"><span id="lo"></span><div class="ramp" id="ramp"></div><span id="hi"></span><span id="unit"></span></div>
<script>
const PDB={pdbs}, R={ranges}, CAT={cat}, RAMP={ramp}, LAB={labels};
const units={{rmsf:"A, higher = more structural variation",entropy:"0 = invariant, 1 = all 20 amino acids",lddt:"higher = more conserved structure"}};
document.getElementById("ramp").style.background="linear-gradient(90deg,"+RAMP.join(",")+")";
const v=$3Dmol.createViewer("v",{{backgroundAlpha:0}});
function hex(t){{t=Math.max(0,Math.min(1,t));const i=t*(RAMP.length-1),a=Math.floor(i),b=Math.min(a+1,RAMP.length-1),f=i-a;
 const p=h=>[1,3,5].map(k=>parseInt(h.substr(k,2),16));const x=p(RAMP[a]),y=p(RAMP[b]);
 return "#"+x.map((c,j)=>Math.round(c+(y[j]-c)*f).toString(16).padStart(2,"0")).join("");}}
function show(m){{v.clear();v.addModel(PDB[m],"pdb");const [lo,hi]=R[m];
 v.setStyle({{}},{{cartoon:{{colorfunc:a=>a.b<0?"#bdbcb6":hex((a.b-lo)/(hi-lo))}}}});
 v.addStyle({{resi:CAT}},{{stick:{{colorscheme:"grayCarbon",radius:0.25}}}});
 CAT.forEach((r,i)=>v.addLabel(LAB[i],{{fontSize:12,fontColor:"white",backgroundColor:"#0b0b0b",backgroundOpacity:0.8}},{{resi:r,atom:"CA"}}));
 v.zoomTo();v.render();document.getElementById("lo").textContent=lo;document.getElementById("hi").textContent=hi;
 document.getElementById("unit").textContent=units[m];
 document.querySelectorAll("button").forEach(b=>b.setAttribute("aria-pressed",b.dataset.m===m));}}
document.querySelectorAll("button").forEach(b=>b.onclick=()=>show(b.dataset.m));
show("rmsf");
</script></body></html>
"""

if __name__ == "__main__":
    main()
