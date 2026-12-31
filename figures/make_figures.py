#!/usr/bin/env python
"""VERNIER v0.2.0 publication plates (print scale: 7.8 in wide, 300-dpi PNG + vector PDF).

Every plotted number is read from benchmarks/numbers.json, the PBMC h5ad, the
STARsolo EM matrix, or a live re-run of the chemistry detector on the synthetic
fixtures. Nothing is typed in.

Locations (each overridable by an environment variable):
    VERNIER_BENCH_DIR     numbers.json + pbmc_1k_v3_vernier_meniscus.h5ad   (default: ../benchmarks)
    VERNIER_FIG_DIR       where the plates are written                      (default: this folder)
    VERNIER_STARSOLO_DIR  STARsolo Gene/raw folder with UniqueAndMult-EM.mtx
    VERNIER_MINI_INDEX    small index used to re-run blind chemistry detection (optional)
    VERNIER_FIXTURE_DIR   synthetic chemistry fixtures (optional)

    PYTHONPATH=../src python make_figures.py [1] [2] [3]
"""
import json, os, sys, warnings
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
warnings.filterwarnings("ignore")

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
BENCH = Path(os.environ.get("VERNIER_BENCH_DIR", REPO / "benchmarks"))
OUT = Path(os.environ.get("VERNIER_FIG_DIR", HERE))
STARSOLO = Path(os.environ.get("VERNIER_STARSOLO_DIR", REPO.parent / "bench_pbmc_v3/starsolo_em_Solo.out/Gene/raw"))
MINI_INDEX = Path(os.environ.get("VERNIER_MINI_INDEX", REPO.parent / "human_mini_v020.vidx"))
FIXTURES = Path(os.environ.get("VERNIER_FIXTURE_DIR", REPO.parent / "benchmark_data/synthetic/test6_chemistry"))
N = json.loads((BENCH / "numbers.json").read_text())
NAME = f"VERNIER v{N['version']}"

NAVY, OCHRE, GREY, PLUM, TEAL, ROSE, CRIM = "#2E3B8E", "#D9772B", "#8C8C8C", "#7B5EA7", "#2A9D8F", "#B5567D", "#C0392B"
OCHRE_T, GREY_T, TEAL_T = "#A85A1A", "#666666", "#1E7268"      # darker text versions of the same hues
LIGHT, INK, MUTE = "#D9D9D9", "#222222", "#555555"
HALO = [pe.withStroke(linewidth=2.0, foreground="white")]
FS, SM, XS = 7.6, 7.0, 6.5
mpl.rcParams.update({
    "font.family": "sans-serif", "font.size": FS, "axes.labelsize": FS, "xtick.labelsize": 6.8,
    "ytick.labelsize": 6.8, "axes.linewidth": 0.75, "axes.edgecolor": "#2A2A2A", "axes.grid": False,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "xtick.direction": "out", "ytick.direction": "out", "xtick.major.size": 3.0, "ytick.major.size": 3.0,
    "xtick.major.width": 0.75, "ytick.major.width": 0.75,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none", "figure.facecolor": "white", "savefig.facecolor": "white",
    "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
})
TITLES = []
TT = {NAVY: NAVY, OCHRE: OCHRE_T, GREY: GREY_T, TEAL: TEAL_T}


def tcol(c):
    return TT.get(c, c)


def panel_title(ax, letter, title, yax=None, up=6, reserve=True):
    if reserve:
        ax.set_title(" ", fontsize=13, pad=up)
    a = ax.annotate(letter, xy=(0, 1), xycoords="axes fraction", xytext=(-30, up), textcoords="offset points",
                    fontsize=11.5, fontweight="bold", color="#111111", ha="left", va="bottom", annotation_clip=False)
    b = ax.annotate(title, xy=(0, 1), xycoords="axes fraction", xytext=(-17, up + 1), textcoords="offset points",
                    fontsize=8.3, color=INK, ha="left", va="bottom", annotation_clip=False)
    a.set_in_layout(False); b.set_in_layout(False)
    TITLES.append((ax, yax or ax, a, b))


def align_titles(fig):
    fig.draw_without_rendering()
    r = fig.canvas.get_renderer()
    for ax, yax, a, b in TITLES:
        bb = yax.yaxis.get_tightbbox(r) if yax.axison else None
        x0 = min(bb.x0, yax.get_window_extent(r).x0) if bb is not None else yax.get_window_extent(r).x0
        dx = (x0 - ax.get_window_extent(r).x0) * 72.0 / fig.dpi
        a.xyann = (dx, a.xyann[1]); b.xyann = (dx + 13, b.xyann[1])
    TITLES.clear()


def save(fig, name):
    align_titles(fig)
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{name}.png", dpi=300)
    fig.savefig(OUT / f"{name}.pdf")
    plt.close(fig)
    print("wrote", f"{name}.png / .pdf")


def logticks(ax, axis, vals, fmt=lambda v: f"{v:g}"):
    a = ax.xaxis if axis == "x" else ax.yaxis
    a.set_major_locator(mpl.ticker.FixedLocator(vals))
    a.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: fmt(v)))
    a.set_minor_locator(mpl.ticker.NullLocator())


def note(ax, x, y, s, **kw):
    kw.setdefault("fontsize", XS); kw.setdefault("color", MUTE)
    return ax.text(x, y, s, transform=ax.transAxes, **kw)


# --------------------------------------------------------------------------- Figure 1
def fig1():
    G = N["ground_truth_alignment"]
    tools = [("VERNIER", NAME, NAVY), ("STAR_and_STARlong", "STAR", OCHRE), ("minimap2_splice_sr", "minimap2 short-read preset", GREY)]
    fig = plt.figure(figsize=(7.8, 7.5), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.07, h_pad=0.09, wspace=0.05, hspace=0.06)
    gs = fig.add_gridspec(2, 2)

    # A  index build time vs memory (peak while building, and peak while mapping real reads on the same genome)
    ax = fig.add_subplot(gs[0, 0])
    I = N["grch38_indexing"]; PB = N["pbmc_1k_v3_2M_full_grch38"]; O = N["real_ont_direct_rna_ERR12185721"]
    mapping = {"VERNIER": PB["VERNIER"]["peak_vmhwm_gb"], "STAR": PB["STARsolo_EM"]["peak_rss_gb"],
               "kallisto": PB["kallisto_bustools"]["peak_rss_gb"], "piscem": PB["piscem_alevin_fry"]["peak_rss_gb"],
               "minimap2": O["minimap2_peak_vmhwm_gb"]}
    full = {"VERNIER": NAVY, "STAR": OCHRE, "minimap2": GREY}
    txome = {"kallisto": PLUM, "piscem": TEAL}
    off = {"VERNIER": (0, 7, "center", "bottom"), "STAR": (-8, 0, "right", "center"), "minimap2": (8, 3, "left", "center"),
           "kallisto": (8, 3, "left", "center"), "piscem": (7, -3, "left", "top")}
    for k, c in {**full, **txome}.items():
        x, y, m = I[k]["build_sec"], I[k]["peak_build_rss_gb"], mapping[k]
        ax.plot([x, x], [y, m], color=c, lw=1.1, zorder=3)
        if k in full:
            ax.scatter(x, y, s=62 if k == "VERNIER" else 44, color=c, zorder=4, edgecolor="white", lw=0.7)
        else:
            ax.scatter(x, y, s=36, marker="s", color=c, zorder=4, edgecolor="white", lw=0.7)
        ax.scatter(x, m, s=22, facecolor="white", edgecolor=c, lw=1.3, zorder=5)
        dx, dy, ha, va = off[k]
        extra = f"\n{m:.1f} GB while mapping" if k in ("VERNIER", "STAR") else ""
        ax.annotate(f"{NAME if k == 'VERNIER' else k}\n{y:.1f} GB · {x:,.0f} s to build{extra}", (x, y), xytext=(dx, dy), textcoords="offset points", ha=ha, va=va,
                    color=tcol(c), fontsize=SM, fontweight="bold" if k == "VERNIER" else "normal", linespacing=1.15)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(5, 3000); ax.set_ylim(1, 120)
    logticks(ax, "x", [10, 30, 100, 300, 1000]); logticks(ax, "y", [1, 2, 4, 8, 16, 32])
    ax.set_xlabel("Index build time (s, log scale)"); ax.set_ylabel("Peak memory (GB, log scale)")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=MUTE, ms=6, label="whole genome: peak while building"),
                       Line2D([], [], marker="s", ls="", color=MUTE, ms=5.2, label="transcripts only: peak while building"),
                       Line2D([], [], marker="o", ls="", mfc="white", mec=MUTE, mew=1.3, ms=5, label="peak while mapping real reads")],
              loc="upper left", fontsize=XS, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.3)
    note(ax, 0.99, 0.02, f"Human {N['genome']} (3.1 Gbp), 32 threads\nIndex on disk: VERNIER {I['VERNIER']['disk_gb']:.1f} GB,\n"
                         f"minimap2 {I['minimap2']['disk_gb']:.1f} GB, STAR {I['STAR']['disk_gb']:.1f} GB", ha="right", va="bottom", linespacing=1.2)
    r_t = I["STAR"]["build_sec"] / I["VERNIER"]["build_sec"]; r_m = mapping["STAR"] / mapping["VERNIER"]
    panel_title(ax, "A", f"{r_t:.0f}× faster index build, {r_m:.1f}× less memory than STAR")

    # B  short-read junction accuracy
    ax = fig.add_subplot(gs[0, 1])
    cats = [("annot_junc", "Known\njunctions"), ("novel_junc", "Unannotated\njunctions"),
            ("microexon_annot", "Known\nmicroexons"), ("microexon_novel", "Unannotated\nmicroexons")]
    w = 0.26
    for j, (key, name, c) in enumerate(tools):
        vals = [G[key]["short_read"][k]["junc_f1_pct"] for k, _ in cats]
        xs = np.arange(len(cats)) + (j - 1) * w
        ax.bar(xs, vals, w * 0.92, color=c, zorder=3)
        for x, v in zip(xs, vals):
            ax.text(x, v + 1.5, f"{v:.0f}", ha="center", va="bottom", fontsize=XS, color=tcol(c),
                    fontweight="bold" if key == "VERNIER" else "normal")
    ax.set_xticks(range(len(cats))); ax.set_xticklabels([n for _, n in cats]); ax.tick_params(axis="x", length=0)
    ax.set_ylim(0, 124); ax.set_yticks([0, 25, 50, 75, 100]); ax.set_ylabel("Splice-junction F1 (%)")
    hs = [Rectangle((0, 0), 1, 1, color=c) for _, _, c in tools]
    ax.legend(hs, [n for _, n, _ in tools], loc="upper center", ncol=3, fontsize=XS, handlelength=0.9, columnspacing=1.0,
              bbox_to_anchor=(0.5, 1.03), handletextpad=0.35)
    sr = lambda t, k, f: G[t]["short_read"][k][f]
    d = sr("VERNIER", "novel_junc", "junc_f1_pct") - sr("STAR_and_STARlong", "novel_junc", "junc_f1_pct")
    panel_title(ax, "B", f"Short reads: +{d:.1f} points over STAR on unannotated junctions")
    ax.set_xlabel("Simulated short reads; 20% of annotated junctions hidden from all tools.\n"
                  "Precision on known / unannotated junctions: "
                  f"VERNIER {sr('VERNIER', 'annot_junc', 'junc_prec_pct'):.1f} / {sr('VERNIER', 'novel_junc', 'junc_prec_pct'):.1f}%,\n"
                  f"STAR {sr('STAR_and_STARlong', 'annot_junc', 'junc_prec_pct'):.1f} / {sr('STAR_and_STARlong', 'novel_junc', 'junc_prec_pct'):.1f}%. "
                  f"False junctions in unspliced reads:\nVERNIER {sr('VERNIER', 'unspliced_intron', 'false_junc_pct'):.1f}%, "
                  f"STAR {sr('STAR_and_STARlong', 'unspliced_intron', 'false_junc_pct'):.1f}%.",
                  fontsize=XS, color=MUTE, labelpad=5, linespacing=1.25)

    # C  overhang recall
    ax = fig.add_subplot(gs[1, 0])
    xs = sorted(int(k) for k in G["VERNIER"]["overhangs_exact_jrec_pct"])
    ser = {}
    for key, name, c in tools:
        ys = [G[key]["overhangs_exact_jrec_pct"][str(x)] for x in xs]; ser[key] = ys
        ax.plot(xs, ys, "-o", color=c, lw=2.0 if key == "VERNIER" else 1.4, ms=5 if key == "VERNIER" else 4, zorder=4 if key == "VERNIER" else 3, clip_on=False)
    ends = sorted([(ser[k][-1], n if k != "minimap2_splice_sr" else "minimap2\nshort-read preset", c, k) for k, n, c in tools])
    ly = []
    for v, n, c, k in ends:          # end labels, pushed apart so they never touch
        y = v if not ly else max(v, ly[-1] + 9)
        ly.append(y)
        ax.text(16.4, y, n, color=tcol(c), fontsize=SM, fontweight="bold" if k == "VERNIER" else "normal", va="center", linespacing=1.1)
    lead = [v - s for v, s in zip(ser["VERNIER"], ser["STAR_and_STARlong"])]
    i = int(np.argmax(lead)); x = xs[i]; v, s = ser["VERNIER"][i], ser["STAR_and_STARlong"][i]
    ax.plot([x, x], [s + 3.5, v - 3.5], color=MUTE, lw=0.9, ls=(0, (3, 2)), zorder=2)
    ax.text(x + 0.3, (v + s) / 2, f"+{v - s:.1f} points", color=INK, fontsize=SM, va="center", ha="left", path_effects=HALO)
    ax.set_xticks(xs); ax.set_xlim(3.4, 21.5); ax.set_ylim(-3, 112); ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Bases of the read lying past the splice junction"); ax.set_ylabel("Junctions placed exactly (%)")
    behind = [f"{xx}" for xx, l in zip(xs, lead) if l < 0]
    panel_title(ax, "C", f"Near a read's end: +{v - s:.1f} points over STAR at {x} bases")
    if behind:
        worst = min(lead)
        note(ax, 0.02, 0.98, f"STAR is ahead at {', '.join(behind[:-1])} and {behind[-1]} bases\n(by up to {-worst:.1f} points)", va="top", linespacing=1.2)

    # D  long reads
    sub = gs[1, 1].subgridspec(1, 2, width_ratios=[1.25, 1], wspace=0.03)
    ax = fig.add_subplot(sub[0])
    lcats = [("hifi_0.3pct", "PacBio\nHiFi\n0.3%"), ("ont_4pct", "Nano-\npore\n4%"), ("ont_10pct", "Nano-\npore\n10%")]
    ltools = [("VERNIER", NAME, NAVY), ("STAR_and_STARlong", "STARlong", OCHRE), ("minimap2_splice", "minimap2", GREY)]
    for j, (key, name, c) in enumerate(ltools):
        vals = [G[key]["long_read"][k]["junc_f1_pct"] for k, _ in lcats]
        xs_ = np.arange(len(lcats)) + (j - 1) * w
        ax.bar(xs_, vals, w * 0.92, color=c, zorder=3)
        for x, v in zip(xs_, vals):
            if v > 20:
                ax.text(x, v - 3, f"{v:.1f}", ha="center", va="top", fontsize=6.3, color="white", rotation=90, fontweight="bold" if key == "VERNIER" else "normal", zorder=5)
            else:
                ax.text(x, v + 1.5, f"{v:.0f}", ha="center", va="bottom", fontsize=6.3, color=tcol(c))
    ax.set_xticks(range(len(lcats))); ax.set_xticklabels([n for _, n in lcats], fontsize=XS); ax.tick_params(axis="x", length=0)
    ax.set_ylim(0, 140); ax.set_yticks([0, 25, 50, 75, 100]); ax.set_ylabel("Splice-junction F1 (%)")
    ax.set_xlabel("Simulated long reads,\nby per-base error rate", fontsize=XS, color=MUTE, labelpad=4)
    ax.legend([Rectangle((0, 0), 1, 1, color=c) for _, _, c in ltools], [n for _, n, _ in ltools], loc="upper left", ncol=1,
              fontsize=XS, handlelength=0.9, labelspacing=0.25, borderaxespad=0.1, handletextpad=0.35)
    gap = max(G["minimap2_splice"]["long_read"][k]["junc_f1_pct"] - G["VERNIER"]["long_read"][k]["junc_f1_pct"] for k, _ in lcats)
    tv, tm = O["VERNIER_end_to_end_sec"], O["minimap2_end_to_end_sec"]
    mem = O["minimap2_peak_vmhwm_gb"] / O["VERNIER_peak_vmhwm_gb"]
    panel_title(ax, "D", f"Long reads: within {gap:.1f} points of minimap2, {tm / tv:.1f}× faster")

    bx = fig.add_subplot(sub[1]); bx.axis("off"); bx.set_xlim(0, 1); bx.set_ylim(0, 1)
    bx.add_patch(Rectangle((0.0, 0.0), 1, 1, fc="#F5F6FA", ec="none"))
    bx.text(0.06, 0.955, "Real nanopore RNA reads", fontsize=SM, fontweight="bold", va="top")
    bx.text(0.06, 0.895, f"ERR12185721 · {O['n_reads']:,} reads\nwhole human genome", fontsize=6.3, color=MUTE, va="top", linespacing=1.2)

    def pair(y, title, v, m, fmt, vmax):
        bx.text(0.06, y + 0.118, title, fontsize=XS, color=INK, va="bottom")
        for yy, val, c, nm in ((y + 0.06, v, NAVY, "VERNIER"), (y, m, GREY, "minimap2")):
            bx.add_patch(Rectangle((0.06, yy), 0.5 * val / vmax, 0.045, fc=c, ec="none"))
            bx.text(0.06 + 0.5 * val / vmax + 0.02, yy + 0.022, fmt(val) + ("" if nm == "VERNIER" else "  minimap2"), fontsize=XS, color=tcol(c), va="center",
                    fontweight="bold" if nm == "VERNIER" else "normal")
    pair(0.615, f"Run time ({tm / tv:.1f}× faster)", tv, tm, lambda v: f"{v:.1f} s", max(tv, tm) * 1.75)
    bx.text(0.06, 0.575, f"includes index load; aligning alone {O['VERNIER_map_only_sec']:.1f} s", fontsize=6.3, color=MUTE, va="center")
    pair(0.385, f"Peak memory ({mem:.1f}× lower)", O["VERNIER_peak_vmhwm_gb"], O["minimap2_peak_vmhwm_gb"], lambda v: f"{v:.1f} GB", O["minimap2_peak_vmhwm_gb"] * 1.75)
    for yy, s_ in ((0.305, f"Reads mapped: {O['VERNIER_mapped_pct']:.1f}% vs {O['minimap2_mapped_pct']:.1f}%"),
                   (0.23, f"{O['splice_junction_concordance_pct']:.1f}% of junctions agree"),
                   (0.155, f"{O['locus_concordance_pct']:.1f}% of reads placed alike"),
                   (0.08, f"Malformed alignments: {O['VERNIER_cigar_inconsistent']}")):
        bx.text(0.06, yy, s_, fontsize=XS, va="center")
    save(fig, "fig1_unified_splice_and_ram")


# --------------------------------------------------------------------------- Figure 2
def detect_synthetic():
    """Re-run blind detection on the synthetic fixtures (when the index and fixtures are present)."""
    cache = OUT / "chemistry_detection.json"
    try:
        sys.path.insert(0, str(REPO / "src"))
        from vernier import Vernier
        v = Vernier.load_index(MINI_INDEX, n_threads=8)
        keys = ["mode", "cb_stream", "cdna_stream", "cb_spans", "umi_span", "cb_len", "umi_len", "anchor_relative", "concatemer"]
        res = {}
        for name in [r["dataset"] for r in N["blind_chemistry"]["rows"] if r["kind"] == "synthetic"]:
            s = v.detect_chemistry(sorted(str(p) for p in (FIXTURES / name).glob("R*.fastq")))
            res[name] = {"detected": {k: getattr(s, k) for k in keys}}
        cache.write_text(json.dumps(res, indent=1, default=list))
        print("chemistry detection re-run live on", len(res), "fixtures")
    except Exception as e:
        print("live detection unavailable:", repr(e)[:200])
    return json.loads(cache.read_text()) if cache.exists() else {}


def fig2():
    fig = plt.figure(figsize=(7.8, 8.9), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.07, h_pad=0.09, wspace=0.04, hspace=0.06)
    gs = fig.add_gridspec(2, 1, height_ratios=[1.22, 1])
    top = gs[0].subgridspec(1, 2, width_ratios=[1.42, 1], wspace=0.04)
    bot = gs[1].subgridspec(1, 2, width_ratios=[1, 1], wspace=0.05)

    # A  scorecard
    ax = fig.add_subplot(top[0]); ax.axis("off")
    det = detect_synthetic()
    BC = N["blind_chemistry"]
    pretty = {"10x_v3": "10x 3′ v3", "10x_v2": "10x 3′ v2", "10x_5p": "10x 5′", "10x_v3_swapped": "10x v3, files swapped",
              "10x_v3_shallow": "10x v3, shallow", "dropseq": "Drop-seq", "parse_splitpool": "Split-pool, 3 barcodes",
              "indrop_stagger": "inDrop, staggered", "smartseq2": "Smart-seq2, plate", "ont_10x_8pct": "Nanopore 10x, 8% error",
              "kinnex_4x": "PacBio Kinnex, 4 per read", "10x_pbmc_1k_v3": "10x PBMC 1k v3", "10x_pbmc_1k_v2": "10x PBMC 1k v2",
              "10x_pbmc_1k_5p": "10x PBMC 1k 5′", "ENA_dropseq_SRR1873277": "Drop-seq SRR1873277"}
    order = [k for k in pretty if any(r["dataset"] == k for r in BC["rows"])] + [r["dataset"] for r in BC["rows"] if r["dataset"] not in pretty]
    byname = {r["dataset"]: r for r in BC["rows"]}
    rows = []
    for name in order:
        r = byname[name]
        if name in det:                       # geometry from the live detector run
            d = dict(det[name]["detected"])
        else:                                 # lengths from numbers.json; a pass there requires the barcode in the first file
            d = {"cb_len": r["pred_cb"], "umi_len": r["pred_umi"], "concatemer": 1, "cdna_stream": 1, "cb_stream": 0 if r["pass"] else None,
                 "cb_spans": [(0, r["pred_cb"])] if r["mode"] == "standard_droplet" else [],
                 "umi_span": (r["pred_cb"], r["pred_cb"] + r["pred_umi"]) if r["mode"] == "standard_droplet" else None}
        assert (d["cb_len"], d["umi_len"]) == (r["pred_cb"], r["pred_umi"]), name
        label = pretty.get(name, name) + (" (held out)" if r["kind"] == "real_heldout" else "")
        rows.append((label, d, f"{r['truth_cb']} + {r['truth_umi']}", r["pass"], "sim" if r["kind"] == "synthetic" else "real"))
    n = len(rows); ax.set_xlim(0, 100); ax.set_ylim(n + 3.0, -2.7)
    X_NAME, X_G0, X_G1, X_FD, X_RD, X_ST, X_OK = 0, 34, 59, 66.5, 76, 85.5, 95.5
    for x, h in ((X_NAME, "Data set"), (X_G0, "Barcode read, as found")):
        ax.text(x, -0.75, h, fontsize=XS, color=MUTE, va="bottom")
    for x, h in ((X_FD, "Found:\nbarcode\n+ UMI"), (X_RD, "Barcode\nfile"), (X_ST, "Truth:\nbarcode\n+ UMI"), (X_OK, "Match")):
        ax.text(x, -0.75, h, fontsize=XS, color=MUTE, va="bottom", ha="center", linespacing=1.05)
    span = 75.0; sc = (X_G1 - X_G0) / span
    n_ok = n_truth = 0
    for i, (name, d, truth, ok, kind) in enumerate(rows):
        y = i + (0.5 if kind == "real" else 0)
        if i % 2 == 0:
            ax.add_patch(Rectangle((-1, y - 0.5), 102, 1, fc="#F5F6FA", ec="none", zorder=0))
        ax.text(X_NAME, y, name, fontsize=XS, va="center")
        spans = [tuple(s) for s in (d.get("cb_spans") or [])]
        umi = tuple(d["umi_span"]) if d.get("umi_span") is not None else None
        if d["cb_len"] > 0:
            ax.add_patch(Rectangle((X_G0, y - 0.09), X_G1 - X_G0, 0.18, fc=LIGHT, ec="none", zorder=1))
        if spans:
            for a, b in spans:
                ax.add_patch(Rectangle((X_G0 + a * sc, y - 0.3), (b - a) * sc, 0.6, fc=NAVY, ec="white", lw=0.5, zorder=2))
            if umi:
                ax.add_patch(Rectangle((X_G0 + umi[0] * sc, y - 0.3), (umi[1] - umi[0]) * sc, 0.6, fc=OCHRE, ec="white", lw=0.5, zorder=2))
        elif d["cb_len"] > 0:   # located after an adapter, not at a fixed offset
            x0 = X_G0 + 6 * sc
            ax.plot([x0 - 1.2], [y], marker="D", ms=4, color=MUTE, zorder=3)
            ax.add_patch(Rectangle((x0, y - 0.3), d["cb_len"] * sc, 0.6, fc=NAVY, ec="white", lw=0.5, zorder=2))
            ax.add_patch(Rectangle((x0 + d["cb_len"] * sc, y - 0.3), d["umi_len"] * sc, 0.6, fc=OCHRE, ec="white", lw=0.5, zorder=2))
            if d["concatemer"] > 1:
                ax.text(x0 + (d["cb_len"] + d["umi_len"]) * sc + 1, y, f"×{d['concatemer']}", fontsize=6.3, color=MUTE, va="center", path_effects=HALO)
        else:
            ax.text(X_G0, y, "no barcode: cDNA only", fontsize=6.3, color=MUTE, va="center")
        ax.text(X_FD, y, f"{d['cb_len']} + {d['umi_len']}" if d["cb_len"] else "none", ha="center", va="center", fontsize=XS, color=INK)
        cs = d.get("cb_stream")
        ax.text(X_RD, y, "–" if (cs is None or not d["cb_len"]) else ("1 file" if d["cdna_stream"] == cs else f"R{cs + 1}"), ha="center", va="center", fontsize=XS)
        ax.text(X_ST, y, truth if truth != "0 + 0" else "none", ha="center", va="center", fontsize=XS, color=MUTE)
        n_truth += 1; n_ok += bool(ok)
        ax.plot([X_OK], [y], marker="o", ms=8.5, color=TEAL_T if ok else CRIM)
        ax.text(X_OK, y, "✓" if ok else "✗", color="white", ha="center", va="center", fontsize=6.3, fontweight="bold")
    assert (n_ok, n_truth) == (BC["n_exact_pass"], BC["n_tested"])
    nsim = sum(k == "sim" for *_, k in rows)
    ax.plot([-1, 101], [nsim - 0.25, nsim - 0.25], color="#9AA1AD", lw=0.7)
    ax.text(101.5, (nsim - 1) / 2, "simulated", rotation=270, ha="left", va="center", fontsize=XS, color=MUTE)
    ax.text(101.5, nsim + (n - nsim) / 2, "real", rotation=270, ha="left", va="center", fontsize=XS, color=MUTE)
    yk = n + 1.0
    ax.add_patch(Rectangle((X_G0, yk - 0.25), 2.2, 0.5, fc=NAVY)); ax.text(X_G0 + 3, yk, "cell barcode", va="center", fontsize=XS)
    ax.add_patch(Rectangle((X_G0 + 21, yk - 0.25), 2.2, 0.5, fc=OCHRE)); ax.text(X_G0 + 24, yk, "UMI", va="center", fontsize=XS)
    ax.plot([X_G0 + 33], [yk], marker="D", ms=4, color=MUTE); ax.text(X_G0 + 34.8, yk, "adapter", va="center", fontsize=XS)
    
    ax.text(X_NAME, yk, "Zero flags, no barcode list", va="center", fontsize=XS, color=MUTE)
    sb = BC["heldout_pbmc_1k_5p"]
    if sb["sha256_manifest_verified"] and sb["exact_match"]:
        ax.text(X_NAME, yk + 1.35, "Held-out set: files checked against a SHA-256 manifest before the run; the strand was\nalso recovered (antisense, as expected of 5′ chemistry).",
                va="center", fontsize=6.3, color=MUTE, linespacing=1.25).set_in_layout(False)
    panel_title(ax, "A", f"Read layout found from the reads alone: {n_ok} of {n_truth} match the truth", up=3)

    Q = N["quantification_ablation"]
    # B  ablation
    sub = top[1].subgridspec(2, 1, hspace=0.1)
    pd_ = Q["paralog_double_count_truth_500"]; rc = Q["rare_cell_0.5pct_switch_truth_11"]
    specs = [("Molecules counted for a gene\nwith a near-identical copy", 500,
              [("Reads assigned and\nmolecules counted\njointly (VERNIER)", pd_["coupled_em"], NAVY),
               ("Reads assigned first,\nmolecules counted\nafter", pd_["decoupled_em"], GREY)], f"{pd_['decoupled_err_pct']:.0f}% over-counted"),
             ("Molecules of a variant used only by\na rare cell type (0.5% of cells)", 11,
              [("Resolved within\neach cell\n(VERNIER)", rc["per_cell_em"], NAVY),
               ("Resolved with all\ncells pooled", rc["pooled_eb"], GREY)], f"{rc['pooled_leakage_pct']:.0f}% lost")]
    for k, (ttl, truth, bars, call) in enumerate(specs):
        ax = fig.add_subplot(sub[k])
        for j, (nm, v, c) in enumerate(bars):
            ax.barh(j, v, 0.58, color=c, zorder=3)
            ax.text(v + truth * 0.04, j, f"{v:,.0f}" if v >= 10 else f"{v:.1f}", va="center", color=tcol(c), fontsize=SM, fontweight="bold" if c == NAVY else "normal")
        ax.axvline(truth, color=INK, lw=0.9, ls=(0, (4, 2)), zorder=4)
        ax.text(truth * 1.04, -0.6, f"truth {truth}", ha="left", va="bottom", fontsize=XS)
        v2 = bars[1][1]
        ax.text(max(v2 + truth * 0.55, truth * 1.1) if v2 > truth else truth * 1.1, 1 if v2 > truth else 1.0, call, va="center", fontsize=SM, color=CRIM)
        ax.set_yticks([0, 1]); ax.set_yticklabels([b[0] for b in bars], fontsize=XS, linespacing=1.1); ax.set_ylim(1.5, -0.95)
        ax.set_xlim(0, truth * 3.9); ax.tick_params(axis="y", length=0)
        ax.set_xlabel(ttl, fontsize=SM, linespacing=1.15)
        if k == 0:
            panel_title(ax, "B", "Joint counting avoids double counts")

    # C  UMI physics
    sub = bot[0].subgridspec(1, 3, wspace=0.06, width_ratios=[1, 1, 1])
    u = Q["skewed_8bp_umi_saturation_truth_8000"]; ind = Q["ont_1bp_indel_umi_truth_200"]; bf = Q["whitelist_free_shared_mol_lbf"]

    def dots(ax, truth, items, head, lim, ticks):
        for j, (nm, v, c) in enumerate(items):
            ax.plot([truth, truth], [j - 0.2, j + 0.2], color=INK, lw=0.9, ls=(0, (3, 1.5)), zorder=1)
            ax.plot([truth, v], [j, j], color=c, lw=1.6, zorder=2)
            ax.scatter(v, j, s=42, color=c, zorder=3)
            ax.text(0.0, j - 0.27, nm, transform=ax.get_yaxis_transform(), ha="left", va="bottom", fontsize=XS, color=tcol(c), linespacing=1.1)
            ax.annotate(f"{v:,}\n{100 * (v - truth) / truth:+.0f}%", (max(v, truth), j), xytext=(6, 0), textcoords="offset points", ha="left", va="center",
                        fontsize=XS, color=tcol(c), fontweight="bold" if c == NAVY else "normal", linespacing=1.1)
        ax.set_ylim(len(items) - 0.5, -0.95); ax.set_yticks([]); ax.spines["left"].set_visible(False)
        ax.set_xlim(*lim); ax.set_xticks(ticks); ax.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
        ax.set_xlabel(f"Molecules estimated\n(dashed: truth, {truth:,})", fontsize=SM); ax.set_title(" \n" + head, fontsize=SM, loc="left", pad=5, color=INK)
    ax1 = fig.add_subplot(sub[0])
    dots(ax1, 8000, [("distinct UMIs\nseen", u["raw"], GREY), ("corrected, even\nUMI usage assumed", u["uniform_cc"], OCHRE),
                     ("corrected, uneven\nusage (VERNIER)", u["renyi2_cc"], NAVY)], "Short 8-base UMIs,\nunevenly used", (6000, 10400), [6000, 8000])
    panel_title(ax1, "C", "UMI and barcode errors are modelled, not looked up", up=27, reserve=False)
    ax2 = fig.add_subplot(sub[1])
    dots(ax2, 200, [("substitution\nerrors only", ind["hamming1_only"], GREY), ("insertions and\ndeletions too\n(VERNIER)", ind["indel_aware"], NAVY)],
         "Nanopore UMIs with\n1-base indels", (130, 560), [200, 400])
    ax3 = fig.add_subplot(sub[2])
    vals = [("true cell, one\nbase from\nanother cell", bf["real_h1_cell"], TEAL), ("barcode that is\na sequencing\nerror", bf["error_h1_bc"], CRIM)]
    for j, (nm, v, c) in enumerate(vals):
        ax3.barh(j, v, 0.3, color=c, zorder=3)
        ax3.text(v + (14 if v > 0 else -14), j, f"{v:+.0f}", ha="left" if v > 0 else "right", va="center", color=tcol(c), fontsize=SM)
        ax3.text(25, j - 0.24, nm.replace("\n", " ") if False else nm, ha="left", va="bottom", fontsize=XS, color=tcol(c), linespacing=1.1)
    ax3.axvline(0, color=INK, lw=0.8); ax3.set_xlim(-130, 600); ax3.set_ylim(1.45, -1.0)
    ax3.set_yticks([]); ax3.spines["left"].set_visible(False)
    ax3.set_xticks([0, 200, 400]); ax3.set_xlabel("Log Bayes factor for\n“barcode is an error”", fontsize=SM)
    ax3.set_title(" \nBarcodes one base apart,\nno barcode list", fontsize=SM, loc="left", pad=5, color=INK)

    # D  variants + decoys + hardware
    sub = bot[1].subgridspec(2, 4, wspace=0.08, hspace=0.0, width_ratios=[1, 1, 1, 0.9], height_ratios=[1, 0.26])
    G = N["ground_truth_alignment"]
    tl = [("VERNIER", "VERNIER", NAVY), ("STAR_and_STARlong", "STAR", OCHRE), ("minimap2_splice_sr", "minimap2", GREY)]
    dk = G["VERNIER"]["decoy_fp"]; ntot = dk["n_total"]; nrep = ntot - dk["non_repeat_n_total"]
    mets = [("variants", "het_snv_alt_pct", "Alternate allele\nat heterozygous\nsites (%)", (0, 64)),
            ("variants", "del3_exact_3d_pct", "3-base deletions\nplaced exactly\n(%)", (0, 112)),
            ("decoy_fp", "n_fp", f"Decoy reads\nmapped\n(of {ntot:,})", (0, max(G[t]['decoy_fp']['n_fp'] for t, _, _ in tl) * 1.3))]
    for k, (grp, key, yl, lim) in enumerate(mets):
        ax = fig.add_subplot(sub[0, k])
        for j, (tk, nm, c) in enumerate(tl):
            v = G[tk][grp][key]
            ax.bar(j, v, 0.72, color=c, zorder=3)
            if key == "n_fp":
                nr = G[tk][grp]["non_repeat_n_fp"]
                ax.text(j, v + lim[1] * 0.02, f"{v}", ha="center", va="bottom", fontsize=SM, color=tcol(c), fontweight="bold" if tk == "VERNIER" else "normal")
            else:
                ax.text(j, v - lim[1] * 0.04, f"{v:.1f}", ha="center", va="top", fontsize=XS, color="white", rotation=90, zorder=5,
                        fontweight="bold" if tk == "VERNIER" else "normal")
        if key == "het_snv_alt_pct":
            ax.axhline(50, color=INK, lw=0.9, ls=(0, (4, 2)), zorder=4)
            ax.text(2.55, 52, "ideal: 50", ha="right", va="bottom", fontsize=6.3, color=INK)
            ax.set_yticks([0, 25, 50])
        if key == "del3_exact_3d_pct": ax.set_yticks([0, 50, 100])
        if key == "n_fp": ax.set_yticks([0, 25, 50])
        ax.set_ylim(*lim); ax.set_xlim(-0.6, 2.6); ax.set_xticks(range(3)); ax.set_xticklabels([t[1] for t in tl], rotation=40, ha="right", rotation_mode="anchor", fontsize=XS)
        ax.tick_params(axis="x", length=0); ax.set_title(" \n" + yl, fontsize=SM, loc="left", pad=5, color=INK)
        if k == 0:
            first = ax
    Gp = N["gpu_lookup_benchmark"]
    ax = fig.add_subplot(sub[0, 3])
    hv = [("32-core CPU", Gp["cpu_32core_m_lookups_per_sec"], "#7C86C4"), ("H100 GPU", Gp["gpu_h100_m_lookups_per_sec"], NAVY)]
    for j, (nm, v, c) in enumerate(hv):
        ax.bar(j, v, 0.72, color=c, zorder=3); ax.text(j, v + 1.0, f"{v:.0f} M", ha="center", va="bottom", fontsize=XS, color=NAVY)
    ax.set_xticks([0, 1]); ax.set_xticklabels([h[0] for h in hv], fontsize=XS, rotation=40, ha="right", rotation_mode="anchor"); ax.tick_params(axis="x", length=0)
    ax.set_ylim(0, max(h[1] for h in hv) * 1.25); ax.set_xlim(-0.7, 1.7); ax.set_yticks([0, 20, 40])
    ax.set_title(" \nLookups/s,\nkernel only\n(millions)", fontsize=SM, loc="left", pad=5, color=INK)
    cap = fig.add_subplot(sub[1, :]); cap.axis("off")
    all_rep = all(G[t]["decoy_fp"]["non_repeat_n_fp"] == 0 for t, _, _ in tl)
    sp = Gp["speedup_vs_32core_cpu"]
    import textwrap
    lines = [f"Decoys: {dk['non_repeat_n_total']:,} non-human sequences and {nrep:,} telomere and microsatellite repeats that also occur in the human genome. "
             + ("No tool mapped a non-repeat decoy; every mapped decoy is a repeat." if all_rep else "Some non-repeat decoys were mapped."),
             f"GPU lookup kernel: output {'identical to' if Gp['bit_exact_parity'] else 'differs from'} the CPU's, at {sp:.2f}× its speed; "
             f"it is not yet part of the aligner."]
    cap.text(0.0, 0.0, "\n".join(textwrap.fill(l, 76) for l in lines), transform=cap.transAxes, fontsize=6.3, color=MUTE, va="bottom", ha="left", linespacing=1.3).set_in_layout(False)
    gp_word = "GPU exact" + (", not faster" if sp < 1 else f", {sp:.1f}× faster")
    panel_title(first, "D", ("Variants unbiased, only repeats map, " if all_rep else "Variants unbiased; ") + gp_word, up=37, reserve=False)
    save(fig, "fig2_blind_chemistry_and_quantification")


# --------------------------------------------------------------------------- Figure 3
TYPES = {  # lineage -> canonical marker set (public textbook markers)
    "T cells": ["CD3D", "CD3E", "IL7R"], "NK & cytotoxic T": ["NKG7", "GNLY"], "B cells": ["MS4A1", "CD79A"],
    "Plasma cells": ["JCHAIN"], "CD14 monocytes": ["LYZ", "S100A8", "S100A9"], "CD16 monocytes": ["FCGR3A", "MS4A7"],
    "Dendritic cells": ["FCER1A", "CLEC10A", "CD1C"], "Platelets": ["PPBP", "PF4"]}
TCOL = {"T cells": NAVY, "NK & cytotoxic T": TEAL_T, "B cells": OCHRE, "Plasma cells": "#A86A00", "CD14 monocytes": CRIM,
        "CD16 monocytes": ROSE, "Dendritic cells": PLUM, "Platelets": "#5B8C3A"}
UNASSIGNED = "Unassigned"
TCOL[UNASSIGNED] = "#B5B5B5"


def annotate_cells(a):
    """Ward clusters of the Meniscus latent space, each named by its most enriched marker set."""
    from sklearn.cluster import AgglomerativeClustering
    Z = a.obsm["X_meniscus"]; X = a.X.tocsr(); gn = a.var["gene_name"].values
    lab = AgglomerativeClustering(n_clusters=2 * Z.shape[1], linkage="ward").fit_predict(Z)
    tot = np.asarray(X.sum(1)).ravel()
    ks = np.unique(lab)
    rate = np.zeros((len(ks), len(TYPES)))
    for j, genes in enumerate(TYPES.values()):
        g = np.asarray(X[:, np.where(np.isin(gn, genes))[0]].sum(1)).ravel()
        for i, k in enumerate(ks):
            rate[i, j] = g[lab == k].sum() / tot[lab == k].sum()
    enr = rate / rate.max(0, keepdims=True)
    names = np.array(list(TYPES))[enr.argmax(1)].astype(object)
    names[enr.max(1) < 0.5] = UNASSIGNED     # no marker set even half as enriched as in its best cluster
    return np.array([names[np.searchsorted(ks, l)] for l in lab]), lab


def fig3():
    import anndata as ad
    from scipy.io import mmread
    a = ad.read_h5ad(BENCH / "pbmc_1k_v3_vernier_meniscus.h5ad")
    P = N["pbmc_1k_v3_2M_full_grch38"]; V = P["VERNIER"]; CC = V["concordance_vs_STARsolo_EM"]
    M = mmread(STARSOLO / "UniqueAndMult-EM.mtx").tocsc()
    bc = np.array((STARSOLO / "barcodes.tsv").read_text().split())
    feat = [l.split("\t")[0] for l in (STARSOLO / "features.tsv").read_text().splitlines()]
    gi = a.var_names.get_indexer(feat)                      # match genes by identifier, not by row order
    assert (gi >= 0).all(), "STARsolo genes missing from the VERNIER matrix"
    a = a[:, gi].copy()
    st = np.asarray(M.sum(0)).ravel()
    top = np.argsort(-st)[:CC["n_shared_top_cells"]]
    shared = np.intersect1d(bc[top], a.obs_names)
    pos = {b: i for i, b in enumerate(bc)}
    si = np.array([pos[b] for b in shared]); vi = a.obs_names.get_indexer(shared)
    Xex = (a.layers["spliced"] + a.layers["ambiguous"]).tocsr()   # exonic molecules: same definition as STARsolo "Gene"
    vt = np.asarray(Xex.sum(1)).ravel()[vi]; s_t = st[si]
    sg = np.asarray(M[:, si].sum(1)).ravel(); vg = np.asarray(Xex[vi].sum(0)).ravel()
    r_cell = np.corrcoef(s_t, vt)[0, 1]
    ex = sg > 0
    r_gene = np.corrcoef(np.log1p(sg[ex]), np.log1p(vg[ex]))[0, 1]
    print(f"fig3A recomputed: shared={len(shared)} r_cell={r_cell:.4f} r_gene(STAR-expressed)={r_gene:.4f}; numbers.json: {CC}")
    assert abs(r_cell - CC["cell_total_umi_pearson"]) < 5e-4 and abs(r_gene - CC["pseudobulk_log1p_pearson_star_expr"]) < 5e-3, "scatter disagrees with numbers.json"

    fig = plt.figure(figsize=(7.8, 8.4), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.07, h_pad=0.09, wspace=0.05, hspace=0.06)
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.12])
    top_ = gs[0].subgridspec(1, 2, width_ratios=[1.3, 1], wspace=0.05)
    bot = gs[1].subgridspec(1, 2, width_ratios=[1, 1], wspace=0.05)

    # A concordance
    sub = top_[0].subgridspec(1, 2, wspace=0.07, width_ratios=[1, 1.08])
    ax = fig.add_subplot(sub[0])
    lo, hi = min(s_t.min(), vt.min()) * 0.8, max(s_t.max(), vt.max()) * 1.25
    ax.plot([lo, hi], [lo, hi], color=GREY, lw=0.9, ls=(0, (4, 2)), zorder=1)
    ax.scatter(s_t, vt, s=3.5, color=NAVY, alpha=0.55, lw=0, zorder=3, rasterized=True)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    tk = [t for t in (30, 100, 300, 1000, 3000, 10000) if lo < t < hi]
    fmt = lambda v: f"{v / 1000:g}k" if v >= 1000 else f"{v:g}"
    logticks(ax, "x", tk, fmt); logticks(ax, "y", tk, fmt)
    ax.set_xlabel("STARsolo (EM),\nexonic molecules per cell (log)"); ax.set_ylabel("VERNIER, exonic molecules per cell (log)")
    note(ax, 0.05, 0.96, f"r = {r_cell:.4f}\n{len(shared):,} cells", va="top", color=INK, fontsize=SM, linespacing=1.2)
    note(ax, 0.97, 0.03, "dashed: equal", ha="right", va="bottom")
    panel_title(ax, "A", "Counts match STARsolo cell for cell; pseudogenes get more")
    ax = fig.add_subplot(sub[1])
    lx, ly = np.log10(1 + sg[ex]), np.log10(1 + vg[ex])
    hb = ax.hexbin(lx, ly, gridsize=40, cmap="Blues", norm=mpl.colors.LogNorm(vmin=1), mincnt=1, linewidths=0, rasterized=True)
    m = max(np.log10(1 + sg).max(), np.log10(1 + vg).max()) * 1.04
    ax.plot([0, m], [0, m], color=GREY, lw=0.9, ls=(0, (4, 2)))
    ax.set_xlim(-0.15, m); ax.set_ylim(-0.15, m)
    tks = [t for t in (0, 1, 2, 3, 4, 5) if t < m]
    lab = {0: "0", 1: "10", 2: "100", 3: "1k", 4: "10k", 5: "100k"}
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(mpl.ticker.FixedLocator([np.log10(1 + (10 ** t if t else 0)) for t in tks]))
        axis.set_major_formatter(mpl.ticker.FixedFormatter([lab[t] for t in tks]))
    ax.set_xlabel("STARsolo (EM),\nexonic molecules per gene (log)"); ax.set_ylabel("VERNIER, exonic molecules per gene (log)")
    note(ax, 0.97, 0.03, f"r = {r_gene:.3f}\n{ex.sum():,} genes\nSTARsolo detects", va="bottom", ha="right", color=INK, fontsize=SM, linespacing=1.2)
    # ribosomal genes and their pseudogene copies, from numbers.json
    PG = V["pseudogene_check"]; gn = a.var["gene_name"].values
    import re
    for g, d in PG.items():
        is_p = re.search(r"P\d+$", g) is not None
        j = np.where(gn == g)[0]
        x_, y_ = np.log10(1 + d["STARsolo_EM"]), np.log10(1 + d["VERNIER"])
        if len(j) and not (abs(vg[j[0]] - d["VERNIER"]) < 0.02 * d["VERNIER"] + 1 and abs(sg[j[0]] - d["STARsolo_EM"]) < 0.02 * d["STARsolo_EM"] + 1):
            print(f"  note: {g} matrix totals ({vg[j[0]]:.1f}, {sg[j[0]]:.1f}) differ from numbers.json ({d['VERNIER']}, {d['STARsolo_EM']})")
        ax.scatter(x_, y_, s=20, marker="D" if is_p else "o", facecolor=OCHRE if is_p else "#141A4A", edgecolor="white", lw=0.6, zorder=6)
    names = list(PG)
    par, pse = names[0], names[1]
    worst = max((g for g in names if re.search(r"P\d+$", g)), key=lambda g: PG[g]["VERNIER"] / PG[g]["STARsolo_EM"])
    def lab_gene(g, dx, dy, ha, c):
        d = PG[g]
        ax.annotate(f"{g}\n{int(d['VERNIER'] + 0.5):,} vs {int(d['STARsolo_EM'] + 0.5):,}", (np.log10(1 + d["STARsolo_EM"]), np.log10(1 + d["VERNIER"])), xytext=(dx, dy),
                    textcoords="offset points", ha=ha, va="center", fontsize=6.3, color=c, linespacing=1.1, path_effects=HALO, fontstyle="italic",
                    arrowprops=dict(arrowstyle="-", color=c, lw=0.6, shrinkA=1, shrinkB=3), zorder=7)
    lab_gene(par, 4, -26, "center", "#141A4A")
    lab_gene(pse, 28, -14, "center", OCHRE_T)
    if worst != pse:
        lab_gene(worst, -6, 22, "center", OCHRE_T)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc="#141A4A", mec="white", ms=5, label="ribosomal gene"),
                       Line2D([], [], marker="D", ls="", mfc=OCHRE, mec="white", ms=5, label="its pseudogene copy")],
              loc="upper left", fontsize=6.3, handletextpad=0.1, borderaxespad=0.1, labelspacing=0.25, title="whole-run totals,\nVERNIER vs STARsolo", title_fontsize=6.3, alignment="left")

    # B runtime vs RAM (all end to end, 32 threads)
    ax = fig.add_subplot(top_[1])
    def req(t):
        return f"{t['flags_required']} flags" + (" + barcode list" if t["whitelist_required"] else ", no barcode list")
    pts = [("STARsolo (EM)", P["STARsolo_EM"], OCHRE, (-8, 0, "right", "center")), ("kallisto|bustools", P["kallisto_bustools"], PLUM, (-2, -8, "right", "top")),
           ("piscem|alevin-fry", P["piscem_alevin_fry"], TEAL, (8, 6, "left", "center"))]
    for nm, t, c, (dx, dy, ha, va) in pts:
        if t["splice_aware"]:
            ax.scatter(t["wall_sec"], t["peak_rss_gb"], s=44, color=c, zorder=4, edgecolor="white", lw=0.7)
        else:
            ax.scatter(t["wall_sec"], t["peak_rss_gb"], s=34, marker="s", facecolor="white", edgecolor=c, lw=1.4, zorder=4)
        ax.annotate(f"{nm}\n{t['wall_sec']:.1f} s · {t['peak_rss_gb']:.1f} GB\n{req(t)}", (t["wall_sec"], t["peak_rss_gb"]), xytext=(dx, dy),
                    textcoords="offset points", ha=ha, va=va, color=tcol(c), fontsize=XS, linespacing=1.15)
    ax.scatter(V["end_to_end_sec"], V["peak_vmhwm_gb"], s=62, color=NAVY, zorder=5, edgecolor="white", lw=0.7)
    ax.annotate(f"{NAME}\n{V['end_to_end_sec']:.1f} s · {V['peak_vmhwm_gb']:.1f} GB\n{req(V)}", (V["end_to_end_sec"], V["peak_vmhwm_gb"]), xytext=(-3, 8),
                textcoords="offset points", ha="right", va="bottom", color=NAVY, fontsize=XS, fontweight="bold", linespacing=1.15)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(2, 45); ax.set_ylim(0.8, 90)
    logticks(ax, "x", [3, 5, 10, 20, 40]); logticks(ax, "y", [1, 2, 4, 8, 16, 32])
    ax.set_xlabel(f"Run time, {P['n_read_pairs'] / 1e6:.0f} M read pairs, start to finish (s, log)"); ax.set_ylabel("Peak memory (GB, log scale)")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=MUTE, ms=6, label="whole genome, splice-aware"),
                       Line2D([], [], marker="s", ls="", mfc="white", mec=MUTE, mew=1.3, ms=5.2, label="transcripts only")],
              loc="upper left", fontsize=XS, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.3)
    note(ax, 0.99, 0.985, f"{P['STARsolo_EM']['threads']} threads each;\nall times include\nindex load", ha="right", va="top", linespacing=1.2)
    rm = P["STARsolo_EM"]["peak_rss_gb"] / V["peak_vmhwm_gb"]
    kb = P["kallisto_bustools"]["wall_sec"]; ss = P["STARsolo_EM"]["wall_sec"]
    panel_title(ax, "B", f"Whole genome in {rm:.1f}× less memory than STARsolo")
    lines = []
    if V["end_to_end_sec"] < kb:
        lines.append(f"VERNIER finishes {kb - V['end_to_end_sec']:.1f} s ahead of kallisto|bustools;")
    if V["end_to_end_sec"] > ss:
        lines.append(f"STARsolo is {V['end_to_end_sec'] / ss:.1f}× and piscem|alevin-fry {V['end_to_end_sec'] / P['piscem_alevin_fry']['wall_sec']:.1f}× faster")
    note(ax, 0.99, 0.02, "\n".join(lines), ha="right", va="bottom", linespacing=1.2, fontsize=6.3)

    # C UMAP
    types, _ = annotate_cells(a)
    U = a.obsm["X_umap"]; rng = np.random.default_rng(0); o = rng.permutation(len(U))
    ax = fig.add_subplot(bot[0])
    ax.scatter(U[o, 0], U[o, 1], c=[TCOL[t] for t in types[o]], s=5, lw=0, alpha=0.85, rasterized=True)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(True); s.set_color("#9AA1AD")
    ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
    x0, x1 = U[:, 0].min(), U[:, 0].max(); y0, y1 = U[:, 1].min(), U[:, 1].max()
    padx = 0.68 * (x1 - x0); ax.set_xlim(x0 - padx, x1 + padx); ax.set_ylim(y0 - 0.06 * (y1 - y0), y1 + 0.06 * (y1 - y0))
    band = 0.05 * (y1 - y0); cols = {"L": [], "R": []}
    for t in list(TYPES) + [UNASSIGNED]:
        mk = types == t
        if not mk.any(): continue
        p = np.median(U[mk], 0); other = U[~mk]; near = np.abs(other[:, 1] - p[1]) < band
        side = "L" if (near & (other[:, 0] < p[0])).sum() <= (near & (other[:, 0] > p[0])).sum() else "R"
        cols[side].append([t, p, p[1], mk.sum()])
    gap = 0.115 * (y1 - y0)
    for side, items in cols.items():
        items.sort(key=lambda r: r[2])
        for _ in range(200):          # push label rows apart until none is closer than one label height
            moved = False
            for a_, b_ in zip(items, items[1:]):
                if b_[2] - a_[2] < gap:
                    mid = (a_[2] + b_[2]) / 2; a_[2], b_[2] = mid - gap / 2, mid + gap / 2; moved = True
            if not moved: break
        lx_ = x0 - 0.07 * (x1 - x0) if side == "L" else x1 + 0.07 * (x1 - x0)
        for t, p, ly_, n_ in items:
            an = ax.annotate(f"{t}\n{'/'.join(TYPES[t][:2]) if t in TYPES else 'no marker set'} · {n_}", p, xytext=(lx_, ly_), ha="right" if side == "L" else "left", va="center",
                             color=TCOL[t] if t in TYPES else GREY_T, fontsize=XS, linespacing=1.15, path_effects=HALO,
                             arrowprops=dict(arrowstyle="-", color=TCOL[t], lw=0.6, shrinkA=2, shrinkB=1.5, relpos=(1.0 if side == "L" else 0.0, 0.5)))
            an.set_in_layout(False)
    note(ax, 0.985, 0.015, "every called cell drawn;\nlabels: lineage, markers · cells", ha="right", va="bottom", fontsize=6.3, linespacing=1.2)
    panel_title(ax, "C", f"All {a.n_obs:,} called cells form the expected blood lineages", up=6)

    # D markers + molecule classes
    sub = bot[1].subgridspec(2, 3, wspace=0.03, hspace=0.05, width_ratios=[1, 1, 0.8])
    X = a.X.tocsr(); tot = np.asarray(X.sum(1)).ravel()
    cm = mpl.colors.LinearSegmentedColormap.from_list("nv", ["#E6E6E6", "#7C86C4", NAVY, "#141A4A"])
    first = None
    for k, g in enumerate(["CD3D", "MS4A1", "NKG7", "LYZ"]):
        ax = fig.add_subplot(sub[k // 2, k % 2])
        e = np.log1p(1e4 * np.asarray(X[:, np.where(gn == g)[0][0]].todense()).ravel() / tot)
        oo = np.argsort(e, kind="stable")
        sc_ = ax.scatter(U[oo, 0], U[oo, 1], c=e[oo], cmap=cm, s=2.2, lw=0, vmin=0, vmax=np.percentile(e[e > 0], 99), rasterized=True)
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values(): s.set_visible(True); s.set_color("#9AA1AD")
        ax.text(0.05, 0.95, g, transform=ax.transAxes, fontsize=SM, fontstyle="italic", va="top")
        ax.text(0.05, 0.04, f"in {(e > 0).sum()} cells", transform=ax.transAxes, fontsize=6.3, color=MUTE, va="bottom")
        if k == 0:
            first = ax
        if k == 3:
            cax = ax.inset_axes([0.56, 0.9, 0.36, 0.04]); cb = fig.colorbar(sc_, cax=cax, orientation="horizontal", ticks=[])
            cb.outline.set_visible(False); cax.text(0, -0.7, "low", transform=cax.transAxes, fontsize=6.3, va="top")
            cax.text(1, -0.7, "high", transform=cax.transAxes, fontsize=6.3, va="top", ha="right")
    ax = fig.add_subplot(sub[:, 2])
    parts = [("spliced", float(a.layers["spliced"].sum()), NAVY, "spans an\nexon–exon\njunction"),
             ("ambiguous", float(a.layers["ambiguous"].sum()), LIGHT, "exon only"),
             ("unspliced", float(a.layers["unspliced"].sum()), OCHRE, "touches\nan intron")]
    T = sum(p[1] for p in parts); b = 0
    for nm, val, c, why in parts:
        ax.bar(0, 100 * val / T, 0.5, bottom=b, color=c, ec="white", lw=0.8)
        ax.text(0.34, b + 50 * val / T, f"{nm}\n{100 * val / T:.1f}%\n{why}", va="center", ha="left", fontsize=XS, linespacing=1.15,
                color=INK if c == LIGHT else tcol(c))
        b += 100 * val / T
    ax.set_xlim(-0.3, 1.5); ax.set_ylim(0, 100); ax.set_xticks([]); ax.spines["bottom"].set_visible(False)
    ax.set_yticks([0, 50, 100]); ax.set_ylabel(f"Share of {T / 1e6:.2f} M molecules (%)")
    err = V["max_layer_conservation_err"]
    mant, expo = f"{err:.1e}".split("e")
    ax.set_xlabel(f"Classes sum to each\ngene's total per cell;\nlargest gap\n{mant}×10$^{{{int(expo)}}}$", fontsize=6.3, color=MUTE, labelpad=4, linespacing=1.2)
    panel_title(first, "D", "Markers mark their lineages; splicing state is kept", up=6)
    save(fig, "fig3_real_pbmc_and_meniscus_handoff")


if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3"]
    if "1" in which: fig1()
    if "2" in which: fig2()
    if "3" in which: fig3()
