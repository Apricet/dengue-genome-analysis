"""
Step 2 - Compare dengue virus genomes (serotypes 1-4, references + Indonesian isolates).

Usage:
    python scripts/02_analysis.py

Reads data/raw/*.gb (made by 01_download.py) and writes:
    results/genome_summary.csv            one row per genome
    results/identity_matrix.csv           pairwise polyprotein identity (%)
    results/serotype_identity_summary.csv mean identity within / between serotypes
    results/gc_profile_correlation.csv    GC profiles correlated between serotypes
    results/gc_3prime_enrichment.csv      GC in the last 10% vs the genome mean
    results/nj_tree.nwk                   tree in Newick format
    figures/gc_sliding_window.png
    figures/nj_tree.png
    figures/identity_heatmap.png
"""
import re
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import Align, Phylo, SeqIO
from Bio.Align import substitution_matrices
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
from Bio.SeqUtils import gc_fraction

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"

# Okabe-Ito colours: distinguishable for people with colour-vision deficiency
COLORS = {"DENV-1": "#0072B2", "DENV-2": "#E69F00", "DENV-3": "#009E73", "DENV-4": "#CC79A7"}
GC_WINDOW, GC_STEP = 300, 30  # sliding window size and step (nucleotides)

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "axes.titlelocation": "left",
    "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.frameon": False,
    "axes.spines.top": False, "axes.spines.right": False,
    "savefig.dpi": 300, "savefig.bbox": "tight",
})


# ---------------------------------------------------------------- 1. read data
def load_genomes():
    meta = pd.read_csv(ROOT / "data" / "accessions.csv")
    rows, records = [], {}
    for _, m in meta.iterrows():
        rec = SeqIO.read(RAW / f"{m.accession}.gb", "genbank")
        records[m.accession] = rec
        src = next(f for f in rec.features if f.type == "source").qualifiers
        loc = (src.get("geo_loc_name") or src.get("country") or [""])[0]
        date = src.get("collection_date", [""])[0]
        # Collection dates come in several formats: "2010", "2018-09-29", "15-May-2023".
        year = re.search(r"(?:19|20)\d\d", date)

        # The longest CDS is the single polyprotein that dengue translates.
        cds = max((f for f in rec.features if f.type == "CDS"), key=len)
        annotated = cds.qualifiers["translation"][0]
        # Translate it ourselves and compare with GenBank's annotation. A difference
        # at position 1 only is the usual convention of writing the initiator as M.
        ours = str(cds.extract(rec.seq).translate(to_stop=True))
        same = ours == annotated or (len(ours) == len(annotated) and ours[1:] == annotated[1:])

        rows.append({
            "accession": m.accession, "serotype": m.serotype, "role": m.role,
            "location": loc, "year": year.group() if year else "",
            "genome_length_nt": len(rec.seq),
            "gc_percent": round(100 * gc_fraction(rec.seq), 2),
            "polyprotein_aa": len(annotated),
            "translation_matches_annotation": same,
            "protein": annotated,
        })
    return pd.DataFrame(rows), records


def label(row):
    if row.role == "reference":
        return f"{row.serotype} reference ({row.accession.split('.')[0]})"
    place = row.location.split(":")[-1].strip()
    return f"{row.serotype} {place} {row.year} ({row.accession.split('.')[0]})"


# ------------------------------------------------- 2. pairwise protein identity
def identity_matrix(df):
    aligner = Align.PairwiseAligner(
        mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=-10, extend_gap_score=-0.5)
    n = len(df)
    ident = np.eye(n) * 100
    for i, j in combinations(range(n), 2):
        aln = aligner.align(df.protein.iloc[i], df.protein.iloc[j])[0]
        c = aln.counts()
        # identity = identical positions / all aligned columns (gaps included)
        ident[i, j] = ident[j, i] = 100 * c.identities / (c.identities + c.mismatches + c.gaps)
    return pd.DataFrame(ident, index=df.accession, columns=df.accession)


def serotype_summary(df, ident):
    sero = df.set_index("accession").serotype
    out = []
    for a, b in combinations(ident.index, 2):
        kind = "within serotype" if sero[a] == sero[b] else "between serotypes"
        out.append((kind, ident.loc[a, b]))
    s = pd.DataFrame(out, columns=["comparison", "identity"])
    return s.groupby("comparison").identity.agg(["count", "mean", "min", "max"]).round(1)


def nj_tree(df, ident):
    names = list(df.accession)
    dist = 1 - ident.values / 100
    lower = [list(dist[i, : i + 1]) for i in range(len(names))]
    tree = DistanceTreeConstructor().nj(DistanceMatrix(names, lower))
    tree.root_at_midpoint()
    tree.ladderize()
    return tree


# ---------------------------------------------------------------- 3. figures
def fig_gc(df, records):
    refs = df[df.role == "reference"]
    fig, (ax_g, ax) = plt.subplots(2, 1, figsize=(7.2, 3.4), sharex=True,
                                   gridspec_kw={"height_ratios": [1, 5], "hspace": 0.35})
    for _, r in refs.iterrows():
        seq = records[r.accession].seq
        starts = np.arange(0, len(seq) - GC_WINDOW, GC_STEP)
        gc = [100 * gc_fraction(seq[s:s + GC_WINDOW]) for s in starts]
        ax.plot(starts + GC_WINDOW / 2, gc, lw=1, color=COLORS[r.serotype], label=r.serotype)
    ax.set_xlabel("Genome position (nt)")
    ax.set_ylabel(f"GC content (%)\n{GC_WINDOW}-nt window")
    ax.legend(ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.01), handlelength=1.2)
    ax.margins(x=0.01, y=0.08)

    # Gene map of the DENV-1 reference (mature peptides)
    keep = {"capsid protein C": "C", "membrane glycoprotein precursor prM": "prM",
            "envelope protein E": "E", "nonstructural protein NS1": "NS1",
            "nonstructural protein NS2A": "2A", "nonstructural protein NS2B": "2B",
            "nonstructural protein NS3": "NS3", "nonstructural protein NS4A": "4A",
            "nonstructural protein NS4B": "NS4B", "RNA-dependent RNA polymerase NS5": "NS5"}
    rec = records[refs[refs.serotype == "DENV-1"].accession.iloc[0]]
    for i, f in enumerate(f for f in rec.features if f.type == "mat_peptide"
                          and f.qualifiers["product"][0] in keep):
        s, e = int(f.location.start), int(f.location.end)
        ax_g.add_patch(plt.Rectangle((s, 0), e - s, 1, fc="0.85" if i % 2 else "0.7", ec="none"))
        ax_g.text((s + e) / 2, 0.5, keep[f.qualifiers["product"][0]], ha="center", va="center", fontsize=7)
    ax_g.set_ylim(0, 1)
    ax_g.axis("off")
    ax_g.set_title("GC profiles differ between serotypes but all four rise at the 3' end "
                   "(genes: DENV-1 map)", pad=18)
    return fig


def gc_profiles(df, records, n_points=300):
    """GC profiles resampled onto a common 0-1 genome axis, so that serotypes of
    different lengths can be compared position by position."""
    out = {}
    for r in df[df.role == "reference"].itertuples():
        seq = records[r.accession].seq
        starts = np.arange(0, len(seq) - GC_WINDOW, GC_STEP)
        gc = np.array([100 * gc_fraction(seq[s:s + GC_WINDOW]) for s in starts])
        out[r.serotype] = np.interp(np.linspace(0, 1, n_points),
                                    (starts + GC_WINDOW / 2) / len(seq), gc)
    return pd.DataFrame(out, index=np.linspace(0, 1, n_points))


def gc_report(profiles):
    corr = profiles.corr().round(2)
    rel = (profiles[profiles.index > 0.9].mean() - profiles.mean()).round(1)
    rel.name = "last_10pct_minus_genome_mean"
    return corr, rel.to_frame()


def fig_tree(df, tree):
    lab = {r.accession: label(r) for r in df.itertuples()}
    col = {lab[r.accession]: COLORS[r.serotype] for r in df.itertuples()}
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    Phylo.draw(tree, axes=ax, do_show=False,
               label_func=lambda c: lab.get(c.name, "") if c.is_terminal() else "",
               label_colors=col)
    ax.set_xlabel("Distance (1 − polyprotein amino-acid identity)")
    ax.set_ylabel("")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_title("Indonesian isolates cluster with the reference of their own serotype")
    return fig


def fig_heatmap(df, ident, tree):
    order = [c.name for c in tree.get_terminals()]
    lab = {r.accession: label(r) for r in df.itertuples()}
    m = ident.loc[order, order]
    fig, ax = plt.subplots(figsize=(7.2, 6.0))
    im = ax.imshow(m.values, cmap="viridis", vmin=60, vmax=100)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([lab[a] for a in order], rotation=90)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([lab[a] for a in order])
    # colour each tick label by its serotype, in the same order as the axis
    sero = df.set_index("accession").serotype
    for axis in (ax.get_xticklabels(), ax.get_yticklabels()):
        for tick, acc in zip(axis, order):
            tick.set_color(COLORS[sero[acc]])
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, shrink=0.6)
    cb.set_label("Polyprotein amino-acid identity (%)")
    ax.set_title("Genomes are ~95–100% identical within a serotype, far less between serotypes")
    return fig


def build():
    df, records = load_genomes()
    ident = identity_matrix(df)
    summary = serotype_summary(df, ident)
    tree = nj_tree(df, ident)
    figs = {"gc_sliding_window": fig_gc(df, records), "nj_tree": fig_tree(df, tree),
            "identity_heatmap": fig_heatmap(df, ident, tree)}
    return df, records, ident, summary, tree, figs


def main():
    RESULTS.mkdir(exist_ok=True)
    FIGURES.mkdir(exist_ok=True)
    df, records, ident, summary, tree, figs = build()
    df.drop(columns="protein").to_csv(RESULTS / "genome_summary.csv", index=False)
    ident.round(2).to_csv(RESULTS / "identity_matrix.csv")
    summary.to_csv(RESULTS / "serotype_identity_summary.csv")
    Phylo.write(tree, RESULTS / "nj_tree.nwk", "newick")
    corr, rel = gc_report(gc_profiles(df, records))
    corr.to_csv(RESULTS / "gc_profile_correlation.csv")
    rel.to_csv(RESULTS / "gc_3prime_enrichment.csv")
    for name, fig in figs.items():
        fig.savefig(FIGURES / f"{name}.png")
        plt.close(fig)
    print(summary, "\n\nGC profile correlation between serotypes:\n", corr,
          "\n\nGC in last 10% of genome, minus genome mean (points):\n", rel)


if __name__ == "__main__":
    main()
