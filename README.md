# Dengue virus genomes: how different are the four serotypes, and where do Indonesian isolates fit?

Dengue is endemic in Indonesia and circulates as four serotypes (DENV-1 to DENV-4).
Infection with one serotype gives lasting immunity to that serotype only, and a
later infection with a *different* serotype carries a higher risk of severe
disease. That clinical fact rests on a genetic one: the four serotypes are far
more different from each other than the usual word "serotype" suggests.

This project quantifies that difference from public genome sequences, and asks a
second question: do dengue genomes collected in Indonesia between 1975 and 2024
group by serotype, or by where and when they were collected?

**Answers, in one line each:**

- Polyprotein sequences are **98.5% identical on average within a serotype** but
  only **71.7% between serotypes** (min 68.2%) — a gap wide enough that the four
  serotypes are better thought of as four closely related viruses than as
  variants of one.
- Every Indonesian isolate groups with the reference of **its own serotype**, not
  with isolates from the same island or the same decade. Serotype identity is
  older and deeper than any geographic signal in this sample.
- GC content along the genome is only **moderately correlated between serotypes**
  (r = 0.36–0.59), so there is no single shared profile — but all four
  independently show **elevated GC in the last 10% of the genome** (+2.5 to +3.9
  percentage points above their own mean).

---

## Data

20 complete genomes downloaded from NCBI GenBank, listed in
[`data/accessions.csv`](data/accessions.csv):

| Group | n | Source |
|---|---|---|
| RefSeq reference, one per serotype | 4 | NC_001477, NC_001474, NC_001475, NC_002640 |
| Indonesian isolates, four per serotype | 16 | Jakarta, Makassar, Bali, Jember and unspecified; 1975–2024 |

The Indonesian isolates were picked by searching GenBank for complete genomes of
each serotype with an Indonesian collection location, then taking four per
serotype spread across the available years, excluding any sequence with more
than 10 ambiguous bases. The raw GenBank files are **not** committed — they are
re-downloaded by `scripts/01_download.py`, so the repository stays small and the
data stays traceable to its source.

## Method

1. Read each genome and its annotation from GenBank format with Biopython.
2. Take the longest CDS — in dengue this is the single polyprotein — and
   translate it independently, as a check that the annotation and the nucleotide
   sequence agree. All 20 genomes pass.
3. Align every pair of polyproteins (global alignment, BLOSUM62, gap open −10,
   extend −0.5) and compute percent identity over all alignment columns,
   gaps included. 190 pairs in total.
4. Build a neighbour-joining tree from the distance `1 − identity`, rooted at the
   midpoint.
5. Compute GC content in 300-nt sliding windows (step 30 nt) along each
   reference, resample the four profiles onto a common 0–1 genome axis, and
   correlate them.

Pairwise alignment of full-length polyproteins is a deliberate simplification —
see [Limitations](#limitations).

## Results

### Genomes are near-identical within a serotype and far apart between serotypes

![Pairwise identity heatmap](figures/identity_heatmap.png)

*Polyprotein amino-acid identity for all 190 pairs. Rows and columns follow the
tree's leaf order; colours mark the serotype. The four bright blocks on the
diagonal are the serotypes; everything off-diagonal sits below 79%.*

| Comparison | Pairs | Mean identity | Min | Max |
|---|---|---|---|---|
| Within serotype | 40 | 98.5% | 97.4% | 99.6% |
| Between serotypes | 150 | 71.7% | 68.2% | 78.5% |

There is no overlap between the two distributions — the lowest within-serotype
pair (97.4%) is still 19 points above the highest between-serotype pair (78.5%).
DENV-1 and DENV-3 are the closest pair of serotypes (~78%); DENV-4 is the most
distant from the rest (~68–70%).

### Isolates group by serotype, not by place or date

![Neighbour-joining tree](figures/nj_tree.png)

*Neighbour-joining tree of the same 20 polyproteins. Each Indonesian isolate sits
inside the clade of its own serotype.*

A 1985 Jakarta isolate is closer to a 2018 isolate of the same serotype than to a
2008 Makassar isolate of a different one. Two isolates collected in Makassar in
the same year (2008) belonging to different serotypes sit in different clades
entirely. The branch lengths between serotypes are an order of magnitude longer
than those within them.

### GC profiles differ between serotypes, but all four rise at the 3′ end

![Sliding-window GC content](figures/gc_sliding_window.png)

*GC content in 300-nt windows along each reference genome, with the DENV-1 gene
map above for orientation.*

Whole-genome GC content is similar across the four serotypes (45.8–47.1%). The
profiles along the genome, however, are **not** interchangeable: resampled onto a
common axis they correlate at only r = 0.36 (DENV-2 vs DENV-3) to r = 0.59
(DENV-1 vs DENV-2) — see `results/gc_profile_correlation.csv`. My first reading
of this figure was that the peaks line up; measuring it showed they mostly do
not, and the eye was being fooled by four busy lines on one panel.

What does hold for all four is the 3′ end: GC in the last 10% of the genome sits
2.5 to 3.9 points above each serotype's own genome mean, covering the end of NS5
and the 3′ untranslated region. Whether that reflects RNA secondary structure in
the 3′ UTR, which is known to be functionally important in flaviviruses, is not
something this analysis can answer.

## Reproducing this

```bash
git clone https://github.com/Apricet/dengue-genome-analysis.git
cd dengue-genome-analysis
pip install -r requirements.txt

python scripts/01_download.py --email you@example.com   # ~20 s, writes data/raw/
python scripts/02_analysis.py                           # ~30 s, writes results/ and figures/
```

NCBI asks every E-utilities user to identify themselves, hence `--email`. The
download script skips files it already has.

```
dengue-genome-analysis/
├── data/
│   ├── accessions.csv          # the 20 genomes, with serotype and role
│   └── raw/                    # downloaded GenBank files (git-ignored)
├── scripts/
│   ├── 01_download.py          # fetch from NCBI
│   └── 02_analysis.py          # all analysis and figures
├── results/
│   ├── genome_summary.csv      # one row per genome
│   ├── identity_matrix.csv     # 20 × 20 pairwise identity
│   ├── serotype_identity_summary.csv
│   ├── gc_profile_correlation.csv
│   ├── gc_3prime_enrichment.csv
│   └── nj_tree.nwk             # tree in Newick format
└── figures/
```

## Limitations

- **Pairwise, not multiple, alignment.** A proper phylogeny would use a multiple
  sequence alignment (MAFFT) and a model-based method (IQ-TREE, RAxML) with
  bootstrap support. Neighbour-joining on pairwise distances recovers the
  serotype structure clearly, but the branch lengths and the relationships
  *between* serotypes should not be read as a formal phylogenetic result, and
  there are no support values on the tree.
- **16 isolates is a convenience sample**, not a survey of dengue in Indonesia.
  GenBank's Indonesian genomes are dominated by a few sequencing efforts —
  Makassar is heavily represented, most of the archipelago is absent — so the
  absence of a geographic signal here is weak evidence at best.
- **Protein-level comparison** hides synonymous variation, which is where most
  recent evolutionary signal sits. Genotype assignment within a serotype would
  need nucleotide sequences of the E gene and reference genotype sets.
- **Collection year is taken from the GenBank record** and is missing or
  imprecise for some entries.

## Sources

- Genome sequences: [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore), accessions in `data/accessions.csv`
- Cock PJA et al. (2009) Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics* 25:1422–3. [doi:10.1093/bioinformatics/btp163](https://doi.org/10.1093/bioinformatics/btp163)

## License

MIT (see [LICENSE](LICENSE)). The sequence data is public domain, from NCBI.
