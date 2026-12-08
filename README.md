# Convergent Evolution of Head Crests in Ducks (Anatidae)

Final project for BINF 6205/8205, Fall 2026 — Raven Griffin

## Question

Did head crests evolve once in ducks and get lost in some lineages, or did they evolve independently several times?

## Main result

Head crests evolved **about 6 times independently**. The ancestor of all true ducks was uncrested (>99%).

| Gain | Species | Support (% of stochastic maps) |
|---|---|---|
| 1 | Falcated Duck (*Anas falcata*) | 100% |
| 2 | Tufted Duck (*Aythya fuligula*) | 99% |
| 3 | Red-crested Pochard (*Netta rufina*) | 99% |
| 4 | Crested Duck (*Lophonetta specularioides*) | 98% |
| 5 | *Aix* + *Cairina* (Mandarin, Wood Duck, Muscovy) | 76% |
| 6 | All mergansers (Smew, Hooded Merganser, *Mergus*) | 70% |

- Net gains: 6.41 (binary coding) and 6.22 (three-state coding); every stochastic map had at least 6
- The equal-rates (ER) model was best in all analyses
- The result was robust to trait coding and taxon sampling (run 1 and run 2 topologies identical for shared species, normalized RF = 0)

## Approach

1. Download complete mitochondrial genomes for Anatidae from NCBI RefSeq.
2. Rotate all circular genomes to a common start.
3. Align (MAFFT), trim (trimAl), and build a maximum-likelihood tree (IQ-TREE).
4. Code crests two ways:
   - **Binary:** 0 = no crest, 1 = crest
   - **Three-state:** 0 = no crest, 1 = crest in one sex, 2 = crest in both sexes
5. Run ancestral state reconstruction (Mk models compared by AIC, `ace`, 500 stochastic maps).
6. Repeat with five additional crested species (run 2) to test the effect of taxon sampling.

## Datasets

| | Run 1 | Run 2 |
|---|---|---|
| Species | 39 | 44 |
| Data | Complete mitochondrial genomes | 41 complete genomes + 3 species with cyt b and/or ND2 |
| Crested species | 9 | 14 |
| Untrimmed / trimmed alignment | [ ] / [ ] bp | [ ] / [ ] bp |
| Best substitution model (BIC) | GTR+F+I+R3 | [ ] |

### Run 2 additions

| Species | Data | Accession(s) |
|---|---|---|
| Hooded Merganser (*Lophodytes cucullatus*) | Complete genome | MW849287.1 |
| Red-breasted Merganser (*Mergus serrator*) | Complete genome | MW849285.1 |
| Wood Duck (*Aix sponsa*) | Cyt b + ND2 (voucher IPMB 7092) | EU585605.1, EU585668.1 |
| Smew (*Mergellus albellus*) | Cyt b + ND2 (voucher IPMB 7165) | EU585653.1, EU585716.1 |
| Crested Duck (*Lophonetta specularioides*) | ND2 only | AF059162.1 |

## Files

### Data

| File | Description |
|---|---|
| `anatidae_mitogenomes_raw.fasta` | 42 genomes, unmodified NCBI download |
| `anatidae_mitogenomes.fasta` | 40 genomes after removing 2 subspecies duplicates |
| `mito_40_rotated.fasta` | 40 genomes rotated to a common start, headers shortened to species names |
| `mito_39.fasta` | Run 1 input: 39 genomes (*Tadorna tadorna* removed) |
| `mito_41.fasta` | Run 2: 39 genomes + 2 added complete genomes |
| `new_genes.fasta` | Run 2: cyt b and ND2 sequences for 3 species |
| `crest_traits_39.csv` | Crest coding for run 1 |
| `crest_traits_44.csv` | Crest coding and accessions for run 2 |

### Alignments and trees

| File | Description |
|---|---|
| `aln_39.fasta`, `aln_39_trimmed.fasta` | Run 1 alignment, untrimmed and trimmed |
| `aln_44.fasta`, `aln_44_trimmed.fasta` | Run 2 alignment, untrimmed and trimmed |
| `run1_39.treefile`, `run1_39.iqtree` | Run 1 ML tree and IQ-TREE report |
| `run2_44.treefile`, `run2_44.iqtree` | Run 2 ML tree and IQ-TREE report |

### Analysis and paper

| File | Description |
|---|---|
| `Run2_Ducks.Rmd` | All analyses: both runs, both codings, tables, figures; saves `duck_results.rds` |
| `duck_results.rds` | Saved results, read by the paper |
| `Convergent Evolution of Head Crests in Ducks Revealed by Ancestral State Reconstruction.Rmd` | Paper (papaja, APA format) |
| `ducks.bib` | References for the paper |
| `fig_gain_branches_run2.pdf` | Branches with crest gains (run 2) |
| `fig2_asr_run2.pdf` | Ancestral states, binary vs. three-state (run 2) |
| `figS1_asr_run1.pdf` | Ancestral states (run 1) |
| `fig3_tanglegram.pdf` | Run 1 vs. run 2 trees |
| `fig4_net_gains.pdf` | Net crest gains across stochastic maps |
| `fig5_densitymap_run2.pdf` | Density map of crest probability along branches |

## Pipeline

### Run 1 (39 species)

NCBI Nucleotide search, downloaded Nov. 24, 2026:
```
Anatidae[Organism] AND mitochondrion[Filter] AND refseq[Filter] AND "complete genome"[Title]
```

```bash
# Remove misidentified Tadorna tadorna
awk '/^>/{skip=($0==">Tadorna_tadorna")} !skip' mito_40_rotated.fasta > mito_39.fasta

mafft --maxiterate 1000 --thread -1 mito_39.fasta > aln_39.fasta
trimal -in aln_39.fasta -out aln_39_trimmed.fasta -automated1
iqtree3 -s aln_39_trimmed.fasta -m MFP -B 1000 -o Dendrocygna_javanica -T AUTO --prefix run1_39
```

### Run 2 (44 species)

```bash
mafft --maxiterate 1000 --thread -1 mito_41.fasta > aln_41.fasta
mafft --addfragments new_genes.fasta --keeplength --thread -1 aln_41.fasta > aln_44_frag.fasta
# Python step merges each species' cyt b + ND2 rows into one row -> aln_44.fasta
trimal -in aln_44.fasta -out aln_44_trimmed.fasta -automated1
iqtree3 -s aln_44_trimmed.fasta -m MFP -B 1000 -o Dendrocygna_javanica -T AUTO --prefix run2_44
```

### Analysis and paper

1. Knit `Run2_Ducks.Rmd` (makes the figures and `duck_results.rds`).
2. Knit the paper Rmd (reads them).

## Data-quality decisions

- **Genome rotation:** GenBank mitochondrial genomes begin at different points on the circle (offsets of ~1,000 bp, ~3,000 bp for swans and *Dendrocygna*, ~8,000 bp for *Aythya nyroca*). Before rotation, *A. nyroca* was 37% gaps; after rotation, 0.01%.
- **Excluded record:** *Tadorna tadorna* NC_024750.1 had the same length as *Anas platyrhynchos* (16,604 bp), shared ~99% of 20-mers with it, grouped inside *Anas* on the tree, and BLAST returned *Anas* as top hits. Treated as a misidentified sample.
- **Composition test:** several sequences failed IQ-TREE's χ² composition test (two swans, *Dendrocygna*, *Mergus australis*, and the three gene-only species). All were kept because they were placed with their expected relatives.
- **Net gains:** stochastic maps sometimes put temporary gain-then-loss pairs on long branches (e.g., the outgroup). Gains are reported as net gains: branches that start uncrested and end crested.

## Software

- MAFFT v7.526
- trimAl
- IQ-TREE 3 (ModelFinder, UFBoot2)
- R 4.4.2 with ape 5.8-1, phytools 2.5-2, phangorn, papaja
- FigTree

## Key references

- Chang G. et al. (2023). The first crested duck genome reveals clues to genetic compensation and crest cushion formation. *Genomics, Proteomics & Bioinformatics* 21(3):483–500.
- Gonzalez J., Düttmann H., Wink M. (2009). Phylogenetic relationships based on two mitochondrial genes and hybridization patterns in Anatidae. *Journal of Zoology* 279:310–318.
- Omland K.E. (1997). Examining two standard assumptions of ancestral reconstructions: repeated loss of dichromatism in dabbling ducks (Anatini). *Evolution* 51(5):1636–1646.

Full reference list: `ducks.bib`.
