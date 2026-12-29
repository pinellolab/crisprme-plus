# CRISPRme+ — Methods

This document describes the methods introduced in **CRISPRme+** (the 2.3 through 2.10
line: the current release is 2.10.3, whose changes are marked "since 2.10.3" or
"2.10.3"; 2.10.2's and 2.10.1's carry their own numbers, and so on back), intended as a self-contained technical reference and as
source material for the Methods section of the manuscript. It focuses on what is **new or
changed** relative to the original CRISPRme (Cancellieri, Zeng, Lin et al.,
*Nature Genetics* 2023); the core enumeration of candidate off-targets by
CRISPRitz and the primary CFD scoring are unchanged unless stated otherwise. The
machine-learning off-target score is **CRISPR-Bulge** (Yaish & Orenstein,
*Nucleic Acids Res.* 2024); see §8.

**Licence.** CRISPRme+ is released under the **MGB Open Access License 1.0** — free
for non-commercial, non-revenue-generating academic use; commercial use requires a
separate commercial licence (for **both** CRISPRme+ and stock CRISPRme). See
[README §6 License](README.md#6-license).

**Versions and defaults.** From 2.10.0, CRISPRme and CRISPRitz, its search engine, share their
major.minor version: CRISPRme X.Y.z requires CRISPRitz X.Y.*, their patch numbers are independent,
and a breaking change in either package (an index format, the enricher's output) bumps the minor of
both (`docs/RELEASING.md`, Version policy). CRISPRme 2.10.0 installs CRISPRitz 2.10.0, which writes
index format 2 (§9), codes every allele of a split multi-allelic site and reads REF and ALT in
either case (§2), and cuts fake-indel windows of 30 bases on either side of an indel (§4); CRISPRme
2.8.1 runs on CRISPRitz 2.9.1. The Bioconda recipe of CRISPRme 2.10.z asks for `crispritz
>=2.10.0,<2.11`, and that of CRISPRitz 2.10.0 carries `run_constrained: crisprme >=2.10.0`, so that
conda installs it beside no earlier CRISPRme, none of which reads index format 2. The default PAM
and index are SpCas9 NRR's (`NAA`, `NAG`, `NGA`, `NGG`; `20-NRR_3_hg38+hg38_HGDP1kGP`), and the
default bulge budget is 1 DNA + 1 RNA bulge (§5). The indexes of 2.10.0 are published in
`lucapinello/crisprme_plus_indices` (those of 2.8.1 stay in `lucapinello/crisprme-data` and
`lucapinello/crisprme-data-general-index`, §9); the reference indexes and those of HGDP + 1000
Genomes are built on all 455 contigs of hg38 (the Cas12a TTTN indexes hold 454 of them: one unplaced
contig has no TTTN site), those of HPRC and mega on its 24 chromosomes (chr1-22, X and Y). The known
limits of 2.10.0 are gathered in §10, and how its indexes were built and checked in §11.

Sections:
1. [Variant-aware, dictionary-less data model](#1-variant-aware-dictionary-less-data-model)
2. [Homogenization and merging of population VCFs](#2-homogenization-and-merging-of-population-vcfs)
3. [Allele-frequency estimation](#3-allele-frequency-estimation)
4. [Haplotype scanning: observed-haplotype enumeration for phased, unphased, and mixed
   data](#4-haplotype-scanning-observed-haplotype-enumeration)
5. [Search-space control for high-variant-density
   regions](#5-search-space-control-for-high-variant-density-regions)
6. [Functional annotation of off-targets](#6-functional-annotation-of-off-targets)
7. [Shareable off-target assessment report](#7-shareable-off-target-assessment-report)
8. [Off-target scoring, assumptions and
   limitations](#8-off-target-scoring-assumptions-and-limitations)
9. [PAM-less indexes and dynamic PAM filtering](#9-pam-less-indexes-and-dynamic-pam-filtering)
10. [Known limits of 2.10.0](#10-known-limits-of-2100)
11. [Index rebuild of 2.10.0](#11-index-rebuild-of-2100)

Throughout, "protospacer window" means the genomic interval spanned by a
candidate off-target's protospacer plus PAM (and any bulges), i.e. the interval
in which an overlapping genetic variant can create, destroy, or modify an
off-target site.

**Terminology (used throughout).**
- **cis** — two variants are *in cis* when they lie on the **same DNA molecule** (the
  same haplotype / chromosome copy) in one individual, as opposed to *in trans* (on the
  two homologous copies). A co-occurring off-target requires its variants **in cis**.
- **observed haplotype** — a variant-set that occurs in **at least one real individual**
  (§4), as opposed to a synthetic worst-case reconstruction assembled from the union of
  all carriers.
- **CONFIRMED** — phased genotypes prove the variants are carried together in cis (exact
  carriers + joint AF). **PUTATIVE** — co-occurrence is possible but cis is unproven
  (genotyped-unphased panels still name the co-carriers; sites-only panels give a
  conservative min-AF bound with no carriers). See §4 for the three-rung model.
- **worst-possible representative** — a single per-window off-target row that
  upper-bounds the score/severity of every realizable haplotype in that window, emitted
  by the population-level analysis instead of enumerating each haplotype (§5).

**Analysis-mode decision rule.** The **default** (no flag) is **context-aware**: per-sample
(CONFIRMED cis phasing + named carriers + exact joint AF) on a genotyped+PHASED index, or a
population-level worst-possible screen (works on any index, lossless for detection) otherwise
(sites-only/unphased/hybrid/reference-only). Force the population-level analysis
with **`--population-level`** (a resolution choice: which mode is faster depends on the panel, §5);
force resolution with **`--per-sample`** (mutually exclusive) — the latter is inert on a sites-only
index (`mega`). The genotyped+phased panels are `HGDP1kGP` — the recommended default, catalog name
`20-NRR_3_hg38+hg38_HGDP1kGP` (SpCas9 NRR, the default PAM since 2.10.0, for a 20-nt guide; NRG
before, `NRG_3_hg38+hg38_HGDP1kGP` up to 2.8.1): 925 HGDP + 3,166 1000 Genomes = 4,091 samples,
jointly SHAPEIT5 re-phased — or `HPRC`. See
[§5, Search-space control for high-variant-density regions](#context-aware-analysis-mode-per-sample-genotype-resolution-or-population-level-analysis).

---

## 1. Variant-aware, dictionary-less data model

### Motivation
The original CRISPRme makes off-target search variant-aware by *enriching* the
reference genome with population variants and, for reporting, by storing — for
every variant position — the genotype of **every sample** in a per-chromosome
JSON "dictionary" (`my_dict_<chrom>.json`). For the combined 1000 Genomes +
HGDP panel this per-sample store is ≈**152 GB**. That per-sample detail is only
required for *sample-attribution* features (which individuals / populations
carry a given off-target). Finding the variant off-targets themselves and
computing their allele frequency and rsID does **not** require per-sample
genotypes — only the variant alleles and their frequency at each candidate
position.

### Two-tier compact representation
CRISPRme+ replaces the monolithic per-sample dictionary with two tiers:

- **Tier-0 registry (`tier0_registry.py`).** A compact, memory-mapped binary
  index. Each record is one `(position, alternative allele)` pair and stores the
  aggregate counts needed for off-target detection and frequency reporting:
  allele count (AC), allele number (AN), carrier / homozygote / called-individual
  counts, and the rsID — resolved **per group**, where a group is a database
  (e.g. `1000G`), a database × super-population cell (e.g. `1000G::EUR`), and a
  deduplicated **global** aggregate. Records are a fixed-width, sorted array, so
  a lookup is an `O(log n)` binary search directly on the `mmap` — the file is
  never parsed into Python objects. Field widths are chosen per file to minimize
  size (positions as `u32`, counts as the smallest width that cannot overflow).

- **Tier-1 genotype store (`tier1_genotypes.py`).** A compact per-sample carrier
  representation consulted **only** when sample-level attribution is requested
  (the "Samples" column, personal risk cards, per-sample summaries). It
  reconstructs, for a `(position, alt)`, the list of carrier samples and their
  phased or unphased genotypes.

Population summaries (per-database, per-super-population, and global frequency
distributions) are **first-class** and computed at build time, so they are
available without touching Tier-1; per-individual queries remain lazy.

### Compact on-disk encoding of the Tier-0 registry
Physically, the registry is three contiguous sections:

- a fixed-width **record array** — 16 bytes per record (position, reference base,
  alternate base, the record's group count, and offsets into the two following sections);
- a **group blob** — the per-group AC / AN / carrier / homozygote / called-allele counts;
- a deduplicated **string pool** — rsIDs.

The group blob dominates the file (~75–80 %), and within it the allele-number and
called-allele columns are near-constant across the millions of records on a chromosome
(the genotyped panel is essentially the same size everywhere), so the raw layout is
highly redundant.

**Raw layout (default).** CRISPRme+ ships the registry **uncompressed (raw)**: the three
sections are memory-mapped and read by direct `O(log n)` bisection on genomic position,
with **no per-lookup decompression**. This is the fastest option — a dense variant search
does millions of registry lookups (one per candidate off-target window, scattered across a
chromosome), and measurement showed raw lookups are **~2× faster** than the compressed path
even with a warm cache. All shipped indexes (the genotyped HGDP + 1000 Genomes and HPRC panels
and the sites-only mega) use this raw format, for consistency and lookup speed ("speed over
space"). The registry has shipped raw since 2.5.3, and the rebuild for 2.10.0 wrote every
registry raw (§11).

**Optional `zlib` compression.** A block-compressed format is available for
space-constrained storage. Each section is partitioned into 4,096-record blocks,
individually compressed (~3.5× smaller on disk), with a sparse block index in the manifest.
The reader is fully backward-compatible and reads either format byte-for-byte identically.
When a compressed registry is used, a decompressed-block **LRU cache** amortizes
decompression to one pass per block: profiling had shown block `zlib` decompression reaching
**~71 %** of a dense post-analysis with a tiny cache, and the right-sized cache plus an O(1)
LRU cut a dense chr22 SNP post-analysis **326 s → ~89 s (~3.66×)** (measured for the
8→512-block cache step; the speedup is cache-dependent, and the default 4,096-block cache
extends it to the largest contigs) — but the raw default avoids that cost entirely.

| Knob | Default | Effect |
|---|---|---|
| `CRISPRME_REGISTRY_COMPRESS` | `0` (raw) | set `=1` at build time to write the `zlib` block-compressed format |
| `transcode_registry` | — | re-encode an existing raw registry losslessly to compressed (or back), no VCF re-parse |
| `CRISPRME_REGISTRY_CACHE_BLOCKS` | `4096` | decompressed-block LRU cache size (each block ~64 KB; fills only to the blocks a search touches) |

### Out-of-the-box variant search
Because Tier-0/Tier-1 are small, they are shipped **with the pre-built index**
(the Tier-0 registry raw/uncompressed by default, memory-mapped and read on the
fly; zlib block-compression is opt-in). A user who downloads a variant index can
therefore run variant-aware searches — with correct allele frequencies and
rsIDs — without ever materializing the 152 GB of per-sample dictionaries. The
enriched reference genome and the raw VCFs are needed only at *build* time.

---

## 2. Homogenization and merging of population VCFs

CRISPRme+ supports combining several population resources (e.g. 1000 Genomes,
HGDP, gnomAD, HPRC, All-of-Us) into a single variant panel. Correct frequencies
across heterogeneous sources require careful homogenization.

### Homogenization
Each source VCF is normalized so that variant records are directly comparable:

- **Multiallelic decomposition.** Multiallelic sites are split into biallelic
  records (`bcftools norm -m-`) and left-aligned against the reference. The
  carried alternative allele is recoded to the canonical `1` token, so a record
  is unambiguously per-alt. This is the convention the Tier-0 aggregator assumes
  (`alt_index="1"`): a genotype token equal to `1` is *this record's* alt, `0`
  or any foreign alt index (`2`, …) is treated as a called non-carrier allele,
  and `.` is missing. This prevents a `1|2` genotype from being miscounted as
  two copies of alt `1`.

  *Known limit (engine), up to CRISPRitz 2.9.1.* The enricher of CRISPRitz 2.9.1 and earlier writes
  one IUPAC code a position and one SNP entry a position, rebuilt from the reference base by each
  record, so at a position with several biallelic SNP records an index it built, as every index
  published until the rebuild for CRISPRme 2.10.0, searches only the **last** record's ALT: an
  earlier record's ALT is in neither the enriched genome nor the dictionaries nor the Tier-0
  registry nor the Tier-1 genotype store, and an off-target that needs it is not found, or is
  reported at a lower score, without its carriers (a VCF line that lists several ALTs itself is
  coded with all of them). Every release up to 2.8.1 behaves the same (the SNP dictionaries kept one
  record a position, the enriched genome since CRISPRitz 2.6.0), and so does 2.10.0 on such an
  index. On the HGDP + 1000 Genomes panel, 2,486,165 of its 127,666,429 SNP records (1.95 %), at
  2,441,139 positions, are not coded for this reason. Per guide (NRG, 4 mismatches + 1 DNA + 1 RNA
  bulge, per-sample, genome-wide) this leaves 3 to 7 sites whose true CFD puts them in the top-1000
  out of it or understated there, and at most one site reaching CFD ≥ 0.5 in the five guides tested
  (the README's, ACTGA, TRAC, EMX1 and VEGFA site 3; the one is EMX1's chr17:12179615, 11
  haplotypes, CFD 0.508); and 52 to 324 rows per guide (99 % of them at CFD < 0.1) name an
  individual who carries such an ALT, read as the reference base, for a sequence they do not have.
  On chr22, in the normalized source VCF: 45,837 of 1,757,775 SNP records (2.6 %), at 43,389
  positions, are not the last at their position; 5,104 of them have AC ≥ 41 (AF ≥ 0.5 % of 8,182
  haplotypes) and 1,566 AC ≥ 818 (about 10 %). Checked directly at six such positions (the three
  with the highest AC on chr22, two at AC 82 and 257, and chr20:12296886): each earlier ALT, up to
  AC = 8,179 (`rs807755` T>A at chr22:19142014), is absent from the enriched genome's code and from
  all three stores, and only the last record's ALT (AC 1 to 3) is held. CRISPRitz 2.10.0, the one
  CRISPRme 2.10.0 installs, codes every ALT of such a site (`Q`, any base, where the reference base
  and its ALTs cover A, C, G and T) and lists each in the dictionaries with its own record's
  carriers, rsID and AF, so an index it builds, as every one rebuilt for CRISPRme 2.10.0, holds them
  all. Two records of one REF>ALT at a position (362 alleles in the published panels, 351 of them
  pure duplicates) are one allele there: CRISPRitz 2.10.0 lists it once, with the carriers of both,
  a sample both list carrying the ALT on every haplotype slot where either puts it when its two
  calls are phased alike (as many alleles, every separator `|`: `0|1` and `1|0` give `1|1`), and
  otherwise keeping the call with more copies of the ALT, the earlier record's on a tie, as it is
  (CRISPRitz's `docs/MULTIALLELIC_ENRICHMENT.md` §2.3). So too where a VCF line of several ALTs
  lists it, whose calls of it are first written as a split record's (that ALT `1`, every other
  called allele `0`: a `1|2` reads `0|1` for its second ALT). Up to 2.9.1 the later record's entry
  replaced the earlier one, whose carriers were lost. An indel written on two lines is one allele
  too, in one case or in two: VCF 4.x reads REF and ALT whatever their case, and so does the
  fake-indel window (CRISPRitz writes the ALT in place of the REF, and the search reads the window
  in upper case), so CRISPRme reads an indel's or MNV's REF and ALT in upper case. The phased indel
  genotype store keeps a line per record, as the VCF writes it, and its readers (the indel path's,
  the SNP rows' and the carrier gate's) key each in upper case and merge the two lines by the same
  rule; the indel path names the record in upper case (`indel_snp_cis.record_name`: CRISPRitz's
  indel log names each line as written), so the rows of the two fake-indel windows CRISPRitz cuts
  for it fold into one, with the carriers of both lines and the ID and frequency of each, as two
  datasets that give one variant do. Up to 2.10.0 the store held no MNV (its REF and ALT of one
  length). Since 2.10.1 each chromosome's store keeps its MNVs in a file of their own beside the
  indel file, `gt_mnv_<chrom>.tsv.gz`, and its readers read the two files alike: an MNV written on
  two lines, in one case or in two, is one allele too (§4, MNVs in the phased store). An install
  may have no store (an index built with `CRISPRME_INDEL_SNP=0`, or a store whose compile failed,
  which a search notes in its `log_verbose.txt`, once per chromosome), or a store of 2.10.0, which
  has no MNV file (a search notes that too, §4): the indel path then reads a record's carriers
  (with a store of 2.10.0, an MNV's) from CRISPRitz's indel log, phase unknown, those of every line
  of the record (each line's window lists its own; up to 2.8.1 a target with a SNP code in its
  window read the first window's on both, so a carrier only the second line listed was on no row of
  it). Up to
  2.8.1 each reader kept the later line's carriers alone, so a carrier only the earlier line listed
  lost its phased genotype and was listed on no row of the indel, or on some of its alignments only;
  two lines written in two cases (TG>T beside tg>t) were two records, the carriers of one target
  split over two rows named in two cases; and the carrier gate, which reads a row's variants in
  upper case, found no indel written in lower case in its panel. HPRC chr22, normalised as CRISPRme
  builds it (against the soft-masked reference), writes 179 indels on two lines: 39 in one case
  (1,400 carrier listings on the earlier line only) and 140 in two (8,755 carrier listings on one of
  the two only, 917 carriers on both), and 1,546 indel records in lower case. CRISPRitz 2.10.0 reads
  a record's REF and every ALT in upper case, as VCF 4.x does (its `docs/MULTIALLELIC_ENRICHMENT.md`
  §2.1 and §2.9; an ALT holding `<`, a symbolic allele, as written): an SNV whose ALT is written in
  lower case is coded and searched as any other, C>G beside c>g at a position is one allele, one
  dictionary entry with the carriers of both (§2.3), and its dictionary, indel log and fake-indel
  windows name every record in upper case. CRISPRme's readers of the VCF itself read it so too: the
  mega recipe's builders and checks (`build_mega_registry.py`, `prepare_mega_build_vcf.py`,
  `verify_mega_chrom.py`, below), the input validator's full scan, whose survey of repeated REF>ALTs
  keys every REF>ALT in upper case, and the real-data checker (§8). Up to 2.9.1 CRISPRitz read the
  alleles as written: it coded no SNV ALT written in lower case, though its dictionary listed the
  carriers, so a carrier's target through such an SNV was never searched, and it listed C>G beside
  c>G, which it coded alike, as two entries of G. CRISPRme's readers of the dictionary (the Tier-0
  and Tier-1 compiles, the dictionary path of the SNP post-analysis, the indel path) read an SNV's
  REF in upper case and merge two such entries as one allele by the same rule
  (`site_alleles.read_records`; up to 2.8.1 such a pair stopped the Tier-1 compile of the
  chromosome, `duplicate (pos, alt) record`), and its ALT as the dictionary writes it: a dictionary
  of CRISPRitz 2.10.0 holds no lower-case allele, and on an index of an earlier CRISPRitz a
  lower-case ALT, which its genome does not hold, is no allele of any reading (the indel path keeps
  only the ALTs A, C, G and T; up to 2.8.1 its reader of a classic install's dictionary,
  `indel_snp_cis.parse_dict_value`, read the ALT in upper case, so C>g beside C>G was read as G and
  its carriers were listed on targets of G, which their genome does not hold). The published panels
  hold no SNV written in lower case: HGDP + 1000 Genomes holds 6 records in lower case (deletions on
  chr1, chr2, chr10, chr17 and chr21), the mega's merged VCFs 13 (deletions on chr3, chr4, chr5,
  chr10, chr12, chr18 and chr21), HPRC normalised 108,178 (all indels) in v2.0, 2.8.1's
  input, and 37,546 (all indels) in v2.1, 2.10.0's; with CRISPRitz 2.10.0 their indel-log rows and
  fake-indel bases name them in upper case, and every index, dictionary and store CRISPRme reads is
  the same (CRISPRitz's MULTIALLELIC §2.9). CRISPRme's own merge of two listings of one allele
  (`site_alleles.merge_gt`, for a dictionary that lists one twice) reads them by that rule too.
- **Consistent coordinates and contigs** (reference build, chromosome naming)
  across datasets.

### Merging and per-dataset provenance
Datasets are merged (`bcftools merge`) into a combined panel, and allele
frequencies are recomputed on the merged multiallelic records (this depends on
the multiallelic-AF fix in CRISPRitz PR #36). Crucially, CRISPRme+ **preserves
dataset provenance**: allele frequencies are reported per native dataset label
(1000G vs HGDP vs gnomAD are never conflated), and a combined global frequency
is reported over the union panel. This matters because the same variant can have
very different frequencies across ancestries, and a merge must not silently
average them away.

### Panel definition (the genotyped sample set)
The **allele number (AN)**, i.e. the denominator of every allele frequency, is
the number of *genotyped* alleles in the panel. A subtle but consequential point
is that a dataset's sample roster (`samplesID`) may list more samples than are
actually genotyped in its VCF (for the phased 1000 Genomes VCF used here, the
roster lists 3,500 samples but only 2,548 are genotyped). Counting the un-
genotyped "phantom" samples as called reference inflates AN and biases every
allele frequency low. CRISPRme+ therefore defines the panel from the samples
**actually present in the VCF** (VCF-filtered `samplesID`), giving the correct
AN (here 2×(2,548 + 929) = 6,954 for combined 1000G+HGDP autosomes). (This
illustrative example uses the earlier 1000 Genomes 2019 + HGDP merge; the shipped
default is the re-phased HGDP1kGP, 4,091 samples.)

### Two panel modes (genotyped vs sites-only)
The merge above is the **genotyped, cis-capable** mode (`merge_vcf_panels.sh` /
`build_combined_panel.sh`): it keeps per-sample genotypes, recomputes a **pooled**
`INFO/AF` (AC/AN over the union of genotyped samples, `bcftools +fill-tags`), and
feeds the genotype-counting Tier-0 registry. It is correct only when *every* merged
source is genotyped, and it is what enables indel+SNP cis reconstruction.

The **default** shipped index, **`20-NRR_3_hg38+hg38_HGDP1kGP`** (the SpCas9 NRR PAM's, the default
since 2.10.0, for a 20-nt guide; the NRG and NGG indexes of the panel are built from the same data;
2.8.1's archive was `NRR_3_hg38+hg38_HGDP1kGP`), is built in this genotyped mode from the
gnomAD **v3.1.2 HGDP+1kGP** jointly-called callset (GRCh38; 4,091 samples = 925 HGDP + 3,166 1000
Genomes), which CRISPRme+ **re-phases with SHAPEIT5** (`phase_common` scaffold + `phase_rare`).
Re-phasing deliberately **keeps singletons** — the public `phased_haplotypes_v2` release drops
variants at MAC ≥ 2, discarding exactly the rare alleles most relevant to a conservative off-target
screen. Because *both* cohorts are co-phased, the whole panel is **genotyped-phased**, so HGDP
off-targets report CONFIRMED cis with named carriers (the earlier `1000G2021_HGDP` hybrid, which
mixed phased 1000G with *unphased* HGDP, could only call the HGDP portion PUTATIVE). chrX uses a
3-way PAR split with non-PAR **males treated as haploid** (`bcftools +fixploidy`), giving the
correct allele-number denominator (non-PAR AN = 5,990, PAR AN = 8,182). The full re-phasing
protocol, chrX ploidy handling, and validation are documented in
`docs/HGDP_1KGP_PHASED_INDEX_METHODS.md`.

CRISPRme+ also ships an **HPRC pangenome panel** (`hprc_build.sh`) in this same genotyped,
cis-capable mode. It is a *single* source rather than a merge: the HPRC Minigraph-Cactus pangenome —
the **HPRC Release 2 graph `hprc-v2.1-mc-grch38`** (GRCh38; 2.8.1's HPRC indexes were built from
v2.0, `hprc-v2.0-mc-grch38`, and so were the chr22 figures of HPRC measured during development
that this document gives without naming v2.1; those it gives as v2.1's, the release gate's among
them (§10, §11), are of v2.1) —
decomposed to a per-chromosome VCF (`vg deconstruct` → `vcfbub` → `vcfwave`), 232 assembly-derived
genomes (231 individuals + the CHM13 graph backbone). Because the genotypes are **phased** (each
sample is two assembled haplotypes), it supports CONFIRMED cis co-occurrence and named per-sample
carriers like a short-read 1000 Genomes + HGDP panel, while capturing pangenome-specific variation
absent from short-read call sets. The
graph-coverage half-missingness (`1|.`) is handled by recomputing `AF/AC/AN` from the genotypes
(`bcftools +fill-tags`), so the allele-number denominator excludes unassembled alleles.

> **Assembly-search (a complementary, VCF-free approach).** For an individual whose
> genome is fully assembled, CRISPRme+ also offers `assembly-search`, which sidesteps
> variant inference entirely: it searches the two haplotype assemblies (paternal +
> maternal FASTAs) **directly**, lifts each haplotype's off-targets to hg38 via a
> liftOver chain, and reconciles them — a site found on both haplotypes is
> homozygous-equivalent, on one is heterozygous-equivalent, and one with no hg38
> equivalent is *haplotype-non-mappable* (invisible to any reference-based search). A
> haplotype with **no** off-targets at all is a valid outcome, not an error — it
> contributes nothing, so every locus on the other haplotype is heterozygous-equivalent.
> This is the assembly-level counterpart to the vcfwave-derived HPRC index above: the
> index scans one enriched reference for population-level HPRC variation, while
> assembly-search scans a specific individual's assembled genome. It is available on the
> CLI (`crisprme.py assembly-search`) and the web interface.

CRISPRme+ also ships a **sites-only "mega" panel** (`merge_mega_sites.sh`) that
merges heterogeneous **aggregate** resources — 1000 Genomes 2021, HGDP, gnomAD v4.1,
TOPMed, and All-of-Us — where genotypes are unavailable or meaningless (gnomAD is
frequency-only, TOPMed distributes `AN=0`, All-of-Us is a single aggregate
pseudo-sample). Because there is no honest pooled AC/AN across such sources, and no
shared samples to reconstruct cross-source haplotypes, the mega:

1. **normalizes** each source (`bcftools norm -m -any -f REF`: split multiallelics to
   biallelic and left-align, so the same variant from two sources is represented
   identically and merges rather than duplicating; `AF` is `Number=A`, so the correct
   per-alt frequency is carried without reading genotypes);
2. applies a uniform **MAF > 0.001** filter and **strips genotypes** (`view -G`);
3. keeps each source's frequency verbatim as `AF_<source>` and, after
   `bcftools merge -m none`, annotates a per-site **`AF_max`** — the maximum
   `AF_<source>` at that site — as the global summary frequency (no pooled `AF`).

The mega's Tier-0 registry is built **directly from these frequencies**
(`compile_registry_from_info_af`, not from genotypes): each source becomes one
database group with allele count `AC = round(AF · AN_nom)` and `AN = AN_nom` (twice
the source's nominal sample size — so the reported allele frequency reproduces the
source AF exactly, to within `0.5/AN`, and the reported AN is the source's true
cohort size), and the GLOBAL group carries `AF_max`. Per-individual carrier and
homozygote counts do not exist for aggregate data, and none is estimated: the registry
stores 0 for both (the frequency itself is exact), and its manifest marks the panel as
aggregate (`aggregation` `info_af`, and `aggregate_af_only` for each dataset), so the
population-summary companion gives them as NA, not 0 (§7), while `targets-scoring`'s
carrier overlay prints the stored 0 as the carrier count. The Tier-0 registry stores SNPs
only (single-base ref/alt); indels (~24 % of merged sites) are surfaced as off-targets
through the fake-indel genome and **are** per-dataset frequency-annotated via a separate
`indel_af` sidecar (per-dataset `AF_<dataset>` + `AF_max`), which the report reads for the
mega panel.

**The mega rebuilt for CRISPRme 2.10.0** (`seq_script/merge_panels/mega_rebuild.sh`) comes from
the same merged VCFs (`mega.<chr>.afmax.vcf.gz`, `vcfs/hg38_mega` on the Hub), and every part of
it reads one set of records, those CRISPRitz's enricher reads:

1. the build input (`prepare_mega_build_vcf.py`) keeps the records whose FILTER is `PASS` or
   `.` (the merge carried HGDP-2019's `LOW_VQSLOD` and `ExcHet` onto 2,442,989 SNVs and
   1,885,916 indels genome-wide, which the enricher skips and the registry of the shipped mega
   held), sets `INFO/AF` to `AF_max`, SNVs and indels alike (the one global frequency the
   enricher writes into the indel log; the as-run merge wrote no `AF`, so no indel row of the
   shipped mega showed one; it wrote no `AF_max` on chrY, whose 177,968 PASS records then get the
   largest of their sources' frequencies, which `AF_max` is, as `AF_max` and `AF`), and keeps one
   record of each REF>ALT at a position, REF and ALT read in upper case as CRISPRitz 2.10.0
   reads them (`C>G` beside `c>g` is one allele; an ALT holding `<` as written): of an allele
   on two records, the more frequent record (its `INFO/AF`; on a tie, the earlier). The enricher
   merges two SNP records of one allele in its dictionaries, by that rule, but gives each indel
   record a fake-indel window and an indel-log row of its own, while the indel frequencies, the
   registry and the checks hold an allele once. The as-run merge wrote no SNV twice and 8
   indels genome-wide on two lines each, long deletions whose two lines carry one `AF_max`
   (chr1 1, chr4 1, chr7 1, chr10 3, chr13 1, chr21 1; none on chr22 or chr14): with both lines
   the checks of chr21 failed ("1 allele(s) on more than one row"), and with one they pass;
2. one presence genotype, `MEGA`, carrying every ALT of every record (`synth_sites_gt.py`),
   lets the enricher window the indels; one `build-index-only` without `--samplesID` then
   builds the enriched genome (every PASS SNV allele coded, `Q` at a four-allele position), the
   SNP index, the fake-indel genome and its INDELS index (index format 2) and the indel log;
   the presence sample is taken out of the log, and the per-sample dictionaries, which name it,
   removed (`build-index-only` builds no genotype store or phased indel store for a
   sites-only dataset);
3. the registry (`build_mega_registry.py`) and the per-dataset indel frequencies
   (`build_mega_indel_af.py`) read the build input as the enricher does: FILTER `PASS` or `.`; REF
   and ALT in upper case (CRISPRitz 2.10.0: a SNP ALT written in lower case is coded, and held as
   its upper case); a SNP allele is an A, C, G or T over a REF of one base, each ALT of a line of
   several with its own frequencies (a `*` or an `N` is coded by no one and in no store); an
   indel-path allele is one the enricher windows (an MNV included, none within the window's left
   flank of the chromosome's start: 31 bases with CRISPRitz 2.10.0's 30/30 window, 26 with 2.9.1's
   25/27, read from the indel log the build wrote, an indel's POS less its window's start, which
   `mega_rebuild.sh` passes; run directly without the log, `build_mega_indel_af.py` and
   `verify_mega_chrom.py` take 2.9.1's 26, so on a build of CRISPRitz 2.10.0 give them `--log-dir`
   and `--log`); an allele once (the build input holds one record of each). Up to 2.8.1 the registry
   read every record whatever its FILTER, and the indel frequencies took each source's highest of a
   repeated key; and `samplesIDs/<dataset>.samplesID.txt`, which a search names, lists the sources
   as pseudo-samples, as the shipped install does;
4. `verify_mega_chrom.py` reads the source VCF on its own, REF and ALT in upper case as
   CRISPRitz 2.10.0 reads them and names every record in its indel log, and checks every store
   against it: the registry's records are exactly the SNP alleles (each source's frequency
   within half a count of its own, the global group exactly `AF_max` as a count over the
   summed nominal allele numbers of the sources that carry the allele), the indel
   frequencies' and the indel log's exactly the indel-path alleles (one log row each, no
   sample, `AF` = `AF_max`), the enriched genome codes exactly the registry's alleles and
   differs from the reference nowhere else, and the build input is the source's `PASS` and
   `.` records, one of each REF>ALT (the more frequent), none on two records, in one case or
   in two.

Measured on chr22 and chr14 (NRG, a budget of 2 DNA and 2 RNA bulges, as published; chr14 during
development, on fake-indel windows of 25/27, chr22 also with the release's engine): every check
passes (chr22: 982,192 of the 1,101,148 records pass FILTER, 759,909 SNP alleles in the registry at
742,436 coded positions, 222,283 indel-path alleles in the indel frequencies and the log; chr14:
1,882,699 of 2,001,087, 1,460,360 SNP alleles at 1,435,025 positions, 422,339 indel-path alleles),
and the SNP and INDELS indexes and the indel log are byte for byte those of a two-build recipe
validated before it (`mega_build_indels.sh` beside a separate SNP build). On chr21 every check
passes too (956,135 of 1,046,879 records; one a second record of one deletion, left out of the build
input, which with both records gave the indel log that deletion twice and failed the checks), and on
chrY (177,968 of 187,824 records, each given the `AF_max` of its sources; 136,043 SNP and 41,925
indel-path alleles, every indel-log row with its frequency). The registry of the rebuilt mega holds
exactly what its genome codes, so a row names no SNV outside `PASS` and `.`, and every indel row
shows its frequency. Thirteen records of the merged VCFs are written in mixed case, deletions on
chr3, chr4, chr5, chr10, chr12, chr18 and chr21 (two on chr21: 41,806,097 and 44,410,608), which
CRISPRitz 2.10.0 names in upper case in its indel log; the steps above read the VCF so too: read as
written, they failed the checks of each of those seven chromosomes with it ("indel log alleles ...:
N more, N missing"; measured by CRISPRitz's MULTIALLELIC §6.7), which pass read so (chr21 and chr18
measured with the release's engine and readers). The rebuild for this release ran the recipe
genome-wide, and its checks passed on all 24 chromosomes (`docs/INDEX_PROVENANCE.md`, 2.10.0,
Gate A). Its first step alone, run over the 24 merged VCFs, finds the 8 duplicated deletions above
and chrY's missing `AF_max`, and nothing else of the kind.

The two modes are therefore complementary: the genotyped panel gives phased,
cis-capable frequencies over a curated sample set; the mega gives one-scan,
frequency-annotated coverage across the widest set of population resources.

Each registry manifest (`reg_<chrom>.idx`) records the index's **`data_type`** — `sites-only`,
`genotyped-unphased`, `genotyped-phased`, or `hybrid` — plus a `phased` flag per database and
overall, observed from the genotypes at build time. This lets tooling (e.g. the web variant-dataset
selector) identify an index's type and phasing without scanning the multi-GB per-sample dictionary;
a missing flag on an older index falls back to genotype-store presence. The shipped indexes are
`HGDP1kGP` = **genotyped-phased** (the re-phased default, above), `HPRC` = **genotyped-phased**, and
`mega` = **sites-only**; `hybrid` is the fourth possible value, for a merged panel mixing phased and
unphased sources. A registry compiled from a genotyped panel's dictionaries also lists, in its
manifest (`four_base_positions`), the positions whose reference base and SNP ALTs hold all four
bases, an ALT that no sample carries counted: CRISPRitz 2.10.0 codes such a position Q, any base,
and codes an ALT that no sample carries as any other, but the registry holds no record of such an
ALT (it has no group). The SNP post-analysis of a genotyped panel keeps, at a target's column, only
the ALTs the column's code holds: its dictionary and the tiers compiled from it list what the
enrichment coded, so an ALT the code does not hold is another position's. It reads a Q column's ALTs
only at such a position (a Q at a bulge boundary can be a neighbouring position's), so on an index
with the tiers alone it takes the position from this list. A sites-only registry built before
CRISPRme 2.10.0 was read from its VCF, every record of it, and lists ALTs the enrichment never
coded: on an index built by CRISPRitz 2.9.1 or earlier, which codes the last PASS record of a split
site alone (Homogenization, above), the site's earlier records, and on any index non-PASS records
(the mega rebuilt for 2.10.0 reads its records as the enricher does, above, and lists what its
genome codes). Each is the panel's own allele at its own position, so the post-analysis of a
sites-only dataset substitutes every ALT its registry lists at a variant column, whatever the
column's code, a Q included, as up to 2.8.1. A target that only such an ALT brings within the
search's budget is still not found on such an index; a mega index rebuilt by CRISPRitz 2.10.0 codes
every PASS ALT.

### Re-indexing for a different PAM

An enriched reference genome is **PAM-independent**: the per-position IUPAC overlay and the
Dictionaries/registry encode the *variants*, not the nuclease. Only the CRISPRitz search index
(`genome_library/<PAM>_<N>_<ref>+<vcf>`) is PAM-specific. CRISPRme+ therefore publishes the
PAM-independent **enriched-genome kit** for the flagship datasets, so a user targeting a different
nuclease (NGG, NNGRRT, TTTN, …) rebuilds *only* the index off the published enriched genome rather
than re-deriving the variants: since 2.10.0 under `build-inputs/<dataset>.tar.gz` in
`lucapinello/crisprme_plus_indices`, beside the indexes built from them (HGDP + 1000 Genomes,
HPRC and mega; `download --what build-inputs` fetches them there). The kits of 2.8.1, in
`lucapinello/crisprme-data`, were enriched by CRISPRitz 2.9.1 (one allele of a site, narrower
fake-indel windows) and do not match 2.10.0's Dictionaries.
The complete workflow — downloading the kit, indexing a new PAM, and reproducing the kit from
source (including the re-phasing above and the mega merge/filters) — is in
`docs/PRECOMPUTED_INDEXES.md`.

---

## 3. Allele-frequency estimation

For a candidate variant off-target, the reported minor/alternate allele
frequency is

  AF = AC / AN

computed **per group** (global, per-database, per-super-population) from the
Tier-0 registry. The aggregator is ploidy-aware: on autosomes every sample
contributes ploidy 2; on chrX-nonPAR a male contributes ploidy 1 (and is never
double-counted as homozygous), and on chrY females contribute ploidy 0 (they add
no phantom alleles to the denominator). Missing genotypes are treated as
reference for the panel denominator ("missing-as-ref"), so AN is the full
genotyped-panel called-allele count rather than the alleles among carriers only.
Homozygous carriers contribute 2 to AC; heterozygous carriers contribute 1 —
so AF is a true allele frequency, not a carrier-individual frequency.

The Tier-0 registry holds SNPs only. An indel has, in either mode, the `AF` of the index's indel
log, which CRISPRitz `add-variants` copied from the VCF's `INFO/AF` when it built the index, as
rounded there; one whose `AF` the log gives as 0, or not at all, has no frequency. The log holds
none for a record whose `INFO` has `AF` at another place than the VCF's first record on an index
built by CRISPRitz 2.9.1 or earlier (a known limit of its `add-variants`, §8), and none for an
indel of 2.8.1's mega, whose VCF has no `INFO/AF` (only `AF_<dataset>` and `AF_max`, §2). The mega
rebuilt for 2.10.0 sets `INFO/AF` to `AF_max` in its build input (§2), so each indel of its log
has its `AF_max`. Either way, a mega indel's per-dataset frequencies are in the `indel_af.tsv`
companion.

For a multi-variant haplotype off-target, the reported frequency is bounded by
the **rarest** contributing allele (the haplotype can be no more frequent than
its least-frequent variant), and the exact carriers of the haplotype (Section 4)
give the tightest available estimate.

An index without the dict-less tiers (one built without `--samplesID`, such as the one the
benchmark `complete-test` builds) has no Tier-0 registry: a SNP has the `AF` of the classic
per-sample dictionaries, which `add-variants` also copied from the VCF's `INFO/AF`, as
rounded there, with the same limit as an indel's (§8). The benchmark's 1000 Genomes VCF
gives two decimals, so a rare variant reads 0 and has no frequency, and a multi-variant
row's minimum leaves it out. On the NGG index the README's self-test builds
(`complete-test`'s benchmark mode: `20-NGG_2_hg38_chr22+hg38_1000G`, Section 5), a
`--per-sample` search of the README's guide with the `20bp-NGG-SpCas9` PAM, 4 mismatches, 1
DNA and 1 RNA bulge gives 149 of its 184 variant rows a blank `AF` (3 of 184 with the tiers),
and four two-variant rows the frequency of their commoner variant (0.09 to 0.86) for a
haplotype that one to five of the VCF's 2,548 individuals carry. The report of a search on
such an index says so, in either mode; rebuild the index with `build-index-only --samplesID`,
or use a prebuilt one.

---

## 4. Haplotype scanning: observed-haplotype enumeration

### The problem
When more than one genetic variant falls inside a single protospacer window, the
off-target that a real genome presents depends on **which combination of those
variants co-occurs on the same DNA molecule** (haplotype). With *k* variant
positions in the window there are up to 2^*k* possible allele combinations, but
the vast majority never occur in any real individual. Two failure modes must be
avoided:

- **False positives (phantom off-targets).** Enumerating a worst-case
  combination attributed to the *union* of all carriers describes a haplotype
  that **no single individual carries**. In dense, low-complexity regions this
  can stack many variants into a fictional high-scoring off-target. (Empirically
  we observed windows where the union stacked 10–28 variants while the maximum
  *real* cis haplotype carried by any individual was 2.)
- **False negatives (dropped haplotypes).** Conversely, collapsing or capping
  combinations can drop a genuine multi-variant haplotype that a real individual
  carries, under-reporting a real off-target.

### Observed-haplotype enumeration
CRISPRme+ enumerates, for each protospacer window, exactly the variant-sets
(haplotypes) that occur in **at least one real individual**, using the genotypes
in the Tier-1 store (`observed_haplotypes.py`). The number of enumerated
haplotypes is bounded by ≈2×(number of carriers) rather than 2^*k*, so it is
efficient, and each enumerated haplotype carries its **exact set of carriers**
(which in turn yields its exact frequency, Section 3). Cross-individual chimeras
— combinations assembled from variants carried by *different* people — are
**excluded** by construction. A SNP row's target is the reference with the SNP alleles
of a haplotype (the enriched genome holds SNPs only), so it is not the sequence of a
haplotype that also holds an indel changing the target's bases: that haplotype's own
target there is the indel row's, when it is in budget. Since 2.10.0 a per-sample SNP row
does not list such a carrier. The carriers are read against the phased indel genotype
store the indel post-analysis reads (§4, SNP+indel), as an indel row's second indel is:
- an indel changes the target when it deletes or replaces a base of the target's span
  (protospacer and PAM, a DNA-bulge base included) or inserts bases between two of them.
  One whose deleted bases all lie outside the span, its junction at or past the target's
  edge, or that inserts before the target's first base or after its last, leaves the
  target's bases as they are;
- whether the bases change is read on the haplotype's own bases, written with every indel
  of the store it holds there and its own SNP alleles: in a tandem repeat a unit gained or
  lost at the target's edge leaves them as they are (from the first base on, or up to the
  last), and the carrier stays. The bases must be read through the SNPs the row names: a
  haplotype whose indel pushes a named SNP out of the stretch, or deletes its base, has its
  target thanks to the indel, not the SNP;
- a phased carrier is decided by its haplotype: one whose indel is on the other haplotype stays. One
  homozygous for an indel that changes the bases holds it on every haplotype and leaves the row (one
  homozygous for an indel that leaves them as they are stays, as above). Otherwise one whose indel
  call or SNP call is unphased cannot be tied to a haplotype and stays, PUTATIVE, as every carrier
  on an unphased panel is. An indel at the position of a SNP the row names is another allele of that
  base (a VCF writes a haplotype holding both as one record), so a haplotype phased with both is a
  phasing artefact, and it stays; a haplotype whose bases cannot be read leaves the row: a reading
  cannot be read where the bases it compares, its stretch on the haplotype and the target's span,
  reach an indel whose slot is unknown, or two records of one base (two indels whose REFs share a
  base, a SNP alt of the haplotype on a base of an indel's REF); one past those bases, or before
  them, changes none of them and does not stop it, as for an indel row's second indel. Up to
  2.10.0's release gates such a variant anywhere in the frame on a reading's side stopped it: on the
  gate's VEGFA site 3 search (B10: per sample, HGDP + 1000 Genomes), HGDP01087 was left off the
  integrated row at chr10:128,732,537 (−), which names 128,732,546 G>A, its haplotype holding that
  SNP and 128,732,538 C>CCA, a unit of the CA repeat gained at the target's edge, which leaves the
  target's bases as they are, for a SNP alt on the REF of a deletion about 20 bases past the target
  (128,732,578 ATG>A and 128,732,580 G>A on its haplotype). And a reading cannot be read whose frame
  (the target's span and, on either side, its length and the bases the haplotype's indels add or
  delete, `indel_snp_cis.snp_target_frame`) reaches past the bases of the store the search read: a
  search reads the store only around the chromosome's SNP targets, each widened by 500 bases on
  either side (`_SNP_INDEL_MARGIN`, the stretches merged where they meet), so a haplotype whose
  indels there add or delete more than 500 bases less the target's length leaves the row, whatever
  its bases, unless other targets near it widened what was read: a known limit of 2.10.0 (§10);
- a haploid call — a male's on chrX outside PAR — is his one haplotype's, so his calls in a
  window are cis by construction (they make one enumerated haplotype, not every subset of
  them, below) and an indel of his that changes the target takes him off the row, whatever
  else that haplotype holds;
- since 2.10.1 the store's MNVs are read here too, where the chromosome's store has its MNV
  file (§4, MNVs in the phased store). An MNV is read as an indel is. It moves no base: its
  bases stand at the places of the bases it replaces. So one that replaces a base of the
  target's span changes the target, and no repeat puts the bases back. An MNV whose REF holds
  the base of a SNP the row names is **read base by base** (rule 2 below), its own position
  included, where an indel there stays a phasing artefact that keeps the carrier: on a base the
  MNV keeps the row's SNP is the slot's base, on one it replaces the MNV's base is, and a true
  third-base conflict leaves the slot with no sequence there, so it leaves the row. The carrier
  keeps the row only where no base the combined reading changes falls inside the target;
- a row left with no carrier is not reported. The same holds on the classic per-sample
  dictionaries. The population-level analysis (§5) is unchanged: its rows are worst-case
  composites, whose variant combinations the carrier gate checks (§5). With
  `CRISPRME_INDEL_SNP=0`, the opt-out of the SNP+indel co-occurrence, the store is not read,
  and a SNP row lists its carriers as up to 2.8.1.

On chr22 of the HGDP + 1000 Genomes panel, the README guide, NRG, 4 mismatches + 1 + 1, per
sample, up to 2.8.1 3 of 628 highest-CFD SNP rows of the integrated results and 7 of 399 of
the alternative alignments listed such carriers (4,234 listings), and 7 of them had no other
carrier: chr22:21052638 − listed 1,292 carriers of 21052641 G>A, which sits on the same 1,448
haplotypes as 21052640 T>TCACC. Genome-wide, 280 of 65,184 highest-CFD SNP rows (28,700
listings, 13,525 of them carriers homozygous for the indel), and 208 had no other carrier (none
at CFD ≥ 0.2, highest 0.112). Over five guides on chr22, per sample, 2.2% of SNP
row-blocks (990 of 45,921) named such a carrier up to 2.8.1, and 545 of them had no listed
carrier that holds the sequence.

### Behavior by phasing status
The confidence attached to an enumerated haplotype depends on the phasing of the
input genotypes:

- **Phased data** (alleles separated by `|`). The cis/trans configuration is
  known, so a per-individual, per-chromosome variant-set is a **confirmed** cis
  haplotype: that individual carries exactly those variants together on one
  chromosome. A **haploid** call (one allele, no separator: a male's on chrX
  outside PAR) is read the same way since 2.10.0 — it is his one haplotype's, so
  there is nothing to phase — and a missing call (`.`) carries nothing. On the
  classic per-sample dictionaries (an index built without `--samplesID`, no Tier-1
  store) it does since 2.10.0 too: their path put a carrier on each slot whose
  allele was not `0`, so a `.|1` carrier of a SNP was listed on the target of its
  missing slot as well, where that slot holds a called allele at another variant of
  the target (a synthetic world of a split C>A with a `.|1` and a `1|.` carrier).
  Where the slot is missing at every variant of the target, as in an assembly's gap,
  both readings list the carrier on the same rows: on chr22 of HPRC, whose VCF holds
  505,187 calls of a carrier with a missing allele, the README guide's per-sample rows
  at 4 + 1 + 1 are the same either way, though 28 rows of the integrated results and
  295 of the alternative alignments list a carrier whose call has a `.` beside an ALT at
  a variant the row names, and HGDP + 1000 Genomes' dictionary holds none. On an index
  built without `--samplesID`, an unphased call in a VCF that is otherwise phased is put
  on both slots, and the carrier is listed only on the row of the union of its variants
  in the target, not on every subset as below (a known limit, §10).
- **Unphased data** (alleles separated by `/`). The cis/trans configuration is
  unknown, so **every** cis/trans arrangement of the individual's carried variants
  is possible. CRISPRme+ therefore reports **every non-empty subset** of that
  individual's variant-set as a **putative** haplotype (each flagged as
  unconfirmed, none dropped). Enumerating the subsets — not only the maximal union
  — is essential because a variant can *break* an off-target as well as create one:
  e.g. a variant that disrupts the PAM must be droppable, so that a sub-combination
  which keeps the reference allele at that position (and is a genuine off-target
  under one possible phasing) is not hidden by the all-variants union. The subsets
  are the individual's **own** variants only (never cross-individual chimeras); the
  scoring/PAM/mismatch-budget gates prune subsets that are not in-budget PAM-valid
  targets, and identical subsets carried by different individuals are deduplicated.
  This is the sensitivity-first choice — we never omit a haplotype a real
  individual could plausibly carry — bounded by `CRISPRME_IUPAC_CAP` (default **10**): an individual
  carrying more variants than the cap in a single window falls back to the union
  (the combinatorial blow-up is confined to that individual, and the dense window
  is surfaced in the high-variant-density BED). A haplotype holds one allele of a position,
  so no subset and no union takes two ALTs of one: where the individual carries two or three
  ALTs of a position (a `1/2` heterozygote, or a phased slot holding two), there is one union
  per choice of ALT while that makes at most 16, and past that one union, holding at each such
  position the ALT nearest the guide (one the PAM allows, then the fewest mismatches). The
  subsets of a `1/2` carrier's variant-set also take in the ones that hold neither ALT of the
  position, the reference base there, which its genotype rules out (both its slots hold an
  ALT): such a carrier is listed, PUTATIVE, on those rows too (a known limit, §10).
- **Mixed data** (e.g. a merge of phased and unphased sources, or block-phased
  VCFs from WhatsHap/GATK/HapCUT2). Genotypes are handled conservatively:
  same-individual variant-sets are enumerated; combinations that would require
  assuming cis across an unknown or different **phase set (PS)** are reported as
  putative rather than confirmed. Phase-set awareness prevents wrongly fusing
  `1|0` at position A and `1|0` at position B when A and B lie in different
  phasing blocks and are therefore not known to be in cis. When phase-set
  information is unavailable, the whole-chromosome statistical phasing of
  resources like 1000 Genomes and HGDP is assumed (documented), and the
  conservative putative labeling absorbs the residual uncertainty.

Confirmed and putative haplotypes are reported distinctly, so a reviewer can
weight them appropriately.

### Sites-only panels and co-occurrence without genotypes
On a **sites-only / aggregate panel** (the mega index, or any download without a
genotype tier) there are no per-sample genotypes to reconstruct cis, but the
variants co-located in a window still form **putative** haplotypes. CRISPRme+
reports these too, forming a three-rung confidence model:

1. **CONFIRMED** — phased genotypes prove the variants are carried together in
   cis (e.g. 1000 Genomes); exact carriers and joint frequency.
2. **PUTATIVE (co-carrier)** — genotyped but unphased (e.g. HGDP); the individuals
   who carry all the variants are known (a both-carrier count), but cis is unproven.
3. **PUTATIVE (estimated)** — sites-only; no genotypes at all. The variants are
   known to segregate in the population at their marginal allele frequencies, so the
   joint cis frequency is reported as a **conservative upper bound = the minimum
   participating marginal AF** (a cis haplotype can never be more frequent than its
   rarest allele; no LD assumed).

This applies to **both** co-occurrence dimensions: **SNP+SNP** (an off-target that
requires ≥2 nearby SNP alt alleles together; `snp_snp_cooc.tsv`) and **SNP+indel**
(`indel_snp_cooc.tsv`). On a genotyped panel both are emitted CONFIRMED/PUTATIVE with
carriers; on a sites-only panel both fall to rung 3 (PUTATIVE, min-AF, no carriers) —
so the co-occurrence signal is never silently dropped for lack of genotypes.

### SNP+indel off-targets: each carrier's own haplotype
Off-targets that need an indel are searched on the **fake-indel genome**: one short window per indel
(since CRISPRitz 2.10.0, 30 bases of reference, the indel's ALT, then 30 bases of reference; 25 and
27 up to 2.9.1; an `N` between two windows), onto which the build writes the IUPAC code of every SNP
of the enriched genome. A target is searched in its window only where its own bases and its site lie
there, the site being its PAM and the guide's length of bases from it, as CRISPRitz indexes a site,
not an alignment (an RNA bulge leaves the site's far end past the target's first base, a DNA bulge
the target's first base past the site's). So a target of L bases (guide and PAM) with b DNA bulges
holds its record's change only where L + b <= LEFT + 2 and L + b <= RIGHT + 1 (LEFT + 1 for a record
whose REF and ALT differ at their first base, an MNV or complex record, whose first replaced base,
at offset LEFT, is the window's (LEFT + 1)-th): **31 bases on 2.10.0's windows**, every published
index's motif at up to 2 DNA bulges (LEFT = RIGHT = Lmax - 1 + bmax, Lmax = 29, a 21-nt guide and an
8-nt PAM, the longest the general K=8 index serves, bmax = 2, the most DNA bulges the web offers);
27 on 2.9.1's (26 at an MNV), which every SpCas9 site (23 nt) with up to 3 DNA bulges met, but a
27-nt site (SaCas9's 21-nt guide and `NNGRRT`, SaCas9-KKH, Cas12a `TTTV`/`TTTN` at 23 nt) only from
its first base on, a DNA-bulged one not at all (from 3% to 20% of the indel-holding alignment slots
of those enzymes at 1 to 3 DNA bulges; SaCas9 4.2% at one), and a 28-nt one (CEP290's 22-nt SaCas9
guide) at no budget. A target longer than its windows hold cannot be searched, whatever the index:
the search says so on its console and in its parameters (`Indel_window_note`), and the indel search
in its log (`indel_window.target_note`; a search from the web interface, which runs the search
script itself, says so only there, in its `log_verbose.txt`). The window's width is never assumed:
each reader takes a window's left flank from its indel log row (`POS - 1 - start`, the start its
`CHR` field records: `indel_window`), so an index of either release, published or reused, reads
right; each INDELS sub-index records the windows it was built from (`.index_meta.json`'s
`indel_window`; 25/27 is inferred for one of index format 1, which only CRISPRitz 2.9.1 and earlier
build), and a search refuses one beside an indel log of other windows (the two come from two
enrichments, and the log would place every row of it wrong), before it writes anything
(complete-search and the search script, for each dataset of the search, read the index it takes
against the dataset's indel logs, chromosome by chromosome; a variant index of format 1 whose
INDELS index tells nothing is of 25/27: `index_dictionaries`), as a data folder upgraded from
2.8.1 can hold them, an index of 2.8.1 beside the Dictionaries a download of 2.10.0 installed; so
too 2.8.1's enrichment left in place there, which a search with no bulges scans in place of the
index where it holds every chromosome of the genome, and from which a search builds an index it
lacks, told by its fake-indel genome against the indel logs, marked unfinished or not
(`index_dictionaries.enrichment_refusal`);
build-index-only refuses one in place, and also warns of an enrichment in place whose windows the
installed CRISPRitz does not write, and says how to enrich the dataset again. Each names for the
rebuild the variant index of the INDELS index's name too, which a build makes with it from one
enrichment and which holds no window to tell its own (`indel_window.with_its_variant_index`).
An enrichment of 25/27 is one of CRISPRitz
2.9.1 or earlier, which differs from one of 2.10.0 in its SNPs too (2.9.1 enriched only the last ALT
of a site written on several records: on chr22 of HGDP + 1000 Genomes its registry holds 1,711,938
SNPs, 2.10.0's 1,757,775), so all that comes from it goes with it: the advice names, each by
absolute path, the dataset's enriched and fake-indel genomes, its dictionaries and indel logs, its
dict-less tiers and every index of it in the working directory's library, those the run builds next
included (`indel_window.enrichment_stores`; its phased indel genotype store and a sites-only
registry come from its VCFs alone, and stay: a registry whose manifest says sites-only by its
`data_type` or, as 2.8.1's published mega's, which has none (the registry of 2.10.0's mega records
`sites-only`), by its aggregation of INFO AF fields,
`indel_window.registry_data_type`). A dataset enriched anew beside the earlier enrichment's tiers,
taken as emitted, or its variant index, kept as built, would mix the two enrichments' SNPs: on an
enrichment of CRISPRitz 2.9.1 of chr22, the README guide's per-sample search then loses a row at a
site written on two records (chr22:22,888,378, whose carrier HG03453 holds the first record's ALT,
which the kept tiers do not list). Followed word for word there (the rm it prints run from another
directory, its every path absolute), the advice gives a fresh 2.10.0 build's dataset, file for file:
its genomes, dictionaries, indel logs, tiers, phased indel store and indexes, their records included
(2.8.1's reference index stays, which is no dataset's), and the README guide's per-sample search on
it gives that build's tables, byte for byte, and passes the check (41 findings, 0 gating) (without
the IntOGen driver annotation that 2.8.1 install holds and the fresh build's folder does not; with
it, the IntOGen column differs, on 50 rows of the integrated table and 145 lines of the alternative
alignments, and nothing else). With the enriched genome alone removed, as a disk clean-up can leave
it, build-index-only refuses the dataset before it builds anything, and changes nothing; with its
variant index removed too, the README guide's search refuses it before it enriches it. A dataset
whose finished enrichment is not in place is not enriched anew beside the stores an earlier
enrichment of other windows left, its tiers or an index of it (its indel logs tell its windows, or
an INDELS index of it, or a variant index of it in index format 1, which only CRISPRitz 2.9.1 and
earlier build): build-index-only refuses before it builds anything, as does a search that would
enrich the dataset itself (`indel_window.reenrichment_refusal`), naming what to remove; beside the
stores of an enrichment of the installed CRISPRitz's windows, the same enrichment of the same VCFs,
a dataset is enriched anew as before. The refusal goes by what the earlier enrichment's records
tell: with its logs, its INDELS indexes and every variant index of format 1 removed, its tiers or a
variant index of format 2 that CRISPRitz 2.10.0 built from its genome are not caught. A sites-only
dataset (its VCFs name no sample, told by them, else by its registry: `indel_window.sites_only`), as
the mega, is not enriched anew beside the fake-indel windows its logs or INDELS indexes record,
whatever their width: CRISPRitz writes a window only for an indel a sample of the VCF carries, so an
enrichment of its VCFs holds none (the mega's own SNP-side build has, on chr22, a fake-indel genome
of a header alone and an indel log of no row), and its windows come from an enriched-genome kit
whose indels a synthetic sample carries (`seq_script/merge_panels/mega_rebuild.sh`, the mega's
recipe of 2.10.0, builds the whole kit so, in one build; up to 2.8.1 `mega_build_indels.sh` built
its fake-indel half). Enriched anew, it would lose every indel off-target, as CRISPRme 2.8.1 did,
silently; every message on such a dataset points to its kit, to its archive and kit of CRISPRme
2.10.0, or to that recipe, not to build-index-only (`indel_window.sites_only_way`:
build-index-only's warning, the refusals, and the search's and the indel search's notes of windows
too short). The recipe builds the dataset whole, its VCFs, registry and indel frequencies too, and
refuses a working directory that holds any of it before it makes anything there, so the messages
name it run in a new working directory, its parts then moved in place of the dataset's: of all that
came from the kit in place, which each message names for removal first by absolute path, a search's
note the dataset's indexes by a `find` of their name patterns, which take those the search builds
from that kit after it is printed too (`indel_window.kit_removal`, `index_removals`: a command that
does the same pasted into bash or into zsh, the default shell of macOS), and of those three
(`indel_window.rebuild_kit_way`; `docs/TROUBLESHOOTING.md` §12, whose commands remove each part by
name once the recipe has built the whole dataset, and change nothing in the data folder where it
fails). On chr22, with the published mega's registry (no `data_type`) and its kit's indel log of
25/27, neither kit nor index in place, build-index-only refuses the dataset in 1 s, building nothing
and naming no registry; beside the kit's log of 30/30 it refuses too, saying to put the kit back;
with the 25/27 kit in place it builds (its INDELS index records 25/27) and warns with that advice,
whose rm, run from another directory, leaves the registry, the indel frequencies, the phased indel
store and the VCFs; and with the kit's fake-indel genome beside the log of 30/30 it refuses in 3 s,
before the reference index, its second way out the kit built again. Nor is an index built from an
enrichment in place whose fake-indel genome holds other windows than the dataset's indel logs record
(`indel_window.fake_window_disagreement`: each window where its log row's `FAKEPOS` places it, an
`N` after it, its left flank the row's `refseq`), as where a download installs an index's logs,
dictionaries and tiers beside an enrichment made by another CRISPRitz: such a build would record the
logs' windows on each INDELS sub-index, which every search would then read with those logs, every
indel row misplaced. build-index-only refuses it before it builds anything (the reference index
included, hours on a whole genome); a search that would build an index from it refuses it before it
puts the SNP codes on that genome, which the overlay places by the logs (on an enrichment of
CRISPRitz 2.9.1 of chr22 beside logs of 30/30, an overlay by the other enrichment's logs would put
641,930 codes at the wrong bases); the overlay itself refuses such a genome
(`overlay_indel_snps.NotItsLog`), `pool_index_indels` a chromosome so cut, and `download --what
index` warns of it. There, its INDELS index removed, the README guide's search refuses in 89 s,
naming what to put back or remove, its fake-indel genome unchanged, and build-index-only refuses in
1 s, building nothing; on that enrichment with its own logs, the same search builds the INDELS index
from it, records 25/27 on it, and gives the tables of the same search before this change (but for
the IntOGen column, whose BED that copy lacks), passing the check (18 findings, 0 gating). On every
row of the chr22 enrichments of the configurations below (HGDP + 1000 Genomes at 30/30 and at 25/27,
CRISPRitz 2.9.1's own, HPRC, its unphased copy, the mega, the self-test's) genome and logs agree,
and a 25/27 genome read with 30/30 logs, or the other way round, disagrees at its first window. The
wider windows make the fake-indel genome 14% larger there (15.6 MB against 13.7 MB) and an INDELS
index 21% to 22% (NRG's 61.2 MB against 50.6, SaCas9's `NNGRRT` 8.7 MB against 7.1), and CRISPRitz's
search of it about 30% slower: on one thread, as the indel search runs it on a chromosome, 33 s
against 25 for the README guide (NRG, 4 + 1 + 1), 40 against 31 for TRAC, 114 against 89 for the
three repeat-rich guides and 21 against 16 for SaCas9's 21-nt guide at 4 + 1 + 1 (medians of three
runs on one node, with the same tree), for 31% to 43% more raw targets. For the README guide every
added target lies in a flank, which the post-analysis drops (2,986,768 such targets against
1,582,922, beside the same 2,904,487 targets that hold a base of their indel, and the same 311
rows); its whole per-sample search, run on both at once, took 96 min against 95, its indel
post-analysis 858 s against 823. What the windows change in the searches' rows is measured in §8. An
index of format 1 (CRISPRitz 2.9.1) also lost a target whose site's guide region ends within its
budget of the window's edge, the `N` in its pad: every budget of a 27-nt motif on 25/27 windows, so
for SaCas9 the sites that start within the budget of a window's first base (at it, for a search
without bulges: 2,103 carrier targets at 6 records on chr22 of HGDP + 1000 Genomes for one guide, 2
mismatches); an index of format 2 (§9) holds them. The search engine matches a code when **any** of
its alleles fits the guide (or the PAM), so one raw indel target stands for every combination of the
window's SNP alleles at once; only the genotypes say which of them exist. The indel post-analysis
therefore resolves each such target **per carrier haplotype** (`indel_snp_cis.resolve_target`):

- every haplotype that carries the indel gets **its own allele** at each code column — the SNP alt
  it carries, else the reference base — and the haplotypes left with the same sequence form **one
  reported row**, listing only their individuals and naming the SNP alts they hold next to the indel
  (Variant info, rsID, MAF). CRISPRitz 2.10.0 writes the entry of each alt of a SNP with several
  alts on one VCF line in split form (`1` that entry's alt, `0` the reference or another alt: a 2|1
  carrier of C>A,T reads 0|1 under A and 1|0 under T), so every reader ties each such alt to `1`,
  its own, beside any other line of the position, two lines of several ALTs included. A dictionary
  of an earlier CRISPRitz (2.9.1) keeps the line's raw genotype under each alt (2|1 under A and
  under T), and each genotype is then first read against its own alt's allele index: the index every
  carrier of the alt holds, less, where that leaves several, the indexes the position's other alts
  of a line of several ALTs settle (each alt of one character the dictionary lists there, the `*` of
  a spanning deletion among them; an indel's ALT is in no entry). An alt whose carriers hold no
  index but 0 and 1 settles none: the dictionary lists a position's every line, and the `1` of a
  line of one ALT (or of the entry CRISPRitz 2.10.0 merges from two lines, written as one of a line
  of one ALT) numbers its own line, not the other line's ALTs (C>G beside C>A,CT, a carrier 1|2 of
  the second: read with C>G's `1` taken off, A would be tied to `2`, the insertion's number, and
  read on the insertion's slot, so the carrier would lose its target of A and the deletion beside
  it). Within one line of several ALTs no such alt settles an index another needs: a carrier of two
  one-base ALTs is listed under both, with both indexes. Where the genotypes still cannot tell
  (every carrier of two alts is 1|2, or of an SNV and an indel or a `*` of its line, also beside a
  line of one ALT of the position) no slot can be tied to the alt and the carrier is resolved as an
  unphased one. With such raw numbers two lines of several ALTs at one position are not told apart:
  an alt of one can be tied to an index of the other's (the input validator warns of such positions,
  among each VCF's first 1,000 records on every run and in the whole file with
  `--full_input_validate`; none is in the published panels' chr22, and every line of several ALTs of
  HF's raw HPRC `vcfwave` chr22 VCF is alone at its position). On synthetic worlds, through the real
  CLI with CRISPRitz 2.10.0's split form, every carrier's target, phase and variants are those its
  haplotypes hold (an independent haplotype oracle, per sample), two lines of several ALTs at one
  position and a line of several ALTs beside a split record among them, where the raw numbers lose a
  carrier's phase or its target (in one world, a carrier's CFD-1.0 target, which 2.8.1 reported);
- a sequence whose PAM no longer satisfies the searched motif, or whose mismatches,
  recounted on the concrete sequence, exceed `--mm` or `--max-total-edits`, is **dropped**:
  a raw target that no individual carries gives no row;
- an individual whose genotypes cannot put an allele on the indel's haplotype (an unphased
  call, a missing allele, no phased indel genotype, a haploid call against a diploid one, two
  ALTs of one position on the indel's slot, which is no haplotype) gets the **strongest target
  its own alleles allow** on each alignment (the guide's base wherever it carries it and the
  alignment pairs the position with a guide base; elsewhere, a DNA bulge included, and at the
  PAM jointly, the alleles that maximize CFD among those the motif allows; a search that
  scores no CFD, with a 5′ PAM or a guide or PAM not 20 and 3 nt long, takes there the
  reference base where its alleles and the motif allow it, else the first of A, C, G, T they
  allow), PUTATIVE in the co-occurrence companion: it is never listed for an allele it does
  not carry, its ALT copies at a position counted against its call (the reference stays
  possible unless they fill its slots: two ALT copies of a diploid leave it out). The carriers
  of an equal-length multi-base record (an MNV, AC>TG),
  which CRISPRitz puts in a fake-indel window as it does an indel, were always in this case up to
  2.10.0: the phased indel genotype store kept only records whose REF and ALT differ in length
  (and, since 2.10.0, whose FILTER is `PASS` or `.`, as the enricher reads: §8). Since 2.10.1
  that holds only where the chromosome's store has no MNV file, as a store of 2.10.0 has none;
  elsewhere the MNV file gives their phase, and only a carrier whose call the list above names
  (an unphased one, say) is in this case (below, MNVs in the phased store). With
  **no genotypes at all** (a sites-only panel such as `mega`) the row
  holds that worst case over the code's alleles, keeps the carriers the indel log lists,
  and its co-occurrence is rung 3 above (PUTATIVE, min-AF bound); with no SNP genotypes
  (no Tier-1 store and no classic dictionaries, as after
  `download --what index --no-genotypes`) the row is that worst case too, under every
  carrier of the indel the log lists, PUTATIVE;
- the fake-indel window holds **one indel**, so a haplotype that carries a second indel inside the
  target may not have the window's sequence there, and whether it has is read on its bases, not on
  the indel's position: the reference around the target is written out with every indel of the
  phased store the haplotype carries there and its own SNP alleles, and the haplotype is listed when
  the target's bases are on it at the target's place, from the target's first base on or up to its
  last base, through the indel (not in a stretch that another of its variants lengthened, pushing
  the indel out of it). In a tandem repeat a unit gained or lost at the target's edge leaves the
  bases as they are (the repeat puts the same bases back), so such a carrier keeps its row. That row
  is the window's target's: it names the SNP alts the haplotype holds at the window's code columns,
  not those of the carrier's own target, which holds its second indel (no row names two indel-path
  records). Where the second indel pushes a SNP the row names out of the stretch read, the carrier's
  own target does not hold that SNP, and the row names it all the same: a known limit of 2.10.0
  (§10), for which no fix is planned yet. How often depends on the guide and on its repeats: the
  release gate's genome-wide checks of HGDP + 1000 Genomes at 4 mismatches and 1 DNA and 1 RNA bulge
  (§8) count carriers listed through a second indel whose own target is not the row's 3 times for
  the README guide (NRR, per sample) and 9,059 times at 435 sites, by 3,583 samples, for the three
  repeat-rich guides per sample, almost all of them VEGFA site 3's in GT repeats (9,022 at 414
  sites; one alternative alignment at chr2:2,873,200 (+) lists 2,972 carriers so), and §10 gives
  each search, with the targets this limit leaves unreported (§8, residuals). On 1000 Genomes chr22,
  the search of seven guides at 4 mismatches and 2 DNA and 2 RNA bulges, per sample, lists one such
  carrier: NA20515 on chr22:50,299,296 (+) of VEGFA site 1, whose 50,299,313 C>CG pushes the row's
  50,299,316 T>G out of its target (its own target holds the insertion 50,299,300 T>TG and that
  second one). One whose second indel changes the bases is not listed for it, on any indel row (§8,
  residuals), nor one whose bases cannot be read either way: each way meets an unphased or missing
  SNP call, an unphased indel that does not itself change the target, or two of its variants that
  overlap, two records of one base: two other indels whose REFs share a base (any two at one
  position do, even a duplication and the deletion of the same bases, which together would leave the
  reference), or a SNP on a base of the second indel's REF. A reading from the target's first base
  on meets no variant upstream of that base, one up to its last base none downstream of it, and
  neither meets one whose REF holds none of the bases it compares: those of the stretch on the
  haplotype and those of the target on the window, which it reads with the haplotype's own alleles.
  Up to the release gate of 2.10.0 any such variant of the reading's side within the bases written
  out stopped it: on the gate's VEGFA site 3 search (B10: NRG, 4 mismatches and 1 DNA and 1 RNA
  bulge, per sample, on HGDP and 1000 Genomes) six carriers whose haplotype holds the target at its
  start, through a second indel that leaves the target's bases as they are, were left off it. Their
  reading from the first base on met two records of one base 2 to 41 bases past the target, as
  HG03120's on chr5:146,361,254 (+) met 146,361,314 GGGA>G and 146,361,315 GGA>G on the same slot,
  and their reading up to the last base, which reaches no variant past the target, does not find the
  target's bases through the indel. That second indel is an insertion whose first 1 to 5 bases are
  the target's last, those the repeat goes on with (HG03120's 146,361,281 A>AGTGT), or a repeat unit
  deleted 2 to 5 bases from an end of the target, but on HGDP00478's rows of chr5:141,655,182 TAC>T:
  there it is 141,655,188's deletion of 37 bases, (AC)13 and an 11-base linker, which starts after
  the target's sixth or seventh base on the + strand, runs past its reference end and joins two AC
  runs. Where a second indel deletes the base at the target's first or last place, the reading
  starts where that base stood or ends where it stood. A second indel inserted right next to the
  indel's anchor base is inside the target. A carrier whose second indel inside the target has an
  unphased call cannot be tied to a haplotype, so it stays listed, PUTATIVE, as every carrier on an
  unphased panel is; this holds even when another, phased second indel on its indel haplotype
  changes the target, so such a carrier is listed for a row its indel haplotype does not have (§8,
  residuals). Up to 2.10.0 an MNV was in no store the search reads (the phased indel store kept
  records whose REF and ALT differ in length, the SNP tiers SNVs), so a carrier whose indel
  haplotype also holds an MNV that changes the target was listed for the target that haplotype
  would hold without it, a sequence it does not have: a known limit of 2.10.0 (§10), which a store
  without its MNV file keeps. Since 2.10.1 an MNV of the store's MNV file is a second record of the
  slot, read as a second indel is (below, MNVs in the phased store). On the same phased slot, an
  indel overlapping the first at another position (one complex allele the VCF splits into
  overlapping records, or a repeat's indel that the VCF left-aligns onto the last bases of a complex
  allele next to it; the window keeps the reference there) takes the haplotype off the target's
  rows, whatever
  its bases, when it changes the reference bases the target covers. Those are the places of the
  target's own bases and, since the target holds a base of the first indel's ALT (every indel row's
  target does), that indel's whole REF, however far inside a long ALT the target lies. The second
  indel changes them when it deletes or replaces one of them that the first does not delete or
  replace itself, or adds bases between two of them, as an insertion inside the first indel's REF
  always does (a haplotype carrying the first has no place for bases added between two it replaces).
  One that changes none of them leaves the target's bases as the window has them, on every reading
  of the slot that keeps the first indel's ALT whole, and the haplotype keeps the row: a variant
  only on bases the indel deletes or replaces is not in the window's sequence and changes nothing,
  and neither does a second indel anchored on the first's last REF base, whose change lies past a
  target inside the ALT. On HPRC v2.1, the README guide's search at 4 mismatches and 1 DNA and 1 RNA
  bulge, per sample, lists carriers so 220 times (131 samples) at 27 sites (chromosome, start,
  strand), of 40 records at 11 positions whose REF or ALT is 464 bases to 95 kb long
  (chr15:52,876,508 TATGTAT replaced by 2,375 bases, beside 52,876,514 T>TAAAAAAA on the same slot;
  chr6:112,819,048's 95,320 bases replaced by 95,309, beside 112,914,365 CT>C): each haplotype,
  rebuilt from the VCF, holds its row's target at its start, 111 bases to 76 kb from the overlap.
  But a second record that puts bases of its own on the bases the first indel deletes or replaces,
  its ALT holding bases its REF does not share at either end (a complex record such as TCC>G, its
  REF wholly in those bases), adds them inside the first indel's REF, as an insertion there does,
  and takes the haplotype off, whatever its bases (`indel_snp_cis.changes_span`): HPRC v2.1's
  normalised VCFs hold 31 such pairs of records on one phased slot, 249 slots in all (29 pairs, 247
  slots, beside a first record that is a deletion). The slot leaves the deletion's rows so, and the
  deletion, which deletes bases the complex record keeps, takes it off the complex record's rows:
  it is listed nowhere, and the target its haplotype really holds is not reported (§10).
  **Decided for 2.10.1, and this is what the code does** (rule 1 of the three below). Reading
  such a complex record as changing nothing, so that the slot stays on the deletion's rows, was
  confirmed by the PI on 2026-11-20 and **withdrawn on 2026-11-22** when it was measured: against
  HPRC's pre-vcfwave original records over all 249 slots, it lists 4,864 23-mers of which 692 are
  false, in 48 slots of 15 pairs; outside the chr1:977,063 VNTR it is 676 real against 692 false,
  worse than a coin toss. Today's reading lists none of them and no false one. (Those counts read
  "real" as "the 23-mer occurs somewhere in the carrier haplotype's true sequence over the
  window", so in a tandem repeat a wrong reading can still score no false listing: every false
  count is a lower bound and every share of real an upper bound.) The shapes exist only because
  the pangenome graph was decomposed into VCF records -- `vcfwave` cuts each bubble into pieces
  and HPRC's merge joins pieces of different bubbles -- so 25 of the 31 pairs come from HPRC's own
  steps and 6 from our normalisation; not making the collision, by splitting and trimming without
  left-aligning, belongs to the next HPRC rebuild. HGDP + 1000 Genomes holds no such pair, so none
  of its rows can move. The real-data check reads the slot the same way, and a run that departs
  from that reading fails it (§8).
  Another allele at the indel's own position, an indel or a SNP, is an alternative to it (a
  haplotype holding both would be one record), so a slot phased with both is a phasing artefact;
  since 2.10.1 so are an MNV and an indel at one POS, both ways, where the chromosome's MNV file was
  read (rule (c), below). And an unphased carrier of two overlapping records is a
  multi-allelic heterozygote, one allele per haplotype. These stay listed. **Since 2.10.1 one
  pairing at a record's own POS is read otherwise** (rule 3 below): where one of the two records
  keeps no anchor base — a complex record, whose ALT differs from its REF at the first base —
  the two describe the same bases, and the slot is read with the complex record alone. The
  complex record's rows read it without the indel, a displaced copy of it; the indel's rows read
  the complex record, which changes the bases the target covers, and the slot leaves them. Two
  records that both keep an anchor base, and two that both keep none, are read as before;
- a target of the window that holds **no base of the indel** — none the ALT adds or replaces,
  and not the two bases on either side of the deleted ones — lies wholly in a flank and gives
  **no indel row**, with or without a code: its sequence is reference (or SNP) sequence, which
  the reference and SNP searches report at its true coordinate for its true carriers, while
  the indel shifts its coordinate on the window;
- a classic dictionary install (no Tier-1 store, e.g. an index built without `--samplesID`)
  reads the same genotypes from the per-sample SNP dictionary; with `CRISPRME_INDEL_SNP=0`
  at search time every code reads as the reference base, as on a fake-indel genome built
  without the overlay.

**MNVs in the phased store (2.10.1).** An MNV is a record that replaces two or more bases with as
many (AA>GG): REF and ALT of one length above 1, not a symbolic allele
(`build_indel_genotypes._is_mnv`). CRISPRitz cuts a fake-indel window for each MNV, as for an
indel, so MNV targets are found. Up to 2.10.0 nothing a search read said which haplotype holds an
MNV: the phased store kept only the records whose REF and ALT lengths differ, and the indel log
lists an MNV's carriers with no phase. Of the published panels only HPRC has MNVs (v2.1: 702,193
of its 49,547,631 records); HGDP + 1000 Genomes and the mega have none.

Since 2.10.1 each chromosome's store has an MNV file beside its indel file,
`Dictionaries/indel_genotypes_<vcf>/gt_mnv_<chrom>.tsv.gz` (`build_indel_genotypes.store_files`).
It has the indel file's format and the same `.done` marker. It holds one line per MNV ALT of a
record whose FILTER is `PASS` or `.`: `<POS>_<REF>_<ALT>`, then each carrier's genotype, read as
"this ALT or not" (a missing allele is not this ALT, and `/` stays unphased).
`build_indel_genotypes.compile_store` writes both files in one pass over the VCF, each only where it
is missing or not current (`files_to_write`), so a store of 2.10.0 gains its MNV files and keeps its
indel files byte for byte. A VCF with no MNV gets an MNV file of no record: the file says that the
MNVs were stored. On HPRC v2.1 the MNV files hold 699,719 lines (one per MNV with a carrier, as many
as the indel log's MNV lines) and 11,655,450 carrier entries, 19.3 MB gzipped; the indel files
beside them take 604 MB.

Each reader of the store reads the MNV file where it is there: the indel post-analysis
(`build_indel_genotypes.IndelGenotypeReader`, whose `has_mnv` says whether it read one), the
per-sample SNP rows (above) and the carrier gate (§5). An MNV is then one more record of the store,
read by the rule of a second indel (above): a slot's bases are written with every record it holds,
and the slot keeps a row only if the row's target is on those bases.

- **An MNV moves no base.** Its ALT bases stand at the places of the REF bases they replace
  (`indel_snp_cis.local_haplotype`), and it inserts none (`indel_snp_cis.changes_span`). So an MNV
  that changes a base of the target takes the slot off the row, and no repeat puts the target
  back. One outside the target changes nothing. Up to 2.10.0 both helpers read such a record as
  an indel: `local_haplotype` wrote an MNV's bases after the base before it, and `changes_span`
  counted its ALT as inserted bases. With an MNV on a target's first base in a repeat, the reading
  from the first base on then started past the MNV, where it could find the target's bases. On
  HPRC v2.1, 2,071 of the 699,719 MNVs with a carrier (39,819 carrier haplotypes) lie where the 20
  bases past the MNV repeat those from a base inside it: a count of exposure, not of listings. The
  fixes touch only the records whose REF and ALT have one length, which no store of 2.10.0 holds.
- **An MNV row** lists its carriers by their phase. Each slot is resolved with its own SNP alleles
  and second records, as on an indel row. A carrier whose MNV call is unphased stays PUTATIVE (on
  HPRC v2.1 such calls are on chrY alone).
- **An indel row** loses a carrier whose haplotype holding the row's indel also holds an MNV that
  changes the target. The carrier stays listed through its other slot where that slot holds the
  target.
- **A store without its MNV file** (2.10.0's, or that of 2.8.1's HPRC v2.0 archives) is read as
  2.10.0 read it: an MNV row's carriers come from the indel log, phase unknown, and no MNV is read
  on another record's rows. Rule (c) below does not apply there either, so the rows are 2.10.0's.
- **The run says which.** Once for each chromosome that has a store and whose indel log lists an
  MNV, the indel post-analysis writes a NOTE to the run's `log_verbose.txt`: `NOTE [indel-snp]:
  the MNVs of <dataset> on <chrom> were read from the phased indel genotype store's MNV file ...`,
  or, for a store without it, `NOTE [indel-snp]: the phased indel genotype store of <dataset> on
  <chrom> holds no MNV ...`, which says how to add the file: `build-index-only` of 2.10.1 with
  the dataset's VCFs, or, for an index downloaded from Hugging Face,
  `crisprme.py download --what indel-genotypes --dataset <dataset>`. The real-data check reads
  these NOTEs (§8).
- **An MNV file that cannot be read** to its end (corrupt, or cut short) costs the MNVs alone. The
  indel post-analysis, the SNP rows and the carrier gate each read that chromosome as a store
  without its MNV file is read, its indel file as it is, and each writes a NOTE that opens as the
  one above (`... holds no MNV that can be read: its MNV file ... is corrupt or cut short ...`)
  and says how to write the file again. So do a file of 0 bytes (even a file of no MNV is a gzip
  stream) and one whose `.done` marker, as new as the file, counts other records than the file
  holds lines (`build_indel_genotypes.read_mnv_lines`). A corrupt indel file is read as in 2.10.0:
  the chromosome has no store, and the carrier gate stops.
- CRISPRme 2.10.0 opens the indel file by name and reads no MNV file, so it reads the same rows
  from a store of 2.10.1.

**An MNV and another record on one slot.** On HPRC v2.1, 33,739 pairs of an indel and an MNV share
a base of their REFs on one phased slot (245,045 slots); no two MNVs do. In shapes 1 and 2 below the
haplotype has one sequence. In shapes 3 to 6, and in most of 7, it has none: one complex allele that
`vcfwave` split into records that overlap, so any reading is a convention. Each pair has two kinds
of rows, the indel's and the MNV's. A slot leaves a row where the row's target reaches a base that
the other record changes and the row's record does not. The target of an indel row or of an MNV
row takes in its record's whole REF (above). Three rules, set for 2.10.1, read the shapes where the
two records describe the same bases:

- **(a)** An MNV only on bases the row's deletion deletes changes nothing, on the deletion's rows.
  This is the rule for any variant on those bases (above). The slot keeps the row.
- **(b)** A deletion on bases an MNV replaces is read as the deletion's haplotype, on the MNV's
  rows. An MNV window loses no base: its ALT bases are read at their places, so a deletion of one
  of them changes the target. The slot leaves the MNV's rows. Up to 2.10.0 an MNV window counted
  the bases it replaces as lost, so such a deletion changed nothing there.
- **(c)** An MNV and an indel at one POS are two alleles of that position. A slot phased with both
  is a phasing artefact, as for two alleles of one position (above). Each record's rows read the
  slot without the other record. This applies only where the chromosome's MNV file was read.

| Shape on one phased slot (HPRC v2.1) | Pairs | Slots | On the indel's rows | On the MNV's rows |
|---|---|---|---|---|
| 1. An insertion anchored on the MNV's last base | 15,768 | 108,982 | leaves: the MNV changes its anchor base | leaves where the target reaches past the MNV, into the inserted bases |
| 1b. An insertion anchored on another base of the MNV | 2,013 | 2,642 | leaves: the MNV changes its anchor base | leaves: bases added inside the MNV |
| 2. The MNV on the deletion's anchor base only | 9,664 | 57,805 | leaves: the MNV changes its anchor base | leaves where the target reaches the bases deleted past the MNV |
| 3. A deletion over part of the MNV, each changing bases the other keeps | 766 | 3,960 | leaves: the MNV changes bases the deletion keeps | leaves (b) |
| 4. The deletion's deleted bases inside the MNV | 431 | 11,706 | leaves: the MNV changes bases the deletion keeps | leaves (b) |
| 5. The MNV only on bases the deletion deletes (exactly those bases: 317 pairs, 7,740 slots) | 4,258 | 55,075 | stays (a) | leaves (b) |
| 6. The indel and the MNV at one POS (105 insertions, 54 deletions, 4 complex records) | 163 | 1,457 | read without the MNV (c) | read without the indel (c) |
| 7. A complex record and an MNV | 676 | 3,418 | as in the shapes above, by where its bases lie | as in the shapes above |

In shape 7 the complex record is read as the indel it is, by where its bases lie. On the MNV's
rows, a complex record that puts its own ALT bases on bases the MNV replaces changes them (rule
(b): an MNV window loses no base), and the slot leaves. On the complex record's rows, an MNV only
on bases the complex record deletes or replaces changes nothing (rule (a), the rule for any
variant on those bases), and the slot keeps the row. A slot that
leaves a row so holds both records, and a target that needs both is not generated (one record per
fake-indel window, §10): such targets go unreported.

The carrier gate (§5) reads shape 6 by its own convention, kept from 2.10.0, not by rule (c): an
indel or an MNV at the position of a variant the row names is another ALT of that position on the
slot, so the gate does not count that slot as a haplotype holding the row's variants; where only
such slots hold a combination, its state is `phase not known`. The indel post-analysis lists such
a carrier by its phase. The gate changes no row, so only its state can differ there. Away from
that position it reads an SNV and an MNV on one slot by rule 2 below, as the post-analysis does
(`haplotype_prioritizer.breakers_of`, `holds_target`); at the position of a variant the row names
the convention above comes first, and the slot's phase is not known whatever the bases say.

**Three shapes the decomposition leaves, and how 2.10.1 reads them.** Three more pairings put two
records of one slot where no haplotype has them. They are artefacts of turning a pangenome graph
into VCF records, not configurations of a genome: `vcfwave` cuts each bubble of the graph into
pieces, HPRC's merge joins pieces of different bubbles at one POS, and CRISPRme's own preparation
of the panel (`bcftools norm -m -any -f hg38`) left-aligns each indel against hg38 alone, ignoring
the haplotype's other variants, so in a repeat it slides across them (45 of the 50 pairs of rule 3
come from that, moved 1 to 1,013 bp; of rule 1's 31 pairs, 25 come from HPRC's steps and 6 from
ours; rule 2's 28 are all HPRC's). Not making the collision — splitting and trimming without
left-aligning — belongs to the next HPRC rebuild, not to 2.10.1.

Each reading was measured against HPRC's pre-vcfwave original records
(`hprc-v2.1-mc-grch38.raw.vcf.gz`, read with `vcfbub`'s rule), over all 921 slots of the three
shapes, with 16 of the recovered haplotypes confirmed character for character against the
carriers' release-2 assemblies. **In the counts below "real" means the 23-mer occurs somewhere in
the carrier haplotype's true sequence over the window**, so in a tandem repeat a demonstrably
wrong reading can still score no false listing: every false count is a lower bound and every
share of real an upper bound.

- **Rule 1 — a complex record wholly inside the bases a deletion deletes** (31 pairs, 249 slots).
  The slot leaves both records' rows and is listed nowhere, as up to 2.10.0 (above). Reading the
  complex record as changing nothing, so that the slot stays on the deletion's rows, lists 4,864
  23-mers of which 692 are false, in 48 slots of 15 pairs; outside the chr1:977,063 VNTR it is 676
  real against 692 false. Today's reading lists none of them and no false one, at the cost of
  14,737 real 23-mers no row reports.
- **Rule 2 — an SNV and an MNV on one phased slot** (28 pairs, 150 slots). The slot is read base
  by base: the MNV's bases stand where it replaces them, and on a base it keeps — its ALT base is
  the reference base there, or the base lies in the bases REF and ALT share at either end — the
  SNV's base wins. The originals decide 16 of the 20 slots where the two differ on a base the MNV
  keeps, and name the SNV's base in all 16 (chr6 ×14, chr9, chr19; the chr6 and chr19 windows, 257
  and 326 bp, confirmed against the carriers' assemblies). In 21 of the 28 pairs the SNV names the
  base the MNV puts there and the two readings agree. An SNV whose base is neither the MNV's base
  there nor the reference base it keeps is a **true third-base conflict**: one slot of HPRC v2.1
  (chrY:21,604,661 AAC>CAG with 21,604,663 C>T, a sample with one chrY copy, the records'
  `CONFLICT` field naming another sample, the assembly reading `CAGATACACC`, which is neither
  reading), and that slot leaves both records' rows. Read so — the conflict slot listed
  nowhere — the rule lists 12,371 23-mers of which 81 are false; reading each record without
  the other, as 2.10.0 reads them (an MNV being in no store it reads), lists 20,677 with 5,106
  false. (The measurement's own base-by-base column reads that one slot as the SNV alone and so
  counts 12,396 with 106 false: its 25 listings there are every one false, and the slot's 4 real
  23-mers go unreported under either reading.)
- **Rule 3 — an indel at the POS of a complex record**, one of the two keeping no anchor base (50
  pairs, 522 slots: 35 insertions, 15 deletions). The slot is read with the complex record alone
  (above). That is 84.8 % real (98.0 % for the insertions) and catches 90.4 % of the real targets;
  reading each record without the other, which METHODS gave up to 2.10.1, is 48.5 % real with
  12,009 false 23-mers, and the indel alone is 23.4 % real. 79 % of the false listings this
  reading leaves come from one locus, chr1:108,452,980, where no reading of our records is right.
  Up to 2.10.1 the deletions were already read so — their deleted bases lie inside those the
  complex record replaces, so the deletion changed nothing on its rows — and it is the 35
  insertion pairs that move: their slots left both rows.

Where a reading takes a slot off a row, that row's target goes unreported unless another row still
holds the slot — one record per fake-indel window (§10). Rule 1's slots and rule 2's one conflict
slot are listed nowhere, so no row is left to hold them; a slot of rule 3 leaves the indel's rows
only and stays on the complex record's, which is what the 90.4 % of the real targets above counts.

What 2.10.1 changes in HPRC's rows (the listings of §10, the MNV rows' carriers, each shape's
slots) was measured by the release's gates, on HPRC's two genome-wide searches: the real-data
check counts 0 `limit-indel-row-mnv` after on both runs, against 1,163 before in the per-sample
run and 558 in the population-level one, and 0 `limit-snp-row-mnv` against 3,334 in the
per-sample run — the check does not apply that class to a population-level run, whose SNP rows
are a worst-case union — and 0 of the two gating classes that replace them, on both runs.
HGDP + 1000 Genomes and the mega hold no MNV, and no store of theirs holds a record whose REF
and ALT have one length, so their rows do not change; the gates measured that too, over
seventeen searches whose every table came back with the md5 it had without the MNV work.

The co-occurrence companion `indel_snp_cooc.tsv` lists the SNP alts the indel
post-analysis's rows **require** — the guide's own base at a spacer column, or a base that
creates the PAM where the reference does not — with those rows' carriers (a line counts them
all and lists the first 50 by name): CONFIRMED when every carrier was resolved exactly,
PUTATIVE otherwise. It is written before the merge picks each cluster's alignments, one line
per engine alignment, required SNP set and phase (an alignment that needs no SNP writes no
line), so a line can name an alignment the merge did not keep: a population-level run,
which writes no alternative alignments, can have lines with no row in its tables. The
resolution does not depend on the analysis mode (§5).
A target with no code (every target of a classic, non-overlaid
fake-indel genome) that holds the indel needs no resolution: its sequence is the one the
engine found. An indel row's carriers belong to its sequence and its alignment: two alignments
of one site can name the same variants with different carriers (an RNA-bulge alignment does not
reach the base a SNP sits on, so it lists that SNP's carriers under the indel alone; and a
PUTATIVE carrier can have different bases on two alignments of one target string, the guide's
base where one pairs the position with a guide base and the CFD's choice, or the reference base
in a search that scores no CFD, where the other leaves it as a DNA bulge), and the merge of a
cluster's rows, which otherwise keeps one row per position and variant list, keeps one per
carrier set there, so that no carrier is added to a sequence it does not have, nor to an
alignment it was not resolved on (the merge keys an indel row by its aligned spacer as well as
by its target, since 2.10.0: up to 2.8.1 the alignments of one target string were one entry
whatever their carriers, and in the SNP+indel oracle's site U the unphased S19 was listed with
the reference base on the alignment where its alleles give the guide's base); of the alignments
with one carrier set it keeps the best by the order that picks each block's representative (the
score first in the CFD and CRISPR-Bulge blocks, then `--sorting-criteria`). Carrier sets are
compared whole, so that every block keeps one row count whatever its order. So an alignment
whose carriers are all listed on a better alignment of the same target and variants still keeps
an entry when the better one also lists a PUTATIVE carrier resolved to another base on the
weaker one: with a SNP whose base the weaker alignment leaves as a DNA bulge, an unphased
carrier takes the guide's base on the better alignment and the CFD's choice on the weaker, so
only the carriers homozygous for the SNP, or phased with it in cis, are listed on the weaker
one with the SNP. That entry is an extra alternative alignment, its carriers and score right;
none occurs in the chr22 searches checked on HGDP + 1000 Genomes, HPRC and an unphased copy of
HPRC. An MNV row is merged as an indel row is.

An indel row is placed as the reference and SNP rows of the same alignment are: it starts at
its target's first aligned base, the leftmost on either strand, carried from the window to
the chromosome, and its REF alignment holds the reference bases the target covers from
there, in the target's orientation and gapped as the target (an RNA bulge is a gap, so the
REF covers one base fewer per RNA bulge). Up to 2.8.0 an indel row with only RNA bulges
started one base per bulge early on the + strand (on the - strand with a 5' PAM), and the
REF alignment of an indel row with both bulge types had no gap and one base too many.

**A row that starts inside an insertion.** A first base that an insertion adds has no reference
coordinate: such a row starts at the reference base the inserted bases follow, the insertion's
anchor (its VCF POS, 1-based; POS − 1 in the 0-based `Start_coordinate`), as the VCF writes the
insertion and as the target's reference span already counts it. Up to 2.8.1 it started at that
base's place on the haplotype, 1 to len(ALT) − len(REF) bases past the anchor, where its REF
alignment was read, from reference bases the target does not hold. Alignments that start on bases of
one insertion therefore share the anchor. The merge takes a guide's rows on one chromosome for one
site while the cluster position of each (its start, less its RNA bulges and plus its DNA bulges on
the + strand with a 3′ PAM and on the − strand with a 5′ one) is within `--merge` bases (3 by
default) of the one before, on either strand and whatever their bases, and keeps one row to
represent the site, the others being its alternative alignments: alignments that start on bases of
one insertion are now one site, and such a row can join the site of a reference or SNP row that
starts near the anchor (on the HGDP + 1000 Genomes index, the README guide's chr22:21052642 (−) of
2.8.1, 4 bases from the reference row at 21052638 (−), is now 21052639, one of that row's
alternative alignments). The rows that start inside an insertion at one anchor are placed together,
as one unit (but for those of a target that has an alignment starting on a reference base, below),
and the unit joins one site and chains none (2.10.0): the chain is made of the other rows, and the
unit joins the site whose rows lie within `--merge` bases of its rows' cluster positions (the
smallest of them to a site before it, the largest to a site after it; of two such sites, the one
nearer its place on the haplotype, the first base where one of its rows starts, the next on a tie,
where 2.8.1 had it), or, with none, a site with the other such units within `--merge` bases. Chained
like any other row, such a row stands up to the insertion's length before its place on the
haplotype, and can stand between two sites 2.8.1 kept apart and join them: on `hg38_mega` chr22,
population-level (five guides, NRG, 4 mismatches, 1 DNA and 1 RNA bulge), chr22:36,838,374 (+) of
VEGFA site 3 and chr22:47,379,217 (+) of EMX1, rows of 2.8.1, would leave the results for the next
cluster's alternative alignments through the insertion rows chr22_36838378_A_ATGTG... and
chr22_47379212_A_AGGAGG... at their anchors. Placed one by one, each by its own cluster position,
the rows would split one target: its alignments before one PAM with different bulges have different
cluster positions (a DNA bulge adds one, an RNA bulge takes one off), so with a site on either side
the plain alignment would join one and its bulged alignment the other, two rows of one off-target
(chr22:45,890,432 (+) of VEGFA site 3 on HGDP + 1000 Genomes, CFD 0.179 and 0.172, one insertion and
one carrier). A unit is made of whole targets: a target whose alignments start partly inside the
insertion and partly on a reference base before it (the anchor base itself, or one before it, with
DNA bulges) is placed by its alignment on a reference base, a row of the chain at the target's place
on the haplotype, and its alignments inside the insertion go with it (one strand, place on the
haplotype and insertion), where 2.8.1 placed them all; the unit holds the targets that lie wholly
inside the insertion. Held in the unit, those alignments could go to the site before it while the
alignment on a reference base opened the site after it, and the target would be written twice: with
2 DNA and 2 RNA bulges, another target's 2-RNA-bulge alignment from the insertion's first base, one
base after a site, would take the unit there, and the target's 2-DNA-bulge alignment from the anchor
base would be a site of its own (the chain of every row, and 2.8.1, write it once). The merge reads
the rows in the order of their place in the chain (a unit's at its anchor; a target's alignments
inside the insertion reach the merge before its alignment on a reference base, and go with it)
through a window as wide as the largest bulge shift of the input, so every row of a unit is in when
it is placed, every alignment of a target whose bases fix its place on the haplotype is in one
cluster whatever its bulges and `--merge` (in a tandem repeat, below), and the clusters do not
depend on the order of the rows of one cluster position, which the three merges sort differently.
The case is rare: a search of seven guides at 4 mismatches and 2 + 2 bulges (1000 Genomes chr22,
NGG, population-level) writes the same 54,430 rows either way, no target twice, one row (an
insertion's) more than the chain of every row. A known limit remains in tandem repeats: the merge
reads each row's place from its own bases, the first place on the haplotype they fit
(`indel_snp_cis.row_first_base`), and in a repeat that a target lies wholly in, the target's
alignments, each with its own bases, can fit different earlier places, one even the anchor base (a
row of the chain); they are then not taken for one target, can go to two clusters, and the target
can be written twice (§10; a model of microsatellites around the anchors, at 1 DNA and 1 RNA bulge
and `--merge` 3, split 134 targets and wrote 15 twice in 10,000 trials, where the chain of every row
split none). No search of real data checked has such a target, each row's target placed by its PAM
on the haplotype of its variants: the merge inputs of the `hg38_mega` searches of chr22 (shipped and
rebuilt, guarded and not) and chr14 (§5), of the 2 + 2 search in both modes, and of the gate's
README population-level and repeat-rich runs (§8) split none. In the `hg38_mega` search above (the
sites-only density guard of §5 off, as the chain of every row had none) the merge writes 89 rows
more than the chain of every row did, and none fewer: 88 at starts where that chain wrote none -- 30
sites CRISPRme 2.8.1 wrote at the same place (the two above among them), 34 sites of 2.8.1 that
start inside an insertion, now at its anchor, and 24 sites that rows inside an insertion joined to a
neighbour with 2.8.1's merge too (as chr22:22,585,904 (−) of EMX1, CFD 0.317, eight bases from the
chr22:22,585,896 site of the same CFD) -- and an insertion's row at chr22:24,800,533 (+) of VEGFA
site 3 that joins the site after it, no farther from its targets' place on the haplotype than the
site before it, whose reference row starts at that same base: two rows with one start, each another
target. No two written rows are alignments of one target (each row's PAM placed on the haplotype of
its variants, in each of the three views), and 22 lie within `--merge` bases of a neighbour's (by
cluster position), each an insertion's row at its anchor beside a site it does not chain (none with
the chain of every row). Placing a target by its alignment on a reference base changes none of this
search's rows, nor those of the searches of the rebuilt mega of §5 (chr22 and chr14) or of the
real-data check's gate runs of §8: with 1 DNA and 1 RNA bulge, units that hold those alignments too
split no target there. On the HGDP + 1000 Genomes index (chr22, the three repeat-rich guides of §8,
NRG, 4 mismatches, 1 DNA and 1 RNA bulge) it writes 11 rows more than the chain of every row
population-level and 12 per sample, and none fewer, each target once (chr22:45,890,432 (+) of VEGFA
site 3 one row, as with the chain of every row; chr22:38,937,540 (+), a SNP row of CFD 0.134 an
insertion's rows had joined to a deletion row's site six bases before, now leads a site of its own),
and 5 and 6 pairs of its rows lie within `--merge` bases of each other (by cluster position), each
an insertion's row at its anchor beside a site it does not chain. Within a site, the alignments that
name the same variants with the same carriers are one entry, the best, as on every row: they are one
target's alignments with different bulges. The merge compares indel rows there at their cluster
position on the haplotype carrying the indel, which on a row that starts inside an insertion is past
the anchor by the rank of its first base among the inserted ones, read from the row's bases
(`indel_snp_cis.row_first_base`): the first place on the haplotype with the row's variants where
they are the target's and that holds every SNP alt the row names, else the first place they fit (in
a repeat the same bases can also read from an earlier added base without a SNP the row names, past
that reading's end, which is another row's target: read there, a row of a synthetic GGT repeat
through the real CLI, at 4 mismatches and 1 DNA and 1 RNA bulge and at 2 and 2, is placed 3 bases
short, its SNP numbered 25 in `Variant_info_spacer+PAM`, in a target of 23 bases; no row of the 17
chr22 gate runs of this release is placed otherwise by the two readings: 0 of their 108,505 indel
row blocks naming an insertion and SNPs). Two alignments whose cluster positions on that haplotype
differ are two targets of it, as many bases apart as 2.8.1 placed them, and both are listed, as the
site's row or one of its alternative alignments (a population-level run lists only each site's row);
one target's alignments with different bulges before one PAM fold into the best, as up to 2.8.1,
also when they start on different bases an insertion adds. Two copies of one target inside an
insertion (a repeat it holds) make the same row at the anchor, its bases, REF alignment and variants
the same, and that row is listed once, with the carriers of both, where 2.8.1 listed each copy at
its own start; its `PAM_creation` is created when either copy's PAM is (below). A bulged alignment
of the second copy, which 2.8.1 folded into that copy's row, then has no row of its own copy to fold
into and is listed as one of the site's alternative alignments (the SNP+indel oracle's X2). With the
TRAC guide (CTCTCAGCTGGTACACGGCA) on that index, two alleles of chr22:50193929 that insert 96 bases,
a 48-base unit twice, with one carrier each, hold the CFD-0 alignment CTACTCAGgaGGgACA-GGCtGAG (−)
in both copies, which 2.8.1 listed at 50193950 and 50193998 and 2.10.0 lists once per allele,
at 50193928. Such a row's ALT alignment begins mid-insertion: on the + strand its first bases are
the last bases the insertion adds that the target holds (TTAT, the 7th to 10th of G>GCAATCATTAT, in
a 2.8.0 alternative alignment at chr22:22322768). Its REF alignment holds the reference bases from
the anchor on, as many as the target holds, so it begins with the anchor base, which the target does
not hold, and past the insertion it is out of register with the ALT by the number of inserted bases
the target holds, less one. On the − strand both are shown reverse-complemented, in the target's
orientation: the ALT ends mid-insertion (with a 3′ PAM, its PAM holds those inserted bases) and the
REF ends with the anchor's complement. `CFD_score_REF` and the REF seed and non-seed counts are read
from that REF alignment.

**`Variant_info_spacer+PAM`.** Each variant is numbered as on a SNP row, by its distance from
the target's first aligned base to the variant's POS base, the first base being 1: on
the + strand counted from the left, POS − start; on the − strand from the right,
len(`Aligned_spacer+PAM`) + 1 − (POS − start), less the deleted bases for a deletion, its REF
and ALT reverse-complemented. The number shown is its absolute value: a deletion that
reaches past the target's far end makes it negative (TRAC guide, chr22:48378297 (−), 21
bases deleted at 48378315: 24 + 1 − 18 − 21 = −14, shown 14, as in 2.8.1). A variant
before the target's first base is 1 on the + strand and
the last on the − strand. On an indel row the distance is counted along the haplotype carrying
the indel, the target's own bases: the bases an insertion adds count, those a deletion removes
do not. So a SNP past an indel is len(ALT) − len(REF) bases further along the target than along
the reference, and a row that starts inside an insertion is counted from its first base, the
inserted one, not from its start: in the SNP+indel oracle's site Z3 the SNP is the target's
13th base. The indel itself is numbered at its POS base, the anchor, which comes before the
bases it changes: on a row that starts inside an insertion it is 1 on the + strand and the last
on the − strand. Up to 2.8.1 the distance was counted along the reference: a SNP past an
insertion was len(ALT) − len(REF) bases short of its place on the + strand (long on the −
strand), one past a deletion as many long (short). So was a SNP on a row starting inside an
insertion, which 2.8.1 placed at its first base's place on the haplotype (Z3: 4 for 13), and
one whose POS was before that place was taken for a variant before the target's first base, 1
on the + strand and the last on the − strand (chr22:21052639 (−) above: its SNP, numbered 22,
was numbered 24). On the − strand each RNA bulge adds one to the numbers, on SNP rows as well:
chr22:21052639 has one, and its SNP is the target's 21st base.

**`PAM_creation`.** It holds the ALT's PAM when the variants created it and NA when the
reference holds a PAM there. On a SNP row the PAM sits on reference bases, and the predicate
reads the reference bases under it. On an indel row the PAM's place on the reference depends
on which of the target's bases are the indel's, and in a repeat that is not fixed: the VCF
writes an insertion or a deletion at the left end of its repeat (bcftools norm left-aligns it),
and the same haplotype holds the same bases with the inserted sequence rotated through the
repeat and written further right, or with the deletion's junction moved through it. Since
2.10.0 the PAM is judged on every placement of the indel that keeps the row's haplotype, the
reference with the row's own variants (its indel and the SNP alts it names), so the answer
does not depend on where in its repeat the VCF writes the indel:

1. a placement that leaves the whole PAM on reference bases (no inserted base, no deletion's
   junction inside it): the reference bases it sits on there. Without a SNP alt of the row in
   the PAM they are the PAM's own bases: NA. A SNP alt is read as the reference base it
   replaces, as on a SNP row; a PAM that two placements put on the reference (before the
   indel and past it, when the repeat spans it) is not created if either reading holds the
   motif. A tandem duplication of the PAM's bases is this case: the "inserted" PAM is the
   reference's own, shifted, and it stays NA;
2. else, a PAM that every placement makes wholly of the bases the insertion adds: an
   additional PAM, which the reference does not have there: created, even where the reference
   holds a valid PAM beside the protospacer (2.10.0: a new PAM within the search's mismatches
   and bulges is reported as one; judged by step 3, a valid reference PAM beside the
   protospacer would read NA, since the site existed before the insertion);
3. else a placement that leaves the protospacer's base that touches the PAM on a reference
   base: the reference PAM beside that base, on the PAM's side, the PAM's place beside that
   protospacer. A deletion's PAM always has one, its bases all being reference bases; an
   insertion's has one when some placement puts the inserted bases at or past the PAM's
   first base (the PAM at the target's right end, forward: the + strand with a 3′ PAM, the −
   strand with a 5′ one) or ending at or before the PAM's last (the PAM at its left end).
   Such a PAM holds inserted bases, and reference bases too in some placement, though maybe
   not in the VCF's: an insertion that is the whole PAM where the VCF writes it, and that a
   placement one base or more along puts partly on a reference base, is judged here, not by
   step 2 (TRAC guide, an alternative alignment at chr21:46302051 (+), CFD 0.019 in 2.8.1's
   genome-wide table: TAG inserted after the protospacer's last base, before the reference's
   TGG, whose T repeats the insertion's first base, so that one base right the PAM is that T
   and two inserted bases; the reference's TGG beside the protospacer reads NA);
4. else, an insertion that holds that base, with the protospacer's end and the PAM's start,
   wherever it is placed: no place on the reference, created.

A complex record replaces REF bases and adds bases or loses some (A>T and inserted bases after it:
HPRC writes many insertions so). Its first min(len(REF), len(ALT)) changed bases stand in the places
of the REF bases they replace, as an MNV's, and are read as those REF bases, as a SNP alt of the row
is; its other ALT bases are added after them, or its other REF bases deleted, and are placed as an
insertion's or a deletion's are. So a PAM made of a complex record's added bases is judged as one
made of an insertion's: a target wholly inside them, its PAM and the protospacer's end added bases,
is created unless a placement of those bases through their repeat puts its PAM on the reference (up
to 2.8.1 such a PAM was read on the REF alignment's window, reference bases the target does not
hold, NA where they happen to hold a valid PAM). On HPRC's chr22 (8,022 complex records with a net
insertion, 1,055 with a net deletion), with the TRAC guide, three CFD-0 alignments wholly inside the
added bases of three complex records whose added bases repeat the reference after them are not
created (chr22:37509610 (−), 42134819 (−) and 42135364 (−): placed further right, their PAM is the
reference's own GGG).

A row whose REF alignment is its ALT has its target, PAM included, on the reference at its
start: NA (since 2.10.0). A PAM with a bulge in it keeps the REF alignment's bases, and so does
a PAM holding an MNV's ALT bases, as up to 2.8.1 (an MNV moves no base: those are the reference
bases under the PAM). The rule reads the row's haplotype: a carrier's other indels are not part
of it (a carrier whose second indel changes the target's bases is not listed on the row,
above), and a repeat that runs past the target is read on the reference. A row that stands for
two copies of one target inside one insertion (above) is created when either copy's PAM is:
each copy is judged on its own, and a placement of the insertion can put one copy's PAM on the
reference's own (not created) while the copy the insertion adds has none (TRAC guide,
chr22:50193928 (−): a 96-base allele holds the CFD-0 alignment CTACTCAGgaGGgACA-GGCtGAG twice,
at 50193950 and 50193998 on its haplotype, where 2.8.1 listed each; placed further right, the
insertion leaves the left copy's PAM on the reference's own CTC, GAG on −, and no placement
takes the right copy's off it: the row reads GAG). The merge keeps that value whichever copy it
meets first.

Examples, SNP+indel oracle (`test/indel_snp_oracle`): a tandem duplication of a 27-base unit
holding a whole target, the copy written left of the reference's (PR, PM): the copy's target
starts inside the insertion, its PAM wholly inserted bases, and placed one unit right the
insertion leaves that PAM on the reference's own: NA. Where an insertion after the protospacer
copies the reference's own PAM (T, C6), NA likewise. C>CCAG after its anchor on the − strand
(QC), whose first base the reference repeats there, holds the protospacer's first forward base
in both its places: created. Not a repeat, C>CCA after an anchor C that starts a − strand row
(QN): the PAM is the anchor and two added bases, the protospacer's touching base a reference
base, and the reference holds CTC beside it (GAG on −): NA. An inserted TGG before the
reference's AGG on the + strand (T2), or TTCCA inserted between the reference's CCG and its
protospacer on the − strand (QW): the PAM is inserted bases wherever the insertion sits, an
additional PAM, created (TGG), though the reference holds a valid PAM beside the very
protospacer (step 2; NA without it). CA>C inside the
PAM CCG on the − strand (QD) leaves the reference's CAG (CTG on −) beside the protospacer:
created. Inserted bases holding the protospacer's last four bases and the PAM on the + strand
(QA): created. Complex records: A>T on the + strand and C>T on the − strand, each with 33
bases added after it that hold a whole target (QX, QY): created, though the REF alignment,
read from the replaced base where such a row starts, holds AGG (+) and CCG (CGG on −) in the
PAM's columns; G>CCA on the − strand, the row starting on the replaced base, its PAM CCA (TGG
on −) that base and the two added ones, beside a reference CTG (CAG on −) (QZ): NA; TG>C on
the − strand, the T replaced and the G lost, the junction inside the PAM CCA (QV): the
reference holds TGA (TCA on −) beside the protospacer, created.

In 2.8.1 a PAM on reference bases was read on them, through the indel, and any other on the REF
alignment's bases, read from the row's start. That answered the question only where the protospacer
runs from the row's start to the PAM: on the + strand with a 3′ PAM (the − strand with a 5′ one),
and on a row that starts on a reference base. On the − strand with a 3′ PAM (the + strand with a 5′
one) the start is the PAM's far end, and the bases read were len(ALT) − len(REF) bases from the
reference PAM beside the protospacer: across a deletion's junction they included the deleted bases,
the PAM of another protospacer one base on or more (README guide, HGDP + 1000 Genomes:
chr22:21056178 (−), CT>C at 21056179, read CTC, GAG on −, where the reference holds TCT, AGA on −,
beside its protospacer: now AGG); on a row starting on the anchor of an insertion inside the PAM,
the anchor and the bases after it (chr3:154367344 (−), C>CCT, read AGG as created where the
reference holds GGG beside the protospacer: now NA). A row that starts inside an insertion started
at its first base's place on the haplotype, past the anchor, and the bases read were reference bases
the target does not hold (chr22:21052639 (−): TGG, where the reference has CAG beside its
protospacer: now NA; with NRR, chr22:44115947 (+), wholly inside a 37- or a 33-base insertion: now
TAA, at 44115944 and 44115946). With such rows at the anchor, reading the PAM where the VCF writes
the insertion would not do either: a repeat unit inserted next to a reference PAM would read as
created, where a placement further right puts that PAM on the reference's own bases (with NRR,
chr22:25415044 (−), the same alignment as its site's reference row; TRAC guide, chr22:49196564 (−)
and the row of 50193928 (−): NA, as 2.8.1 read them). Genome-wide, 2.8.1's tables (2.8.1's code
gives back every value in them) with each row's PAM_creation computed by 2.10.0's code, highest-CFD
alignments: README guide, per-sample, 99 go NA → created (70 rows and 29 alternative alignments: a
PAM across a deletion's junction on the − strand 56, CFD at most 0.083; a PAM holding inserted bases
on a row that starts inside the insertion 27, on a row that starts on a reference base 16) and 4
created → NA (3 rows and 1 alternative alignment); population-level 70 and 3 rows; TRAC guide
(CTCTCAGCTGGTACACGGCA), per-sample, 113 (67 and 46: deletions 29, CFD at most 0.039; rows inside an
insertion 58; on a reference base 26) and none created → NA. Of these, step 2 accounts for 11
highest-CFD blocks, every one a PAM wholly inserted beside a reference protospacer that held a valid
PAM, at CFD at most 0.008: 2 README alternative alignments (chr11:35248792 (+), CFD 0), none
population-level, and on TRAC 2 rows (chr17:77419671 (−), 0.008; chr2:159346 (−), 0.003) and 7
alternative alignments (chr1:246083493 (+), chr20:63226848 (+), chr4:183404212 (−) three,
chr5:157864188 (+) two), 5 of which 2.8.1 also read created; in these tables step 2 changes nothing
else. Its reach depends on the guide and the panel, and it is largest beside hg38_mega, a sites-only
panel whose five sources hold many insertions in short tandem repeats. Of every indel block of a run
judged without step 2 and with it (the code of each run of 2.10.0 gives back every value of its
tables), step 2 turns NA to created, and changes nothing else: on chr22, the README guide with NRR
at 4 mismatches + 1 DNA + 1 RNA bulge, per-sample on HGDP + 1000 Genomes beside hg38_mega, 260
blocks of each kind in 646 alternative alignments, the highest-CFD ones at CFD at most 0.057 (19
above 0.008), from 12 insertions, 234 of those 260 at three in (TA)n repeats (chr22:18201792
T>TATATCA, 18201794 A>ATATATTG, 24238776 T>TAAGATAG; chr22:18201791 (−), its PAM TGA wholly inserted
beside the reference's AAA, CFD 0.057); the checker's three repeat-rich guides with NRG, per-sample
on HGDP + 1000 Genomes, 4 alternative alignments (chr22:45890423 (+), its PAM CGG wholly inserted
beside the reference's AGG, CFD 0.115; 45890407 (+), 0.040; two at CFD 0); genome-wide, hg38_mega
alone, five guides (README, `ACTGAAATCTGTAAGCAGGC`, TRAC, EMX1, VEGFA site
3) with NRG at 4 mismatches and no bulge, population-level, one block in each of 8 rows (the one
highest-CFD block chr14:91881120 (−), VEGFA site 3, its PAM GGG wholly inserted beside the
reference's TAG, CFD 0.113); and genome-wide on HPRC, the rows of the one genome-wide HPRC table
there is (CRISPRme 2.5.4, per-sample, `TGCTTGGTCGGCACTGATAG` with NRG at 4 + 1 + 1, placed as
2.10.0 places them; its own rule is not one this can check), 17 highest-CFD blocks, CFD at most
0.011. It changes nothing in the same chr22 runs population-level, in HPRC's and its unphased
copy's (both modes), or in the README guide's (NRG, NRR), TRAC's and SaCas9's on HGDP + 1000
Genomes. These go well beyond the 11 rows at CFD at most 0.008 of 2.8.1's tables above.

From 2.5.0 to 2.8.0 each code was instead read **column by column without genotypes** —
the guide's base when it was an allele, else the code's first allele. That reported one
individual's indel together with SNP alleles that only other individuals carry, scored as
if real (on the default HGDP + 1000 Genomes index, a guide's report listed at its fifth
highest CFD, 0.708, a site whose only listed carrier is homozygous reference at the SNP the
displayed sequence uses), understated mismatch counts, and read an R at NRG's last PAM base
as A (a PAM the search never matched; CFD ≈ 0). 2.8.1 fixes this; results of earlier
releases are corrected only by running the search again.

### Locus completeness
For every candidate window, CRISPRme+ additionally emits the **reference**
off-target (the site as it appears in the reference genome, independent of any
variant), so that a locus is never dropped merely because it lacks a productive
variant haplotype. Variant off-targets are reported alongside the reference
off-target rather than replacing it.

### Relationship to the original method
The original CRISPRme performs the multi-variant combination step with a greedy
cap and, on the dictionary-less path, could additionally mis-select the phased
vs. unphased branch. CRISPRme+ replaces the greedy union with per-individual
observed-haplotype enumeration driven directly by the genotype tier, which
removes the phantom off-targets, restores dropped real haplotypes, and yields
exact carriers (hence exact frequencies) for every reported combination.

---

## 5. Search-space control for high-variant-density regions

Variant-aware search can explode combinatorially where an IUPAC-dense,
low-complexity region coincides with a permissive search (many mismatches/bulges,
minimal PAM constraint, unphased genotypes). CRISPRme+ bounds this with three
complementary controls:

- **`--max-total-edits` (default 6).** An independent cap on the combined number of edits
  (mismatches + DNA/RNA bulges) per alignment, pruned inside the TST search. It defaults to **6** —
  matching the default search depth of **4 mismatches + 1 DNA bulge + 1 RNA bulge** — regardless of
  the requested `--mm`/`--bDNA`/`--bRNA`, so a permissive request (e.g. `--mm 6 --bDNA 2 --bRNA 2`,
  budget 10) still drops any alignment needing more than 6 combined edits unless raised.
  `complete-search` prints a WARNING when the cap is below the requested budget; set
  `--max-total-edits` to `mm+bDNA+bRNA` (the sum of the requested per-type caps) to keep all
  requested-depth off-targets. At the default budget it bounds the variant-density combinatorial
  explosion; above 1 DNA + 1 RNA bulge on an index that codes every allele (CRISPRitz 2.10.0) it
  does so only when it is low. On the IGL locus alone (chr22, HGDP + 1000 Genomes, the README guide,
  NRG; the variant search alone, 16 threads) the variant search writes 755,963 SNP raw targets at
  the default 4 + 1 + 1 (0.7 GB of memory), 5,097,095 at 4 + 2 + 1 and 33,657,519 at 4 + 2 + 2 (27.9
  GB) at the cap of 6, and 93,753,487 at 4 + 2 + 2 under a cap of 8 (75 GB); the indel search writes
  204,453,499 raw targets at 4 + 2 + 2 (157 GB), and IGH (chr14) needed 225 GB at 4 + 2 + 1
  (measured during development, the indel search on fake-indel windows of 25/27). A cap of 3 brings
  a wider budget back to the default's cost: there 6 + 2 + 2 writes 618,209 SNP raw targets at a cap
  of 3, 4.5 million at 4, 14.7 million at 5 and 33.7 million at 6 (4 + 2 + 1: 1.2 million at 4, 2.7
  million at 5, 7.9 million at 7). More mismatches cost far less than more bulges: 6 + 1 + 1 under a
  cap of 8 writes 1,639,081 SNP and 8,497,278 indel raw targets there (5 + 1 + 1 under 7: 1,156,089
  SNP), against 755,963 and 4,485,088 at the default, so a wider search raises `--mm` first.
  `complete-search` warns on stdout when a variant search on such an index (or on none yet, where
  the installed CRISPRitz builds one) allows more than 1 DNA + 1 RNA bulge in alignments of more
  than 3 edits (the smaller of the cap and mm + bDNA + bRNA), and keeps the warning in the run's
  `.Params.txt` (`Bulge_budget_note`, which the report's bundle holds); the search script says it
  again in `log_verbose.txt`, as it does for a web search. (`assembly-search` instead defaults it to
  the full `mm+bDNA+bRNA` budget — a resolved diploid genome has no IUPAC-variant lattice, so it
  needs no variant-density cap.) The default bulge budget is **1 DNA + 1 RNA bulge**: a search given
  neither `--bDNA` nor `--bRNA` takes it (complete-search, up to the bulges an index it can use or
  build holds; assembly-search, since 2.10.0; the web form's simple and Advanced modes, whose
  Advanced panel offers up to 2 of each).
- **High-variant-density cap.** Dense windows, those spelling more sequences than a
  configurable budget, 2 to the power `CRISPRME_IUPAC_CAP` (default 2¹⁰), fall back to a
  bounded procedure instead of full enumeration, so a single pathological window cannot
  dominate runtime or memory. The number of sequences a window spells is the product, over
  its columns, of the bases each letter of the variant genome stands for: 2 for a
  two-allele column (R, Y, S, W, K, M), 3 for a three-allele one (B, D, H, V), 4 for a
  four-allele one (`Q`), and 1 for a base or an `N` (an assembly gap, which matches
  nothing). Its log₂ is the window's bits, F. Up to 2.8.1 the cap counted a window's
  ambiguous columns: the same number for a window of two-allele columns, but blind to the
  1.58 bits of a three-allele column and the 2 of a four-allele one, which coding every
  allele of a split multi-allelic site makes common, above all in the immunoglobulin loci
  (on chr22 of HGDP + 1000 Genomes, the variant search of five guides, NRG, 4 mismatches +
  1 DNA + 1 RNA bulge, returns 4,372,248 raw targets with CRISPRitz 2.10.0, 96.6% of them
  from the IGL locus, chr22:22.00-22.95 Mb, where 2.9.1 returned 206,883). Crucially, the
  bounded procedure still emits a **greedy minimum-mismatch representative** for the
  window — at each variant column it takes the allele that most lowers the mismatch count,
  which (mismatches being additive per column) is the exact argmin over all 2ᵏ
  combinations, i.e. the window's worst-case off-target. So a capped window **surfaces at
  least one off-target row**, unless `--max-degeneracy` (below) cuts that representative
  back past the search's limits; the cap trades exhaustive per-haplotype enumeration for a
  single conservative representative, never the whole region.
- **Hyperdense windows, flagged whatever the cap.** A window spelling 2²⁰ sequences or more is
  hyperdense: it matches nearly any guide somewhere, as uninformative as a gap, yet the engine
  reports it, as it does any window it aligns to the guide within the search's mismatches and bulges
  (each of the 381 hyperdense windows the README guide's search of chr22 lists on the published
  index is aligned with 2 to 4 columns that do not admit the guide's base). Such a window is listed
  in the BED below whatever `CRISPRME_IUPAC_CAP` is, read from its own letters (so a window whose
  only variant letters are four-allele positions is listed too), and the report's
  `High_complexity_region` column gives its count (`24 in window (2^24.0 sequences)`). Among the
  indexable NRG windows of chr22 (holding no `N`, their letters able to spell NRG on either strand)
  the reference genome has none, the variant genome of HGDP + 1000 Genomes published with CRISPRitz
  2.9.1 has 1,763 (the worst 2^23.00), and the one CRISPRitz 2.10.0 writes from the same VCF, every
  allele coded (`Q` at its 2,448 four-allele positions), 5,103 (2,266 of them at 2³⁰ or more; the
  worst 2^44.75, at chr22:22,881,189 in IGL). The threshold, 2²⁰, is a judgment call
  (`window_density.HYPERDENSE_BITS`, the one constant to tune). At the default cap every hyperdense
  window is dense as well. Within a cap raised to its bits, or with `CRISPRME_IUPAC_CAP=-1`, a
  `--per-sample` search enumerates its combinations as any other window's, so its rows are its
  carriers' own haplotypes: its BED line says no greedy worst case stands for it, and its rows are
  not noted as one.
- **Four-allele positions.** Where the reference base and three ALTs cover A, C, G and T,
  the variant genome writes `Q` (CRISPRitz 2.10.0), which matches any base; `N` stays an
  assembly gap. The post-analysis lists the four-allele positions of the windows the
  search reported in `<out>.four_allele_positions.bed`, and `High_variant_density_region`
  names them on the row whose window holds one (`four_allele_positions=chr:pos`, 1-based;
  the report: `1 four-allele position`).
- **Density reporting + transparency.** Every dense window, and every hyperdense one, is
  written to a `high_variant_density_regions.bed` sidecar (region span; variant count,
  every variant column of the window, a four-allele one too; carriers; the full IUPAC
  protospacer; and, since 2.10.0, its bits, its number of four-allele positions, and
  whether a greedy worst-case alignment stands for it, as it does in a population-level
  search). Since 2.10.0 it holds **one line a window** (start, end, guide), read from every
  raw target of the variant search before the haplotype pre-check or the K-skip (below)
  decide anything, so it is the same with them on and off: its carriers are the samples
  whose genotype holds an ALT of the window that its letters code (each genotype read against
  its own ALT's allele index; `.` for a dataset without genotypes), and where several raw
  targets share the window (one per alignment, whose letters differ only in the case the
  engine gives a mismatching base) the line is the one `resultIntegrator`'s lookup reads
  first, the smallest by variants, letters, bits and greedy, so a row's note is the one it
  had. Up to then the file held one line per raw target, its carriers those of the window's
  rows (in a population-level search, of the worst-case alignment's ALTs): on chr22 of HGDP +
  1000 Genomes indexed by CRISPRitz 2.10.0, the README guide's per-sample search wrote 756,551
  lines (2.2 GB, up to 4,086 sample names a line) for 7,493 windows, and IGH alone about
  13 GB a guide. Each affected off-target carries a `High_variant_density_region` column in
  `integrated_results.tsv` giving the window's variant count and sequences and the full
  IUPAC sequence so a user can dig into them, and noting how the window was reported:
  where a greedy worst-case alignment stands for it, that one is reported and additional
  haplotype alignments may exist; under `--per-sample` (since 2.10.0) that the haplotypes
  its carriers have are reported (below), but for a row that names no carrier, a sites-only
  dataset's, whose rows are the population-level analysis's in either mode and keep the
  first note. Nothing is silently truncated — the bound, the representative, and the
  alternatives are all auditable. `complete-search` says per chromosome how many windows
  were dense and how many hyperdense (stdout, `log_verbose.txt`).
- **The ambiguous columns an alignment rests on, D, and `--max-degeneracy`.** D counts the
  columns of a reported alignment where the reference base would not fit (a mismatch
  against the guide, or a base the PAM does not admit) and the row's allele does. Few
  alignments resting on two or more are carried by anyone: on chr22 of HGDP + 1000 Genomes
  (the published 2.9.1 variant genome; five guides, NRG, 4 mismatches + 1 DNA + 1 RNA
  bulge), a real phased haplotype carries 96.8% of the alignments with D = 1 (44,315 of
  45,789), 5.6% with D = 2 (1,091 of 19,561), 1.1% with D = 3 (78 of 7,369) and 0.02% with
  D of 4 or more (10 of 59,208). `complete-search --max-degeneracy K` (off by default)
  caps D for the SNP rows: a worst-case alignment (population-level, or a dense window's
  greedy one) is cut back to the strongest resting on at most K columns (a valid PAM
  first, then the fewest mismatches or the highest CFD), and any other row resting on more
  is left out, unless its carriers hold its variants together on one phased haplotype
  (a CONFIRMED observed haplotype, or a phased dictionary's combination). The reference
  row keeps the locus where the reference alignment is within the search's limits; a site
  that only such alignments reach goes, and a capped window can be left with no row. It
  is a precision knob, not a gate: an alignment resting on two columns is rare but real
  for some. `complete-search` says per chromosome how many were cut back and how many left
  out, and the report states the cap. An indel row is resolved per carrier haplotype (§4)
  and is not cut. On chr22 of the published index, the README
  guide's population-level search (4 mismatches + 1 DNA + 1 RNA bulge) reports 2,197 rows;
  681 of its 1,257 SNP variant rows rest on two or more columns, the second-highest by CFD
  (0.299, in IGL) on eleven. With `--max-degeneracy 1` it reports 1,572: 625 sites go, those
  only such alignments reach (9 more move by 1 or 2 nt, to where their cut-back alignment
  starts), the rows lying in a dense window fall from 281 to 2, and 47 to 49 of the 100
  sites with the highest CFD leave the top 100, as the ties at the 100th CFD fall. Its
  per-sample search changes no row, its multi-variant rows being CONFIRMED haplotypes. On the
  index CRISPRitz 2.10.0 builds from the same VCF (every allele coded), the per-sample search
  with K from 1 to 4 withholds one row, chr22:22,881,183 (−), CFD 0.002, a PUTATIVE alignment
  of one carrier (NA19042, phase not known), and saves no time: the cap acts after the
  genotypes are read (measured during development, SNP stage 4,572-4,581 s against
  4,563-4,593 s without it). In a population-level search, whose rows no phased carrier
  confirms, a small K leaves out off-targets real people carry: the per-sample search of IGH
  (chr14, the README guide) reports CONFIRMED rows resting on 0 to 4 columns (27, 131, 54, 34
  and 15 rows), of which a population-level search loses 103 at K = 1, 49 at K = 2, 15 at K = 3
  and none at K = 4 (measured during development). Use K = 4 or more there. A
  population-level search with the cap skips, before expanding them, the raw targets every
  row of which would rest on more than K columns (the K-skip, below), and writes what the cap
  alone writes.
- **The sites-only density guard (2.10.0).** A sites-only dataset (`mega`) has no genotypes to tell
  which combinations of a window's alleles anyone carries, so its post-analysis reports each
  window's worst case, in every search. With every allele coded (CRISPRitz 2.10.0) its windows in
  the immunoglobulin loci and some tandem repeats spell 2^40 sequences and more: they match nearly
  any guide, their rows are combinations of ten to seventeen variants (on chr22 the three CFD-1.0
  rows of the rebuilt mega lie in the (TA)n repeat at chr22:24,238,761-774, with products of
  frequencies of 1e-29 to 1e-33), and their candidates cost most of a mega search's time (on chr14
  the rebuilt mega gives 13 times the shipped one's SNP and 23 times its indel candidates, 92-93% of
  them in windows of 2^20 sequences or more). So `sites_only_guard.py` withholds, from a sites-only
  dataset's SNP and indel post-analysis (whose registry manifest says it is sites-only), every raw
  candidate whose window -- the letters of its aligned target, on the variant genome or the
  fake-indel contig, read as F above -- spells 2^bits sequences or more
  (`window_density.guard_withholds`; 20 bits, `window_density.SITES_ONLY_GUARD_BITS`,
  `complete-search --sites-only-density-guard N`, `--no-sites-only-density-guard` off), before the
  post-analysis reads it, so their time is not spent. The regions they lie in go to
  `<out>_<chrom>.snp.sites_only_density_guard.bed` and `...indel.sites_only_density_guard.bed` (one
  line per region of overlapping windows of a guide, on the reference; an indel window placed by its
  contig's window start), which the report merges into `sites_only_density_guard.bed` and counts in
  its inputs card; the run's `log_verbose.txt` says per chromosome how many it withheld. The windows
  themselves go to the dense-region list as the post-analysis lists a dense window
  (`...sites_only_density_guard.high_variant_density_regions.bed`, in its columns, `greedy`
  `withheld`): the SNP side one line a window (start, end, guide; of the candidates of one window,
  the line `resultIntegrator` reads first), so the list is the one the post-analysis writes with the
  guard off, and the window's four-allele positions in
  `...sites_only_density_guard.four_allele_positions.bed`, as the post-analysis lists those of every
  window it reads; the indel side, whose post-analysis lists no dense window, one line a region of
  the BED above, its densest window's letters (on the fake-indel contig), its `greedy` column
  `withheld-region`. The reference rows there, and every row of a genotyped dataset (resolved per
  sample, or checked by the carrier gate, which drops none), are reported as always, and keep the
  note `High_variant_density_region` gives a row in a dense window, which says that the guard
  withheld a sites-only dataset's alignments of that window (other haplotype alignments may exist);
  a row that no window covers and an indel region does is noted by the region ("... withheld a
  sites-only dataset's indel alignments in this region"), a region, wider than its windows, coming
  after them. Against the same search unguarded (below), of the 20,617 rows of both the notes of
  20,480 are the same, 101 rows in a withheld window name the same window in the guard's wording, 34
  rows that no window covers get an indel region's note, and 2 rows whose site the guard changed
  (another alignment its best) differ in their four-allele positions; none loses its note. Measured
  with five guides (the README guide, ACTGAAATCTGTAAGCAGGC, TRAC, EMX1 and VEGFA site 3; NRG, 4
  mismatches, 1 DNA and 1 RNA bulge, population-level, eight threads; during development, on
  fake-indel windows of 25/27; the runs side by side on one shared node, so their times compare with
  one another only): on chr22 the guard withholds 107,038 of the rebuilt mega's 280,112 SNP
  candidates and 5,782,488 of its 7,476,229 indel candidates (three quarters of these in the (TA)n
  repeat at chr22:24,238,749-24,238,997), in 338 regions, lists 2,925 SNP windows, their 243
  four-allele positions and 161 indel regions in the dense-region list, and the search takes 41.9
  min, 1.37 times the shipped mega's 30.6 min, where unguarded it takes 136.5 min (4.46 times); in
  four more measurements, one of them with all eight searches of chr22 and chr14 started together
  (44.7 against 32.6 min), 1.35 to 1.46 times, and unguarded 4.37 to 4.9 times. It writes 20,810
  rows against the unguarded search's 20,940, 130 fewer. Site by site (the merge's clusters of the
  two searches' merge inputs, the guarded one a subset of the unguarded one), of the unguarded
  search's 20,940 sites 20,579 are written as before; 232, each written as a combination of 4 to 17
  variants (CFD up to 0.857; 203 of them in IGL), are gone, every alignment of theirs withheld (none
  of those 49,643 alignments a reference or single-variant one); 81 are written from another
  alignment of the site, the one written unguarded withheld (26 of them from one that starts where
  it did, which a count of rows by their start does not see); and 48 are split into 150 sites, the
  withheld alignments having chained them (the three CFD-1.0 sites above among them, each now two to
  nine sites of CFD up to 0.341). So 321 rows of the unguarded search are not written (232, 55 and
  34 of the split sites') and 191 are new (55 and 136), each a combination of three or more
  variants; it keeps all 56 single-variant rows the rebuild adds over the shipped mega, and of the
  107 rows at CFD 0.2 or more the rebuild adds, 41 remain (rows told apart by their highest-CFD
  start). Every site the guard changes is written unguarded as a combination of four or more
  variants. The 100 rows that lead the five guides' CFD rankings hold 81 combinations below the
  frequency bound unguarded and 61 guarded (none once the frequency bound ranks them after the
  others, below). On chr14 it withholds 3,373,484 of 3,651,632 SNP candidates (97 % of them in IGH)
  and 34,248,990 of 36,946,128 indel candidates, in 655 regions, and the search takes 72.0 min, 1.57
  times the shipped mega's 45.9 min (1.53 to 1.73 times in three more measurements; unguarded, it
  was projected at 12 to 16 h). On the shipped mega's chr22 it withholds 1,474 SNP and 18,675 indel
  candidates, and the search writes 20,093 rows against 20,099 unguarded. Site by site: of the
  unguarded search's 20,099 sites, 20,089 are written as before; 7, each written as a combination of
  11 to 16 variants in IGL or in a (TA)n repeat at chr22:18,201,771-18,201,794, are gone, every
  alignment of theirs withheld; 1 is split in two: chr22:22,905,391 (−) of ACTGAAATCTGTAAGCAGGC (11
  variants) is a site of its own once the guard withheld the alignments that chained it to the
  chr22:22,905,398 (−) site, and that site is written from another alignment (12 variants, CFD
  0.005, where the one written unguarded has 14 and 0.027); and 2 more in IGL are written from
  another alignment that starts where the one written unguarded did (CFD 0.016 for 0.018, and 0.006
  for 0.084), which a count of rows by their start does not see. The rebuild itself, guard or none,
  moves some sites: with every allele coded, the chain of rows within `--merge` bases runs further,
  so a site the shipped mega reports as a single-variant row, or as a reference row, can lie inside
  a neighbouring site whose row is a combination (a population-level search lists one row a site).
  Read by the merge's clusters (a shipped row at whose start, guide and strand the rebuild's search
  writes no row, its alignment in a site of the rebuild's merge input whose written row is a
  combination; the shipped and the rebuilt mega both guarded), with the five guides that is 7
  single-variant sites on chr22 (CFD up to 0.041: chr22:20,251,930 (−) of VEGFA site 3, an
  insertion, inside the chr22:20,251,921 site, whose row is a five-variant combination of CFD 0.138)
  and 14 on chr14 (up to 0.193: chr14:104,215,539 (+) of VEGFA site 3, a PASS deletion, inside the
  chr14:104,215,528 site, whose row is a three-variant combination of CFD 0.263 within the frequency
  bound), and 3 reference sites on chr22 (CFD up to 0.013) and 2 on chr14 (0.001). Where that
  combination is below the frequency bound, the carrier gate ranks it after the others (below), and
  the site it holds leaves the main tables with it: 3 of the 7 single-variant sites on chr22 (CFD up
  to 0.002: chr22:39,602,033 (−) of EMX1, inside the chr22:39,602,023 site) and 8 of the 14 on chr14
  (up to 0.017: chr14:105,864,254 (−) of TRAC, inside a seven-variant combination of CFD 0.363), and
  2 of the 3 reference sites on chr22 and 1 of the 2 on chr14 (CFD 0.001 or less).

Together these keep genome-wide variant search tractable while making any bound
that was applied explicit and reviewable, and, unless `--max-degeneracy` is given,
guaranteeing no region is dropped.

On a **genotyped** panel the observed-haplotype enumerator (§4) already emits every
carried multi-variant haplotype exactly, so the greedy representative is only a
tractability fallback for pathological windows. On a **sites-only** panel there are no
carriers to enumerate, so a dense window emits only the greedy min-mismatch
representative — which can be a strict subset of a genuinely co-located haplotype.
`CRISPRME_LOSSLESS_DENSE` closes this gap for sites-only panels: it additionally emits
the **full co-located variant union** for the window (the maximal PUTATIVE haplotype),
bounded by the carrier-free union rather than the 2ᵏ lattice and gated by the same
mismatch/PAM budget so no over-budget or PAM-invalid row is produced. It is **on by
default** (so a sites-only panel fulfils "don't miss a region") but **scoped to the
sites-only path** — the effect requires `registry_only_mode`, so it is byte-identical
for every genotyped / legacy install (the genotyped path is already lossless via the
observed enumerator). Set `CRISPRME_LOSSLESS_DENSE=0` to opt out. A per-sample union on
the genotyped path is intentionally *not* done — it would risk trans-as-cis phantoms.

Under `--per-sample` a capped window emits no greedy representative at all (since 2.7.10):
the representative unions the carriers of alleles that different individuals carry, so it
can be a haplotype no single one has, and the window is reported by its observed haplotypes,
its reference row and its BED line (which says that no greedy worst case stands for it).
That is the observed-haplotype path, which reads the index's dict-less tiers; since 2.10.0 a
capped window on an index without them (one built without `--samplesID`, such as the one the
benchmark `complete-test` builds) goes the same path, reading the same genotypes in the
classic per-sample dictionaries. Up to 2.8.1 such an index's classic dictionary path still
reported a capped window by its greedy worst-case alignment, flagged in
`High_variant_density_region`, whose listed carriers (the carriers of any allele it takes)
need not carry every variant in it. On the NGG index the README's self-test builds
(`complete-test`'s benchmark mode: `20-NGG_2_hg38_chr22+hg38_1000G`, named
`NGG_2_hg38_chr22+hg38_1000G` up to 2.8.1; chr22 of the benchmark's phased 1000 Genomes VCF,
built without `--samplesID`), the README's guide (`CTAACAGTTGCTTTTATCAC`) with the
`20bp-NGG-SpCas9` PAM, 4 mismatches, 1 DNA and 1 RNA bulge, searched per sample at the
default `CRISPRME_IUPAC_CAP`, gave 5 such rows with 2.8.1 (8 to 13 variants each, CFD at most
0.001). They named 102 individuals as carriers 114 times (some on more than one row), and
each time the carrier lacked one of its row's variants: 342 of the run's 56,730 SNP-row
carrier listings (a row lists its carriers once for each of its three alignments).
After `build-index-only --samplesID` the same search returned exactly those 5 rows fewer, and
every carrier it lists has all of its row's variants on one phased haplotype; since 2.10.0 the
index without the tiers gives the same rows (560 against 565, the five rows above gone). The
2.8.1 report said so of a 2.8.1 search's results, and still does when it reads them again (a
search since 2.10.0 writes the carrier gate's sidecar, `.carrier_gate.json`, in either mode,
one that says `failed` where the gate failed; where there is none, the report reads the
version `complete-search` records in `.version.txt`). These are dot files, as are the run's mode
and datasets (`.search_mode`, `.untiered_datasets`), which the report reads too: copy a result
folder whole (`cp -r <folder>`, `rsync -a`), not by a glob (`<folder>/*` skips dot files), or
the report reads the copy as a population-level search.

### Search speed on indexes that code every allele: the haplotype pre-check, the K-skip and the post-analysis in pieces

Coding every allele of a split site (CRISPRitz 2.10.0) makes the immunoglobulin loci explode
(above). On chr22 of HGDP + 1000 Genomes, the README guide (NRG, at the default 4 mismatches + 1
DNA + 1 RNA bulge) gives 766,427 SNP and 4,487,567 indel raw targets on the fake-indel windows
of 25/27 of 2.10.0's development, 98.6% and 99.9% of them in IGL (chr22:21.99-22.96 Mb), where
the indexes of CRISPRitz 2.9.1 gave 17,891 and 26,635; on the release's windows of 30/30 the
indel search writes 5,891,413.
A per-sample search expanded each raw target into the haplotypes its carriers have, one process
a chromosome, and took 98 min on 16 threads (the SNP post-analysis 77 min of it), where 2.8.1
took 6 min. Almost none of those raw targets is a sequence anybody carries: of the 755,863 of
IGL's 755,963 SNP raw targets that hold a variant letter (the other 100 hold none),
190 are realized by a phased haplotype or by a PUTATIVE sample's own alleles (a census by a
haplotype harness during development). Three exact steps, and running the post-analysis over the
search's threads, bring it back. None changes a row.

- **The haplotype pre-check (per sample).** Every row the per-sample post-analysis writes for a
  raw target puts, at each variant column, the reference base or an ALT one of its carriers
  carries there: a phased slot's alleles (a CONFIRMED haplotype), a PUTATIVE sample's own
  alleles (their combinations, or their unions past `CRISPRME_IUPAC_CAP`), the dictionary
  path's combinations of the ALTs its carriers share; the slot filter of an indel (§4: it takes
  a carrier off a row, or keeps it there PUTATIVE beside an unphased indel, on the row its
  haplotype gives), `--max-degeneracy` and the admission of a column's ALTs by its letter only
  take alleles or carriers away. So a raw target can give a variant row only if one sample,
  free to put at each variant column the reference base or any ALT its genotype source lists
  for it there, reaches the mismatch budget and the PAM. The finalizer counts a row's
  mismatches column by column and needs each PAM column to hold a base the PAM admits, so the
  test is per column: a protospacer column whose reference base mismatches the guide is *fixed*
  by an ALT that is the guide's base there; a row must fix *need* = the reference alignment's
  mismatches less the budget of them; and a PAM column whose reference base the PAM does not
  admit needs an ALT it admits. The samples are bits of integers, so "one sample is in *need*
  of the fixing sets and in every PAM set" is a few integer operations a column. Where no
  sample can, the raw target is not expanded and only its reference row is written (the
  observed path writes it whatever the genotypes, on the plus strand: the reference search
  holds a minus-strand one; the dictionary path writes none of its own). The test is a bound,
  never a guess: it keeps a raw target that one sample's union of alleles reaches though none
  of its haplotypes does, and never skips one a row comes from. It runs on the observed path
  and on the uncapped dictionary path of a per-sample search, never on a registry-only dataset
  (sites-only, or downloaded without its genotypes), whose rows need no carrier. Its unit test
  compares it with every choice of alleles of every sample (3,000 random windows on both
  strands, with and without bulges, and 1,500 with a 5′ PAM). The real script's tests, each
  against the same run with the pre-check off, skip and keep raw targets with no bulge, an RNA
  bulge or a DNA bulge, on the dictionary path and the observed one, as one process and in
  pieces (a bulged target needing two fixes that two samples hold one each is skipped, one
  sample holding both keeps it); they read a minus-strand target at its forward positions and
  leave a registry-only dataset's rows alone. On chr22 it skips 755,137 of the README guide's
  764,435 raw targets with a variant letter (98.8%; in IGL, 752,074 of its 755,863).
- **Carriers first on the indel side.** An overlaid target of the fake-indel genome (§4) gives
  the rows its indel's carriers have, each holding at a code column the reference base or a base
  the carrier carries there (an exact slot's alleles; a PUTATIVE carrier's own, the reference
  among them; the code's alleles where no genotype covers the column). A second indel that
  breaks a slot takes that slot's carrier away or, where it cannot be put on a slot (an
  unphased call, or one of another ploidy), makes the carrier PUTATIVE: that can add a row,
  one none of the carrier's slots holds (a base of one slot at one column, of the other at
  another), but a PUTATIVE row too holds at each code column one of the carrier's own
  alleles, so the test below stays exact. The same test over the indel's carriers, counted as
  `indel_snp_cis.resolve_target` counts (mismatches over the protospacer columns that are no
  bulge, the total-edits cap, the bulge limits), skips a target no carrier can have, before the
  second indels of the phased store are read for it. The indel post-analysis is the same in
  both analysis modes, and so is this check. On chr22 it tells 2,904,141 of the README guide's
  2,904,487 overlaid targets (all but 346), per sample and population-level. Its unit test
  compares it with every choice of every carrier; the real script gives the same files with it
  on and off, as one process and in pieces, on targets that include one at exactly the
  mismatch budget and one whose code column no genotype covers.
- **The K-skip (population-level, `--max-degeneracy K`).** Every row a capped
  population-level search writes rests on at most K ambiguous columns (above), and every row
  within the budget and the PAM rests on at least D_min = max(0, *need*) + the PAM columns
  that need an ALT, whatever ALTs it takes (each fixed column, and each such PAM column, is
  an ambiguous column; the ALTs are those the column's letter stands for, every ALT of the
  position on a sites-only registry). A raw target whose D_min exceeds K therefore gives no
  variant row under the cap: it is skipped before it is expanded, and only its reference row
  is written. It writes what the cap alone writes (its unit test compares D_min with every
  choice): on chr22 the README guide's population-level search with `--max-degeneracy 4` skips
  753,990 of its 764,435 raw targets with a variant letter (98.6%) and takes 8 to 10 min on 16
  threads (16 to 18 min with the K-skip off, the same files; each pair of runs started
  together). Use K = 4 or more in a population-level search (above). The K-skip reads the
  ALTs listed at a raw target's variant columns, to tell which columns an ALT can fix, and no
  sample's haplotype. `--no-haplotype-precheck` (or
  `CRISPRME_HAPLOTYPE_PRECHECK` set to 0, false, no or off, in any case, as
  `CRISPRME_POSTPROC_PIECES` below) turns off the pre-check, its indel twin and the K-skip
  together, and the notes each chromosome ends with in `log_verbose.txt` say which of them is
  off ("Haplotype pre-check on chr22: off" per sample, "K-skip on chr22: off" with
  `--max-degeneracy` population-level, "indel-snp: carriers-first pre-check off" in either
  mode).
- **The post-analysis in pieces.** Up to this release the SNP and the indel post-analysis ran
  one process a chromosome, so IGL ran on one core while the others waited. Now each
  chromosome's clustered raw targets are cut into up to `--thread` contiguous ranges of lines
  (at least 16,000 lines a range on the SNP side, 50,000 on the indel side, whose lines cost
  less; `CRISPRME_POSTPROC_PIECE_LINES` sets it), and the ranges of every chromosome run on one
  pool of `--thread` workers, bounded by the memory as before (each worker is budgeted what one
  process of the largest chromosome needs, and a piece loads no more than one process of its
  chromosome: its genome, the dictionary keys of the chromosome's lines; chr22's and IGH's
  pieces used 0.2 to 1.4 GB each; genome-wide, with up to `--thread` pieces of one chromosome
  at once, it is not measured yet). Each line is analysed on its own, so a piece writes exactly
  the rows one process writes for its lines: each piece starts up as one process does over the
  whole chromosome (the spans of every line, the phased indel store read around them, the
  dictionary keys they need, which the pool reads once a chromosome into a copy the pieces
  load; on the indel side the windows of the indel log that hold its lines' positions, the
  windows its lines read, and the carriers of every line of the records those windows are of,
  as one process lists them: a record written on two VCF lines has a window for each, and its
  rows list the carriers of both, the other line's window held or not), then analyses its own
  lines. The carriers of the records an indel piece holds no window of, most of the log, it
  does not keep: the whole log's carriers are 340 MB of text on chr22 of HGDP + 1000 Genomes,
  and a piece that kept them would hold 425 MB once it had read them, at 8 pieces (407 MB at
  16), where it holds 88 to 101 MB (45 to 59 MB at 16; one process, 641 MB;
  `test_postproc_pieces` measures a piece's memory with and without such carriers). The copy of
  the dictionary keys is a file of the run's output folder, which other members of its group
  can write under a umask of 002, so it is JSON, the
  dictionary's own format, which loads as data whoever wrote it (a pickle runs what it names
  when loaded), made 0600 in a pieces' folder the pool makes 0700; a file there that is not
  such a copy stops the piece. Those modes keep others from reading or writing the pieces'
  files, not from changing what a piece reads: in an output folder they can write, they can
  rename the pieces' folder and put their own in its place (`docs/TROUBLESHOOTING.md` §7). A
  merge joins the pieces' files into the chromosome's: the rows in order, the companions
  keeping the first row of each identity as one process does, the dense-window BED one line a
  window. A CRISPR-Bulge score depends in its
  last bits on which rows share a batch of the scorer (measured during development: 80 of
  890,496 population-level chr22 rows differing, by up to 1.2e-5 relative, when one
  chromosome's rows were scored in other batches), so the pieces leave their rows unscored and
  the merge scores them in exactly the batches one process forms (every 100,000 rows, cut after
  the input line that reaches it): the files are those of one process, byte for byte. A piece's
  own output goes to a file of the pieces' folder (each would repeat the start-up): the log
  (`log_verbose.txt`) keeps one piece's, any line another adds (but the pieces' own run times),
  the notes a chromosome ends with (the pre-check's count, the dense windows), which the merge
  writes from the pieces' counts as one process writes them, and the chromosome's run time
  ("Post-analysis SNP of chr22: done in 101.2 s (16 pieces)"). The analysis' arguments reach
  the pieces through a file of a folder the pool makes in `$TMPDIR` (`tempfile.mkdtemp`),
  which no one else can replace where `$TMPDIR` is sticky, as `/tmp` is, or the user's own.
  `CRISPRME_POSTPROC_PIECES=0` (or false, no or off, in any case) runs one process a
  chromosome.
- **The indel store read once a span.** A per-sample SNP post-analysis reads the phased indel
  store around its targets, to take off a SNP row the carriers whose haplotype holds an indel
  in the target (§4). It read the store's surroundings once per raw target, and a dense window
  has a hundred or more of them, one per alignment: 227 s on chr22 and about an hour on IGH,
  for 10,000 to 25,000 distinct spans (a span: a raw target's start and length). It now reads
  each span once (about 4 s on chr22 and 27 s on IGH, in each piece), still around every span,
  those of the raw targets the pre-check skips too.
- **The CRISPR-Bulge batch's nulled rows looked up at once.** The scorer writes -1 for the rows
  its model cannot score (two bulges, an `N`, more than 24 columns), and in a dense locus nearly
  every row has a DNA and an RNA bulge. It looked each row of a batch up in the list of the rows
  to null, which took about 40 s a batch of 100,000 rows such as IGL's (one core of a laptop):
  it now holds them as a set (the same scores; a fifth of a second). The population-level
  searches pay it most (the README guide's on chr22 scores 890,496 rows, nine batches).

Measured during development, with CRISPRitz 2.10.0 before its fake-indel windows of 30/30 (its
windows were 2.9.1's 25/27), on a node shared with other work (two AMD EPYC 7H12, 256 hardware
threads; its load ran from 25 to 500 during these runs), `--thread 16` (the runs marked ¹: `--thread
8`), CRISPRme with these steps against the same code without them, on the same format-2 indexes of
chr22 of HGDP + 1000 Genomes, and of the immunoglobulin loci alone (IGL chr22:21.99-22.96 Mb, IGH
chr14:105.50-106.95 Mb, IGK chr2:88.75-90.35 Mb: the chromosome with every base outside the locus
set to N, and the panel's records of the locus). Wall time, then the CPU time of the whole run (user
and system, every process) in brackets; 4 mismatches + 1 DNA + 1 RNA bulge:

| Search | Without these steps | With them | With them, the pre-check off |
|---|---|---|---|
| chr22, the README guide (NRG), per sample | 98 min (108 min) | 9.1 min (32 min) | 17 min (119 min) |
| chr22, the README guide, population-level | 121 min (147 min) | 32 min (151 min) | |
| chr22, the README guide with NRR, per sample | 108 min¹ | 11 min (41 min) | 22 min (135 min) |
| chr22, TRAC (NRG), per sample | 116 min¹ | 9.6 min (35 min) | 19 min (141 min) |
| chr22, VEGFA site 3 (NRG), per sample | | 17 min (51 min) | 26 min (163 min) |
| chr22, SaCas9 (NNGRRT), per sample | 590 min¹ | 72 min (291 min) | |
| chr22, three repeat-rich guides (NRG), per sample | 456 min¹ | 35 min (104 min) | |
| IGL alone, per sample | 96 min (104 min) | 7.6 min (28 min) | 15 min (112 min) |
| IGH alone, per sample | 864 min (875 min)² | 28 min (102 min) | 117 min (698 min) |
| IGK alone, per sample | 224 min (232 min) | 9.7 min (42 min) | 31 min (223 min) |

¹ A run of the code without these steps (whose files these match) on another node of the same
hardware, under other load, with `--thread 8`. Without these steps the post-analysis of a
one-chromosome search runs in one process, so the thread count changes only the search and a
few short steps after the post-analysis: the search took 0.9 to 4.4 min of these runs, and the
README guide per sample took 95 min with `--thread 8` there, against 98 min with `--thread 16`
here. ² The run of IGH alone without these steps took 10.7 h of SNP post-analysis and 3.6 h of
indel post-analysis, 14.4 h in all; that of IGK alone took 3.0 h of SNP and 38 min of indel
post-analysis.

The pre-check does most of it: with the post-analysis in pieces but the pre-check off, a
per-sample search still expands every raw target, now over the `--thread` workers (and starts
each piece up as one process does, so it spends more CPU than one process). With the pre-check
on and one process a chromosome (`CRISPRME_POSTPROC_PIECES=0`) the README guide's per-sample
search took 18 min (25 min of CPU), against 9.1 min in pieces, and its population-level search
107 min (137 min of CPU), against 32 min.

With every step on and off, each search's files are the same, byte for byte, in every data file
(the integrated results, the alternative alignments, the companions, both BEDs, the carrier
gate; logs and the report's timestamps excepted): with the pre-check on and off, the README
guide, NRR, TRAC and VEGFA site 3 per sample on chr22 and the IGL, IGH and IGK loci alone (44
data files each); with the K-skip on and off, the README guide population-level with
`--max-degeneracy 4`; with the post-analysis in pieces and as one process a chromosome, the
README guide per sample and population-level (whose 890,496 CRISPR-Bulge rows the merge scores
in nine batches). Against the searches of the same data by the code without these steps (the
README guide in both modes, IGL alone, NRR, TRAC, SaCas9 at 2 + 0 + 0 and 4 + 1 + 1, the three
repeat-rich guides) they are the same too, the dense-window BED cut to one line a window as above
(population-level its `samples_with_alt` aside, which now lists the window's carriers).

**With the release's fake-indel windows of 30/30.** The gate runs of this release (CRISPRitz
2.10.0 at its windows of 30/30; chr22 of HGDP + 1000 Genomes, and the loci above alone; 4
mismatches + 1 DNA + 1 RNA bulge; `--thread 8`, about twenty runs at once on one node of the
hardware above, so their times compare with one another only; two rounds, on two such nodes,
the ranges giving both where both ran) took, in wall time:

| Search | With these steps | With them, the pre-check off | One process a chromosome |
|---|---|---|---|
| chr22, the README guide (NRG), per sample | 591 to 614 s | 1,374 s | 975 s |
| chr22, the README guide, population-level | 1,731 to 1,839 s | | 6,082 s |
| chr22, the README guide, population-level, `--max-degeneracy 4` | 555 s | 1,358 s | |
| chr22, the README guide with NRR, per sample | 690 to 734 s | 1,672 s | |
| chr22, TRAC (NRG), per sample | 617 to 648 s | 1,585 s | |
| chr22, VEGFA site 3 (NRG), per sample | 994 to 1,052 s | 1,989 s | |
| chr22, SaCas9 (NNGRRT), per sample | 4,890 to 4,936 s | | |
| chr22, three repeat-rich guides (NRG), per sample | 1,799 to 1,907 s | | |
| chr22, three repeat-rich guides, population-level | 6,451 to 6,650 s | | |
| IGL alone, per sample | 445 s | 1,127 s | |
| IGK alone, per sample | 616 s | 2,850 s | |
| IGH alone, per sample | 2,030 s | 10,498 s | |

The pre-check's counts are those of the windows of 25/27: on chr22 it skips 755,137 of the
README guide's 764,435 SNP raw targets with a variant letter, and its indel twin tells 2,904,141
of the 2,904,487 overlaid targets that hold a base of their indel (the wider windows add
targets in their flanks only, which the post-analysis drops, §4). The real-data check (§8) gives
no gating finding on the 17 gate runs it reads: the chr22 searches of the table's first column
but the one with `--max-degeneracy 4` and the loci alone, SaCas9 also at 2 mismatches without
bulges, HPRC chr22 and a copy of it with every fourth sample unphased, in both modes, and the
default index beside the mega, as published and as rebuilt, in both modes.

**Memory.** In the same runs the largest process (its maximum resident set size, as
`/usr/bin/time` reads it) peaked, on chr22, at 5.0 GiB for the README guide per sample and 5.0
to 5.1 GiB population-level, 5.1 GiB for TRAC, 5.1 to 5.3 GiB for VEGFA site 3, 8.9 GiB for the
README guide with NRR (in runs sampled for it, CRISPRitz's index search, `searchTST`), 12.5 GiB
for the three repeat-rich guides in either mode and 2.44 to 3.03 GiB for SaCas9 (2.44 GiB in both
rounds; the same search of the same code peaks at either from one run to the next, `searchTST`'s
search of the variant index); at 4.1 GiB on HPRC chr22; and at 3.0, 6.2 and 25.0 GiB for IGL,
IGK and IGH alone, searched with NRG (one round). In those runs NRR's per-sample search of chr22
took 1.8 times NRG's memory and 1.2 times its time, and no search of the loci with NRR was made:
of chr14 and chr2 they searched the loci alone. Of chr14 whole, the rebuilt mega's search of the
five guides above (population-level, its density guard on; during development, on fake-indel
windows of 25/27) peaked at 20.5 GiB, and the shipped mega's at 8.9 GiB.

**On the published indexes.** The release measured these searches again on the indexes of 2.10.0
(§11, the docs' figures), each a search of one chromosome's view of the published genome-wide
indexes of HGDP + 1000 Genomes, made as `complete-test --chrom` makes it (`--thread 8`, 4
mismatches + 1 DNA + 1 RNA bulge, one node of the hardware above at load 80 to 410). On chr22 the
largest process peaked at 5.14 GiB for the README guide with NRG and 9.54 GiB with NRR, per sample
and population-level alike (597 and 781 s per sample, 2,737 and 3,183 s population-level), 12.60 GiB
for the three repeat-rich guides in either mode, and 5.42 GiB for SaCas9's 21-nt guide at 4 + 1 + 1
(3.20 GiB at 2 + 0 + 0; the NNGRRN index pruned to NNGRRT): there NRR's per-sample search took 1.86
times NRG's memory and 1.31 times its time. The whole of chr14, which holds IGH, searched per sample
with NRR, peaked at 27.30 GiB, in 56 min. The loci alone and the mega's chr14 were not measured
again (the indexes of the loci alone were built for the integration's gate, and are not published).

**What the default budget costs.** The bulges drive it: on chr22 per sample the README guide's
search took 238 s at 4 + 0 + 0, 471 s at 4 + 1 + 0, 481 s at 4 + 0 + 1 and 5,758 s at 4 + 1 + 1
without these steps (measured during development, 16 threads, on a loaded node); with them it took 8
min at 4 + 0 + 0, 4 + 1 + 0 and 4 + 0 + 1 alike and 9 min at 4 + 1 + 1 (16 threads, on a node at
load 150 to 500: most of it is now the search and the steps after the post-analysis).

**Genome-wide, against 2.8.1.** The release's timing gate ran each configuration of 2.8.1's release
gate again on the rebuilt indexes (one node of the hardware above, a few searches at once as in
2.8.1's gate, 32 threads each, 4 mismatches + 1 DNA + 1 RNA bulge, the whole `complete-search` under
`/usr/bin/time`), against 2.8.1's own runs of the same configuration, or the released 2.8.1 image on
its own indexes run beside it. Per sample on HGDP + 1000 Genomes, 2.10.0 took 0.95 to 1.30 times
2.8.1's time: the README guide with NRG 1 h 34 min against 1 h 15 min (1.25; 1.30 beside the
released 2.8.1), TRAC with NRG 1.21, the ACTGA guide with NRG 1.20 and with NRR 0.95, and the
general index pruned to NRG and NRR 1.01 and 1.07. On HPRC (v2.1, against 2.8.1's v2.0) the README
guide with NRR took 0.90 times 2.8.1's time per sample and 0.96 population-level, and on the mega,
population-level, 1.18 (1.21 against 2.10.0's own search of 2.8.1's mega index). **Population-level
on HGDP + 1000 Genomes is the exception:** the README guide with NRG took 2 h 29 min against
1 h 8 min, 2.20 times 2.8.1's time (2.21 beside the released 2.8.1: 2 h 24 min against 1 h 5 min).
Its searches take about 2.8.1's time (the reference 537 s against 433 s, the variant genome 2,368 s
against 2,145 s); its post-analysis does not, that of the dense loci above all: the SNP
post-analysis took 2,474 s on chr14 (IGH), 1,626 s on chr2 (IGK), 853 s on chr4 and 765 s on
chr22 (IGL), and chr14's indel post-analysis took 790 s over 49,265,617 lines (2.8.1's was
not timed per chromosome); the whole search used 1,923% CPU on average, against 2.8.1's 2,558
to 2,803%. That is the cost of coding every allele: the population-level analysis reads no
haplotype, so the pre-check skips none of the dense windows, where per sample it skips the
raw targets no sample carries. 2.10.0 is released with it (decided on 2026-11-16), and 2.10.1
with it too; a faster population-level post-analysis of the dense loci is planned for a later
release. On 16 threads, the README
guide with NRR, the default, took 4 h 16 min to 4 h 32 min per sample and 6 h 13 min to 6 h 27 min
population-level, on two nodes of the hardware above at different loads (on 8 threads, 4 h 33 min
and 7 h 0 min), against the estimate of 1.5 to 4 h per sample made from its parts before the
rebuild; the variant search is most of it (2.4 to 3.3 h). Above 1 DNA + 1 RNA bulge the variant
search itself explodes in the dense loci (the `--max-total-edits` bullet above), which no step after
the search removes: `complete-search` warns.

**Which mode is faster depends on the panel.** The population-level analysis reports each
window's worst case and reads no haplotype, so the pre-check cannot skip its windows. On a
dense panel of many samples, such as the default HGDP + 1000 Genomes index (4,091 samples), the
per-sample search is the faster: on chr22 the README guide's population-level search took 121
min without these steps (more than the per-sample one's 98) and 23 to 32 min with the
post-analysis in pieces, where the per-sample search takes 8 to 11 min (16 threads; on the
windows of 30/30, 1,731 to 1,839 s against 591 to 614 s, 8 threads, above). Its CPU time did not
fall (147 and 151 min): the pieces only spread it over the threads, and the merge, which scores
the CRISPR-Bulge rows of all the pieces (890,496) in one process, took 13 of its 20 min of SNP
post-analysis on a loaded node. On a small panel the per-sample search can be the slower one:
on HPRC (232 samples, its index of format 2 too) the same search of chr22 took 14 to 17 min per
sample against 9 to 12 min population-level (16 threads, the two started together; on the
windows of 30/30, 797 to 811 s against 509 to 532 s, 8 threads), its post-analysis costing about
the same in both modes (the SNP side half a minute or less, the indels about 3.5 min) and the
per-sample run writing what the population-level one does not (the alternative alignments, the
observed-haplotypes sidecar) and integrating its rows for longer. Beside mega (HGDP + 1000
Genomes and mega, NRR: each dataset searched and post-analysed in turn, then the rows of both
merged, integrated and reported) the two measurements part: during development, before the
sites-only density guard (above), the per-sample search took 96 to 107 min, 54 to 62 min of it
its report, against 49 to 55 min population-level (16 threads, the whole runs, the two started
together; a search of several datasets writes its `log.txt` anew for each, so the times there
are its last dataset's), and the gate runs on the windows of 30/30, with the guard on (the
default), took 1,003 to 1,043 s per sample against 2,307 to 2,378 s population-level (8 threads,
the mega as published and as rebuilt): with the guard, per sample was the faster there too.
Choose the mode for what it reports.

### Context-aware analysis mode: per-sample genotype resolution or population-level analysis

The controls above bound any *single* window, but a **dense panel** (many merged
sources) or a **sites-only aggregate panel** can present so many variant-dense windows
that even the observed-haplotype enumeration of Section 4 becomes intractable — measured
at **49 h+ without completing** on a 4×-density 1000G+HGDP panel. The two analysis modes
are therefore not really a *speed* dial but a **genotype-resolution** dial: per-sample
resolves each individual's observed haplotype (only possible, and only meaningful, when the
panel carries per-sample genotypes), while the population-level analysis reports
worst-possible off-targets (works on any panel). As of **2.8.0** the mode is **context-aware
by default**: on a genotyped+PHASED index CRISPRme+ runs the exact observed-haplotype
enumeration of Section 4 (per-sample) by default, and on a sites-only / unphased / hybrid /
reference-only index it runs the two-pass population-level analysis by default (propagated to
the whole post-analysis via the internal `CRISPRME_FAST_MODE` env var). **`--population-level`**
forces the worst-possible screen (the opt-out from per-sample on a phased index); **`--per-sample`**
forces the observed-haplotype enumeration (the two are mutually exclusive). The 2.5.4 two-pass
population-level machinery is now the opt-out path on a phased index and the default elsewhere.
Instead of enumerating the 2ᵏ IUPAC haplotype lattice per window, the population-level analysis
emits a small fixed set of **worst-possible representatives** per window:

- **Pass 1 — score-free find.** The window's per-position IUPAC allele sets yield a
  **minimum-edit** representative whose edit distance `D` (the additive-per-column argmin)
  **lower-bounds every realizable haplotype**. A window is therefore dropped only when `D`
  already exceeds the requested budget — detection stays **lossless** (no locus is lost),
  while the whole 2ᵏ expansion is skipped.
- **Pass 2 — worst-case score.** Each surviving window emits (i) its **reference**
  alignment, (ii) the **minimum-edit** representative, and (iii) the **maximum-CFD**
  representative (Section 8). This collapses the per-sample lattice to O(1) rows per window
  while preserving the window's worst-case scores; per-sample phasing becomes an
  *annotation* rather than a dependency, and rows are tagged **PUTATIVE** (a synthetic
  worst case, not an observed haplotype).

The min-edit and max-CFD representatives are distinct because CFD is position-weighted (Section
8): the fewest-mismatch haplotype is often **not** the highest-scoring one, so both are emitted
so the reported worst case is never understated. The population-level analysis is validated to
be **lossless for locus detection and non-understating for the worst-case score** against the
exact per-sample enumeration path on a real chr22 1000G-2021+HGDP slice (0 CFD under-reports; it
in fact surfaces *stronger* worst cases at 182 loci that per-sample enumeration misses), and it
emits ~1.9× fewer rows on that 1× slice, a factor that grows with density — turning the
otherwise-intractable 4× panel into a tractable run. **The trade-off is that per-sample
carriers, CONFIRMED cis phasing and exact joint allele frequency are not computed in the
population-level analysis** (rows are PUTATIVE worst cases); the launch-time message, the web
**Analysis mode** control and the report's **Search mode** row all say which mode ran, so it is
never silent. The default therefore follows the panel. On a genotyped+PHASED index (such as the
default HGDP + 1000 Genomes one) it is per-sample, the phased haplotype resolution that
*confirmatory / pre-IND* runs need, and `--population-level` the worst-case *screen*, which on
the indexes CRISPRitz 2.10.0 builds is not the faster on a dense panel of many samples such as
the default one (the per-sample analysis skips the dense windows' raw targets nobody carries,
and both run in pieces), though it can be on a small panel such as HPRC, and was beside mega
before the sites-only density guard (above). On a sites-only, unphased, hybrid or reference-only
index it is the population-level analysis (the only meaningful mode on sites-only panels), and
`--per-sample` forces resolution on a genotyped one. On sites-only (aggregate) panels there are
no per-sample genotypes to recover — verified on the released **mega** index: `--per-sample`
yields **zero CONFIRMED rows and no cis carriers** in either mode (there is no genotype store to
enumerate), and the `indel_snp_cooc.tsv` / `indel_af.tsv` companions are **byte-identical**
across modes. A sites-only dataset has no genotypes for `--per-sample` to resolve, so as of 2.8.1
its SNP post-analysis is the two-pass population-level one whatever the search's mode, dataset by
dataset, from its registry's `data_type` (for a registry with none, its aggregation: an INFO-AF
registry is sites-only): `--per-sample` on sites-only datasets alone **is** the
population-level analysis, and `complete-search` **warns**; a phased dataset searched beside a
sites-only one (per-sample by default) gives per-sample rows, the sites-only one population-level
rows, and `complete-search` says so. (Before 2.8.1 such a dataset went through the per-sample path,
whose emission joins variants only through the carriers they share, and it has none: it lost
multi-variant worst cases, whole sites among them, with *fewer* rows than the population-level path:
integrated 3,065 vs 3,224 rows, SNP+SNP co-occurrence 4 vs 22 PUTATIVE rows.) The web form
**disables** the per-sample option when a sites-only index is selected.

**Measured population-level vs `--per-sample` behavior (adversarially verified).** Running both
modes on the then-released 1000 Genomes 2021 + HGDP genotyped index for one guide (identical
guide/PAM/thresholds; only `--per-sample` differs; population-level was then the default on every
index) makes the trade concrete and confirms the guarantees hold end-to-end:

- *Detection is lossless at the **window** level.* Every off-target window `--per-sample`
  reports is present in the population-level analysis, which in fact reports **more** loci
  (3,287 vs 3,103) because it emits worst-possible representatives. A small number of windows
  are anchored a few bases apart between the two modes — `--per-sample` anchors each *observed*
  haplotype, population-level its worst-possible representative — so a strict
  coordinate-equality comparison flags them as "per-sample-only" (24 loci here, all 1–10 bp
  shifts of a window population-level did detect). Compared by cluster they match exactly and
  population-level is a strict superset. Losslessness is therefore a **window/cluster** property,
  not byte-exact coordinate identity.
- *The worst-case CFD bound holds exactly.* Across all 3,079 shared loci, the population-level
  CFD is **≥** the per-sample CFD with **zero** violations; it is strictly higher only where it
  assumes worst-possible co-occurrence (e.g. CFD 0.354 vs 0.113 at a 3-SNP window), never lower.
- *`--per-sample` corrects — and **tightens** — the carrier sets.* Population-level lists a
  PUTATIVE **union** of every sample carrying *any* contributing variant in the worst-possible
  window; `--per-sample` prunes to the actually-observed cis haplotype's carriers.
  Counterintuitively `--per-sample` therefore names **fewer** samples (1,447 vs 1,642 distinct
  here), not more — the population-level list deliberately over-includes non-cis carriers (a
  conservative screening bias). The SNP+SNP co-occurrence companion is all-PUTATIVE at
  population level (0 CONFIRMED) and gains **106 CONFIRMED phased-cis rows** with exact joint AF
  and single named carriers under `--per-sample` (e.g. a locus that is a 175-carrier PUTATIVE
  union at population level resolves to a single confirmed carrier under `--per-sample`).
- *On a **genotyped** index population-level does not blank carriers.* The `NA`-carrier behavior
  is specific to sites-only panels; a genotyped panel still surfaces dataset-level carriers in the
  population-level analysis, so the real trade is **PUTATIVE-union vs CONFIRMED-exact-cis**, not
  named-vs-`NA`.
- *For a single guide the two modes take essentially the same wall time* (~13–14 min) — the
  modes differ in genotype resolution, not intrinsic speed; population-level's advantage
  materializes only on the dense/aggregate-panel enumeration wall, not sparse single-guide runs.
  (On the indexes CRISPRitz 2.10.0 builds, which code every allele, the per-sample analysis is
  the faster of the two on a dense panel of many samples such as the default HGDP + 1000
  Genomes one, and the population-level one can be on a small panel such as HPRC; beside mega
  it was only before the sites-only density guard: "Search speed" above.)

The measured numbers above, side by side (same guide/PAM/thresholds; only `--per-sample` differs):

| Metric | Population-level | `--per-sample` |
|---|---|---|
| **Genotyped index (1000G 2021 + HGDP), one guide** | | |
| Off-target loci reported | 3,287 (superset; 3,079 shared) | 3,103 |
| Worst-case CFD on the 3,079 shared loci | ≥ per-sample, **0** violations | baseline |
| Distinct carrier samples named | 1,642 (PUTATIVE union, over-includes non-cis) | 1,447 (exact cis carriers) |
| SNP+SNP co-occurrence CONFIRMED rows | 0 (all PUTATIVE) | **106** (phased cis, exact joint AF + named carrier) |
| Single-guide wall time | ~13–14 min | ~13–14 min |
| **Sites-only mega index, before 2.8.1** | | |
| Integrated rows | **3,224** (more complete screen) | 3,065 (registry-only fallback) |
| SNP+SNP co-occurrence PUTATIVE rows | **22** | 4 |
| CONFIRMED rows / cis carriers | 0 / none (no genotype store) | 0 / none (no genotype store) |

(On the sites-only mega, `--per-sample` cannot resolve carriers and emitted *fewer* rows than the
population-level analysis before 2.8.1. It now runs that analysis, whose rows are the left column's,
and `complete-search` warns; the web form disables per-sample for a sites-only index.)

**Scope of the analysis mode.** The mode toggles only the **SNP** post-analysis (`--per-sample`
re-enables the 2^k IUPAC haplotype lattice / observed-haplotype enumeration that the
population-level analysis collapses). The **indel** post-analysis is **unaffected by the mode**;
since 2.10.0 it runs in pieces over the search's threads, as the SNP one does, and its
carriers-first check skips the overlaid targets no carrier of their indel can have ("Search speed"
above). Correspondingly, the `indel_snp_cooc.tsv` companion is **byte-identical** in both modes
(§8).

### The carrier gate: a population-level row's variants against phased haplotypes

A population-level row is a window's worst case: its alignment takes, column by column, the
allele that matches the guide best, and on a genotyped panel it lists every sample that carries
any of those alleles. Two or more of them can sit on no one haplotype, so that no individual has
the sequence the row reports, and such a row, being the best-matching, ranks first. A sites-only
panel (`mega`) has no genotypes at all, and its rows are built the same way. Since 2.10.0 the
search checks each row's variant combination against phased haplotypes after it has written the
integrated results (`haplotype_prioritizer.py`), and the report ranks by the result. Detection is
unchanged: the gate adds and drops no row, and the integrated results are byte for byte those of
the search without it (`--no-prioritize-observed`).

- **Which haplotypes.** A genotyped dataset's own phased genotypes (`Dictionaries/genotypes_<vcf>/`
  for the SNPs, `indel_genotypes_<vcf>/` for the indels), by default in a population-level search. A
  sites-only dataset's rows are checked, on request (`--prioritize-observed`; the web form's check
  box), against the phased HGDP + 1000 Genomes genotypes (4,091 samples, 8,182 haplotypes on an
  autosome): the genotype oracle, which an installed variant index of that panel brings
  (`20-NRR_3_hg38+hg38_HGDP1kGP`, or an archive of 2.8.1 such as `NRG_3_hg38+hg38_HGDP1kGP`), or
  `download --what genotype-oracle` installs alone (`CRISPRME_GENOTYPE_TIER` names another folder).
  Without it the search says so, and the rows are checked against the frequency bound alone (C2,
  below). A per-sample search of genotyped datasets alone needs no gate: its rows name their cis
  carriers (beside a sites-only dataset the gate reads that dataset's rows, below). A row does not
  say which dataset it comes from, so the gate reads every phased store the search has: a variant is
  in a panel when the panel holds its POS, REF and ALT (a REF that differs is counted, and said, as
  a normalization difference). Since 2.10.1 the gate reads the store's MNV file too, where the
  store has one (§4, MNVs in the phased store): an MNV a row names is in the panel, its
  haplotypes read by their phase. With a store of 2.10.0 an MNV is in no panel, as in 2.10.0, and
  a combination that holds one is C2 (below); so it is on a chromosome whose MNV file cannot be
  read, which the gate says in a NOTE and does not stop on (§4).
- **Tiers**, for each of a row's three alignments (highest CFD, fewest mismatches + bulges,
  highest CRISPR-Bulge):
  - **A**: two or more variants that one phased haplotype of the panel carries together — on
    one slot of a phased sample, with no indel of the store on that slot that takes the
    target's bases off it, as for the per-sample rows (§4), read on the search's reference
    and the row's variants: one that changes the target's bases does, unless they are where
    they were (a repeat unit gained or lost at the target's edge), and so does one whose REF
    holds a variant's base at another position (two records of one base, whose bases cannot
    be read); one at a variant's own position, another allele of that base, takes nothing
    off (a phasing artefact). States: `one haplotype` when a single one does; `phase not
    known` when only samples whose genotypes cannot say which haplotype holds which variant
    carry them all (an unphased call, or two ALTs of one position on one slot, the PUTATIVE
    rule; an indel at a variant's own position on the slot is such an ALT, and since 2.10.1 so
    is an MNV there). This is the gate's own convention, kept from 2.10.0: the indel
    post-analysis reads a slot with an indel and an MNV at one POS without the other record,
    and lists the carrier by its phase (§4, rule (c)). The gate changes no row, so only its
    state can differ on such a slot. On a row of SNPs alone, an MNV that changes the target's
    bases takes a slot off as an indel does.

    **A also where a haplotype reaches the alignment's CFD without every variant.** The worst case
    takes the best-matching allele in every column, and some of those alleles leave the CFD the
    results report (three decimals), the alignment's mismatches and its PAM as they are: one at a
    PAM base the search's PAM leaves free, or a mismatch for a mismatch the CFD table scores alike.
    The gate scores the alignment from its aligned spacer+PAM and protospacer+PAM
    (`bulge_cfd_penalty`, as the search scores a row), takes each allele in turn back to its
    reference base, and keeps the variants that change the CFD, the alignment's mismatches, or its
    PAM — the guide's side of an alignment writes its PAM as `N`, which every base matches, so the
    PAM region is read against the search's own PAM instead (its PAM file, `pam_filter`, as the
    post-analysis gates a target's PAM): without an allele the PAM needs there is no off-target at
    the site at all. If a phased haplotype carries the variants kept, it has the row's off-target at
    the row's score, and the row is A (states `same score`, `same score, phase not known`, and `same
    score as the reference` where no variant changes the CFD), with the variants the score needs in
    the companion's `Scoring_variants` column and in the label. Were it C1 the whole site would
    leave the top views, though a named individual carries an off-target there with the row's score.
    Checked only where the gate reads the alignment's CFD: a 20-nt spacer with a 3-base 3' PAM, the
    row's own CFD where the alignment has one, every variant a SNP inside the alignment, and the
    alleles the alignment takes. A CRISPR-Bulge score is not recomputed (the model is not run
    again), and an allele the CFD never reads does change it, so this state is the CFD's to give, on
    the alignments it scores: the alignment ranked by CRISPR-Bulge score, which has no CFD column,
    is C1 where no haplotype carries its combination, and its row leaves the views ranked by that
    score. Run without the search's PAM the gate cannot read a PAM region, and takes every allele in
    one for an allele the row needs.
  - **B**: one variant. The panel, or the frequency the dataset gives it, says that some
    individual carries it, so it cannot be a combination nobody carries; that is all B says
    (call quality is another question).
  - **C1**: two or more variants, each in the panel, that none of its haplotypes carries
    together and none of which reaches the alignment's CFD without (above); or variants (one
    or more, a single one too) every phased haplotype carrying which also holds an
    indel that takes the target's bases off it, as A reads one (state `indel in the
    target`; since 2.10.1 an MNV of the store counts so too, and the state keeps its
    label). A zero means something only where
    some were expected: E, the panel haplotypes expected to carry the variants together if
    they were independent (the panel's haplotypes times the product of the variants' panel
    frequencies; linkage is not modelled), is given, and below a threshold (3 by default,
    `--gate-min-expected`; 0 turns it off) the state is `too rare to tell`. Ranked after the
    others all the same.
  - **C2**: two or more variants, one or more of them not in the panel: absence of evidence, not
    evidence of absence, as the combination may be a real haplotype of an ancestry the panel has few
    samples of. Kept in its place, but for the bound below. The safeguards' frequency bound (the
    product of the variants' frequencies at least 1e-06 and the rarest at least 0.001; a SNP's
    frequency is a dataset's registry's, an indel's that of its indel frequencies,
    `indel_af_<vcf>/`, or else the row's own, read in a sites-only dataset's first and then in the
    others' in the search's order) is given with each C2 alignment. Beside a genotyped dataset a SNP
    both list so takes the sites-only dataset's frequency, the rows the bound demotes being that
    dataset's (were the frequency the first dataset of the search to list the SNP gives, then beside
    HGDP + 1000 Genomes 5 of the 344 C2 verdicts of the README guide's NRR search population-level,
    and 5 of the 362 per sample, would be below the bound only by that panel's own frequency of a
    SNP, a singleton of its 8,182 haplotypes where the mega's `AF_max` is 0.002, as chr22:12,420,161
    C>T; the frequencies shown with the A and C1 rows of such a search come so too). On `mega` an
    indel's is its `AF_max`, and a SNP's the registry's global group: the largest of the sources'
    frequencies (`AF_max`) held as a count over the summed nominal allele numbers of the sources
    that carry the allele (round(AF_max x AN) / AN), so for a rare allele of one small source up to
    about a tenth off the VCF's `AF_max` (on the rebuilt mega's chr22, 4,761 of the 4,762 verdicts
    below are those the VCF's `AF_max` gives). **In a search of a sites-only dataset a C2 alignment
    below it is ranked after the others** (state `below the frequency bound`: demoted and labelled,
    never dropped), as a C1 one is: such a combination is one no panel can check and no person is
    expected to carry (on chr22 the rebuilt mega's top rows by CFD were 10- to 17-variant
    combinations). Elsewhere the bound is information only. With no phased panel to read (a
    sites-only dataset searched without the genotype oracle; status `bound`) the gate still runs:
    every alignment of two or more variants is C2 (`not checked against phased haplotypes (no
    panel)`), checked against the bound alone. In a per-sample search beside a genotyped dataset the
    gate reads only the rows that name no carrier (the sites-only dataset's; the others name their
    cis carriers). Measured on the rebuilt mega's chr22 (five guides -- the README guide,
    ACTGAAATCTGTAAGCAGGC, TRAC, EMX1 and VEGFA site 3 --, NRG, 4 mismatches + 1 DNA + 1 RNA bulge,
    population-level, the density guard on, no oracle: status `bound`): by each row's highest-CFD
    alignment B 4,387 and C2 4,762, 2,157 of them below the bound and ranked after the others; of
    the 100 rows that lead the five guides' CFD rankings (20 each), 67 were combinations of two or
    more variants, 61 of them below the bound, and 5 single-variant and 28 reference rows; once the
    demoted rows are ranked after the others, 25 combinations (none below the bound), 22
    single-variant and 53 reference rows. The shipped mega in the same search: C2 4,065, 1,571 below
    the bound; 40 of its top 100 below it, then none. On the rebuilt mega's chr14 (IGH; the same
    search): B 6,452 and C2 6,330, 3,235 of them below the bound; its top 100 held 70 combinations
    below the bound and hold none once they are ranked after the others (73 reference, 15
    single-variant rows and 12 combinations within the bound). The integrated results are the same
    rows either way.
- **Output.** `..._carrier_gate.tsv` beside the integrated results, one line per alignment
  that uses a variant (the row's line, the alignment, the variants, tier, state, panel, the
  haplotypes that carry them together and their samples, E, the frequency product and
  rarest frequency, and the label), and `.carrier_gate.json` (how the gate ran, its panels
  with their samples by superpopulation, and its tiers by each row's highest-CFD alignment).
  A gate that fails leaves the completed search as it is (issue #143): the search says so on
  stderr and in its log, removes what the gate wrote of its table, and leaves a
  `.carrier_gate.json` whose status is `failed`, so that the report's **Carrier gate** row
  says the gate failed and shows the rows unchecked.
- **Report.** A C1 row is ranked after every other row in the views ranked by the score of
  the alignment that is C1. A row whose highest-CFD alignment is C1 leaves the top-1000 by
  CFD, panels (a) and (b) of Section 2, the validation panel's CFD thresholds and the risk
  card's CFD bands, and is listed in a table of its own after the top-1000, by CFD, with all
  of them in `unobserved_worst_case.tsv`; a row whose highest CRISPR-Bulge alignment is C1
  leaves the top-1000 by CRISPR-Bulge score, panels (c) and (d), the panel's CRISPR-Bulge
  thresholds and the card's CRISPR-Bulge bands. The two alignments of a row need not be the
  same one, so a row of the demoted table can keep its place in the views ranked by
  CRISPR-Bulge score, and the other way round. The summary matrix, the validation panel's
  totals (its off-targets, perfect matches and variant-created off-targets, beside a row
  that counts the C1 rows), `run_manifest.json` and the population plot count every row. A
  demoted site can still have a real off-target there with fewer of the variants and a lower
  score, which a `--per-sample` search of a genotyped panel reports as its own row. The
  `Observed` column of a row the gate checked gives its tier's factual label (`together on N
  of H <panel> haplotypes`, `the same CFD on N of H <panel> haplotypes, which carry
  <variants>`, `not together on any of H <panel> haplotypes (expected E)`, `not checked: K
  of N variants not in <panel>`), with no "chimera" word; a row of one variant reads its
  carriers as before, unless every haplotype carrying it has an indel in the target, when it
  reads that label (`all N <panel> haplotypes carrying it have an indel in the target`) and
  is demoted with the others. The inputs card has a **Carrier gate** row:
  the panels, the counts by tier, and the panel's samples by superpopulation (on HGDP +
  1000 Genomes: AFR 986, AMR 549, CSA 782, EAS 816, EUR 771, MID 157, OCE 30), as a
  haplotype found only in an ancestry with few samples there can be missing from it. The
  carriers it names are the panel's individuals, not the patient's.

---

## 6. Functional annotation of off-targets

Each reported off-target is annotated with its genomic context by intersecting
its coordinates with a 4-column BED (`chrom  start  end  label`), where the label
is suffixed by its source. `resultIntegrator.py` buckets labels by suffix into
dedicated columns; CRISPRme+ ships an updated annotation set (ENCODE **SCREEN
v4**) and adds cancer-gene columns — **IntOGen** (CC0) cancer-driver genes on by
default and a licence-gated **COSMIC** Cancer Gene Census column:

- **GENCODE** — gene-model context (`exon`, `CDS`, `UTR`, `transcript`,
  `start_codon`/`stop_codon`; `intergenic` otherwise), plus nearest-gene name
  and distance. The `Gene_region` column records where the off-target sits
  relative to the nearest protein-coding gene — `CDS`, `5'UTR`, `3'UTR`,
  `exon`, `intron`, or `intergenic` — coherent with `Gene_distance_kb`
  (`intergenic` iff the distance is > 0). `Gene_region` is present in the
  curated report table, all download TSVs, and the raw `integrated_results.tsv`.
- **DHS** — DNase I hypersensitive (open-chromatin) sites, labeled by tissue /
  organ system.
- **ENCODE SCREEN v4 cCREs** — candidate cis-regulatory elements: promoter-like
  (`PLS`), proximal / distal enhancer-like (`pELS` / `dELS`), and
  chromatin-accessible / TF classes (`CA-CTCF`, `CA-H3K4me3`, `CA-TF`, `CA`,
  `TF`).
- **IntOGen (cancer driver genes)** — whether the off-target falls in a gene
  reported as a cancer **driver** by IntOGen (Integrative OncoGenomics), a
  compendium of computationally-identified drivers across tumour cohorts. This is
  the **default** cancer-gene flag (`Annotation_INTOGEN`): IntOGen's current release
  is **CC0** (public domain), so it is licence-free for any use — the open complement
  to the licence-gated COSMIC.
- **COSMIC (Cancer Gene Census)** — whether the off-target falls in a curated
  cancer gene, tagged by confidence **tier** (Tier 1: extensive curated causal
  evidence; Tier 2: strong but less-curated) and documented **role**
  (`oncogene`, `TSG`/tumor-suppressor, `fusion`). This flag is particularly
  relevant for therapeutic and pre-IND assessment, where an off-target in a
  known cancer gene warrants scrutiny. Unlike IntOGen it is **licence-gated** (below).

**Cancer-gene annotations: IntOGen by default, COSMIC by licence.** CRISPRme+ ships two
cancer-gene flags with different licences and defaults:

| Flag | Source / licence | Default | Report column |
|---|---|---|---|
| **IntOGen** | Integrative OncoGenomics driver compendium; **CC0** (public domain), legally clean for academic and commercial use | **default-ON** (`intogen_drivers.hg38.bed.gz`, built by `seq_script/build_intogen_annotation.py` mapping the CC0 driver symbols to GENCODE gene spans) | `Annotation_INTOGEN` |
| **COSMIC** | Cancer Gene Census (Genome Research Ltd / Wellcome Sanger); free for academic / non-commercial research, **commercial use requires a licence** ([terms](https://www.cosmickb.org/terms/)) | **default-stripped** — the built-in bundle bakes COSMIC into a single BED, so CRISPRme+ strips its rows from the active annotation and no values appear in the output | `Annotation_COSMIC` |

**Opt-in mechanic.** The user enables COSMIC **once** — a Settings checkbox on the web
(with a link to the terms) or `crisprme.py cosmic-license enable` on the CLI (both persist to
`Annotations/.cosmic_license.json`; the CLI `enable` requires an explicit confirmation).
Toggling it changes the active-annotation cache signature, so the next search rebuilds the
annotation with or without COSMIC accordingly.

Annotations are managed as an enable/disable set and applied automatically to
every search; the shareable report includes a plain-language legend for every
annotation value.

---

## 7. Shareable off-target assessment report

CRISPRme+ auto-generates a **self-contained HTML report** at the end of every
search (`generate_report.py`), bundled as a ZIP with the underlying tables. The
report is designed to be opened by a non-specialist (e.g. a reviewer or
collaborator) with no software beyond a web browser: plots are inlined as base64
PNGs, the table and styles are inline, and there are no external references.

It contains: a run summary and a mismatch × bulge count matrix; a graphical
report of reference vs. variant off-target scores (CFD and CRISPR-Bulge, under
multiple rankings); a reference-vs-population origin breakdown; a **recommended
validation panel** (a hybrid worst-case top-N shortlist selected by combining
CFD, CRISPR-Bulge, edit-distance, and pure-bulge floors, with the selection logic
stated explicitly); per-threshold **downloads** sharing one curated, spreadsheet-ready
column schema; a scrollable **top-1000** table with the functional annotations;
and the annotation legend of Section 6. Allele frequencies can be omitted
(`--no-maf`) for runs where they are not yet finalized, so the site set and
scores can be shared without misleading frequency values.

**How a CRISPR-Bulge score is shown, and both alignments of a site.** The curated schema
(the in-report table and every download share it) is written for a reader who has to act on
it, which for this score family means two things. *Precision:* a CRISPR-Bulge cell carries
**6 significant digits** — `0.00019`, `2.35e-39`, `0` for a true zero, `-` for a row the
model did not score — the same `"{:.6g}"` text the post-analyses already write into the
search's own tables. Fixed decimals cannot work here: the sensitive operating point is
`1.9e-4` (§3.5 of `docs/offtarget_risk_summary_METHODS.md`; `PostProcess/cb_operating_point.py`
is the single source of both the threshold and this text, so the two cannot drift), 4
decimals print the same `0.0002` on either side of it, and a whole genome-wide run reads
`0.0000`. CFD is PRINTED to 4 decimals: it is calibrated, uses the whole 0–1 range, and its own
thresholds (0.05 / 0.2 / 0.5) are far from any display floor. The fourth place is
padding, not precision — the search writes CFD at `"{:.3f}"`
(`new_simple_analysis.py`), so on a real genome-wide run **0 of the top-1000 rows have a
non-zero fourth decimal**. The width is kept for column alignment; do not read the
fourth place as information. *Both alignments:* the curated
tables carry `Aligned_spacer+PAM`, `Aligned_protospacer+PAM_REF` and
`Aligned_protospacer+PAM` (the variant sequence, the reference one on a row no variant
creates) as three adjacent columns, so the site reads as an alignment and the base a variant
changes — the base a validation assay must be designed around — is visible without going
back to the raw table. A variant-created site with no reference alignment shows `-` there; a
run with no variant off-target at all drops the `_REF` column rather than repeat the other
one on every row, as it drops `Observed`. For the same reason the **CRISPR-Bulge score
panels use a log10 y-axis** (CFD's stay linear 0–1), with the operating point drawn on it as
a labelled line: on a linear 0–1 axis every point of a genome-wide run lies on the bottom
rule. A log axis cannot show 0 and the model's float32 output underflows to exactly 0 for a
few percent of the rows of such a run, so those sites are clipped onto a floor one decade
below the smallest non-zero score, inside a shaded band the legend and the caption name as
"0" — they are shown as zeros, never dropped in silence. A panel's **legends are drawn in a
row below the axes**, never over the points: on the log axis the well-scoring sites are
pressed into the top of the panel, which is where an in-plot legend sits. **None of this
changes the search's result tables**: it is display, applied to the report's own tables and
panels.

The report and all of its tables are built from the **best alignment per locus**
(`bestMerge`). The exhaustive **alternative-alignments** file
(`..._all_results_with_alternative_alignments.tsv`, the non-best alignments at each
locus) is a separate, optional artifact whose size grows combinatorially with the
edit budget; it is emitted by mode — **off** for a population-level analysis, **on**
for a per-sample one (the default on a phased genotyped index, or forced with
`--per-sample`) — with `--alt-alignments` / `--no-alt-alignments` to force either way.
(`assembly-search` reconciles its two haplotypes from each per-haplotype
`integrated_results.tsv` alone, so it does not require this file.)
Suppressing it does not change the report or any reported number.

A guide with **more than one perfect genomic match** (0 mismatch, 0 bulge) has no
a-priori on-target — each is an equally-efficient candidate cut site, and a
perfect-match *off*-target is the highest-risk class. Every 0-mismatch site is
therefore forced to the top of the validation panel (never truncated), flagged in
a `Perfect_match` column, and called out in a prominent warning banner (red when
there are several, listing the sites; amber "presumed on-target" when there is
exactly one) — in both the report and the interactive web results page.

An **`Observed`** column records whether each off-target is supported by at least
one real individual:

| Value | Meaning | When shown |
|---|---|---|
| `reference` | present in the reference genome | always → carried by essentially every individual |
| `N carrier(s)` | named carriers | genotyped panel only |
| `observed` | a single AF>0 variant, carried by ≥1 individual even where the carriers can't be named | any panel |
| `putative` | a multi-variant combination whose cis co-occurrence can't be confirmed | any panel |

On a genotyped index the carrier roster is
populated in both analysis modes; under `--per-sample` it is pruned to the **exact
cis carriers**, so `putative` cleanly marks reconstructions that no one actually
carries — separating genuine haplotypes from worst-case combinations. In a
population-level analysis a multi-variant SNP roster is the union of each variant's
carriers; where the carrier gate ran (§5) the cell gives the row's tier instead (`together
on N of H <panel> haplotypes`, `the same CFD on N of H <panel> haplotypes, which carry
<variants>`, `not together on any of H <panel> haplotypes (expected E)`,
`not checked: K of N variants not in <panel>`), and without it the cell reads `N carriers
(>=1 of K vars, poss. chimera)`. A row of one variant reads its carriers either way, unless
the gate found that every haplotype carrying it has an indel that takes the target's bases
off it (`all N <panel> haplotypes carrying it have an indel in the target`, C1); an indel
(or MNV) row's
roster is resolved per carrier in both modes (§4), so it reads `N carrier(s)`: CONFIRMED
where each carrier is placed on its phased haplotype, PUTATIVE where the phase is unknown
(an unphased call, an MNV). On an install without SNP genotypes (`download --what index
--no-genotypes`, §4), a row an indel and a SNP make together lists every carrier of the
indel, with or without the SNP; its phase is in `indel_snp_cooc.tsv`.

The
recommended validation panel uses this to **prioritize observed sites** among
equally-severe candidates: `Observed` enters the ordering only as the first
tie-break *after* worst-case severity, so a strictly-worse (higher-severity)
reconstructed site is never displaced and worst-case coverage is preserved, while
genuine real-carrier haplotypes of equal severity float to the top of the
shortlist. On a sites-only panel (e.g. the mega index) there is no per-sample
roster, so the `N carrier(s)` value never appears and the panel tie-break has no
effect (every site is `observed` or `putative`); the column itself is still shown.
It is dropped only for a reference-only run with no variant off-targets.

The report ZIP places `report.html` at the top level with all data files under a
`data/` subfolder, and its *Variants included* line states the genotyped panel
size and the number of SNPs and indels searched. These database counts are read
from a build-time `Dictionaries/registry_<vcf>/variant_count.json` sidecar
(`n_records` SNPs + `n_indels`) written when the dict-less index is built, so the
report needs no VCF access at report time (e.g. the earlier 1000 Genomes + HGDP
merge recorded 106,664,924 SNPs). Reported SNP allele frequencies are AC/AN over the
genotyped panel (on an index without the dict-less tiers, the `AF` of the classic per-sample
dictionaries, §3, as the report of a search there says), and an indel's is the `AF` of the
index's indel log; `add-variants` copied both from the VCF's `INFO/AF` (§3), and §8 gives
when they hold none. A variant whose allele frequency is 0 or missing (e.g. an allele that
no individual of the panel carries) has no frequency: `integrated_results.tsv` lists it as
`NA`, and the report leaves it out of a row's `AF`, the lowest frequency of the row's
variants, which is blank when no variant of the row has one. No floor is applied: a
frequency below 1×10⁻⁵ is reported as it is, and the plots, whose log scale is the site's
rank, use a frequency only to size the points. For an **aggregate (sites-only) panel** (e.g.
the all-source mega index, §2), only allele frequencies exist — there are no per-individual
genotypes — so no carrier or homozygote count is estimated: the registry holds 0 for both
(§2), which the population-summary companion (`*.population_summary.tsv`, kept with
`--keep-intermediates`) gives as **NA**, and a per-dataset **`indel_af.tsv`** companion
carries indel allele frequencies by source alongside the SNP+indel co-occurrence table.

### 7.1 Flanking sequences for validation (`extract-flanks`)

A shortlist says where each off-target is; validating one in the lab needs the **sequence
around it**. For a site in a variant region that is not one sequence, and the haplotype
that carries the variant making the off-target is usually not the reference one, so
designing oligos from the reference alone can target the wrong locus.

`crisprme.py extract-flanks` writes, per input row of a results table (the report's top-N
download or an `integrated_results.tsv`): the **reference** flank, and one flank per
**distinct observed haplotype**, deduplicated by sequence, each with the samples (and the
haplotype side, where the VCF is phased) that carry it — the `--max-haplotypes` most
carried of them, **10 by default**, every one at `--max-haplotypes 0`, with
`n_haplotypes` always the row's true total (§ 7.1). A site with no variant in its
window, or whose haplotypes all read alike, gives one entry.

**How a haplotype is written.** The reference with every ALT allele the sample's genotype
puts on that slot, each in place of its REF bases, as VCF 4.x defines it — by
`scripts/variant_haplotypes.py`, the same reconstruction `scripts/check_indel_rows.py`
(the independent real-data check of the indel path) is built on, so the release gate's
notion of a haplotype and the user's validation sequence cannot drift apart. Only records
whose `FILTER` is `PASS` or `.` are written by default, as CRISPRitz's enricher reads them
and therefore as the search modelled them, so the emitted protospacer matches the row's
own alignment; records outside them are **counted in the notes**, never silently dropped
(`filtered-records-in-window:N`). `--include-filtered` writes them into the sequence, and
then says so twice: the note becomes `filtered-records-written:N` and each such record
carries its `FILTER` in the `variants` column (`chr8_127736240_A_AT|LowQual`), so no base
of a low-quality call is in an ordered oligo without a mark on it.

**The window: anchored, parametric, and read in the guide's orientation.** A window is
the target plus a padding at each of its two ends, and each padding is named for what it
sits beside: `--upstream N` beyond the **protospacer's** outer end (default 3) and
`--downstream M` beyond the **PAM's** outer end (default 6) — for a 20-nt spacer with a
3-nt PAM, a **32-mer**, with the protospacer+PAM at offset 3. The anchored form is the
default because it is the general one (its meaning does not depend on the target's
length, while a symmetric window is only the case where the two paddings are equal) and
because an oligo read straight off the site has no primer slack to absorb a padding
error; `--window W` is the symmetric form and *is* `--upstream W --downstream W` (200 is
a 423 bp interval for a 23 bp target: a 250–300 bp NGS amplicon with room for primers
50–150 bp from the cut, and the short end of a Sanger/TIDE amplicon). A `--preset` names
a set of these flags, from a config file rather than from code, so another assay's
geometry needs no change to CRISPRme.

Which **genomic** side each padding lands on is worked out per row from the row's strand
and from which end of the target the PAM is: on a minus-strand row the genomic order
reverses, and on a **5′ PAM** (Cas12a, PAM then protospacer) the target's two ends swap,
so the same two numbers land on the opposite genomic sides from the 3′ case. The PAM's
side is read from the run's own records — the PAM file its `--pam` names, whose signed
length carries the side, else the `Pam` of its `Params.txt` with the side read off the
table's `Aligned_spacer+PAM` run of `N`s — never assumed; where neither answers and the
two paddings differ, the command refuses rather than guess SpCas9 (a symmetric window
does not need the answer).

The window is cut on the **reference** — the same genomic interval for every haplotype of
a site, so the entries line up and the table can print one interval. An indel inside the
window makes one haplotype's flank longer or shorter than another's, which is what that
genome holds; the `flank_len` column gives it. Near a contig end the window is truncated
and the entry says so.

**Bulges: the one assumption a fixed-length oligo makes, made explicit.** A 32-mer
assumes protospacer+PAM is 23 bases of genome. That holds for a mismatch-only site but
not where the alignment carries a bulge: a **DNA** bulge is a genomic base with no
partner in the guide (the footprint is one base **longer** per bulge) and an **RNA**
bulge a guide base with no genomic partner (one base **shorter**). Bulge-carrying sites
are the class CRISPR-Bulge under-detects (§3.5), so they are over-represented in anything
filled in from a sensitive threshold, and a silently wrong length there would be a
systematically wrong oligo on exactly those sites. The default (`--length-policy
anchored`) keeps the paddings and lets the total vary, which keeps the sequence
genomically true; `--length-policy fixed-total` holds the reference interval at
`upstream + spacer+PAM + downstream` and takes the difference out of the padding (beyond
the PAM first, never below zero). Either way the row states its own geometry —
`flank_len`, `target_span_ref`, `nominal_target_len`, `bulge_type`, `pad_upstream` /
`pad_downstream` as applied — and carries the note
`target-span-not-nominal:<span>/<nominal>` where the two differ.

**Marking the target.** Each entry gives the offset and the length of the protospacer+PAM
inside its own flank, and whether that haplotype actually **reads** the row's
protospacer. On a carrier of an insertion inside the target, the offset is the exact
place its bases start; on a haplotype that does not hold the row's variant, the target's
reference span is mapped through that haplotype's own coordinates, so an indel that
shifts the site reads as a shifted offset rather than as a miscount. A flank is written
as the **guide** reads it by default — the protospacer 5′→3′, so the sequence is the
oligo — or on the reference's plus strand under `--orientation genome`; which it was is
on every line (`orientation`, `emitted_strand`), the coordinates are genomic either way,
and `protospacer_on_strand` always gives the target read on the row's own strand.

**What it refuses to guess.** A sample whose call in the window is unphased and
heterozygous, has a missing allele, or has fewer copies than another of its calls has no
known slot — which of its alleles share a haplotype is not in the VCF — and a slot whose
records' REF spans meet describes those bases twice, so the VCF gives it no sequence.
Either way the sample (or the one copy at fault) is listed under `unresolved` with the
reason and the records, and no haplotype is written for it. Two genotyped VCFs that cover
one chromosome and name a sample in common are refused outright. An input the run's
records name but that is not there is raised **by name**, with what to pass instead. The
reference entry of a row says which of four things it is: the sequence every sample
without a variant here carries (a genotyped VCF covers this contig),
`no-vcf-covers-this-contig` (VCFs were read, none holds this contig — chrY, `_alt`,
`_random`, `chrUn` under a typical autosome+chrX panel), `reference-only` (no VCF was
read at all), or `no-genotyped-vcf-for-this-contig` (a sites-only dataset). The sequence
is the same; only the first is a statement about the panel's samples.

**"Observed haplotype": two rules, deliberately.** CRISPRme's own enumerator
(`PostProcess/observed_haplotypes.py`, behind the report's `Observed` column) is
sensitivity-first: an unphased individual is never dropped — its whole alt collection in
the window becomes ONE *putative* variant set, so no risk is missed. `extract-flanks` is
sequence-first: it emits the bases a user will order oligos against, and for that
individual the VCF does not say which alleles share a copy, so no sequence is written and
the sample is listed under `unresolved`. On a phased panel the two agree (0 unphased
unresolved rows in a 1,000-row HGDP+1000G shortlist); on an unphased one the report's
carrier list for a site and the flank TSV's will differ, by this rule.

**Output, three ways of reading one computation.** A FASTA (one record per sequence,
whose names never carry a sample identity) and a TSV index joining back to the input by
its line number and, where the table has one, its rank; and, with `--annotate-table`,
the **input table itself** written back out with the reference sequence, the primary ALT
sequence and the count of distinct ALT sequences as columns, so a results table becomes
an oligo order without a join. The order is deterministic: rows in input order, the
reference entry first, then the haplotypes that hold the off-target, then by carrier
count and sequence. `--filter` chooses which rows are done at all, as an expression over
the table's own columns, with the CRISPR-Bulge sensitive operating point (§3.5)
available by name rather than copied as a number.

**Three places where a wrong answer would look exactly like a right one, and what
prevents each.** (i) *The join.* Every output is keyed on the input's own data line
number, so the reader and the `--annotate-table` writer must count lines identically: the
table is parsed as plain tab-separated text, one row per **physical line**, with no
quoting convention (a double quote in a cell is a double quote), and the writer refuses
to produce a table at all if its count of the data lines ever differs from the reader's.
A sequence written on the neighbouring row carries the right number of columns and a
plausible value in each. (ii) *A haplotype that deletes the whole window.* It holds no
bases between the flank's two coordinates — real at a 32-mer, absent at 200 bp, because a
423 bp window does not fit inside those deletions — so the entry keeps its line
(`flank_len 0`, its carriers, the note `window-deleted-on-this-haplotype`) but writes no
FASTA record and takes a placeholder in the `--alt-list` cell: an empty record or an
empty element silently renumbers every sequence after it for a reader pairing them by
position. (iii) *A cell that is both a value and a marker.* `-` is "not measured" in a
CFD or CRISPR-Bulge column and is the **value** of `Strand`, of an intergenic
`Gene_region`, of a `PAM_creation` that did not happen; nothing in the file says which,
so the expression decides — a cell read as a number is missing where it holds `NA`, `-`,
`.` or nothing (and the rows are counted), while a cell compared with a string is its own
text. `Strand == "-"` therefore selects the minus-strand rows rather than reporting them
as unmeasured, and a threshold on a score column still skips the rows nobody measured.

**How many distinct ALT sequences a site has depends on the window, strongly, so every
such figure must be labelled with the window it belongs to.** On the 1,000-site
shortlist of one genome-wide HGDP + 1000 Genomes run (4,091 samples):

| window | sites with ≥1 ALT sequence | with ≥2 | ALT sequences per site (median / mean / max) | sequences written |
|---|---|---|---|---|
| `--window 200` (423 bp) | 940 / 1000 | 939 / 1000 | 22 / 27.5 / 4,263 | 10,354 |
| `--upstream 3 --downstream 6` (32-mer) | 803 / 1000 | 546 / 1000 | 2 / 3.0 / 837 | 3,069 |

A short window spans far fewer variants, so it collapses many distinct 400 bp haplotypes
onto one 32-mer — but it does not make the multi-sequence case rare: **more than half**
the sites of that shortlist still have more than one distinct ALT 32-mer. A validation
plan that assumes one ALT sequence per site is therefore wrong on about half of them, at
either window. `--max-haplotypes` (default 10) writes the most useful and the notes count
the rest, while `n_haplotypes` (and the column mode's `flank_alt_count`) always gives the
true total.

### 7.2 From a shortlist to an orderable panel

`extract-flanks` answers "what is the sequence here". Deciding **which sites to test, in
whom, and with what** needs five more answers, and until 2.10.2 each lived in its own
artifact under its own key: how risky this haplotype is (per alignment axis), whether its
variants are real in a named person (the carrier columns), whether the combination was
seen in *cis* (the phase companion), what the sequence is (the flanking files), and what
the locus is (the annotation table). A reader had to join six files on six keys, and
several of them are not discoverable from the report at all.

Three products close that, and each is a **companion file**, never an added column: both
scorers address the finalized results row by **negative index** (`t[-2]`, `target[-3]`),
so a trailing column silently corrupts every variant row's score. That constraint, not
style, is why none of this is in `integrated_results.tsv`.

**A score on every haplotype — `scripts/haplotype_scores.py`.** One row per *site ×
haplotype × alignment frame*, each carrying its score and a **never-blank**
`score_status`: where a number is absent the row says why (the model declined, the run's
PAM/guide shape leaves `do_scores` false, the axis carries no such score) rather than
leaving a cell empty, which reads as zero. It takes each score **only from the axis that
named the haplotype** — the integrated projections carry CFD on the CFD axis and
CRISPR-Bulge on the CB axis, with no cross-axis score — so promising both would be
inventing a number.

Its sources are a **union**, and that is load-bearing. The run's alt-alignments dump is
by definition *the non-best alignments per locus cluster* (§ 7), and the
`observed_haplotypes_raw` sidecar is a row filter over that same dump. Reading only those
— as the first implementation did — misses every site whose single alignment is its best
one: measured on a 4/1/1 SpCas9 NRR run over HGDP+1kGP (4,091 samples), **65,283 of
79,026 ALT-origin sites, 83%**, dominated by rows flagged `Not_found_in_REF` — the
off-targets that exist *only* on a variant haplotype, which is the class the whole method
exists to find. The gap was invisible because a site absent from the source produces **no
row**, and a row that was never written has no status column to carry a reason.
`integrated_results.tsv` holds the best alignments in the same per-block schema and is
read alongside the dump; observations are deduplicated across the two, and the duplicate
count is reported, because they are complements by construction and a non-zero count
would mean that assumption had broken.

`scripts/check_haplotype_scores.py --tsv <file>` re-asserts the companion's invariants on
a written file, as a standing gate rather than a one-time test.

It is written without being asked for: the whole-run file goes beside the results. The
report does **not** bundle it — it builds a copy scoped to its top-1000 sites and folds
that INTO `observed_haplotypes.tsv`, so the report carries ONE per-haplotype file rather
than two of the same rows under different names. The scoping is a size decision: the
whole-run file is 627 MB on the run above, against a ~5 MB report.

**Why not the observed-haplotypes companion.** `observed_haplotypes.tsv` (§ 4) already
carries both scores per haplotype with carriers, allele frequency and phase, and the
report links it from the `Observed` column of every top-1000 row. Since 2.10.2 it holds
**every** observed haplotype of the sites the report shows, including the sites that
have only one — that gate used to drop 471 of 646 sites on a real run. It is scoped to
the sites of the report's two top-1000 tables (the CFD-ranked and the
CRISPR-Bulge-ranked one; until 2.10.2 it was the CFD one alone, which left 344 of the
CRISPR-Bulge table's 440 variant sites with an `Observed` link and no haplotypes behind
it), where the scored companion covers the whole run: **130,034** sites on the same
search. The two are complementary
and should be read that way — the companion is the *deep* view of the report's own
sites, every observed haplotype of each; the scored file the *broad* view of every ALT
haplotype run-wide, each with a never-blank
reason where it carries no number. Neither is a substitute for the other, and "give me
every ALT above a threshold" can only be asked of the second.

**Who can actually be ordered — `scripts/carrier_roster.py`.** One row per *carrying
individual*, for the haplotypes that **bear** the target. That filter is the point: on a
delivered flanking file only 235 of 1,258 haplotype rows bear their target, and **54% of
carrier entries sit on rows that do not** — those people carry the *sequence*, not the
*risk*, and listing them as carriers of an off-target would be wrong. Zygosity is
**reported, never ranked or filtered**: a heterozygous carrier is as usable as a
homozygous one, since allele-specific quantification handles it. Every count is quoted
against the **panel size**, which is not `extract-flanks`'s per-window `n_samples`; both
are written, in their own columns, so neither can be mistaken for the other.

**Everything a site needs, in one file — `scripts/validation_panel.py`.** One row per
*site × haplotype* — the unit actually tested. Not per individual (the roster is tens of
thousands of rows for a few hundred testable things) and not per molecule. It **composes
and never recomputes**: every number is carried from the tool that owns it, so the panel
cannot disagree with the companion it came from.

Three kinds of absence are distinguished and **none of them is blank**: an input not
supplied, an input supplied that holds no matching row, and a reference flank, which
carries no variants for a variant-keyed table to match and so is not a failed join at
all. A `suggested_assay` column states what each row is **eligible** for — amplicon
sequencing on a carrier line where one can be bought, a stand-in synthesised assay
otherwise — and never which assay to run, which turns on budget and on whether the edit
is being made in that very line.

Most unjoined rows are **expected**: `extract-flanks` enumerates every haplotype observed
at a site, while the scored companion holds the ones the search scored, so a haplotype
whose variants put it outside the search budget is simply not an off-target. On the run
above, of 201 unjoined rows carrying variants, **142 (71%) hold variants the search never
reports anywhere**. That is the most useful thing the file can say about them.

**Reading genotypes without the VCFs.** The documented install fetches a prebuilt index,
which brings the Dictionaries bundle, the Tier-1 phased genotype store and the phased
indel store, and offers the raw VCFs only as the *other* way to satisfy the dataset gate.
`extract-flanks` therefore reads genotypes from those stores when the dataset's VCFs are
not on disk, and the whole chain above runs on what the download gives you. Verified
against the VCFs the stores were built from, on the 4,091-sample panel: the emitted FASTA
**byte-identical**, and every column of the TSV identical but `notes`. Both stores are
read, because Tier-1 holds single-base REF and ALT by construction and reading it alone
would drop every indel — and an indel is what moves a target span. The stores keep no
`FILTER` column, so a window's non-PASS records are reported as **unknown** rather than as
an empty list (an empty list would mean "there are none"), and `--include-filtered` is
refused against a store rather than quietly writing a PASS-only sequence under a flag
that promises the opposite.

**A SCORE IS NOT A CARRIER.** `extract-flanks` enumerates the observed haplotypes at a
site, and a site can be reported — correctly, with a real alignment and a real score —
over a haplotype **nobody has**. On the measured run, `chr14:105863456` scores 0.0032
over an alignment needing 18 variants, all inside the protospacer: the sequence
reconstructs from hg38 + those 18 base for base, and of the **723 observed ALT haplotypes**
there, **none** carries the combination; the closest carries **5 of 18**, in one person.
The variant-aware search assembles it from a genome coding each position's ALT
independently, which is sound for finding candidates and silent about cis. Only the
per-haplotype enumeration distinguishes "this alignment scores well" from "someone has
this sequence". A stand-in assay may legitimately test such a target — it synthesises
what it tests — but that is a different claim from an off-target observed in people, and
the pool builder declines to emit it rather than conflate them.

**The stand-in pool, and two rules it took a second design to get right.** From 2.10.3
`scripts/oligo_library.py` turns the flanks into an orderable pool, and
`scripts/oligo_library_check.py` reads a pool back and checks it against the assay's spec
— either this tool's output or a vendor order, so a pool from another tool can be audited
too. Both rules below were found by comparing a pool this project built against one an
independent group designed from the same candidate list: the checker scored the other
pool 18/18 and ours 18/21, and all three failures were real. (Those two totals were not
like for like, which is a trap the totals invite: a vendor order carries no CRISPRme
columns, so the checks that need this tool's TSV -- D8, D10, T1, and the fallbacks of D9
and T2 -- cannot run on it, and its denominator is smaller for that reason alone. The set
has since grown; what matters is that a total is only comparable against another of the
same shape.)

*A reference counterpart is judged on the REFERENCE score, not on whether it spells the
variant's protospacer.* `extract-flanks`' `target_found` asks whether a sequence spells
the row's **displayed** protospacer; at a site where the variant *creates or improves* the
match the reference legitimately spells something else — which is the very fact the
counterpart exists to measure. Judging a reference row by that flag discarded **81 of 186**
reference sequences on a measured run, among them a site **one mismatch** from the guide
carried by 27 samples, and it made `--ref-scores` a no-op. The rule the assay states is
"a reference counterpart only where the reference version is itself nominated above the
threshold", and that is a different number — the `CRISPR_BULGE_score_REF_(highest_CRISPR_BULGE)`
column (or `CRISPR-Bulge_ref`; those are the two `--ref-scores` accepts), not the
headline one, which is `max(ALT, REF)` and would pass a site on its variant alignment (§8).
Pass the run's **whole** `integrated_results.tsv`: a table holding only the sites that
already clear the gate makes the gate agree with itself, and the build then reports the
others as `reference-no-ref-score` — "this table does not mention the site" — rather than
the truth, `reference-below-<threshold>`. A table that matches **no** site at all is
refused outright, because the pool that results has no internal control anywhere and is
indistinguishable from one whose references genuinely all scored low.

*A barcode is generated in isolation and ordered in context.* It sits between the target
and a constant handle, so a homopolymer run or a restriction site that forms **across**
either junction is the barcode's to avoid, and a different barcode removes it. Checking
the barcode alone left that delivered pool with **91** over-long runs at its junctions and
one BsmBI site — the only restriction site in the whole pool. (Rebuilding the same inputs
with the pre-fix tool reproduces the class, not the exact count: 97 runs over 85 of its
224 members, and the same single BsmBI site.) A site that touches no
barcode base is a different matter: one wholly inside the integrant is the genome's, and
one spanning the integrant and a constant handle is equally beyond reach, so both are
reported rather than refused. The corollary matters for
what a tool tells a human: a site is the *genome's*, and undesignable, only when it lies
**wholly inside** the integrant; one that straddles a junction is the design's.

*The window is part of the design, and the two ends must agree.* A nuclease oligo needs
only the context to read the cut -- 3 nt beyond the protospacer, 6 beyond the PAM, the
32-mer of Lin et al. A **prime-editing** one must also hold what the pegRNA's reverse
transcriptase template copies, which reaches further 3': 13 nt beyond the PAM for a 10 nt
RTT homology arm plus 3 spare, a 39-mer (van Bauer, 2026-12-29). Each end is a named
preset -- `extract-flanks --preset oligo|prime-editing`, `oligo_library --preset
absolve-seq|absolve-seq-pe` -- and they are **paired**: the flanks file records the window
it was cut at, and the builder refuses a length that window cannot have produced. The
failure it prevents is silent and total, because when every member is short by the same
amount no mixed-length warning fires. **The arm length is a property of the pegRNA, not of
the site**, so 39 is one panel's number and not a universal one.

*A barcode follows the molecule, not the sequence.* Re-cutting a panel at a different
window changes every aligned integrant, so a ledger keyed on the sequence matches nothing
and re-barcodes everything -- orphaning the reads the earlier order produced. The ledger
is therefore keyed on the **site and its variant set**, which a window change does not
alter, with the sequence tried first as the stronger claim. Not the candidate's name: a
wider window can split one haplotype into two and renumber them, moving the name where
the molecule did not. Measured on the SBDSP1 panel re-cut from 32 to 39 nt: 236 members
became **275** (28 sites resolved into more haplotypes, 4 appeared at sites the earlier
pool did not reach, none was lost), and **234 kept the barcode they were ordered under**
-- 225 matched on their site, 9 on their sequence, and not one shared molecule moved. The
site key needs coordinates, so it works only from this tool's own TSV; a vendor
`Name,Sequence` order has none, and none is invented from it.

Barcodes are a deterministic function of each candidate's identity, so two pools designed
independently give the same molecule two different barcodes: measured on a real pair, 174
integrants were in both pools and **none** shared a barcode, the closest cross-pool pair
being Hamming 3 against a spec of 5 — neither mixable nor demultiplexable against one map.
`--reserve-barcodes` reads a pool already ordered, keeps a returning molecule's barcode and
holds every new one at the required distance from all of them.

**What is written, and when.**

| file | written by | when |
| --- | --- | --- |
| `<prefix>.tsv`, `<prefix>.fa` | `extract-flanks` | on request |
| `<job>_haplotype_scores.tsv` | the pipeline (`scripts/haplotype_scores.py`) | **every run**; `CRISPRME_SKIP_HAPLOTYPE_SCORES=1` to skip |
| carrier roster `.tsv` | `scripts/carrier_roster.py` | on request |
| validation panel `.tsv` | `scripts/validation_panel.py` | on request |
| oligo library `.tsv` | `scripts/oligo_library.py` | on request |
| conformance report | `scripts/oligo_library_check.py` | on request, on any pool |
| `<out>.phase_confirmation.tsv` | the scan | per chromosome, on a genotype-tier run |
| `<out>.carrier_zygosity.tsv` | the scan | only where the dict-less observed-haplotype path runs **and** a haplotype is phase-CONFIRMED; a `--per-sample` search that does not take that path writes none |

A search's output directory otherwise gains **no new file** in 2.10.2. What changes inside
one is the observed-haplotypes companion's `Phase` column, which previously read `NA` on
every row and now carries the scan's own CONFIRMED/PUTATIVE verdict — and since that file
is bundled into the shareable report (§ 7), the change is visible there.


## 8. Off-target scoring, assumptions and limitations

**The score reported for a site is the WORST CASE of its two alignments.** Each
candidate is scored twice — once against the **reference** sequence and once against
the **variant** sequence — and the headline `CFD` / `CRISPR-Bulge` column carries the
**higher of the two**, not the score of the alignment printed beside it
(`resultIntegrator.py`, one line per scorer). This is deliberate and conservative: a
site is reported at its most dangerous reading, so a variant that makes a site worse
cannot be hidden by a low-scoring reference alignment, nor the converse. The two
alignments' own values are kept and published as `CFD_score_REF`/`_ALT` and
`CRISPR_BULGE_score_REF`/`_ALT` in `integrated_results.tsv`, and as the `_ref` columns
of the report's curated downloads. Measured on a real genome-wide run (ACTGAAATCTGTAAGCAGGC,
NRG, 4+1+1, HGDP+1kGP): the rule holds on **182,158 of 182,158 rows** with no
exception, and the reference alignment is the higher one on **340 of them (0.19%)**.
Where it is, **re-scoring the displayed alignment will not reproduce the displayed
number** — that is expected, not an error.

**What has been independently re-derived, and what has not.** CFD was re-implemented
from the published Doench tables alone — no call into the pipeline's scoring code — and
compared against a real genome-wide run. The mismatch-only score and the RNA-bulge
correction reproduce exactly: **57 of 57** gapless top-1000 rows, and **7,224 of 7,230
(99.9%)** single-RNA-bulge rows. The **DNA-bulge** correction does *not* reproduce from
the tables alone (505 of 1,830), and that is by design rather than a defect: CRISPRme's
DNA-bulge path trims the looped-out base, realigns to 20 nt and applies a positional
correction *multiplier* (`PostProcess/bulge_cfd_penalty.py`), which is a different
computation from applying the gap key at the displayed column. Confirming it needs that
two-step replicated, not the published table, so it is recorded here as **not
independently verified** rather than claimed. Rows needing two or more gaps are outside
the model's domain in any case (see below). The CRISPR-Bulge model cannot be
re-derived — it *is* the model — so what was checked there is the plumbing: 299 of 300
rows re-score exactly from the alignment the report displays.

**Scoring models.** Candidate off-targets are scored with two independent,
previously published models, used **unchanged** from their original definitions:
**CFD** (Cutting Frequency Determination; Doench *et al.*, *Nat. Biotechnol.*
2016), the **primary** score, and **CRISPR-Bulge** (Yaish & Orenstein, *Nucleic
Acids Res.* 2024, doi:10.1093/nar/gkae428), a deep-learning score built for gapped
off-targets: a TensorFlow GRU-embedding five-model ensemble (MIT-licensed) that
was **trained explicitly on bulge-containing off-targets**. On the authors'
Refined-TrueOT benchmark it reaches full-set AUPR **0.498** and, on the case that
matters most here, **bulge-only AUPR 0.245**, while scoring ≈ 14.5k
off-targets/s at 16 CPU threads (a ~7.8 min genome-wide pass). Both scores return
a value in [0, 1]; higher means more likely to be cut. They are reported
side-by-side because they can disagree, and the recommended validation panel is
deliberately model-agnostic (a site worst by *any* metric is included), so no
single model gates the shortlist. CRISPRme+ does not re-train or modify either
model; CFD is applied as its published lookup tables (CRISPRme+'s own
implementation, `PostProcess/cfd_score.py`, Doench et al. 2016) and CRISPR-Bulge
as its published, pinned weights, to the aligned protospacer+PAM of each candidate.

**Domain-of-validity caveat (important).** Each score has a domain where it is
trustworthy and a boundary past which CRISPRme+ refuses to fabricate a value:

- **CFD on gaps is a relative risk indicator, not a calibrated indel probability.** CFD was trained
  on **single-nucleotide mismatches**, but it does *not* ignore gaps: the CFD gap table
  (`cfd_mismatch_scores.json`) carries **152 position-specific gap entries** (DNA-bulge `r-:dX` and
  RNA-bulge `rX:d-` at protospacer positions 2–20), so a bulge is penalized by a per-position factor
  and **two bulges multiply** — a PAM-distal bulge is near-neutral while a seed-proximal one is
  strongly penalizing. **As of v2.8.0 these factors are applied at each bulge's true spacer
  position** (the extra genomic base of a DNA bulge is removed so the 20 guide bases keep their Cas9
  positions, then the gap factor is applied; the two undefined terminal columns are extrapolated —
  lenient at the PAM-distal 5' tip, abolished at the PAM-proximal junction). Before v2.8.0 a
  DNA-bulge realignment discarded the gap, so DNA bulges — and any bulge at a terminal column — were
  scored as if absent (a PAM-proximal bulge scored like a perfect match); mismatch-only and in-range
  RNA-bulge scores are unchanged by the fix. Even corrected, a CFD value on a gapped alignment is
  only a **relative** risk indicator (held-out bulge-only AP ≈ 0.01) — **CRISPR-Bulge is the
  calibrated bulge ranker**; see `docs/offtarget_risk_summary_METHODS.md` §3.
- **CRISPR-Bulge is the model built for gaps — for exactly one bulge.** It natively scores
  a mismatched protospacer carrying **exactly one 1-bp DNA or RNA bulge**; its trained
  weights bake in a fixed input width.
- **≥ 2 bulges are out of domain and nulled to N/A.** An alignment carrying **≥ 2 bulges is
  outside CRISPR-Bulge's domain** and is deliberately reported as N/A (sentinel `-1`, never
  sorted or thresholded) rather than fabricated from an out-of-domain extrapolation. The
  model's training corpus of ~4.6M measured off-targets contains **zero ≥ 2-bulge examples**,
  so any 2-bulge output would be pure extrapolation — the honest choice is N/A plus the
  model-agnostic safety nets.
- **Nulled ≥ 2-bulge sites are *not dropped*.** They remain scored by CFD's position-specific
  bulge penalty and are covered by two validation-panel safety nets. First, an unconditional
  **pure-bulge** rule: a 0-mismatch site with ≥ 1 bulge is always hard-included. Second, a
  ≥ 2-bulge site that is high on **CFD alone** (CFD ≥ 0.5, where CFD position-penalizes each
  bulge but is an uncalibrated extrapolation outside the single-bulge domain, and CRISPR-Bulge is
  N/A) is **kept in the recommended panel but *demoted*** — ranked
  after every reliable hard-include (sites close by sequence, or high CFD at ≤ 1 bulge in its
  calibrated domain, or a clean bulge). We demote rather than drop because a ≥ 2-bulge
  off-target can still be real — the benchmark simply contains no ≥ 2-bulge examples, so its
  risk is *unknown*, not zero — and only the user can decide what to assay. Demoting keeps the
  trustworthy candidates first without ever silently removing an unknown-risk site, and the
  count of such demoted sites is surfaced in the panel note even on a CFD-only run.

The N/A sentinel is uniform across the report: a `-` means *not scored*, not *no risk* — it is
never sorted or thresholded as if it were a low score. The threshold tiers in the report are
**model-relative** (CRISPR-Bulge's cut points differ from CFD's because the two scores are on
different scales). The CRISPR-Bulge **sensitive** tier — the operating point the recommended
panel keys on — is the **95%-recall threshold** on the 40-guide held-out benchmark
(**CB ≥ 1.9×10⁻⁴**; point estimate, guide-bootstrap 95% CI [5.8×10⁻⁶, 3.1×10⁻³]; selectable to
90% / 99% via `CRISPRME_CB_RECALL_TARGET`), not an ad-hoc `> 0`: CRISPR-Bulge scores almost every
site non-zero, so `> 0` would list the whole genome. CRISPR-Bulge scores are written at full
precision (`{:.6g}`) so this sub-5×10⁻⁴ operating point is representable. **That 95% is measured
on the benchmark's own convention, whose 287 held-out positives include each guide's on-target
(40 perfect matches), while the ranked list excludes perfect matches**: over off-targets only the
same threshold recovers 233 of 247 (94.33%, guide-cluster 95% CI [0.902, 0.994]) on the assay's
own alignment and 241 of 247 (97.57%) under the best-CRISPR-Bulge alignment the report's tables
are ranked by, and the 99%-recall point is the same number on both populations. The value is kept
at 1.9×10⁻⁴ because the implied correction is two permitted misses, has no determinate sign
across the defensible framings, and is smaller than the interval above. See
`docs/offtarget_risk_summary_METHODS.md` §3.5 for that population question in full and for the
recall↔validation-size trade (162 off-target
validation loci at 95% recall for the ACTGA/NRG worked example).

**Top-of-report off-target risk summary (replaces the aggregated specificity score).** The legacy
single `100/(100+Σ)` specificity score is replaced by a per-scorer risk card. For each scorer, shown
side by side and never blended, the card reports the count of ≤1-gap off-target sites in each score
band and a **calibrated expected number of true off-targets** with a coverage-valid 90% prediction
interval. The calibration is an isotonic score-to-probability map **fit on all benchmark guides at
once** — leave-one-guide-out is the *validation*, not the fit; the band errors, the overdispersion
and the coverage check are the leave-one-guide-out quantities, while the shipped map closes on its
own training data by construction (`docs/offtarget_risk_summary_METHODS.md` §4). The benchmark is
359 experimentally confirmed off-targets across 46 guides (four published
external-evaluation sets distributed with the CRISPR-Bulge repository: Tsai 2015, Refined TrueOT,
Chen 2017, Listgarten 2018; Zenodo 10.5281/zenodo.10902445). **External**-benchmark AUPR on it
is **0.168 (CFD)** and **0.613 (CRISPR-Bulge)**, with guide-cluster-bootstrap 90% CIs of 0.13 to
0.24 and 0.56 to 0.70; only CRISPR-Bulge's is *held out* — it is measured on the 40 guides outside
its training set, while CFD has no training set, so its column is the whole 46-guide benchmark and
nothing is held out for it. The reported range is a two-level guide-cluster bootstrap plus a
negative-binomial between-guide overdispersion term, validated **per held-out benchmark guide** at
89.1% to 100% realized coverage against a nominal 90% (the one band below nominal is CFD 0.2–0.5,
at 89.1%; the rest are conservative). That validation is for a guide resembling the benchmark's 46;
it is **not**, and cannot be, a coverage guarantee for a clinically novel guide, whose own
propensity is the separate axis below. Because both scorers are sequence-based, the calibration applies to any ≤1-gap alignment,
reference or variant allele; ≥2-gap sites and the per-sample carrier-incidence dimension are out of
scope. The card also flags, qualitatively, that a deployed guide's own off-target propensity is
unknown and can shift the absolute count substantially in either direction — usually a larger
uncertainty than the statistical range, and deliberately not given a specific multiplier. The card
restricts CFD counts to the ≤1-gap calibration domain, whereas the recommended validation panel
counts candidates over all gaps; a bridge note in the panel states this so the two are not read as
contradictory. Full method, benchmark provenance, precision-recall curves, and the independent
statistician, clinician, and genome-editor sign-off are in `docs/offtarget_risk_summary_METHODS.md`.

**Compute backend and modular environment.** CFD is pure-Python and always runs
in-process on the CPU. CRISPR-Bulge (TensorFlow) runs in a **dedicated per-scorer
conda environment** (`cbulge`) driven by a persistent worker subprocess, so its
heavy, version-pinned dependency stack is fully isolated from the main CRISPRme+
environment (whose legacy scikit-learn / numpy pins have been dropped and
modernized accordingly). The scorer honors `--compute-backend {cpu,cuda,metal}`
(`gpu` and `auto` are accepted aliases: `auto` picks cuda→metal→cpu): **cpu** is
the default and the numerical oracle; **cuda** (conda-forge `tensorflow=2.13`
CUDA build) is validated bit-close to CPU on NVIDIA A100 (~1e-5 agreement) for
Linux/Docker/GPU runs; **metal** (Apple Silicon) is guarded by a **load-time
numerical self-test** — `tensorflow-metal` silently miscomputes this GRU kernel
(collapsing every prediction to 1.0), so on detecting the miscompute the scorer
transparently falls back to a CPU device context, producing **bit-identical**
results. With the env or its weights missing or broken, `complete-search` stops
before the search, naming the fix, unless `CRISPRME_SKIP_SCORER_ENV=1` is set, which
runs it **CFD-only**; `targets-scoring` and searches started from the web interface do
not check first, and complete **CFD-only**. A CFD-only run has the CRISPR-Bulge score at
`-1` and says so, a search in its `log_verbose.txt` and `targets-scoring` on stdout. The
released **amd64** Docker image bundles the CUDA TensorFlow build, so
`docker run --gpus all ... --compute-backend cuda` runs CRISPR-Bulge on an NVIDIA GPU with
transparent CPU fallback; the **arm64** image stays CPU.

The scorer environment is **architecture-aware**: it installs the same
TensorFlow 2.13.x per-arch (2.13.1 on x86-64/aarch64; 2.13.0 via tensorflow-macos
on Apple Silicon) — the conda-forge `tensorflow-cpu`/CUDA builds on
x86-64, `tensorflow-macos` on Apple Silicon, and the PyPI `tensorflow==2.13.1`
aarch64 wheel on Linux ARM (conda-forge ships `tensorflow-cpu=2.13` only for
x86-64). A cross-architecture check on a 254-off-target panel (150 with bulges)
found x86-64 vs aarch64 scores agree to a maximum absolute difference of
3.6 × 10⁻⁷ with zero threshold-band changes. The multi-architecture (amd64 + arm64)
Docker image scores alike on both, not bit for bit: on the self-test of 2.10.0's release
candidates (`complete-test --chrom chr22`), the amd64 image running its CUDA build on CPU, every
CFD column was the same on the two images, and the CRISPR-Bulge scores differed by less than
2 × 10⁻⁵ relative (the risk scores, the difference of two scores, by less than 1.5 × 10⁻⁴); one row of
632, a tie at a score of 1.6 × 10⁻¹⁶, showed its REF alignment in the highest-CRISPR-Bulge
columns on arm64 and its ALT one on amd64 (TROUBLESHOOTING §5). On networks that block
`conda.anaconda.org`, the environment is built from a mirror (e.g. prefix.dev) via
`CONDA_CHANNEL_BASE` / `CRISPRME_CONDA_CHANNEL_BASE` (the Docker build exposes a
`CONDA_CHANNEL_BASE` build argument).

**Worst-case scoring in the population-level analysis.** In the population-level
analysis (§5), each window is represented by worst-possible rows rather than every haplotype,
so the *scores* attached to those rows are defined as worst cases over the window's allele
combinations. The two scores earn different trust:

- **CFD is the exact worst case — the safe actionable gate.** CFD factorizes as a product of
  per-position maxima times a **joint two-base PAM factor**, so the maximum over all
  combinations is found by a per-position argmax plus a bounded brute-force over the PAM region
  (the joint factor is why a naïve per-column greedy is insufficient). This exact maximizer is
  validated bit-for-bit against an independent factorized oracle and against the exact
  per-sample enumeration path: **zero CFD under-reports** on a real chr22 1000G+HGDP slice
  (and, on the legacy dict / aggregate-panel path, catching cases where the fewest-mismatch
  allele scores materially *lower* CFD than another carried allele, up to a threshold-crossing
  0.14). A whole-index comparison reproduces this end-to-end — across all shared loci the
  population-level CFD ≥ the per-sample CFD with **zero** violations, strictly higher only where
  it assumes worst-possible co-occurrence (the per-index numbers are in the measured comparison
  in §5).
- **The CRISPR-Bulge ML score is best-effort — a screen, not an action gate.** It is a
  non-factorizable neural ensemble, so its worst case is taken as the maximum over the emitted
  representatives rather than an exhaustive per-haplotype search. This is tight exactly where
  decisions are made: high-ML-score off-targets are low-edit, and the min-edit + max-CFD
  representatives already span the low-edit shell, so strong sites are surfaced at full or
  greater strength and any under-report is confined to the weak tail.

So by default **CFD is the safe actionable gate** (exact worst case) and the **ML score is a
screen**. A **guaranteed per-haplotype ML worst case** is available by running `--per-sample`;
this is the screening-vs-confirmatory two-tier split of Section 5.

**SNP+indel co-occurrence is unaffected by the analysis mode.** The default analysis collapses only
the *SNP* worst-possible representative emission in `integrated_results.tsv` (Section 5); the
SNP+indel co-occurrence companion (`indel_snp_cooc.tsv`) is produced by the indel post-analysis' cis
phasing pass over the genotype tiers, which the mode does not touch. Measured on the complete
genome-wide matrix (2021 panel, same guide, default vs `--per-sample`): the two `indel_snp_cooc.tsv`
files are **byte-identical** (same MD5, 2,729 rows, 843 CONFIRMED / 1,886 PUTATIVE, the same
per-sample `cis_samples` and joint-AF in both). So per-sample cis attribution — which individual
carries the indel and SNP together — is preserved identically in both analysis modes. Measured again
with 2.8.1, whose companion holds only the SNPs the indel post-analysis's rows require, on the
HGDP + 1000 Genomes index: the two modes give the same lines for each of two guides (339 and 363
distinct lines, all CONFIRMED).

**Two co-occurrence companions.** Alongside `indel_snp_cooc.tsv` (SNP+indel),
`snp_snp_cooc.tsv` reports **SNP+SNP** co-occurrences — off-targets that require ≥2
nearby SNP alt alleles together. Both use the same three-rung confidence model (§4):
CONFIRMED (phased cis, exact carriers + joint AF), PUTATIVE co-carrier (genotyped
unphased), and PUTATIVE estimated (sites-only, min marginal AF as a conservative
upper bound, no carriers). On a sites-only panel the SNP+indel companion likewise
falls back to a PUTATIVE min-AF row rather than emitting nothing, so a co-occurrence
is never dropped merely for lack of genotypes. Both companions are bundled into the
report ZIP with a confirmed-count summary.

**Assumptions.** (i) Results are relative to the chosen **reference assembly** and
its coordinates. (ii) The variant panel is only as representative as the input
databases — **1000G + HGDP is broad but not exhaustive**, and a variant absent
from the panel cannot generate a variant-created off-target. (iii) Allele
frequencies are **AC/AN over the genotyped panel** (see §3); a frequency-only
database contributes its reported population AF directly, so a single combined
number can mix a genotyped denominator with imported summary statistics. (iv)
Phasing is resolved per haplotype from the genotypes (confirmed vs putative,
§4); unphased or cross-phase-set haplotypes are reported as **putative**.

**Limitations.** CRISPRme+ does **not** model somatic/mosaic variants, copy-number or large
structural variants, epigenetic state beyond the supplied annotations, or chromatin accessibility as
a cutting determinant. **SNP+indel co-occurrence** is searched **by default** as of 2.5.0: the build
overlays SNP IUPAC codes onto the fake-indel genome and compiles a phased indel genotype tier, and
post-analysis reports off-targets that require **both** a nearby SNP **and** an indel in the same
protospacer, each resolved on its carriers' own haplotypes (§4; since 2.8.1) and tagged
CONFIRMED-cis (phased) / PUTATIVE (unphased) with per-sample carriers and joint allele frequency.
(The pre-2.5.0 behavior — two independent passes, SNPs on the IUPAC-enriched genome and indels on a
plain-reference fake-indel genome — remains available by disabling the integration; classic dict
builds are byte-identical, and searches run the two passes with the fixes of 2.8.1 that apply to
every search, so their results can differ from an earlier release's; three of those fixes change
indel rows (§4): a target that holds no base of its indel gives no row, an indel row with an RNA
bulge starts at its first aligned base with its REF gapped as its target, and of the alignments of
one site that name the same variants with the same carriers the merge keeps the best, not the first
it reads.) One **residual**: the indel search materializes **one indel per fake contig**, so an
off-target requiring **≥ 2 co-occurring cis indels within a single protospacer** is not generated as
a candidate — a pre-existing single-indel-search property, independent of the analysis mode; since
2.8.1 an individual whose haplotype carries such a second indel inside a target is not listed for
that target when the second indel changes the target's bases, read on the haplotype's own bases (a
repeat unit gained or lost at the target's edge leaves them, and the individual stays listed: §4),
or when those bases cannot be read (an unphased or missing SNP call, an unphased indel that does not
itself change them, or two of its variants that overlap: §4); a carrier whose second indel inside
the target is unphased cannot be tied to a haplotype and stays listed, PUTATIVE, even when another,
phased second indel on its indel haplotype changes the target, nor when, as one complex allele split
into overlapping records, an indel overlaps it at another position. How many targets this
residual leaves unreported depends on the guide and on its repeats, and they are not all
at the edit budget's ceiling: on chr22 of HGDP + 1000 Genomes, per sample at 4 mismatches
and 1 DNA and 1 RNA bulge, the release gate's checks find 7 sites of such targets for the
README guide (NRR), held by 1,770 samples, each at 5 or 6 edits and a CFD below 0.0004,
and 305 for VEGFA site 3, a guide of GT repeats, at 3 to 6 edits and a CFD of up to 0.35
(24 sites at 0.1 or more); SaCas9's 21-nt guide, at 2 mismatches and no bulge, has two
that match it perfectly. §10 gives each search. Windows carrying ≥ 2 cis indels **can** be
flag-all'd for conservative (lossless over-reporting) treatment — a design option the min-edit
primitive supports (proven lossless in `test_twopass_lynchpin_counterexamples`), **not yet wired
into the production indel search**. On an index CRISPRitz 2.9.1 or earlier built (every one
published until the rebuild for CRISPRme 2.10.0), two SNP records at one position (a split
multi-allelic site) keep only the last record's alt in the enriched genome and its dictionaries (a
property of its `add-variants`), so a carrier of an earlier record's alt is read as reference there,
in the SNP and the indel post-analysis alike, however common that alt: on the HGDP + 1000 Genomes
panel chr8:4174067 T>C (8,170 copies) is read as reference because T>G (1 copy) is the later record.
That is 1.95 % of the panel's SNP records, whose effect §2 gives as measured. CRISPRitz 2.10.0 codes
every alt of such a site and lists each in the dictionaries (§2), so an index it builds, as every
one rebuilt for CRISPRme 2.10.0, holds them all. `add-variants` up to CRISPRitz 2.9.1 also looks for
the `AF` key in the VCF's first record only, and reads every record's `AF` at that place in `INFO`:
a record that has it at another place gets none, in the index's indel log and in its classic
per-sample dictionaries. Its indel then has no frequency on any index such a CRISPRitz built (§3),
nor its SNP on one without the dict-less tiers (the registry, which gives a SNP's frequency with
them, counts AC/AN from the genotypes, or on the mega reads each source's `AF_<dataset>` by its
key), and the report's `AF` leaves it out. A VCF merged with
`seq_script/merge_panels/merge_vcf_panels.sh` has such records, since a site of one source has fewer
keys before `AF` than a site of two: the retired `NRG_3_hg38+hg38_1000G2021_HGDP` index (1000
Genomes 2021 + HGDP, built from such a merge, retired in 2.7.8) has no `AF` for 14,567,429 of its
15,583,931 indels (224,981 of the 232,384 of chr22). Of the indexes published until the rebuild only
HPRC's chrY is affected, whose VCF has `AF` at five places in `INFO`, after one to five other keys:
its log has none for 91,950 of its 102,665 indels. The HGDP1kGP index and HPRC's other chromosomes
have an `AF` for each of their 17,192,381 and 12,000,599 indels, as the self-test's 1000 Genomes
index (chr22) has for its 64,528 indels and 993,880 SNPs. 2.8.1's mega had no `INFO/AF` in its
VCF (§2), so none of its 13,853,761 indels had one; the rebuilt mega's build input carries
`AF_max` as `INFO/AF`, so each of its 13,853,753 has it; either way their per-dataset frequencies
are in the `indel_af.tsv` companion. CRISPRitz 2.10.0 finds each record's `AF` by its key, so an
index it builds, as every one rebuilt for CRISPRme 2.10.0, has the `AF` of each record that has
one. Up to 2.10.0 the
phased indel genotype store left out equal-length multi-base records (MNVs), so their carriers were
resolved with the phase unknown, PUTATIVE (§4): the HGDP + 1000 Genomes index has none, HPRC's chr22
has 9,079 among its 195,813 indel-search records in v2.0 of its graph (2.8.1's input), 24,656 among
222,499 in v2.1 (2.10.0's; 699,719 among 12,361,907 genome-wide). Since 2.10.1 each chromosome's
store holds them in an MNV file beside its indel file (§4, MNVs in the phased store), and a run
that reads it resolves an MNV row's carriers by their phase; a store without it, as 2.10.0's and
the store of 2.8.1's HPRC v2.0 archives, is read as before. Since 2.10.0 it holds only the
indels of records whose FILTER is `PASS` or `.`, the records CRISPRitz's enricher reads (no other is
in a fake-indel window, a dictionary or a tier); up to 2.8.1 it held every indel of the VCF, so on a
VCF with records of another FILTER a carrier was taken off an indel row, for a second indel in its
target, or off a SNP row, for an indel no window holds. A store written so is written again by
`build-index-only` where its VCFs are (its `.done` marker does not record the FILTER rule), and a
search that reads one says so in its `log_verbose.txt`; the panels published hold no such record.
Since 2.10.0 a per-sample SNP row does not list a carrier whose haplotype holding its SNPs also
holds an indel that changes the target's bases (§4); up to 2.8.1 it did, and so it does with
`CRISPRME_INDEL_SNP=0`. What remains: an MNV inside the target where the chromosome's store has no
MNV file (a store of 2.10.0), on a SNP row as on an indel row (§10; the HGDP + 1000 Genomes index
and `hg38_mega` have none; with the MNV file, a per-sample SNP row and an indel row drop such a
carrier, §4); a carrier whose indel call or SNP call is unphased, which stays listed, PUTATIVE; and
the population-level analysis, whose rows are worst-case composites (the carrier gate ranks a
combination no haplotype carries after the others, §5). On a row of several variants, the
`Variant_rsID` and `Variant_MAF` lists of the results tables are in the order of its
`Variant_info_genome`, one rsID and one AF a variant, and two variants of one frequency
give it each: the merge of a cluster's rows (`remove_contiguous_samples.py`) keeps each variant with
its own rsID and AF. A variant that two datasets of a search give with two rsIDs or frequencies
lists both pairs, one after the other; an rsID field holding two IDs (a VCF ID `rs1;rs2`) reads
`rs1;rs2`, one item. Up to 2.8.1 the merge sorted the three lists each on its own, as text, and kept
each value once: on ACTGA (NRG, 4 mismatches + 1 DNA + 1 RNA bulge, per sample, genome-wide, HGDP +
1000 Genomes) 953 of 1,967 rows of two or more SNPs and 118 of 293 rows of an indel and one or more
SNPs listed their rsIDs in another order than their variants. The report's `AF`, the lowest frequency
of the list, did not depend on it. An indel row gives its record's first ID, and so does each ALT of
a VCF line that lists several ALTs: CRISPRitz `add-variants` writes the first ID alone into the
indel log for every indel record, whatever the number of its ALTs, and into the per-sample
dictionary for each ALT of a line of several, so no reader of either can recover the others. A SNP
of a record of one ALT keeps the record's whole ID column, which CRISPRme gives as one item
(`rs1;rs2`). So where the ID column lists one ID per ALT (`rs1;rs2`, as `bcftools norm -m+` and
`gnomAD-converter --multiallelic` join them) the rows of the second and later ALTs give the first's
(`rs1`); and a record of a VCF split with `bcftools norm -m -any`, as the published panels are,
keeps the line's whole ID column, which its SNP rows give whole and its indel rows by the first ID.
The mega's VCF lists two IDs for 68,017 of the 222,283 PASS indel records of chr22
(`22:22652455:TTATG:T;rs1372713682`, whose rows give `22:22652455:TTATG:T`), the HGDP + 1000 Genomes
panel's for 8 of its 240,557; the sites-only (mega) registry builder, which names the mega's SNPs,
gives each ALT of a line its own ID where the ID column lists one per ALT. The input validator says
so where it finds a line of several ALTs (in each VCF's first 1,000 records on every run, anywhere
with `--full_input_validate`). The `Max_total_edits` value is a **search cap on the
variant-collapsed (IUPAC) genome**; individual variant-expanded SNP alignments may exceed it (the
report surfaces the observed maximum), while an indel row, recounted on its carriers' own sequence,
is dropped past it as past `--mm` (§4). No floor is applied to the reported `AF`: a variant whose allele
frequency is 0 or missing has none, which a multi-variant row's minimum leaves out, and a reported
`AF` below `1e-05` is the frequency itself (§3, §7). These are computational predictions and
are **not a substitute for experimental off-target validation** (e.g. GUIDE-seq / CIRCLE-seq /
targeted amplicon or rhAMP-Seq sequencing of the recommended panel).

**Validation (search-engine correctness).** The fast index-based search has been
verified against an **independent brute-force ground truth** — an exhaustive
dynamic-programming alignment implemented by a *different* method (and a
dependency-free Rust re-implementation as a second independent check), driven from
a benchmark registry (`test/benchmark/benchmarks.json`) via `crisprme.py
validate-test`. This is a one-time correctness check, not a per-search step:

- **SpCas9 (sg1617, NGG, mm 4 / DNA-bulge 1 / RNA-bulge 1)** on the hg38 + 1000G
  variant-enriched genome — CRISPRme reproduces the brute-force reference
  **exactly (3,495 off-targets, 0 differences)**.
- **enAsCas12a (HBG1/HBG2 clinical guide, TTTV 5′ PAM)** on chr22 — **953
  off-targets**, matched against the brute-force reference.
- The registered benchmarks pass end-to-end (`complete-test` → `validate-test`),
  including the single-`--max-total-edits` web-mode cases at 3 and at 5 total edits
  (all six on chr22); `validate-test` exits non-zero on any mismatch, and the whole
  round-trip runs in CI.
- Separately, the high-variant-density greedy decomposition (§5) was validated as
  provably exact against brute-force argmin on **4,000/4,000 random cases** (both
  strands, with/without bulges), with PAM-creating-variant cases reproducing full
  enumeration (variant attribution identical).
- The **two-pass population-level analysis** (§5) was validated against the exact per-sample
  enumeration path on a real chr22 1000G-2021+HGDP slice: **lossless locus detection** and a
  **non-understating worst-case bound** (0 CFD under-reports; 182 loci where it surfaces a
  *stronger* worst case). Its exact worst-case-CFD maximizer is additionally cross-checked on
  4,000 random windows against an independent factorized CFD oracle (agreement to the raw
  double, including the joint-PAM case), and on the legacy dict / aggregate-panel path against a
  real CFD-scored multiallelic fixture; the ML score's (CRISPR-Bulge) best-effort bound is
  described under *Worst-case scoring in the population-level analysis* above.

`validate-test` compares the engine's **sites** — (chromosome, start, strand) — on the
reference and on the **SNV-only** 1000 Genomes chr22 enriched genome. It therefore says
nothing about the **indel path**: the brute-force references are built from a FASTA that
holds no indel, so the fake-indel genome, an indel row's coordinate, its aligned
spacer/target strings, its REF/ALT text, its named variants, its carriers and the whole
alternative-alignments table are outside the comparison, and so is the per-carrier truth
(the enriched genome collapses every individual into IUPAC codes). The synthetic SNP+indel
oracle (`test/indel_snp_oracle`) checks those on a planted synthetic chromosome, through the
real CLI, but only there.

**Validation (the indel path on real data).** `scripts/check_indel_rows.py` is an independent
checker of the indel path on a real panel, added in 2.10.0. It imports only Python's standard
library and no code of CRISPRme's variant or indel machinery, and copies none (a unit test compares
its code lines with those of every Python file of the repository's tree, in every folder, the unit
tests aside: no run of four is the same, a run of imports aside; its rules are written from this
text): its inputs are what a user has — the reference FASTA, the VCF(s) the search read, the samples
list (the samplesID files; by default the run's `.sampleID.txt`, which CRISPRme writes from them),
the guide, the PAM file, the search budget and the result folder (the CFD tables are read as data) —
and it writes each sample's haplotypes itself from the VCF 4.x definition of a record, keeps its own
map from haplotype bases to reference coordinates, and aligns with its own exhaustive aligner. A row
of 2.10.0 names an indel or MNV record in upper case and an SNV record as the run's dictionary
writes it, in upper case on an index of CRISPRitz 2.10.0 (an earlier release names every record as
written, some HPRC records in lower case), and the check reads them, as every record, with REF and
ALT in upper case, as VCF 4.x reads them. An SNV whose ALT is written in lower case is read so too
where the run's variant genome is CRISPRitz 2.10.0's, which codes it (§2): an index of format 2,
unless the run's enriched genome, where its working directory holds it, does not code the ALT at the
SNV (an engine before that rule); on a genome of 2.9.1 or earlier (an index of format 1, or the run
of an earlier CRISPRme), which codes no lower-case ALT while its dictionary lists the carriers, or
where nothing tells, it is not modeled: a run whose VCF holds one near a row or a record it checks
is refused (exit 2). **The truth is the VCF, as the search read it.** A slot is the reference with
every ALT allele its genotype puts there of the records CRISPRme reads (FILTER, below); two lines of
one REF>ALT at a position are one allele (§2), a sample's calls of it on both merged by §2's rule,
an indel's (or MNV's) on every release, in one case or in two (its two lines are read so by 2.10.0,
from the phased store or, for an MNV or without a store, from the indel log's carriers of both; a
release that read two lines in one case as the later line alone lost the carriers only the earlier
lists, one that read two lines in two cases as two records split one target's carriers over two
rows, and one that gave the second window of an MNV the first window's log carriers lost, on a
target with a SNP code, the carriers only the second line lists, which the check finds), an SNV's
where every allele is coded (releases, below), its REF in either case (C>G beside c>G); and a slot
holds a row's target when it reads the target's bases from the row's start through the row's record:
each base the record puts in the target at its place, and the base after them (a second insertion
between the start and the record lengthens the stretch and pushes some of them out of it, which
makes another target, one that needs two indel-path records), and the slot's SNP alts in the stretch
read are the SNPs the row names, no other: a row names the SNP alts its haplotypes hold in its
target (§4), and in a repeat a slot can read a row's bases at an insertion's anchor from another
base the insertion adds, through an SNP the row does not name, which is another row's target (1000
Genomes chr22, VEGFA site 3, 4 mismatches, 2 DNA and 2 RNA bulges, per sample: at chr22:26,153,539
(+) the haplotypes of G>GGGTGGT and 26,153,546 C>T read the target from the 4th added base, 55
carriers on the row naming the two, and those that also hold 26,153,549 T>G read the same bases from
the 1st added base, the SNP their target's 15th base, 18 carriers on the row naming the three, who
are not demanded on the first row; a listed carrier whose own target holds a second indel and not a
SNP the row names, pushed out of it, which §4's reading of a second indel keeps, is so counted as
the documented limit `limit-two-indels`, not passed (NA20515 above; the release gate's genome-wide
checks count 9,059 listings of the class, with the shape below, on B10's three repeat-rich guides
per sample and 3 on the README guide's, §10); so is one whose second indel deletes the target's last
base and whose bases, read up to where that base stood, are the target's, its own target a repeat
unit away: §10, 6 of B10's lines, at 4 sites, which the check failed until it read up to where
the last base stood rather than up to the base itself). Two alleles of one slot whose REF spans meet
— a SNP at an insertion's own position, a SNP on a base a deletion removes, one complex allele split
into overlapping records, two ALTs at one position phased onto one haplotype — describe one stretch
twice, so the VCF gives no sequence there. Where every allele that meets the record's REF is one §4
reads the slot without (another allele at the record's own position, an allele only on bases it
deletes or replaces, an MNV, an indel at another position that changes none of the reference bases
the target covers — the record's whole REF and the target's flank bases, as §4 reads them) and no
allele kept meets one left out, the slot is read without them: the one reading that holds the
record, and so the one a row naming the record and not them can mean (for such an indel, the
reading that keeps the record's ALT whole, on which the target's bases are those of any reading
that holds the record). A listed carrier must hold the target there, and one that does is a note
(`overlap-reading-agrees`); one the row leaves off while its slot holds it there (§4: it stays
listed) is counted (`limit-overlapping-records`). Any other overlap of the record (an indel at
another position that changes one of those bases, which §4 takes off whatever its bases, or a SNP
at another position, which §4 does not cover) leaves the slot no reading. Up to the release gate of
2.10.0 the check took every indel at another position as one §4 takes off, and so failed 213 lines
of HPRC v2.1's genome-wide gate run per sample (the README guide at 4 mismatches and 1 DNA and 1
RNA bulge) and 69 of its population-level run, whose 220 and 95 carrier listings (131 and 72
samples) are of slots holding such an indel at the end of a complex allele: each haplotype, rebuilt
from the VCF, holds its row's target (§4). Two other alleles of the slot whose REFs meet (an overlap
zone) leave it no sequence only where they can change what it says of the target — one of them is
named, or changes a base read from the target's start —: every reading of such zones (any of their
alleles no two of which meet, none included) is tried, and where all agree the slot is judged so; a
zone wholly before or after the stretch read changes none of its bases. Where the readings part, the
slot has no reading. There the VCF holds no truth, and §4's rules are the only model: a listed
carrier they take off the target for a documented cause (a complex allele, a second indel the slot
cannot be read through, the last record of a split site, the PUTATIVE rule) fails
(`carrier-off-by-rule`), any other is counted. Whatever its overlaps, a slot that holds a named
variant on no reading (neither on it nor of unknown phase there) lacks the target. Where a call that
touches the target has unknown phase (unphased, a missing allele, or fewer copies than the record's
call — a haploid call against a diploid one), or the record's slot holds two SNV ALTs of one
position that the search's stores both read (split records phased one by one, every allele coded:
the slot has no one sequence in the VCF there, and §4 resolves such a carrier PUTATIVE), the
record's known slot is judged first — when no placement of those calls lets it hold the target (a
phased second indel inside it, say), or every placement does — and otherwise the truth
is the PUTATIVE rule of §4: the strongest target the sample's own alleles allow on the row's
alignment, the guide's base wherever it carries it and the alignment pairs the position with a guide
base, elsewhere (a DNA bulge included, and at the PAM jointly) the alleles that maximize the
alignment's CFD, its copies counted against the record's call (a haploid ALT call beside a diploid
record leaves the reference possible); CFD is a product, so where it is 0 whatever the choice (a DNA
bulge whose base the table scores 0, say) every choice is a strongest one, and §4 orders no CFD tie,
so a tie is left open; a search that scores no CFD (a 5′ PAM, or a guide or PAM not 20 and 3 nt
long) takes the reference base where the alleles and the motif allow it, else the first of A, C, G,
T they allow, read in the target's orientation. The rule chooses only at the fake-indel window's
code columns, the target's reference bases off the record's own REF span: the window writes the ALT
verbatim, the anchor included, and codes flank bases only, so a SNV the VCF holds at the record's
position (the other allele of a multi-allelic heterozygote, one per haplotype) is never a choice
there. CRISPRitz's enricher reads only the VCF lines whose FILTER is `PASS` or `.` (those exact
strings; `PostProcess/validate_inputs.py`'s full check says the others "will be excluded from
enrichment"): no other line is in the enriched genome, its dictionaries, registry and genotype
store, the indel log or the fake-indel windows. The phased indel store (`build_indel_genotypes.py`)
holds the same records since 2.10.0; one written before streamed the VCF without reading FILTER and
kept every indel, and §4's carrier resolution reads the store: a second indel or an overlapping one
on a carrier's slot takes the carrier off a target, and a SNP row drops a carrier for an indel of
its slot, whatever that indel's FILTER (the SNP+indel oracle, the second deletions of its sites O
and Q and the insertion of Y1 marked `LowQual`, lists its carriers so on such a store). So of a
genotyped dataset a line outside `PASS` and `.` is read as the reference, but for its indels where
the run read a store written before 2.10.0 (its `log_verbose.txt` says so: the releases, below),
which stay on their carriers' haplotypes as that store has them; either way no fake-indel window
holds one, so a row naming one fails (`variant-filtered`) and completeness demands none of its
targets (one `limit-filtered-record` line per chromosome counts them), and its SNVs and MNVs are
read as the reference: a carrier of such a SNP stays listed for a target the SNP would change (the
oracle's site A, its PAM SNP marked `LowQual`, lists its cis carrier). Of a sites-only dataset such
a line's indels and MNVs are dropped (the `hg38_mega` index's indel log holds exactly the 222,283
`PASS` indels of its chr22 VCF, none of its 40,840 others), and its SNVs are read by its SNP rows
whatever their FILTER: `hg38_mega`'s registry as 2.8.1 published it holds all 838,025 SNVs of its
chr22 VCF, the 78,116 outside `PASS` among them (that of 2.10.0's rebuild holds those that pass,
§2), and its SNP rows name some (chr22:11574550 C>G, `LOW_VQSLOD`), while an
index CRISPRitz's enricher builds from a sites-only VCF holds none of them, and a run does not say
which it read, so a SNP row through one is a row CRISPRme may write or not (below). Its fake-indel
windows code what CRISPRitz's overlay codes from the enriched genome: its SNVs whose FILTER passes,
every allele of a split site on a genome of CRISPRitz 2.10.0 and the last record of one on a genome
of 2.9.1 or earlier (on chr22, the published `hg38_mega`'s indel rows name the last record at 279
split sites and, at chr22:25093750, the `PASS` C>G before the `LOW_VQSLOD` C>T, and no other), so a
row of a sites-only dataset (no carrier) must name SNVs of that dataset's VCF whose FILTER passes
(`variant-not-in-dataset`, `variant-filtered`; on a genome of 2.9.1 an earlier record of a split
site is the note `variant-shadowed`). **Releases.** Where CRISPRme's and CRISPRitz's releases read
the data otherwise, the check reads which one did from the run's own records, and refuses (exit 2) a
run whose records do not tell where its data makes it matter. A run of CRISPRme 2.10.0 or later
writes `.indexes_searched.txt` (the indexes that served it); one without it is an earlier
CRISPRme's, which read indexes CRISPRitz 2.9.1 or earlier built (format 1, the last record of a
split site) and a phased indel store of every FILTER. The check reads each index where that record
puts it or, where that path is not on the machine that checks (a search run in a container records
the library where the install was mounted, `/DATA/genome_library` in Docker), in the library the
record names as it is there: the run's `--index-path` library where the record names its reference
index there (a search with `--index-path` reads that one there alone, and a variant index there
first), else its `genome_library`, each in the run's working directory on that machine (an absolute
`--index-path` at its place under the folder the run's log names its results folder in). It never
reads an index of that name in another library, which may be another build's: a run whose records do
not say where the library is, is refused where it matters. A search with no bulges records no
reference index, so the path it records for its variant index, and the run's log, tell which of the
run's two libraries that path names. It records the variant index it searched unless its variant
genome is whole in its working directory (an install of the index alone holds none): then it scans
that genome and records no variant index (`none`), and its INDELS index is read in `genome_library`
where the search had no other library (no `--index-path`, or `genome_library` itself), else in the
`--index-path` library where that holds the variant index of its name. Where that library holds none
on the machine that checks, or is not on it, none is read: the search read the INDELS index there if
that library held one when it ran, else in `genome_library`, and nothing the run records says which
(a library bind-mounted inside the container's working directory leaves an empty folder on the
host). The check says on stderr where it read an index the run recorded elsewhere. Of a run of
2.10.0: the variant genome codes
every allele of a split site where the variant index that served it flags Q in its `.bin` headers,
or where its enriched genome (`Genomes/<genome>+<dataset>/` of the run's working directory) codes an
earlier record's ALT at a split site of the VCF, and the last record alone where that index is of
format 1, or the enriched genome holds the last ALT alone, or an index of format 2 flags no Q while
the VCF has a position of four bases (a line whose ALT is a `*` is no record of such a site: no code
holds it); with every allele coded, two listings of one SNV REF>ALT at a position, on a line of
several ALTs too, are one allele, their calls merged as CRISPRitz 2.10.0 merges them into the
allele's one dictionary entry, which the search reads (§2: taken from CRISPRitz's documentation, not
from CRISPRme's code), and a slot holding two ALTs of one position is resolved PUTATIVE (§4), the
truth there (above); with the last record alone coded, an earlier line of the same REF>ALT is an
earlier record of the site, whose carriers that dictionary lost (its entry was the last line's:
`limit-last-alt-wins`), and so is every line before a last line whose ALT is a `*` alone: 2.9.1's
dictionary entry of the position is the `*`'s, while its genome keeps the code the earlier lines
wrote (a `*` adds no base, and one base writes no code), so their ALTs are searched and their
carriers are in no store. A position whose lines the two releases read otherwise (two lines of an
SNV ALT, or such a line before a last `*` line) is one where the reading matters. Where every allele
is coded, the run's own dictionary (`Dictionaries/dictionaries_<dataset>/my_dict_<chrom>.json[.gz]`)
says how a position with a line of several ALTs is numbered: in split form (CRISPRitz 2.10.0: no
allele number above 1) every alt is tied to its own `1` and the position is checked as any other,
two lines of several ALTs at one position included; with the lines' raw numbers (a CRISPRitz before
its split form), or where the run has no dictionary to tell, an alt the genotypes cannot tie is read
PUTATIVE (§4), and two lines that each list several ALTs at one position (their allele numbers are
not told apart) are not modeled: a run whose VCF holds one near a row or a record it checks is
refused, the check stopping at the first work unit that meets one (as for an SNV ALT in lower case
on a genome that does not code it, above). The INDELS index's format is that of its `.bin` files,
else the run's format-1 NOTE of it (§9). The phased indel store holds only the records whose FILTER
passes but where the run's `log_verbose.txt` notes a store written before 2.10.0 for the dataset and
chromosome (without the log, a run whose genotyped VCF holds an indel record of another FILTER is
refused). A per-sample run of 2.10.0 writes no greedy row of a window over `CRISPRME_IUPAC_CAP`, so
none joins a cluster; its `--max-degeneracy K` (§5) cuts back or leaves out a SNP row resting on
more than K ambiguous columns, so in a cluster chain an alignment over more than K positions of
several options is a row CRISPRme may write or not (`limit-max-degeneracy`); an indel row is not
cut. The sites-only density guard (§5) withholds a sites-only dataset's candidate whose window
spells 2^bits sequences or more (the bits read from the run's `*.sites_only_density_guard.bed`), so
such a row -- the product of its positions' options at or over the bound, as the window's letters
spell it -- is one CRISPRme does not write, which a cluster chain never counts on
(`limit-density-guard` where a cluster reaches a row as good as a target only through it); a
genotyped dataset's rows are not guarded. Since 2.10.0 the rows that start inside an insertion at
one anchor are placed together, as one merge site that joins one site and chains none, but for those
of a target that has an alignment starting on a reference base, which go with it, at the target's
place on the haplotype, past their own cluster position by the rank of their first base among the
inserted ones, at most the DNA and RNA bulges together (such a target's place, where its alignment
with no bulge starts, is at most `--bDNA` bases past the anchor; §4); so the row within `--merge`
bases of a population-level target can be the next site's: a target whose near rows are not as good
as it, one of them starting inside an insertion (its first base one the insertion adds, read by the
check from the row's own target on the haplotype of its variants), is `limit-insertion-site`
(non-gating) where the chain of every row, which the check follows, reaches a row that is (its own
coverage gap); a near row that names an insertion and starts on a reference base is chained like any
other row, and is a miss when it is not as good as the target. The carrier gate (§5) ranks and
labels population-level rows in its companion and the report and leaves the integrated results and
their alternative alignments as they are, so it changes nothing the check reads. A run made with the
SNP+indel co-occurrence off (`CRISPRME_INDEL_SNP=0`, which a search of 2.10.0 notes in its
`log_verbose.txt`) is refused: every SNP code of its fake-indel genomes read as the reference, its
indel rows name no SNP and list every carrier of their indel, and its SNP rows keep a carrier whose
haplotype holds an indel in the target, none of the per-carrier resolution modeled here (a run of an
earlier CRISPRme made so records nothing that tells it). So is a run that read a genotyped dataset's
indels on a chromosome with no phased indel store, where the VCF holds indels (an index built with
`CRISPRME_INDEL_SNP=0`, or a store whose compile failed; a search of 2.10.0 notes it in its
`log_verbose.txt`: `NOTE [indel-snp]: no phased indel genotype store of <dataset> on <chrom>`): each
indel's carriers are then its indel log's, their slot unknown (§4), not the store's phased reading
modeled here. Only the log says either, so a run of 2.10.0 whose `log_verbose.txt` is gone is
refused where a VCF given holds indel or MNV records whose FILTER passes: it would be read as a
default run that read its store, and a run made either way judged by a reading it did not make (a
deletion on two lines read with no store gave 43 gating findings so). A run of an earlier CRISPRme
records neither, and is read as before. CRISPRme's documented reading of a carrier (§4: the
one-indel window, resolved with each carrier's own SNP alleles, so that a row lists a carrier only
where those give its target; the second indel read from either end of the target through the indel,
each base the indel puts in the target at its place, before any unphased call; the phasing artefact
and the complex allele, the PUTATIVE carriers of MNVs and of multi-ALT alts the genotypes cannot tie
by §4's rule — over the dictionary's alts of one character at the position, an alt whose carriers
hold no index but 0 and 1 settling none —, the last record of a split site) is re-implemented from
this text only to classify a disagreement as a documented limit (counted, non-gating, a PUTATIVE tie
included) or a failure. An MNV beside the record is in no store CRISPRme 2.10.0 reads (§4): a
target that needs it needs two indel-path records (the two-indel limit), and a carrier listed for
the sequence its slot would hold without such an MNV is listed for a sequence it does not have, the
known limit of §10, counted as `limit-indel-row-mnv` as a SNP row's carrier is as
`limit-snp-row-mnv` (up to the real-data gates of 2.10.0 it failed). A run of 2.10.1 says, for
each chromosome whose indel log lists an MNV, whether it read the MNVs from the store's MNV file
(the NOTEs of §4, in its `log_verbose.txt`). The check of 2.10.1 takes its model from those NOTEs.
Where the run read no MNV file, it reads the run as above, as 2.10.0's. Where the run read one, an
MNV is a second record of the slot, read by §4's rules for an MNV beside another record: (a) an MNV
only on bases the record deletes changes nothing (the overlap §4 reads the slot without, as for any
allele there); (b) a deletion on bases an MNV replaces is read as the deletion's haplotype; (c) an
MNV and an indel at one POS are read each without the other. An MNV row's carriers are then read
by their phase, and a carrier listed for a sequence its slot does not have through an MNV is no
limit: it fails the check, as `indel-row-mnv-carrier` on an indel row (2.10.0's
`limit-indel-row-mnv`) and as `snp-row-mnv-carrier` on a SNP row (2.10.0's `limit-snp-row-mnv`),
the one class of the SNP-row report that gates. A log that says both NOTEs of one chromosome is
refused (exit 2). The three readings of the shapes HPRC's decomposition leaves (§4, rules 1 to 3)
are read as the rules have them and checked like any other reading, so a run that **lists** a
carrier one of those readings takes off a row fails the check; the other direction — a run that
does not list a carrier a reading keeps on a row — raises nothing that gates: its target is
counted, never demanded. The two classes that counted the readings apart while
they were open, `open-complex-in-deleted` and `open-snp-row-snv-mnv`, are gone with them.
On a slot of rule (c) the check reads the rows as the indel post-analysis does, and its
findings there state the carrier gate's own convention (§5). A target that needs an MNV and another
indel-path record stays the two-indel limit. It runs two ways:

- **Soundness.** Every row block of the integrated results (the highest-CFD, fewest mm+b
  and highest-CRISPR-Bulge blocks) and of the alternative alignments whose variant list
  names an indel or an MNV must be labelled ALT, name one indel-path record (and SNPs),
  all records of the VCF the search read (one whose FILTER it skips is
  `variant-filtered`); its aligned spacer must be the guide with its PAM, its
  mismatches, bulge types and sizes and totals must recount within the budget, no gap may
  fall in the PAM, the PAM must match the searched motif and the REF text must be the
  reference read from the row's start, gapped as the target; its target (gaps removed, PAM
  included) must be the reference with exactly its named variants, read from the reported
  start (the first aligned base's reference coordinate, the insertion's anchor for a base
  an insertion adds, the last replaced base for one a complex record adds), and hold a
  base of its record. Each listed carrier must be a sample of the panel and hold the target
  on a haplotype at that start with every named variant — or, its phase unknown there, be
  listed for its strongest target; a carrier whose slot's alleles overlap the record is
  held to the slot's one reading where §4 gives it, and to the named variants on a slot
  that can be the record's always, and is otherwise counted — and each carrier of the
  record whose haplotype holds it (or whose strongest it is) must be listed: the merge
  never moves a carrier off its sequence's row (its key for an indel or MNV row holds the
  aligned target and, since 2.10.0, the aligned spacer, so a PUTATIVE carrier stays on the
  alignment it was resolved on). An ALT-origin block that names no variant is reported. A
  sites-only VCF genotypes nobody, and a sites-only dataset's rows list no carrier (§4): a
  row that lists none for a record a sites-only VCF holds is checked but for its carriers,
  each record deciding for itself, so that beside a genotyped dataset (the default index
  with `hg38_mega`) the genotyped dataset's rows are checked in full. A row that names an
  earlier SNP record of a split site, which the documented limit says the stores do not
  hold, is a note: the record is real and the target is checked with it.
- **Completeness (the real-data brute force).** For every indel and MNV record of the VCF
  in the checked region, each carrier's known slots around it are written with their
  known alleles (a target that touches a call of unknown phase is the PUTATIVE rule's, and
  no other target depends on where such a call is), identical sequences are aligned once,
  and every in-budget alignment on both strands with the PAM that holds a base the record
  changes (for a pure deletion, the bases on both sides of it — a target wholly in a flank
  is reference or SNP sequence and gives no indel row) is mapped to the reference and
  required to be reported for that sample by rows no worse than its best alignment by the
  merge's own sort keys — a fewest-mm+b block whose key under `--sorting-criteria`
  (mm+bulges, then mm, by default) is at most the least of the target's alignments', and a
  highest-CFD block of at least its CFD that, where the two print the same three decimals,
  has a key no greater than the least of the target's alignments of that CFD (the CFD file
  sorts on the CFD, then on the same criteria; where a run names
  `--sorting-criteria-scoring`, which a later branch hands the CFD file, a tie no worse
  under either is accepted) — since the merge keeps, of the rows of one site, variant list
  and carrier set, the first by each file's order (§4): the rows that list the sample with
  exactly that target and variants, whose fold groups (the rows of their site naming those
  variants with one of their carrier sets, which two alignments of one target with one
  carrier set always share) are together no worse, or rows of its site naming the same
  variants with the target's own carrier sets that are together no worse (a PUTATIVE
  co-carrier listed on some of the target's alignments only splits them between two carrier
  sets, §4, each set's block its best: the alignment of the fewest edits can stand in one
  and the one of the highest CFD in the other) — every
  carrier both the documented reading and its own haplotypes list for it, and besides them
  only carriers either lists or the reading leaves open (the documented reading only
  classifies: a carrier it would list against the carrier's haplotypes vetoes no fold; a
  carrier whose slot overlaps the record is never required, and allowed where its slot,
  read as §4 reads it, holds the target, or, a slot with no reading, where the reading
  lists it or leaves it open). The fold key holds no strand, while one target's alignments
  share theirs, so a fold group is taken on one strand: a fold across strands loses another
  target. The merge's later keys (the Cluster Position, the carrier count, the aligned text)
  only order alignments equal in all of these and are not compared. The merge sorts on the
  CFD of a row's own alignment, written to three decimals (the results' `CFD_score_ALT`;
  their `CFD_score` prints the higher of the REF and ALT scores), so each row's CFD is
  recomputed from its aligned strings and compared at three decimals. A PUTATIVE target is
  the carrier's own: it is held to the alignments under which the rule picks it for that
  carrier, and a target the rule ties with another to its own best. The site is the cluster
  position on the haplotype carrying the record: CRISPRitz's Cluster Position (the start
  moved to the PAM's fixed end, shared by every alignment of one PAM site) plus the rank of
  the row's first base among the bases an insertion adds, as the merge compares rows that
  start inside one insertion; a row whose own target is not at its start stands for no
  other alignment. A target that needs a second indel-path record is demanded, as the
  window's target of the same bases, start and variants, exactly when CRISPRme's reading of
  the slot against that target holds (from its first base on or up to its last, through the
  record: it then keeps the carrier), and is the two-indel limit otherwise. A target
  touching a call of unknown phase is demanded as the sample's strongest (a base on the
  record's own REF span is no choice, as above). A target that an overlap zone of the
  carrier's slot changes on some reading and not on another is counted, not demanded. A
  run that writes no alternative alignments (`.alt_mode` = `no-alt-alignments`: by default
  a population-level run, as the chr22 self-test's are, whatever `--ci-cd-test` says)
  keeps one row per merge cluster: there the target's cluster — the integrated row with a
  block within `--merge` bp of its Cluster Position, or of one that the rows CRISPRme can
  write chain to it, each within `--merge` bp of the next, as the merge clusters: its
  reference rows, its SNP rows (in the mode the run ran, its `.search_mode`:
  population-level the worst case of each alignment over each dataset's SNP alleles that
  CRISPRme's stores hold, per sample only the haplotypes individuals hold) and the targets
  some carrier of an indel-path record holds (the per-carrier resolution gives no row for a
  raw target no carrier holds, nor for one that needs two indel-path records; a slot whose
  overlap §4 reads it without is read so, as a clean slot, one §4 takes off gives none; a
  sites-only dataset's rows are the worst case of each alignment of its window, the
  record's ALT written verbatim and a SNV coded only off its REF span, and a record that a
  genotyped and a sites-only dataset both hold gives the rows of both, whichever record's
  work reads it first), every record the chain reaches read, up to 3 kb either side (a
  chain still going there with no row as good as the target is the checker's own coverage
  gap, `coverage-chain-limit`, not a miss) — must be reported with a fewest-mm+b block of
  no more edits than the target's best alignment by the first sorting criterion (the merge
  picks between a cluster's reference and variant rows on mm+bulges, or the CFD, alone)
  and a highest-CFD block of at least its CFD (each row's recomputed from its own aligned
  strings, the value the merge sorts on). The rows CRISPRme may write or not, which no
  documented rule settles (the one-record reading of an overlap §4 does not cover, a target
  an overlap zone of two other alleles of a slot changes, on any reading of the zone, a
  target of a slot read without its overlap that touches a call of unknown phase, a target
  through an SNV its stores read otherwise, a per-sample run's capped windows' greedy rows,
  which §5's known limit writes on the classic dictionary path only, a per-sample SNP
  target of a slot that also holds an indel touching it, which 2.10.0 writes only where its
  reading of the slot through a repeat keeps the carrier, and a sites-only dataset's row
  through one of its SNVs outside `PASS` and `.`), are followed only when the rows it
  writes reach no row as good as the target, and never one that needs a second indel-path
  record: a cluster reached only through them is counted under their cause's class
  (`limit-capped-window`, the checker's `coverage-snp-row-indel` and
  `limit-filtered-record` for the last three), neither passed nor failed. A record only
  sites-only VCFs hold is carried by nobody: it is counted, not demanded; so is one whose
  FILTER the search skips (`limit-filtered-record`).

The check's inputs must be the search's: where the run's own record of them says otherwise
(its `.Params.txt` budget, PAM and variant datasets — one VCF per dataset must hold each
chromosome checked; a search without bulges records `Genome_idx None` whatever it searched,
and its datasets are then the lines of the `--vcf` list its command line names, read in its
working directory —, a guide its `.guides.txt` does not hold, a `--samples` other than its
`.sampleID.txt`, an `--analysis` other than its `.search_mode`, which records the mode the
search ran whatever chose it), the run is refused (exit 2), as is a search of two genotyped
datasets that share samples, a run whose records contradict each other, and one that does
not record what the check needs (completeness: whether it wrote alternative alignments and,
where it wrote none, its mode, which `--analysis` can give). It models a search that read
each genotyped dataset's genotypes (its genotype store, or classic dictionaries), as every
index CRISPRme installs or builds with `--samplesID` does; an install without them
(`download --what index --no-genotypes`) searches population-level and lists every carrier
of an indel on a SNP+indel row, with or without its SNPs (§4). Such a search records it:
in any mode its `log_verbose.txt`, the pipeline's stdout kept in the result folder, holds
the SNP post-analysis's `Registry-only install for <chrom>: ...` line for the dataset
(`hg38_mega`'s aggregate registry prints that line too, marked `(aggregate info_af
registry`, and is not counted), and one made with `--per-sample` writes `.search_mode`
population-level beside `--per-sample`, which `complete-search` does only there or where
every dataset it searches is sites-only; given a genotyped VCF, the check refuses either
(exit 2). Without that line (a result folder without its `log_verbose.txt`, or a dataset
its SNP post-analysis never read), a run made with `--population-level` or no mode flag
records nothing else that tells it apart (its `.search_mode`, `.command_line.txt` and
`.Params.txt` read as a search that read the store; the warning goes to the terminal only):
such a run is not to be checked.

The SNP-only rows of a per-sample run can be checked report-only (`--snp-rows report`): their
strings, their target and that each named variant lies in it, their listed carriers, and the phased
carriers a row of their site leaves out, each carrier read as §4 reads a SNP row's carriers — an
individual with an SNV call of unknown phase in the target, or with an alt of a line of several ALTs
whose number the genotypes cannot tie (a dictionary of raw numbers; read as one copy on an unknown
slot), is listed for every non-empty subset of its variants there (`limit-snp-row-unphased`); the
merge joins the carriers of a site's SNP rows of one variant list (its key for a SNP row is the
Cluster Position and the variants, no alignment), so a carrier may be listed for another alignment
of the site its slot holds; and since 2.10.0 a carrier whose slot of the row's SNPs holds an indel
of the phased store that changes the target is dropped unless its own bases still read the target,
from the first base on or up to the last, through the row's SNPs (kept too where that indel's call
cannot be tied to the slot, PUTATIVE, or where it sits at a named SNP's position, a phasing
artefact), and a slot whose bases cannot be read (an indel near it whose slot is unknown, two
records of one base, a base whose allele its calls leave unknown) leaves the row. Listing a carrier
the rule drops is reported (`snp-row-indel-carrier`), an MNV the store does not hold is
`limit-snp-row-mnv`. Where the run read the store's MNV file (2.10.1) its MNVs are read as its
indels are, and listing a carrier that an MNV on its slot takes off gates (`snp-row-mnv-carrier`,
the one class of the report that does); an MNV over the base of an SNV the row names is read base
by base (§4, rule 2), its own position included, where an indel there stays a phasing artefact.
Population-level SNP rows are a documented worst-case union and are out of scope.

It does not check the `CFD_score_REF`/`_ALT`, `CFD_risk_score` and CRISPR-Bulge columns or
which row the CRISPR-Bulge block keeps, `Variant_info_spacer+PAM`, `PAM_creation`, the seed
counts, `Variant_MAF`, `Variant_rsID`, `Other_motifs`, `Not_found_in_REF` or the
annotations, nor a row's own `CFD_score` against its alignment, nor whether an alternative
alignment is one the merge should have folded into a better one of the same target (a
redundant fold). A variant numbered at the wrong place in `Variant_info_spacer+PAM`, or a
redundant alternative alignment, so passes the check: the unit tests and the SNP+indel
oracle's planted sites check them (§10). The panel is the samples
list; CRISPRme's input validator refuses one that leaves out a sample of the VCF, so on a
run it accepts it is every sample of the VCF.

The documented limits — the last record of a split multi-allelic site, two indel-path records in one
target, a PUTATIVE carrier listed for its strongest target, a site within one target of a contig's
end, a record whose FILTER the search skips — and the slots the VCF leaves without a sequence are
listed with their carriers under their own class and do not fail the check, as do the checker's own
coverage gaps (a carrier the PUTATIVE rule resolves with more than 10 positions within a target's
reach of the record, off its REF span, where its alleles allow two bases, whose targets touching a
call of unknown phase it does not enumerate, `coverage-putative-cap`; a population-level cluster
that runs past the 3 kb either side its chain follows, `coverage-chain-limit`; a slot whose overlap
zones near a record have more readings than it tries for the targets only such readings hold, which
it counts and never demands, `coverage-overlap-cap`; a per-sample cluster reached only through a SNP
target of a slot with an indel touching it, `coverage-snp-row-indel`; a VCF read without a `.tbi`
that holds a deletion longer than the 20 kb such a read looks back, `coverage-unindexed-long-ref`);
a row on a chromosome no VCF covers, a table line shorter than its header and a window holding N are
reported. A target all of whose carriers are documented limits is demanded of no one, so a row that
lists only them is not missed when it is lost: each completeness limit line says how many of its
carriers a row naming the record lists, and that count changes then, without failing the check (the
documented reading of those slots, "stays listed" and "the last record", is not modeled into a
gating demand).

Measured on 2.10.0 itself (its code over the 2.8.1 image with CRISPRitz 2.10.0; every index built by
`build-index-only` with it, of format 2, on fake-indel windows of 30/30; each search from a clean
environment, as the HPC route runs it), chr22 of the HGDP + 1000 Genomes panel (4,091 samples), the
README guide, NRG, 4 mismatches, 1 DNA and 1 RNA bulge: soundness and completeness pass in both
analysis modes (the two, with the per-sample run's SNP-row report, about 2.5 min with `--jobs 16`),
its limits 8 two-indel targets, 4 records whose carriers' slots hold overlapping alleles where a
target reads and the checker's coverage gap for one carrier's slot near two records
(`coverage-putative-cap`: in the IGL locus, it holds two ALTs of one position at more than 10
positions there), and no split-site target, every allele of a split site being coded; so do NRR and
the TRAC guide per sample (19 and 20 two-indel targets, 8 overlapping records each), SaCas9's 21-nt
`CACTTTGGGAGGCCGAGGCGG` with `NNGRRT` per sample at 2 mismatches without bulges (the 2,103 carrier
targets that start at the first base of a window of 25/27, which an index of format 1 loses,
reported; 22 two-indel targets, 7 overlapping records) and at 4 + 1 + 1 (no target past its window:
the targets of the 16 records that ran past a window of 25/27, held by no index there and counted
for their 2,121 carrier listings, reported; two-indel targets at 66 records, overlapping alleles at
22), three repeat-rich guides (VEGFA site 3 `GGTGAGTGAGTGTGTGCGTG`, EMX1 `GAGTCCGAGCAGAAGAAGAA`,
VEGFA site 1 `GGGTGGGGGGAGTTTGCTCC`) per sample and population-level (per sample 8,289 notes where a
listed carrier's slot, read as §4 reads it, holds the target, 1,082 row blocks and 1,457 records
with overlapping alleles, 1,284 two-indel targets; population-level 163 notes, 70 row blocks and the
same 1,457 records, 271 two-indel targets), the HPRC chr22 panel (9,125 MNVs, 4.5% of its calls with
a missing allele) and a copy of it with every fourth sample unphased, both modes (3 row blocks of an
MNV whose carrier CRISPRme resolves PUTATIVE, as it documents; 6 two-indel targets; 17 and 26
windows across N; the checker's coverage gap for 21 records of the unphased copy, carriers resolved
PUTATIVE with more than 10 positions of two possible bases within a target's reach), and the default
index beside the sites-only `hg38_mega`, both modes (2,254,806 and 666 row blocks of `hg38_mega`
list no carrier and are checked as rows, each naming SNVs of `hg38_mega`'s VCF whose FILTER passes,
per sample 615,803 lines of the alternative alignments at one (AT)n repeat,
chr22:24,238,700-24,238,900, where `hg38_mega` lists several SNVs and indels at almost every
position; completeness counts the 127,735 indel records of chr22 only `hg38_mega` holds and the
32,178 the search skips for their FILTER; 19 and 9 two-indel targets, 8 overlapping records; so
measured before the sites-only density guard of §5, which withholds the repeat's densest windows:
with it, beside the mega the recipe of §2 rebuilt, 85,953 and 689 such row blocks, 11,414 lines at
the repeat, the same 127,735 records and none skipped, its build input holding only `PASS` records,
and the same two-indel targets and overlapping records); each read as a run of 2.10.0 from its own
records (every allele, a store of `PASS` and `.`, an INDELS index of format 2, fake-indel windows of
30/30), as is the README per-sample search with 2.10.0's code on the indexes of CRISPRitz 2.9.1 (the
last record of a split site, a store of every FILTER, which its log notes, format 1, windows of
25/27), which passes too, its limits those above and 4 `limit-last-alt-wins` lines. The genotyped
panels of these configurations have no FILTER other than `.` (HGDP + 1000 Genomes, HPRC) or `PASS`
(the self-test's 1000 Genomes); the SNP+indel oracle with the second deletions of its sites O and Q,
the insertion of Y1 and an MNV marked `LowQual`, searched through the real CLI, passes in both
modes, and fails where the run read a store of every FILTER, as one written before 2.10.0 is (14 and
6 gating findings: S21 and S39 left off); the same world searched with `CRISPRME_INDEL_SNP=0` is
refused in both modes (an earlier version of the check, which read it as a default run, gave
166 and 77 gating findings). On the documented chr22 self-test (`complete-test`, as CI runs it)
soundness passes every benchmark, the 5′ Cas12a PAM included, and completeness of `cas9_sg1617`
(population-level, its `.search_mode`) passes: CI's step, replayed verbatim, passes there (about
4 min on 4 processes). The SNP+indel
oracle passes in both profiles and both modes, with no known defect left to list. The negative
control fails as before: on the released 2.8.1's searches of the README guide soundness reports
exactly the four rows per mode whose first aligned base is one an insertion adds, and nothing else,
and completeness reports their 1,306 carrier targets missing at the right coordinate per sample
(and, population-level, the one such row placed more than `--merge` bp past its cluster), the run
read as one of 2.8.1. Measured with an earlier version of the check, on this release's indel fixes
over the released 2.8.1 image (indexes of format 1), which gives those 2.8.1 searches the same
findings: completeness of `cas12a_hbg` on the self-test passes, removing the 5 indel rows of
`cas9_sg1617` is caught at each of their 5 clusters, and CI's step fails on 2.8.1's self-test; the
README guide and ACTGAAATCTGTAAGCAGGC without bulges (4 mismatches, both modes; the second's 3 indel
row blocks) pass. Corrupting rows of the README per-sample run — the start moved by one base, a REF
base, the bulge count, a non-carrier added, a carrier dropped, the strand flipped, a target base —
is caught on 8 of 8 rows of each class in the integrated table and in the alternative alignments. On
the 2.8.0 run soundness reports 10,093 row blocks per sample, among them the alternative alignment
at chr22:22322768 that paired an insertion's only carrier with SNP alleles other individuals carry
and two rows that list a carrier whose slot holds a second deletion inside the target and a SNV on
the base it deletes, which §4 cannot read through and lists on no row, and completeness 1,425
carrier targets, 109 of them met only through a fold into a phantom row, 5 listed only by rows whose
site has no fewest-mm+b block with their carriers, and 2 whose target (5 edits, 3 mismatches) the
rows of its site with their carriers hold only as another target of 5 edits and 4 mismatches, which
the merge's fewest file, sorting on mm+bulges and then mm, ranks after it. Genome-wide, soundness of
the 2.8.1 runs of the README guide (per sample and population-level) and of the TRAC guide reports
only that inside-insertion class (1,111, 682 and 1,332 row blocks, 70 to 100 s each with `--jobs
24`), and completeness of the README run reports the same class again, as carrier targets missing at
the right coordinate (63,651 carrier targets of 348 records, each a carrier of a 2.8.1 row of the
same record placed past its anchor, and 4 whose target at the anchor lost its highest-CFD block to
such a row at its Cluster Position), and nothing else that gates (about an hour on 40 processes of a
loaded node: a background job, not the release gate). The SNP-row report finds no listing the
documented rules do not explain on 2.10.0's per-sample runs above, but beside `hg38_mega`, where 144
SNP row blocks (65 lines of the alternative alignments, at 51 sites of chr22; 60 blocks at 23 sites
on the indexes of CRISPRitz 2.9.1) name only an HGDP + 1000 Genomes SNP and list its carriers for a
target that holds more variant bases than that: the merge, whose key for a SNP row is the Cluster
Position and the variant list, keeps `hg38_mega`'s worst-case alignment of the site under them. On
2.8.1's per-sample run its 30 row blocks list carriers whose slot of the SNP holds an indel that
changes the target, which 2.10.0 drops. On the runs of this release's indel fixes over 2.8.1
(indexes of format 1) the checker's CFD of a row's own alignment was the `CFD_score_ALT` the runs
printed on every one of their 46,626 indel row blocks, and on all but 14 of about 2.4 million SNP
and REF blocks (each a value at a x.xxx5 rounding boundary, which the comparison gives the benefit
of the doubt); the same input gives the same findings byte for byte (and did on a fresh run of
2.10.0). It found three CRISPRme defects that 2.10.0 fixes. The merge keyed an indel row by Cluster
Position, variant list and aligned target, not the aligned spacer, so an unphased carrier resolved
on an alignment where its SNP falls in a DNA bulge (CFD picks the reference base there) was listed
on another alignment of the same aligned target whose column there faces the guide's base, which the
carrier carries — a weaker target than its strongest (the SNP+indel oracle's site U, S19; and in a
synthetic world of partly phased carriers searched through the real CLI, a carrier phased for the
deletion and unphased for the SNP, which 2.10.0's code passes). A search whose targets reach 27 nt
(SaCas9's 21-nt guide and 6-nt PAM) lost, on an INDELS index of format 1, those that start at a
fake-indel window's first base (of 25/27; chr22, `CACTTTGGGAGGCCGAGGCGG` with `NNGRRT`, 2
mismatches, per sample: 2,103 carrier targets at 6 records, 2,088 of them the insertion
chr22:17325232 A>AT's; an SpCas9 target, 24 nt at most here, never starts there holding its record),
which an index of format 2 holds: the same search of indexes 2.10.0 built reports them all, its row
at chr22:17325206 (+) listing the insertion's 2,088 carriers. And the phased indel store kept every
indel whatever its FILTER, so a carrier was taken off a target, and off a SNP row, for an indel no
fake-indel window of the search holds (the oracle's sites O, Q and Y1 above). It also showed a
reading no text then documented (§2 does now): `hg38_mega`'s SNP rows name SNVs whose FILTER is not
`PASS` (on the index 2.8.1 published also earlier records of split sites: 58 split sites of chr22,
57 of them a `PASS` record before a later `PASS` one), where its indel rows and indel log follow
CRISPRitz's enricher. The variant genome CRISPRitz 2.10.0 builds from that VCF holds no such SNV,
but a registry read from every record of the VCF lists every ALT of a position and a sites-only
dataset's SNP row substitutes each: the fresh per-sample search beside it names one of the 74,025
SNVs of chr22 outside `PASS` that no passing record of either VCF holds in 1 integrated row and
3,434 alternative alignments (chr22:12810728 (−), chr22_12810729_T_C, `ExcHet`, beside the `PASS`
T>A the genome codes), the population-level one in none. The registry of the mega rebuilt for
2.10.0 lists only the records its genome codes (§2), so its rows name none.
`test/indel_snp_oracle/run_oracle.sh` runs the checker beside `oracle.py check` in both profiles,
`validate-benchmarks.yml` runs it on the chr22 self-test output after `validate-test`, and
`docs/RELEASE_CHECKLIST.md` makes it a release gate.

What the fake-indel windows of 30/30 (§4) change was measured against the same searches on
windows of 25/27 (2.10.0's code before the change, its CRISPRitz writing 2.9.1's windows),
on chr22 of HGDP + 1000 Genomes, each dataset enriched anew and every index built by
`build-index-only`. Where no target of the search reaches past a window of 25/27 they give
the same rows, line for line: the README guide (NRG per sample and population-level, NRR),
the TRAC guide, the three repeat-rich guides population-level, HPRC chr22 and its unphased
copy in both modes, the default index beside `hg38_mega` population-level, SaCas9's 21-nt
guide at 2 mismatches, CEP290's two 22-nt `NNGRRN` guides at 4 mismatches without bulges and
with 1 + 1 (the check counts none of their targets past a window of 25/27) and HBB's 23-nt
Cas12a guide at 4 mismatches without bulges, with 1 + 1 and with 2 DNA bulges. Per sample
the three guides and the index beside `hg38_mega` give the same integrated rows, and the
same alternative alignments but for their CRISPR-Bulge columns: 8 of 93,753 lines (a score's
sixth digit once; seven times the CRISPR-Bulge block naming another of a site's near-tied
alignments) and 5,303 of 762,645 (5,133 the same scores printed in another format, 69 a
score's sixth digit, 101 the block). The model scores in float32 a batch of targets at a
time, and a target's score takes its last digits from the batch and the threads (one pair of
the three guides', alone and in batches of 1 to 20,000 on 1, 8 and the default threads:
4.61037e-14 to 4.61042e-14, 4.61038e-14 in the run on 25/27). Elsewhere every line that
changed is a target such windows held in no index, whose
carriers the check counted under `limit-window-reach` on them, or a line of the site it
joins: a row of its own or an alternative alignment of a site whose rows then count it in
`Other_motifs` (twice the site's row itself, the row it headed listed among the alternative
alignments; once the better alignment of a target whose 25/27 row was a worse one; once a
site's block of fewest mismatches and bulges, and with it the place, between two equal
bases, of a bulge in three alternative alignments of that site). The records so recovered,
and their carrier listings: SaCas9's 21-nt guide 16 and 2,121 at 4 + 1 + 1, 48 and 2,728 at
3 + 2 + 0, 3 and 2,098 at 2 + 1 + 1; its 22-nt form (`G` before it) at 2 mismatches 7 and
2,106 without bulges, 36 and 2,951 with 1 + 1, 39 and 9,956 with 2 DNA bulges; its 23-nt
form (`AG`) 20 and 2,596, 66 and 10,924, 42 and 10,093; a 23-nt Cas12a guide of the same Alu
(`TTTG` `GGAGGCCGAGGCGGGCGGATCAC`), 2 mismatches and 2 DNA bulges, 23 and 271. At 30/30 each
passes the check (0 gating) with no `limit-window-reach` line, and the general K=8 index
(`--prune-pam`) gives the dedicated `NNGRRT` index's rows for the 21-nt guide at 2 + 1 + 1,
byte for byte, on either width; at the window's design point itself, a site of 29 bases (the
same guide's 21 nt and CjCas9's 8-nt `NNNNRYAC`) with 2 mismatches and 2 DNA bulges, 31 bases
in all, the general index gives a dedicated `NNNNRYAC` index's rows byte for byte, and both
pass the check with no `limit-window-reach` line, where the same search on 25/27 says that its
targets need more than the windows hold and the check counts 6 records (22 carrier listings)
past them, which 30/30 reports (three rows of their own, an alternative alignment of a site
whose other 7 lines then count it in `Other_motifs`, and two held by rows the 25/27 run wrote
too); the 23-nt SaCas9 guide at 3 DNA bulges, 32 bases, past what 30/30 holds, says so on its
console, in `Indel_window_note` and in its log, and the check
counts its targets past the window under `limit-window-reach` (10 records, 1,910 carrier
listings).

This establishes that the engine **does not miss** off-targets relative to
exhaustive search. It does **not** validate the *scoring* models' predictive
accuracy against experimental cleavage — a regulatory-grade package should add a
retrospective comparison of CFD/CRISPR-Bulge ranking to experimental off-target
assays (e.g. GUIDE-seq / CIRCLE-seq / targeted amplicon or rhAMP-Seq).

---

## 9. PAM-less indexes and dynamic PAM filtering

A CRISPRitz index is built for one PAM. The PAM is matched against the genome at build
time, only the surviving sites enter the ternary search tree, and the PAM region itself is
stored as a flank beside each guide. An index therefore answers its own PAM and, pruned
(below), a PAM its own holds, and no other: an NRG index serves an NGG search, but an NGG
index cannot serve an NRG one, so searching NRG and NGA over the same genome means building
and storing two dedicated indexes, or one NRR index, or a PAM-less one.

A **PAM-less** index is built with an all-`N` PAM (`PAMs/20bp-NNN-NO-PAM.txt`), which
constrains nothing, so every guide-length window enters the tree and the stored flank is
the raw genomic sequence. `--prune-pam` then supplies the real PAM at search time and
discards a leaf whose stored flank cannot match it — at the moment the leaf is reached,
before it is written out.

**Validity.** A search PAM of length *L* is served by a stored flank of width *K* when *L ≤ K* and
the flank is on the PAM's side of the guide. The flank lies where the PAM file the index was built
from puts the PAM (the 3′ side for `PAMs/20bp-NNN-NO-PAM.txt` and every published PAM-less index),
and the engine reads it on the side the search's PAM file names, so a 5′ search of a 3′-built index
finds nothing at all. A dedicated index is named after its PAM by PAM files of both sides alike
(`N…NTTTV 4` and the 5′ Cas12a file both build `TTTV_<N>_<genome>`), and read on the wrong side it
reports sites that are not there. CRISPRme therefore takes any index only for a PAM on the side it
was built for: the side the header of its `.bin` files records, for an index of format 2 (below),
else the one recorded in its `.pam_build` (written by `build-index-only`, and by a search that
builds an index). A dedicated index of format 1 without one is used as before. A PAM-less index
without one is taken for a 3′ build at the published widths, 3 and 8 (2.8.1's K = 8 archive,
`NNNNNNNN_3_hg38` in `lucapinello/crisprme-data-general-index`, has no `.pam_build`; 2.10.0's
`20-NNNNNNNN_3_hg38` says its side in its name, its `.bin` headers and its `.pam_build`), or under
the search PAM's own name, and at no other width: a search before 2.8.1
built one of any width from a 5′ PAM file and recorded nothing. A search, and `build-index-only`,
build an index under a name that says its side (since 2.10.0; **Index names** below), so an index of
the older name for the other side is left beside it, and never searched for this side;
`build-index-only` does not record a PAM file over an index recorded for the other side, nor a 3′
one over an unrecorded PAM-less index of another width. The search PAM is widened to *K* with `N`s
on the distal side (the end for a 3′ PAM, the front for a 5′ PAM), and a leaf is rejected when, at
any position the real PAM covers, the stored and requested IUPAC codes share no nucleotide. Pad
positions are not tested at all: they state no requirement, and a stored genomic `N` intersects
nothing, so testing one would reject a target that a dedicated index of the real width keeps. At
*L = K*, on the same side, the pad is empty and the geometry is exactly a dedicated index's.

**A dedicated index of a broader PAM.** A dedicated index stores, as its flank, the concrete
bases of every site of its own PAM, so it holds every site of a PAM its own holds at each
position: an NRR index those of NGG, NAG, NGA, NAA and NRG; an NRG index those of NGG and
NAG. `--prune-pam` narrows it to the search PAM the same way (the two are as long, so there is
no pad), and since 2.10.0 CRISPRme takes such an index for a search, under `--prune-pam`, as
it takes a PAM-less one: the search PAM's own index first, then a dedicated one of a PAM that
holds it (of two, the narrower PAM, NRG before NRR for NGG), then a PAM-less one. Of the
PAM-less ones, the narrowest flank, as before. The side rule above applies to it as to a
PAM-less index: a record, or else a 3′ build at the published widths.

**Index names.** An index was named `<PAM>_<N>_<genome>[+<dataset>]`, which says neither the
guide length it was built for nor the side of its PAM, so a 3′ and a 5′ build of one motif, or
builds for two guide lengths, took one name, and the second stopped on the first. Since 2.10.0
an index is built under a name that carries both, in the order of the target on the strand:
`<guide>-<PAM>_<N>_…` for a 3′ PAM (`20-NRR_3_hg38`), `<PAM>-<guide>_<N>_…` for a 5′ one
(`TTTV-23_3_hg38`), its INDELS index `<name>_INDELS`. `build-index-only` and a search name what
they build so (the engine writes the older name, in a build folder, and the index is renamed
into place). The name records the side as a `.pam_build` does, ahead of one, so such an index
needs none: CRISPRme takes it only for a search of the side its name says, at any flank width
the rules above allow on that side. It reads the guide length from the trees as before, and of
one index under both names takes the newer. An index under the older name is read as before:
`build-index-only` keeps one in place that records this side and this guide length (or no side,
by the rules above), and builds beside one that records another, whose refusal of 2.8.1 said
to build in another working directory; one whose side its record leaves open (an all-`N` one
of a width but 3 and 8, for a 3′ PAM file) is refused, with the name of each side that
records it.

**Pruning by itself.** Since 2.10.0 a search prunes, as if `--prune-pam` was given, whenever
no installed index serves it unpruned and one of these does: a wider all-`N` one, or a
dedicated one of a PAM that holds the search's. It says so first, naming the index that needs
it ("no installed reference index of hg38 serves PAM NGG unpruned, and 20-NRR_3_hg38 serves it
pruned to it at leaf time: searching with --prune-pam, as if it was given"): a search from the
command line on its console, one from the web, which has none, in its `log_verbose.txt`. The
run's record of the indexes it searched (`.indexes_searched.txt` in the result folder, beside
the parameters: `Reference_index`, `Variant_index:<dataset>`, `Prune_pam auto`;
`indexes_searched.txt` in the report's zip) and the report's summary say which index served
it. Before, the search stopped for want of a variant index (and said to pass the flag), or
built a reference index of its PAM from the genome: hours on hg38. Where an index serves the
search unpruned (the PAM's own, or an all-`N` one of its width), the search runs as before,
unpruned; pass `--prune-pam` to prune it anyway. A search with no bulges opens no reference
index, so it neither prunes nor builds one (below).

**Equivalence.** Pruning changes only which leaves are written out, never how a guide is aligned to
the genome, so it cannot move an alignment or a score. Measured genome-wide over HGDP + 1000 Genomes
(4,091 samples, guide `ACTGAAATCTGTAAGCAGGC`, NRG, 4 mismatches + 1 DNA bulge + 1 RNA bulge,
per-sample): a 3-nt-flank PAM-less index with `--prune-pam`, an 8-nt-flank PAM-less index with
`--prune-pam`, and a dedicated NRG index produce **byte-identical** reports: the integrated results
are identical, 182,369 rows each (MD5 `c76f3490` once the licence-gated COSMIC column, empty on the
dedicated arm's fresh install, is set aside; the two PAM-less arms are identical with it, MD5
`c4586f7a`). The same holds for NRR: 386,012 rows each (MD5 `f810dd76`) over a dedicated index, both
PAM-less indexes with `--prune-pam`, and the 3-nt one without it. Those indexes are of format 1,
built by CRISPRitz 2.9.1 or earlier (below). For them it holds at *L = K*, and at *K > L* for a
guide with no site at a contig's very end or start, as this one has none. The build scans a contig
for a PAM only where a whole window of *K* bases fits, so with *K > L* a + strand PAM with 1 to *K −
L* bases after it to the contig's end, and a − strand PAM in the contig's first *K − L* bases, are
not indexed. On hg38 at *K* = 8 that is 145 + 101 NGG and 308 + 241 NRG sites (about 7.5 × 10⁻⁷ of
all), none on a primary chromosome for those PAMs; in two whole-genome searches the 8-nt flank lost
one row each against a dedicated index (27,215 of 27,216 rows for a guide picked for its perfect
match on `chr11_JH159136v1_alt`, and 216,977 of 216,978 for VEGFA site 3 at 5 mismatches). A −
strand PAM exactly *K − L* bases from the start is indexed in the window at the contig's first base,
which CRISPRitz 2.9.1's search read as a window of the + strand, as it read that of a − strand PAM
at a contig's first base (below): it reported that PAM on the + strand at another coordinate.
CRISPRitz 2.10.0's search reads it right, in an index of either format. A search that reads a flank
of format 1 wider than its PAM says so: from the command line on stdout and in the run's
`Params.txt`, from the web in its `log_verbose.txt`; under CRISPRitz 2.9.1 it also says that PAM is
reported on the + strand. N runs inside a contig are not affected by the width. An index of format 2
stores a PAM-less window whose flank runs off the contig, its bases off the contig as `N`, which
matches no PAM base: with `--prune-pam` it returns the rows of a dedicated index of format 2 **built
for the same guide length and budget**, for any 3′ PAM of *L ≤ K*, contig ends included (CRISPRitz's
`docs/INDEX_FORMAT.md`, section 8; through the real CLI on a synthetic genome of sites at contig
ends and N runs, `test/index_format2/check_boundary_rows.py`, an NGG search off an 8-nt flank gives
the dedicated index's 13 rows, where of format 1 it gives 5 of 6). Of two indexes of format 2 built
for one guide length, the one of the larger budget returns a superset of the other's rows. Neither
holds across guide lengths (below). On the indexes of 2.10.0 (format 2) the release gate measured
the equivalence again, with the guide and budget of the first measurement above, each pruned search
given a library of the one index it prunes: NRG 183,207 rows each over the dedicated index, the
general index and the NRR index pruned to NRG; NRR 387,782 over the dedicated index and the general
index; NGG 85,347 over the dedicated index and the NRR index pruned to NGG; in each group every data
file is identical but the records that name the index searched and the reports' dates (§11).

**Genomic `N`.** This equivalence needs engine support, not just a filter. A genomic `N`
is stored as a code that intersects nothing, so it fails a PAM match at every position; a
PAM-less index of width *K* stores a wider flank than a dedicated index of a shorter PAM
and so is more exposed to one. Three separate gates acted on that — the build-time PAM
scan, the discard of any window containing an `N`, and the prune test itself — and the
effect is concentrated on the synthetic indel genome, which is `N`-separated roughly every
57 bases with CRISPRitz 2.9.1's windows of 25/27 (65 with 2.10.0's of 30/30, §4: on chr22 of
HGDP + 1000 Genomes, 13,693,118 and 15,617,574 bases and 240,557 `N` runs): a width-31
window admitted 34,690,315 start positions on one contig against a width-26 window's
41,454,105, so **16.3%** were invisible to a wider index. Real assembly
`N` sits in megabase gaps where nothing matches, which is why reference and SNP searches
were never affected. CRISPRitz now keeps a target whose stored PAM/flank region holds an
`N` and lets the search PAM decide, exactly as a dedicated index does.

An index built before CRISPRitz 2.9.1 (CRISPRme 2.8.0 and earlier) lacks every target whose
flank holds an `N`, and searched with `--prune-pam` for a PAM narrower than its flank it misses
the sites whose flank holds an `N` past the PAM (3 of 36 rows on a synthetic genome, 2.6 % of
the indel rows on chr22). Its `.pam_build` has the same format, but its trees tell: one built
since stores an `N` (a 0 nibble) in the flank of a target beside one, and no earlier build does.
A search that reads such an index wider than its PAM warns of it beside its note of the flank
(it reads the smallest tree of a contig whose sequence holds an `N`, and of the INDELS index
one of several indel windows), and goes on.

**Contig ends and N runs.** CRISPRitz writes an index in one of two formats (its
`docs/INDEX_FORMAT.md`). Up to 2.9.1 it writes **format 1**, which every index published until the
rebuild for CRISPRme 2.10.0 is; from 2.10.0, the CRISPRitz CRISPRme 2.10.0 installs, it
writes **format 2**, whose `.bin` files open with a header that records the format, the build PAM,
its side, the guide length and the budget. The limits of this paragraph are those of format 1, for
every index, dedicated or PAM-less, at any width. An index of format 1 of budget *N* holds a window
of the guide, the PAM and *N* more bases, and the build drops a window that holds an `N` or runs
past the contig's start, so it cannot report a site whose guide lies within *N − 1* bases of a
contig start, a contig end or an `N` run, even a perfect match; a search without bulges, which scans
the FASTA, reports it (and, since 2.10.0, neither looks for nor builds a reference index, nor a
variant index where the whole enriched genome is there to scan: it built `<PAM>_1_<genome>`, which
nothing read). A variant search without bulges on an install without its whole enriched genome (a
download) searches the variant index instead, so its SNP variant rows have this limit too: of such a
site it reports the reference version, from the scan of the reference FASTA, when that is within the
search's mismatches, and not the variant version or its carriers. So an index of a larger budget is
not a strict superset of a smaller one: a search that asks for more bulges can return fewer such
sites. For `NRG_3_hg38` that is 546 + strand and 504 − strand PAM sites over hg38's 1,580 stretches
between `N` runs; of the 1,050 such NRG sites (535 on primary contigs), none lies within 4
mismatches of the nine guides checked (TRAC, `ACTGAAATCTGTAAGCAGGC`, BCL11A sg1617, EMX1, HBG1,
CCR5, VEGFA site 3, FANCF and HEK4), and 9 of 20,000 random 20-mers have one at up to 4 mismatches.
The exposure that matters is a guide whose own on-target sits at such a boundary: its report then
holds no perfect match. Two more limits of CRISPRitz 2.9.1 at contig ends, as measured on hg38: a −
strand PAM at a contig's first base is reported on the + strand at base *N* (11 NGG and 37 NRG
contigs open so, all alt, random or chrUn contigs; the primary chromosomes open with `N`), and a +
strand PAM on a contig's last bases is found by no search, indexed or not (8 NGG and 31 NRG contigs
end so, none a primary chromosome, and no fake-indel contig, which all end in `N`). CRISPRitz 2.10.0
lifts all three. Its search reads a − strand PAM at a contig's first base on the − strand, in an
index of either format; its scan reaches a PAM on a contig's last base, also without an index; and
an index of format 2 keeps every site whose guide lies on the contig with no `N` in it, the pad
of *N* bases being allowed to run off the contig or into an `N`. An alignment is then reported only
where every base it uses exists, so every row is the contig's own bases. On hg38 chr22 and chr1 a
format-2 NGG index returns every row of the format-1 one and 1,827 and 5,512 more, all next to an
`N` run (CRISPRitz's `docs/INDEX_FORMAT.md`, section 11). An index of format 1 keeps the first and
the last limit until it is built again (a search without bulges, which scans the FASTA, finds the
last PAM of a contig at once), and a search of one by CRISPRitz 2.10.0 says so in its
`log_verbose.txt`. CRISPRme 2.8.1 refuses an index of format 2, and 2.8.0 aborts on one; CRISPRme
2.10.0 searches it where the installed CRISPRitz reads it (2.10.0 and later: the `INDEX_FORMAT` of
its `crispritz.py`), and refuses it, naming both, under CRISPRitz 2.9.1. Which sites a contig holds,
which CRISPRme checks to tell a lost `.bin` from a contig with no site, follows the format the index
was built in, read from its own `.bin` files; an index CRISPRme builds records it, with the build
PAM, side, flank and guide length, in its `.index_meta.json` (a sub-index with no `.bin` has no
other record of it).

**Cost.** A PAM-less index is much larger, because no site is excluded at build time. 2.10.0's
general index (an 8-nt flank) is 82.21 GB for the reference against 8.89 GB for the dedicated NRG
index, and 110.91 GB for HGDP + 1000 Genomes against 12.24 GB (download sizes, GB = 10⁹ bytes;
an index archive of 2.10.0 holds no Dictionaries, which the panel's bundle carries); 2.8.1's
`NNN_3` archives were 71.5 and 109.5 GB, against NRG's 8.9 and 27.7 GB, Dictionaries included.
Pruning happens at leaf time, so a PAM-less search is not faster than a dedicated one: the
general index's search took 2.7 times a dedicated NGG index's and 1.9 times the NRR index's
(genome-wide on the published reference indexes, the engine's search on 32 threads). A 3-nt and
an 8-nt flank cost the same search time (every position is a site), which is why 2.10.0
publishes only the 8-nt one, and serves every search of 2.8.1's `NNN_3` with it at the same
speed. The gain is that one index answers many PAMs.

**Guide length.** An index name of the older form carries no guide length (one of the 2.10.0
form says it, **Index names** above); each tree records the one it was built for, as the second
int32 of its `.bin` in format 1 (written by `buildTST` since 2019, whoever built the index),
and in its header in format 2, which is what CRISPRme reads. The engine reads that length only
to offset coordinates and searches any guide it
is given, so past what the tree stores it gives wrong alignments or loses targets, with exit 0.
A search therefore takes an index only where

    built + N >= guide + bDNA + (1 if bRNA > 0, else 0)

with N the number in the index's name. We measured the rule with the real CLI against an index
dedicated to each guide, on a synthetic genome with no site near a contig end or an N run: of
246 cells (built 20, 22 or 23 nt; N 2 to 4; guide 20 to 24 nt; dedicated, all-`N`, and all-`N`
under `--prune-pam`; up to 3 bulges), the 136 inside the rule are byte-identical to the
dedicated index and the 110 outside it all differ, up to an empty result. Another 70 cells, of
variant searches (SNP and indel rows, with no bulges too, through the index) and of a 5′ PAM,
fall on the same side of the rule. So a published 20-nt N = 3 index serves a 21-nt guide at up
to 1 DNA bulge with up to 2 RNA bulges, or at 2 DNA bulges with none, a 22-nt guide at 1 DNA
bulge with none of RNA, or at up to 2 RNA bulges with none of DNA, a 23-nt guide with no bulge
through the index, and no longer guide (the web, whose cap is one number for both bulge types,
`index_fit.bulge_cap`, at up to 1 of each for a 21-nt guide, and none for a longer one). An
index built for this very guide is preferred to one
that merely fits. With none that fits, a search builds its own under a name that says its guide
length (`<guide>-<PAM>_<N>_<genome>`, **Index names** above), beside an index of the older name
`<PAM>_<N>_<genome>` built for another guide, which it stopped on before 2.10.0, as
`build-index-only` did; both leave that index and its `.pam_build` as they are. One of the new
name whose trees were built for another guide than its name says stops either, with an ERROR
that names both lengths and the name that records what it is.
A longer build serves a shorter guide, but, like any deeper index of format 1, it does not hold a
site next to an N run or a contig end that a shallower one does. The rule was measured on
indexes of format 1; on one of format 2 the rows inside it are a dedicated index's away from
contig ends and N runs, but not there: an index built for 20-nt guides holds sites whose 21st
base would lie off the contig or on an `N`, which an index built for 21-nt guides does not, and,
with bulges, a few alignments differ at interior sites too (CRISPRitz's `docs/INDEX_FORMAT.md`,
section 5.1, measures both). So every equivalence above holds between indexes built for the same
guide length; for the rows of a guide length, search an index built for it, which the search
prefers.

**Limits.** The web interface never passes `--prune-pam` itself; its searches prune by themselves as
above. (Before 2.10.0 the flag also required `--index-path`.) (Its PAM list prefers a PAM whose
geometry matches the installed index, but falls back to offering every PAM when none matches, so it
does not itself prevent an unusable pairing; the PAM picker of a PAM-less index offers only the PAMs
that index serves. The search takes a wider all-`N` index for a 3′ PAM only pruned, which it then
does by itself, and never one built for the other side, and when no index serves it and neither the
dataset's VCFs nor its enriched genome are there to build one, it stops with an ERROR that names
what was asked, the variant indexes installed and what to do.) A shorter PAM off a wider flank is
supported for a 3′ PAM only; for a 5′ PAM the engine requires the flank width to equal the PAM
length, and the index must have been built from a 5′ all-`N` PAM file, as its name, the header of
its `.bin` files or its `.pam_build` records (above). The published PAM-less indexes are 3′ builds,
so they serve no 5′ PAM: a Cas12a search needs a dedicated index. Up to 2.8.1 a PAM-less index with
a flank wider than 3 nt, which a release before `--prune-pam` misreads, was published in a
repository of its own (`lucapinello/crisprme-data-general-index`), apart from the others; since
2.10.0 every index, the general one among them, is published in
`lucapinello/crisprme_plus_indices`, the repository of index format 2, which no release before
2.10.0 reads (`docs/PRECOMPUTED_INDEXES.md`).


---

## 10. Known limits of 2.10.0

The limits below are those a user of 2.10.0 can meet, each with its scale where it was measured.
Each is stated where its method is described too. `docs/TROUBLESHOOTING.md` says what a user sees
of them and what to do: §15 for the rows, §14 for the searches above 1 DNA + 1 RNA bulge, §12
for the refusal's advice. The haplotype scan of the dense regions, planned for a release
after 2.10.1 and needing no index rebuild (its engine hooks are in CRISPRitz 2.10.0), is to lift
one of them, in a per-sample search: the searches above 1 DNA + 1 RNA bulge in dense regions. It
writes there the lines the search would write, one indel per fake-indel window, so it leaves the
two-indel limit as it is; where a later release plans a fix for another limit, its item says so.
Of the limits below, 2.10.1 lifts the MNV one where the panel's store holds the MNVs; the rest
it keeps. **2.10.2 keeps them all unchanged** -- it alters no search behaviour -- so every
"2.10.1 does not" below reads as "2.10.2 does not" too; each names the release that last
moved the limit, not the one shipping.

- **Two indels on one haplotype.** A fake-indel window holds one indel, and a carrier is listed on
  an indel row when its own bases read the row's target through the indel, from the target's first
  base on or up to its last (§4). Where a second indel of the carrier's haplotype pushes a SNP the
  row names out of the stretch read, the carrier's own target does not hold that SNP, and it is
  listed on the row all the same. On 1000 Genomes chr22, the search of seven guides at 4 mismatches
  and 2 DNA and 2 RNA bulges, per sample, lists one such carrier: NA20515 on chr22:50,299,296 (+) of
  VEGFA site 1, whose 50,299,313 C>CG pushes the row's 50,299,316 T>G out of its target; no row of
  the 17 chr22 gate runs of this release's development lists one. The release gate's genome-wide
  checks (4 mismatches + 1 DNA + 1 RNA bulge) count listings of this limit (`limit-two-indels`, each
  shape) at sites (chromosome, start, strand) as follows. On HGDP + 1000 Genomes, the three
  repeat-rich guides: 9,059 per sample, at 435 sites, by 3,583 samples (VEGFA site 3 9,022 at 414,
  in GT repeats, EMX1 30 at 20, VEGFA site 1 7 at 1; one alternative alignment of VEGFA site 3 at
  chr2:2,873,200 (+) lists 2,972 carriers so), and 128 at 41 at population level; the README guide
  with NRR: 3 per sample, at 2, and 1 at population level, the same beside the mega; none for the
  README guide with NRG, TRAC, the CEP290 guides, SaCas9's, Cas12a's and the ACTGA guide. On HPRC,
  the README guide with NRR: 1 per sample, none at population level. The carrier's own target can
  also start a repeat unit away from the row's, its bases the row's: on the release gate's
  genome-wide VEGFA site 3 search (B10, per sample, HGDP and 1000 Genomes), HGDP00655 is listed on
  chr1:21,194,250 and 21,194,251 (+) for 21,194,271 GTGT>G, whose slot also holds 21,194,269 GT>G
  inside the target and 21,194,275 GGT>G, which deletes its last base: read up to where that base
  stood, the slot holds the target's bases, and its own target, through both deletions, starts two
  bases before the row. Rebuilt from the VCF (each listed carrier's slot holding the row's indel,
  written with every record of the VCF within 300 bases, where the row's target lies on it), B10's
  9,059 listings split so: in 8,693 (at 260 sites, by 3,558 samples) the slot holds the row's bases
  at the row's place, without a SNP the row names; in 8 (6 carriers at 8 sites) its own target,
  through a second indel in the repeat, starts one to three repeat units (2 to 6 bases) before the
  row's: HGDP00655, and HG01432 on chr16:74,355,612 and 74,355,613 (+), 2 bases before the row's
  start, through two more deletions each; HG01883 on chr22:21,998,423 (+) (6 bases, through a second
  deletion), HGDP00465 on chr5:20,117,008 (+) and NA19475 on chr8:41,582,673 (+) (2 bases each,
  through a second insertion), all VEGFA site 3's in GT repeats, and NA20888 of EMX1 on
  chr3:155,655,439 (+) (3 bases, an AAG repeat, through a second insertion), these four at another
  base of the row's own insertion, so that a row of their own target gives the row's start, the
  insertion's anchor; in 357 the slot holds the row's target at its place with every variant the row
  names (342 of them beside a second indel inside it that the repeat puts back, which the reading
  above keeps by design); and in 1 (NA18640 of EMX1 on chr3:11,818,792 (+)) a second deletion on
  both slots, 11,818,799 GCC>G, takes out two of the target's bases, its 10th and 11th: the slot
  without the row's 11,818,794 G>A holds the row's bases at no place within 80 bases, and the slot
  with it holds 11,818,794 G>C as well (each 0|1: two ALTs of one position on one slot, which no
  sequence holds); why the search lists the carrier was not established. The real-data check counts
  every shape as `limit-two-indels` (§8). The same limit leaves targets unreported: one that a
  haplotype holds only through two or more indel-path records (indels, and on HPRC MNVs too: the
  next item) is not generated (§8, residuals), so no row reports it for that haplotype's carriers.
  The release gate's chr22 checks (`--chrom chr22 --mode both`) count such targets
  (`limit-two-indels`, completeness), here as sites and the (site, sample) listings they leave out.
  On HGDP + 1000 Genomes, which hold no MNV, per sample: the README guide
  with NRR 7 sites (3,425 listings by 1,770 samples, where the search's own indel rows and
  alternative alignments stand at 211 sites of chr22), with NRG 3 (1,725 listings), TRAC 9 (31), the
  ACTGA guide through the general index 2 (3), SaCas9's 21-nt guide 9 (125) at 2 mismatches and no
  bulge and 43 (4,349) at 4 + 1 + 1, and the three repeat-rich guides 343 (25,853 by 4,015 samples,
  against indel rows and alternative alignments at 4,232 sites): VEGFA site 3 305, EMX1 30, VEGFA
  site 1 8; population-level, the README guide 6 with NRR and 3 with NRG, the three repeat-rich
  guides 95; beside the mega, 7 per sample and 4 population-level; on HPRC, the README guide 21 (223
  listings by 110 samples) in either mode, of which 5 (205 listings by 107 samples) through indels
  alone and 16 (18 listings by 8 samples) only through an MNV, 7 of them through MNVs alone; none
  for the CEP290 guides and Cas12a's. Each target's best alignment is at 5 or 6 edits for the README
  guide, TRAC, the ACTGA guide, EMX1, VEGFA site 1 and HPRC, at a CFD of at most 0.0004 for the
  README guide, 0.0025 for TRAC, 0.0243 for EMX1, 0.052 for the ACTGA guide and 0.11 for VEGFA site
  1, and on HPRC of 0 through indels alone (each at 6 edits) and at most 0.0164 through an MNV;
  VEGFA site 3's reach down to 3 edits and up to a CFD of 0.35 (24 sites at 0.1 or more), and two of
  SaCas9's match the guide perfectly. At 6 of the README guide's 7 sites, 20 of HPRC's 21 (each of
  its 5 through indels alone) and 41 of the three repeat-rich guides' 343, no row of the search
  starts within 5 bp; at the others, rows of other carriers or of other targets stand there. Rebuilt
  from the VCF, every carrier of 13 of these targets (at 8 sites of five searches; 2,782 listings)
  holds the target on a haplotype that does not hold it with only one of its indels there, or none;
  so does every carrier of HPRC's 24 targets (223 listings), with only one of the indels and MNVs
  that meet the target, or none. No fix is planned yet: the haplotype scan planned for a later
  release writes the lines the search writes, one indel per window.
- **An MNV beside an indel on one haplotype.** No store of 2.10.0 holds an MNV (its phased
  indel store keeps records whose REF and ALT differ in length, the SNP tiers SNVs, and the indel
  log lists an MNV's carriers with no phase); since 2.10.1 a store that carries its MNV file does
  (§4), and this limit is the remaining case of one that does not. Where no MNV is held, a carrier whose haplotype holding a row's indel
  also holds an MNV that changes the target is listed on the indel row for the target that haplotype
  would hold without the MNV, a sequence it does not have (§4); a SNP row keeps such a carrier too
  (§8, residuals): on HPRC's search of the README guide below, per sample, the real-data check's
  SNP-row report counts 3,334 such listings of SNP rows at 219 sites, by all 232 samples
  (`limit-snp-row-mnv`). Of 2.10.0's panels only HPRC v2.1 has MNVs: 702,193 of the 49,547,631
  records of its VCFs (699,719 of the 12,361,907 records of its indel log; 2.8.1's archives of HPRC
  v2.0, which 2.10.0 also reads, hold them too, §8); HGDP + 1000 Genomes (127,666,429 SNVs and
  17,192,381 indels) and `hg38_mega` have none. HPRC's genome-wide search of the README guide at 4
  mismatches + 1 DNA + 1 RNA bulge (NRR), per sample, lists carriers so 1,163 times at 94 sites (74
  rows and 25 alternative alignments; 232 samples), and 558 times at 73 sites at population level
  (229 samples), each row at a CFD of 0.085 or less (0 in 162 of the 194 CFD blocks per sample). The
  strongest, chr5:177,802,035 (+) at a CFD of 0.084, names the deletion 177,802,052 TTATTTAA>T and
  lists its 206 carriers for a sequence no HPRC haplotype holds: the MNV 177,802,060 AA>GG is on
  each of the 317 haplotypes that hold the deletion, and on no other. Rebuilt from the VCF, the
  haplotype each carrier is listed for holds the row's target in none of the 1,163, and no target
  within the search's budget there in 992 (in the other 171 it holds another, as strong as the row's
  by mismatches and bulges in 162 and one edit weaker in 9); of the carriers, 66 hold the row's
  target on their other haplotype, 172 have their other haplotype
  unknown there (a missing call, '.') and 925 hold it on neither. The real-data check counts them as
  `limit-indel-row-mnv` (§8). Targets go unreported too: one that a haplotype holds only through an
  MNV and a second indel-path record, an indel or another MNV, is not generated (one record per
  fake-indel window: the item above), so no row reports it for that haplotype's carriers. On chr22,
  the release gate's check of that search counts 21 sites of targets held only through two or more
  indel-path records (`limit-two-indels`; the same at population level), and, rebuilt from the VCF,
  16 such sites (18 listings by 8 samples) need an MNV, 7 of them through MNVs alone, each target's
  best alignment at 5 or 6 edits and a CFD of at most 0.0164, 15 of them with no row of the search
  within 5 bp. The indel log cannot settle the listings: taking off the row every carrier it lists
  for such an MNV, whatever the slot, would also take off 92 carriers at their sites in that
  per-sample search (34 at population level) whose haplotype holding the indel does not hold the
  MNV. A fix needs the MNVs' phased genotypes in a store built with the panel's Dictionaries, which
  the haplotype scan does not read either (it reads the stores the search reads). 2.10.1 builds
  that store (§4, MNVs in the phased store): HPRC's Dictionaries are built again with an MNV file
  per chromosome, its index as it is, and a search reads an MNV there as a second record of the
  slot, which takes a carrier off a row of a sequence it does not have. The release's gates
  measured it: every one of the listings above leaves its row, the real-data check counting 0
  `limit-indel-row-mnv` and 0 `limit-snp-row-mnv` on both of HPRC's genome-wide searches, and 0
  of the two gating classes that replace them. Two things stay limits, said plainly.
  First, a target held only through an MNV and a second indel-path record stays unreported, as one
  held through two indels does. With the MNVs read, more targets fall there: those of the 171
  listings above whose haplotype holds another target, now off the row, and those of the slots
  the overlap shapes of §4 take off a row. The fix moves such a carrier from a wrong row to
  none. Second, a store without its MNV file (2.10.0's, and that
  of 2.8.1's HPRC v2.0 archives, which get none) is read as 2.10.0 read it, and this item holds
  there as stated; so does a chromosome whose MNV file cannot be read (§4). An install of 2.10.0
  gets the files with `crisprme.py download --what indel-genotypes --dataset hg38_HPRC`, a dataset
  one built with `build-index-only` of 2.10.1. The three readings of §4 are decided and in the
  code, each measured against HPRC's pre-vcfwave original records — two of them (an SNV and an
  MNV on one slot; a complex record inside an indel's deleted bases) were open readings, and the
  third, an indel at a complex record's POS, corrects a reading this document specified and the
  code contradicted. An SNV and an MNV on one slot are read base by base, an indel at a complex
  record's POS is a displaced copy of it and the slot is read with the complex record alone, and
  a complex record wholly inside the bases an indel deletes leaves the slot listed nowhere, as
  up to 2.10.0 -- reading it as changing nothing was measured at 692 false 23-mers against 4,864
  listed and turned down. The targets of the slots those readings leave off every row that could
  report them are unreported, like the rest of this item.
- **A SNP row's carrier whose indel reaches past the store the search read.** A per-sample search
  reads the phased indel store only around its SNP targets, 500 bases on either side of each (§4),
  so a carrier whose haplotype holds an indel in the target that adds or deletes more bases than
  that, less the target's length, cannot be read and is left off the SNP row, even where its bases
  are the row's. On the release gate's HPRC search of the README guide per sample (B6), NA19185 is
  left off two SNP rows, chrX:1,408,064 and 1,408,065 (+) in PAR1, which name 1,408,077 G>T: its
  slot holds that SNP, 1,408,043 T>TA and 1,408,078's deletion of 1,365 bases, whole units of a
  repeat, and, rebuilt from the VCF, the row's target from its first base on; the deletion's frame
  reaches 1,388 bases from the target, and no other row of that search lies within 4 kb. The
  real-data check's SNP-row report finds it (6 report-only `carrier-missing` lines) and no such
  carrier on the per-sample searches of HGDP + 1000 Genomes; a row the rule takes off whole, which
  the report cannot see, is not counted (the check of SNP rows for completeness planned for a later
  release sees it). A later release is to read the store over the frame a haplotype's own indels
  need; 2.10.1 does not.
- **A target wholly inside a tandem repeat.** The merge reads each row's place on the haplotype
  from its own bases, the first place they fit (§4). In a microsatellite that holds a whole
  target, the target's alignments, each with its own bases, can fit different places, so they
  are not taken for one target: the target can be split over two clusters, or written twice. A
  model of microsatellites around insertion anchors, at 1 DNA + 1 RNA bulge and `--merge` 3,
  split 134 targets and wrote 15 twice in 10,000 trials. No search of real data checked has
  such a target, and no row is lost or wrong: at worst one off-target is reported twice. A fix
  is planned for a later release, and is not in 2.10.1.
- **An unphased call of two ALTs at one position.** An unphased carrier is listed for every
  non-empty subset of its variants in the target (§4). For a `1/2` call, both slots hold an ALT of
  the position, yet the subsets take in those that hold neither, the reference base there: such a
  carrier is also listed, PUTATIVE, on a row that needs the reference base at that position, which
  its genotype rules out. The same rows come from a line of several ALTs and from its split form.
  The real-data check counts such listings as `limit-snp-row-unphased` (non-gating), a class that
  also takes in every other call of unknown phase in a target (a haploid call, a slot phased with
  two ALTs of one position), so its count is not this limit's size. The published panels hold no
  such call, measured on their VCFs (2.10.0's; 2.8.1's archives of HPRC v2.0 were not measured):
  HGDP + 1000 Genomes holds no unphased genotype (the census of its re-phased callset,
  `docs/HGDP_1KGP_PHASED_INDEX_METHODS.md`); HPRC v2.1's only unphased genotypes are on chrY,
  28,876,207 of them (127 samples), each with a missing allele (28,228,108 `./.`, 596,382 `0/.` and
  51,717 `1/.`), and where a sample's `1/.` calls hold the ALTs of two records of one position (6
  pairs of a sample and a position, at 4 positions), the records are an SNV and a deletion from that
  position, which keeps the reference base there, so none rules out the reference base at a position
  as a `1/2` call does; the mega holds no genotype. So no index of 2.10.0 meets the limit; a VCF of
  one's own with unphased calls of two ALTs can, where its size was not measured.
- **An unphased carrier on a classic install.** On an index built without `--samplesID` (the classic
  per-sample dictionaries, no Tier-1 store), the dictionary path puts an unphased call of a VCF that
  is otherwise phased on both slots, and the per-haplotype pruning keeps the largest combination:
  the carrier is listed only on the row of the union of its variants in the target, not on every
  subset, as the Tier-1 path lists it. 2.8.1 does the same. Every published variant index of a
  genotyped panel is built with `--samplesID`, so none is affected; build an index of one's own with
  it too. Its size on a classic install of a VCF with unphased calls was not measured.
- **What the real-data check does not check.** `scripts/check_indel_rows.py` (§8) does not read
  `Variant_info_spacer+PAM`, nor whether an alternative alignment is one the merge should have
  folded into a better one of the same target (a redundant fold). A variant numbered at the
  wrong place, or a redundant alternative alignment, passes it; the unit tests and the
  SNP+indel oracle's planted sites check both. A later release is to check both
  (`docs/ROADMAP.md`); 2.10.1 does not.
- **When the check cannot tell the genome's generation.** The check reads how a run's variant
  genome was coded from the run's own records (§8, Releases, gives each rule). Where they do not
  tell whether it codes every allele of a split site, a run whose VCF holds a split SNP site (two
  or more lines of an SNV ALT at one position) on a chromosome it checks is refused (exit 2), and
  is not checked. An index of format 1, as 2.8.1 published, tells it; one of 2.10.0 tells it where
  its `.bin` headers flag Q, which they do on a chromosome where its sites hold a position of four
  bases. Without either, an enriched genome in the working directory tells it at a split site
  where an earlier line holds an ALT the last line does not (two lines of one SNV REF>ALT, case
  twins such as `C>g` beside `C>G` among them, never tell), and an index download holds no
  enriched genome: there a run is refused where a chromosome it checks has a split SNP site in
  its VCF and no Q in its variant index of 2.10.0. A later release is to tell the run's genome
  where the check refuses one today; 2.10.1 does not.
- **Searches above 1 DNA + 1 RNA bulge in dense regions.** On an index that codes every allele
  (CRISPRitz 2.10.0), the IUPAC search of the immunoglobulin loci and of some tandem repeats grows
  by orders of magnitude above the default budget, a cost no step after the search removes: on IGL
  alone (chr22, HGDP + 1000 Genomes, the README guide), the SNP search writes 755,963 raw targets at
  4 + 1 + 1 and 33,657,519 at 4 + 2 + 2 (27.9 GB of memory), and IGH needed 225 GB at 4 + 2 + 1
  (§5). Such a search can run for many hours or run out of memory. `complete-search` warns of it
  (`Bulge_budget_note`), and every dense window a search meets is listed, one line a window, in
  `<out>.high_variant_density_regions.bed` (§5). Keep the default 1 DNA + 1 RNA bulge there, or a
  `--max-total-edits` of 3 or less, which keeps a wider budget near the default's cost. The
  haplotype scan planned for a later release, which is to search the samples' own haplotypes in the
  dense regions in place of the IUPAC search, is to make such searches exact and tractable per
  sample; a population-level search reads no haplotype and keeps the IUPAC search there.
- **Population-level searches of a dense panel in its dense loci.** Coding every allele makes some
  loci dense, the immunoglobulin loci among them, and the population-level analysis reads no
  haplotype, so the haplotype pre-check, which skips per sample the raw targets no sample carries,
  skips none of their windows (§5, search speed): the release gate's genome-wide population-level
  search of the README guide with NRG on HGDP + 1000 Genomes took 2.20 times 2.8.1's time (2 h 29
  min against 1 h 8 min, 32 threads), where its per-sample searches took 0.95 to 1.30 times and
  HPRC's searches 0.90 and 0.96. Its searches take about 2.8.1's time; the SNP post-analysis of
  chr14 (IGH), chr2 (IGK), chr4 and chr22 (IGL) took 2,474, 1,626, 853 and 765 s. 2.10.0 is released
  with it (decided on 2026-11-16), and 2.10.1 with it too; a faster population-level post-analysis
  of the dense loci is planned for a later release.
- **One refusal's advice on a sites-only dataset.** Where a search refuses the INDELS index of a
  sites-only dataset (the mega) whose fake-indel genome is not in place while its VCFs are, the
  refusal says to remove that index and the dataset's enriched genome (and its variant index,
  where the INDELS index holds other windows than the indel logs), and to build them again with
  `build-index-only`, which refuses a sites-only dataset: following it loses the kit's enriched
  genome. Put the kit back instead (its archive of 2.10.0), or build it again with
  `seq_script/merge_panels/mega_rebuild.sh` (`docs/TROUBLESHOOTING.md` §12).

Limits stated in other sections, which 2.10.0 keeps: one indel per fake-indel window, so an
off-target that needs two indels in one protospacer is not generated as a candidate (§8, residuals;
its scale on the release gate is in the first item above); an MNV is in no phased store of 2.10.0,
so its carriers are resolved PUTATIVE (§4; from 2.10.1 a store with its MNV file gives their
phase, and a store without it keeps this limit); an indel row, and each ALT of a VCF line that
lists several ALTs, gives the record's first ID (§8); and an index of format 1, as every archive of
2.8.1, keeps the limits at contig ends and `N` runs of §9 until it is built again.

## 11. Index rebuild of 2.10.0

Every index CRISPRme 2.10.0 publishes is built again by CRISPRitz 2.10.0, so that each holds what
this release's engine writes: index format 2, every allele of a split site coded, and fake-indel
windows of 30/30. The rebuild ran on 2026-11-14 and 2026-11-15 on two nodes of 2 × 64 cores and
about 1 TB of RAM; `docs/INDEX_PROVENANCE.md` (2.10.0) records each archive: the image it was
built in, every input with its checksum, the threads, the wall time and memory of each row, each
archive's size and contents, and the checksums of the kits and their member lists. The release
checklist (`docs/RELEASE_CHECKLIST.md`, D and E) gives each gate.

**What an earlier enrichment costs, and why a search now refuses one.** CRISPRitz 2.9.1
and earlier wrote the SNP dictionary with a plain assignment keyed on `"<chrom>,<pos>"`,
so where a VCF writes a position on **several records** — what `bcftools norm -m -any`
produces, and the form every published panel is normalised to — each record overwrote the
one before and **only the last ALT of the position survived**. (A record listing several
ALTs on *one* line was always split correctly; it is the pre-split form that was lost.)
2.10.0 merges instead. Measured on the two builds of the same HGDP + 1000 Genomes panel:
**125,180,264 records against 127,666,429**, the earlier a strict **subset** of the later —
on the whole of chr21, **zero** positions carrying more than one record against 36,841
extra records in the later. A search on the earlier under-reports every other ALT at such
a position, and every haplotype that needs one, and nothing in its results says so.

A download **today** gives the rebuilt data: `list_available_downloads("index")`
catalogues only the rebuilt archives, which carry the guide length in their names
(`20-NRR_3_hg38+hg38_HGDP1kGP`, index format 2) — though a legacy name passed to
`--index-name` still fetches the older archive, with a note. **The name is not a test of
the enrichment's vintage**: `index_fit.index_name` derives that prefix from the guide
length alone, so an index built locally over an older enrichment takes a 2.10.0-style name
too. The indel logs are the signal, which is what the refusal reads. What was unprotected is an install made **before** the rebuild, or
a working directory assembled from one. Until 2.10.3 the only check that read an
enrichment's vintage ran where a search would **enrich the dataset itself**, and a search
reading a prebuilt index never enriches, so such a store was searched with no warning at
all. From 2.10.3 a search reads the vintage on that path too, off the dataset's own indel logs, which need no VCF (2.9.1 and earlier wrote
fake-indel windows of 25/27; 2.10.0 writes 30/30), and **refuses**, naming the dataset's
enrichment-derived stores so they can be replaced. It removes **nothing**: a shipped store
may be shared between working directories, and the archive it came from may be the only
other copy. Either install the dataset's archive of 2.10.0 (`docs/PRECOMPUTED_INDEXES.md`)
or build it again from its VCFs.

**The index set.** The rebuild built the archives of the index set,
`seq_script/rebuild/index_set_2.10.0.tsv` (decided on 2026-11-08): 16 indexes, each of N = 3
(`--bDNA 2 --bRNA 2`, the web's ceiling) — SpCas9 NRR for a 20-nt guide on the reference,
HGDP + 1000 Genomes, HPRC and the mega; NGG, NRG, the general PAM-less index (an 8-nt 3′ flank),
SaCas9 NNGRRN at 22 nt and Cas12a TTTN at 20 and 23 nt on the reference and on HGDP + 1000
Genomes — each variant panel's companions (its Dictionaries bundle, and the genotype store and
phased indel genotypes of a genotyped panel), and each panel's enriched-genome kit: 26 archives.
`NNN_3` is not built again, the general index serving its searches at the same speed (§9). Each
panel is built in one working directory, so that its indexes share its one Dictionaries: its first
row enriches hg38 with the panel, writes its Dictionaries and builds its NRR index, its later rows
build an index of another PAM from the same enriched genome. Every row ran in one image, under
`env -i`: CRISPRme `db50986`, and CRISPRitz `4ded5e6` (2.10.0) compiled, in the environment of an
unpublished release candidate of 2.8.1, the image route, since the release image is built from
tags the build precedes (`docs/INDEX_PROVENANCE.md` gives its sha256 and its binaries' md5).

**The genome: 455 contigs or 24.** The reference indexes and those of HGDP + 1000 Genomes are built
on all 455 sequences of hg38 as `download --what genome` installs them (chr1-22, X, Y and M, and
the alt, random and unplaced contigs), as 2.8.1's NRR, NGG and NNN indexes of the reference and of
that panel were (its NRG index held 24): so a variant search of the default panel finds every site
a reference search finds. No VCF of these panels covers an alt contig, which repeats a region of a
primary chromosome (the HLA region, for one), so a site there can be reported twice, the second
time as a reference row of the alt contig. The indexes of HPRC and the mega are built on chr1-22,
X and Y, the 24 contigs of 2.8.1's indexes of those panels, which are the chromosomes of their
split VCFs; the mega's recipe refuses a genome folder that holds any other FASTA. A contig with no
site of the PAM gets no tree: `chrUn_KI270539v1` (993 bp, GC 0.80) holds no TTTN site, so
TTTN-20 and TTTN-23 hold 454 contigs on the reference and on HGDP + 1000 Genomes.

**What every index shares** (the engine's rules, §2, §4, §9):
- index format 2 (CRISPRitz's `docs/INDEX_FORMAT.md`): a magic at either end and a header that
  records the build PAM, its side, the guide length and the budget; it holds the sites at contig
  ends and `N` runs that format 1 loses (§9);
- every ALT of a split multi-allelic site coded, `Q` where the reference base and its ALTs cover A,
  C, G and T, and each listed in the dictionary; each record's `AF` read by its key (§2, §8);
- REF and ALT read in either case, as VCF 4.x allows: the records written in lower case (6
  deletions of HGDP + 1000 Genomes, 13 records of the mega, 37,546 indels of HPRC v2.1 as
  normalised) are coded, and named in upper case in the indel logs and the fake-indel genomes
  (§2); a line of several ALTs is listed in the dictionary in split form, each ALT tied to `1`
  (§4);
- each indel searched in a fake-indel window of 30 reference bases on either side (25 and 27 up to
  CRISPRitz 2.9.1), which each reader takes from the panel's indel log (§4);
- the records whose FILTER is `PASS` or `.`, those CRISPRitz's enricher reads, in the index and in
  every store CRISPRme reads beside it.

**The panels' recipes** (`seq_script/merge_panels/`, each called by the index set's build command,
`docs/PRECOMPUTED_INDEXES.md` giving each panel's inputs):
- *Reference*: `build-index-only --genome Genomes/hg38 --pam <PAM file> --bDNA 2 --bRNA 2 --thread
  16`.
- *HGDP + 1000 Genomes* (`hgdp1kgp_build.sh`, 64 threads, its tiers emitted by 3 workers): gnomAD
  v3.1.2's joint callset of 4,091 samples, re-phased with SHAPEIT5 keeping singletons
  (`docs/HGDP_1KGP_PHASED_INDEX_METHODS.md`). Its VCF-PREP makes each chromosome's VCF from the
  re-phased BCF: on chrX the males outside PAR made haploid (`bcftools +fixploidy`),
  `FORMAT/PP` dropped, `bcftools norm -m -any` against hg38, AN, AC and AF filled from the
  genotypes, sorted. 2.8.1's output of that step, which it reproduces record for record (sha256
  equal to the files HF hosts), was put in its place. The samplesID comes from gnomAD's metadata
  file, `gnomad_meta_updated.tsv`; `build-index-only` then reads the VCFs with `--samplesID`, its
  registry raw and the SNP+indel co-occurrence on, and writes the tiers, the phased indel
  genotypes and `variant_count.json`.
- *HPRC* (`hprc_build.sh`, 32 threads): HPRC Release 2's Minigraph-Cactus graph **v2.1** on GRCh38,
  `hprc-v2.1-mc-grch38.wave.vcf.gz` (decomposed with `vcfwave`; 2.8.1's archives were built from
  v2.0), split per chromosome (`bcftools view --regions <chr>`); each chromosome normalised
  (`bcftools norm -m -any` against hg38), its AF, AC and AN filled from the genotypes, sorted; the
  samplesID in the VCF's order (the same 232 samples as v2.0, CHM13 among them), populations from
  1000 Genomes 2021's samplesID; then `build-index-only` as above.
- *mega* (`mega_rebuild.sh`, 16 threads; decision D2): from the merged sites-only VCFs of five
  sources (`AF_<source>`, `AF_max`), only the records CRISPRitz's enricher reads (`PASS` or `.`),
  each with AF = `AF_max`; its registry and indel frequencies hold exactly the records its genome
  codes (§3, §5), a synthetic pseudo-sample at every indel site puts each indel in the fake-indel
  genome, and `verify_mega_chrom.py` checks each chromosome's registry, logs and frequencies
  against its VCF before the recipe ends.
- *Kits*: the panel's enriched genome and fake-indel genome, `tar | pigz`, with its `SHA256SUMS`;
  its member list (`scripts/kit_members.py`) gives the md5 of each file it holds, which no packing
  changes.

The `.bin` files of an index depend on the threads it was built with (CRISPRitz's parallel sort
writes the same records in another order), its targets do not: the published reference indexes
(16 threads) and HGDP + 1000 Genomes' own reference indexes (64 threads) differ in most of their
`.bin` files, and searches of either give the same rows (the README guide genome-wide, per sample
and population-level). Each row ran with its recipe's count, which a rebuild from its kit must use
to get the published bytes (`docs/INDEX_PROVENANCE.md`, Threads).

**How it was checked.** Each gate ran on the indexes as built, before any publish, and none of their
findings came from index creation:
1. **Gate A, integrity** (`docs/INDEX_PROVENANCE.md`, Gate A): `crispritz.py index-info` on every
   index and sub-index (format 2, the PAM, side and guide length of its name, N = 3, the expected
   contigs), the rebuild's `postcheck` (every `_INDELS` sub-index there and not empty, `built_by`
   2.10.0, no lower-case base in a fake-indel genome), each panel's counts recounted from its input
   VCFs (HGDP + 1000 Genomes 127,666,429 SNP alleles and 17,192,381 indels; HPRC 36,719,470 and
   12,361,907; the mega 48,731,015 and 13,853,753, record by record against its build VCFs), the
   kits' `SHA256SUMS` and member lists, and that nothing changed after its row. It passed on both
   nodes, each node's results re-derived by an independent second check.
2. **Gate B, the real-data checker** (§8), on the searches B1 to B14, genome-wide at 4 mismatches +
   1 DNA + 1 RNA bulge unless said otherwise: the README guide with NRR and with NRG, per sample and
   population-level (B1-B4); TRAC (B5); the README guide on HPRC, both modes (B6, B7), and on HGDP +
   1000 Genomes beside the mega (B8, B9); three repeat-rich guides (VEGFA site 3, EMX1, VEGFA site
   1), both modes (B10, B11); SaCas9's 21-nt guide served by the general index (B12: at 2 + 0 + 0
   genome-wide, a search without bulges, which scans the genome and reads no index, and at 4 + 1 + 1
   on chr22 of the general index; at 4 + 1 + 1 genome-wide this guide, an Alu motif, wrote 59 to 141
   million raw targets of each kind and its post-analysis would have taken more than a day, so the
   general index's genome-wide checks at 4 + 1 + 1 are G5's searches of it, below); the CEP290
   guides on NNGRRN (B13) and Cas12a's on TTTN-20 and TTTN-23 (B14). Each was checked genome-wide
   (soundness) and on chr22 (soundness and completeness). Its first run found 790 gating findings:
   504 and 280 on HPRC v2.1 (B6, B7) and 6 of TRAC (B5). They came from the search, the checker or a
   rule of §4, none from the indexes: a PUTATIVE carrier listed for a weaker target than its alleles
   allow (B5), complex overlapping records, whose rule §4 now states as the code applies it, a slot
   the checker did not read past a long deletion, and an MNV beside an indel on HPRC (a known limit,
   §10). The check of the repeat-rich guides (B10), which ended later, found two more: a carrier
   left off for a variant past the bases its reading compares (on indel rows, and the same on SNP
   rows), and the checker's reading of a target whose last base a second deletion removes. Each was
   fixed in the search code or the checker, or documented and classed as non-gating; the 88 checks
   run again with the final checker on the final code's tables have no gating finding (beside the
   mega chromosome by chromosome: a whole-genome check refuses a run where only one dataset has a
   VCF of chrY, the mega's, so the mega's chrY is not checked).
3. **G5, the `--prune-pam` equivalence** (§9): `ACTGAAATCTGTAAGCAGGC` per sample at 4 + 1 + 1 on
   HGDP + 1000 Genomes, genome-wide, each pruned search given a library of the one index it prunes:
   the dedicated NRG index, the general index pruned to NRG and the NRR index pruned to NRG give the
   same 183,207 rows; the NRR index and the general index pruned to NRR 387,782; the NGG index and
   the NRR index pruned to NGG 85,347; in each group every data file is identical, but those that
   name the index searched and the reports' dates. Against 2.8.1's runs of NRG and NRR (182,369 and
   386,012 rows) every difference is put down to a change of this release (every allele coded, an
   indel row's start and numbering, `PAM_creation`, the carriers a SNP row no longer lists, chrX
   males' haploid calls, the scorer's last digits); the 455 contigs and the windows of 30/30 changed
   no row of this guide.
4. **The timing gate**: 13 pairs of genome-wide searches on 32 threads of one node, each against
   2.8.1's time of the same configuration (2.8.1's own timing gate, or 2.8.1 run beside it); 11 took
   at most twice 2.8.1's time: per sample 0.95 to 1.30 times on HGDP + 1000 Genomes, on HPRC 0.90
   per sample and 0.96 population-level (its v2.1 has 0.86 % more records than 2.8.1's v2.0), on the
   mega 1.18 and 1.21; the
   README guide's population-level search with NRG on HGDP + 1000 Genomes took 2.20 times, and its
   side-by-side control 2.21 (§5, §10: accepted for 2.10.0). The gate timed the code of `72c2c8e`.
   The gate B fixes that followed change the post-analysis and were not timed by the gate again: the
   first, the PUTATIVE choice (B5), cost nothing measurable on B8's search run side by side with and
   without it (4 h 6 min against 4 h 16 min, on a shared node); the B10 and SNP-row fixes were not
   timed.
5. **The docs' figures**, measured on the rebuilt indexes: the install's size (computed from the
   archives' sizes, then measured from the Hub once they were published), the archives' sizes,
   memory and time genome-wide and on one chromosome at 4, 8, 16 and 32 threads, the general
   index's cost; the image's size waits for the release's tag.

The checks after the first run of gate B changed the search and the checker, not the indexes: the
build half's lines are those the rebuild ran (md5 `7389f7e234d4e617860f8f9b34abdc49`), and the
size and SHA-256 of each archive as the Hub holds it were filled in after the publish (the release
checklist, E, step 5; `docs/INDEX_PROVENANCE.md`).

---

*Software: CRISPRme+ (`pinellolab/crisprme-plus`). This document tracks the
methods as of CRISPRme+ 2.10.3, the current release, on
CRISPRitz 2.10.0 (default SNP+indel co-occurrence, context-aware
analysis mode — per-sample on genotyped+PHASED indexes / population-level otherwise, with opt-out
`--population-level` / forced `--per-sample`, and the CRISPR-Bulge ML off-target
scorer in a dedicated conda environment with a `cpu|cuda|metal` compute backend); see the
CHANGELOG and the referenced source files for implementation detail.*
