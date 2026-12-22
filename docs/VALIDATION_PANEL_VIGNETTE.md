# From a CRISPRme+ run to an orderable oligo pool

A worked example, end to end, on a real guide: **SBDSP1** (`ACTGAAATCTGTAAGCAGGC`),
searched against HGDP + 1000 Genomes. Every number below is from that run, not an
illustration.

This is the path for **stand-in** assays — ABSOLVE-seq, ONE-seq and the like — which
do not amplify the genome. They *synthesise* each candidate off-target as a short
oligo, put the pool into cells, edit, and sequence. The consequence that matters:
**a haplotype nobody carries is as testable as one a cell line already has**, which is
the half of the validation problem a carrier roster cannot reach.

> Amplicon-seq is a different path. It needs primers around a genomic locus in real
> carriers, so it starts from `scripts/carrier_roster.py` and
> `scripts/validation_panel.py`, not from here.

---

## Step 1 — the search

Nothing special; this is an ordinary `complete-search`.

```bash
crisprme.py complete-search \
  --genome Genomes/hg38 \
  --vcf list_vcf.txt --samplesID list_samplesID.txt \
  --pam PAMs/20bp-NRG-SpCas9.txt --guide guide.txt \
  --annotation Annotations/dhs+encode_screenv4+gencode+cosmic.hg38.bed.gz \
  --gene_annotation Annotations/gencode.protein_coding.bed.gz \
  --index-path genome_library --per-sample \
  --mm 4 --bDNA 1 --bRNA 1 --max-total-edits 6 \
  --thread 16 --output my_run
```

## Step 2 — the flanking sequence, for **every** haplotype

```bash
crisprme.py extract-flanks \
  --results Results/my_run \
  --reference Genomes/hg38 \
  --pam-file PAMs/20bp-NRG-SpCas9.txt \
  --block highest_CRISPR_BULGE \
  --filter 'col("CRISPR_BULGE_score_(highest_CRISPR_BULGE)") >= 0.0002' \
  --upstream 3 --downstream 6 --orientation guide \
  --max-haplotypes 0 \
  --out flanks/sbdsp1
```

`3 + 23 + 6` is the ABSOLVE-seq integrant: 3 nt upstream, the protospacer + PAM, 6 nt
downstream. It is `extract-flanks`' own default window.

> **`--max-haplotypes 0` is the important flag.** It writes one flank per *distinct
> observed haplotype*, each with its carriers. On this run:
>
> ```
> 416 sequence(s) for 155 row(s); 118 row(s) have more than one distinct
> haplotype, 77 have more than one distinct ALT sequence
> ```
>
> With `--max-haplotypes 1` you get the **most carried** haplotype only — one ALT per
> locus. Two things follow, and both have bitten a real order:
>
> 1. **Every other qualifying ALT haplotype is lost.** On this run that is 35 oligos
>    across 25 sites — about a fifth of the pool.
> 2. **The flank can disagree with the row you join it to.** `--max-haplotypes 1`
>    keeps the most-carried haplotype, while the integrated row reports the
>    highest-scoring one. On this run those are different haplotypes at **145 of 361**
>    multi-haplotype sites, and the flank then does not contain the protospacer the
>    row reports.
>
> No `complete-search` option is needed for this. The capability is the flag.

Genotypes come from the run's own **genotype store** — no VCF download:

```
extract-flanks: genotypes from the genotype store hg38_HGDP1kGP (SNVs + indels)
  -- the same records the search read, so no VCF download is needed
```

## Step 3 — the oligo pool

```bash
python3 scripts/oligo_library.py \
  --flanks flanks/sbdsp1.tsv \
  --fasta  flanks/sbdsp1.fa \
  --preset absolve-seq \
  --ref-scores Results/my_run/*_integrated_results.tsv \
  --out sbdsp1_library.tsv
```

```
177 member(s) over 155 site(s)
```

96 alternative-allele, 81 reference. Integrant lengths 30 / 31 / 32 / 33 / 36 nt.

### What the preset carries, and where each value comes from

| | value | source |
|---|---|---|
| integrant | 32 nt = 3 + 20 + 3 + 6 | Lin et al. 2024 |
| forward oligo | `CTACACGACGCTCTTCCGATCT` + 16 nt UMI + `CCAACCTCATAGAACACTCATCC` | " |
| reverse oligo | `AGACGTGTGCTCTTCCGATCT` + integrant (PAM 5′) + 14 nt tBC + `GGATGAGTGTTCTATGAGGTTGG` | " + lab |
| target barcode | **14 nt** | the lab, not the paper's 9 |
| tBC constraints | Hamming ≥ 3, GC 0.40–0.60, homopolymer ≤ 2 | the lab |
| forbidden sites | BsmBI `CGTCTC` **and `GAGACG`**, both strands | Golden Gate |

The forward oligo carries `N × 16` for the UMI — degenerate positions your synthesis
specifies, not literal Ns to order.

**The BsmBI recognition sites and the 4 nt cloning overhangs are added by the outer PCR
primers and are deliberately NOT in these oligos.**

`GAGACG` matters: it is `CGTCTC` read from the other strand, so a barcode containing
one cuts the insert it labels. Checking one strand is not enough.

### The two controls

- **The on-target is in the pool**, marked `is_control = on-target`. It is identified
  from the member itself — its protospacer compared to the guide — so a filter upstream
  cannot lose it, and it is exempt from the reference gate below. A control that drops
  out when it scores low is not a control.
- **A reference counterpart is kept only where the *reference* alignment is itself
  nominated** (`--ref-min-score`, default `2e-4`). This cannot be decided from the
  headline `CRISPR-Bulge` column, which is `max(ALT, REF)` and so passes a site on the
  strength of its *variant* alignment. On this run the gate drops nothing at `2e-4`
  (correct — `extract-flanks` already filtered on that threshold, and for a
  reference-bearing row the headline *is* the REF score), 78 members at `0.01`, and 92
  at `0.5`.

Without `--ref-scores` the gate does **not** run and the file's header says so. A gate
that silently did not run is worse than no gate.

---

## Things that will surprise you

**Mixed lengths are expected.** An indel or a bulge moves the target span, so the pool
is not uniform: 30, 31, 32, 33 and 36 nt here. These are exactly the candidates an
indel-aware tool exists to surface. `--length-policy drop` makes the pool uniform and
loses them; `pad` keeps both and records the filler per row. Which is right is a
property of your vector, not of this file.

**Identical integrants collapse.** Two candidates with the same integrant are one
molecule — the read *is* the sequence, so they could not be told apart. Every site a
shared molecule stands for is named in `notes`.

**Not every haplotype bears the target.** A haplotype can carry variants that destroy
the protospacer match at the window; `target_found = no`. Those are skipped by default
(224 of 416 here). They are real haplotypes, just not off-target-bearing ones.

**Two coordinate conventions meet here.** `extract-flanks` writes `target_start`
**1-based**; the integrated table's `Start_coordinate_(...)` is **0-based**. The
`--ref-scores` join handles both — but if you join these files yourself, this is the
off-by-one that will silently drop every row.

---

## Output columns

`candidate_id`, `allele`, `barcode`, `integrant`, `integrant_length`, `pad_added`,
`forward_oligo`, `reverse_oligo`, `chrom`, `target_start`, `target_strand`, `guide`,
`variants`, `haplotype`, `target_found`, `crispr_bulge`, `above_threshold`,
`is_control`, `n_carriers`, `has_orderable_carrier`, `row_id`, `fasta_id`, `notes`.

The file leads with a `#` header recording the preset, the shape actually used, the
barcode constraints, the length policy and the filters — so the preconditions travel
*with* the order rather than in an email.

## What this does not know

Your vector, your vendor's length and complexity limits, and whether an integrant's own
genomic sequence carries a cloning site (noted on stderr where it does). Check those
before ordering.
