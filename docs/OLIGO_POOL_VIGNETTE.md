# From a CRISPRme+ run to an orderable oligo pool

Three commands, for **any** guide. The worked numbers are from a real run — **SBDSP1**
(`ACTGAAATCTGTAAGCAGGC`) against HGDP + 1000 Genomes, NRR PAM, 6 mismatches, 1 DNA +
1 RNA bulge, `--max-total-edits 8`, `--per-sample`. That search took ~36 h and produced
a **12,297,250-row** `integrated_results.tsv`. Every number below is measured from it.

> An independent run of the same guide at the same parameters, on another machine and a
> different CRISPRme version, reported **12,297,246** rows — four apart in 12.3 million.
> That is what agreement looks like, and it is worth establishing before trusting any
> number downstream.

This is the path for **stand-in** assays — ABSOLVE-seq, ONE-seq and the like — which do
not amplify the genome. They *synthesise* each candidate off-target as a short oligo, put
the pool into cells, edit, and sequence. The consequence that matters: **a haplotype
nobody carries is as testable as one a cell line already has**, which is the half of the
validation problem a carrier roster cannot reach.

> Amplicon-seq is a different path. It needs primers around a genomic locus in real
> carriers, so it starts from `scripts/carrier_roster.py` and
> `scripts/validation_panel.py`, not from here.

---

## Which window does your assay need?

**This is the one decision that cannot be undone later.** The window the flanks are cut
at has to match the integrant the pool is built for, and the two are named by a *pair* of
presets. Mismatch them and the build refuses — but only because it checks; the numbers
themselves look perfectly ordinary.

| your assay | `extract-flanks --preset` | `oligo_library --preset` | nominal integrant | ordered oligo |
|---|---|---|---|---|
| **Cas9 nuclease** | `oligo` | `absolve-seq` | 32 nt = 3 + 20 + 3 + **6** | 85–99 nt |
| **prime editing** | `prime-editing` | `absolve-seq-pe` | 39 nt = 3 + 20 + 3 + **13** | 89–102 nt |

A nuclease oligo needs only enough context to read the cut. A prime-editing one must also
hold what the pegRNA's **reverse transcriptase template** copies, which reaches further 3′
of the PAM than any nuclease window.

> **The number no preset can choose for you.** 13 nt downstream fits a **10 nt RTT
> homology arm plus 3 nt spare** (van Bauer, 2026-12-29, for the SBDS `c.258+2T>C`
> pegRNA). The arm length is a property of **your pegRNA, not of the site** — a longer arm
> needs a wider window *and* a larger `--integrant-length`, and nothing in the tool can
> know that. If your arms vary across the panel, size the window to the longest.

Everything that follows is written for the nuclease geometry, because that is the run the
numbers come from. **To build for prime editing, change the two presets and nothing else**
— every other command, column and check is identical. Where the two differ in outcome, it
is called out in place.

## Step 1 — the search

Nothing special; this is an ordinary `complete-search`. Use **your** guide, PAM and edit
budget — the pool inherits whatever the search found, so this is where the panel's scope
is actually decided.

```bash
crisprme.py complete-search \
  --genome Genomes/hg38 \
  --vcf list_vcf.txt --samplesID list_samplesID.txt \
  --pam PAMs/20bp-NRR-SpCas9.txt --guide guide.txt \
  --annotation Annotations/dhs+encode_screenv4+gencode+cosmic.hg38.bed.gz \
  --gene_annotation Annotations/gencode.protein_coding.bed.gz \
  --index-path genome_library --per-sample \
  --mm 6 --bDNA 1 --bRNA 1 --max-total-edits 8 \
  --thread 192 --output my_run
```

**Use `--per-sample`.** Without it the run is population-level, and while `extract-flanks`
still writes flanks from such a run — measured: 405 of them, carrying named phased
carriers — the per-haplotype records the pool is built from are what `--per-sample`
produces. A population-level run is not an error here, it is a weaker input.

## Step 2 — the flanking sequence, for **every** haplotype

```bash
mkdir -p flanks          # extract-flanks will NOT create it, and it fails at the END
crisprme.py extract-flanks \
  --results Results/my_run \
  --reference Genomes/hg38 \
  --pam-file PAMs/20bp-NRR-SpCas9.txt \
  --block highest_CRISPR_BULGE \
  --filter 'col("CRISPR_BULGE_score_(highest_CRISPR_BULGE)") >= CB_SENSITIVE' \
  --preset oligo \
  --max-haplotypes 0 \
  --out flanks/my_run
```

> **Prime editing:** `--preset prime-editing` instead, and nothing else on this line.
> It is 3 nt upstream and 13 beyond the PAM; `--preset oligo` is 3 and 6. Naming the
> window rather than typing the numbers is what lets step 3 check that the two agree.

`CB_SENSITIVE` is the fitted 95%-recall CRISPR-Bulge operating point (0.00019 today),
read from `cb_operating_point` rather than written as a number, so the filter still means
the same thing after a re-fit.

> **This vignette is written for a real guide on a real panel, not for the self-test.**
> If you have just installed CRISPRme and the only run you have is
> `crisprme.py complete-test --chrom chr22`, this filter keeps **0 rows** and step 2 exits
> 1 — measured: the self-test's top CRISPR-Bulge score is 1.7e-06, about a hundred times
> under the gate, because chr22 alone at the test's own settings nominates nothing
> near it. That is the filter working, not a failure. To rehearse the workflow on the
> self-test, drop `--filter` (or filter on the CFD axis instead) and treat the pool as a
> dry run; the numbers below are from the SBDSP1 run, and yours will differ.

`3 + 23 + 6` is the ABSOLVE-seq integrant: 3 nt upstream, the protospacer + PAM, 6 nt
downstream. It is `extract-flanks`' own default window. A different spacer or PAM length
changes it — re-cut the flanks and pass `--integrant-length` in step 3.

> ### `--max-haplotypes 0` is the flag that matters
>
> It writes one flank per *distinct observed haplotype*, each with its carriers. On the
> worked run: **1,247 sequences for 186 loci**, of which **127 ALT haplotypes bear the
> target** — out of 1,061 ALT haplotypes observed. Most observed haplotypes do NOT bear
> the target: a variant can just as easily destroy the match as create it.
>
> `--max-haplotypes 1` keeps one. The sort key is **bearing-first, then carriers** — a
> haplotype that spells the displayed protospacer always outranks one that does not,
> however many people carry it. On the smaller run this was measured on it never once
> chose a non-bearing haplotype over a bearing one.
>
> What it *does* cost is the rest of them. One locus here carries four distinct
> target-bearing haplotypes with 6,808 / 7 / 1 / 1 carriers; at `--max-haplotypes 1` you
> order the first and lose the other three.
>
> Nothing is hidden either way — `flank_alt_count` is always the true total.

> ### `--block` must name the same axis as `--filter`
>
> Each site has several alignments, and the one CRISPRme *displays* is the highest-CFD
> one. If you filter on `CRISPR_BULGE` but leave the block on CFD, the sequence you get
> and the score you joined it to come from **different alignments** — a different
> alignment on **133 of 187 rows** on a measured panel.
>
> This is also why `flank_alt` in `--annotate-table` output is not a score-selected
> sequence. It is `hap1`, chosen by whether the haplotype spells the *displayed*
> protospacer. On one measured panel `flank_alt` was the scored haplotype on 66 of 81
> ALT rows and demonstrably **not** on 8, where it was 61× and 76,161× lower-scoring. On
> the remaining **7** no haplotype in the window reproduces the row's score at all, so
> those are *unknown*, not agreeing: **8 is a lower bound on the disagreement, not 8/81.**
> **To order one oligo per site from a score, build from the `.tsv`/`.fa` — or take the
> matching element of `flank_alt_all` — never `flank_alt`.**

Genotypes come from the run's own **genotype store** — no VCF download:

```
extract-flanks: genotypes from the genotype store hg38_HGDP1kGP (SNVs + indels)
  -- the same records the search read, so no VCF download is needed
```

### If you also have targets with no alignment

Nominations from another tool (Caliper-GW, an older list, a hand-curated site) have no
CRISPRme row and so no flank. Pass them to step 3 with `--extra-targets`, a CSV **with a
header row** naming an id column (`locus_id`, `id`, `name`, `target_id` or `candidate_id`)
and a sequence column (`sequence`, `integrant`, `seq` or `target_sequence`). A headerless
file is refused, and so is a header with other names — guessing would silently eat your
first target as the header. They are carried **verbatim**, marked
`target_found = unaligned`, and given no invented score.

## Step 3 — the oligo pool

```bash
python3 scripts/oligo_library.py \
  --flanks flanks/my_run.tsv \
  --fasta  flanks/my_run.fa \
  --preset absolve-seq \
  --extra-targets caliper_unaligned.csv \
  --ref-scores Results/my_run/*_integrated_results.tsv \
  --out my_pool.tsv \
  --vendor-csv my_order.csv
```

> **Prime editing:** `--preset absolve-seq-pe`, paired with the `prime-editing` flanks
> from step 2.
>
> **The pairing is checked.** The flanks file records the window it was cut at, and this
> step reads it. Hand it 3/6 flanks while asking for a 39 nt integrant and it refuses,
> before writing anything:
>
> ```
> Error: the flanks were cut at up3+down6 and this build wants a 39 nt integrant, which
> needs 13 nt beyond the PAM, not 6. Every member would be 7 nt off, which is a
> mismatched WINDOW and not the genome -- re-cut the flanks with
> `extract-flanks --preset prime-editing` ...
> ```
>
> That refusal exists because the failure is otherwise silent and total: every member
> comes out the same 7 nt short, so the mixed-length warning never fires, and the pool
> ships as prime-editing oligos with no RT template to copy.

`my_pool.tsv` is the record — every column, every coordinate, every carrier. `my_order.csv`
is what you send: `Name,Sequence,Length_nt`, one row per member. **Both are written by that
one command**; there is no separate export step and nothing to hand-edit.

`--extra-targets` is **optional** — drop it if you have no unaligned nominations.

Steps 1 and 2 run from the CRISPRme **working directory** (`Genomes/`, `PAMs/`,
`Results/` are relative to it); this one is a script in the **source tree**. In a conda
or Docker install it sits beside `crisprme.py` — in the published image that is
`/opt/conda/opt/crisprme/scripts/oligo_library.py`, an absolute path, because `/opt/crisprme`
does not exist there and `python3 scripts/oligo_library.py` from `-w /DATA` will not find it.

```
oligo-library: 1247 sequence(s) from my_run.fa
oligo-library: KEPT 13 candidate(s): reference-counterpart-the-variant-improves-on
oligo-library: skipped 934 candidate(s): alt-does-not-bear-the-target
oligo-library: skipped 10 candidate(s): no-sequence-in-the-fasta
oligo-library: skipped 68 candidate(s): reference-below-0.0002
oligo-library: 9 unaligned target(s) from caliper_unaligned.csv (no alignment, no score
  -- they are carried as given)
oligo-library: 18 candidate(s) share an integrant with another and are written once, ...
oligo-library: 127 member(s) are not the nominal 32 nt (27nt=1, 30nt=1, 31nt=27, 33nt=88,
  36nt=1, 41nt=9). ... They are KEPT at their own lengths, so the pool is MIXED-LENGTH.
oligo-library: closest two barcodes are Hamming 5 apart (>= 5 was asked for), so a read
  with up to 2 substitution(s) still resolves to one member
oligo-library: WARNING the integrants are not all one length (27, 30, 31, 32, 33, 36, 41).
oligo-library: 1257 flank row(s) read - 1012 skipped + 9 unaligned - 18 collapsed
  = 236 member(s)
oligo-library: 236 member(s) over 185 site(s) -> my_pool.tsv
```

**Make that balance line close before you order.** It is the last line but one, and it is
the only one that reconciles: the first line counts the FASTA's *sequences*, the loop reads
the TSV's *rows*, and the two differ whenever a haplotype deletes its whole window (10 of
1,257 here). `1257 - 1012 + 9 - 18 = 236`.

124 alternative-allele, 103 reference, 9 unaligned — and the file's own header breaks them
out the same way. An unaligned nomination has no alignment, so it is neither a site's
reference counterpart nor an alternative allele at one, whatever the `--extra-targets` file
says: its `allele` column reads `unspecified`.

`reference-below-0.0002` is **not** the same skip as `reference-no-ref-score`. The first
says the site's own REFERENCE alignment was scored and did not clear the gate; the second
says the table you passed does not mention the site at all, which is usually a table from
another run, a different window, or a pass-list rather than the run's full
`integrated_results.tsv`. Pass the whole file: a table holding only the sites that already
clear the gate makes the check agree with itself by construction.

**`--vendor-csv` writes the `reverse_oligo` column — one oligo per member.**
`forward_oligo` is the same 61 nt on every row: one universal primer, ordered **once**,
carrying `N`x16 for the UMI, and it is deliberately NOT in the order file. A pool of 236
members is 236 oligos plus that one primer, not 472.

Integrant lengths
27 / 30 / 31 / 32 / 33 / 36 / 41 nt.

**186 loci went in and 185 came out.** The one that produced no member is worth a section
of its own — see "A site with a score and no carrier" below.

**Pass `--ref-scores`.** It is the run's own `integrated_results.tsv`, so it costs no
download, and without it a reference counterpart at a variant-created site has nothing to
be judged by and is skipped. On this run it is the difference between 224 members and 236.

### What the preset carries, and where each value comes from

| | value | source |
|---|---|---|
| integrant | 32 nt = 3 + 20 + 3 + 6 | Lin et al. 2024 |
| forward oligo | `CTACACGACGCTCTTCCGATCT` + 16 nt UMI + `CCAACCTCATAGAACACTCATCC` | " |
| reverse oligo | `AGACGTGTGCTCTTCCGATCT` + rc(integrant) + 14 nt tBC + `GGATGAGTGTTCTATGAGGTTGG` | " + lab |
| target barcode | **14 nt** | the lab, not the paper's 9 |
| tBC constraints | **Hamming ≥ 5**, GC 0.40–0.60, homopolymer ≤ 2 | the lab |
| forbidden sites | BsmBI `CGTCTC` **and `GAGACG`**, PacI, AsiSI — both strands | Golden Gate |

Hamming ≥ 5 means a read with up to **two** substitutions still resolves to one member.
At 14 nt the generator produces 5,000 barcodes in ~29 s; at 9 nt it carries 103 and
refuses at 104,
which is why the length was raised. (Barcodes are a deterministic function of each
candidate's identity, so that capacity depends on the candidate *names* as well as the
constraints — and so re-running the build gives the same candidate the same barcode,
instead of silently relabelling everything on the second order.)

The forward oligo carries `N × 16` for the UMI — degenerate positions your synthesis
specifies, not literal Ns to order.

**The BsmBI recognition sites and the 4 nt cloning overhangs are added by the outer PCR
primers and are deliberately NOT in these oligos.**

`GAGACG` matters: it is `CGTCTC` read from the other strand, so a barcode containing one
cuts the insert it labels. Checking one strand is not enough.

### The controls

- **The on-target is in the pool**, marked `is_control = on-target`. It is identified from
  the member itself — its protospacer compared to the guide — so a filter upstream cannot
  lose it. A control that drops out when it scores low is not a control.
- **Reference counterparts** are the internal control: the same site, the same editor, one
  differing base. A library of alternatives alone has none. See the limitation below.

---

## Things that will surprise you

**Mixed lengths are expected.** An indel or a bulge moves the target span, so the pool is
not uniform: 27–41 nt here. These are exactly the candidates an indel-aware tool exists to
surface. `--length-policy drop` makes the pool uniform and loses them; `pad` gives a uniform pool
*and* keeps the SHORT ones, recording the filler per row — a candidate longer than nominal
still cannot be padded and is dropped -- `pad` gives 147 members here where `variable`
gives 236, and `drop` gives 118. Which is right is a property of your vector, not of this
file.

**Identical integrants collapse.** Two candidates with the same integrant are one molecule
— the read *is* the sequence, so they could not be told apart. Every site a shared molecule
stands for is named in `notes`.

**Not every haplotype bears the target.** A variant can destroy the protospacer match;
`target_found = no`. Those are skipped by default — **934 of the 1,061** observed ALT
haplotypes here, correctly,
since a sequence that does not contain the protospacer cannot be edited and so measures
nothing.

**Two coordinate conventions meet here.** `extract-flanks` writes `target_start` **1-based**;
the integrated table's `Start_coordinate_(...)` is **0-based**. `--ref-scores` handles both —
but if you join these files yourself, this is the off-by-one that will silently drop every
row.

**An integrant can carry a cloning site in its own genomic DNA.** The tool cannot design
around a real target's sequence, so it says so on stderr and ships it flagged — as it does
for a site straddling the integrant and a constant handle, which the barcode sits 20+ nt
away from and cannot move either. **No member of the worked pool carries one**
(`oligo_library_check`: `D5-dna INFO 0`); where one does, decide by hand.

---

## Two things this gets right that are easy to get wrong

Both were defects in this script, found by comparing its output against a pool an
independent group designed from the same candidate list. Both are fixed; they are here
because any other implementation has to handle them too.

**1. A reference counterpart is judged on the REFERENCE score, not on whether it spells
the variant's protospacer.**

`target_found` asks whether a sequence spells the row's *displayed* protospacer. At a site
where the variant CREATES or IMPROVES the match, the reference legitimately spells
something else — which is the very fact the counterpart exists to measure. Judging it by
that flag discarded **81 of 186** reference sequences on the worked run, among them a
1-mismatch site carried by 27 samples, and it made `--ref-scores` a no-op.

The rule the wet lab actually asked for is "a reference counterpart only where the
reference version is itself nominated above the threshold" — a different number, in the
`CRISPR_BULGE_score_REF_(highest_CRISPR_BULGE)` column — that exact name, or
`CRISPR-Bulge_ref`; those are the two `--ref-scores` accepts — not the headline one. Pass
the `integrated_results.tsv` unedited and it is already there.

**2. A barcode is generated in isolation and ordered in context.**

It sits between the target and a constant handle, and a homopolymer or a restriction site
that forms ACROSS either junction is the barcode's to avoid. Checking the barcode alone put
**91** over-long runs into a pool that was delivered. Rebuild the same evidence with the
pre-fix tool and you get the same class: **97** runs over **85** of its 224 members, worst
a 6 nt T-run where a barcode ending `...GATT` met a target starting `TTTT`, and exactly one
restriction site in the whole pool — a BsmBI site at `chr4_14074007_alt`, where a target
ending `...GAGAC` met a barcode starting `G`, *reported by that version as genomic*. The
current pool has none of either (`J5 PASS 0`, `D5-junc PASS 0`).

Both are removed by choosing a different barcode, so neither should ever ship. Note the
corollary: a site is the design's, and worth a redraw, exactly when it **touches the
barcode**. One wholly inside the integrant is the genome's; one straddling the integrant
and a constant handle is equally beyond reach, because the barcode sits 20+ nt away. Both
of those are reported, not refused.

---

## Check the pool before you order it

```bash
python3 scripts/oligo_library_check.py my_pool.tsv \
  --ref-scores Results/my_run/*_integrated_results.tsv \
  --reserved the_pool_you_ordered.tsv      # only when extending or re-cutting an order
```

> **In prime-editing mode a `J2` failure is expected, and is not a defect.** The longer
> window plus an insertion at the site can push an oligo past the 100 nt ceiling the spec
> sets. The check names the offenders rather than dropping or truncating them, because the
> decision belongs to you and your synthesis vendor:
>
> ```
> J2  oligo length < 100 nt   FAIL   89-102 nt; 2 at or over 100:
>                                    chrX_5952713_alt (102 nt), chr5_164876159_alt (101 nt)
> ```
>
> So a correct prime-editing pool exits 1. Read the table, not the exit status. If 100 nt
> is a hard limit for your vendor, drop those members; if it is a convention, keep them.

It reads a pool back and recomputes every requirement from the sequences — barcode length,
pairwise Hamming, GC, homopolymer runs inside the barcode **and across both junctions**,
restriction sites on either strand of every oligo, oligo length, the read layout, the
exact construction, the reference gate and the controls. Exit 1 if any required check
fails: **24 of 24** on this pool.

A restriction site is classified by **what it touches**, because that decides whether
anything can be done about it. One touching the barcode is the barcode's and **fails**
(`D5-junc`, `D5-bc`); one that touches no barcode base — wholly inside the integrant, or
straddling the integrant and a constant handle — is beyond any barcode's reach and is
reported as `D5-dna INFO`, never a failure. Failing an order on the second asks for a
redraw that cannot help.

A vendor order gets **21 of 21**, not 21 of 24: three checks (`D8`, `D10`, `T1`) need
columns only this tool's TSV carries, so they are not run rather than passed, and `D9`
and `T2` fall back to INFO. A total is only comparable against another of the same shape.

It reads only the delivered file, so it can audit a pool **this tool did not build** — a
vendor order (`Name,Sequence` CSV or FASTA) in the assay's geometry works too. That is the
point: it is how four defects in the builder were found, by auditing its output against a
pool an independent group had designed.

Add `--reserved <an already-ordered pool>` when you are extending an order: it checks that
no reserved barcode landed on a different molecule, that every new one is far enough from
all of them, and that the combined set still resolves.

---

## A site with a score and no carrier

One locus of the 186 produced no pool member, and it is the most instructive row in the
run. `chr14:105863456` is reported with `CRISPR-Bulge = 0.0032` — comfortably above the
threshold — over an alignment needing **18 variants**, all of them inside the 23 nt
protospacer. The sequence is real: apply those 18 to hg38 and you get the reported
protospacer back, base for base.

But ask who carries it:

```
rows at chr14:105863457                         734
  observed ALT haplotypes                       723   <- the ones with a claim to check
  the reference                                   1
  haplotypes whose window the variant deletes    10   (no sequence to bear anything)
bearing the reported protospacer                  0
carriers summed over all haplotypes           3,200   (1,591 distinct samples)
most of the 18 variants on any ONE haplotype      5   (one person)
```

```
0 of the 18 : 390 haplotypes      3 of the 18 :   8
1 of the 18 : 249                 4 of the 18 :   1
2 of the 18 :  74                 5 of the 18 :   1
```

The score is real and the sequence is real, but **the haplotype is not**. The search
assembles it from a variant genome where each position carries its ALT independently;
no individual in 4,091 samples has all 18 in cis. The closest anyone comes is 5 of 18.

This is what the per-haplotype path is *for*. A site-level table cannot tell you this —
it reports a score and an alignment, and both are correct. Only enumerating the observed
haplotypes shows that the thing being scored is a combination nobody has.

**It is not automatically wrong to order it.** A stand-in assay synthesises its targets,
so a haplotype nobody carries is as testable as one a cell line has — that is half the
point of the method. But it is a different claim from "this off-target exists in people",
and the two should not be confused in a panel that goes to a wet lab. The tool declines
to emit it and says why; the decision is the experimenter's.

If you want it anyway, take the reported protospacer from the results table and build the
integrant by hand, knowing what it is.

---

## Extending an order you have already placed

Barcodes are a deterministic function of each candidate's identity, so two pools designed
independently give the same molecule two different barcodes. Measured on a real pair: 174
integrants were in both and **none** shared a barcode, and the closest cross-pool pair was
Hamming 3 where the spec is 5 — neither mixable nor demultiplexable against one map.

```bash
python3 scripts/oligo_library.py ... --reserve-barcodes already_ordered.csv
```

A molecule in both keeps the barcode it was ordered under; every new one is kept
`--min-distance` from all of them. The flag is **repeatable**, and it needs to be: on the
worked run, reserving only the first of two already-ordered pools left one returning
molecule with a new barcode, because the greedy chain shifts when the member set grows.
Reserving both pinned **231 of 236** members and generated 5 fresh barcodes, with the
combined set still resolving at Hamming 5.

It accepts this tool's TSV or a vendor order in the assay's geometry, and refuses a record
of another shape by name rather than mis-slicing it.

### Re-cutting a panel you have already ordered

This is the case that bites. If you change the window — nuclease to prime editing, say —
**every aligned integrant changes length**, so nothing matches by sequence. A barcode
therefore follows the **site and its variant set**, which a window change does not alter.

**Reserve from this tool's pool `.tsv`, not from the vendor CSV.** A `Name,Sequence` order
carries no coordinates, so site matching is impossible from it and every member would draw
a fresh barcode — orphaning the reads you already have. The two formats are interchangeable
for a same-window extension and are *not* for a re-cut; `oligo_library_check` says so
explicitly when a reserved pool matches nothing.

```bash
python3 scripts/oligo_library.py ... --preset absolve-seq-pe   --reserve-barcodes the_pool_you_ordered.tsv
```

Measured, re-cutting the worked 236-member nuclease panel at the prime-editing window:

```
275 member(s) over 185 site(s)
234 member(s) already in a reserved pool kept the barcode they were ordered under
  225 of those matched on their SITE and variant set rather than on the sequence
   41 new barcode(s) were generated clear of every reserved one
```

**275, not 236, and nothing was lost.** A flank is written once per *distinct* sequence, so
a wider window can tell apart haplotypes a narrower one could not: 28 sites resolved into
more haplotypes (+35 members) and 4 appeared at sites the earlier pool did not reach. One
member became three — at `chr7:12656626` the wider window reveals `chr7_12656659_G_C`, and
the site separates into two ALT haplotypes plus the reference. Those are genuinely three
molecules; at the nuclease window two of them were indistinguishable.

A haplotype whose variant set is unchanged keeps its barcode. One whose variants genuinely
differ draws its own — which is why `chr6_33096288_alt`, where the wider window exposes a
fourth variant, is correctly treated as a new molecule rather than inheriting.

---

## Output columns

`candidate_id`, `allele`, `barcode`, `integrant`, `integrant_length`, `pad_added`,
`forward_oligo`, `reverse_oligo`, `chrom`, `target_start`, `target_strand`, `guide`,
`variants`, `haplotype`, `target_found`, `crispr_bulge`, `above_threshold`, `is_control`,
`n_carriers`, `has_orderable_carrier`, `row_id`, `fasta_id`, `notes`.

The file leads with a `#` header recording the preset, the shape actually used, the barcode
constraints, the length policy and the filters — so the preconditions travel *with* the
order rather than in an email.

## What this does not know

Your vector, your synthesis vendor's length and complexity limits, and whether an
integrant's own genomic sequence carries a cloning site (noted on stderr where it does).
Check those before ordering.
